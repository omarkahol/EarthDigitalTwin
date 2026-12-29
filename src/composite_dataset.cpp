#include "composite_dataset.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kEarthRadiusKm = 6371.0;

struct Vec3d {
    double x{0.0};
    double y{0.0};
    double z{0.0};
};

Vec3d latLonToSphere(double latDeg, double lonDeg) {
    const double lat = latDeg * (kPi / 180.0);
    const double lon = lonDeg * (kPi / 180.0);
    const double cosLat = std::cos(lat);
    return {cosLat * std::cos(lon), std::sin(lat), cosLat * std::sin(lon)};
}

double chordDistKm(const Vec3d &a, const Vec3d &b) {
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    const double dz = a.z - b.z;
    return std::sqrt(dx * dx + dy * dy + dz * dz) * kEarthRadiusKm;
}

struct CellKey {
    int32_t cx{0};
    int32_t cy{0};
    int32_t cz{0};
    bool operator==(const CellKey &o) const {
        return cx == o.cx && cy == o.cy && cz == o.cz;
    }
};

struct CellKeyHash {
    size_t operator()(const CellKey &k) const noexcept {
        uint64_t h = static_cast<uint64_t>(static_cast<uint32_t>(k.cx)) *
                     73856093ULL;
        h ^= static_cast<uint64_t>(static_cast<uint32_t>(k.cy)) * 19349663ULL;
        h ^= static_cast<uint64_t>(static_cast<uint32_t>(k.cz)) * 83492791ULL;
        return static_cast<size_t>(h);
    }
};

std::string defaultLabelForChild(const IDataset &ds) {
    const std::string &id = ds.displayConfig().id;
    if (id == "metar_temp") return "METAR";
    if (id == "synop_temp") return "SYNOP";
    if (id == "noaa_ghcnh") return "GHCNh";
    if (id == "solar_ghi") return "Solar";
    if (id == "wind_100m") return "Wind";
    if (!ds.displayConfig().name.empty()) return ds.displayConfig().name;
    return id.empty() ? "Source" : id;
}

} // namespace

CompositeDataset::CompositeDataset(
    DatasetDisplayConfig cfg, std::vector<std::unique_ptr<IDataset>> children,
    double dedupRadiusKm)
    : cfg_(std::move(cfg)),
      children_(std::move(children)),
      dedupRadiusKm_(dedupRadiusKm) {
    childLabels_.reserve(children_.size());
    for (const auto &c : children_) {
        childLabels_.push_back(c ? defaultLabelForChild(*c) : "Source");
    }
}

CompositeDataset::CompositeDataset(
    DatasetDisplayConfig cfg, std::vector<std::unique_ptr<IDataset>> children,
    std::vector<std::string> childLabels, double dedupRadiusKm)
    : cfg_(std::move(cfg)),
      children_(std::move(children)),
      childLabels_(std::move(childLabels)),
      dedupRadiusKm_(dedupRadiusKm) {
    while (childLabels_.size() < children_.size()) {
        const auto &c = children_[childLabels_.size()];
        childLabels_.push_back(c ? defaultLabelForChild(*c) : "Source");
    }
}

bool CompositeDataset::fetchOrUpdate(const std::string &cacheDir) {
    if (children_.empty()) return false;

    // Fetch all child datasets concurrently (uint8_t avoids vector<bool> bit-packing data race)
    std::vector<uint8_t> okFlags(children_.size(), 0);
    std::vector<std::thread> threads;
    threads.reserve(children_.size());
    for (size_t i = 0; i < children_.size(); ++i) {
        threads.emplace_back([this, i, &cacheDir, &okFlags]() {
            if (children_[i]) {
                okFlags[i] = children_[i]->fetchOrUpdate(cacheDir) ? 1 : 0;
            }
        });
    }
    for (auto &t : threads) {
        if (t.joinable()) t.join();
    }

    points_.clear();
    {
        std::lock_guard<std::mutex> lock(ownerMutex_);
        stationOwner_.clear();
    }
    sourceSummary_.clear();

    const double radiusKm = std::max(0.0, dedupRadiusKm_);
    const double cellSize =
        std::max(1e-4, (radiusKm > 0.0 ? radiusKm : 2.0) / kEarthRadiusKm);

    auto cellOf = [cellSize](const Vec3d &p) -> CellKey {
        return {static_cast<int32_t>(std::floor(p.x / cellSize)),
                static_cast<int32_t>(std::floor(p.y / cellSize)),
                static_cast<int32_t>(std::floor(p.z / cellSize))};
    };

    std::vector<Vec3d> keptPos;
    std::vector<size_t> keptOwner;
    std::unordered_map<CellKey, std::vector<size_t>, CellKeyHash> spatialGrid;
    std::unordered_map<std::string, size_t> newOwners;
    std::vector<size_t> countsByChild(children_.size(), 0);

    size_t totalEstimate = 0;
    for (const auto &c : children_) {
        if (c) totalEstimate += c->points().size();
    }
    points_.reserve(totalEstimate);
    keptPos.reserve(totalEstimate);
    keptOwner.reserve(totalEstimate);
    spatialGrid.reserve(totalEstimate);
    newOwners.reserve(totalEstimate);

    for (size_t ci = 0; ci < children_.size(); ++ci) {
        if (!children_[ci]) continue;
        for (const auto &dp : children_[ci]->points()) {
            const Vec3d pos = latLonToSphere(dp.latDeg, dp.lonDeg);
            const CellKey ck = cellOf(pos);

            size_t dupIdx = points_.size();
            if (radiusKm > 0.0) {
                for (int dx = -1; dx <= 1 && dupIdx == points_.size(); ++dx) {
                    for (int dy = -1; dy <= 1 && dupIdx == points_.size();
                         ++dy) {
                        for (int dz = -1; dz <= 1; ++dz) {
                            const CellKey nk{ck.cx + dx, ck.cy + dy,
                                             ck.cz + dz};
                            const auto it = spatialGrid.find(nk);
                            if (it == spatialGrid.end()) continue;
                            for (size_t idx : it->second) {
                                if (chordDistKm(pos, keptPos[idx]) < radiusKm) {
                                    dupIdx = idx;
                                    break;
                                }
                            }
                            if (dupIdx != points_.size()) break;
                        }
                    }
                }
            }

            if (dupIdx < points_.size()) {
                // Enforce QualityTier priority; break ties by freshness (> 10 min newer).
                const bool higherTier =
                    dp.qualityTier > points_[dupIdx].qualityTier;
                const bool sameTierFresher =
                    (dp.qualityTier == points_[dupIdx].qualityTier) &&
                    (dp.timestampSec > points_[dupIdx].timestampSec + 600);
                if (higherTier || sameTierFresher) {
                    const size_t oldOwner = keptOwner[dupIdx];
                    if (countsByChild[oldOwner] > 0) --countsByChild[oldOwner];
                    newOwners.erase(points_[dupIdx].stationId);

                    points_[dupIdx] = dp;
                    keptPos[dupIdx] = pos;
                    keptOwner[dupIdx] = ci;
                    newOwners[dp.stationId] = ci;
                    ++countsByChild[ci];
                }
            } else {
                const size_t newIdx = points_.size();
                points_.push_back(dp);
                keptPos.push_back(pos);
                keptOwner.push_back(ci);
                newOwners[dp.stationId] = ci;
                spatialGrid[ck].push_back(newIdx);
                ++countsByChild[ci];
            }
        }
    }

    {
        std::lock_guard<std::mutex> lock(ownerMutex_);
        stationOwner_ = std::move(newOwners);
    }

    // Build sourceSummary_ e.g. "5137 METAR + 1045 SYNOP"
    for (size_t ci = 0; ci < children_.size(); ++ci) {
        if (countsByChild[ci] == 0) continue;
        if (!sourceSummary_.empty()) sourceSummary_ += " + ";
        sourceSummary_ +=
            std::to_string(countsByChild[ci]) + " " + childLabels_[ci];
    }

    return !points_.empty();
}

bool CompositeDataset::supportsHistory() const {
    for (const auto &c : children_) {
        if (c && c->supportsHistory()) return true;
    }
    return false;
}

bool CompositeDataset::fetchStationHistory(
    const std::vector<std::string> &stationIds, int64_t startUtc,
    int64_t endUtc, const std::string &cacheDir,
    std::vector<DataPoint> &outHistory,
    std::function<void(float)> progressCb) {
    outHistory.clear();
    if (stationIds.empty() || endUtc < startUtc || children_.empty()) {
        return false;
    }

    // Fallback child index (first child that supports history)
    size_t fallbackChild = children_.size();
    for (size_t i = 0; i < children_.size(); ++i) {
        if (children_[i] && children_[i]->supportsHistory()) {
            fallbackChild = i;
            break;
        }
    }
    if (fallbackChild == children_.size()) return false;

    std::vector<std::vector<std::string>> routed(children_.size());
    size_t totalRouted = 0;
    {
        std::lock_guard<std::mutex> lock(ownerMutex_);
        for (const auto &sid : stationIds) {
            size_t owner = fallbackChild;
            if (const auto it = stationOwner_.find(sid);
                it != stationOwner_.end()) {
                owner = it->second;
            }
            if (owner < children_.size() && children_[owner] &&
                children_[owner]->supportsHistory()) {
                routed[owner].push_back(sid);
                ++totalRouted;
            }
        }
    }

    if (totalRouted == 0) return false;

    size_t completedBefore = 0;
    for (size_t ci = 0; ci < children_.size(); ++ci) {
        if (routed[ci].empty()) continue;

        std::vector<DataPoint> childHist;
        const size_t groupSize = routed[ci].size();
        children_[ci]->fetchStationHistory(
            routed[ci], startUtc, endUtc, cacheDir, childHist,
            [&](float p) {
                if (progressCb) {
                    const float overall =
                        (static_cast<float>(completedBefore) +
                         p * static_cast<float>(groupSize)) /
                        static_cast<float>(totalRouted);
                    progressCb(std::clamp(overall, 0.0f, 1.0f));
                }
            });

        outHistory.insert(outHistory.end(),
                          std::make_move_iterator(childHist.begin()),
                          std::make_move_iterator(childHist.end()));
        completedBefore += groupSize;
    }

    if (progressCb) progressCb(1.0f);

    std::sort(outHistory.begin(), outHistory.end(),
              [](const DataPoint &a, const DataPoint &b) {
                  if (a.timestampSec != b.timestampSec) {
                      return a.timestampSec < b.timestampSec;
                  }
                  return a.stationId < b.stationId;
              });

    return !outHistory.empty();
}

bool CompositeDataset::supportsViewportRefinement() const {
    for (const auto &c : children_) {
        if (c && c->supportsViewportRefinement()) return true;
    }
    return false;
}

bool CompositeDataset::fetchViewportGrid(double minLat, double maxLat,
                                         double minLon, double maxLon,
                                         const std::string &cacheDir,
                                         std::vector<DataPoint> &outPoints) {
    outPoints.clear();
    if (children_.empty()) return false;

    const double radiusKm = std::max(0.0, dedupRadiusKm_);
    const double cellSize =
        std::max(1e-4, (radiusKm > 0.0 ? radiusKm : 2.0) / kEarthRadiusKm);

    auto cellOf = [cellSize](const Vec3d &p) -> CellKey {
        return {static_cast<int32_t>(std::floor(p.x / cellSize)),
                static_cast<int32_t>(std::floor(p.y / cellSize)),
                static_cast<int32_t>(std::floor(p.z / cellSize))};
    };

    // Index existing composite points in/near the requested viewport for fast
    // deduplication against incoming viewport points.
    std::vector<Vec3d> existingPos;
    std::unordered_map<CellKey, std::vector<size_t>, CellKeyHash> spatialGrid;
    const double latPad = std::max(0.1, radiusKm / 111.0 + 0.05);
    const double lonPad = std::max(0.2, radiusKm / 50.0 + 0.1);
    for (const auto &p : points_) {
        if (p.latDeg >= minLat - latPad && p.latDeg <= maxLat + latPad &&
            p.lonDeg >= minLon - lonPad && p.lonDeg <= maxLon + lonPad) {
            const Vec3d pos = latLonToSphere(p.latDeg, p.lonDeg);
            const size_t idx = existingPos.size();
            existingPos.push_back(pos);
            spatialGrid[cellOf(pos)].push_back(idx);
        }
    }

    std::vector<std::pair<std::string, size_t>> newOwners;
    for (size_t ci = 0; ci < children_.size(); ++ci) {
        if (!children_[ci] || !children_[ci]->supportsViewportRefinement()) {
            continue;
        }
        std::vector<DataPoint> childPts;
        if (!children_[ci]->fetchViewportGrid(minLat, maxLat, minLon, maxLon,
                                              cacheDir, childPts)) {
            continue;
        }

        for (auto &dp : childPts) {
            const Vec3d pos = latLonToSphere(dp.latDeg, dp.lonDeg);
            const CellKey ck = cellOf(pos);

            bool duplicate = false;
            if (radiusKm > 0.0) {
                for (int dx = -1; dx <= 1 && !duplicate; ++dx) {
                    for (int dy = -1; dy <= 1 && !duplicate; ++dy) {
                        for (int dz = -1; dz <= 1; ++dz) {
                            const CellKey nk{ck.cx + dx, ck.cy + dy,
                                             ck.cz + dz};
                            const auto it = spatialGrid.find(nk);
                            if (it == spatialGrid.end()) continue;
                            for (size_t idx : it->second) {
                                if (chordDistKm(pos, existingPos[idx]) <
                                    radiusKm) {
                                    duplicate = true;
                                    break;
                                }
                            }
                            if (duplicate) break;
                        }
                    }
                }
            }

            if (!duplicate) {
                const size_t idx = existingPos.size();
                existingPos.push_back(pos);
                spatialGrid[ck].push_back(idx);
                newOwners.emplace_back(dp.stationId, ci);
                outPoints.push_back(std::move(dp));
            }
        }
    }

    if (!newOwners.empty()) {
        std::lock_guard<std::mutex> lock(ownerMutex_);
        for (const auto &kv : newOwners) {
            stationOwner_[kv.first] = kv.second;
        }
    }

    return !outPoints.empty();
}
