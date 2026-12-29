#include "station_catalog.hpp"

#include "http_utils.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <sstream>
#include <unordered_set>

namespace fs = std::filesystem;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDegToRad = kPi / 180.0;

} // namespace

void StationCatalog::clear() {
    std::lock_guard<std::mutex> lock(mutex_);
    entries_.clear();
    idToIndex_.clear();
    kdTree_.clear();
    indexBuilt_ = false;
}

void StationCatalog::upsertEntries(const std::vector<CatalogEntry> &entries) {
    std::lock_guard<std::mutex> lock(mutex_);
    for (const auto &e : entries) {
        if (e.stationId.empty()) continue;
        const std::string key = e.providerName + "|" + e.stationId;
        const auto it = idToIndex_.find(key);
        if (it != idToIndex_.end()) {
            auto &dst = entries_[it->second];
            dst.latDeg = e.latDeg;
            dst.lonDeg = e.lonDeg;
            dst.elevationM = e.elevationM;
            dst.reportedVars = dst.reportedVars | e.reportedVars;
            dst.lastActiveUtc = std::max(dst.lastActiveUtc, e.lastActiveUtc);
            if (e.qualityTier > dst.qualityTier) {
                dst.qualityTier = e.qualityTier;
            }
        } else {
            idToIndex_[key] = entries_.size();
            entries_.push_back(e);
        }
    }
    indexBuilt_ = false;
}

void StationCatalog::rebuildIndex() {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<glm::dvec3> pts;
    pts.reserve(entries_.size());
    for (const auto &e : entries_) {
        pts.push_back(kriging_math::latLonToUnitSphere(e.latDeg, e.lonDeg));
    }
    kdTree_.build(pts);
    indexBuilt_ = true;
}

size_t StationCatalog::size() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return entries_.size();
}

bool StationCatalog::saveToDisk(const std::string &path) const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::ostringstream oss;
    oss << "STATION_CATALOG_V1\n";
    for (const auto &e : entries_) {
        oss << e.stationId << '\t' << e.providerName << '\t' << e.latDeg << '\t'
            << e.lonDeg << '\t' << e.elevationM << '\t'
            << static_cast<uint16_t>(e.reportedVars) << '\t' << e.lastActiveUtc
            << '\t' << static_cast<int>(e.qualityTier) << '\n';
    }
    return http_utils::writeFileStringAtomic(path, oss.str());
}

bool StationCatalog::loadFromDisk(const std::string &path, int maxAgeSec) {
    std::error_code ec;
    if (!fs::exists(path, ec)) return false;
    if (maxAgeSec > 0) {
        const auto mtime = fs::last_write_time(path, ec);
        if (!ec) {
            const auto age = std::chrono::duration_cast<std::chrono::seconds>(
                                 fs::file_time_type::clock::now() - mtime)
                                 .count();
            if (age < 0 || age >= maxAgeSec) return false;
        }
    }

    std::string raw;
    if (!http_utils::readFileString(path, raw)) return false;

    std::istringstream iss(raw);
    std::string header;
    if (!std::getline(iss, header) || header != "STATION_CATALOG_V1") {
        return false;
    }

    std::vector<CatalogEntry> loaded;
    std::string line;
    while (std::getline(iss, line)) {
        if (line.empty()) continue;
        std::istringstream ls(line);
        std::string sid, pname;
        double lat = 0.0, lon = 0.0, elev = 0.0;
        uint16_t vars = 0;
        int64_t active = 0;
        int qt = 2;
        if (std::getline(ls, sid, '\t') && std::getline(ls, pname, '\t') &&
            (ls >> lat) && ls.ignore(1) && (ls >> lon) && ls.ignore(1) &&
            (ls >> elev) && ls.ignore(1) && (ls >> vars) && ls.ignore(1) &&
            (ls >> active) && ls.ignore(1) && (ls >> qt)) {
            CatalogEntry e;
            e.stationId = std::move(sid);
            e.providerName = std::move(pname);
            e.latDeg = lat;
            e.lonDeg = lon;
            e.elevationM = elev;
            e.reportedVars = static_cast<VarMask>(vars);
            e.lastActiveUtc = active;
            e.qualityTier = static_cast<QualityTier>(std::clamp(qt, 0, 3));
            loaded.push_back(std::move(e));
        }
    }

    clear();
    upsertEntries(loaded);
    rebuildIndex();
    return !loaded.empty();
}

int StationCatalog::angularSector(double targetLatDeg, double targetLonDeg,
                                  double candLatDeg, double candLonDeg,
                                  int numSectors) {
    const double dLat = candLatDeg - targetLatDeg;
    const double cosLat =
        std::max(0.15, std::cos(targetLatDeg * kDegToRad));
    const double dLon = (candLonDeg - targetLonDeg) * cosLat;
    double angle = std::atan2(dLon, dLat); // [-pi, pi]
    if (angle < 0.0) angle += 2.0 * kPi;
    const int sec =
        static_cast<int>(std::floor((angle / (2.0 * kPi)) * numSectors));
    return std::clamp(sec, 0, numSectors - 1);
}

std::vector<CatalogEntry> StationCatalog::queryDiverseKnn(
    double latDeg, double lonDeg, WeatherVar var, int k, double maxRadiusKm,
    int64_t minActiveUtc) const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<CatalogEntry> result;
    if (entries_.empty() || k <= 0) return result;

    if (!indexBuilt_) {
        return result;
    }

    struct Candidate {
        size_t idx{0};
        double distKm{0.0};
        int sector{0};
    };
    const int numSectors = (k >= 8) ? 8 : 4;
    std::vector<Candidate> valid;

    // Expand K-NN pool progressively so sparse variables (e.g. SolarGhi) are
    // not starved by dense nearby stations that only report Temperature.
    int poolK = std::min<int>(static_cast<int>(entries_.size()),
                              std::max(k * 6, 48));
    while (true) {
        const auto neighbors = kdTree_.knnQueryLatLon(latDeg, lonDeg, poolK);
        valid.clear();
        valid.reserve(neighbors.size());
        bool beyondRadius = false;
        for (const auto &nb : neighbors) {
            if (nb.distanceKm > maxRadiusKm) {
                beyondRadius = true;
                continue;
            }
            const auto &e = entries_[nb.index];
            if (!hasVar(e.reportedVars, var)) continue;
            if (minActiveUtc > 0 && e.lastActiveUtc < minActiveUtc) continue;
            valid.push_back({nb.index, nb.distanceKm,
                             angularSector(latDeg, lonDeg, e.latDeg, e.lonDeg,
                                           numSectors)});
        }
        if (static_cast<int>(valid.size()) >= k * 2 || beyondRadius ||
            poolK >= static_cast<int>(entries_.size())) {
            break;
        }
        poolK = std::min<int>(static_cast<int>(entries_.size()), poolK * 4);
    }

    if (valid.empty()) return result;

    std::vector<bool> used(valid.size(), false);
    result.reserve(static_cast<size_t>(k));

    // Pass 1: pick the closest candidate in each occupied angular sector.
    for (int s = 0; s < numSectors && static_cast<int>(result.size()) < k;
         ++s) {
        for (size_t i = 0; i < valid.size(); ++i) {
            if (!used[i] && valid[i].sector == s) {
                used[i] = true;
                result.push_back(entries_[valid[i].idx]);
                break;
            }
        }
    }

    // Pass 2: fill remaining slots by ascending distance.
    for (size_t i = 0; i < valid.size() && static_cast<int>(result.size()) < k;
         ++i) {
        if (!used[i]) {
            used[i] = true;
            result.push_back(entries_[valid[i].idx]);
        }
    }

    return result;
}

bool StationCatalog::fetchWithBackfill(double latDeg, double lonDeg,
                                       WeatherVar var, int k,
                                       double maxRadiusKm, int64_t minActiveUtc,
                                       const FetchBatchFn &fetchFn,
                                       std::vector<StationObs> &outObs) const {
    outObs.clear();
    if (k <= 0 || !fetchFn) return false;

    const auto pool = queryDiverseKnn(latDeg, lonDeg, var, k * 3, maxRadiusKm,
                                      minActiveUtc);
    if (pool.empty()) return false;

    auto isValidForVar = [var](const StationObs &obs) {
        switch (var) {
        case WeatherVar::Temperature:
            return obs.tempC.has_value() && std::isfinite(*obs.tempC);
        case WeatherVar::SolarGhi:
            return obs.solarWm2.has_value() && std::isfinite(*obs.solarWm2);
        case WeatherVar::WindSpeed:
            return obs.windSpeedMs.has_value() &&
                   std::isfinite(*obs.windSpeedMs);
        case WeatherVar::Pressure:
            return obs.pressureHpa.has_value() &&
                   std::isfinite(*obs.pressureHpa);
        case WeatherVar::Humidity:
            return obs.humidityPct.has_value() &&
                   std::isfinite(*obs.humidityPct);
        case WeatherVar::Precip:
            return obs.precipMmH.has_value() && std::isfinite(*obs.precipMmH);
        }
        return false;
    };

    std::unordered_set<std::string> attempted;
    size_t cursor = 0;
    for (int round = 0;
         round < 3 && static_cast<int>(outObs.size()) < k &&
         cursor < pool.size();
         ++round) {
        const int needed = k - static_cast<int>(outObs.size());
        std::vector<CatalogEntry> batch;
        while (cursor < pool.size() &&
               static_cast<int>(batch.size()) < needed) {
            const auto &cand = pool[cursor++];
            const std::string key = cand.providerName + "|" + cand.stationId;
            if (attempted.insert(key).second) {
                batch.push_back(cand);
            }
        }
        if (batch.empty()) break;

        std::vector<StationObs> fetched;
        fetchFn(batch, fetched);
        for (auto &obs : fetched) {
            if (isValidForVar(obs)) {
                outObs.push_back(std::move(obs));
            }
        }
    }

    return !outObs.empty();
}
