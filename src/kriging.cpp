#include "kriging.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numeric>
#include <random>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kSqrt3 = 1.73205080756887729353;
constexpr double kZ95 = 1.95996398454005423552;
constexpr size_t kKdLeafSize = 16;

inline double vecAxis(const glm::dvec3 &v, int axis) {
    if (axis == 0) {
        return v.x;
    }
    if (axis == 1) {
        return v.y;
    }
    return v.z;
}

inline double distSq3(const glm::dvec3 &a, const glm::dvec3 &b) {
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    const double dz = a.z - b.z;
    return dx * dx + dy * dy + dz * dz;
}

// Cholesky factorization of symmetric n x n matrix A (row-major) into lower
// triangular L such that A = L * L^T. Returns false if not positive-definite.
bool choleskyDecompose(const std::vector<double> &A, size_t n,
                       std::vector<double> &L) {
    L.assign(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            double sum = A[i * n + j];
            for (size_t k = 0; k < j; ++k) {
                sum -= L[i * n + k] * L[j * n + k];
            }
            if (i == j) {
                if (!(sum > 0.0) || !std::isfinite(sum)) {
                    return false;
                }
                L[i * n + j] = std::sqrt(sum);
            } else {
                L[i * n + j] = sum / L[j * n + j];
            }
        }
    }
    return true;
}

// Solve L * y = b for lower-triangular L (n x n, row-major).
void solveLower(const std::vector<double> &L, size_t n,
                const std::vector<double> &b, std::vector<double> &y) {
    y.resize(n);
    for (size_t i = 0; i < n; ++i) {
        double sum = b[i];
        for (size_t k = 0; k < i; ++k) {
            sum -= L[i * n + k] * y[k];
        }
        y[i] = sum / L[i * n + i];
    }
}

// Solve L^T * x = y for lower-triangular L (n x n, row-major).
void solveUpperTranspose(const std::vector<double> &L, size_t n,
                         const std::vector<double> &y,
                         std::vector<double> &x) {
    x.resize(n);
    for (size_t idx = n; idx-- > 0;) {
        double sum = y[idx];
        for (size_t k = idx + 1; k < n; ++k) {
            sum -= L[k * n + idx] * x[k];
        }
        x[idx] = sum / L[idx * n + idx];
    }
}

void fitLatBaselineOnSamples(const std::vector<KrigingSample> &samples,
                             const ElevationPrior &elevPrior, double &outA,
                             double &outB) {
    outA = 0.0;
    outB = 0.0;
    if (samples.empty()) {
        return;
    }

    const size_t n = samples.size();
    double sumX = 0.0;
    double sumY = 0.0;
    for (const auto &s : samples) {
        const double elevKm = s.elevationM * 1e-3;
        const double ySea =
            s.value - (elevPrior.enabled ? elevPrior.priorSlopePerKm * elevKm
                                         : 0.0);
        const double x = std::cos(s.latDeg * kDegToRad);
        sumX += x;
        sumY += ySea;
    }

    const double meanX = sumX / static_cast<double>(n);
    const double meanY = sumY / static_cast<double>(n);

    if (!elevPrior.useLatitudeBaseline || n < 3) {
        outA = meanY;
        outB = 0.0;
        return;
    }

    double sxx = 0.0;
    double sxy = 0.0;
    for (const auto &s : samples) {
        const double elevKm = s.elevationM * 1e-3;
        const double ySea =
            s.value - (elevPrior.enabled ? elevPrior.priorSlopePerKm * elevKm
                                         : 0.0);
        const double dx = std::cos(s.latDeg * kDegToRad) - meanX;
        const double dy = ySea - meanY;
        sxx += dx * dx;
        sxy += dx * dy;
    }

    if (sxx < 1e-8) {
        outA = meanY;
        outB = 0.0;
        return;
    }

    outB = sxy / sxx;
    outA = meanY - outB * meanX;
}

// Add exact Bayesian Universal Kriging marginal covariance H_tilde * B * H_tilde^T
// for any active extra microclimate covariates (centered per column).
// Preserves strict positive semi-definiteness and leaves dK/d(theta) unchanged.
void addExtraCovariateMarginalCovariance(
    std::vector<double> &K, size_t n,
    const std::vector<KrigingSample> &samples,
    const std::vector<size_t> &subIdx, const ElevationPrior &elevPrior) {
    const uint8_t nCov =
        std::min<uint8_t>(elevPrior.numCovariates, kMaxExtraCovariates);
    if (nCov == 0 || n == 0) {
        return;
    }

    std::vector<double> col(n, 0.0);
    for (uint8_t c = 0; c < nCov; ++c) {
        const double priorStd = elevPrior.covariatePriorStd[c];
        if (!(priorStd > 0.0) || !std::isfinite(priorStd)) {
            continue;
        }
        double meanC = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const auto &s = samples[subIdx[i]];
            const double v = (c < s.numCovariates &&
                              std::isfinite(s.covariates[c]))
                                 ? s.covariates[c]
                                 : 0.0;
            col[i] = v;
            meanC += v;
        }
        meanC /= static_cast<double>(n);
        double normSq = 0.0;
        for (size_t i = 0; i < n; ++i) {
            col[i] -= meanC;
            normSq += col[i] * col[i];
        }
        if (normSq <= 1e-18) {
            continue;
        }
        const double sigma2 = priorStd * priorStd;
        for (size_t i = 0; i < n; ++i) {
            const double si = sigma2 * col[i];
            K[i * n + i] += si * col[i];
            for (size_t j = i + 1; j < n; ++j) {
                const double add = si * col[j];
                K[i * n + j] += add;
                K[j * n + i] += add;
            }
        }
    }
}

} // namespace

namespace kriging_math {

glm::dvec3 latLonToUnitSphere(double latDeg, double lonDeg) {
    const double latRad = latDeg * kDegToRad;
    const double lonRad = lonDeg * kDegToRad;
    const double cosLat = std::cos(latRad);
    return glm::dvec3(cosLat * std::cos(lonRad), std::sin(latRad),
                      -cosLat * std::sin(lonRad));
}

double chordalDistance(const glm::dvec3 &a, const glm::dvec3 &b) {
    return std::sqrt(distSq3(a, b));
}

double chordalDistanceKm(const glm::dvec3 &a, const glm::dvec3 &b) {
    return kEarthRadiusKm * chordalDistance(a, b);
}

double greatCircleDistanceKm(const glm::dvec3 &a, const glm::dvec3 &b) {
    const double r = chordalDistance(a, b);
    const double halfChord = std::clamp(0.5 * r, 0.0, 1.0);
    return kEarthRadiusKm * 2.0 * std::asin(halfChord);
}

double evaluateKernel(KernelType kernel, double u) {
    if (u <= 0.0) {
        return 1.0;
    }
    switch (kernel) {
    case KernelType::Matern32: {
        const double x = kSqrt3 * u;
        return (1.0 + x) * std::exp(-x);
    }
    case KernelType::Exponential:
        return std::exp(-u);
    case KernelType::Spherical:
        if (u >= 1.0) {
            return 0.0;
        }
        return 1.0 - 1.5 * u + 0.5 * u * u * u;
    }
    return std::exp(-u);
}

} // namespace kriging_math

// ============================================================================
// SphereKDTree
// ============================================================================

void SphereKDTree::clear() {
    items_.clear();
    nodes_.clear();
    root_ = -1;
}

void SphereKDTree::build(const std::vector<glm::dvec3> &points) {
    clear();
    if (points.empty()) {
        return;
    }

    items_.resize(points.size());
    for (size_t i = 0; i < points.size(); ++i) {
        items_[i] = Item{points[i], i};
    }

    nodes_.reserve((points.size() / kKdLeafSize) * 2 + 4);
    root_ = buildRecursive(0, items_.size());
}

int SphereKDTree::buildRecursive(size_t begin, size_t end) {
    const int nodeIdx = static_cast<int>(nodes_.size());
    nodes_.push_back(Node{});

    const size_t count = end - begin;
    if (count <= kKdLeafSize) {
        nodes_[nodeIdx].splitAxis = -1;
        nodes_[nodeIdx].begin = begin;
        nodes_[nodeIdx].end = end;
        return nodeIdx;
    }

    glm::dvec3 minP = items_[begin].pos;
    glm::dvec3 maxP = items_[begin].pos;
    for (size_t i = begin + 1; i < end; ++i) {
        const auto &p = items_[i].pos;
        minP.x = std::min(minP.x, p.x);
        minP.y = std::min(minP.y, p.y);
        minP.z = std::min(minP.z, p.z);
        maxP.x = std::max(maxP.x, p.x);
        maxP.y = std::max(maxP.y, p.y);
        maxP.z = std::max(maxP.z, p.z);
    }

    const glm::dvec3 span = maxP - minP;
    int axis = 0;
    if (span.y > span.x && span.y >= span.z) {
        axis = 1;
    } else if (span.z > span.x && span.z > span.y) {
        axis = 2;
    }

    const size_t mid = begin + count / 2;
    std::nth_element(items_.begin() + static_cast<std::ptrdiff_t>(begin),
                     items_.begin() + static_cast<std::ptrdiff_t>(mid),
                     items_.begin() + static_cast<std::ptrdiff_t>(end),
                     [axis](const Item &a, const Item &b) {
                         return vecAxis(a.pos, axis) < vecAxis(b.pos, axis);
                     });

    const double splitVal = vecAxis(items_[mid].pos, axis);
    const int leftChild = buildRecursive(begin, mid);
    const int rightChild = buildRecursive(mid, end);

    nodes_[nodeIdx].splitAxis = axis;
    nodes_[nodeIdx].splitVal = splitVal;
    nodes_[nodeIdx].left = leftChild;
    nodes_[nodeIdx].right = rightChild;
    nodes_[nodeIdx].begin = begin;
    nodes_[nodeIdx].end = end;
    return nodeIdx;
}

std::vector<SphereKDTree::Neighbor>
SphereKDTree::knnQuery(const glm::dvec3 &queryPoint, int k) const {
    std::vector<Neighbor> result;
    if (root_ < 0 || k <= 0 || items_.empty()) {
        return result;
    }

    const size_t kTarget =
        std::min(static_cast<size_t>(k), items_.size());

    struct HeapEntry {
        double distSq;
        size_t originalIndex;
        bool operator<(const HeapEntry &other) const {
            return distSq < other.distSq; // max-heap by distSq
        }
    };

    std::vector<HeapEntry> heap;
    heap.reserve(kTarget + 1);

    // Explicit stack traversal for speed and zero recursion overhead.
    struct StackFrame {
        int nodeIdx;
        double minPossibleDistSq;
    };
    StackFrame stack[64];
    int stackTop = 0;
    stack[stackTop++] = StackFrame{root_, 0.0};

    while (stackTop > 0) {
        const StackFrame frame = stack[--stackTop];
        if (heap.size() == kTarget &&
            frame.minPossibleDistSq >= heap.front().distSq) {
            continue;
        }

        const Node &node = nodes_[frame.nodeIdx];
        if (node.splitAxis < 0) {
            for (size_t i = node.begin; i < node.end; ++i) {
                const double d2 = distSq3(queryPoint, items_[i].pos);
                if (heap.size() < kTarget) {
                    heap.push_back(HeapEntry{d2, items_[i].originalIndex});
                    std::push_heap(heap.begin(), heap.end());
                } else if (d2 < heap.front().distSq) {
                    std::pop_heap(heap.begin(), heap.end());
                    heap.back() = HeapEntry{d2, items_[i].originalIndex};
                    std::push_heap(heap.begin(), heap.end());
                }
            }
            continue;
        }

        const double diff = vecAxis(queryPoint, node.splitAxis) - node.splitVal;
        const double diffSq = diff * diff;
        const int nearChild = (diff <= 0.0) ? node.left : node.right;
        const int farChild = (diff <= 0.0) ? node.right : node.left;

        // Push far child first so near child is popped first.
        if (farChild >= 0 &&
            (heap.size() < kTarget || diffSq < heap.front().distSq)) {
            if (stackTop < 64) {
                stack[stackTop++] = StackFrame{farChild, diffSq};
            }
        }
        if (nearChild >= 0 && stackTop < 64) {
            stack[stackTop++] = StackFrame{nearChild, 0.0};
        }
    }

    std::sort(heap.begin(), heap.end(),
              [](const HeapEntry &a, const HeapEntry &b) {
                  if (a.distSq != b.distSq) {
                      return a.distSq < b.distSq;
                  }
                  return a.originalIndex < b.originalIndex;
              });

    result.reserve(heap.size());
    for (const auto &entry : heap) {
        const double chord = std::sqrt(std::max(0.0, entry.distSq));
        const double halfChord = std::clamp(0.5 * chord, 0.0, 1.0);
        const double arcKm =
            kriging_math::kEarthRadiusKm * 2.0 * std::asin(halfChord);
        result.push_back(Neighbor{entry.originalIndex, chord, arcKm});
    }
    return result;
}

std::vector<SphereKDTree::Neighbor>
SphereKDTree::knnQueryLatLon(double latDeg, double lonDeg, int k) const {
    return knnQuery(kriging_math::latLonToUnitSphere(latDeg, lonDeg), k);
}

size_t SphereKDTree::knnQueryIndicesRadius(const glm::dvec3 &queryPoint, int k,
                                           double maxChordSq,
                                           size_t *outIndices) const {
    if (root_ < 0 || k <= 0 || items_.empty() || outIndices == nullptr ||
        maxChordSq < 0.0) {
        return 0;
    }

    const size_t kTarget =
        std::min<size_t>(std::min<size_t>(static_cast<size_t>(k), 32),
                         items_.size());

    struct HeapEntry {
        double distSq;
        size_t originalIndex;
        bool operator<(const HeapEntry &other) const {
            return distSq < other.distSq; // max-heap by distSq
        }
    };

    HeapEntry heap[32];
    size_t heapSize = 0;

    struct StackFrame {
        int nodeIdx;
        double minPossibleDistSq;
    };
    StackFrame stack[64];
    int stackTop = 0;
    stack[stackTop++] = StackFrame{root_, 0.0};

    while (stackTop > 0) {
        const StackFrame frame = stack[--stackTop];
        const double limitSq =
            (heapSize == kTarget) ? heap[0].distSq : maxChordSq;
        if (frame.minPossibleDistSq > limitSq) {
            continue;
        }

        const Node &node = nodes_[frame.nodeIdx];
        if (node.splitAxis < 0) {
            for (size_t i = node.begin; i < node.end; ++i) {
                const double d2 = distSq3(queryPoint, items_[i].pos);
                if (d2 > maxChordSq) {
                    continue;
                }
                if (heapSize < kTarget) {
                    heap[heapSize++] = HeapEntry{d2, items_[i].originalIndex};
                    std::push_heap(heap, heap + heapSize);
                } else if (d2 < heap[0].distSq) {
                    std::pop_heap(heap, heap + heapSize);
                    heap[heapSize - 1] = HeapEntry{d2, items_[i].originalIndex};
                    std::push_heap(heap, heap + heapSize);
                }
            }
            continue;
        }

        const double diff = vecAxis(queryPoint, node.splitAxis) - node.splitVal;
        const double diffSq = diff * diff;
        const int nearChild = (diff <= 0.0) ? node.left : node.right;
        const int farChild = (diff <= 0.0) ? node.right : node.left;

        const double curLimitSq =
            (heapSize == kTarget) ? heap[0].distSq : maxChordSq;
        if (farChild >= 0 && diffSq <= curLimitSq && stackTop < 64) {
            stack[stackTop++] = StackFrame{farChild, diffSq};
        }
        if (nearChild >= 0 && stackTop < 64) {
            stack[stackTop++] = StackFrame{nearChild, 0.0};
        }
    }

    for (size_t i = 0; i < heapSize; ++i) {
        outIndices[i] = heap[i].originalIndex;
    }
    return heapSize;
}

// ============================================================================
// LocalKriging
// ============================================================================

void LocalKriging::build(const std::vector<KrigingSample> &samples,
                         const VariogramParams &params,
                         const ElevationPrior &elevPrior) {
    samples_.clear();
    samples_.reserve(samples.size());
    for (const auto &s : samples) {
        if (std::isfinite(s.latDeg) && std::isfinite(s.lonDeg) &&
            std::isfinite(s.elevationM) && std::isfinite(s.value)) {
            KrigingSample clean = s;
            if (!std::isfinite(clean.noiseVar) || clean.noiseVar < 0.0) {
                clean.noiseVar = 0.0;
            }
            samples_.push_back(std::move(clean));
        }
    }
    params_ = params;
    elevPrior_ = elevPrior;
    unitPoints_.clear();
    residuals_.clear();
    kdTree_.clear();
    baseA_ = 0.0;
    baseB_ = 0.0;
    conformalScale_ = 1.0;
    built_ = false;

    if (samples_.empty()) {
        return;
    }

    unitPoints_.resize(samples_.size());
    for (size_t i = 0; i < samples_.size(); ++i) {
        unitPoints_[i] = kriging_math::latLonToUnitSphere(samples_[i].latDeg,
                                                          samples_[i].lonDeg);
    }

    kdTree_.build(unitPoints_);
    fitBaseline();
    built_ = true;
}

void LocalKriging::setVariogramParams(const VariogramParams &params) {
    params_ = params;
}

void LocalKriging::setConformalScale(double scale) {
    conformalScale_ =
        std::isfinite(scale) ? std::clamp(scale, 0.55, 1.50) : 1.0;
}

void LocalKriging::setElevationPrior(const ElevationPrior &elevPrior) {
    elevPrior_ = elevPrior;
    if (!samples_.empty()) {
        fitBaseline();
    }
}

void LocalKriging::setAdvectionVelocity(const AdvectionVelocity &adv) {
    advection_ = adv;
    advectionV3DKmH_ = advection::advectionVelocity3DKmH(adv);
}

void LocalKriging::fitBaseline() {
    fitLatBaselineOnSamples(samples_, elevPrior_, baseA_, baseB_);
    residuals_.resize(samples_.size());
    for (size_t i = 0; i < samples_.size(); ++i) {
        residuals_[i] =
            samples_[i].value -
            evaluateBaseline(samples_[i].latDeg, samples_[i].elevationM, baseA_,
                             baseB_);
    }
}

double LocalKriging::evaluateBaseline(double latDeg, double elevationM,
                                      double a, double b) const {
    double val = a;
    if (elevPrior_.useLatitudeBaseline) {
        val += b * std::cos(latDeg * kDegToRad);
    }
    if (elevPrior_.enabled) {
        val += elevPrior_.priorSlopePerKm * (elevationM * 1e-3);
    }
    return val;
}

VariogramParams LocalKriging::fitVariogram() {
    if (!built_ || samples_.size() < 5) {
        return params_;
    }

    const size_t n = samples_.size();
    const size_t totalPairs = (n * (n - 1)) / 2;
    constexpr size_t kMaxSampledPairs = 25000;

    struct PairStat {
        double distKm;
        double semiVar;
    };
    std::vector<PairStat> pairs;

    if (totalPairs <= kMaxSampledPairs) {
        pairs.reserve(totalPairs);
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = i + 1; j < n; ++j) {
                const double dKm = kriging_math::chordalDistanceKm(
                    unitPoints_[i], unitPoints_[j]);
                const double diff = residuals_[i] - residuals_[j];
                pairs.push_back(PairStat{dKm, 0.5 * diff * diff});
            }
        }
    } else {
        pairs.reserve(kMaxSampledPairs);
        std::mt19937_64 rng(42ULL);
        std::uniform_int_distribution<size_t> distIdx(0, n - 1);
        for (size_t p = 0; p < kMaxSampledPairs; ++p) {
            const size_t i = distIdx(rng);
            size_t j = distIdx(rng);
            if (i == j) {
                j = (j + 1) % n;
            }
            const double dKm = kriging_math::chordalDistanceKm(unitPoints_[i],
                                                               unitPoints_[j]);
            const double diff = residuals_[i] - residuals_[j];
            pairs.push_back(PairStat{dKm, 0.5 * diff * diff});
        }
    }

    if (pairs.empty()) {
        return params_;
    }

    // Compute empirical variance of residuals for fallback/sanity bounds.
    double meanR = 0.0;
    for (double r : residuals_) {
        meanR += r;
    }
    meanR /= static_cast<double>(n);
    double varR = 0.0;
    for (double r : residuals_) {
        const double d = r - meanR;
        varR += d * d;
    }
    varR /= static_cast<double>(std::max<size_t>(1, n - 1));
    if (varR < 1e-8) {
        params_.nugget = 0.0;
        params_.sill = 1e-4;
        return params_;
    }

    // Determine max lag distance (up to 2500 km or 60th percentile of pair
    // distances).
    std::vector<double> dists;
    dists.reserve(pairs.size());
    for (const auto &ps : pairs) {
        if (ps.distKm > 1e-6) {
            dists.push_back(ps.distKm);
        }
    }
    if (dists.empty()) {
        return params_;
    }
    const size_t p60Idx =
        std::min(dists.size() - 1, (dists.size() * 60) / 100);
    std::nth_element(dists.begin(),
                     dists.begin() + static_cast<std::ptrdiff_t>(p60Idx),
                     dists.end());
    const double maxLagKm = std::clamp(dists[p60Idx], 50.0, 2500.0);

    constexpr int kNumBins = 18;
    const double binWidth = maxLagKm / static_cast<double>(kNumBins);

    struct Bin {
        double sumDist{0.0};
        double sumGamma{0.0};
        size_t count{0};
    };
    std::vector<Bin> bins(kNumBins);

    for (const auto &ps : pairs) {
        if (ps.distKm <= 0.0 || ps.distKm >= maxLagKm) {
            continue;
        }
        int b = static_cast<int>(ps.distKm / binWidth);
        b = std::clamp(b, 0, kNumBins - 1);
        bins[b].sumDist += ps.distKm;
        bins[b].sumGamma += ps.semiVar;
        bins[b].count++;
    }

    struct ActiveBin {
        double d;
        double gamma;
        double weight;
    };
    std::vector<ActiveBin> active;
    active.reserve(kNumBins);
    for (const auto &b : bins) {
        if (b.count >= 5) {
            const double avgD = b.sumDist / static_cast<double>(b.count);
            const double avgG = b.sumGamma / static_cast<double>(b.count);
            // Cressie-style weight favoring well-populated near-range bins.
            const double w =
                static_cast<double>(b.count) / std::max(avgD, 10.0);
            active.push_back(ActiveBin{avgD, avgG, w});
        }
    }

    if (active.size() < 3) {
        params_.sill = std::max(1e-4, 0.85 * varR);
        params_.nugget = std::max(0.0, 0.15 * varR);
        return params_;
    }

    // For a fixed rangeKm, gamma(d) = nugget + sill * (1 - k(d / rangeKm))
    // is linear in (nugget >= 0, sill > 0). Solve weighted NNLS in closed form.
    auto fitNuggetSill = [&](double rangeKm, double &outNugget, double &outSill,
                             double &outLoss) {
        double s00 = 0.0;
        double s01 = 0.0;
        double s11 = 0.0;
        double rhs0 = 0.0;
        double rhs1 = 0.0;

        for (const auto &ab : active) {
            const double g =
                1.0 - kriging_math::evaluateKernel(params_.kernel,
                                                   ab.d / rangeKm);
            s00 += ab.weight;
            s01 += ab.weight * g;
            s11 += ab.weight * g * g;
            rhs0 += ab.weight * ab.gamma;
            rhs1 += ab.weight * g * ab.gamma;
        }

        double nug = 0.0;
        double sil = varR;
        const double det = s00 * s11 - s01 * s01;
        if (det > 1e-12) {
            nug = (s11 * rhs0 - s01 * rhs1) / det;
            sil = (-s01 * rhs0 + s00 * rhs1) / det;
        }

        // Enforce non-negativity constraints (active-set 2D NNLS).
        if (nug < 0.0) {
            nug = 0.0;
            sil = (s11 > 1e-12) ? (rhs1 / s11) : varR;
        }
        if (sil < 1e-4) {
            sil = 1e-4;
            nug = (s00 > 1e-12) ? std::max(0.0, (rhs0 - s01 * sil) / s00) : 0.0;
        }

        double loss = 0.0;
        for (const auto &ab : active) {
            const double g =
                1.0 - kriging_math::evaluateKernel(params_.kernel,
                                                   ab.d / rangeKm);
            const double pred = nug + sil * g;
            const double err = pred - ab.gamma;
            loss += ab.weight * err * err;
        }

        outNugget = nug;
        outSill = sil;
        outLoss = loss;
    };

    const double minRange = std::max(15.0, active.front().d * 0.5);
    const double maxRange = std::min(5000.0, maxLagKm * 1.5);
    const double logMin = std::log(minRange);
    const double logMax = std::log(std::max(minRange * 1.1, maxRange));

    double bestLoss = std::numeric_limits<double>::infinity();
    double bestRange = params_.rangeKm;
    double bestNugget = params_.nugget;
    double bestSill = params_.sill;

    constexpr int kCoarseSteps = 48;
    for (int i = 0; i <= kCoarseSteps; ++i) {
        const double t =
            static_cast<double>(i) / static_cast<double>(kCoarseSteps);
        const double r = std::exp(logMin + t * (logMax - logMin));
        double nug = 0.0;
        double sil = 0.0;
        double loss = 0.0;
        fitNuggetSill(r, nug, sil, loss);
        if (loss < bestLoss) {
            bestLoss = loss;
            bestRange = r;
            bestNugget = nug;
            bestSill = sil;
        }
    }

    // Local fine refinement around bestRange.
    const double fineLo = std::max(minRange, bestRange * 0.75);
    const double fineHi = std::min(maxRange, bestRange * 1.33);
    constexpr int kFineSteps = 24;
    for (int i = 0; i <= kFineSteps; ++i) {
        const double t =
            static_cast<double>(i) / static_cast<double>(kFineSteps);
        const double r = fineLo + t * (fineHi - fineLo);
        double nug = 0.0;
        double sil = 0.0;
        double loss = 0.0;
        fitNuggetSill(r, nug, sil, loss);
        if (loss < bestLoss) {
            bestLoss = loss;
            bestRange = r;
            bestNugget = nug;
            bestSill = sil;
        }
    }

    params_.rangeKm = std::clamp(bestRange, 10.0, 5000.0);
    params_.sill = std::max(1e-4, bestSill);
    params_.nugget = std::clamp(bestNugget, 0.0, 0.95 * (bestNugget + bestSill));
    return params_;
}

VariogramParams LocalKriging::fitVariogramLOOCV(
    double focusLatDeg, double focusLonDeg, const HyperparamPriors &priors,
    size_t maxSubset) {
    if (!built_ || samples_.size() < 6) {
        return params_;
    }

    std::vector<size_t> subIdx;
    if (std::isfinite(focusLatDeg) && std::isfinite(focusLonDeg)) {
        subIdx = nearestIndices(focusLatDeg, focusLonDeg,
                                static_cast<int>(std::min(maxSubset,
                                                          samples_.size())));
    } else {
        const size_t n = samples_.size();
        const size_t step = std::max<size_t>(1, n / maxSubset);
        for (size_t i = 0; i < n && subIdx.size() < maxSubset; i += step) {
            subIdx.push_back(i);
        }
    }

    const size_t n = subIdx.size();
    if (n < 6) return params_;

    std::vector<double> y(n, 0.0);
    double meanY = 0.0;
    for (size_t i = 0; i < n; ++i) {
        y[i] = residuals_[subIdx[i]];
        meanY += y[i];
    }
    meanY /= static_cast<double>(n);
    double varY = 0.0;
    for (size_t i = 0; i < n; ++i) {
        y[i] -= meanY;
        varY += y[i] * y[i];
    }
    varY /= static_cast<double>(std::max<size_t>(1, n - 1));
    if (varY < 1e-8) {
        params_.nugget = priors.minNugget;
        params_.sill = 1e-4;
        return params_;
    }

    std::vector<double> D(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            const double dKm = kriging_math::chordalDistanceKm(
                unitPoints_[subIdx[i]], unitPoints_[subIdx[j]]);
            D[i * n + j] = dKm;
            D[j * n + i] = dKm;
        }
    }

    double sillMax = std::max(1e-3, varY * 2.0);
    if (priors.maxSill > 0.0) {
        sillMax = std::min(sillMax, priors.maxSill);
    }
    sillMax = std::max(1e-4, sillMax);

    // Parameterize theta = (log(rangeKm), log(sill), log(nugget))
    double th0 = std::log(std::clamp(priors.rangeMeanKm, priors.minRangeKm,
                                     priors.maxRangeKm));
    double th1 = std::log(std::clamp(0.85 * varY, 1e-4, sillMax));
    double th2 = std::log(std::clamp(priors.nuggetMean, priors.minNugget,
                                     priors.maxNugget));

    const double mu0 = std::log(priors.rangeMeanKm);
    const double mu1 = std::log(std::clamp(varY, 1e-4, sillMax));
    const double mu2 = std::log(priors.nuggetMean);

    double bestObj = -std::numeric_limits<double>::infinity();
    double bestRange = std::exp(th0);
    double bestSill = std::exp(th1);
    double bestNugget = std::exp(th2);
    std::vector<double> bestAbsZ;

    // Adam optimizer state
    double m0 = 0, m1 = 0, m2 = 0;
    double v0 = 0, v1 = 0, v2 = 0;
    constexpr double lr = 0.08;
    constexpr double b1 = 0.9, b2 = 0.999, eps = 1e-8;

    std::vector<double> K(n * n), L, Kinv(n * n), dRdl(n * n), Rmat(n * n);
    std::vector<double> alpha(n), col(n), yCol(n), xCol(n), dkAlpha(n);

    auto evalKernelAndLogDeriv = [&](double u, double &r, double &dr) {
        if (params_.kernel == KernelType::Matern32) {
            const double x = kSqrt3 * u;
            const double ex = std::exp(-x);
            r = (1.0 + x) * ex;
            dr = x * x * ex;
        } else if (params_.kernel == KernelType::Exponential) {
            const double ex = std::exp(-u);
            r = ex;
            dr = u * ex;
        } else if (params_.kernel == KernelType::Spherical) {
            if (u >= 1.0) {
                r = 0.0;
                dr = 0.0;
            } else {
                r = 1.0 - 1.5 * u + 0.5 * u * u * u;
                dr = 1.5 * u * (1.0 - u * u);
            }
        } else {
            r = kriging_math::evaluateKernel(params_.kernel, u);
            const double rPlus =
                kriging_math::evaluateKernel(params_.kernel, u * 0.99);
            dr = (rPlus - r) / 0.01;
        }
    };

    for (int iter = 1; iter <= 30; ++iter) {
        const double rangeKm = std::exp(th0);
        const double sill = std::exp(th1);
        const double nugget = std::exp(th2);

        for (size_t i = 0; i < n; ++i) {
            const double extraVar = std::max(0.0, samples_[subIdx[i]].noiseVar);
            Rmat[i * n + i] = 1.0;
            dRdl[i * n + i] = 0.0;
            K[i * n + i] = sill + nugget + extraVar;
            for (size_t j = i + 1; j < n; ++j) {
                const double u = D[i * n + j] / rangeKm;
                double r = 0.0, dr = 0.0;
                evalKernelAndLogDeriv(u, r, dr);
                Rmat[i * n + j] = r;
                Rmat[j * n + i] = r;
                dRdl[i * n + j] = dr;
                dRdl[j * n + i] = dr;
                K[i * n + j] = sill * r;
                K[j * n + i] = sill * r;
            }
        }

        addExtraCovariateMarginalCovariance(K, n, samples_, subIdx, elevPrior_);

        if (!choleskyDecompose(K, n, L)) {
            const double jit = 1e-6 * (sill + nugget + 1e-6);
            for (size_t i = 0; i < n; ++i) K[i * n + i] += jit;
            if (!choleskyDecompose(K, n, L)) {
                break;
            }
        }

        // alpha = K^{-1} y
        solveLower(L, n, y, yCol);
        solveUpperTranspose(L, n, yCol, alpha);

        // Explicit K^{-1} via n triangular solves
        for (size_t c = 0; c < n; ++c) {
            std::fill(col.begin(), col.end(), 0.0);
            col[c] = 1.0;
            solveLower(L, n, col, yCol);
            solveUpperTranspose(L, n, yCol, xCol);
            for (size_t r = 0; r < n; ++r) {
                Kinv[r * n + c] = xCol[r];
            }
        }

        // Rasmussen & Williams Eq. 5.12 LOOCV objective + MAP log-normal priors
        double loo = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const double kii = std::max(1e-12, Kinv[i * n + i]);
            loo += 0.5 * std::log(kii) - 0.5 * (alpha[i] * alpha[i]) / kii;
        }
        const double priorPen =
            0.5 * std::pow((th0 - mu0) / priors.rangeLogStd, 2) +
            0.5 * std::pow((th1 - mu1) / priors.sillLogStd, 2) +
            0.5 * std::pow((th2 - mu2) / priors.nuggetLogStd, 2);
        const double obj = loo - priorPen;
        if (obj > bestObj) {
            bestObj = obj;
            bestRange = rangeKm;
            bestSill = sill;
            bestNugget = nugget;
            if (n >= 20) {
                bestAbsZ.resize(n);
                for (size_t i = 0; i < n; ++i) {
                    const double kii = std::max(1e-12, Kinv[i * n + i]);
                    bestAbsZ[i] = std::abs(alpha[i]) / std::sqrt(kii);
                }
            }
        }

        // Rasmussen & Williams Eq. 5.14 analytical gradients with hoisted dK*alpha:
        auto looGradMatrix = [&](const std::vector<double> &mat,
                                 double scale) -> double {
            for (size_t p = 0; p < n; ++p) {
                double s = 0.0;
                const double *row = &mat[p * n];
                for (size_t q = 0; q < n; ++q) {
                    s += row[q] * alpha[q];
                }
                dkAlpha[p] = scale * s;
            }
            double g = 0.0;
            for (size_t i = 0; i < n; ++i) {
                const double kii = std::max(1e-12, Kinv[i * n + i]);
                double zAlphaI = 0.0;
                double zKinvII = 0.0;
                for (size_t p = 0; p < n; ++p) {
                    const double kip = Kinv[i * n + p];
                    zAlphaI += kip * dkAlpha[p];
                    double dkKinvPI = 0.0;
                    const double *row = &mat[p * n];
                    for (size_t q = 0; q < n; ++q) {
                        dkKinvPI += row[q] * Kinv[q * n + i];
                    }
                    zKinvII += kip * (scale * dkKinvPI);
                }
                g += (alpha[i] * zAlphaI -
                      0.5 * (1.0 + (alpha[i] * alpha[i]) / kii) * zKinvII) /
                     kii;
            }
            return g;
        };

        auto looGradDiagNugget = [&]() -> double {
            double g = 0.0;
            for (size_t i = 0; i < n; ++i) {
                const double kii = std::max(1e-12, Kinv[i * n + i]);
                double zAlphaI = 0.0;
                double zKinvII = 0.0;
                for (size_t p = 0; p < n; ++p) {
                    const double kip = Kinv[i * n + p];
                    zAlphaI += kip * (nugget * alpha[p]);
                    zKinvII += kip * (nugget * Kinv[p * n + i]);
                }
                g += (alpha[i] * zAlphaI -
                      0.5 * (1.0 + (alpha[i] * alpha[i]) / kii) * zKinvII) /
                     kii;
            }
            return g;
        };

        const double g0 =
            looGradMatrix(dRdl, sill) -
            (th0 - mu0) / (priors.rangeLogStd * priors.rangeLogStd);
        const double g1 =
            looGradMatrix(Rmat, sill) -
            (th1 - mu1) / (priors.sillLogStd * priors.sillLogStd);
        const double g2 =
            looGradDiagNugget() -
            (th2 - mu2) / (priors.nuggetLogStd * priors.nuggetLogStd);

        m0 = b1 * m0 + (1.0 - b1) * g0;
        m1 = b1 * m1 + (1.0 - b1) * g1;
        m2 = b1 * m2 + (1.0 - b1) * g2;
        v0 = b2 * v0 + (1.0 - b2) * g0 * g0;
        v1 = b2 * v1 + (1.0 - b2) * g1 * g1;
        v2 = b2 * v2 + (1.0 - b2) * g2 * g2;
        const double bc1 = 1.0 - std::pow(b1, iter);
        const double bc2 = 1.0 - std::pow(b2, iter);

        th0 += lr * (m0 / bc1) / (std::sqrt(v0 / bc2) + eps);
        th1 += lr * (m1 / bc1) / (std::sqrt(v1 / bc2) + eps);
        th2 += lr * (m2 / bc1) / (std::sqrt(v2 / bc2) + eps);

        th0 = std::clamp(th0, std::log(priors.minRangeKm),
                         std::log(priors.maxRangeKm));
        th1 = std::clamp(th1, std::log(1e-4), std::log(sillMax));
        th2 = std::clamp(th2, std::log(priors.minNugget),
                         std::log(priors.maxNugget));
    }

    params_.rangeKm = bestRange;
    params_.sill = std::max(1e-4, bestSill);
    params_.nugget = bestNugget;
    if (bestAbsZ.size() >= 20) {
        std::sort(bestAbsZ.begin(), bestAbsZ.end());
        const double pos = 0.95 * static_cast<double>(bestAbsZ.size() - 1);
        const size_t lo = static_cast<size_t>(std::floor(pos));
        const size_t hi = std::min(bestAbsZ.size() - 1, lo + 1);
        const double frac = pos - static_cast<double>(lo);
        const double q95 = bestAbsZ[lo] * (1.0 - frac) + bestAbsZ[hi] * frac;
        conformalScale_ = std::isfinite(q95)
                              ? std::clamp(q95 / 1.96, 0.55, 1.50)
                              : 1.0;
    } else {
        conformalScale_ = 1.0;
    }
    return params_;
}

namespace {

std::vector<size_t> selectStratifiedSpatioTemporalIndices(
    const std::vector<KrigingSample> &spaceTimeSamples, size_t maxSubset) {
    const size_t nAvail = spaceTimeSamples.size();
    std::vector<size_t> subIdx;
    if (nAvail == 0) {
        return subIdx;
    }

    // Sort indices by timestamp without mutating caller's vector.
    std::vector<size_t> sortedIdx(nAvail);
    std::iota(sortedIdx.begin(), sortedIdx.end(), 0);
    std::sort(sortedIdx.begin(), sortedIdx.end(),
              [&](size_t a, size_t b) {
                  return spaceTimeSamples[a].timestampSec <
                         spaceTimeSamples[b].timestampSec;
              });

    const size_t targetN =
        std::min(nAvail, std::clamp<size_t>(maxSubset, 4, 160));
    subIdx.reserve(targetN);
    if (nAvail <= targetN) {
        return sortedIdx;
    }

    // Group sorted indices by stationId (or quantized lat/lon) so LOOCV
    // sees both multi-station spatial lags and multi-hour temporal lags.
    std::unordered_map<std::string, std::vector<size_t>> byStation;
    byStation.reserve(64);
    for (size_t idx : sortedIdx) {
        const auto &s = spaceTimeSamples[idx];
        std::string key = s.stationId;
        if (key.empty()) {
            char buf[48];
            std::snprintf(buf, sizeof(buf), "%.3f_%.3f", s.latDeg, s.lonDeg);
            key = buf;
        }
        byStation[key].push_back(idx);
    }

    if (byStation.size() >= 2) {
        std::vector<std::vector<size_t> *> groups;
        groups.reserve(byStation.size());
        for (auto &kv : byStation) {
            groups.push_back(&kv.second);
        }
        std::sort(groups.begin(), groups.end(),
                  [](const auto *a, const auto *b) {
                      return a->size() > b->size();
                  });
        const size_t kStations = std::min<size_t>(12, groups.size());
        const int64_t tMin = spaceTimeSamples[sortedIdx.front()].timestampSec;
        const int64_t tMax = spaceTimeSamples[sortedIdx.back()].timestampSec;
        const int64_t span = std::max<int64_t>(0, tMax - tMin - 4 * 3600);
        constexpr int kAnchors = 4;
        constexpr int64_t kOffsets[4] = {0, 3600, 7200, 14400};

        std::unordered_set<size_t> used;
        used.reserve(targetN);
        for (int a = 0; a < kAnchors && subIdx.size() < targetN; ++a) {
            const int64_t tAnchor =
                tMin + (span * a) / std::max(1, kAnchors - 1);
            for (int o = 0; o < 4 && subIdx.size() < targetN; ++o) {
                const int64_t tTarget = tAnchor + kOffsets[o];
                for (size_t g = 0; g < kStations && subIdx.size() < targetN;
                     ++g) {
                    const auto &vec = *groups[g];
                    auto it = std::lower_bound(
                        vec.begin(), vec.end(), tTarget,
                        [&](size_t idx, int64_t tv) {
                            return spaceTimeSamples[idx].timestampSec < tv;
                        });
                    size_t bestIdx = SIZE_MAX;
                    int64_t bestDiff = 1801;
                    if (it != vec.end()) {
                        const int64_t d = std::abs(
                            spaceTimeSamples[*it].timestampSec - tTarget);
                        if (d < bestDiff) {
                            bestDiff = d;
                            bestIdx = *it;
                        }
                    }
                    if (it != vec.begin()) {
                        const size_t prev = *std::prev(it);
                        const int64_t d = std::abs(
                            spaceTimeSamples[prev].timestampSec - tTarget);
                        if (d < bestDiff) {
                            bestDiff = d;
                            bestIdx = prev;
                        }
                    }
                    if (bestIdx != SIZE_MAX && used.insert(bestIdx).second) {
                        subIdx.push_back(bestIdx);
                    }
                }
            }
        }
    }

    if (subIdx.size() < std::min<size_t>(12, targetN)) {
        subIdx.clear();
        const size_t stride = std::max<size_t>(1, nAvail / targetN);
        for (size_t i = 0; i < nAvail && subIdx.size() < targetN; i += stride) {
            subIdx.push_back(sortedIdx[i]);
        }
    }
    return subIdx;
}

} // namespace

VariogramParams LocalKriging::fitSpatioTemporalLOOCV(
    const std::vector<KrigingSample> &spaceTimeSamples,
    const HyperparamPriors &priors, size_t maxSubset) {
    const size_t nAvail = spaceTimeSamples.size();
    if (nAvail < 12) {
        return params_;
    }

    const std::vector<size_t> subIdx = selectStratifiedSpatioTemporalIndices(
        spaceTimeSamples, std::clamp<size_t>(maxSubset, 12, 160));
    const size_t n = subIdx.size();
    if (n < 12) {
        return params_;
    }

    double bA = baseA_;
    double bB = baseB_;
    if (!built_) {
        fitLatBaselineOnSamples(spaceTimeSamples, elevPrior_, bA, bB);
    }

    std::vector<glm::dvec3> pts(n);
    std::vector<double> y(n, 0.0);
    double meanY = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const auto &s = spaceTimeSamples[subIdx[i]];
        pts[i] = kriging_math::latLonToUnitSphere(s.latDeg, s.lonDeg);
        y[i] = s.value - evaluateBaseline(s.latDeg, s.elevationM, bA, bB);
        meanY += y[i];
    }
    meanY /= static_cast<double>(n);
    double varY = 0.0;
    for (size_t i = 0; i < n; ++i) {
        y[i] -= meanY;
        varY += y[i] * y[i];
    }
    varY /= static_cast<double>(std::max<size_t>(1, n - 1));
    if (varY < 1e-8) {
        params_.nugget = priors.minNugget;
        params_.sill = 1e-4;
        return params_;
    }

    std::vector<double> Ds(n * n, 0.0);
    std::vector<double> Dt(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            const int64_t ti = spaceTimeSamples[subIdx[i]].timestampSec;
            const int64_t tj = spaceTimeSamples[subIdx[j]].timestampSec;
            const double dKm =
                advection_.enabled
                    ? advection::advectedDistanceKmFast(pts[i], ti, pts[j], tj,
                                                        advectionV3DKmH_)
                    : kriging_math::chordalDistanceKm(pts[i], pts[j]);
            const double dtHr = std::abs(static_cast<double>(ti - tj)) / 3600.0;
            Ds[i * n + j] = dKm;
            Ds[j * n + i] = dKm;
            Dt[i * n + j] = dtHr;
            Dt[j * n + i] = dtHr;
        }
    }

    double sillMax = std::max(1e-3, varY * 2.0);
    if (priors.maxSill > 0.0) {
        sillMax = std::min(sillMax, priors.maxSill);
    }
    sillMax = std::max(1e-4, sillMax);

    // Parameterize theta = (log(rangeKm), log(sill), log(nugget), log(timeRangeHours))
    double th0 = std::log(std::clamp(priors.rangeMeanKm, priors.minRangeKm,
                                     priors.maxRangeKm));
    double th1 = std::log(std::clamp(0.85 * varY, 1e-4, sillMax));
    double th2 = std::log(std::clamp(priors.nuggetMean, priors.minNugget,
                                     priors.maxNugget));
    double th3 = std::log(std::clamp(priors.timeRangeMeanHours,
                                     priors.minTimeRangeHours,
                                     priors.maxTimeRangeHours));

    const double mu0 = std::log(priors.rangeMeanKm);
    const double mu1 = std::log(std::clamp(varY, 1e-4, sillMax));
    const double mu2 = std::log(priors.nuggetMean);
    const double mu3 = std::log(priors.timeRangeMeanHours);

    double bestObj = -std::numeric_limits<double>::infinity();
    double bestRange = std::exp(th0);
    double bestSill = std::exp(th1);
    double bestNugget = std::exp(th2);
    std::vector<double> bestAbsZ;
    double bestTimeRange = std::exp(th3);

    // Adam optimizer state
    double m0 = 0, m1 = 0, m2 = 0, m3 = 0;
    double v0 = 0, v1 = 0, v2 = 0, v3 = 0;
    constexpr double lr = 0.08;
    constexpr double b1 = 0.9, b2 = 0.999, eps = 1e-8;

    std::vector<double> K(n * n), L, Kinv(n * n), Rmat(n * n), dRdl(n * n),
        dRdt(n * n);
    std::vector<double> alpha(n), col(n), yCol(n), xCol(n), dkAlpha(n);

    auto evalKernelAndLogDeriv = [&](double u, double &r, double &dr) {
        if (params_.kernel == KernelType::Matern32) {
            const double x = kSqrt3 * u;
            const double ex = std::exp(-x);
            r = (1.0 + x) * ex;
            dr = x * x * ex;
        } else if (params_.kernel == KernelType::Exponential) {
            const double ex = std::exp(-u);
            r = ex;
            dr = u * ex;
        } else if (params_.kernel == KernelType::Spherical) {
            if (u >= 1.0) {
                r = 0.0;
                dr = 0.0;
            } else {
                r = 1.0 - 1.5 * u + 0.5 * u * u * u;
                dr = 1.5 * u * (1.0 - u * u);
            }
        } else {
            r = kriging_math::evaluateKernel(params_.kernel, u);
            const double rPlus =
                kriging_math::evaluateKernel(params_.kernel, u * 0.99);
            dr = (rPlus - r) / 0.01;
        }
    };

    for (int iter = 1; iter <= 30; ++iter) {
        const double rangeKm = std::exp(th0);
        const double sill = std::exp(th1);
        const double nugget = std::exp(th2);
        const double timeRangeHours = std::exp(th3);

        for (size_t i = 0; i < n; ++i) {
            const double extraVar =
                std::max(0.0, spaceTimeSamples[subIdx[i]].noiseVar);
            Rmat[i * n + i] = 1.0;
            dRdl[i * n + i] = 0.0;
            dRdt[i * n + i] = 0.0;
            K[i * n + i] = sill + nugget + extraVar;
            for (size_t j = i + 1; j < n; ++j) {
                double rs = 0.0, drs = 0.0;
                double rt = 0.0, drt = 0.0;
                evalKernelAndLogDeriv(Ds[i * n + j] / rangeKm, rs, drs);
                evalKernelAndLogDeriv(Dt[i * n + j] / timeRangeHours, rt, drt);
                const double r = rs * rt;
                const double drl = drs * rt;
                const double drtFull = rs * drt;
                Rmat[i * n + j] = r;
                Rmat[j * n + i] = r;
                dRdl[i * n + j] = drl;
                dRdl[j * n + i] = drl;
                dRdt[i * n + j] = drtFull;
                dRdt[j * n + i] = drtFull;
                K[i * n + j] = sill * r;
                K[j * n + i] = sill * r;
            }
        }

        addExtraCovariateMarginalCovariance(K, n, spaceTimeSamples, subIdx,
                                            elevPrior_);

        if (!choleskyDecompose(K, n, L)) {
            const double jit = 1e-6 * (sill + nugget + 1e-6);
            for (size_t i = 0; i < n; ++i) K[i * n + i] += jit;
            if (!choleskyDecompose(K, n, L)) {
                break;
            }
        }

        solveLower(L, n, y, yCol);
        solveUpperTranspose(L, n, yCol, alpha);

        for (size_t c = 0; c < n; ++c) {
            std::fill(col.begin(), col.end(), 0.0);
            col[c] = 1.0;
            solveLower(L, n, col, yCol);
            solveUpperTranspose(L, n, yCol, xCol);
            for (size_t r = 0; r < n; ++r) {
                Kinv[r * n + c] = xCol[r];
            }
        }

        double loo = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const double kii = std::max(1e-12, Kinv[i * n + i]);
            loo += 0.5 * std::log(kii) - 0.5 * (alpha[i] * alpha[i]) / kii;
        }
        const double priorPen =
            0.5 * std::pow((th0 - mu0) / priors.rangeLogStd, 2) +
            0.5 * std::pow((th1 - mu1) / priors.sillLogStd, 2) +
            0.5 * std::pow((th2 - mu2) / priors.nuggetLogStd, 2) +
            0.5 * std::pow((th3 - mu3) / priors.timeRangeLogStd, 2);
        const double obj = loo - priorPen;
        if (obj > bestObj) {
            bestObj = obj;
            bestRange = rangeKm;
            bestSill = sill;
            bestNugget = nugget;
            bestTimeRange = timeRangeHours;
        }

        auto looGradMatrix = [&](const std::vector<double> &mat,
                                 double scale) -> double {
            for (size_t p = 0; p < n; ++p) {
                double s = 0.0;
                const double *row = &mat[p * n];
                for (size_t q = 0; q < n; ++q) {
                    s += row[q] * alpha[q];
                }
                dkAlpha[p] = scale * s;
            }
            double g = 0.0;
            for (size_t i = 0; i < n; ++i) {
                const double kii = std::max(1e-12, Kinv[i * n + i]);
                double zAlphaI = 0.0;
                double zKinvII = 0.0;
                for (size_t p = 0; p < n; ++p) {
                    const double kip = Kinv[i * n + p];
                    zAlphaI += kip * dkAlpha[p];
                    double dkKinvPI = 0.0;
                    const double *row = &mat[p * n];
                    for (size_t q = 0; q < n; ++q) {
                        dkKinvPI += row[q] * Kinv[q * n + i];
                    }
                    zKinvII += kip * (scale * dkKinvPI);
                }
                g += (alpha[i] * zAlphaI -
                      0.5 * (1.0 + (alpha[i] * alpha[i]) / kii) * zKinvII) /
                     kii;
            }
            return g;
        };

        auto looGradDiagNugget = [&]() -> double {
            double g = 0.0;
            for (size_t i = 0; i < n; ++i) {
                const double kii = std::max(1e-12, Kinv[i * n + i]);
                double zAlphaI = 0.0;
                double zKinvII = 0.0;
                for (size_t p = 0; p < n; ++p) {
                    const double kip = Kinv[i * n + p];
                    zAlphaI += kip * (nugget * alpha[p]);
                    zKinvII += kip * (nugget * Kinv[p * n + i]);
                }
                g += (alpha[i] * zAlphaI -
                      0.5 * (1.0 + (alpha[i] * alpha[i]) / kii) * zKinvII) /
                     kii;
            }
            return g;
        };

        const double g0 =
            looGradMatrix(dRdl, sill) -
            (th0 - mu0) / (priors.rangeLogStd * priors.rangeLogStd);
        const double g1 =
            looGradMatrix(Rmat, sill) -
            (th1 - mu1) / (priors.sillLogStd * priors.sillLogStd);
        const double g2 =
            looGradDiagNugget() -
            (th2 - mu2) / (priors.nuggetLogStd * priors.nuggetLogStd);
        const double g3 =
            looGradMatrix(dRdt, sill) -
            (th3 - mu3) / (priors.timeRangeLogStd * priors.timeRangeLogStd);

        m0 = b1 * m0 + (1.0 - b1) * g0;
        m1 = b1 * m1 + (1.0 - b1) * g1;
        m2 = b1 * m2 + (1.0 - b1) * g2;
        m3 = b1 * m3 + (1.0 - b1) * g3;
        v0 = b2 * v0 + (1.0 - b2) * g0 * g0;
        v1 = b2 * v1 + (1.0 - b2) * g1 * g1;
        v2 = b2 * v2 + (1.0 - b2) * g2 * g2;
        v3 = b2 * v3 + (1.0 - b2) * g3 * g3;
        const double bc1 = 1.0 - std::pow(b1, iter);
        const double bc2 = 1.0 - std::pow(b2, iter);

        th0 += lr * (m0 / bc1) / (std::sqrt(v0 / bc2) + eps);
        th1 += lr * (m1 / bc1) / (std::sqrt(v1 / bc2) + eps);
        th2 += lr * (m2 / bc1) / (std::sqrt(v2 / bc2) + eps);
        th3 += lr * (m3 / bc1) / (std::sqrt(v3 / bc2) + eps);

        th0 = std::clamp(th0, std::log(priors.minRangeKm),
                         std::log(priors.maxRangeKm));
        th1 = std::clamp(th1, std::log(1e-4), std::log(sillMax));
        th2 = std::clamp(th2, std::log(priors.minNugget),
                         std::log(priors.maxNugget));
        th3 = std::clamp(th3, std::log(priors.minTimeRangeHours),
                         std::log(priors.maxTimeRangeHours));
    }

    params_.rangeKm = bestRange;
    params_.sill = std::max(1e-4, bestSill);
    params_.nugget = bestNugget;
    params_.timeRangeHours = bestTimeRange;
    return params_;
}

LoocvMetrics LocalKriging::evaluateSpatioTemporalLOOCV(
    const std::vector<KrigingSample> &allSamples) const {
    LoocvMetrics out{};
    if (allSamples.size() < 4) {
        return out;
    }

    const std::vector<size_t> subIdx =
        selectStratifiedSpatioTemporalIndices(allSamples, 140);
    const size_t n = subIdx.size();
    if (n < 4) {
        return out;
    }

    double bA = baseA_;
    double bB = baseB_;
    if (!built_) {
        fitLatBaselineOnSamples(allSamples, elevPrior_, bA, bB);
    }

    std::vector<glm::dvec3> pts(n);
    std::vector<double> y(n, 0.0);
    double meanY = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const auto &s = allSamples[subIdx[i]];
        pts[i] = kriging_math::latLonToUnitSphere(s.latDeg, s.lonDeg);
        y[i] = s.value - evaluateBaseline(s.latDeg, s.elevationM, bA, bB);
        meanY += y[i];
    }
    meanY /= static_cast<double>(n);
    for (size_t i = 0; i < n; ++i) {
        y[i] -= meanY;
    }

    const double rangeKm = std::max(1e-3, params_.rangeKm);
    const double timeRangeHours = std::max(1e-3, params_.timeRangeHours);
    const double sill = std::max(1e-6, params_.sill);
    const double nugget = std::max(1e-6, params_.nugget);

    std::vector<double> K(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        const double extraVar = std::max(0.0, allSamples[subIdx[i]].noiseVar);
        K[i * n + i] = sill + nugget + extraVar;
        for (size_t j = i + 1; j < n; ++j) {
            const int64_t ti = allSamples[subIdx[i]].timestampSec;
            const int64_t tj = allSamples[subIdx[j]].timestampSec;
            const double dKm =
                advection_.enabled
                    ? advection::advectedDistanceKmFast(pts[i], ti, pts[j], tj,
                                                        advectionV3DKmH_)
                    : kriging_math::chordalDistanceKm(pts[i], pts[j]);
            const double dtHr = std::abs(static_cast<double>(ti - tj)) / 3600.0;
            const double rs =
                kriging_math::evaluateKernel(params_.kernel, dKm / rangeKm);
            const double rt = kriging_math::evaluateKernel(
                params_.kernel, dtHr / timeRangeHours);
            const double cov = sill * rs * rt;
            K[i * n + j] = cov;
            K[j * n + i] = cov;
        }
    }

    addExtraCovariateMarginalCovariance(K, n, allSamples, subIdx, elevPrior_);

    std::vector<double> L;
    if (!choleskyDecompose(K, n, L)) {
        const double jit = 1e-6 * (sill + nugget + 1e-6);
        for (size_t i = 0; i < n; ++i) K[i * n + i] += jit;
        if (!choleskyDecompose(K, n, L)) {
            return out;
        }
    }

    std::vector<double> yCol(n), alpha(n), col(n), xCol(n), Kinv(n * n);
    solveLower(L, n, y, yCol);
    solveUpperTranspose(L, n, yCol, alpha);

    for (size_t c = 0; c < n; ++c) {
        std::fill(col.begin(), col.end(), 0.0);
        col[c] = 1.0;
        solveLower(L, n, col, yCol);
        solveUpperTranspose(L, n, yCol, xCol);
        for (size_t r = 0; r < n; ++r) {
            Kinv[r * n + c] = xCol[r];
        }
    }

    double sumSq = 0.0;
    double sumAbs = 0.0;
    double sumBias = 0.0;
    double sumZ2 = 0.0;
    std::vector<double> absZ(n);

    for (size_t i = 0; i < n; ++i) {
        const double kii = std::max(1e-12, Kinv[i * n + i]);
        const double e_i = alpha[i] / kii;
        const double var_i = 1.0 / kii;
        const double std_i = std::sqrt(var_i);
        if (!std::isfinite(e_i) || !std::isfinite(var_i)) {
            return LoocvMetrics{};
        }
        absZ[i] = std::abs(e_i) / std::max(1e-12, std_i);
        sumSq += e_i * e_i;
        sumAbs += std::abs(e_i);
        // e_i = obs - pred, so pred - obs = -e_i
        sumBias += -e_i;
        sumZ2 += (e_i * e_i) / var_i;
    }

    if (n >= 20) {
        std::sort(absZ.begin(), absZ.end());
        const double pos = 0.95 * static_cast<double>(n - 1);
        const size_t lo = static_cast<size_t>(std::floor(pos));
        const size_t hi = std::min(n - 1, lo + 1);
        const double frac = pos - static_cast<double>(lo);
        const double q95 = absZ[lo] * (1.0 - frac) + absZ[hi] * frac;
        conformalScale_ = std::isfinite(q95)
                              ? std::clamp(q95 / 1.96, 0.55, 1.50)
                              : 1.0;
    } else {
        conformalScale_ = 1.0;
    }

    const double invN = 1.0 / static_cast<double>(n);
    // Re-evaluate empirical 95% CI coverage with conformalScale_ applied so
    // reported LOOCV coverage reflects the calibrated predictive intervals.
    size_t calibratedInsideCi95 = 0;
    for (size_t i = 0; i < n; ++i) {
        if (absZ[i] <= 1.96 * conformalScale_) {
            ++calibratedInsideCi95;
        }
    }
    out.nEval = static_cast<int>(n);
    out.rmse = std::sqrt(sumSq * invN);
    out.mae = sumAbs * invN;
    out.bias = sumBias * invN;
    out.ci95Coverage = static_cast<double>(calibratedInsideCi95) * invN;
    out.meanZ2 = sumZ2 * invN;
    out.valid = true;
    return out;
}

std::vector<size_t> LocalKriging::nearestIndices(double latDeg, double lonDeg,
                                                 int k) const {
    std::vector<size_t> indices;
    if (!built_ || k <= 0) {
        return indices;
    }
    const auto neighbors = kdTree_.knnQueryLatLon(latDeg, lonDeg, k);
    indices.reserve(neighbors.size());
    for (const auto &nb : neighbors) {
        indices.push_back(nb.index);
    }
    return indices;
}

KrigingResult LocalKriging::solveLocalSystem(
    const std::vector<glm::dvec3> &pts, const std::vector<double> &elevKm,
    const std::vector<double> &residuals,
    const std::vector<double> &sampleNoiseVar,
    const std::vector<int64_t> *timestamps,
    const std::vector<std::array<double, kMaxExtraCovariates>> *sampleCovs,
    uint8_t activeExtraCovCount, const glm::dvec3 &queryPt, double queryLatDeg,
    double queryElevKm, int64_t targetTimestampSec, const double *queryCovs,
    uint8_t queryCovCount, double baseA, double baseB,
    double nearestKm) const {
    KrigingResult res;
    const size_t m = pts.size();
    if (m == 0) {
        return res;
    }

    const double sill = std::max(1e-9, params_.sill);
    const double nugget = std::max(0.0, params_.nugget);
    const double rangeKm = std::max(1e-6, params_.rangeKm);
    const double timeRangeSec =
        std::max(1e-6, params_.timeRangeHours * 3600.0);

    const bool useAdvection = (timestamps != nullptr && advection_.enabled);
    std::vector<double> K(m * m, 0.0);
    for (size_t i = 0; i < m; ++i) {
        const double extraVar =
            (i < sampleNoiseVar.size()) ? std::max(0.0, sampleNoiseVar[i]) : 0.0;
        K[i * m + i] = sill + nugget + extraVar;
        for (size_t j = i + 1; j < m; ++j) {
            const double dKm =
                useAdvection
                    ? advection::advectedDistanceKmFast(
                          pts[i], (*timestamps)[i], pts[j], (*timestamps)[j],
                          advectionV3DKmH_)
                    : kriging_math::chordalDistanceKm(pts[i], pts[j]);
            double c =
                sill * kriging_math::evaluateKernel(params_.kernel, dKm / rangeKm);
            if (timestamps != nullptr && (*timestamps)[i] != (*timestamps)[j]) {
                const double dtSec = std::abs(
                    static_cast<double>((*timestamps)[i] - (*timestamps)[j]));
                c *= kriging_math::evaluateKernel(params_.kernel,
                                                  dtSec / timeRangeSec);
            }
            K[i * m + j] = c;
            K[j * m + i] = c;
        }
    }

    std::vector<double> L;
    const double scale = sill + nugget;
    const double jitterLevels[] = {0.0,           1e-12 * scale, 1e-10 * scale,
                                   1e-8 * scale,  1e-6 * scale,  1e-4 * scale,
                                   1e-2 * scale};
    bool factored = false;
    std::vector<double> Kwork = K;
    for (double jit : jitterLevels) {
        if (jit > 0.0) {
            for (size_t i = 0; i < m; ++i) {
                Kwork[i * m + i] = K[i * m + i] + jit;
            }
        }
        if (choleskyDecompose(Kwork, m, L)) {
            factored = true;
            break;
        }
    }

    if (!factored) {
        return res;
    }

    // Build cross-covariance vector k_*.
    std::vector<double> kStar(m, 0.0);
    for (size_t i = 0; i < m; ++i) {
        const double dKm =
            useAdvection
                ? advection::advectedDistanceKmFast(
                      pts[i], (*timestamps)[i], queryPt, targetTimestampSec,
                      advectionV3DKmH_)
                : kriging_math::chordalDistanceKm(pts[i], queryPt);
        double c =
            sill * kriging_math::evaluateKernel(params_.kernel, dKm / rangeKm);
        if (timestamps != nullptr && (*timestamps)[i] != targetTimestampSec) {
            const double dtSec = std::abs(
                static_cast<double>((*timestamps)[i] - targetTimestampSec));
            c *= kriging_math::evaluateKernel(params_.kernel,
                                              dtSec / timeRangeSec);
        }
        kStar[i] = c;
    }

    // Solve K * alpha = residuals and L * v = kStar.
    std::vector<double> yRes, alpha, vKStar;
    solveLower(L, m, residuals, yRes);
    solveUpperTranspose(L, m, yRes, alpha);
    solveLower(L, m, kStar, vKStar);

    double skMean = 0.0;
    double vNormSq = 0.0;
    for (size_t i = 0; i < m; ++i) {
        skMean += kStar[i] * alpha[i];
        vNormSq += vKStar[i] * vKStar[i];
    }

    // Simple Kriging predictive variance of the latent field f(x_*).
    double skVar = std::max(0.0, sill - vNormSq);

    double deltaBeta = 0.0;
    double trendMeanAdj = 0.0;
    double trendVarAdj = 0.0;

    // 1. Ordinary Kriging local intercept (1^T K^{-1} 1).
    std::vector<double> ones(m, 1.0);
    std::vector<double> yOne, kInvOne;
    solveLower(L, m, ones, yOne);
    solveUpperTranspose(L, m, yOne, kInvOne);

    double denom = 0.0;
    double oneKinvR = 0.0;
    double kStarKinvOne = 0.0;
    for (size_t i = 0; i < m; ++i) {
        denom += kInvOne[i];
        oneKinvR += alpha[i];
        kStarKinvOne += kStar[i] * kInvOne[i];
    }
    if (denom > 1e-12) {
        const double muLoc = oneKinvR / denom;
        const double u = 1.0 - kStarKinvOne;
        trendMeanAdj += muLoc * u;
        trendVarAdj += (u * u) / denom;
    }

    // 2. Generalized p <= 4 regularized Bayesian Universal Kriging covariates
    //    (optional elevKm + up to 3 DEM microclimate covariates), each
    //    K^{-1}-orthogonalized against 1 so intercept and slopes decouple.
    constexpr size_t kMaxCols = 1 + kMaxExtraCovariates;
    std::array<std::vector<double>, kMaxCols> hCols;
    std::array<std::vector<double>, kMaxCols> vHCols;
    std::array<double, kMaxCols> hStars{};
    std::array<double, kMaxCols> priorStds{};
    std::array<double, kMaxCols> betaHat{};
    size_t p = 0;
    int elevColIdx = -1;

    auto addCovariateCol = [&](const std::vector<double> &rawCol,
                               double rawQuery, double priorStd, bool isElev) {
        if (p >= kMaxCols || !(priorStd > 0.0) || !std::isfinite(priorStd) ||
            !std::isfinite(rawQuery)) {
            return;
        }
        double numer = 0.0;
        for (size_t i = 0; i < m; ++i) {
            numer += kInvOne[i] * rawCol[i];
        }
        const double xBarK = (std::abs(denom) > 1e-12) ? (numer / denom) : 0.0;
        hCols[p].resize(m);
        for (size_t i = 0; i < m; ++i) {
            hCols[p][i] = rawCol[i] - xBarK;
        }
        hStars[p] = rawQuery - xBarK;
        priorStds[p] = priorStd;
        solveLower(L, m, hCols[p], vHCols[p]);
        if (isElev) {
            elevColIdx = static_cast<int>(p);
        }
        ++p;
    };

    if (elevPrior_.enabled && elevPrior_.priorStdPerKm > 0.0) {
        addCovariateCol(elevKm, queryElevKm, elevPrior_.priorStdPerKm, true);
    }

    const uint8_t nPriorExtra =
        std::min<uint8_t>(elevPrior_.numCovariates, kMaxExtraCovariates);
    if (nPriorExtra > 0 && sampleCovs != nullptr && queryCovs != nullptr) {
        const uint8_t nAvail = std::min<uint8_t>(
            nPriorExtra, std::min<uint8_t>(activeExtraCovCount, queryCovCount));
        std::vector<double> tmpCol(m, 0.0);
        for (uint8_t c = 0; c < nAvail; ++c) {
            const double pStd = elevPrior_.covariatePriorStd[c];
            if (!(pStd > 0.0) || !std::isfinite(pStd) ||
                !std::isfinite(queryCovs[c])) {
                continue;
            }
            for (size_t i = 0; i < m; ++i) {
                const double v = (*sampleCovs)[i][c];
                tmpCol[i] = std::isfinite(v) ? v : 0.0;
            }
            addCovariateCol(tmpCol, queryCovs[c], pStd, false);
        }
    }

    if (p > 0) {
        // Posterior precision A = B^{-1} + V_H^T V_H (strictly SPD since B^{-1} > 0)
        std::vector<double> A(p * p, 0.0);
        std::vector<double> g(p, 0.0);
        std::vector<double> R(p, 0.0);
        for (size_t a = 0; a < p; ++a) {
            double gDot = 0.0;
            double rDot = 0.0;
            for (size_t i = 0; i < m; ++i) {
                gDot += vHCols[a][i] * yRes[i];
                rDot += vHCols[a][i] * vKStar[i];
            }
            g[a] = gDot;
            R[a] = hStars[a] - rDot;
            for (size_t b = a; b < p; ++b) {
                double dotAB = 0.0;
                for (size_t i = 0; i < m; ++i) {
                    dotAB += vHCols[a][i] * vHCols[b][i];
                }
                if (a == b) {
                    dotAB += 1.0 / (priorStds[a] * priorStds[a]);
                }
                A[a * p + b] = dotAB;
                A[b * p + a] = dotAB;
            }
        }

        std::vector<double> LA;
        if (choleskyDecompose(A, p, LA)) {
            std::vector<double> yBeta, betaVec, vR;
            solveLower(LA, p, g, yBeta);
            solveUpperTranspose(LA, p, yBeta, betaVec);
            solveLower(LA, p, R, vR);

            double meanAdd = 0.0;
            double varAdd = 0.0;
            for (size_t a = 0; a < p; ++a) {
                betaHat[a] = betaVec[a];
                meanAdd += R[a] * betaVec[a];
                varAdd += vR[a] * vR[a];
            }
            trendMeanAdj += meanAdd;
            trendVarAdj += varAdd;
            if (elevColIdx >= 0) {
                deltaBeta = betaHat[static_cast<size_t>(elevColIdx)];
            }
        }
    }

    const double baseMean =
        evaluateBaseline(queryLatDeg, queryElevKm * 1e3, baseA, baseB);
    const double totalMean = baseMean + skMean + trendMeanAdj;
    const double totalVar = std::max(0.0, skVar + trendVarAdj);
    const double baseStdDev = std::sqrt(totalVar);

    // Regime-adaptive (local-innovation heteroscedastic) Empirical Bayes
    // variance modulation. Disabled when < 4 neighbors or nugget <= 1e-12
    // so exact interpolation at zero nugget is 100% preserved.
    double heteroScale = 1.0;
    if (m >= 4 && nugget > 1e-12 && baseStdDev > 0.0) {
        double sumW = 0.0;
        double sumWeightedRatio = 0.0;
        const double localPredRes = skMean + trendMeanAdj;
        for (size_t i = 0; i < m; ++i) {
            const double w = std::clamp(kStar[i] / std::max(sill, 1e-12), 0.0, 1.0);
            double covAdj = 0.0;
            for (size_t a = 0; a < p; ++a) {
                covAdj += (hCols[a][i] - hStars[a]) * betaHat[a];
            }
            const double r = residuals[i] - (localPredRes + covAdj);
            const double extraVar =
                (i < sampleNoiseVar.size()) ? std::max(0.0, sampleNoiseVar[i])
                                            : 0.0;
            const double priorVar = std::max(
                1e-12, sill * (1.0 - w * w) + nugget + extraVar);
            sumW += w;
            sumWeightedRatio += w * (r * r) / priorVar;
        }
        constexpr double kNu0 = 10.0;
        heteroScale = std::clamp(
            std::sqrt((kNu0 + sumWeightedRatio) / (kNu0 + sumW)), 0.65, 1.45);
    }

    const double stdDev =
        (baseStdDev > 0.0) ? (baseStdDev * conformalScale_ * heteroScale) : 0.0;

    res.mean = totalMean;
    res.stdDev = stdDev;
    res.ci95Low = totalMean - kZ95 * stdDev;
    res.ci95High = totalMean + kZ95 * stdDev;
    res.localLapsePerKm =
        elevPrior_.enabled ? (elevPrior_.priorSlopePerKm + deltaBeta) : 0.0;
    res.nearestKm = nearestKm;
    res.stationsUsed = static_cast<int>(m);
    res.valid = std::isfinite(res.mean) && std::isfinite(res.stdDev);
    return res;
}

KrigingResult LocalKriging::query(double latDeg, double lonDeg,
                                  double elevationM, int kNeighbors,
                                  const double *queryCovariates,
                                  uint8_t numQueryCovariates) const {
    if (!built_ || samples_.empty() || kNeighbors <= 0) {
        return KrigingResult{};
    }

    const glm::dvec3 qPt = kriging_math::latLonToUnitSphere(latDeg, lonDeg);
    const auto neighbors = kdTree_.knnQuery(qPt, kNeighbors);
    if (neighbors.empty()) {
        return KrigingResult{};
    }

    const size_t m = neighbors.size();
    std::vector<glm::dvec3> pts(m);
    std::vector<double> elevKm(m);
    std::vector<double> resVec(m);
    std::vector<double> noiseVar(m);
    const bool useExtraCov =
        (elevPrior_.numCovariates > 0 && queryCovariates != nullptr &&
         numQueryCovariates > 0);
    std::vector<std::array<double, kMaxExtraCovariates>> covs;
    uint8_t minSampleCovs = kMaxExtraCovariates;
    if (useExtraCov) {
        covs.resize(m);
    }
    for (size_t i = 0; i < m; ++i) {
        const size_t idx = neighbors[i].index;
        pts[i] = unitPoints_[idx];
        elevKm[i] = samples_[idx].elevationM * 1e-3;
        resVec[i] = residuals_[idx];
        noiseVar[i] = samples_[idx].noiseVar;
        if (useExtraCov) {
            covs[i] = samples_[idx].covariates;
            minSampleCovs = std::min(minSampleCovs, samples_[idx].numCovariates);
        }
    }

    return solveLocalSystem(pts, elevKm, resVec, noiseVar, nullptr,
                            useExtraCov ? &covs : nullptr,
                            useExtraCov ? minSampleCovs : 0, qPt, latDeg,
                            elevationM * 1e-3, 0, queryCovariates,
                            numQueryCovariates, baseA_, baseB_,
                            neighbors.front().distanceKm);
}

KrigingResult LocalKriging::querySpatioTemporalAt(
    double latDeg, double lonDeg, double elevationM, int64_t targetTimestampSec,
    int kNeighbors, const double *queryCovariates,
    uint8_t numQueryCovariates) const {
    if (!built_ || samples_.empty() || kNeighbors <= 0) {
        return KrigingResult{};
    }
    if (targetTimestampSec <= 0 || params_.timeRangeHours <= 0.0) {
        return query(latDeg, lonDeg, elevationM, kNeighbors, queryCovariates,
                     numQueryCovariates);
    }

    const glm::dvec3 qPt = kriging_math::latLonToUnitSphere(latDeg, lonDeg);
    const double safeRangeKm = std::max(1.0, params_.rangeKm);
    const double timeRangeSec = params_.timeRangeHours * 3600.0;
    const double maxDtSec = 3.5 * timeRangeSec;

    struct Candidate {
        size_t idx;
        double normDist;
        double distKm;
        int64_t effTs;
    };
    thread_local std::vector<Candidate> validCands;
    thread_local std::vector<glm::dvec3> pts;
    thread_local std::vector<double> elevKm;
    thread_local std::vector<double> resVec;
    thread_local std::vector<double> noiseVar;
    thread_local std::vector<int64_t> timestamps;
    thread_local std::vector<std::array<double, kMaxExtraCovariates>> covs;

    auto gatherCandidates = [&](int candK) {
        validCands.clear();
        const std::vector<size_t> candIdx = nearestIndices(latDeg, lonDeg, candK);
        validCands.reserve(candIdx.size());
        for (size_t idx : candIdx) {
            const auto &s = samples_[idx];
            const double dtSec =
                (s.timestampSec > 0)
                    ? std::abs(static_cast<double>(s.timestampSec - targetTimestampSec))
                    : 0.0;
            if (s.timestampSec > 0 && dtSec > maxDtSec) {
                continue;
            }
            const double dKm =
                kriging_math::chordalDistanceKm(unitPoints_[idx], qPt);
            const int64_t effTs =
                (s.timestampSec > 0) ? s.timestampSec : targetTimestampSec;
            const double dSpaceKm =
                advection_.enabled
                    ? advection::advectedDistanceKmFast(
                          unitPoints_[idx], effTs, qPt, targetTimestampSec,
                          advectionV3DKmH_)
                    : dKm;
            const double normDist =
                std::hypot(dSpaceKm / safeRangeKm, dtSec / timeRangeSec);
            validCands.push_back(Candidate{idx, normDist, dKm, effTs});
        }
    };

    const int nTotal = static_cast<int>(samples_.size());
    const int initCandK = std::min(nTotal, kNeighbors + 8);
    gatherCandidates(initCandK);
    if (validCands.size() < static_cast<size_t>(kNeighbors) &&
        initCandK < nTotal) {
        gatherCandidates(std::min(nTotal, kNeighbors * 3));
    }

    if (validCands.empty()) {
        KrigingResult priorOnly;
        priorOnly.mean = evaluateBaseline(latDeg, elevationM, baseA_, baseB_);
        priorOnly.stdDev =
            std::sqrt(std::max(0.0, params_.sill + params_.nugget));
        priorOnly.ci95Low = priorOnly.mean - kZ95 * priorOnly.stdDev;
        priorOnly.ci95High = priorOnly.mean + kZ95 * priorOnly.stdDev;
        priorOnly.localLapsePerKm =
            elevPrior_.enabled ? elevPrior_.priorSlopePerKm : 0.0;
        priorOnly.nearestKm = std::numeric_limits<double>::infinity();
        priorOnly.stationsUsed = 0;
        priorOnly.valid =
            std::isfinite(priorOnly.mean) && std::isfinite(priorOnly.stdDev);
        return priorOnly;
    }

    const size_t m =
        std::min(static_cast<size_t>(kNeighbors), validCands.size());
    if (validCands.size() > m) {
        std::nth_element(validCands.begin(),
                         validCands.begin() + static_cast<std::ptrdiff_t>(m),
                         validCands.end(),
                         [](const Candidate &a, const Candidate &b) {
                             if (a.normDist != b.normDist) {
                                 return a.normDist < b.normDist;
                             }
                             return a.distKm < b.distKm;
                         });
        validCands.resize(m);
    }

    pts.resize(m);
    elevKm.resize(m);
    resVec.resize(m);
    noiseVar.resize(m);
    timestamps.resize(m);
    const bool useExtraCov =
        (elevPrior_.numCovariates > 0 && queryCovariates != nullptr &&
         numQueryCovariates > 0);
    uint8_t minSampleCovs = kMaxExtraCovariates;
    if (useExtraCov) {
        covs.resize(m);
    }
    double nearestUsedKm = std::numeric_limits<double>::infinity();

    for (size_t i = 0; i < m; ++i) {
        const size_t idx = validCands[i].idx;
        const auto &s = samples_[idx];
        pts[i] = unitPoints_[idx];
        elevKm[i] = s.elevationM * 1e-3;
        resVec[i] = residuals_[idx];
        noiseVar[i] = s.noiseVar;
        timestamps[i] = validCands[i].effTs;
        if (useExtraCov) {
            covs[i] = s.covariates;
            minSampleCovs = std::min(minSampleCovs, s.numCovariates);
        }
        if (validCands[i].distKm < nearestUsedKm) {
            nearestUsedKm = validCands[i].distKm;
        }
    }

    return solveLocalSystem(pts, elevKm, resVec, noiseVar, &timestamps,
                            useExtraCov ? &covs : nullptr,
                            useExtraCov ? minSampleCovs : 0, qPt, latDeg,
                            elevationM * 1e-3, targetTimestampSec,
                            queryCovariates, numQueryCovariates, baseA_, baseB_,
                            nearestUsedKm);
}

KrigingResult LocalKriging::querySpatioTemporal(
    double latDeg, double lonDeg, double elevationM, int64_t targetTimestampSec,
    const std::vector<KrigingSample> &localSpaceTimeSamples, int maxSamples,
    const double *queryCovariates, uint8_t numQueryCovariates) const {
    if (localSpaceTimeSamples.empty() || maxSamples <= 0) {
        return KrigingResult{};
    }

    const glm::dvec3 qPt = kriging_math::latLonToUnitSphere(latDeg, lonDeg);
    const double rangeKm = std::max(1e-6, params_.rangeKm);
    const double timeRangeSec =
        std::max(1e-6, params_.timeRangeHours * 3600.0);

    // Determine baseline: use built global baseline if available, otherwise
    // fit a lightweight baseline on the provided local samples.
    double bA = baseA_;
    double bB = baseB_;
    if (!built_) {
        fitLatBaselineOnSamples(localSpaceTimeSamples, elevPrior_, bA, bB);
    }

    struct ScoredSample {
        size_t idx;
        double score;
        double arcKm;
        double spaceTimeNormDist;
    };
    std::vector<ScoredSample> scored;
    scored.reserve(localSpaceTimeSamples.size());

    std::vector<glm::dvec3> allPts(localSpaceTimeSamples.size());
    double minArcKm = std::numeric_limits<double>::infinity();

    for (size_t i = 0; i < localSpaceTimeSamples.size(); ++i) {
        const auto &s = localSpaceTimeSamples[i];
        allPts[i] = kriging_math::latLonToUnitSphere(s.latDeg, s.lonDeg);
        const double dChordKm = kriging_math::chordalDistanceKm(allPts[i], qPt);
        const double dSpaceKm =
            advection_.enabled
                ? advection::advectedDistanceKmFast(
                      allPts[i], s.timestampSec, qPt, targetTimestampSec,
                      advectionV3DKmH_)
                : dChordKm;
        const double dArcKm =
            kriging_math::greatCircleDistanceKm(allPts[i], qPt);
        if (dArcKm < minArcKm) {
            minArcKm = dArcKm;
        }
        const double dtSec =
            std::abs(static_cast<double>(s.timestampSec - targetTimestampSec));
        const double us = dSpaceKm / rangeKm;
        const double ut = dtSec / timeRangeSec;
        const double corr =
            kriging_math::evaluateKernel(params_.kernel, us) *
            kriging_math::evaluateKernel(params_.kernel, ut);
        scored.push_back(ScoredSample{i, corr, dArcKm, us * us + ut * ut});
    }

    const size_t m =
        std::min(static_cast<size_t>(maxSamples), scored.size());
    std::vector<ScoredSample> selected;
    selected.reserve(m);
    if (scored.size() <= m) {
        selected = std::move(scored);
    } else {
        std::sort(scored.begin(), scored.end(),
                  [](const ScoredSample &a, const ScoredSample &b) {
                      if (a.score != b.score) {
                          return a.score > b.score;
                      }
                      return a.spaceTimeNormDist < b.spaceTimeNormDist;
                  });

        std::unordered_map<std::string, int> stnCount;
        stnCount.reserve(32);
        std::vector<uint8_t> taken(scored.size(), 0);
        constexpr int kMaxPerStation = 3;

        for (size_t k = 0; k < scored.size() && selected.size() < m; ++k) {
            const std::string &sid = localSpaceTimeSamples[scored[k].idx].stationId;
            if (!sid.empty()) {
                int &cnt = stnCount[sid];
                if (cnt >= kMaxPerStation) continue;
                ++cnt;
            }
            taken[k] = 1;
            selected.push_back(scored[k]);
        }
        for (size_t k = 0; k < scored.size() && selected.size() < m; ++k) {
            if (!taken[k]) {
                selected.push_back(scored[k]);
            }
        }
    }

    std::vector<glm::dvec3> pts(m);
    std::vector<double> elevKm(m);
    std::vector<double> resVec(m);
    std::vector<double> noiseVar(m);
    std::vector<int64_t> timestamps(m);
    const bool useExtraCov =
        (elevPrior_.numCovariates > 0 && queryCovariates != nullptr &&
         numQueryCovariates > 0);
    std::vector<std::array<double, kMaxExtraCovariates>> covs;
    uint8_t minSampleCovs = kMaxExtraCovariates;
    if (useExtraCov) {
        covs.resize(m);
    }

    double nearestUsedKm = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < m; ++i) {
        const size_t idx = selected[i].idx;
        const auto &s = localSpaceTimeSamples[idx];
        pts[i] = allPts[idx];
        elevKm[i] = s.elevationM * 1e-3;
        resVec[i] =
            s.value - evaluateBaseline(s.latDeg, s.elevationM, bA, bB);
        noiseVar[i] = s.noiseVar;
        timestamps[i] = s.timestampSec;
        if (useExtraCov) {
            covs[i] = s.covariates;
            minSampleCovs = std::min(minSampleCovs, s.numCovariates);
        }
        if (selected[i].arcKm < nearestUsedKm) {
            nearestUsedKm = selected[i].arcKm;
        }
    }

    return solveLocalSystem(pts, elevKm, resVec, noiseVar, &timestamps,
                            useExtraCov ? &covs : nullptr,
                            useExtraCov ? minSampleCovs : 0, qPt, latDeg,
                            elevationM * 1e-3, targetTimestampSec,
                            queryCovariates, numQueryCovariates, bA, bB,
                            nearestUsedKm);
}

// ============================================================================
// Universal Spatial MAD + Huber Anti-Outlier QC
// ============================================================================

size_t filterOutliersSpatialMAD(std::vector<KrigingSample> &samples,
                                double minScale, double rejectZ, double huberZ,
                                double maxRadiusKm,
                                std::vector<SpatialMadRejection> *outRejected) {
    const size_t n = samples.size();
    if (n < 4) {
        return 0;
    }

    const double safeMinScale = std::max(minScale, 1e-9);
    const double safeHuberZ = std::max(huberZ, 1e-9);
    const double clampedArcRad =
        std::clamp(maxRadiusKm / kriging_math::kEarthRadiusKm, 0.0, kPi);
    const double maxChord = 2.0 * std::sin(0.5 * clampedArcRad);
    const double maxChordSq = maxChord * maxChord;

    std::vector<uint8_t> rejected(n, 0);
    std::vector<double> zScores(n, 0.0);
    std::vector<const char *> rejectReasons(n, "");
    std::vector<glm::dvec3> unitPoints(n);
    for (size_t i = 0; i < n; ++i) {
        if (!std::isfinite(samples[i].latDeg) ||
            !std::isfinite(samples[i].lonDeg) ||
            !std::isfinite(samples[i].elevationM) ||
            !std::isfinite(samples[i].value)) {
            rejected[i] = 1;
            rejectReasons[i] = "non_finite";
            unitPoints[i] = glm::dvec3(1.0, 0.0, 0.0);
        } else {
            unitPoints[i] = kriging_math::latLonToUnitSphere(samples[i].latDeg,
                                                              samples[i].lonDeg);
        }
    }

    SphereKDTree tree;
    tree.build(unitPoints);

    std::vector<double> adjustedNoiseVar(n, -1.0);

    auto medianSmall = [](std::array<double, 12> &arr, size_t cnt) -> double {
        std::sort(arr.begin(), arr.begin() + static_cast<std::ptrdiff_t>(cnt));
        if ((cnt & 1U) == 1U) {
            return arr[cnt / 2];
        }
        return 0.5 * (arr[cnt / 2 - 1] + arr[cnt / 2]);
    };

    auto processRange = [&](size_t begin, size_t end) {
        std::array<size_t, 13> nbIndices{};
        std::array<double, 12> nbVals{};
        std::array<double, 12> absDevs{};

        for (size_t i = begin; i < end; ++i) {
            if (rejected[i] != 0) {
                continue;
            }
            const double val = samples[i].value;
            if (!std::isfinite(val)) {
                rejected[i] = 1;
                rejectReasons[i] = "non_finite";
                continue;
            }

            const size_t found = tree.knnQueryIndicesRadius(
                unitPoints[i], 13, maxChordSq, nbIndices.data());
            size_t cnt = 0;
            for (size_t k = 0; k < found; ++k) {
                const size_t idx = nbIndices[k];
                if (idx == i) {
                    continue;
                }
                const double nbVal = samples[idx].value;
                if (!std::isfinite(nbVal)) {
                    continue;
                }
                nbVals[cnt++] = nbVal;
                if (cnt == 12) {
                    break;
                }
            }

            if (cnt < 3) {
                continue;
            }

            const double med = medianSmall(nbVals, cnt);
            for (size_t j = 0; j < cnt; ++j) {
                absDevs[j] = std::abs(nbVals[j] - med);
            }
            const double mad = 1.4826 * medianSmall(absDevs, cnt);
            const double scale = std::max(mad, safeMinScale);
            const double z = std::abs(val - med) / scale;

            if (z > rejectZ) {
                rejected[i] = 1;
                zScores[i] = z;
                rejectReasons[i] = "spatial_mad_outlier";
            } else if (z > safeHuberZ) {
                const double ratio = z / safeHuberZ;
                adjustedNoiseVar[i] =
                    std::max(samples[i].noiseVar,
                             0.25 * safeMinScale * safeMinScale) *
                    ratio * ratio;
            }
        }
    };

    if (n > 2000) {
        const unsigned int hwThreads = std::thread::hardware_concurrency();
        const size_t numThreads =
            std::max<size_t>(1, std::min<size_t>(hwThreads == 0 ? 4 : hwThreads,
                                                 n / 500));
        if (numThreads > 1) {
            std::vector<std::thread> workers;
            workers.reserve(numThreads - 1);
            const size_t chunk = (n + numThreads - 1) / numThreads;
            for (size_t t = 1; t < numThreads; ++t) {
                const size_t begin = t * chunk;
                if (begin >= n) {
                    break;
                }
                const size_t end = std::min(n, begin + chunk);
                workers.emplace_back(processRange, begin, end);
            }
            processRange(0, std::min(n, chunk));
            for (auto &w : workers) {
                w.join();
            }
        } else {
            processRange(0, n);
        }
    } else {
        processRange(0, n);
    }

    size_t writeIdx = 0;
    size_t rejectedCount = 0;
    for (size_t i = 0; i < n; ++i) {
        if (rejected[i] != 0) {
            ++rejectedCount;
            if (outRejected) {
                outRejected->push_back(
                    {samples[i], zScores[i], rejectReasons[i]});
            }
            continue;
        }
        if (adjustedNoiseVar[i] >= 0.0) {
            samples[i].noiseVar = adjustedNoiseVar[i];
        }
        if (writeIdx != i) {
            samples[writeIdx] = std::move(samples[i]);
        }
        ++writeIdx;
    }
    samples.resize(writeIdx);
    return rejectedCount;
}
