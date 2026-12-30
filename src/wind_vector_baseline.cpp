#include "wind_vector_baseline.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <numbers>

namespace fs = std::filesystem;

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kTwoPi = 2.0 * kPi;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kRadToDeg = 180.0 / kPi;
constexpr double kEarthRadiusM = 6'371'000.0;
constexpr double kEarthOmegaRadS = 7.2921159e-5; // rad/s

// In-place Cholesky factorization A = L * L^T (lower triangular stored in A).
// Returns false if A is not positive definite.
bool choleskyDecompose(std::vector<double> &A, size_t n) {
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            double sum = A[i * n + j];
            for (size_t k = 0; k < j; ++k) {
                sum -= A[i * n + k] * A[j * n + k];
            }
            if (i == j) {
                if (sum <= 1e-12 || !std::isfinite(sum)) {
                    return false;
                }
                A[i * n + j] = std::sqrt(sum);
            } else {
                A[i * n + j] = sum / A[j * n + j];
            }
        }
    }
    return true;
}

// Solves (L * L^T) * x = b given lower-triangular Cholesky factor L.
void choleskySolve(const std::vector<double> &L, size_t n,
                   const std::vector<double> &b, std::vector<double> &x) {
    x.resize(n);
    // Forward substitution: L * y = b
    for (size_t i = 0; i < n; ++i) {
        double sum = b[i];
        for (size_t k = 0; k < i; ++k) {
            sum -= L[i * n + k] * x[k];
        }
        x[i] = sum / L[i * n + i];
    }
    // Backward substitution: L^T * x = y
    for (size_t ii = n; ii > 0; --ii) {
        const size_t i = ii - 1;
        double sum = x[i];
        for (size_t k = i + 1; k < n; ++k) {
            sum -= L[k * n + i] * x[k];
        }
        x[i] = sum / L[i * n + i];
    }
}

double medianOf(std::vector<double> &v) {
    if (v.empty()) return 0.0;
    const size_t mid = v.size() / 2;
    std::nth_element(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(mid),
                     v.end());
    double m = v[mid];
    if ((v.size() & 1u) == 0u) {
        const auto maxLower =
            std::max_element(v.begin(),
                             v.begin() + static_cast<std::ptrdiff_t>(mid));
        m = 0.5 * (m + *maxLower);
    }
    return m;
}

} // namespace

// ============================================================================
// WindVec2
// ============================================================================

double WindVec2::speed() const {
    return valid ? std::hypot(u, v) : 0.0;
}

WindVec2 WindVec2::normalized() const {
    if (!valid || !std::isfinite(u) || !std::isfinite(v)) {
        return {};
    }
    const double mag = std::hypot(u, v);
    if (mag <= 1e-12) {
        return {};
    }
    return WindVec2{u / mag, v / mag, true};
}

// ============================================================================
// L1WindGrid
// ============================================================================

bool L1WindGrid::GridData::isValid() const {
    if (width < 2 || height < 2 || numSteps < 1 || stepSec <= 0) {
        return false;
    }
    if (!std::isfinite(minLat) || !std::isfinite(maxLat) ||
        !std::isfinite(minLon) || !std::isfinite(maxLon)) {
        return false;
    }
    if (maxLat <= minLat || maxLon <= minLon) {
        return false;
    }
    const size_t expected = static_cast<size_t>(numSteps) *
                            static_cast<size_t>(height) *
                            static_cast<size_t>(width);
    return u.size() == expected && v.size() == expected;
}

bool L1WindGrid::setGrid(GridData data) {
    if (!data.isValid()) {
        return false;
    }
    auto sp = std::make_shared<const GridData>(std::move(data));
    std::lock_guard<std::mutex> lock(mutex_);
    grid_ = std::move(sp);
    return true;
}

void L1WindGrid::clear() {
    std::lock_guard<std::mutex> lock(mutex_);
    grid_.reset();
}

bool L1WindGrid::hasGrid() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return grid_ != nullptr;
}

WindVec2 L1WindGrid::sample(double latDeg, double lonDeg,
                            int64_t timestampSec) const {
    std::shared_ptr<const GridData> g;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        g = grid_;
    }
    if (!g || !std::isfinite(latDeg) || !std::isfinite(lonDeg)) {
        return {};
    }

    const int64_t endUtc =
        g->startHourUtc +
        static_cast<int64_t>(g->numSteps - 1) * static_cast<int64_t>(g->stepSec);
    constexpr int64_t kMaxStaleSec = 6 * 3600;
    if (timestampSec < g->startHourUtc - kMaxStaleSec ||
        timestampSec > endUtc + kMaxStaleSec) {
        return {};
    }

    // Temporal interpolation weight
    double ft = 0.0;
    if (g->numSteps > 1) {
        ft = static_cast<double>(timestampSec - g->startHourUtc) /
             static_cast<double>(g->stepSec);
        ft = std::clamp(ft, 0.0, static_cast<double>(g->numSteps - 1));
    }
    const int t0 = static_cast<int>(std::floor(ft));
    const int t1 = std::min(t0 + 1, g->numSteps - 1);
    const double wt = ft - static_cast<double>(t0);

    // Latitude index (row 0 = maxLat, row height-1 = minLat)
    const double clampedLat = std::clamp(latDeg, g->minLat, g->maxLat);
    const double fy =
        (g->maxLat - clampedLat) / (g->maxLat - g->minLat) *
        static_cast<double>(g->height - 1);
    const int y0 = std::clamp(static_cast<int>(std::floor(fy)), 0, g->height - 1);
    const int y1 = std::min(y0 + 1, g->height - 1);
    const double wy = std::clamp(fy - static_cast<double>(y0), 0.0, 1.0);

    // Longitude index (optional global wrap-around)
    const double lonSpan = g->maxLon - g->minLon;
    double fx = 0.0;
    int x0 = 0;
    int x1 = 0;
    double wx = 0.0;
    if (g->wrapLon && lonSpan >= 359.0) {
        double rel = std::fmod(lonDeg - g->minLon, 360.0);
        if (rel < 0.0) rel += 360.0;
        fx = (rel / 360.0) * static_cast<double>(g->width);
        x0 = static_cast<int>(std::floor(fx)) % g->width;
        if (x0 < 0) x0 += g->width;
        x1 = (x0 + 1) % g->width;
        wx = fx - std::floor(fx);
    } else {
        const double clampedLon = std::clamp(lonDeg, g->minLon, g->maxLon);
        fx = (clampedLon - g->minLon) / lonSpan *
             static_cast<double>(g->width - 1);
        x0 = std::clamp(static_cast<int>(std::floor(fx)), 0, g->width - 1);
        x1 = std::min(x0 + 1, g->width - 1);
        wx = std::clamp(fx - static_cast<double>(x0), 0.0, 1.0);
    }

    auto sampleStep = [&](int tIdx) -> WindVec2 {
        const size_t base = static_cast<size_t>(tIdx) *
                            static_cast<size_t>(g->height) *
                            static_cast<size_t>(g->width);
        const size_t i00 = base + static_cast<size_t>(y0) * g->width + x0;
        const size_t i10 = base + static_cast<size_t>(y0) * g->width + x1;
        const size_t i01 = base + static_cast<size_t>(y1) * g->width + x0;
        const size_t i11 = base + static_cast<size_t>(y1) * g->width + x1;

        const double u0 =
            (1.0 - wx) * static_cast<double>(g->u[i00]) +
            wx * static_cast<double>(g->u[i10]);
        const double u1 =
            (1.0 - wx) * static_cast<double>(g->u[i01]) +
            wx * static_cast<double>(g->u[i11]);
        const double v0 =
            (1.0 - wx) * static_cast<double>(g->v[i00]) +
            wx * static_cast<double>(g->v[i10]);
        const double v1 =
            (1.0 - wx) * static_cast<double>(g->v[i01]) +
            wx * static_cast<double>(g->v[i11]);

        const double uVal = (1.0 - wy) * u0 + wy * u1;
        const double vVal = (1.0 - wy) * v0 + wy * v1;
        if (!std::isfinite(uVal) || !std::isfinite(vVal)) {
            return {};
        }
        return WindVec2{uVal, vVal, true};
    };

    const WindVec2 s0 = sampleStep(t0);
    if (!s0.valid) return {};
    if (t1 == t0 || wt <= 1e-12) return s0;

    const WindVec2 s1 = sampleStep(t1);
    if (!s1.valid) return s0;
    return WindVec2{(1.0 - wt) * s0.u + wt * s1.u,
                    (1.0 - wt) * s0.v + wt * s1.v, true};
}

bool L1WindGrid::saveBinary(const std::string &path) const {
    std::shared_ptr<const GridData> g;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        g = grid_;
    }
    if (!g || !g->isValid()) {
        return false;
    }

    std::error_code ec;
    const fs::path target(path);
    if (target.has_parent_path()) {
        fs::create_directories(target.parent_path(), ec);
    }
    const fs::path tmpPath = path + ".tmp";

    {
        std::ofstream out(tmpPath, std::ios::binary | std::ios::trunc);
        if (!out) return false;

        const char magic[4] = {'W', 'N', 'D', '1'};
        out.write(magic, 4);

        const int32_t w = g->width;
        const int32_t h = g->height;
        const int32_t ns = g->numSteps;
        const int32_t ss = g->stepSec;
        const uint8_t wrap = g->wrapLon ? 1u : 0u;

        out.write(reinterpret_cast<const char *>(&w), sizeof(w));
        out.write(reinterpret_cast<const char *>(&h), sizeof(h));
        out.write(reinterpret_cast<const char *>(&ns), sizeof(ns));
        out.write(reinterpret_cast<const char *>(&ss), sizeof(ss));
        out.write(reinterpret_cast<const char *>(&g->startHourUtc),
                  sizeof(g->startHourUtc));
        out.write(reinterpret_cast<const char *>(&g->minLat), sizeof(double));
        out.write(reinterpret_cast<const char *>(&g->maxLat), sizeof(double));
        out.write(reinterpret_cast<const char *>(&g->minLon), sizeof(double));
        out.write(reinterpret_cast<const char *>(&g->maxLon), sizeof(double));
        out.write(reinterpret_cast<const char *>(&wrap), sizeof(wrap));

        const auto byteCount =
            static_cast<std::streamsize>(g->u.size() * sizeof(float));
        out.write(reinterpret_cast<const char *>(g->u.data()), byteCount);
        out.write(reinterpret_cast<const char *>(g->v.data()), byteCount);
        out.flush();
        if (!out) {
            out.close();
            fs::remove(tmpPath, ec);
            return false;
        }
    }

    fs::rename(tmpPath, target, ec);
    if (ec) {
        fs::remove(tmpPath, ec);
        return false;
    }
    return true;
}

bool L1WindGrid::loadBinary(const std::string &path, int maxAgeSec) {
    std::error_code ec;
    if (!fs::exists(path, ec)) {
        return false;
    }
    if (maxAgeSec > 0) {
        const auto ftime = fs::last_write_time(path, ec);
        if (!ec) {
            const auto ageSec =
                std::chrono::duration_cast<std::chrono::seconds>(
                    fs::file_time_type::clock::now() - ftime)
                    .count();
            if (ageSec > maxAgeSec) {
                return false;
            }
        }
    }

    std::ifstream in(path, std::ios::binary);
    if (!in) return false;

    char magic[4]{};
    in.read(magic, 4);
    if (!in || std::memcmp(magic, "WND1", 4) != 0) {
        return false;
    }

    GridData data;
    int32_t w = 0, h = 0, ns = 0, ss = 0;
    uint8_t wrap = 1;
    in.read(reinterpret_cast<char *>(&w), sizeof(w));
    in.read(reinterpret_cast<char *>(&h), sizeof(h));
    in.read(reinterpret_cast<char *>(&ns), sizeof(ns));
    in.read(reinterpret_cast<char *>(&ss), sizeof(ss));
    in.read(reinterpret_cast<char *>(&data.startHourUtc),
            sizeof(data.startHourUtc));
    in.read(reinterpret_cast<char *>(&data.minLat), sizeof(double));
    in.read(reinterpret_cast<char *>(&data.maxLat), sizeof(double));
    in.read(reinterpret_cast<char *>(&data.minLon), sizeof(double));
    in.read(reinterpret_cast<char *>(&data.maxLon), sizeof(double));
    in.read(reinterpret_cast<char *>(&wrap), sizeof(wrap));
    if (!in) return false;

    // Sanity bounds to guard against corrupt files
    if (w < 2 || w > 4096 || h < 2 || h > 2048 || ns < 1 || ns > 240 ||
        ss <= 0) {
        return false;
    }

    data.width = w;
    data.height = h;
    data.numSteps = ns;
    data.stepSec = ss;
    data.wrapLon = (wrap != 0);

    const size_t nElem = static_cast<size_t>(ns) * static_cast<size_t>(h) *
                         static_cast<size_t>(w);
    data.u.resize(nElem);
    data.v.resize(nElem);
    const auto byteCount = static_cast<std::streamsize>(nElem * sizeof(float));
    in.read(reinterpret_cast<char *>(data.u.data()), byteCount);
    in.read(reinterpret_cast<char *>(data.v.data()), byteCount);
    if (!in) return false;

    return setGrid(std::move(data));
}

// ============================================================================
// WindDirectionKriging (Shared-Cholesky 2-component Kriging)
// ============================================================================

VariogramParams WindDirectionKriging::defaultVariogramParams() {
    VariogramParams p;
    p.kernel = KernelType::Matern32;
    p.nugget = 0.10;
    p.sill = 0.65;
    p.rangeKm = 180.0;
    p.timeRangeHours = 4.0;
    return p;
}

LocalKriging::HyperparamPriors WindDirectionKriging::hyperparamPriors() {
    LocalKriging::HyperparamPriors p;
    p.rangeMeanKm = 180.0;
    p.rangeLogStd = 0.9;
    p.minRangeKm = 20.0;
    p.maxRangeKm = 1500.0;
    p.nuggetMean = 0.10;
    p.nuggetLogStd = 0.9;
    p.minNugget = 0.01;
    p.maxNugget = 0.60;
    p.sillLogStd = 0.7;
    p.maxSill = 1.50;
    p.timeRangeMeanHours = 4.0;
    p.minTimeRangeHours = 0.5;
    p.maxTimeRangeHours = 24.0;
    return p;
}

void WindDirectionKriging::build(const std::vector<WindDirSample> &samples,
                                 const VariogramParams &params) {
    samples_.clear();
    unitPoints_.clear();
    params_ = params;
    built_ = false;

    samples_.reserve(samples.size());
    unitPoints_.reserve(samples.size());
    for (const auto &s : samples) {
        if (!std::isfinite(s.latDeg) || !std::isfinite(s.lonDeg) ||
            !std::isfinite(s.du) || !std::isfinite(s.dv)) {
            continue;
        }
        samples_.push_back(s);
        unitPoints_.push_back(
            kriging_math::latLonToUnitSphere(s.latDeg, s.lonDeg));
    }

    if (samples_.empty()) {
        kdTree_.clear();
        return;
    }

    kdTree_.build(unitPoints_);
    built_ = true;
}

WindDirQueryResult WindDirectionKriging::query(double latDeg, double lonDeg,
                                               int kNeighbors) const {
    return solveLocal(latDeg, lonDeg, false, 0, kNeighbors);
}

WindDirQueryResult WindDirectionKriging::querySpatioTemporal(
    double latDeg, double lonDeg, int64_t targetTimestampSec,
    int kNeighbors) const {
    return solveLocal(latDeg, lonDeg, true, targetTimestampSec, kNeighbors);
}

WindDirQueryResult WindDirectionKriging::solveLocal(double latDeg,
                                                    double lonDeg,
                                                    bool useTime,
                                                    int64_t targetTimestampSec,
                                                    int kNeighbors) const {
    WindDirQueryResult out;
    if (!built_ || samples_.empty() || !std::isfinite(latDeg) ||
        !std::isfinite(lonDeg)) {
        return out;
    }

    const int k = std::clamp(kNeighbors, 1, static_cast<int>(samples_.size()));
    const glm::dvec3 qPt = kriging_math::latLonToUnitSphere(latDeg, lonDeg);
    const auto nbrs = kdTree_.knnQuery(qPt, k);
    if (nbrs.empty()) {
        return out;
    }

    const size_t n = nbrs.size();
    const double rangeKm = std::max(1.0, params_.rangeKm);
    const double sill = std::max(1e-6, params_.sill);
    const double nugget = std::max(1e-6, params_.nugget);
    const double timeRangeSec =
        std::max(60.0, params_.timeRangeHours * 3600.0);

    std::vector<double> C(n * n, 0.0);
    std::vector<double> cVec(n, 0.0);
    std::vector<double> duVec(n, 0.0);
    std::vector<double> dvVec(n, 0.0);

    for (size_t i = 0; i < n; ++i) {
        const size_t idxI = nbrs[i].index;
        const auto &si = samples_[idxI];
        const glm::dvec3 &pi = unitPoints_[idxI];

        duVec[i] = si.du;
        dvVec[i] = si.dv;

        const double dq = kriging_math::chordalDistanceKm(qPt, pi);
        double ktQ = 1.0;
        if (useTime && targetTimestampSec > 0 && si.timestampSec > 0) {
            const double dt =
                std::abs(static_cast<double>(targetTimestampSec - si.timestampSec));
            ktQ = kriging_math::evaluateKernel(KernelType::Exponential,
                                               dt / timeRangeSec);
        }
        cVec[i] = sill *
                  kriging_math::evaluateKernel(params_.kernel, dq / rangeKm) *
                  ktQ;

        const double obsVar = std::max(0.0, si.noiseVar);
        C[i * n + i] = sill + nugget + obsVar;

        for (size_t j = 0; j < i; ++j) {
            const size_t idxJ = nbrs[j].index;
            const auto &sj = samples_[idxJ];
            const double dij =
                kriging_math::chordalDistanceKm(pi, unitPoints_[idxJ]);
            double ktIJ = 1.0;
            if (useTime && si.timestampSec > 0 && sj.timestampSec > 0) {
                const double dt = std::abs(
                    static_cast<double>(si.timestampSec - sj.timestampSec));
                ktIJ = kriging_math::evaluateKernel(KernelType::Exponential,
                                                    dt / timeRangeSec);
            }
            const double cov =
                sill *
                kriging_math::evaluateKernel(params_.kernel, dij / rangeKm) *
                ktIJ;
            C[i * n + j] = cov;
            C[j * n + i] = cov;
        }
    }

    // Shared Cholesky factorization (with small diagonal jitter if needed)
    std::vector<double> L = C;
    if (!choleskyDecompose(L, n)) {
        L = C;
        for (size_t i = 0; i < n; ++i) {
            L[i * n + i] += 1e-4 * sill;
        }
        if (!choleskyDecompose(L, n)) {
            return out;
        }
    }

    // Solve C * alpha_u = du, C * alpha_v = dv, C * w = cVec using the SAME L
    std::vector<double> alphaU;
    std::vector<double> alphaV;
    std::vector<double> weights;
    choleskySolve(L, n, duVec, alphaU);
    choleskySolve(L, n, dvVec, alphaV);
    choleskySolve(L, n, cVec, weights);

    double duHat = 0.0;
    double dvHat = 0.0;
    double explained = 0.0;
    for (size_t i = 0; i < n; ++i) {
        duHat += cVec[i] * alphaU[i];
        dvHat += cVec[i] * alphaV[i];
        explained += cVec[i] * weights[i];
    }

    const double postVar = std::max(0.0, sill - explained);
    const double postStd = std::sqrt(postVar);

    out.duMean = duHat;
    out.dvMean = dvHat;
    out.duStd = postStd;
    out.dvStd = postStd;
    out.nearestKm = nbrs[0].distanceKm;
    out.stationsUsed = static_cast<int>(n);
    out.valid = std::isfinite(duHat) && std::isfinite(dvHat) &&
                std::isfinite(postStd);
    return out;
}

// ============================================================================
// WindVectorBaseline
// ============================================================================

void WindVectorBaseline::setL1Grid(std::shared_ptr<const L1WindGrid> grid) {
    std::lock_guard<std::mutex> lock(mutex_);
    l1Grid_ = std::move(grid);
}

void WindVectorBaseline::setL1Callback(L1WindCallback cb) {
    std::lock_guard<std::mutex> lock(mutex_);
    l1Callback_ = std::move(cb);
}

void WindVectorBaseline::setMslpFallback(MslpSamplerHpa mslpHpaFn,
                                         bool isLandDefault) {
    std::lock_guard<std::mutex> lock(mutex_);
    mslpFallback_ = std::move(mslpHpaFn);
    mslpIsLandDefault_ = isLandDefault;
}

WindVec2 WindVectorBaseline::sampleL1BaselineUV(double latDeg, double lonDeg,
                                                int64_t timestampSec) const {
    L1WindCallback cb;
    std::shared_ptr<const L1WindGrid> grid;
    MslpSamplerHpa mslpFn;
    bool isLand = true;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        cb = l1Callback_;
        grid = l1Grid_;
        mslpFn = mslpFallback_;
        isLand = mslpIsLandDefault_;
    }

    if (cb) {
        const WindVec2 w = cb(latDeg, lonDeg, timestampSec);
        if (w.valid) return w;
    }
    if (grid) {
        const WindVec2 w = grid->sample(latDeg, lonDeg, timestampSec);
        if (w.valid) return w;
    }
    if (mslpFn) {
        return geostrophicFromMslp(latDeg, lonDeg, timestampSec, mslpFn,
                                   isLand);
    }
    return {};
}

double WindVectorBaseline::modulateSpeedBaseline(double chelsa10m,
                                                 double chelsa10mCoarse,
                                                 const WindVec2 &l1UV) {
    const double base = std::max(0.5, chelsa10m);
    if (!l1UV.valid) {
        return base;
    }
    const double vL1 = l1UV.speed();
    if (!std::isfinite(vL1)) {
        return base;
    }
    const double coarse = std::max(0.5, chelsa10mCoarse);
    const double ratio = std::clamp(vL1 / coarse, 0.35, 3.0);
    return std::max(0.5, base * ratio);
}

double WindVectorBaseline::wrapDeg360(double deg) {
    if (!std::isfinite(deg)) return 0.0;
    double w = std::fmod(deg, 360.0);
    if (w < 0.0) w += 360.0;
    if (w >= 360.0 - 1e-12) w = 0.0;
    return w;
}

double WindVectorBaseline::angularDiffDeg(double aDeg, double bDeg) {
    double d = std::fmod(aDeg - bDeg + 180.0, 360.0);
    if (d <= 0.0) d += 360.0;
    return d - 180.0;
}

WindVec2 WindVectorBaseline::metDirSpeedToUV(double dirFromDeg,
                                             double speedMs) {
    if (!std::isfinite(dirFromDeg) || !std::isfinite(speedMs) ||
        speedMs < 0.0) {
        return {};
    }
    const double rad = wrapDeg360(dirFromDeg) * kDegToRad;
    return WindVec2{-speedMs * std::sin(rad), -speedMs * std::cos(rad), true};
}

double WindVectorBaseline::uvToMetDirDeg(double u, double v) {
    if (!std::isfinite(u) || !std::isfinite(v) ||
        (std::abs(u) < 1e-15 && std::abs(v) < 1e-15)) {
        return 0.0;
    }
    return wrapDeg360(std::atan2(-u, -v) * kRadToDeg);
}

bool WindVectorBaseline::isValidDirectionObs(double speedMs,
                                             double dirFromDeg) {
    if (!std::isfinite(speedMs) || !std::isfinite(dirFromDeg)) {
        return false;
    }
    if (speedMs < kCalmSpeedMs || dirFromDeg < 0.0 || dirFromDeg > 360.0) {
        return false;
    }
    // Guard against WMO SYNOP (dd=00) / METAR (00000KT) / CWOP (000/000) calm
    // sentinel encoding 0 deg at very low wind speed.
    if (std::abs(dirFromDeg) < 1e-6 && speedMs < kZeroDirCalmGuardMs) {
        return false;
    }
    return true;
}

double WindVectorBaseline::directionNoiseVar(double speedMs, QualityTier tier) {
    double tierVar = 0.04;
    switch (tier) {
    case QualityTier::ReferencePyranometer:
        tierVar = 0.03;
        break;
    case QualityTier::OfficialNMHS:
        tierVar = 0.04;
        break;
    case QualityTier::OfficialAviation:
        tierVar = 0.06;
        break;
    case QualityTier::CitizenIoT:
        tierVar = 0.20;
        break;
    }
    const double v = std::max(0.0, std::isfinite(speedMs) ? speedMs : 0.0);
    constexpr double kC0 = 0.6;
    constexpr double kV0 = 0.5;
    return tierVar + (kC0 * kC0) / (v * v + kV0 * kV0);
}

double WindVectorBaseline::speedLogRatioNoiseVar(double speedMs,
                                                 double speedNoiseVar) {
    const double v = std::max(0.0, std::isfinite(speedMs) ? speedMs : 0.0);
    const double var =
        std::max(0.0, std::isfinite(speedNoiseVar) ? speedNoiseVar : 0.25);
    const double denom = v + WindBaseline::kLogRatioEpsMs;
    return std::clamp(var / (denom * denom), 0.005, 1.0);
}

WindVec2 WindVectorBaseline::geostrophicFallbackUV(double latDeg,
                                                   double dPdxPaPerM,
                                                   double dPdyPaPerM,
                                                   double airDensityKgM3,
                                                   bool isLand) {
    if (!std::isfinite(latDeg) || !std::isfinite(dPdxPaPerM) ||
        !std::isfinite(dPdyPaPerM) || !std::isfinite(airDensityKgM3) ||
        airDensityKgM3 <= 0.1) {
        return {};
    }

    const double latRad = std::clamp(latDeg, -89.5, 89.5) * kDegToRad;
    const double f = 2.0 * kEarthOmegaRadS * std::sin(latRad);
    const double f0 = 2.0 * kEarthOmegaRadS * std::sin(10.0 * kDegToRad);

    // Smooth equatorial damping across |lat| < 10 deg to prevent 1/f blow-up
    const double eqDamp = std::tanh(std::abs(latDeg) / 10.0);
    const double signHem = (latDeg >= 0.0) ? 1.0 : -1.0;
    const double fEff = signHem * std::hypot(f, f0);

    const double ug = -eqDamp * dPdyPaPerM / (airDensityKgM3 * fEff);
    const double vg = +eqDamp * dPdxPaPerM / (airDensityKgM3 * fEff);

    // Ekman surface-layer cross-isobar inflow rotation toward low pressure:
    //   NH (lat > 0): counterclockwise (+alpha)
    //   SH (lat < 0): clockwise (-alpha)
    const double inflowRad =
        signHem * (isLand ? 22.0 : 12.0) * kDegToRad;
    const double speedReduction = isLand ? 0.55 : 0.75;

    const double ca = std::cos(inflowRad);
    const double sa = std::sin(inflowRad);
    double u = speedReduction * (ug * ca - vg * sa);
    double v = speedReduction * (ug * sa + vg * ca);

    // Physical cap (60 m/s) against pathological pressure gradients
    const double spd = std::hypot(u, v);
    if (spd > 60.0) {
        const double scale = 60.0 / spd;
        u *= scale;
        v *= scale;
    }
    return WindVec2{u, v, true};
}

WindVec2 WindVectorBaseline::geostrophicFromMslp(
    double latDeg, double lonDeg, int64_t timestampSec,
    const MslpSamplerHpa &mslpHpaFn, bool isLand, double stepKm) {
    if (!mslpHpaFn || !std::isfinite(latDeg) || !std::isfinite(lonDeg)) {
        return {};
    }
    const double stepM = std::clamp(stepKm, 5.0, 250.0) * 1000.0;
    const double cosLat =
        std::max(0.08, std::cos(std::clamp(latDeg, -85.0, 85.0) * kDegToRad));
    const double dLat = (stepM / kEarthRadiusM) * kRadToDeg;
    const double dLon = (stepM / (kEarthRadiusM * cosLat)) * kRadToDeg;

    const double pE = mslpHpaFn(latDeg, lonDeg + dLon, timestampSec);
    const double pW = mslpHpaFn(latDeg, lonDeg - dLon, timestampSec);
    const double pN =
        mslpHpaFn(std::clamp(latDeg + dLat, -89.5, 89.5), lonDeg, timestampSec);
    const double pS =
        mslpHpaFn(std::clamp(latDeg - dLat, -89.5, 89.5), lonDeg, timestampSec);
    if (!std::isfinite(pE) || !std::isfinite(pW) || !std::isfinite(pN) ||
        !std::isfinite(pS)) {
        return {};
    }

    // hPa -> Pa (* 100.0), central difference over 2 * stepM
    const double dPdx = (pE - pW) * 100.0 / (2.0 * stepM);
    const double dPdy = (pN - pS) * 100.0 / (2.0 * stepM);
    return geostrophicFallbackUV(latDeg, dPdx, dPdy, 1.225, isLand);
}

TerrainWindMod WindVectorBaseline::evaluateTerrainModFromDem(
    double latDeg, double lonDeg, double refDirFromRad,
    const ElevSampler &sampleElevM, double fineStepM, double macroStepM) {
    TerrainWindMod mod;
    if (!sampleElevM || !std::isfinite(latDeg) || !std::isfinite(lonDeg) ||
        !std::isfinite(refDirFromRad)) {
        return mod;
    }

    const double cosLat =
        std::max(0.08, std::cos(std::clamp(latDeg, -85.0, 85.0) * kDegToRad));
    const double degPerMeterLat = kRadToDeg / kEarthRadiusM;
    const double degPerMeterLon = kRadToDeg / (kEarthRadiusM * cosLat);

    const double fStep = std::clamp(fineStepM, 10.0, 500.0);
    const double mStep = std::clamp(macroStepM, 100.0, 1000.0);

    // 1. Fine slope & aspect via central differences
    const double z0 = sampleElevM(latDeg, lonDeg);
    const double zE = sampleElevM(latDeg, lonDeg + fStep * degPerMeterLon);
    const double zW = sampleElevM(latDeg, lonDeg - fStep * degPerMeterLon);
    const double zN = sampleElevM(latDeg + fStep * degPerMeterLat, lonDeg);
    const double zS = sampleElevM(latDeg - fStep * degPerMeterLat, lonDeg);

    if (!std::isfinite(z0) || !std::isfinite(zE) || !std::isfinite(zW) ||
        !std::isfinite(zN) || !std::isfinite(zS)) {
        return mod;
    }

    const double dzdE = (zE - zW) / (2.0 * fStep);
    const double dzdN = (zN - zS) / (2.0 * fStep);
    const double gradMag = std::hypot(dzdE, dzdN);

    mod.slopeRad = std::atan(gradMag);
    // Downslope aspect azimuth CW from North (where the slope faces)
    mod.aspectRad = (gradMag > 1e-9) ? std::atan2(-dzdE, -dzdN) : 0.0;
    if (mod.aspectRad < 0.0) mod.aspectRad += kTwoPi;

    // 2. High-pass sub-kilometer topographic curvature (Liston & Elder 2006
    // eq. 14) on 8-neighbor ring of radius mStep (<= 1 km, avoiding double-
    // counting 1 km CHELSA/GWA macro-exposure).
    const double dLatM = mStep * degPerMeterLat;
    const double dLonM = mStep * degPerMeterLon;
    const double diagLat = dLatM * 0.7071067811865475;
    const double diagLon = dLonM * 0.7071067811865475;

    const double zmE = sampleElevM(latDeg, lonDeg + dLonM);
    const double zmW = sampleElevM(latDeg, lonDeg - dLonM);
    const double zmN = sampleElevM(latDeg + dLatM, lonDeg);
    const double zmS = sampleElevM(latDeg - dLatM, lonDeg);
    const double zmNE = sampleElevM(latDeg + diagLat, lonDeg + diagLon);
    const double zmSW = sampleElevM(latDeg - diagLat, lonDeg - diagLon);
    const double zmNW = sampleElevM(latDeg + diagLat, lonDeg - diagLon);
    const double zmSE = sampleElevM(latDeg - diagLat, lonDeg + diagLon);

    double omegaC = 0.0;
    if (std::isfinite(zmE) && std::isfinite(zmW) && std::isfinite(zmN) &&
        std::isfinite(zmS) && std::isfinite(zmNE) && std::isfinite(zmSW) &&
        std::isfinite(zmNW) && std::isfinite(zmSE)) {
        const double c1 = (z0 - 0.5 * (zmW + zmE)) / (2.0 * mStep);
        const double c2 = (z0 - 0.5 * (zmS + zmN)) / (2.0 * mStep);
        const double c3 = (z0 - 0.5 * (zmSW + zmNE)) / (2.0 * mStep);
        const double c4 = (z0 - 0.5 * (zmNW + zmSE)) / (2.0 * mStep);
        const double rawCurv = 0.25 * (c1 + c2 + c3 + c4);
        // Smoothly normalize to [-0.5, 0.5]
        omegaC = 0.5 * std::tanh(rawCurv / 0.08);
    }
    mod.curvature = omegaC;

    // 3. Windward/leeward slope component (Liston & Elder 2006 eq. 13)
    //    Positive on windward slope (aspect == refDirFrom), negative on lee.
    const double omegaS =
        std::clamp(mod.slopeRad * std::cos(refDirFromRad - mod.aspectRad),
                   -0.5, 0.5);

    // 4. Speed-up / leeward shelter factor W_t (Liston & Elder 2006 eq. 15)
    constexpr double kGammaSlope = 0.58;
    constexpr double kGammaCurv = 0.42;
    mod.speedFactor =
        std::clamp(1.0 + kGammaSlope * omegaS + kGammaCurv * omegaC, 0.45, 1.65);

    // 5. Ryan (1977) / MicroMet directional deflection (eq. 16):
    //    Deflects oblique flow parallel to terrain contours, capped at +-35 deg.
    constexpr double kMaxDeflRad = 35.0 * kDegToRad;
    const double defl =
        -0.5 * mod.slopeRad * std::sin(2.0 * (mod.aspectRad - refDirFromRad));
    mod.deflectionRad = std::clamp(defl, -kMaxDeflRad, kMaxDeflRad);
    return mod;
}

TerrainWindMod WindVectorBaseline::evaluateTerrainMod(double latDeg,
                                                      double lonDeg,
                                                      double refDirFromRad,
                                                      ElevationService &elev) {
    // Use z=12 (~30 m/px mid-lat) for combined fine/macro sub-km terrain
    // derivatives without incurring excessive tile fetches.
    auto sampler = [&elev](double lat, double lon) {
        return elev.sampleDetailed(lat, lon, 12);
    };
    return evaluateTerrainModFromDem(latDeg, lonDeg, refDirFromRad, sampler,
                                     100.0, 500.0);
}

WindVec2 WindVectorBaseline::applyTerrainMod(const WindVec2 &baseUV,
                                             const TerrainWindMod &mod) {
    if (!baseUV.valid) return {};
    const double spd = baseUV.speed();
    if (spd <= 1e-9) {
        return WindVec2{0.0, 0.0, true};
    }
    const double dirFromDeg = uvToMetDirDeg(baseUV.u, baseUV.v);
    const double newDirDeg =
        wrapDeg360(dirFromDeg + mod.deflectionRad * kRadToDeg);
    const double newSpd = std::max(0.0, spd * mod.speedFactor);
    return metDirSpeedToUV(newDirDeg, newSpd);
}

WindVectorReconstruction WindVectorBaseline::reconstruct(
    double rSpeedMean, double rSpeedStd, double base10m, double base100m,
    bool extrapolate100m, const WindVec2 &baseUnitDir, double duMean,
    double duStd, double dvMean, double dvStd) {
    WindVectorReconstruction out;

    // 1. Speed reconstruction via exact log-normal inverse (strictly positive)
    const WindReconstruction spdRec = WindBaseline::fromLogRatio(
        rSpeedMean, rSpeedStd, base10m, base100m, extrapolate100m);
    out.speedMs = spdRec.mean;
    out.speedStdMs = spdRec.stdDev;
    out.speedCi95Low = spdRec.ci95Low;
    out.speedCi95High = spdRec.ci95High;

    // 2. Unit-direction residual reconstruction
    const WindVec2 baseUnit = baseUnitDir.normalized();
    const double bx = baseUnit.valid ? baseUnit.u : 0.0;
    const double by = baseUnit.valid ? baseUnit.v : 0.0;

    const double safeDu = std::isfinite(duMean) ? duMean : 0.0;
    const double safeDv = std::isfinite(dvMean) ? dvMean : 0.0;
    const double su = std::max(0.0, std::isfinite(duStd) ? duStd : 0.0);
    const double sv = std::max(0.0, std::isfinite(dvStd) ? dvStd : 0.0);

    const double mx = bx + safeDu;
    const double my = by + safeDv;
    const double mNorm = std::hypot(mx, my);

    // Directional coherence R combines resultant length and Kriging posterior
    // variance so R -> 0 under opposing stations or high uncertainty.
    const double varDamp = std::exp(-0.5 * (su * su + sv * sv));
    out.coherenceR = std::clamp(mNorm * varDamp, 0.0, 1.0);

    const double rSafe = std::clamp(out.coherenceR, 1e-4, 1.0);
    out.dirStdDeg =
        std::clamp(std::sqrt(-2.0 * std::log(rSafe)) * kRadToDeg, 0.0, 180.0);

    // Re-normalize direction (falling back to baseline unit dir if degenerate)
    double dx = 0.0;
    double dy = 0.0;
    if (mNorm > 1e-3) {
        dx = mx / mNorm;
        dy = my / mNorm;
        out.valid = true;
    } else if (baseUnit.valid) {
        dx = baseUnit.u;
        dy = baseUnit.v;
        out.valid = true;
    } else {
        // Completely undetermined direction
        out.u = 0.0;
        out.v = 0.0;
        out.dirFromDeg = 0.0;
        out.valid = false;
        return out;
    }

    // Scale unit direction by Kriged speed -> zero speed shrinkage!
    out.u = out.speedMs * dx;
    out.v = out.speedMs * dy;
    out.dirFromDeg = uvToMetDirDeg(dx, dy);
    return out;
}

void WindVectorBaseline::buildParticleFieldRG32F(
    int width, int height,
    const std::function<WindVec2(double latDeg, double lonDeg)> &evalFn,
    std::vector<float> &outInterleavedUV) {
    outInterleavedUV.clear();
    if (width <= 0 || height <= 0 || !evalFn) {
        return;
    }
    outInterleavedUV.resize(static_cast<size_t>(width) *
                                static_cast<size_t>(height) * 2u,
                            0.0f);

    for (int r = 0; r < height; ++r) {
        const double latDeg =
            90.0 - (static_cast<double>(r) + 0.5) * (180.0 / height);
        for (int c = 0; c < width; ++c) {
            const double lonDeg =
                -180.0 + (static_cast<double>(c) + 0.5) * (360.0 / width);
            const WindVec2 w = evalFn(latDeg, lonDeg);
            const size_t idx =
                (static_cast<size_t>(r) * static_cast<size_t>(width) +
                 static_cast<size_t>(c)) *
                2u;
            if (w.valid && std::isfinite(w.u) && std::isfinite(w.v)) {
                outInterleavedUV[idx] = static_cast<float>(w.u);
                outInterleavedUV[idx + 1] = static_cast<float>(w.v);
            }
        }
    }
}

// ============================================================================
// Circular Spatial MAD + Huber QC for Wind Direction
// ============================================================================

size_t filterDirectionOutliersCircularMAD(std::vector<WindDirSample> &samples,
                                          double rejectZ, double huberZ,
                                          double maxRadiusKm) {
    if (samples.size() < 4) {
        return 0;
    }

    std::vector<glm::dvec3> pts;
    pts.reserve(samples.size());
    for (const auto &s : samples) {
        pts.push_back(kriging_math::latLonToUnitSphere(s.latDeg, s.lonDeg));
    }

    SphereKDTree tree;
    tree.build(pts);

    const double maxChord = maxRadiusKm / kriging_math::kEarthRadiusKm;
    const double maxChordSq = maxChord * maxChord;

    std::vector<uint8_t> keep(samples.size(), 1u);
    std::vector<double> newNoiseVar(samples.size(), 0.0);
    for (size_t i = 0; i < samples.size(); ++i) {
        newNoiseVar[i] = samples[i].noiseVar;
    }

    size_t idxBuf[16];
    std::vector<double> absDevs;
    absDevs.reserve(16);

    for (size_t i = 0; i < samples.size(); ++i) {
        const auto &si = samples[i];
        if (!std::isfinite(si.du) || !std::isfinite(si.dv) ||
            !std::isfinite(si.dirFromDeg)) {
            keep[i] = 0u;
            continue;
        }

        const size_t found =
            tree.knnQueryIndicesRadius(pts[i], 13, maxChordSq, idxBuf);
        double sumU = 0.0;
        double sumV = 0.0;
        int nNbr = 0;
        for (size_t m = 0; m < found; ++m) {
            const size_t j = idxBuf[m];
            if (j == i) continue;
            const WindVec2 uDir =
                WindVectorBaseline::metDirSpeedToUV(samples[j].dirFromDeg, 1.0);
            if (!uDir.valid) continue;
            sumU += uDir.u;
            sumV += uDir.v;
            ++nNbr;
        }
        // Never drop isolated ocean/polar stations with < 3 neighbors
        if (nNbr < 3) continue;

        const double rNbr = std::hypot(sumU, sumV) / static_cast<double>(nNbr);
        if (rNbr < 0.5) continue; // Neighbors themselves are incoherent

        const double meanDirDeg =
            WindVectorBaseline::uvToMetDirDeg(sumU, sumV);

        absDevs.clear();
        for (size_t m = 0; m < found; ++m) {
            const size_t j = idxBuf[m];
            if (j == i) continue;
            absDevs.push_back(std::abs(WindVectorBaseline::angularDiffDeg(
                samples[j].dirFromDeg, meanDirDeg)));
        }
        const double madDeg = medianOf(absDevs);
        const double robustScale = std::max(10.0, 1.4826 * madDeg);

        const double devDeg = std::abs(
            WindVectorBaseline::angularDiffDeg(si.dirFromDeg, meanDirDeg));
        const double hardThresh = std::max(75.0, rejectZ * robustScale);
        const double softThresh = std::max(45.0, huberZ * robustScale);

        if (rNbr > 0.7 && si.speedMs > 3.0 && devDeg > hardThresh) {
            keep[i] = 0u;
        } else if (devDeg > softThresh) {
            const double ratio = devDeg / softThresh;
            newNoiseVar[i] = std::max(si.noiseVar, 0.04) * ratio * ratio;
        }
    }

    size_t writeIdx = 0;
    size_t rejected = 0;
    for (size_t i = 0; i < samples.size(); ++i) {
        if (keep[i]) {
            if (writeIdx != i) {
                samples[writeIdx] = std::move(samples[i]);
            }
            samples[writeIdx].noiseVar = newNoiseVar[i];
            ++writeIdx;
        } else {
            ++rejected;
        }
    }
    samples.resize(writeIdx);
    return rejected;
}
