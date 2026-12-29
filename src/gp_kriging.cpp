#include "gp_kriging.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <thread>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kSqrt3 = 1.73205080756887729353;
constexpr double kSqrt5 = 2.23606797749978969641;

} // namespace

glm::dvec3 SphericalGP::latLonToUnitSphere(double latDeg, double lonDeg) {
    const double latRad = latDeg * kDegToRad;
    const double lonRad = lonDeg * kDegToRad;
    const double cosLat = std::cos(latRad);
    return glm::dvec3(cosLat * std::cos(lonRad), cosLat * std::sin(lonRad),
                      std::sin(latRad));
}

double SphericalGP::chordalDistance(const glm::dvec3 &a, const glm::dvec3 &b) {
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    const double dz = a.z - b.z;
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

double SphericalGP::kernel(double chordalDist) const {
    const double s = chordalDist / lengthScaleChord_;
    if (hp_.matern52) {
        const double u = kSqrt5 * s;
        return signalVar_ * (1.0 + u + (5.0 / 3.0) * s * s) * std::exp(-u);
    }
    const double u = kSqrt3 * s;
    return signalVar_ * (1.0 + u) * std::exp(-u);
}

bool SphericalGP::choleskyFactorize(const std::vector<double> &mat, size_t n,
                                    std::vector<double> &outL) const {
    outL.assign(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        const double *rowI = outL.data() + i * n;
        for (size_t j = 0; j <= i; ++j) {
            const double *rowJ = outL.data() + j * n;
            double sum = mat[i * n + j];
            for (size_t k = 0; k < j; ++k) {
                sum -= rowI[k] * rowJ[k];
            }
            if (i == j) {
                if (!(sum > 0.0) || !std::isfinite(sum)) {
                    return false;
                }
                outL[i * n + j] = std::sqrt(sum);
            } else {
                outL[i * n + j] = sum / outL[j * n + j];
            }
        }
    }
    return true;
}

void SphericalGP::fit(const std::vector<GeoObservation> &obs,
                      const GPHyperparams &hp) {
    obs_.clear();
    obs_.reserve(obs.size());
    for (const auto &o : obs) {
        if (std::isfinite(o.latDeg) && std::isfinite(o.lonDeg) &&
            std::isfinite(o.value)) {
            obs_.push_back(o);
        }
    }
    hp_ = hp;
    hp_.lengthScaleKm = std::max(hp_.lengthScaleKm, 1e-3);
    hp_.signalStd = std::max(hp_.signalStd, 1e-6);
    hp_.noiseStd = std::max(hp_.noiseStd, 0.0);

    lengthScaleChord_ = hp_.lengthScaleKm / kEarthRadiusKm;
    signalVar_ = hp_.signalStd * hp_.signalStd;

    const size_t n = obs_.size();
    points_.clear();
    cholL_.clear();
    alpha_.clear();
    priorMean_ = 0.0;
    fitted_ = false;

    if (n == 0) {
        return;
    }

    points_.reserve(n);
    double sumY = 0.0;
    for (const auto &o : obs_) {
        points_.push_back(latLonToUnitSphere(o.latDeg, o.lonDeg));
        sumY += o.value;
    }
    priorMean_ = sumY / static_cast<double>(n);

    // Build K + noise^2 * I
    const double noiseVar = hp_.noiseStd * hp_.noiseStd;
    std::vector<double> cov(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        cov[i * n + i] = signalVar_ + noiseVar;
        for (size_t j = i + 1; j < n; ++j) {
            const double kVal = kernel(chordalDistance(points_[i], points_[j]));
            cov[i * n + j] = kVal;
            cov[j * n + i] = kVal;
        }
    }

    // Cholesky factorization with progressive jitter fallback
    static constexpr double kJitterScales[] = {0.0,  1e-10, 1e-8, 1e-6,
                                               1e-4, 1e-2,  1e-1};
    bool ok = false;
    std::vector<double> covJittered = cov;
    for (double scale : kJitterScales) {
        if (scale > 0.0) {
            const double jitter = scale * signalVar_;
            for (size_t i = 0; i < n; ++i) {
                covJittered[i * n + i] = cov[i * n + i] + jitter;
            }
        }
        if (choleskyFactorize(covJittered, n, cholL_)) {
            ok = true;
            break;
        }
    }

    if (!ok) {
        cholL_.clear();
        alpha_.clear();
        return;
    }

    // Forward substitution: L * z = (y - priorMean)
    std::vector<double> z(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        double sum = obs_[i].value - priorMean_;
        const double *rowI = cholL_.data() + i * n;
        for (size_t j = 0; j < i; ++j) {
            sum -= rowI[j] * z[j];
        }
        z[i] = sum / rowI[i];
    }

    // Backward substitution: L^T * alpha = z
    alpha_.assign(n, 0.0);
    for (size_t ii = n; ii-- > 0;) {
        double sum = z[ii];
        for (size_t j = ii + 1; j < n; ++j) {
            sum -= cholL_[j * n + ii] * alpha_[j];
        }
        alpha_[ii] = sum / cholL_[ii * n + ii];
    }

    fitted_ = true;
}

GPPrediction SphericalGP::predict(double latDeg, double lonDeg) const {
    if (!fitted_ || obs_.empty()) {
        return GPPrediction{priorMean_, hp_.signalStd};
    }

    const size_t n = obs_.size();
    const glm::dvec3 p = latLonToUnitSphere(latDeg, lonDeg);

    std::vector<double> kStar(n);
    double mean = priorMean_;
    for (size_t i = 0; i < n; ++i) {
        const double kVal = kernel(chordalDistance(p, points_[i]));
        kStar[i] = kVal;
        mean += kVal * alpha_[i];
    }

    // Forward substitution: L * v = kStar
    std::vector<double> v(n, 0.0);
    double vNormSq = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double *rowI = cholL_.data() + i * n;
        double sum = kStar[i];
        for (size_t j = 0; j < i; ++j) {
            sum -= rowI[j] * v[j];
        }
        const double vi = sum / rowI[i];
        v[i] = vi;
        vNormSq += vi * vi;
    }

    const double var = std::max(0.0, signalVar_ - vNormSq);
    return GPPrediction{mean, std::sqrt(var)};
}

void SphericalGP::evaluateEquirectangularGrid(int width, int height,
                                              std::vector<float> &outRG,
                                              float &outMin,
                                              float &outMax) const {
    if (width <= 0 || height <= 0) {
        outRG.clear();
        outMin = 0.0f;
        outMax = 0.0f;
        return;
    }

    const size_t w = static_cast<size_t>(width);
    const size_t h = static_cast<size_t>(height);
    outRG.resize(w * h * 2);

    if (!fitted_ || obs_.empty()) {
        const float m = static_cast<float>(priorMean_);
        for (size_t idx = 0; idx < w * h; ++idx) {
            outRG[idx * 2 + 0] = m;
            outRG[idx * 2 + 1] = 1.0f;
        }
        outMin = m;
        outMax = m;
        return;
    }

    // Precompute trig tables for pixel-center rows (lat: +90 -> -90) and cols (lon: -180 -> +180)
    std::vector<double> cosLat(h), sinLat(h);
    for (size_t r = 0; r < h; ++r) {
        const double latDeg =
            (h > 0) ? (90.0 - 180.0 * (static_cast<double>(r) + 0.5) /
                                  static_cast<double>(h))
                    : 0.0;
        const double latRad = latDeg * kDegToRad;
        cosLat[r] = std::cos(latRad);
        sinLat[r] = std::sin(latRad);
    }

    std::vector<double> cosLon(w), sinLon(w);
    for (size_t c = 0; c < w; ++c) {
        const double lonDeg =
            (w > 0) ? (-180.0 + 360.0 * (static_cast<double>(c) + 0.5) /
                                    static_cast<double>(w))
                    : 0.0;
        const double lonRad = lonDeg * kDegToRad;
        cosLon[c] = std::cos(lonRad);
        sinLon[c] = std::sin(lonRad);
    }

    const size_t n = obs_.size();
    const double invSignalStd = 1.0 / hp_.signalStd;
    const double *Ldata = cholL_.data();
    const double *alphaData = alpha_.data();
    const glm::dvec3 *ptsData = points_.data();

    const unsigned int hwThreads = std::thread::hardware_concurrency();
    const size_t numThreads =
        (h >= 16 && n >= 8 && hwThreads > 1)
            ? std::min<size_t>({static_cast<size_t>(hwThreads), 8, h})
            : 1;

    std::vector<float> threadMin(numThreads,
                                 std::numeric_limits<float>::infinity());
    std::vector<float> threadMax(numThreads,
                                 -std::numeric_limits<float>::infinity());

    auto worker = [&](size_t tid, size_t rowBegin, size_t rowEnd) {
        std::vector<double> kStar(n);
        std::vector<double> v(n);
        float localMin = std::numeric_limits<float>::infinity();
        float localMax = -std::numeric_limits<float>::infinity();

        for (size_t r = rowBegin; r < rowEnd; ++r) {
            const double cLat = cosLat[r];
            const double sLat = sinLat[r];
            float *rowOut = outRG.data() + r * w * 2;

            for (size_t c = 0; c < w; ++c) {
                const double px = cLat * cosLon[c];
                const double py = cLat * sinLon[c];
                const double pz = sLat;

                double mean = priorMean_;
                for (size_t i = 0; i < n; ++i) {
                    const double dx = px - ptsData[i].x;
                    const double dy = py - ptsData[i].y;
                    const double dz = pz - ptsData[i].z;
                    const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
                    const double kVal = kernel(dist);
                    kStar[i] = kVal;
                    mean += kVal * alphaData[i];
                }

                double vNormSq = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    const double *rowI = Ldata + i * n;
                    double sum = kStar[i];
                    for (size_t j = 0; j < i; ++j) {
                        sum -= rowI[j] * v[j];
                    }
                    const double vi = sum / rowI[i];
                    v[i] = vi;
                    vNormSq += vi * vi;
                }

                const double stdDev = std::sqrt(std::max(0.0, signalVar_ - vNormSq));
                const float meanF = static_cast<float>(mean);
                const float normUnc = static_cast<float>(
                    std::clamp(stdDev * invSignalStd, 0.0, 1.0));

                rowOut[c * 2 + 0] = meanF;
                rowOut[c * 2 + 1] = normUnc;

                if (meanF < localMin) localMin = meanF;
                if (meanF > localMax) localMax = meanF;
            }
        }

        threadMin[tid] = localMin;
        threadMax[tid] = localMax;
    };

    if (numThreads == 1) {
        worker(0, 0, h);
    } else {
        std::vector<std::thread> threads;
        threads.reserve(numThreads);
        const size_t chunk = (h + numThreads - 1) / numThreads;
        for (size_t t = 0; t < numThreads; ++t) {
            const size_t r0 = t * chunk;
            const size_t r1 = std::min(h, r0 + chunk);
            if (r0 < r1) {
                threads.emplace_back(worker, t, r0, r1);
            }
        }
        for (auto &th : threads) {
            th.join();
        }
    }

    float gMin = std::numeric_limits<float>::infinity();
    float gMax = -std::numeric_limits<float>::infinity();
    for (size_t t = 0; t < numThreads; ++t) {
        if (threadMin[t] < gMin) gMin = threadMin[t];
        if (threadMax[t] > gMax) gMax = threadMax[t];
    }
    outMin = std::isfinite(gMin) ? gMin : 0.0f;
    outMax = std::isfinite(gMax) ? gMax : 0.0f;
}

std::vector<GeoObservation>
SphericalGP::nearestObservations(double latDeg, double lonDeg, size_t k) const {
    if (obs_.empty() || k == 0) {
        return {};
    }

    const glm::dvec3 p = latLonToUnitSphere(latDeg, lonDeg);
    const size_t n = obs_.size();
    const size_t count = std::min(k, n);

    std::vector<std::pair<double, size_t>> distIdx;
    distIdx.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const double d = chordalDistance(p, points_[i]);
        distIdx.emplace_back(d, i);
    }

    std::partial_sort(distIdx.begin(), distIdx.begin() + static_cast<std::ptrdiff_t>(count),
                      distIdx.end(),
                      [](const auto &a, const auto &b) { return a.first < b.first; });

    std::vector<GeoObservation> result;
    result.reserve(count);
    for (size_t i = 0; i < count; ++i) {
        result.push_back(obs_[distIdx[i].second]);
    }
    return result;
}
