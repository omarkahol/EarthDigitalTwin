#include "advection_geostrophic.hpp"

#include "kriging.hpp"
#include "kriging_pipeline.hpp"
#include "pressure_baseline.hpp"
#include "wind_baseline.hpp"
#include "wind_vector_baseline.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

namespace {

void check(bool cond, const char *msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << '\n';
        std::abort();
    }
}

bool choleskyCheck(const std::vector<double> &A, size_t n) {
    std::vector<double> L(n * n, 0.0);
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

void testAdvectionDistanceSymmetryAndPsd() {
    std::mt19937_64 rng(20261230ULL);
    std::uniform_real_distribution<double> uLat(45.5, 46.5);
    std::uniform_real_distribution<double> uLon(12.0, 13.0);
    std::uniform_int_distribution<int64_t> uTime(0, 6 * 3600);

    constexpr size_t n = 48;
    const int64_t t0 = 1766700000LL;
    std::vector<glm::dvec3> pts(n);
    std::vector<int64_t> ts(n);
    for (size_t i = 0; i < n; ++i) {
        pts[i] = kriging_math::latLonToUnitSphere(uLat(rng), uLon(rng));
        ts[i] = t0 + uTime(rng);
    }

    AdvectionVelocity adv{};
    adv.uMs = 25.0;
    adv.vMs = -18.0;
    adv.refLatDeg = 46.0;
    adv.refLonDeg = 12.5;
    adv.enabled = true;

    const glm::dvec3 v3D = advection::advectionVelocity3DKmH(adv);
    // Speed in 3D tangent plane must match 3.6 * hypot(u, v)
    const double expectedKmH = 3.6 * std::hypot(adv.uMs, adv.vMs);
    const double actualKmH = std::sqrt(v3D.x * v3D.x + v3D.y * v3D.y + v3D.z * v3D.z);
    check(std::abs(actualKmH - expectedKmH) < 1e-9,
          "3D tangent velocity magnitude must match 3.6 * hypot(u, v)");

    // Exact symmetry and strict PSD (Cholesky with tiny 1e-9 nugget) across all 3 kernels
    for (KernelType kernel :
         {KernelType::Matern32, KernelType::Exponential, KernelType::Spherical}) {
        std::vector<double> K(n * n, 0.0);
        const double rangeKm = 80.0;
        const double timeRangeSec = 3.0 * 3600.0;
        for (size_t i = 0; i < n; ++i) {
            K[i * n + i] = 1.0 + 1e-9;
            for (size_t j = 0; j < n; ++j) {
                if (i == j) continue;
                const double dIJ = advection::advectedDistanceKm(
                    pts[i], ts[i], pts[j], ts[j], adv);
                const double dJI = advection::advectedDistanceKm(
                    pts[j], ts[j], pts[i], ts[i], adv);
                check(std::abs(dIJ - dJI) < 1e-12,
                      "Advected distance must be exactly symmetric");
                const double dFast = advection::advectedDistanceKmFast(
                    pts[i], ts[i], pts[j], ts[j], v3D);
                check(std::abs(dIJ - dFast) < 1e-12,
                      "Fast advected distance must match full helper");
                const double dtSec =
                    std::abs(static_cast<double>(ts[i] - ts[j]));
                K[i * n + j] =
                    kriging_math::evaluateKernel(kernel, dIJ / rangeKm) *
                    kriging_math::evaluateKernel(kernel, dtSec / timeRangeSec);
            }
        }
        check(choleskyCheck(K, n),
              "Advected space-time covariance matrix must be strictly PSD");
    }

    // Exact equivalence to static chordal distance when disabled or dt == 0
    AdvectionVelocity disabled = adv;
    disabled.enabled = false;
    for (size_t i = 0; i < 10; ++i) {
        const double dStatic =
            kriging_math::chordalDistanceKm(pts[i], pts[i + 1]);
        const double dDis = advection::advectedDistanceKm(
            pts[i], ts[i], pts[i + 1], ts[i + 1], disabled);
        const double dSameT = advection::advectedDistanceKm(
            pts[i], t0, pts[i + 1], t0, adv);
        check(std::abs(dDis - dStatic) < 1e-12,
              "Disabled advection must match static chordal distance");
        check(std::abs(dSameT - dStatic) < 1e-12,
              "Zero dt advection must match static chordal distance");
    }

    // Lagrangian alignment: a point moved eastward by 36 km in 1 hour under
    // u = 10 m/s (36 km/h) must have ~0 advected distance.
    const double lat0 = 46.0;
    const double lon0 = 12.5;
    const double dLonDeg =
        36.0 / (kriging_math::kEarthRadiusKm *
                std::cos(lat0 * 3.14159265358979323846 / 180.0)) *
        (180.0 / 3.14159265358979323846);
    const glm::dvec3 p0 = kriging_math::latLonToUnitSphere(lat0, lon0);
    const glm::dvec3 p1 = kriging_math::latLonToUnitSphere(lat0, lon0 + dLonDeg);
    const AdvectionVelocity east10{10.0, 0.0, lat0, lon0, true};
    const double dLag =
        advection::advectedDistanceKm(p0, t0, p1, t0 + 3600, east10);
    check(dLag < 0.15,
          "Lagrangian separation along exact 10 m/s trajectory must be ~0 km");

    std::cout << "[PASS] Advection distance symmetry, Lagrangian alignment & PSD across all 3 kernels\n";
}

void testVelocityClampingAndCalmIncoherentDisable() {
    // 1. Calm wind (< 1.5 m/s) -> disabled
    {
        const AdvectionVelocity calm = advection::estimateAdvectionFromWindVec(
            WindVec2{0.8, 0.6, true}, 46.0, 12.5);
        check(!calm.enabled && calm.uMs == 0.0 && calm.vMs == 0.0,
              "Calm wind (< 1.5 m/s) must disable advection");
    }

    // 2. Extreme wind (> 35 m/s) -> clamped to 35 m/s preserving direction
    {
        const AdvectionVelocity extreme =
            advection::estimateAdvectionFromWindVec(WindVec2{48.0, 36.0, true},
                                                    46.0, 12.5);
        check(extreme.enabled, "Strong wind must enable advection");
        const double spd = std::hypot(extreme.uMs, extreme.vMs);
        check(std::abs(spd - 35.0) < 1e-9,
              "Advection speed must be clamped to 35 m/s");
        check(std::abs(extreme.uMs / extreme.vMs - 48.0 / 36.0) < 1e-9,
              "Clamping must preserve wind direction");
    }

    // 3. Coherent local station observations -> enabled with median velocity
    {
        std::vector<WindVectorObs> obs;
        for (int i = 0; i < 6; ++i) {
            WindVectorObs o{};
            o.latDeg = 46.0 + 0.02 * i;
            o.lonDeg = 12.5;
            o.speedMs = 10.0 + 0.5 * i;
            o.dirFromDeg = 270.0; // westerly -> blowing eastward (+u)
            obs.push_back(o);
        }
        const AdvectionVelocity adv =
            advection::estimateAdvectionFromWindObs(obs, 46.0, 12.5);
        check(adv.enabled, "Coherent westerly wind obs must enable advection");
        check(adv.uMs > 10.0 && std::abs(adv.vMs) < 1e-6,
              "Westerly wind obs must produce eastward (+u) advection");
    }

    // 4. Incoherent / opposing local wind observations (R < 0.35) -> disabled
    {
        std::vector<WindVectorObs> obs;
        const double dirs[4] = {0.0, 90.0, 180.0, 270.0};
        for (double d : dirs) {
            WindVectorObs o{};
            o.latDeg = 46.0;
            o.lonDeg = 12.5;
            o.speedMs = 8.0;
            o.dirFromDeg = d;
            obs.push_back(o);
        }
        const AdvectionVelocity adv =
            advection::estimateAdvectionFromWindObs(obs, 46.0, 12.5);
        check(!adv.enabled,
              "Incoherent/swirling wind obs (R < 0.35) must disable advection");
    }

    std::cout << "[PASS] Advection velocity clamping (35 m/s) & calm/incoherent auto-disable\n";
}

SpatioTemporalModel buildLinearPressureModel(double centerLat, double centerLon,
                                             int64_t ts, double dPdxHpaPer100Km,
                                             double dPdyHpaPer100Km) {
    constexpr double kDegToRad = 3.14159265358979323846 / 180.0;
    const double cosLat = std::max(0.1, std::cos(centerLat * kDegToRad));
    std::vector<DataPoint> pts;
    for (int iy = -2; iy <= 2; ++iy) {
        for (int ix = -2; ix <= 2; ++ix) {
            const double dxKm = ix * 40.0;
            const double dyKm = iy * 40.0;
            const double lat = centerLat + dyKm / 111.32;
            const double lon = centerLon + dxKm / (111.32 * cosLat);
            const double p = 1013.25 + (dPdxHpaPer100Km * dxKm / 100.0) +
                             (dPdyHpaPer100Km * dyKm / 100.0);
            pts.push_back({"P_" + std::to_string(iy + 2) + "_" +
                               std::to_string(ix + 2),
                           lat, lon, 100.0, p, ts, 0.04, 2});
        }
    }
    BaselineRefs refs{};
    return fitSpatioTemporalVar(pts, WeatherVar::Pressure,
                                BaselineMode::PressureMslp, refs, ts, nullptr,
                                nullptr, centerLat, centerLon);
}

void testGeostrophicWindPriorFromKrigedMslp() {
    const int64_t ts = 1766700000LL;

    // 1. No-sensor pressure model -> graceful disable
    {
        SpatioTemporalModel emptyPress{};
        emptyPress.mode = BaselineMode::PressureMslp;
        const auto res = advection::evaluateGeostrophicWindFromKriging(
            emptyPress, 46.0, 12.5, ts);
        check(!res.valid,
              "Empty pressure model must disable geostrophic wind prior");
        const auto cb = advection::makeGeostrophicWindL1Callback(
            emptyPress, nullptr, nullptr, 100.0);
        check(!cb, "Empty pressure model must return empty L1 callback");
    }

    // 2. Northern Hemisphere: pressure decreases northward (dP/dy < 0) ->
    //    geostrophic flow is eastward (u > 0), Ekman friction turns slightly
    //    toward low pressure (northward, v > 0).
    {
        const SpatioTemporalModel nhPress =
            buildLinearPressureModel(46.0, 12.5, ts, 0.0, -2.0);
        check(nhPress.hasSensors(), "NH synthetic pressure model must build");
        GeostrophicPriorConfig cfgLand{};
        cfgLand.isLand = true;
        const auto geoLand = advection::evaluateGeostrophicWindFromKriging(
            nhPress, 46.0, 12.5, ts, cfgLand);
        check(geoLand.valid, "NH geostrophic wind must be valid");
        check(geoLand.uMs > 5.0 && geoLand.vMs > 0.5,
              "NH dP/dy < 0 must yield eastward + slight northward Ekman inflow");
        check(std::abs(geoLand.equatorialWeight - 1.0) < 1e-9,
              "Mid-latitude equatorialWeight must be 1.0");

        // Ocean has less friction (drag 0.75 vs 0.55) -> faster surface wind
        GeostrophicPriorConfig cfgOcean{};
        cfgOcean.isLand = false;
        const auto geoOcean = advection::evaluateGeostrophicWindFromKriging(
            nhPress, 46.0, 12.5, ts, cfgOcean);
        check(geoOcean.valid && geoOcean.speedMs > geoLand.speedMs * 1.2,
              "Ocean drag reduction must yield stronger wind than land");

        // L1 callback must return finite log-ratio anomaly
        const auto l1Cb = advection::makeGeostrophicWindL1Callback(
            nhPress, nullptr, nullptr, 100.0, cfgLand);
        check(static_cast<bool>(l1Cb), "Valid pressure model must provide L1 cb");
        double l1Val = 0.0;
        check(l1Cb(46.0, 12.5, ts, l1Val) && std::isfinite(l1Val),
              "Geostrophic L1 callback must return finite log-ratio anomaly");

        // MSLP sampler must integrate directly with WindVectorBaseline
        const auto mslpFn = advection::makeKrigedMslpSampler(nhPress);
        const WindVec2 viaBaseline =
            WindVectorBaseline::geostrophicFromMslp(46.0, 12.5, ts, mslpFn, true);
        check(viaBaseline.valid &&
                  std::abs(viaBaseline.u - geoLand.uMs) < 1e-6 &&
                  std::abs(viaBaseline.v - geoLand.vMs) < 1e-6,
              "makeKrigedMslpSampler must match evaluateGeostrophicWindFromKriging");
    }

    // 3. Southern Hemisphere: same dP/dy < 0 -> Coriolis flips sign ->
    //    geostrophic flow is westward (u < 0), Ekman inflow still northward (v > 0).
    {
        const SpatioTemporalModel shPress =
            buildLinearPressureModel(-46.0, 12.5, ts, 0.0, -2.0);
        const auto geoSH = advection::evaluateGeostrophicWindFromKriging(
            shPress, -46.0, 12.5, ts);
        check(geoSH.valid, "SH geostrophic wind must be valid");
        check(geoSH.uMs < -5.0 && geoSH.vMs > 0.5,
              "SH dP/dy < 0 must flip Coriolis sign to westward + northward inflow");
    }

    // 4. Equatorial safety (0, 2, 5, 10, 15 deg): hard-disabled < 5 deg,
    //    smoothly ramped 5..15 deg, zero NaN/Inf blow-up.
    {
        const SpatioTemporalModel eqPress =
            buildLinearPressureModel(0.0, 12.5, ts, 0.0, -2.0);
        const auto r0 = advection::evaluateGeostrophicWindFromKriging(
            eqPress, 0.0, 12.5, ts);
        const auto r2 = advection::evaluateGeostrophicWindFromKriging(
            eqPress, 2.0, 12.5, ts);
        check(!r0.valid && !r2.valid,
              "Geostrophic prior must be disabled for |lat| < 5 deg");

        const SpatioTemporalModel lat10Press =
            buildLinearPressureModel(10.0, 12.5, ts, 0.0, -2.0);
        const auto r10 = advection::evaluateGeostrophicWindFromKriging(
            lat10Press, 10.0, 12.5, ts);
        check(r10.valid && r10.equatorialWeight > 0.45 &&
                  r10.equatorialWeight < 0.55,
              "At 10 deg (midpoint of 5..15 deg), equatorialWeight must be ~0.5");

        const SpatioTemporalModel lat15Press =
            buildLinearPressureModel(15.0, 12.5, ts, 0.0, -2.0);
        const auto r15 = advection::evaluateGeostrophicWindFromKriging(
            lat15Press, 15.0, 12.5, ts);
        check(r15.valid && std::abs(r15.equatorialWeight - 1.0) < 1e-9,
              "At 15 deg, equatorialWeight must reach 1.0");
    }

    std::cout << "[PASS] Geostrophic wind prior (NH/SH Coriolis+Ekman, drag, equatorial safety, L1 callback)\n";
}

void testMovingGaussianStormCellAndGustPreservation() {
    constexpr double kDegToRad = 3.14159265358979323846 / 180.0;
    const double lat0 = 46.0;
    const double lon0 = 12.5;
    const double cosLat = std::cos(lat0 * kDegToRad);
    const int64_t t0 = 1766700000LL;

    // Storm cell translating at v = (10 m/s East, 5 m/s North) = (36, 18) km/h
    const double uMs = 10.0;
    const double vMs = 5.0;
    const double uKmH = uMs * 3.6;
    const double vKmH = vMs * 3.6;
    const double peakMmH = 50.0;
    const double sigmaKm = 14.0;

    auto kmToLat = [&](double dyKm) { return lat0 + dyKm / 111.32; };
    auto kmToLon = [&](double dxKm) { return lon0 + dxKm / (111.32 * cosLat); };
    auto stormRate = [&](double dxKm, double dyKm, int64_t ts) {
        const double dtHr = static_cast<double>(ts - t0) / 3600.0;
        const double cx = -40.0 + uKmH * dtHr;
        const double cy = -20.0 + vKmH * dtHr;
        const double r2 = (dxKm - cx) * (dxKm - cx) + (dyKm - cy) * (dyKm - cy);
        return peakMmH * std::exp(-0.5 * r2 / (sigmaKm * sigmaKm));
    };

    // Unsynced stations along and flanking the storm track
    struct Stn {
        double dxKm;
        double dyKm;
        int cadenceMin;
        int offsetMin;
    };
    const Stn stns[] = {
        {-40.0, -20.0, 30, 0},  {-22.0, -11.0, 20, 7},
        {-4.0, -2.0, 30, 15},   {14.0, 7.0, 20, 3},
        {32.0, 16.0, 30, 10},   {50.0, 25.0, 20, 12},
        {-30.0, 5.0, 30, 5},    {-10.0, -25.0, 30, 20},
        {10.0, 25.0, 30, 8},    {30.0, -10.0, 30, 18},
    };

    std::vector<KrigingSample> samples;
    for (size_t s = 0; s < std::size(stns); ++s) {
        const auto &st = stns[s];
        const double sLat = kmToLat(st.dyKm);
        const double sLon = kmToLon(st.dxKm);
        for (int min = st.offsetMin; min <= 180; min += st.cadenceMin) {
            const int64_t ts = t0 + static_cast<int64_t>(min) * 60;
            samples.push_back({sLat, sLon, 150.0,
                               stormRate(st.dxKm, st.dyKm, ts), ts,
                               "RAIN_" + std::to_string(s), 0.0});
        }
    }

    VariogramParams vp{};
    vp.kernel = KernelType::Matern32;
    vp.nugget = 0.05;
    vp.sill = 250.0;
    vp.rangeKm = 20.0;
    vp.timeRangeHours = 1.5;

    ElevationPrior ep{};
    ep.enabled = false;
    ep.useLatitudeBaseline = false;

    LocalKriging staticKrig;
    staticKrig.build(samples, vp, ep);

    LocalKriging advKrig;
    advKrig.build(samples, vp, ep);
    advKrig.setAdvectionVelocity(AdvectionVelocity{uMs, vMs, lat0, lon0, true});

    // 1. LOOCV RMSE must be strictly lower with advection
    const LoocvMetrics staticLoocv =
        staticKrig.evaluateSpatioTemporalLOOCV(samples);
    const LoocvMetrics advLoocv = advKrig.evaluateSpatioTemporalLOOCV(samples);
    check(staticLoocv.valid && advLoocv.valid,
          "Both static and advected LOOCV must be valid");
    check(advLoocv.rmse < staticLoocv.rmse * 0.5,
          "Advected LOOCV RMSE must be < 50% of static LOOCV RMSE on moving storm");

    // 2. Out-of-sample predictions along storm trajectory between stations/times
    double staticSqErr = 0.0;
    double advSqErr = 0.0;
    double staticMeanStd = 0.0;
    double advMeanStd = 0.0;
    int nEval = 0;
    for (int step = 1; step <= 8; ++step) {
        const double dtHr = 0.25 * step;
        const int64_t tq = t0 + static_cast<int64_t>(dtHr * 3600.0);
        const double qx = -40.0 + uKmH * dtHr;
        const double qy = -20.0 + vKmH * dtHr;
        const double truth = stormRate(qx, qy, tq); // == 50.0 mm/h core!

        const KrigingResult rStatic = staticKrig.querySpatioTemporal(
            kmToLat(qy), kmToLon(qx), 150.0, tq, samples, 32);
        const KrigingResult rAdv = advKrig.querySpatioTemporal(
            kmToLat(qy), kmToLon(qx), 150.0, tq, samples, 32);
        check(rStatic.valid && rAdv.valid, "Storm queries must be valid");
        staticSqErr += (rStatic.mean - truth) * (rStatic.mean - truth);
        advSqErr += (rAdv.mean - truth) * (rAdv.mean - truth);
        staticMeanStd += rStatic.stdDev;
        advMeanStd += rAdv.stdDev;
        ++nEval;
    }
    const double staticRmse = std::sqrt(staticSqErr / nEval);
    const double advRmse = std::sqrt(advSqErr / nEval);
    staticMeanStd /= nEval;
    advMeanStd /= nEval;
    check(advRmse < staticRmse * 0.4,
          "Advected storm-track RMSE must be much lower than static RMSE");
    check(advMeanStd < staticMeanStd,
          "Advected predictive uncertainty must be tighter than static");

    // 3. Peak 50 mm/h unclipped + exact zero-nugget interpolation at storm obs
    VariogramParams exactVp = vp;
    exactVp.nugget = 0.0;
    LocalKriging exactAdv;
    exactAdv.build(samples, exactVp, ep);
    exactAdv.setAdvectionVelocity(AdvectionVelocity{uMs, vMs, lat0, lon0, true});
    const KrigingResult atPeakObs = exactAdv.querySpatioTemporal(
        kmToLat(-20.0), kmToLon(-40.0), 150.0, t0, samples, 32);
    check(atPeakObs.valid && std::abs(atPeakObs.mean - 50.0) < 1e-4 &&
              atPeakObs.stdDev < 1e-3,
          "Zero-nugget advected Kriging must recover exact 50 mm/h storm core");

    // 4. 35 m/s Bora gust preservation in WindLogRatio space under advection
    {
        const double gustU = 15.0;
        const double base10 = 3.0;
        std::vector<KrigingSample> windSamples;
        for (int i = 0; i < 6; ++i) {
            const double dxKm = -30.0 + i * 18.0;
            const int64_t ts = t0 + i * 1200; // every 20 min (18 km at 15 m/s)
            const double spd = (i == 2) ? 35.0 : 4.0;
            windSamples.push_back({lat0, kmToLon(dxKm), 100.0,
                                   WindBaseline::toLogRatio(spd, base10), ts,
                                   "W_" + std::to_string(i), 0.0});
        }
        VariogramParams wvp{};
        wvp.kernel = KernelType::Matern32;
        wvp.nugget = 0.0;
        wvp.sill = 0.35;
        wvp.rangeKm = 30.0;
        wvp.timeRangeHours = 2.0;
        LocalKriging windAdv;
        windAdv.build(windSamples, wvp, ep);
        windAdv.setAdvectionVelocity(
            AdvectionVelocity{gustU, 0.0, lat0, lon0, true});
        const KrigingResult rGust = windAdv.querySpatioTemporal(
            lat0, kmToLon(-30.0 + 2 * 18.0), 100.0, t0 + 2 * 1200, windSamples,
            16);
        const WindReconstruction wRec = WindBaseline::fromLogRatio(
            rGust.mean, rGust.stdDev, base10, base10, false);
        check(rGust.valid && std::abs(wRec.mean - 35.0) < 1e-3,
              "Advected WindLogRatio Kriging must preserve 35 m/s gust unclipped");
    }

    std::cout << "[PASS] Moving 50 mm/h Gaussian storm cell (static RMSE="
              << staticRmse << " -> advected RMSE=" << advRmse
              << " mm/h; LOOCV " << staticLoocv.rmse << " -> " << advLoocv.rmse
              << "; exact 50 mm/h & 35 m/s gust preserved)\n";
}

} // namespace

int main() {
    testAdvectionDistanceSymmetryAndPsd();
    testVelocityClampingAndCalmIncoherentDisable();
    testGeostrophicWindPriorFromKrigedMslp();
    testMovingGaussianStormCellAndGustPreservation();
    std::cout << "ALL ADVECTION + GEOSTROPHIC TESTS PASSED\n";
    return 0;
}
