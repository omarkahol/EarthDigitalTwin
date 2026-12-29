#include "chelsa_baseline.hpp"
#include "cloud_baseline.hpp"
#include "gp_kriging.hpp"
#include "http_utils.hpp"
#include "kriging.hpp"
#include "multifidelity.hpp"
#include "solar_baseline.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <numbers>
#include <random>
#include <vector>

namespace {

constexpr double kPi = std::numbers::pi_v<double>;

double normalCdf(double z) {
    return 0.5 * std::erfc(-z / std::sqrt(2.0));
}

double normalPdf(double z) {
    return std::exp(-0.5 * z * z) / std::sqrt(2.0 * kPi);
}

// Analytical Gaussian CRPS: sigma * [ z*(2*Phi(z)-1) + 2*phi(z) - 1/sqrt(pi) ]
double gaussianCrps(double mu, double sigma, double y) {
    const double s = std::max(1e-9, sigma);
    const double z = (y - mu) / s;
    return s * (z * (2.0 * normalCdf(z) - 1.0) + 2.0 * normalPdf(z) -
                1.0 / std::sqrt(kPi));
}

void testUniversalKrigingWithElevPrior() {
    // Stations clustered around (46N, 12E) with varying elevations and a +10 C
    // constant shift + -6.5 C/km lapse rate. Querying far away (sparse limit)
    // must recover the shifted local intercept rather than collapsing to 0.
    LocalKriging krig;
    VariogramParams vp;
    vp.kernel = KernelType::Matern32;
    vp.rangeKm = 40.0;
    vp.sill = 2.0;
    vp.nugget = 0.05;

    ElevationPrior ep;
    ep.enabled = true;
    ep.priorSlopePerKm = -6.5;
    ep.priorStdPerKm = 2.0;
    ep.useLatitudeBaseline = false;

    std::vector<KrigingSample> samples;
    const double lats[] = {46.00, 46.05, 46.10, 45.95, 46.02, 46.08};
    const double lons[] = {12.00, 12.05, 11.95, 12.08, 12.12, 11.92};
    const double elevsM[] = {100.0, 500.0, 1200.0, 250.0, 800.0, 1500.0};
    for (int i = 0; i < 6; ++i) {
        KrigingSample s;
        s.stationId = "S" + std::to_string(i);
        s.latDeg = lats[i];
        s.lonDeg = lons[i];
        s.elevationM = elevsM[i];
        s.value = 10.0 - 6.5 * (elevsM[i] * 1e-3);
        s.noiseVar = 0.01;
        samples.push_back(s);
    }

    krig.build(samples, vp, ep);

    // Query 120 km away (> 3x rangeKm) at elev 900 m:
    // Must still predict ~ 10.0 - 6.5 * 0.9 = 4.15 C (not 0 - 5.85 = -5.85 C!)
    const KrigingResult res = krig.query(47.1, 12.0, 900.0, 6);
    assert(res.valid);
    assert(std::abs(res.mean - 4.15) < 0.25);
    assert(res.stdDev > 1.0); // includes sill + intercept variance
    std::cout << "[PASS] Universal Kriging with elevPrior_.enabled preserves local intercept (mean="
              << res.mean << " vs 4.15)\n";
}

void testIneichenPerezMountainAltitude() {
    // 2026-06-21T12:00:00Z
    const int64_t tsNoon = 1782043200;
    const ClearSkyResult sea = evaluateClearSky(45.0, 0.0, 0.0, tsNoon);
    const ClearSkyResult mtn = evaluateClearSky(45.0, 0.0, 3000.0, tsNoon);
    assert(!sea.inShadow && !mtn.inShadow);
    assert(sea.ghi > 500.0 && mtn.ghi > 500.0);
    const double ratio = mtn.ghi / sea.ghi;
    std::cout << "[INFO] Ineichen-Perez sea=" << sea.ghi << " mtn=" << mtn.ghi
              << " ratio=" << ratio << "\n";
    // At 3000 m, cg1(3000)/cg1(0) = 1.176 plus reduced aerosol/Rayleigh optical depth
    // gives ~1.18-1.26 (whereas double-counted amRel*exp(-h/8434.5) pushed it higher).
    assert(ratio > 1.10 && ratio < 1.26);
    std::cout << "[PASS] Ineichen-Perez 3000m/0m clear-sky GHI ratio = " << ratio << "\n";
}

void testDozierFrewTiltedSvf() {
    // Unobstructed planar 45-degree south-facing slope (normal points South = -North in ENU)
    HorizonProfile hp;
    hp.slopeRad = 45.0 * kPi / 180.0;
    hp.normal = glm::dvec3(0.0, -std::sin(hp.slopeRad), std::cos(hp.slopeRad));
    const double tanBeta = std::tan(hp.slopeRad);
    double horizSvfSum = 0.0;
    for (int s = 0; s < HorizonProfile::kNumSectors; ++s) {
        const double az = (2.0 * kPi * s) / HorizonProfile::kNumSectors;
        const double selfH =
            std::max(0.0, std::atan(-tanBeta * std::cos(az - kPi)));
        hp.horizonElevRad[static_cast<size_t>(s)] = selfH;
        const double c = std::cos(selfH);
        horizSvfSum += c * c;
    }
    hp.svf = horizSvfSum / HorizonProfile::kNumSectors;

    // Fully overcast (ktMean = 0.15, cloudDiffuseFloor = 1.0 -> 100% diffuse)
    // Total POA = diffuse * svfTilted + GHI * albedo * (1 - svfTilted).
    // With albedo=0.2, expected ratio = 0.85355 + 0.2*(1 - 0.85355) = 0.8828
    const int64_t tsNoon = 1782043200;
    const ClearnessReconstruction flat =
        reconstructSolarIrradiance(45.0, 0.0, 0.0, tsNoon, 0.15, 0.0,
                                   HorizonProfile{}, false, 20.0, 1.0);
    const ClearnessReconstruction tilted =
        reconstructSolarIrradiance(45.0, 0.0, 0.0, tsNoon, 0.15, 0.0, hp,
                                   true, 20.0, 1.0);
    assert(flat.mean > 10.0);
    const double ratio = tilted.mean / flat.mean;
    std::cout << "[INFO] Dozier-Frew flat=" << flat.mean
              << " tilted=" << tilted.mean << " ratio=" << ratio << "\n";
    assert(std::abs(ratio - 0.8828) < 0.05);
    std::cout << "[PASS] Dozier-Frew tilted-plane SVF diffuse ratio = " << ratio
              << " (expected ~0.883, old double-counted was ~0.71)\n";
}

void testScaleInvarianceAndSpatialMad() {
    // 1. fitEmpiricalRho scale invariance
    std::vector<double> l1(20), l2(20), w(20, 1.0);
    for (int i = 0; i < 20; ++i) {
        const double v = (i - 9.5) * 0.1;
        l1[static_cast<size_t>(i)] = v;
        l2[static_cast<size_t>(i)] = 0.8 * v;
    }
    const double rhoBase = MultiFidelityEstimator::fitEmpiricalRho(l2, l1, w);

    std::vector<double> l1Small(20), l2Small(20);
    for (int i = 0; i < 20; ++i) {
        l1Small[static_cast<size_t>(i)] = l1[static_cast<size_t>(i)] * 0.01;
        l2Small[static_cast<size_t>(i)] = l2[static_cast<size_t>(i)] * 0.01;
    }
    const double rhoSmall =
        MultiFidelityEstimator::fitEmpiricalRho(l2Small, l1Small, w);
    assert(std::abs(rhoBase - rhoSmall) < 1e-9);

    // Uncorrelated L1 noise should shrink below 0.25 (old clamp forced >= 0.5)
    std::vector<double> l1Uncorr(24), l2Uncorr(24), wU(24, 1.0);
    for (int i = 0; i < 24; ++i) {
        l1Uncorr[static_cast<size_t>(i)] = (i % 2 == 0) ? 1.0 : -1.0;
        l2Uncorr[static_cast<size_t>(i)] = (i < 12) ? 1.0 : -1.0;
    }
    const double rhoUncorr =
        MultiFidelityEstimator::fitEmpiricalRho(l2Uncorr, l1Uncorr, wU);
    assert(rhoUncorr < 0.25);

    // 2. filterOutliersSpatialMAD on Solar Kc scale (minScale = 0.1, noiseVar = 0.005)
    std::vector<KrigingSample> samples;
    for (int i = 0; i < 12; ++i) {
        KrigingSample s;
        s.stationId = "K" + std::to_string(i);
        s.latDeg = 45.0 + 0.01 * (i % 3);
        s.lonDeg = 12.0 + 0.01 * (i / 3);
        s.value = 0.70 + ((i % 2 == 0) ? 0.05 : -0.05);
        s.noiseVar = 0.005;
        samples.push_back(s);
    }
    KrigingSample border;
    border.stationId = "BORDER";
    border.latDeg = 45.01;
    border.lonDeg = 12.01;
    border.value = 0.99; // z = 2.9 > huberZ(2.0), < rejectZ(4.5)
    border.noiseVar = 0.005;
    samples.push_back(border);

    const size_t rejected =
        filterOutliersSpatialMAD(samples, 0.10, 4.5, 2.0, 250.0);
    assert(rejected == 0);
    bool foundBorder = false;
    for (const auto &s : samples) {
        if (s.stationId == "BORDER") {
            foundBorder = true;
            assert(s.noiseVar > 0.005 && s.noiseVar < 0.025);
        }
    }
    assert(foundBorder);
    std::cout << "[PASS] fitEmpiricalRho scale-invariance & Spatial-MAD Kc noise scaling\n";
}

void testProbabilisticCalibrationAndEdgeCases() {
    std::mt19937_64 rng(12345ULL);
    std::normal_distribution<double> noise(0.0, 0.8);

    auto trueField = [](double lat, double lon) {
        return 12.0 + 2.5 * std::sin((lat - 45.0) * 1.8) +
               2.0 * std::cos((lon - 11.0) * 1.8);
    };

    std::vector<KrigingSample> train;
    for (int i = 0; i < 60; ++i) {
        const double lat = 44.5 + (i / 10) * 0.25;
        const double lon = 10.5 + (i % 10) * 0.20;
        if (lon > 11.9) continue; // spatial block holdout
        KrigingSample s;
        s.stationId = "T" + std::to_string(i);
        s.latDeg = lat;
        s.lonDeg = lon;
        s.value = trueField(lat, lon) + noise(rng);
        s.noiseVar = 0.64;
        train.push_back(s);
    }

    LocalKriging krig;
    VariogramParams vp;
    vp.kernel = KernelType::Matern32;
    vp.rangeKm = 60.0;
    vp.sill = 4.0;
    vp.nugget = 0.1;
    ElevationPrior ep;
    ep.enabled = false;
    ep.useLatitudeBaseline = false;
    krig.build(train, vp, ep);

    int covered = 0;
    int total = 0;
    double sumCrps = 0.0;
    for (int i = 0; i < 60; ++i) {
        const double lat = 44.5 + (i / 10) * 0.25;
        const double lon = 10.5 + (i % 10) * 0.20;
        if (lon <= 11.9) continue;
        const double yObs = trueField(lat, lon) + noise(rng);
        const KrigingResult res = krig.query(lat, lon, 0.0, 16);
        assert(res.valid);
        const double totalStd = std::sqrt(res.stdDev * res.stdDev + 0.64);
        if (yObs >= res.mean - 1.96 * totalStd &&
            yObs <= res.mean + 1.96 * totalStd) {
            ++covered;
        }
        sumCrps += gaussianCrps(res.mean, totalStd, yObs);
        ++total;
    }
    const double cov = static_cast<double>(covered) / static_cast<double>(total);
    const double meanCrps = sumCrps / static_cast<double>(total);
    assert(cov >= 0.80 && cov <= 1.0);
    assert(std::isfinite(meanCrps) && meanCrps < 2.5);

    // Pole & antimeridian continuity
    std::vector<KrigingSample> poleSamples;
    poleSamples.push_back(KrigingSample{89.9, -179.9, 0.0, -20.0, 0, "P1", 0.1});
    poleSamples.push_back(KrigingSample{89.9, 179.9, 0.0, -20.0, 0, "P2", 0.1});
    poleSamples.push_back(KrigingSample{89.5, 0.0, 0.0, -21.0, 0, "P3", 0.1});
    LocalKriging poleKrig;
    poleKrig.build(poleSamples, vp, ep);
    const KrigingResult rNeg = poleKrig.query(89.9, -179.95, 0.0, 3);
    const KrigingResult rPos = poleKrig.query(89.9, 179.95, 0.0, 3);
    assert(rNeg.valid && rPos.valid);
    assert(std::abs(rNeg.mean - rPos.mean) < 0.05);

    // ChelsaBaseline polar fallback must be freezing (< -5 C)
    assert(ChelsaBaseline::fallbackTempC(85.0, 0.0) < -5.0);

    // CloudBaseline sample on unpopulated grid is invalid
    CloudBaseline cb("/tmp/earth_unused_cloud_cache");
    assert(!cb.sample(45.0, 12.0, 1782043200).valid);

    // SphericalGP pixel-center equirectangular grid has no +-180 duplicate seam
    SphericalGP gp;
    gp.fit({{0.0, 0.0, 1.0, ""}, {10.0, 20.0, 2.0, ""}}, GPHyperparams{});
    std::vector<float> rg;
    float mn = 0, mx = 0;
    gp.evaluateEquirectangularGrid(8, 4, rg, mn, mx);
    assert(rg.size() == 8 * 4 * 2);

    std::cout << "[PASS] Spatial-block calibration (cov=" << cov
              << ", CRPS=" << meanCrps
              << "), pole/antimeridian continuity & baseline checks\n";
}

} // namespace

int main() {
    http_utils::HttpRuntime httpRuntime;
    testUniversalKrigingWithElevPrior();
    testIneichenPerezMountainAltitude();
    testDozierFrewTiltedSvf();
    testScaleInvarianceAndSpatialMad();
    testProbabilisticCalibrationAndEdgeCases();
    std::cout << "\nALL PHASE 2 MATH RIGOR TESTS PASSED!\n";
    return 0;
}
