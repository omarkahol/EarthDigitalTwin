#include "wind_vector_baseline.hpp"

#include <cmath>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <numbers>
#include <vector>

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": "      \
                      << #cond << "\n";                                        \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kEarthRadiusM = 6'371'000.0;

void testConventionsAndWraparound() {
    // 1. Cardinal & intercardinal round-trip
    const double bearings[] = {0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0,
                               315.0};
    for (double deg : bearings) {
        const WindVec2 uv = WindVectorBaseline::metDirSpeedToUV(deg, 10.0);
        CHECK(uv.valid);
        CHECK(std::abs(uv.speed() - 10.0) < 1e-9);
        const double back = WindVectorBaseline::uvToMetDirDeg(uv.u, uv.v);
        CHECK(std::abs(WindVectorBaseline::angularDiffDeg(back, deg)) < 1e-9);
    }

    // Explicit sign checks (met "from" -> vector "to")
    {
        const WindVec2 west = WindVectorBaseline::metDirSpeedToUV(270.0, 12.0);
        CHECK(std::abs(west.u - 12.0) < 1e-9 && std::abs(west.v) < 1e-9);

        const WindVec2 south = WindVectorBaseline::metDirSpeedToUV(180.0, 8.0);
        CHECK(std::abs(south.u) < 1e-9 && std::abs(south.v - 8.0) < 1e-9);

        const WindVec2 north0 = WindVectorBaseline::metDirSpeedToUV(0.0, 5.0);
        const WindVec2 north360 =
            WindVectorBaseline::metDirSpeedToUV(360.0, 5.0);
        CHECK(std::abs(north0.u) < 1e-9 && std::abs(north0.v + 5.0) < 1e-9);
        CHECK(std::abs(north360.u - north0.u) < 1e-9 &&
              std::abs(north360.v - north0.v) < 1e-9);

        const WindVec2 east = WindVectorBaseline::metDirSpeedToUV(90.0, 7.0);
        CHECK(std::abs(east.u + 7.0) < 1e-9 && std::abs(east.v) < 1e-9);
    }

    // Seam wraparound
    CHECK(std::abs(WindVectorBaseline::angularDiffDeg(355.0, 5.0) + 10.0) <
          1e-9);
    CHECK(std::abs(WindVectorBaseline::angularDiffDeg(5.0, 355.0) - 10.0) <
          1e-9);
    CHECK(std::abs(WindVectorBaseline::angularDiffDeg(360.0, 0.0)) < 1e-9);

    std::cout << "[PASS] Test 1: Met 'from' <-> (u, v) 'to' conventions & "
                 "0/360 wraparound\n";
}

void testCalmGuardAndNoiseModel() {
    // WMO/METAR/CWOP calms must be rejected from direction Kriging
    CHECK(!WindVectorBaseline::isValidDirectionObs(0.0, 0.0));
    CHECK(!WindVectorBaseline::isValidDirectionObs(0.3, 180.0));
    CHECK(!WindVectorBaseline::isValidDirectionObs(0.6, 0.0)); // 0 deg sentinel
    CHECK(!WindVectorBaseline::isValidDirectionObs(5.0, -1.0));
    CHECK(!WindVectorBaseline::isValidDirectionObs(5.0, 361.0));

    // Valid non-calm observations
    CHECK(WindVectorBaseline::isValidDirectionObs(0.6, 360.0));
    CHECK(WindVectorBaseline::isValidDirectionObs(1.0, 0.0));
    CHECK(WindVectorBaseline::isValidDirectionObs(10.0, 270.0));

    // Speed-aware directional noise decreases with speed and respects tier
    const double nSlow =
        WindVectorBaseline::directionNoiseVar(1.0, QualityTier::OfficialNMHS);
    const double nFast =
        WindVectorBaseline::directionNoiseVar(15.0, QualityTier::OfficialNMHS);
    const double nIot =
        WindVectorBaseline::directionNoiseVar(15.0, QualityTier::CitizenIoT);
    CHECK(nSlow > nFast);
    CHECK(nIot > nFast);

    std::cout << "[PASS] Test 2: Calm 0-deg guard & speed-aware directional "
                 "noise\n";
}

void testHybridPolarVectorNonShrinkageAndKriging() {
    // Place 4 stations in a square around (45.0N, 10.0E), all reporting 10 m/s.
    // Case A: All aligned Westerly (270 deg).
    // Case B: Half Westerly (270 deg), half Southerly (180 deg) -> 90 deg spread.
    // Case C: Opposing Westerly (270 deg) vs Easterly (90 deg).
    const double base10m = 5.0;
    const double rSpeed = WindBaseline::toLogRatio(10.0, base10m);

    auto runCase = [&](const double dirs[4], const WindVec2 &baseDir) {
        std::vector<WindDirSample> samples;
        const double lats[4] = {45.2, 45.2, 44.8, 44.8};
        const double lons[4] = {9.8, 10.2, 9.8, 10.2};
        for (int i = 0; i < 4; ++i) {
            const WindVec2 uDir =
                WindVectorBaseline::metDirSpeedToUV(dirs[i], 1.0);
            WindDirSample s;
            s.latDeg = lats[i];
            s.lonDeg = lons[i];
            s.speedMs = 10.0;
            s.dirFromDeg = dirs[i];
            s.du = uDir.u - (baseDir.valid ? baseDir.u : 0.0);
            s.dv = uDir.v - (baseDir.valid ? baseDir.v : 0.0);
            s.noiseVar = WindVectorBaseline::directionNoiseVar(
                10.0, QualityTier::OfficialNMHS);
            s.timestampSec = 1700000000;
            samples.push_back(s);
        }

        WindDirectionKriging dk;
        dk.build(samples, WindDirectionKriging::defaultVariogramParams());
        const WindDirQueryResult dq = dk.query(45.0, 10.0, 4);
        CHECK(dq.valid);

        return WindVectorBaseline::reconstruct(
            rSpeed, 0.05, base10m, WindBaseline::shear10mTo100m(base10m, 0.0),
            false, baseDir, dq.duMean, dq.duStd, dq.dvMean, dq.dvStd);
    };

    const WindVec2 noBase{};
    const double alignedDirs[4] = {270.0, 270.0, 270.0, 270.0};
    const WindVectorReconstruction recAligned = runCase(alignedDirs, noBase);
    CHECK(recAligned.valid);
    CHECK(std::abs(recAligned.speedMs - 10.0) < 0.2);
    CHECK(std::abs(WindVectorBaseline::angularDiffDeg(recAligned.dirFromDeg,
                                                      270.0)) < 1.0);
    CHECK(recAligned.coherenceR > 0.70);

    // Orthogonal stations: Hybrid Polar-Vector preserves ~10 m/s speed (whereas
    // bivariate (u, v) would shrink speed by ~30% to ~7.07 m/s!) and lowers R.
    const double orthoDirs[4] = {270.0, 180.0, 270.0, 180.0};
    const WindVectorReconstruction recOrtho = runCase(orthoDirs, noBase);
    CHECK(recOrtho.valid);
    CHECK(std::abs(recOrtho.speedMs - 10.0) < 0.2);
    CHECK(std::abs(std::hypot(recOrtho.u, recOrtho.v) - recOrtho.speedMs) <
          1e-6);
    CHECK(std::abs(WindVectorBaseline::angularDiffDeg(recOrtho.dirFromDeg,
                                                      225.0)) < 2.0);
    CHECK(recOrtho.coherenceR < recAligned.coherenceR);

    // Opposing stations with L1 baseline: coherence drops near 0, speed stays
    // ~10 m/s (zero shrinkage!), and direction falls back cleanly to baseline.
    const WindVec2 baseWest = WindVectorBaseline::metDirSpeedToUV(270.0, 1.0);
    const double oppDirs[4] = {270.0, 90.0, 270.0, 90.0};
    const WindVectorReconstruction recOpp = runCase(oppDirs, baseWest);
    CHECK(recOpp.valid);
    CHECK(std::abs(recOpp.speedMs - 10.0) < 0.2);
    CHECK(recOpp.coherenceR < 0.35);

    std::cout << "[PASS] Test 3: Hybrid Polar-Vector non-shrinkage & shared-"
                 "Cholesky direction Kriging\n";
}

void testMicroMetTerrainDeflectionAndShelter() {
    // Synthetic N-S Gaussian ridge centered at lon0 = 10.0E, lat0 = 45.0N:
    //   z(x) = H * exp(-(x / W)^2), H = 400 m, W = 600 m
    const double lat0 = 45.0;
    const double lon0 = 10.0;
    const double cosLat = std::cos(lat0 * kDegToRad);
    const double metersPerDegLon = kEarthRadiusM * kDegToRad * cosLat;
    const double H = 400.0;
    const double W = 600.0;

    auto ridgeDem = [&](double /*lat*/, double lon) -> double {
        const double x = (lon - lon0) * metersPerDegLon;
        return H * std::exp(-(x * x) / (W * W));
    };
    auto valleyDem = [&](double lat, double lon) -> double {
        return 1000.0 - ridgeDem(lat, lon);
    };
    auto flatDem = [](double /*lat*/, double /*lon*/) -> double {
        return 250.0;
    };

    // 1. Flat terrain: zero deflection, unit speed factor
    {
        const TerrainWindMod m = WindVectorBaseline::evaluateTerrainModFromDem(
            lat0, lon0, 270.0 * kDegToRad, flatDem);
        CHECK(std::abs(m.deflectionRad) < 1e-9);
        CHECK(std::abs(m.speedFactor - 1.0) < 1e-9);
        CHECK(std::abs(m.curvature) < 1e-9);
    }

    // 2. Ridge crest (x = 0): positive curvature -> speed-up > 1.0
    {
        const TerrainWindMod crest =
            WindVectorBaseline::evaluateTerrainModFromDem(
                lat0, lon0, 270.0 * kDegToRad, ridgeDem);
        CHECK(crest.curvature > 0.1);
        CHECK(crest.speedFactor > 1.05);
    }

    // 3. Valley floor (x = 0 in valleyDem): negative curvature -> shelter < 1.0
    {
        const TerrainWindMod valley =
            WindVectorBaseline::evaluateTerrainModFromDem(
                lat0, lon0, 270.0 * kDegToRad, valleyDem);
        CHECK(valley.curvature < -0.1);
        CHECK(valley.speedFactor < 0.95);
    }

    // 4. West-facing slope (x = -400 m, aspect = 270 deg):
    const double westSlopeLon = lon0 - 400.0 / metersPerDegLon;
    {
        // Windward Westerly (270 deg) accelerates vs Leeward Easterly (90 deg)
        const TerrainWindMod windward =
            WindVectorBaseline::evaluateTerrainModFromDem(
                lat0, westSlopeLon, 270.0 * kDegToRad, ridgeDem);
        const TerrainWindMod leeward =
            WindVectorBaseline::evaluateTerrainModFromDem(
                lat0, westSlopeLon, 90.0 * kDegToRad, ridgeDem);
        CHECK(windward.speedFactor > 1.05);
        CHECK(leeward.speedFactor < 0.95);
        CHECK(windward.speedFactor > leeward.speedFactor + 0.15);

        // Oblique SW wind (225 deg) deflects toward Southerly (< 225 deg,
        // parallel to the N-S ridge axis).
        const TerrainWindMod sw = WindVectorBaseline::evaluateTerrainModFromDem(
            lat0, westSlopeLon, 225.0 * kDegToRad, ridgeDem);
        CHECK(sw.deflectionRad < -0.05);

        // Oblique NW wind (315 deg) deflects toward Northerly (> 315 deg,
        // parallel to the N-S ridge axis).
        const TerrainWindMod nw = WindVectorBaseline::evaluateTerrainModFromDem(
            lat0, westSlopeLon, 315.0 * kDegToRad, ridgeDem);
        CHECK(nw.deflectionRad > 0.05);
    }

    std::cout << "[PASS] Test 4: MicroMet 10 m DEM ridge/valley deflection & "
                 "shelter\n";
}

void testGeostrophicEkmanFallback() {
    // NH (+45N): pressure drops northward (dP/dy = -0.001 Pa/m = -1 hPa/100km).
    // Pure geostrophic wind is Westerly (u > 0, v = 0).
    // Ekman inflow turns CCW toward lower pressure (North) -> u > 0, v > 0.
    const WindVec2 nhLand =
        WindVectorBaseline::geostrophicFallbackUV(45.0, 0.0, -0.001, 1.225, true);
    const WindVec2 nhOcean = WindVectorBaseline::geostrophicFallbackUV(
        45.0, 0.0, -0.001, 1.225, false);
    CHECK(nhLand.valid && nhOcean.valid);
    CHECK(nhLand.u > 2.0 && nhLand.v > 0.5);
    CHECK(nhOcean.speed() > nhLand.speed());

    // SH (-45S): pressure drops southward (dP/dy = +0.001 Pa/m).
    // Pure geostrophic wind is Westerly (u > 0, v = 0).
    // Ekman inflow turns CW toward lower pressure (South) -> u > 0, v < 0.
    const WindVec2 shLand =
        WindVectorBaseline::geostrophicFallbackUV(-45.0, 0.0, +0.001, 1.225,
                                                  true);
    CHECK(shLand.valid);
    CHECK(shLand.u > 2.0 && shLand.v < -0.5);
    CHECK(std::abs(shLand.u - nhLand.u) < 1e-6);
    CHECK(std::abs(shLand.v + nhLand.v) < 1e-6);

    // Equator (0 deg): smoothly damped to 0 (no 1/f blow-up)
    const WindVec2 eq =
        WindVectorBaseline::geostrophicFallbackUV(0.0, 0.0, -0.001, 1.225, true);
    CHECK(eq.valid);
    CHECK(eq.speed() < 1e-9);

    // Finite-difference geostrophicFromMslp matches analytic gradient
    auto mslpFn = [](double lat, double /*lon*/, int64_t /*ts*/) -> double {
        // Linear northward drop of 1 hPa per 100 km
        const double yMeters = (lat - 45.0) * (kEarthRadiusM * kDegToRad);
        return 1013.25 - 1.0 * (yMeters / 100'000.0);
    };
    const WindVec2 fd = WindVectorBaseline::geostrophicFromMslp(
        45.0, 10.0, 1700000000, mslpFn, true, 50.0);
    CHECK(fd.valid);
    CHECK(std::abs(fd.u - nhLand.u) < 0.05);
    CHECK(std::abs(fd.v - nhLand.v) < 0.05);

    std::cout << "[PASS] Test 5: Geostrophic + Ekman fallback (NH/SH/equator "
                 "& MSLP FD)\n";
}

void testCircularMadQcL1GridAndParticleField() {
    // 1. Circular Spatial MAD QC: 8 coherent Westerly stations + 1 flipped
    //    Easterly bad-vane outlier + 1 isolated distant station
    std::vector<WindDirSample> samples;
    for (int i = 0; i < 8; ++i) {
        WindDirSample s;
        s.latDeg = 45.0 + 0.12 * (i % 4);
        s.lonDeg = 10.0 + 0.12 * (i / 4);
        s.speedMs = 10.0;
        s.dirFromDeg = 270.0 + (i % 2 == 0 ? 4.0 : -4.0);
        const WindVec2 uDir =
            WindVectorBaseline::metDirSpeedToUV(s.dirFromDeg, 1.0);
        s.du = uDir.u;
        s.dv = uDir.v;
        s.noiseVar = 0.05;
        samples.push_back(s);
    }
    // Bad vane: 180 deg flipped at high wind speed right in the middle
    {
        WindDirSample bad;
        bad.latDeg = 45.15;
        bad.lonDeg = 10.06;
        bad.speedMs = 11.0;
        bad.dirFromDeg = 90.0;
        const WindVec2 uDir = WindVectorBaseline::metDirSpeedToUV(90.0, 1.0);
        bad.du = uDir.u;
        bad.dv = uDir.v;
        bad.noiseVar = 0.05;
        samples.push_back(bad);
    }
    // Isolated ocean station 2000 km away -> must never be dropped
    {
        WindDirSample iso;
        iso.latDeg = 25.0;
        iso.lonDeg = -40.0;
        iso.speedMs = 9.0;
        iso.dirFromDeg = 45.0;
        const WindVec2 uDir = WindVectorBaseline::metDirSpeedToUV(45.0, 1.0);
        iso.du = uDir.u;
        iso.dv = uDir.v;
        iso.noiseVar = 0.05;
        samples.push_back(iso);
    }

    const size_t rejected = filterDirectionOutliersCircularMAD(samples);
    CHECK(rejected == 1);
    CHECK(samples.size() == 9);

    // 2. L1WindGrid bilinear + temporal + antimeridian wrap + WND1 binary cache
    const std::string cachePath = ".cache/test_tmp/test_l1_wind.wnd1";
    std::filesystem::remove(cachePath);

    L1WindGrid::GridData gd;
    gd.width = 18;
    gd.height = 9;
    gd.minLat = -90.0;
    gd.maxLat = 90.0;
    gd.minLon = -180.0;
    gd.maxLon = 180.0;
    gd.wrapLon = true;
    gd.startHourUtc = 1700000000;
    gd.stepSec = 3600;
    gd.numSteps = 2;
    const size_t n = static_cast<size_t>(gd.numSteps * gd.height * gd.width);
    gd.u.resize(n);
    gd.v.resize(n);
    for (int t = 0; t < gd.numSteps; ++t) {
        for (int r = 0; r < gd.height; ++r) {
            for (int c = 0; c < gd.width; ++c) {
                const size_t idx =
                    static_cast<size_t>(t * gd.height * gd.width +
                                        r * gd.width + c);
                gd.u[idx] = static_cast<float>(5.0 + 4.0 * t);
                gd.v[idx] = static_cast<float>(-2.0 + 1.0 * t);
            }
        }
    }

    L1WindGrid grid;
    CHECK(grid.setGrid(gd));
    const WindVec2 mid = grid.sample(0.0, 179.5, 1700001800);
    CHECK(mid.valid);
    CHECK(std::abs(mid.u - 7.0) < 1e-4);
    CHECK(std::abs(mid.v - (-1.5)) < 1e-4);

    CHECK(grid.saveBinary(cachePath));
    L1WindGrid reloaded;
    CHECK(reloaded.loadBinary(cachePath, 3600));
    const WindVec2 mid2 = reloaded.sample(0.0, -180.5, 1700001800);
    CHECK(mid2.valid);
    CHECK(std::abs(mid2.u - mid.u) < 1e-5);
    CHECK(std::abs(mid2.v - mid.v) < 1e-5);
    std::filesystem::remove(cachePath);

    // 3. WindParticleSystem RG32F equirectangular layout check
    std::vector<float> rg32f;
    WindVectorBaseline::buildParticleFieldRG32F(
        8, 4,
        [](double lat, double lon) {
            return WindVec2{lon * 0.1, lat * 0.1, true};
        },
        rg32f);
    CHECK(rg32f.size() == 8u * 4u * 2u);
    // Row 0 = +90N (center = +67.5N), Col 0 = -180W (center = -157.5W)
    CHECK(std::abs(rg32f[0] - (-15.75f)) < 1e-4f);
    CHECK(std::abs(rg32f[1] - 6.75f) < 1e-4f);

    std::cout << "[PASS] Test 6: Circular MAD QC, L1WindGrid WND1 cache & "
                 "WindParticleSystem RG32F layout\n";
}

void testDetrendedOceanWindFarFromStationsRegression() {
    // Regression W1: Far from any ground stations (> 2000 km over ocean),
    // detrended WindDirectionKriging + non-zero baseUnitDir must NOT collapse
    // to (0, 0) frozen particles.
    std::vector<WindDirSample> samples;
    samples.push_back({45.0, 10.0, 10.0, 0.0, 0.0, 8.0, 270.0, 1700000000,
                       "STN_EU", 0.05});
    WindDirectionKriging dirModel;
    dirModel.build(samples, WindDirectionKriging::defaultVariogramParams());
    const WindDirQueryResult dr = dirModel.query(0.0, -140.0, 16);
    CHECK(dr.valid);
    const WindVec2 baseUnit{0.8, 0.6, true};
    const auto rec = WindVectorBaseline::reconstruct(
        0.0, 0.2, 7.5, 9.0, false, baseUnit, dr.duMean, dr.duStd, dr.dvMean,
        dr.dvStd);
    CHECK(rec.speedMs > 5.0);
    CHECK(std::hypot(rec.u, rec.v) > 5.0);

    std::cout << "[PASS] Test 7: Regression W1 (detrended ocean wind non-zero far from stations)\n";
}

} // namespace

int main() {
    testConventionsAndWraparound();
    testCalmGuardAndNoiseModel();
    testHybridPolarVectorNonShrinkageAndKriging();
    testMicroMetTerrainDeflectionAndShelter();
    testGeostrophicEkmanFallback();
    testCircularMadQcL1GridAndParticleField();
    testDetrendedOceanWindFarFromStationsRegression();
    std::cout << "All wind vector baseline tests PASSED.\n";
    return 0;
}
