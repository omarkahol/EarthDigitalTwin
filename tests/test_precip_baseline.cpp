#include "precip_baseline.hpp"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": "      \
                      << #cond << '\n';                                        \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

namespace {

void testClimatologyAndOrographyPhysics() {
    // 1. CHELSA pr URL format
    CHECK(PrecipBaseline::monthUrl(1) ==
          "https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/"
          "1981-2010/pr/CHELSA_pr_01_1981-2010_V.2.1.tif");
    CHECK(PrecipBaseline::monthUrl(12) ==
          "https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/"
          "1981-2010/pr/CHELSA_pr_12_1981-2010_V.2.1.tif");

    // 2. Zonal fallback climatology captures ITCZ > midlat > subtropics > poles
    const double rEq = PrecipBaseline::fallbackClimatologyMmH(0.0);
    const double rSubtrop = PrecipBaseline::fallbackClimatologyMmH(25.0);
    const double rMidlat = PrecipBaseline::fallbackClimatologyMmH(52.0);
    const double rPole = PrecipBaseline::fallbackClimatologyMmH(85.0);
    CHECK(rEq > rMidlat);
    CHECK(rMidlat > rSubtrop);
    CHECK(rSubtrop > rPole);

    // 3. Unconditional -> conditional decomposition preserves E[R] = p * R_wet
    for (double rClim : {0.02, 0.08, 0.20, 0.45}) {
        const double pClim = PrecipBaseline::climatologicalPop(rClim);
        const double rWet = PrecipBaseline::climatologicalWetRateMmH(rClim);
        CHECK(pClim >= 0.02 && pClim <= 0.55);
        CHECK(rWet >= rClim);
        CHECK(std::abs(pClim * rWet - rClim) < 1e-6);
    }

    // 4. Orographic upslope enhancement vs leeward rain shadow
    // Westerly wind (u = +10 m/s, v = 0) hitting a 10% windward slope (dzDx = +0.10)
    const double fWindward =
        PrecipBaseline::orographicFactor(10.0, 0.0, 0.10, 0.0, 1.0);
    const double fFlat =
        PrecipBaseline::orographicFactor(10.0, 0.0, 0.0, 0.0, 1.0);
    const double fLeeward =
        PrecipBaseline::orographicFactor(10.0, 0.0, -0.10, 0.0, 1.0);
    CHECK(std::abs(fFlat - 1.0) < 1e-12);
    CHECK(fWindward > 1.5 && fWindward < 2.5); // exp(0.65) ≈ 1.915
    CHECK(fLeeward < 0.85 && fLeeward > 0.60); // exp(-0.35) ≈ 0.705
    // Extreme slope is safely bounded
    const double fExtremeUp =
        PrecipBaseline::orographicFactor(50.0, 0.0, 1.0, 0.0, 1.0);
    const double fExtremeDown =
        PrecipBaseline::orographicFactor(50.0, 0.0, -1.0, 0.0, 1.0);
    CHECK(std::abs(fExtremeUp - std::exp(0.90)) < 1e-6);
    CHECK(std::abs(fExtremeDown - std::exp(-0.50)) < 1e-6);

    std::cout << "[PASS] Climatology decomposition & orographic upslope/shadow\n";
}

void testHurdleReconstructionMomentsAndAsymmetricCI95() {
    // 1. Acklam normalInvCdf spot checks
    CHECK(std::abs(PrecipBaseline::normalInvCdf(0.5)) < 1e-9);
    CHECK(std::abs(PrecipBaseline::normalInvCdf(0.975) - 1.9599639845) < 1e-6);
    CHECK(std::abs(PrecipBaseline::normalInvCdf(0.025) + 1.9599639845) < 1e-6);

    // 2. Dry case: p = 0 => E[R] = 0, std = 0, CI95 = [0, 0]
    const auto rDry =
        PrecipBaseline::reconstructHurdle(-0.2, 0.1, 0.1, 0.0, 0.5, 2.0);
    CHECK(rDry.valid);
    CHECK(rDry.pop == 0.0);
    CHECK(rDry.expectedMmH == 0.0);
    CHECK(rDry.stdDevMmH == 0.0);
    CHECK(rDry.ci95LowMmH == 0.0 && rDry.ci95HighMmH == 0.0);

    // 3. Very low PoP (p = 0.01 < 0.025): both 2.5% and 97.5% quantiles are 0!
    const auto rVeryLow =
        PrecipBaseline::reconstructHurdle(-0.09, 0.05, 0.10, 0.0, 0.5, 2.0);
    CHECK(std::abs(rVeryLow.pop - 0.01) < 1e-9);
    CHECK(rVeryLow.ci95LowMmH == 0.0);
    CHECK(rVeryLow.ci95HighMmH == 0.0);
    CHECK(rVeryLow.expectedMmH > 0.0);

    // 4. Intermediate PoP (p = 0.5): ci95Low == 0 (since 1-p = 0.5 >= 0.025),
    //    ci95High > conditionalWetMmH, asymmetric upper tail
    const auto rMid =
        PrecipBaseline::reconstructHurdle(0.3, 0.1, 0.2, 0.2, 0.6, 3.0);
    CHECK(std::abs(rMid.pop - 0.5) < 1e-9);
    CHECK(rMid.ci95LowMmH == 0.0);
    CHECK(rMid.ci95HighMmH > rMid.conditionalWetMmH);
    CHECK(std::abs(rMid.expectedMmH - 0.5 * rMid.conditionalWetMmH) < 1e-9);
    CHECK(rMid.stdDevMmH > 0.0);

    // 5. High PoP (p = 0.99 > 0.975): ci95Low > 0, ci95High > expectedMmH,
    //    upper tail strictly wider than lower tail (right-skewed log-normal)
    const auto rWet =
        PrecipBaseline::reconstructHurdle(0.89, 0.05, 0.10, 0.3, 0.5, 4.0);
    CHECK(std::abs(rWet.pop - 0.99) < 1e-9);
    CHECK(rWet.ci95LowMmH > 0.0);
    CHECK(rWet.ci95LowMmH < rWet.expectedMmH);
    CHECK(rWet.ci95HighMmH > rWet.expectedMmH);
    CHECK((rWet.ci95HighMmH - rWet.expectedMmH) >
          (rWet.expectedMmH - rWet.ci95LowMmH));

    // 6. Exact Law of Total Variance check at p = 1.0 (pure log-normal)
    const double baseR = 2.0, eps = PrecipBaseline::kLogRatioEpsMmH;
    const double muY = 0.4, sigY = 0.5;
    const auto rPure =
        PrecipBaseline::reconstructHurdle(0.9, 0.0, 0.1, muY, sigY, baseR, eps);
    const double expectedCondStd =
        (baseR + eps) *
        std::sqrt(std::exp(2.0 * muY + sigY * sigY) * std::expm1(sigY * sigY));
    CHECK(std::abs(rPure.stdDevMmH - expectedCondStd) < 1e-9);

    std::cout << "[PASS] Hurdle moments, Law of Total Variance & asymmetric CI95\n";
}

void testPrecipThreeStageQc() {
    // Cluster A (dry field around 47.0N, 8.5E): 6 dry official stations +
    // 1 stuck wet gauge (12 mm/h, no L1) + 1 isolated convective cell (8 mm/h,
    // confirmed by L1 = 4.0 mm/h) + 1 unphysical gauge (450 mm/h).
    std::vector<PrecipObservation> obs;
    const double dryOffsets[6][2] = {
        {0.00, 0.00}, {0.08, 0.00}, {-0.08, 0.00},
        {0.00, 0.10}, {0.00, -0.10}, {0.05, 0.05},
    };
    for (int i = 0; i < 6; ++i) {
        obs.push_back({47.0 + dryOffsets[i][0], 8.5 + dryOffsets[i][1], 400.0,
                       0.0, 1700000000, "DRY_" + std::to_string(i), 0.1, true,
                       false, 0.0});
    }
    // Stuck wet gauge in dry cluster A (no L1 support -> must be rejected)
    obs.push_back({47.02, 8.52, 410.0, 12.0, 1700000000, "STUCK_WET", 0.1,
                   false, false, 0.0});
    // Unphysical rate > 300 mm/h -> bounds rejected
    obs.push_back({47.03, 8.53, 410.0, 450.0, 1700000000, "BAD_BOUNDS", 0.1,
                   true, false, -1.0});

    // Cluster C (separate dry field around 46.0N, 7.0E) with an isolated
    // convective cell confirmed by L1 radar/NWP -> must survive w/ Huber
    for (int i = 0; i < 6; ++i) {
        obs.push_back({46.0 + dryOffsets[i][0], 7.0 + dryOffsets[i][1], 400.0,
                       0.0, 1700000000, "DRYC_" + std::to_string(i), 0.1, true,
                       false, 0.0});
    }
    obs.push_back({46.01, 7.01, 410.0, 8.0, 1700000000, "CONV_CELL", 0.1, true,
                   false, 4.0});

    // Cluster B (heavy rain around 48.5N, 11.5E): 6 wet official stations
    // (~6 mm/h) + 1 clogged dry gauge (0.0 mm/h) + 1 extreme wet MAD outlier
    // (180 mm/h).
    for (int i = 0; i < 6; ++i) {
        obs.push_back({48.5 + dryOffsets[i][0], 11.5 + dryOffsets[i][1], 500.0,
                       5.5 + 0.3 * i, 1700000000, "WET_" + std::to_string(i),
                       0.1, true, false, 5.0});
    }
    // Clogged dry gauge surrounded by 6 official gauges all > 5 mm/h
    obs.push_back({48.51, 11.51, 500.0, 0.0, 1700000000, "CLOGGED_DRY", 0.1,
                   false, false, 5.0});
    // Extreme wet outlier in log-ratio space (180 mm/h vs ~6 mm/h neighbors)
    obs.push_back({48.52, 11.52, 500.0, 180.0, 1700000000, "WET_SPIKE", 0.1,
                   false, false, 5.0});

    const PrecipQcStats st = filterPrecipOutliers(obs, 1.0);
    CHECK(st.boundsRejected == 1);
    CHECK(st.stuckWetRejected == 1);
    CHECK(st.cloggedDryRejected == 1);
    CHECK(st.wetMadRejected == 1);
    CHECK(st.huberInflated >= 1);

    auto hasId = [&](const std::string &id) {
        for (const auto &o : obs) {
            if (o.stationId == id) return true;
        }
        return false;
    };
    CHECK(!hasId("BAD_BOUNDS"));
    CHECK(!hasId("STUCK_WET"));
    CHECK(!hasId("CLOGGED_DRY"));
    CHECK(!hasId("WET_SPIKE"));
    CHECK(hasId("CONV_CELL"));
    for (int i = 0; i < 6; ++i) {
        CHECK(hasId("DRY_" + std::to_string(i)));
        CHECK(hasId("WET_" + std::to_string(i)));
    }

    std::cout << "[PASS] 3-stage precipitation QC (bounds, stuck-wet, clogged-dry, wet-MAD)\n";
}

void testMetNoSyntheticPatchAndStaleness() {
    MetNoPrecipSource src(".cache/test_precip_l1");
    constexpr int64_t t0 = 1700000000;
    // 2x2 patch over [46..48] x [8..10], 2 hours
    std::vector<float> rates = {
        // hour 0: (46,8)=0, (46,10)=4, (48,8)=2, (48,10)=6
        0.0f, 4.0f, 2.0f, 6.0f,
        // hour 1: all doubled
        0.0f, 8.0f, 4.0f, 12.0f,
    };
    std::vector<float> pops = {
        0.1f, 0.7f, 0.5f, 0.9f,
        0.1f, 0.9f, 0.7f, 1.0f,
    };
    src.setSyntheticPatch(46.0, 48.0, 8.0, 10.0, 2, 2, t0, 2, rates, pops);
    CHECK(src.hasValidPatch());

    // Midpoint at hour 0.5: rate = 0.5*(3.0 + 6.0) = 4.5, pop = 0.5*(0.55 + 0.675) = 0.6125
    const auto mid = src.sample(47.0, 9.0, t0 + 1800);
    CHECK(mid.valid);
    CHECK(std::abs(mid.rateMmH - 4.5) < 1e-4);
    CHECK(std::abs(mid.pop - 0.6125) < 1e-4);
    CHECK(std::abs(mid.weight - 1.0) < 1e-9);

    // Out of bounds -> invalid
    CHECK(!src.sample(45.0, 9.0, t0).valid);

    // Stale (5h after end -> weight decayed) vs expired (>12h -> invalid)
    const auto stale = src.sample(47.0, 9.0, t0 + 3600 + 5 * 3600);
    CHECK(stale.valid && stale.weight > 0.2 && stale.weight < 0.8);
    CHECK(!src.sample(47.0, 9.0, t0 + 3600 + 13 * 3600).valid);

    std::cout << "[PASS] MetNoPrecipSource bilinear/temporal interpolation & staleness\n";
}

void testTwoStageHurdleKrigingFrontalRainbandAndDryDomain() {
    // 1. All-dry domain (N_wet == 0): must never produce NaN or crash
    std::vector<PrecipObservation> dryOnly;
    for (int i = 0; i < 12; ++i) {
        dryOnly.push_back({46.0 + 0.15 * (i / 4), 8.0 + 0.15 * (i % 4), 400.0,
                           0.0, 1700000000, "D" + std::to_string(i), 0.1, true,
                           false, -1.0});
    }
    PrecipHurdleKriging dryModel;
    dryModel.build(dryOnly, nullptr, nullptr, 1700000000, true, true, false);
    CHECK(dryModel.isBuilt());
    CHECK(dryModel.wetStations() == 0);
    const auto dryQ = dryModel.query(46.2, 8.2, 400.0, 1700000000, nullptr);
    CHECK(dryQ.valid);
    CHECK(std::isfinite(dryQ.expectedMmH) && dryQ.expectedMmH < 0.05);
    CHECK(dryQ.pop < 0.05);

    // 2. Synthetic frontal rainband: West (lon < 9.0) is dry (0 mm/h),
    //    East (lon >= 9.0) has steady stratiform rain (~6.0 mm/h)
    std::vector<PrecipObservation> frontObs;
    for (int iy = 0; iy < 5; ++iy) {
        for (int ix = 0; ix < 6; ++ix) {
            const double lat = 46.5 + 0.25 * iy;
            const double lon = 8.0 + 0.40 * ix; // 8.0..10.0
            const double rate = (lon >= 9.0) ? (5.5 + 0.5 * (lon - 9.0)) : 0.0;
            frontObs.push_back({lat, lon, 500.0, rate, 1700000000,
                                "F_" + std::to_string(iy) + "_" +
                                    std::to_string(ix),
                                0.08, true, false, -1.0});
        }
    }

    PrecipHurdleKriging frontModel;
    frontModel.build(frontObs, nullptr, nullptr, 1700000000, true, true, false);
    CHECK(frontModel.isBuilt());
    CHECK(frontModel.totalStations() == 30);
    CHECK(frontModel.wetStations() == 15);

    // Query inside dry sector (8.3E) vs transition (8.95E) vs wet core (9.6E)
    const auto qDry = frontModel.query(47.0, 8.3, 500.0, 1700000000, nullptr);
    const auto qWet = frontModel.query(47.0, 9.6, 500.0, 1700000000, nullptr);
    const auto qOro =
        frontModel.query(47.0, 9.6, 500.0, 1700000000, nullptr, nullptr, 1.8);

    CHECK(qDry.valid && qWet.valid && qOro.valid);
    CHECK(qDry.pop < 0.15 && qDry.expectedMmH < 0.4);
    CHECK(qWet.pop > 0.85 && qWet.expectedMmH > 4.0 && qWet.expectedMmH < 9.0);
    CHECK(qWet.ci95HighMmH > qWet.expectedMmH);
    // Orographic windward enhancement amplifies predicted rain rate
    CHECK(qOro.expectedMmH > qWet.expectedMmH * 1.4);

    // Verify variogram priors are well-formed
    const auto pOcc = PrecipBaseline::forPrecipOccurrence();
    const auto pRate = PrecipBaseline::forPrecipLogRate();
    CHECK(pOcc.rangeMeanKm > pRate.rangeMeanKm);
    CHECK(pOcc.maxSill <= 0.25);
    CHECK(pRate.nuggetMean > pOcc.nuggetMean);

    std::cout << "[PASS] Two-Stage Hurdle Kriging (all-dry & frontal rainband)\n";
}

void testCaliforniaDryMajorityAndVarianceClampRegressions() {
    // Regression P1: Dry-majority California-like domain with 2 stuck desert
    // gauges (180 mm/h) + 60 dry + 10 wet stations must NOT produce phantom
    // rain or stdDev >= 2x mean over dry regions.
    std::vector<PrecipObservation> caObs;
    const int64_t ts = 1700000000;
    for (int i = 0; i < 60; ++i) {
        const double lat = 33.2 + (i % 10) * 0.15;
        const double lon = -117.5 + (i / 10) * 0.25;
        caObs.push_back({lat, lon, 150.0, 0.0, ts,
                         "CA_DRY_" + std::to_string(i), 0.15, true, false,
                         -1.0});
    }
    // 2 stuck desert gauges inside dry Salton/Mojave zone
    caObs.push_back({33.6, -116.9, 10.0, 180.0, ts, "CA_STUCK_1", 0.2, false,
                     false, -1.0});
    caObs.push_back({34.1, -117.1, 300.0, 205.0, ts, "CA_STUCK_2", 0.2, true,
                     false, -1.0});
    // Small wet cluster in far NW corner
    for (int i = 0; i < 10; ++i) {
        caObs.push_back({38.5 + (i % 3) * 0.15, -123.0 + (i / 3) * 0.15, 200.0,
                         2.5, ts, "CA_WET_" + std::to_string(i), 0.15, true,
                         false, -1.0});
    }

    PrecipHurdleKriging caModel;
    caModel.build(caObs, nullptr, nullptr, ts, true, true, false);
    CHECK(caModel.isBuilt());
    CHECK(caModel.lastQcStats().stuckWetRejected >= 2);

    const auto qDrySoCal = caModel.query(33.7, -116.5, 100.0, ts, nullptr);
    CHECK(qDrySoCal.valid);
    CHECK(qDrySoCal.pop < 0.15);
    CHECK(qDrySoCal.expectedMmH < 0.05);

    // Regression P2: Extreme logRateStd (2.5) must stay bounded <= kMaxPhysicalRateMmH
    const auto recExtreme = PrecipBaseline::reconstructHurdle(
        0.0, 0.35, 0.2, 1.5, 2.5, 2.0);
    CHECK(std::isfinite(recExtreme.stdDevMmH));
    CHECK(recExtreme.stdDevMmH <= PrecipBaseline::kMaxPhysicalRateMmH);
    const auto recZeroOccStd = PrecipBaseline::reconstructHurdle(
        0.0, 0.0, 0.5, 0.0, 0.5, 2.0);
    const auto recPosOccStd = PrecipBaseline::reconstructHurdle(
        0.0, 0.4, 0.5, 0.0, 0.5, 2.0);
    CHECK(recPosOccStd.stdDevMmH >= recZeroOccStd.stdDevMmH);

    // Regression P3: query() with stale timestamp decays toward prior
    const auto qFresh = caModel.query(38.6, -122.9, 200.0, ts, nullptr);
    const auto qStale =
        caModel.query(38.6, -122.9, 200.0, ts + 24 * 3600, nullptr);
    CHECK(qFresh.pop > qStale.pop);

    std::cout << "[PASS] Regressions P1/P2/P3 (CA dry-majority, variance clamp, temporal decay)\n";
}

} // namespace

int main() {
    testClimatologyAndOrographyPhysics();
    testHurdleReconstructionMomentsAndAsymmetricCI95();
    testPrecipThreeStageQc();
    testMetNoSyntheticPatchAndStaleness();
    testTwoStageHurdleKrigingFrontalRainbandAndDryDomain();
    testCaliforniaDryMajorityAndVarianceClampRegressions();
    std::cout << "All precipitation baseline tests PASSED.\n";
    return 0;
}
