#include "humidity_baseline.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

namespace {

void testPsychrometricRoundTripAndReference() {
    // WMO / Alduchov-Eskridge (1996) reference saturation vapor pressures
    const double es0 = HumidityBaseline::satVaporPressureWaterHpa(0.0);
    const double es20 = HumidityBaseline::satVaporPressureWaterHpa(20.0);
    const double es30 = HumidityBaseline::satVaporPressureWaterHpa(30.0);
    assert(std::abs(es0 - 6.1094) < 1e-4);
    assert(std::abs(es20 - 23.37) < 0.05);
    assert(std::abs(es30 - 42.37) < 0.05);

    // Exact round-trip identity (T, RH) -> Td -> RH across [-40, +50] C and [1, 100]%
    const double temps[] = {-40.0, -20.0, -5.0, 0.0, 10.0, 20.0, 35.0, 50.0};
    const double rhs[] = {1.0, 5.0, 15.0, 40.0, 65.0, 85.0, 99.0, 100.0};
    for (double t : temps) {
        for (double rh : rhs) {
            const double td = HumidityBaseline::dewPointFromTempRh(t, rh);
            assert(std::isfinite(td));
            assert(td <= t + 1e-9);
            const double rhBack = HumidityBaseline::rhFromTempDewPoint(t, td);
            assert(std::abs(rhBack - rh) < 1e-7);
        }
    }
    std::cout << "[PASS] Psychrometric round-trip & Alduchov-Eskridge reference values\n";
}

void testFreezingWaterVsIceFrostPoint() {
    // For T < 0 C, e_s,ice(T) < e_s,water(T), so for the same vapor pressure
    // (given by WMO liquid-water RH), the frost point Tf must be strictly
    // warmer than the dew point Td.
    for (double t : {-30.0, -15.0, -5.0}) {
        const double esW = HumidityBaseline::satVaporPressureWaterHpa(t);
        const double esI = HumidityBaseline::satVaporPressureIceHpa(t);
        assert(esI < esW);

        const double td = HumidityBaseline::dewPointFromTempRh(t, 70.0);
        const double tf = HumidityBaseline::frostPointFromTempRh(t, 70.0);
        assert(tf > td);
    }
    std::cout << "[PASS] Sub-0C water vs. ice saturation & frost-point monotonicity\n";
}

void testSupersaturationClampingAndDerivedMetrics() {
    // Td > T must clamp Td* = T, RH = 100%, VPD = 0, LCL = 0
    const HumidityReconstruction sat =
        HumidityBaseline::reconstruct(12.0, 0.8, 15.5, 1.0, 1013.25);
    assert(std::abs(sat.dewPointC - 12.0) < 1e-9);
    assert(std::abs(sat.rhPct - 100.0) < 1e-9);
    assert(std::abs(sat.vpdHpa) < 1e-9);
    assert(std::abs(sat.lclMeters) < 1e-9);
    assert(sat.ci95RhLow >= 0.0 && sat.ci95RhLow <= sat.rhPct);
    assert(sat.ci95RhHigh >= sat.rhPct && sat.ci95RhHigh <= 100.0);

    // Typical warm afternoon: T = 25 C, Td = 15 C -> LCL = 1250 m, VPD > 0, q > 0
    const HumidityReconstruction warm =
        HumidityBaseline::reconstruct(25.0, 0.6, 15.0, 0.8, 1013.25);
    assert(warm.rhPct > 50.0 && warm.rhPct < 58.0);
    assert(std::abs(warm.lclMeters - 1250.0) < 1e-6);
    assert(warm.vpdHpa > 13.0 && warm.vpdHpa < 16.0);
    assert(warm.specificHumidityKgKg > 0.009 && warm.specificHumidityKgKg < 0.012);
    assert(warm.rhStdPct > 0.5 && warm.rhStdPct < 15.0);
    assert(warm.ci95RhLow < warm.rhPct && warm.ci95RhHigh > warm.rhPct);
    assert(warm.ci95RhLow >= 0.0 && warm.ci95RhHigh <= 100.0);

    // Higher elevation -> lower standard pressure -> higher specific humidity for same Td
    const double pSea = HumidityBaseline::standardPressureHpa(0.0);
    const double pMtn = HumidityBaseline::standardPressureHpa(2500.0);
    assert(std::abs(pSea - 1013.25) < 1e-6);
    assert(pMtn > 720.0 && pMtn < 770.0);
    assert(HumidityBaseline::specificHumidity(5.0, pMtn) >
           HumidityBaseline::specificHumidity(5.0, pSea));

    std::cout << "[PASS] Supersaturation clamping, VPD, specific humidity, LCL & CI95\n";
}

void testSanitizeAndQcRules() {
    double td = 0.0;
    // Reject stuck-zero RH, out-of-range RH, NaN, and supersaturated raw Td
    assert(!HumidityBaseline::sanitizeAndConvertToTd(20.0, 0.0, std::nullopt, td));
    assert(!HumidityBaseline::sanitizeAndConvertToTd(20.0, 0.2, std::nullopt, td));
    assert(!HumidityBaseline::sanitizeAndConvertToTd(20.0, 102.0, std::nullopt, td));
    assert(!HumidityBaseline::sanitizeAndConvertToTd(
        std::numeric_limits<double>::quiet_NaN(), 50.0, std::nullopt, td));
    assert(!HumidityBaseline::sanitizeAndConvertToTd(10.0, std::nullopt, 11.0, td));

    // Allow mild calibration overshoot [100, 100.5]% -> clamp to 100% (Td == T)
    assert(HumidityBaseline::sanitizeAndConvertToTd(18.0, 100.3, std::nullopt, td));
    assert(std::abs(td - 18.0) < 1e-9);

    // Allow mild raw Td overshoot [T, T+0.5] -> clamp to T
    assert(HumidityBaseline::sanitizeAndConvertToTd(18.0, std::nullopt, 18.4, td));
    assert(std::abs(td - 18.0) < 1e-9);

    // Prefer native rawTdC over rhPct when both present (e.g. METAR/SYNOP)
    assert(HumidityBaseline::sanitizeAndConvertToTd(20.0, 50.0, 14.0, td));
    assert(std::abs(td - 14.0) < 1e-9);

    // Lapse-rate clamping and URL formatting
    assert(std::abs(HumidityBaseline::subgridDewPointLapseC(1000.0, 0.0) - (-2.0)) < 1e-9);
    assert(std::abs(HumidityBaseline::subgridDewPointLapseC(10000.0, 0.0) - (-12.0)) < 1e-9);
    assert(std::abs(HumidityBaseline::subgridDewPointLapseC(0.0, 10000.0) - 12.0) < 1e-9);
    assert(HumidityBaseline::monthUrl(1).find("CHELSA_hurs_01_1981-2010_V.2.1.tif") !=
           std::string::npos);
    assert(HumidityBaseline::monthUrl(12).find("CHELSA_hurs_12_1981-2010_V.2.1.tif") !=
           std::string::npos);

    // Quality tier noise ordering
    assert(HumidityBaseline::defaultTdNoiseStd(QualityTier::ReferencePyranometer) <
           HumidityBaseline::defaultTdNoiseStd(QualityTier::OfficialNMHS));
    assert(HumidityBaseline::defaultTdNoiseStd(QualityTier::OfficialNMHS) <
           HumidityBaseline::defaultTdNoiseStd(QualityTier::OfficialAviation));
    assert(HumidityBaseline::defaultTdNoiseStd(QualityTier::OfficialAviation) <
           HumidityBaseline::defaultTdNoiseStd(QualityTier::CitizenIoT));

    std::cout << "[PASS] Observation sanitization, lapse clamping, URL & tier noise\n";
}

void testSyntheticTdKrigingAndSpatialMadQc() {
    // Cluster of 10 stations around (46.0N, 11.0E) with true dTd ~ +2.0 C - 2.0 C/km * elevKm,
    // plus 1 stuck IoT sensor reporting dTd = +22.0 C (saturated/corrupted).
    std::vector<KrigingSample> samples;
    const double lats[] = {46.00, 46.06, 45.94, 46.03, 45.97,
                           46.08, 45.92, 46.01, 45.99, 46.05};
    const double lons[] = {11.00, 11.07, 10.93, 10.95, 11.08,
                           11.02, 10.98, 11.10, 10.90, 11.04};
    const double elevs[] = {200.0, 450.0, 300.0, 800.0, 600.0,
                            1100.0, 250.0, 500.0, 950.0, 350.0};

    for (int i = 0; i < 10; ++i) {
        KrigingSample s;
        s.stationId = "NMHS_" + std::to_string(i);
        s.latDeg = lats[i];
        s.lonDeg = lons[i];
        s.elevationM = elevs[i];
        s.value = 2.0 - 2.0 * (elevs[i] * 1e-3);
        const double sig = HumidityBaseline::defaultTdNoiseStd(QualityTier::OfficialNMHS);
        s.noiseVar = sig * sig;
        samples.push_back(s);
    }

    // Inject stuck/corrupted CitizenIoT outlier
    KrigingSample bad;
    bad.stationId = "IOT_STUCK";
    bad.latDeg = 46.02;
    bad.lonDeg = 11.01;
    bad.elevationM = 400.0;
    bad.value = 22.0;
    bad.noiseVar = 6.25;
    samples.push_back(bad);

    const size_t rejected = HumidityBaseline::filterHumidityOutliers(samples);
    assert(rejected == 1);
    assert(samples.size() == 10);

    // Build LocalKriging with HumidityBaseline priors & adaptive coarse ElevationPrior
    const auto priors = HumidityBaseline::forHumidityTd();
    VariogramParams vp;
    vp.kernel = KernelType::Matern32;
    vp.rangeKm = priors.rangeMeanKm;
    vp.nugget = priors.nuggetMean;
    vp.sill = 4.0;
    vp.timeRangeHours = priors.timeRangeMeanHours;

    LocalKriging krig;
    krig.build(samples, vp, HumidityBaseline::elevationPrior(true));

    // Query at 1000 m elevation: expected dTd ~ 2.0 - 2.0 * 1.0 = 0.0 C
    const KrigingResult res = krig.query(46.01, 11.01, 1000.0, 10);
    assert(res.valid);
    assert(std::abs(res.mean - 0.0) < 0.6);

    // Recombine with a mountain air temperature T = 14.0 C and Td_base = 8.0 C -> Td ~ 8.0 C
    const HumidityReconstruction rec = HumidityBaseline::reconstruct(
        14.0, 0.7, 8.0 + res.mean, res.stdDev,
        HumidityBaseline::standardPressureHpa(1000.0));
    assert(rec.rhPct > 55.0 && rec.rhPct < 75.0);
    assert(rec.ci95RhLow >= 0.0 && rec.ci95RhHigh <= 100.0);
    assert(rec.vpdHpa > 0.0);
    assert(rec.lclMeters > 400.0 && rec.lclMeters < 1100.0);

    std::cout << "[PASS] Synthetic dTd Kriging + Spatial-MAD outlier rejection (mean dTd="
              << res.mean << " C, RH=" << rec.rhPct << "%)\n";
}

void testMountainLapseAndColdFrontRegressions() {
    // Regression H1: sampleDewPointC at 3000m with default refElevM=NaN must
    // NOT double-subtract -2.0 * 3.0 = -6.0 C on top of ChelsaBaseline.
    auto chelsa = std::make_shared<ChelsaBaseline>("/tmp/earth_nonexistent_cog_cache");
    HumidityBaseline hb("/tmp/earth_nonexistent_cog_cache", chelsa);
    const double tdDefault = hb.sampleDewPointC(46.0, 11.0, 180, 3000.0);
    const double tdExplicitZeroRef =
        hb.sampleDewPointC(46.0, 11.0, 180, 3000.0, 0.0);
    assert(std::abs((tdDefault - tdExplicitZeroRef) - 6.0) < 1e-6);

    // Regression H2: Cold front (T 10 C colder than climatology) + tempStdC > 0
    // raises RH (clamped <= 100%) and increases rhStdPct vs tempStdC == 0.
    const auto recWarm = HumidityBaseline::reconstruct(22.0, 0.0, 10.0, 0.8);
    const auto recCold = HumidityBaseline::reconstruct(12.0, 1.5, 10.0, 0.8);
    const auto recColdNoTStd =
        HumidityBaseline::reconstruct(12.0, 0.0, 10.0, 0.8);
    assert(recCold.rhPct > recWarm.rhPct + 25.0);
    assert(recCold.rhPct <= 100.0);
    assert(recCold.rhStdPct > recColdNoTStd.rhStdPct);

    std::cout << "[PASS] Regressions H1/H2 (no mountain Td double-lapse, cold-front T+sigmaT coupling)\n";
}

void testCorrelatedReconstructAndEmpiricalCorrelation() {
    // 1. Correlated bivariate normal (T, Td) Monte Carlo verification (20,000 draws)
    {
        constexpr int kDraws = 20000;
        const double muT = 22.0, sigT = 0.9;
        const double muTd = 13.0, sigTd = 0.8;
        const double corrTTd = 0.75;

        const auto recUncorr = HumidityBaseline::reconstructCorrelated(
            muT, sigT, muTd, sigTd, 0.0);
        const auto recCorr = HumidityBaseline::reconstructCorrelated(
            muT, sigT, muTd, sigTd, corrTTd);

        assert(recCorr.rhStdPct < recUncorr.rhStdPct);

        std::mt19937_64 rng(4242ULL);
        std::normal_distribution<double> norm(0.0, 1.0);
        const double c = std::sqrt(1.0 - corrTTd * corrTTd);

        double sumRh = 0.0;
        double sumRh2 = 0.0;
        int insideCi = 0;
        for (int i = 0; i < kDraws; ++i) {
            const double z1 = norm(rng);
            const double z2 = norm(rng);
            const double tDraw = muT + sigT * z1;
            const double tdDraw = muTd + sigTd * (corrTTd * z1 + c * z2);
            const double rhDraw =
                HumidityBaseline::rhFromTempDewPoint(tDraw, tdDraw);
            sumRh += rhDraw;
            sumRh2 += rhDraw * rhDraw;
            if (rhDraw >= recCorr.ci95RhLow && rhDraw <= recCorr.ci95RhHigh) {
                ++insideCi;
            }
        }
        const double mcMean = sumRh / kDraws;
        const double mcStd =
            std::sqrt(std::max(0.0, sumRh2 / kDraws - mcMean * mcMean));
        const double coverage = static_cast<double>(insideCi) / kDraws;

        assert(std::abs(recCorr.rhStdPct - mcStd) < 0.35);
        assert(coverage >= 0.93 && coverage <= 0.97);
    }

    // 2. Near-saturation truncated-normal variance reduction (Td approaching T)
    {
        constexpr int kDraws = 20000;
        const double muT = 15.0, sigT = 0.8;
        const double muTd = 14.8, sigTd = 0.8;
        const double corrTTd = 0.60;

        const auto recUnreduced = HumidityBaseline::reconstruct(
            muT, sigT, muTd, sigTd, 1013.25, corrTTd);
        const auto recNearSat = HumidityBaseline::reconstructCorrelated(
            muT, sigT, muTd, sigTd, corrTTd);

        assert(recNearSat.rhStdPct < recUnreduced.rhStdPct);
        assert(recNearSat.ci95RhLow >= 0.0 && recNearSat.ci95RhHigh <= 100.0);
        assert(recNearSat.ci95RhLow <= recNearSat.rhPct &&
               recNearSat.rhPct <= recNearSat.ci95RhHigh);

        std::mt19937_64 rng(7777ULL);
        std::normal_distribution<double> norm(0.0, 1.0);
        const double c = std::sqrt(1.0 - corrTTd * corrTTd);
        double sumRh = 0.0;
        double sumRh2 = 0.0;
        for (int i = 0; i < kDraws; ++i) {
            const double z1 = norm(rng);
            const double z2 = norm(rng);
            const double tDraw = muT + sigT * z1;
            const double tdDraw = muTd + sigTd * (corrTTd * z1 + c * z2);
            const double rhDraw =
                HumidityBaseline::rhFromTempDewPoint(tDraw, tdDraw);
            sumRh += rhDraw;
            sumRh2 += rhDraw * rhDraw;
        }
        const double mcMean = sumRh / kDraws;
        const double mcStd =
            std::sqrt(std::max(0.0, sumRh2 / kDraws - mcMean * mcMean));
        assert(std::abs(recNearSat.rhStdPct - mcStd) < 0.5);
    }

    // 3. Empirical (T, Td) residual correlation estimator
    {
        std::vector<KrigingSample> tSmall, tdSmall;
        for (int i = 0; i < 10; ++i) {
            KrigingSample ts, ds;
            ts.stationId = "ST_" + std::to_string(i);
            ds.stationId = ts.stationId;
            ts.timestampSec = 1700000000LL;
            ds.timestampSec = 1700000000LL;
            ts.value = static_cast<double>(i);
            ds.value = static_cast<double>(i);
            tSmall.push_back(ts);
            tdSmall.push_back(ds);
        }
        assert(std::abs(HumidityBaseline::estimateTempTdCorrelation(tSmall, tdSmall) - 0.65) < 1e-12);

        // 40 co-located pairs with known positive correlation, plus clamping checks
        std::vector<KrigingSample> tSamps, tdSamps, tdNeg, tdPerfect;
        std::mt19937_64 rng(12345ULL);
        std::normal_distribution<double> norm(0.0, 1.0);
        const double trueRho = 0.72;
        const double c = std::sqrt(1.0 - trueRho * trueRho);
        for (int i = 0; i < 40; ++i) {
            const double z1 = norm(rng);
            const double z2 = norm(rng);
            KrigingSample ts, ds, dn, dp;
            ts.stationId = "OBS_" + std::to_string(i);
            ds.stationId = ts.stationId;
            dn.stationId = ts.stationId;
            dp.stationId = ts.stationId;
            ts.timestampSec = 1700000000LL + i * 3600LL;
            ds.timestampSec = ts.timestampSec;
            dn.timestampSec = ts.timestampSec;
            dp.timestampSec = ts.timestampSec;
            ts.value = z1;
            ds.value = trueRho * z1 + c * z2;
            dn.value = -z1;
            dp.value = 1.5 * z1;
            tSamps.push_back(ts);
            tdSamps.push_back(ds);
            tdNeg.push_back(dn);
            tdPerfect.push_back(dp);
        }
        const double estRho =
            HumidityBaseline::estimateTempTdCorrelation(tSamps, tdSamps);
        assert(estRho >= 0.45 && estRho <= 0.90);
        assert(std::abs(HumidityBaseline::estimateTempTdCorrelation(tSamps, tdNeg) - 0.0) < 1e-12);
        assert(std::abs(HumidityBaseline::estimateTempTdCorrelation(tSamps, tdPerfect) - 0.90) < 1e-12);
    }

    std::cout << "[PASS] Correlated (T, Td) UQ propagation (MC 20k) & empirical correlation\n";
}

} // namespace

int main() {
    testPsychrometricRoundTripAndReference();
    testFreezingWaterVsIceFrostPoint();
    testSupersaturationClampingAndDerivedMetrics();
    testSanitizeAndQcRules();
    testSyntheticTdKrigingAndSpatialMadQc();
    testMountainLapseAndColdFrontRegressions();
    testCorrelatedReconstructAndEmpiricalCorrelation();
    std::cout << "ALL HUMIDITY BASELINE TESTS PASSED!\n";
    return 0;
}
