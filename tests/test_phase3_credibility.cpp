#include "composite_dataset.hpp"
#include "http_utils.hpp"
#include "solar_baseline.hpp"
#include "solar_mcp.hpp"
#include "solar_pv_analysis.hpp"
#include "station_provider.hpp"

#include <cassert>
#include <cmath>
#include <ctime>
#include <iostream>
#include <memory>
#include <vector>

namespace {

void testPvPhysicsAndDefaults() {
    // 1. tax_credit_pct defaults to 0.0 (no global Italian default)
    pv::PvSystemConfig cfg;
    assert(cfg.economics.tax_credit_pct == 0.0);
    cfg.planes.push_back(pv::PlaneConfig{"Main", 30.0, 180.0, 5.0});
    cfg.mc_samples = 1;

    // Build a 10-day clear-sky synthetic SiteData with wind_10m_ms
    auto makeSite = [&](double windMs) {
        pv::SiteData sd;
        sd.meta.lat_deg = 45.0;
        sd.meta.lon_deg = 12.0;
        sd.meta.elev_m = 100.0;
        sd.meta.svf = 1.0;
        sd.step_hours = 1.0;
        const int64_t t0 = 1782000000; // June 2026
        for (int h = 0; h < 240; ++h) {
            const int64_t ts = t0 + h * 3600;
            const SolarAngles sa = computeSolarAngles(45.0, 12.0, ts);
            const ClearSkyResult cs = evaluateClearSky(45.0, 12.0, 100.0, ts);
            pv::SiteTimestep st;
            st.timestamp_sec = ts;
            st.timestamp_utc = "2026-06-21T12:00:00Z";
            st.solar_elev_deg = sa.elevRad * 180.0 / 3.14159265358979323846;
            st.solar_az_deg = sa.azRad * 180.0 / 3.14159265358979323846;
            st.ghi_wm2 = cs.ghi;
            st.dni_wm2 = (st.solar_elev_deg > 2.0)
                             ? (cs.direct / std::max(0.05, std::sin(sa.elevRad)))
                             : 0.0;
            st.dhi_wm2 = cs.diffuse;
            st.ghi_clearsky_wm2 = cs.ghi;
            st.clearness_kt = (cs.ghi > 20.0) ? 1.0 : 0.0;
            st.temp_c = 28.0;
            st.wind_10m_ms = windMs;
            sd.steps.push_back(st);
        }
        return sd;
    };

    const pv::PvAnalysisResult resCalm = pv::runPvAnalysis(makeSite(0.5), cfg);
    const pv::PvAnalysisResult resWindy = pv::runPvAnalysis(makeSite(5.0), cfg);
    assert(resWindy.total_kwh_det > resCalm.total_kwh_det);

    // 2. Itemized loss wiring: increasing loss_soiling_pct from 2% to 10% reduces yield by ~8.16%
    pv::PvSystemConfig cfgHighSoil = cfg;
    cfgHighSoil.loss_soiling_pct = 10.0;
    const pv::PvAnalysisResult resHighSoil =
        pv::runPvAnalysis(makeSite(1.0), cfgHighSoil);
    const pv::PvAnalysisResult resBase = pv::runPvAnalysis(makeSite(1.0), cfg);
    const double expectedRatio = (1.0 - 0.10) / (1.0 - 0.02);
    const double actualRatio = resHighSoil.net_ac_kwh / resBase.net_ac_kwh;
    assert(std::abs(actualRatio - expectedRatio) < 0.01);

    std::cout << "[PASS] PV physics (Faiman wind cooling, itemized losses, 0% default tax credit)\n";
}

class FixedObsProvider final : public IStationProvider {
  public:
    FixedObsProvider(std::string name, QualityTier qt,
                     std::vector<StationObs> obs)
        : name_(std::move(name)), qt_(qt), obs_(std::move(obs)) {}
    std::string name() const override { return name_; }
    GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
    bool isGlobal() const override { return true; }
    QualityTier qualityTier() const override { return qt_; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi;
    }
    bool fetchLatest(const std::string &,
                     std::vector<StationObs> &out) override {
        out = obs_;
        return true;
    }

  private:
    std::string name_;
    QualityTier qt_;
    std::vector<StationObs> obs_;
};

class FixedDataset final : public IDataset {
  public:
    FixedDataset(std::vector<DataPoint> pts) : pts_(std::move(pts)) {}
    const DatasetDisplayConfig &displayConfig() const override { return cfg_; }
    bool fetchOrUpdate(const std::string &) override { return true; }
    const std::vector<DataPoint> &points() const override { return pts_; }

  private:
    DatasetDisplayConfig cfg_;
    std::vector<DataPoint> pts_;
};

void testDedupElevationAndQualityTier() {
    const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));

    // 1. StationProviderPool must NOT merge stations 0.5 km apart with 400 m elevation difference
    StationObs valley;
    valley.stationId = "VALLEY";
    valley.latDeg = 46.000;
    valley.lonDeg = 12.000;
    valley.elevationM = 200.0;
    valley.tempC = 15.0;
    valley.timestampSec = nowUtc;
    valley.tempTimestampSec = nowUtc;

    StationObs ridge = valley;
    ridge.stationId = "RIDGE";
    ridge.latDeg = 46.004; // ~0.44 km away
    ridge.elevationM = 600.0; // +400 m higher
    ridge.tempC = 12.0;

    StationProviderPool pool(2.0);
    pool.addProvider(std::make_shared<FixedObsProvider>(
        "NetA", QualityTier::OfficialNMHS,
        std::vector<StationObs>{valley, ridge}));
    assert(pool.fetchAllLatest("/tmp/earth_unused_cache", true));
    std::vector<DataPoint> pts;
    pool.extractVariable(WeatherVar::Temperature, pts);
    assert(pts.size() == 2);

    // 2. CompositeDataset must NOT let fresher CitizenIoT overwrite ReferencePyranometer
    DataPoint refPt;
    refPt.stationId = "REF";
    refPt.latDeg = 45.0;
    refPt.lonDeg = 12.0;
    refPt.value = 600.0;
    refPt.timestampSec = nowUtc - 1800;
    refPt.qualityTier = static_cast<uint8_t>(QualityTier::ReferencePyranometer);

    DataPoint iotPt = refPt;
    iotPt.stationId = "IOT";
    iotPt.value = 300.0;
    iotPt.timestampSec = nowUtc; // 30 min newer!
    iotPt.qualityTier = static_cast<uint8_t>(QualityTier::CitizenIoT);

    std::vector<std::unique_ptr<IDataset>> children;
    children.push_back(
        std::make_unique<FixedDataset>(std::vector<DataPoint>{refPt}));
    children.push_back(
        std::make_unique<FixedDataset>(std::vector<DataPoint>{iotPt}));
    CompositeDataset comp(DatasetDisplayConfig{}, std::move(children),
                          {"RefNet", "IoTNet"}, 2.0);
    assert(comp.fetchOrUpdate("/tmp/earth_unused_cache"));
    assert(comp.points().size() == 1);
    assert(comp.points()[0].stationId == "REF");
    assert(std::abs(comp.points()[0].value - 600.0) < 1e-6);

    std::cout << "[PASS] Elevation-aware dedup & QualityTier-priority CompositeDataset\n";
}

void testMcpNonOverlappingAndKc() {
    // Ground site in 2026 vs ERA5 archive in 2020 (non-overlapping)
    pv::SiteData ground;
    ground.meta.lat_deg = 45.0;
    ground.meta.lon_deg = 12.0;
    ground.meta.elev_m = 100.0;
    for (int h = 0; h < 24 * 30; ++h) {
        pv::SiteTimestep st;
        st.timestamp_sec = 1767225600 + h * 3600; // Jan 2026
        st.ghi_wm2 = 300.0;
        st.temp_c = 5.0;
        ground.steps.push_back(st);
    }

    std::vector<pv::Era5HourlyStep> era5;
    for (int h = 0; h < 24 * 30; ++h) {
        pv::Era5HourlyStep es;
        es.timestamp_sec = 1577836800 + h * 3600; // Jan 2020
        es.timestamp_utc = "2020-01-15T12:00:00Z";
        es.ghi_wm2 = 200.0;
        es.temp_c = 4.0;
        es.wind_10m_ms = 2.5;
        es.ghi_valid = true;
        era5.push_back(es);
    }

    pv::SiteData outSite;
    pv::McpDiagnostics diag;
    assert(pv::applyEra5Mcp(ground, era5, HorizonProfile{}, 1, 1, outSite, diag));
    assert(diag.mode == "era5_uncalibrated");
    assert(!diag.exact_overlap);
    assert(diag.archive_start_year == 2020 && diag.archive_end_year == 2020);
    // Must not scale 400 -> 300 (scale stays 1.0)
    assert(std::abs(diag.monthly_ghi_scale[0] - 1.0) < 1e-6);

    // Check daytime step has ghi_clearsky_wm2 > 0 and Kc = ghi / ghi_clearsky
    bool checkedDay = false;
    for (const auto &st : outSite.steps) {
        if (st.solar_elev_deg > 15.0 && st.ghi_clearsky_wm2 > 100.0) {
            const double expectedKc = st.ghi_wm2 / st.ghi_clearsky_wm2;
            assert(std::abs(st.clearness_kt - expectedKc) < 1e-6);
            assert(std::abs(st.wind_10m_ms - 2.5) < 1e-6);
            checkedDay = true;
            break;
        }
    }
    assert(checkedDay);
    std::cout << "[PASS] MCP non-overlapping uncalibrated mode & true Kc / wind_10m_ms\n";
}

} // namespace

int main() {
    http_utils::HttpRuntime httpRuntime;
    testPvPhysicsAndDefaults();
    testDedupElevationAndQualityTier();
    testMcpNonOverlappingAndKc();
    std::cout << "\nALL PHASE 3 CREDIBILITY TESTS PASSED!\n";
    return 0;
}
