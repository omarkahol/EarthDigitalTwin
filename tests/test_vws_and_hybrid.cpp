#include "http_utils.hpp"
#include "hybrid_energy.hpp"
#include "vws.hpp"

#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

namespace fs = std::filesystem;

namespace {

void testTurbinePowerCurveAndDensity() {
    earth::energy::WindTurbineConfig cfg;
    cfg.enabled = true;
    cfg.ratedKw = 3600.0;
    cfg.numTurbines = 2;
    cfg.cutInMs = 3.0;
    cfg.ratedWindMs = 11.5;
    cfg.cutOutMs = 25.0;

    // Below cut-in -> 0
    assert(earth::energy::evaluateTurbinePowerKw(cfg, 2.5, 1.225) == 0.0);
    // Above cut-out -> 0
    assert(earth::energy::evaluateTurbinePowerKw(cfg, 26.0, 1.225) == 0.0);
    // At rated -> 2 * 3600 = 7200 kW
    assert(std::abs(earth::energy::evaluateTurbinePowerKw(cfg, 12.5, 1.225) -
                    7200.0) < 1e-6);

    // 2000 m altitude lower air density reduces mid-ramp power
    const double rhoSea = earth::energy::airDensityKgM3(15.0, 1013.25);
    const double rhoMtn = earth::energy::airDensityKgM3(2.0, 795.0);
    assert(rhoMtn < rhoSea);
    const double pSea = earth::energy::evaluateTurbinePowerKw(cfg, 8.0, rhoSea);
    const double pMtn = earth::energy::evaluateTurbinePowerKw(cfg, 8.0, rhoMtn);
    assert(pMtn > 0.0 && pMtn < pSea);

    std::cout << "[PASS] Wind turbine power curve & air-density scaling (pSea="
              << pSea << " kW, pMtn=" << pMtn << " kW)\n";
}

void testHybridConservationAndComplementarity() {
    const auto series = earth::vws::buildSyntheticSeries(46.04, 12.53, 150.0, 30);
    assert(series.steps.size() == 720);

    // 1. PV-only with load
    earth::energy::HybridSystemConfig pvOnly;
    pvOnly.pvConfig.mc_samples = 1;
    pvOnly.pvConfig.planes.push_back(pv::PlaneConfig{"PV", 30.0, 180.0, 500.0});
    pvOnly.pvConfig.economics.enabled = true;
    pvOnly.pvConfig.economics.load.enabled = true;
    pvOnly.pvConfig.economics.load.annual_kwh = 1200000.0;
    const auto rPv = earth::energy::runHybridAnalysis(series, pvOnly);
    assert(rPv.pvNetKwh > 0.0 && rPv.windNetKwh == 0.0);
    assert(std::abs(rPv.totalGenKwh -
                    (rPv.directLoadServedKwh + rPv.battChargeKwh +
                     rPv.gridExportKwh + rPv.curtailedKwh)) < 1e-3);

    // 2. Hybrid PV + Wind + BESS + Grid-Cap
    earth::energy::HybridSystemConfig hyb = pvOnly;
    hyb.wind.enabled = true;
    hyb.wind.ratedKw = 500.0;
    hyb.wind.hubHeightM = 100.0;
    hyb.gridConnectionKw = 100.0;
    hyb.pvConfig.economics.battery.capacity_kwh = 2000.0;

    // Also compare against Hybrid without BESS to verify curtailment capture
    auto hybNoBess = hyb;
    hybNoBess.pvConfig.economics.battery.capacity_kwh = 0.0;
    const auto rNoBess = earth::energy::runHybridAnalysis(series, hybNoBess);
    const auto rHyb = earth::energy::runHybridAnalysis(series, hyb);

    // Exact energy conservation
    assert(std::abs(rHyb.totalGenKwh -
                    (rHyb.directLoadServedKwh + rHyb.battChargeKwh +
                     rHyb.gridExportKwh + rHyb.curtailedKwh)) < 1e-3);
    assert(std::abs(rNoBess.totalGenKwh -
                    (rNoBess.directLoadServedKwh + rNoBess.battChargeKwh +
                     rNoBess.gridExportKwh + rNoBess.curtailedKwh)) < 1e-3);

    // Diurnal complementarity: synthetic wind peaks at night -> negative correlation with PV
    assert(rHyb.pvWindHourlyCorrelation < -0.3);
    // Hybrid + BESS achieves higher autarky than PV-only
    assert(rHyb.autarkyPct > rPv.autarkyPct);
    // BESS captures curtailment under grid connection cap
    std::cout << "[INFO] curtailed noBess=" << rNoBess.curtailedKwh
              << " hyb=" << rHyb.curtailedKwh
              << " chg=" << rHyb.battChargeKwh
              << " dis=" << rHyb.battDischargeKwh << "\n";
    assert(rNoBess.curtailedKwh > 0.0);
    assert(rHyb.curtailedKwh < rNoBess.curtailedKwh);

    std::cout << "[PASS] Hybrid conservation, complementarity (r="
              << rHyb.pvWindHourlyCorrelation
              << "), autarky=" << rHyb.autarkyPct
              << "% & curtailment capture (" << rNoBess.curtailedKwh << " -> "
              << rHyb.curtailedKwh << " kWh)\n";
}

void testVwsAndHybridSerialization() {
    const auto series = earth::vws::buildSyntheticSeries(46.04, 12.53, 150.0, 5);
    const fs::path tmpDir = fs::temp_directory_path() / "earth_phase4_test";
    std::error_code ec;
    fs::create_directories(tmpDir, ec);

    const fs::path csvPath = tmpDir / "vws.csv";
    const fs::path jsonPath = tmpDir / "vws.json";
    const fs::path hybPath = tmpDir / "hybrid.json";

    assert(earth::vws::writeVwsCsv(csvPath.string(), series));
    assert(earth::vws::writeVwsJson(jsonPath.string(), series));

    earth::energy::HybridSystemConfig cfg;
    cfg.pvConfig.mc_samples = 1;
    cfg.pvConfig.planes.push_back(pv::PlaneConfig{"PV", 30.0, 180.0, 100.0});
    cfg.wind.enabled = true;
    cfg.wind.ratedKw = 100.0;
    const auto res = earth::energy::runHybridAnalysis(series, cfg);
    assert(earth::energy::writeHybridJson(hybPath.string(), res));

    // Verify provenance & schema_version: 2 present
    std::ifstream ifs(hybPath);
    const std::string content((std::istreambuf_iterator<char>(ifs)),
                              std::istreambuf_iterator<char>());
    assert(content.find("\"schema_version\": 2") != std::string::npos);
    assert(content.find("Copernicus Climate Change Service") != std::string::npos);

    fs::remove_all(tmpDir, ec);
    std::cout << "[PASS] VWS CSV/JSON & Hybrid schema_version=2 serialization\n";
}

} // namespace

int main() {
    http_utils::HttpRuntime httpRuntime;
    testTurbinePowerCurveAndDensity();
    testHybridConservationAndComplementarity();
    testVwsAndHybridSerialization();
    std::cout << "\nALL PHASE 4 VWS & HYBRID TESTS PASSED!\n";
    return 0;
}
