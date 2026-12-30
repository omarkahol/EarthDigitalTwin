#include "chelsa_baseline.hpp"
#include "cloud_baseline.hpp"
#include "dynamical_baseline.hpp"
#include "elevation.hpp"
#include "europe_providers.hpp"
#include "http_utils.hpp"
#include "humidity_baseline.hpp"
#include "hybrid_energy.hpp"
#include "precip_baseline.hpp"
#include "pressure_baseline.hpp"
#include "process_runner.hpp"
#include "site_export.hpp"
#include "vws.hpp"
#include "wind_baseline.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

void printUsage() {
    std::cout
        << "earth-cli — Headless Virtual Weather Station & Hybrid Energy Engine\n\n"
        << "Usage:\n"
        << "  earth-cli vws --lat <deg> --lon <deg> [--elev <m>] [--years <N>] "
           "[--end-year <Y>] [--offline-synthetic] [--format csv|json] -o <path>\n"
        << "  earth-cli hybrid --lat <deg> --lon <deg> [--pv-kwp <kW>] [--wind-kw <kW>] "
           "[--hub-m <m>] [--bess-kwh <kWh>] [--grid-kw <kW>] [--load-kwh <kWh>] "
           "[--offline-synthetic] -o <out.json>\n"
        << "  earth-cli batch --sites <sites.csv> --out-dir <dir> [--offline-synthetic]\n"
        << "  earth-cli export --lat <deg> --lon <deg> --start <YYYY-MM-DD> --end <YYYY-MM-DD> "
           "[--elev <m>] [--step <sec>] [--tz <tz>] [--vars solar,temp,wind,pressure,humidity,precip,clouds] "
           "[--out-dir <dir>] [--csv] [--xlsx] [--pdf] [--no-sensors]\n"
        << "  earth-cli check-deps\n";
}

int cmdCheckDeps() {
    const std::string pyBin =
        fs::exists(".venv/bin/python3") ? ".venv/bin/python3" : "python3";
    const auto pyRes = earth::runProcess({pyBin, "--version"}, nullptr, 10);
    const auto mplRes = earth::runProcess(
        {pyBin, "-c", "import matplotlib, numpy"}, nullptr, 15);
    const auto texRes = earth::runProcess({"pdflatex", "--version"}, nullptr, 10);

    std::cout << "{\n"
              << "  \"python_bin\": \"" << pyBin << "\",\n"
              << "  \"python_ok\": " << (pyRes.launched && pyRes.exitCode == 0 ? "true" : "false") << ",\n"
              << "  \"matplotlib_numpy_ok\": " << (mplRes.launched && mplRes.exitCode == 0 ? "true" : "false") << ",\n"
              << "  \"pdflatex_ok\": " << (texRes.launched && texRes.exitCode == 0 ? "true" : "false") << "\n"
              << "}\n";
    return 0;
}

int cmdVws(int argc, char *argv[]) {
    earth::vws::VwsRequest req;
    bool offlineSynthetic = false;
    std::string format = "csv";
    std::string outPath = "vws_output.csv";

    for (int i = 2; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--lat" && i + 1 < argc) req.latDeg = std::atof(argv[++i]);
        else if (a == "--lon" && i + 1 < argc) req.lonDeg = std::atof(argv[++i]);
        else if (a == "--elev" && i + 1 < argc) req.elevM = std::atof(argv[++i]);
        else if (a == "--years" && i + 1 < argc) req.era5Years = std::atoi(argv[++i]);
        else if (a == "--end-year" && i + 1 < argc) req.endYearHint = std::atoi(argv[++i]);
        else if (a == "--offline-synthetic") offlineSynthetic = true;
        else if (a == "--format" && i + 1 < argc) format = argv[++i];
        else if ((a == "-o" || a == "--out") && i + 1 < argc) outPath = argv[++i];
    }

    earth::vws::VwsSeries series;
    if (offlineSynthetic) {
        const double elev = std::isfinite(req.elevM) ? req.elevM : 100.0;
        series = earth::vws::buildSyntheticSeries(req.latDeg, req.lonDeg, elev, 30);
    } else {
        std::string err;
        if (!earth::vws::queryVirtualWeatherStation(req, series, &err)) {
            std::cerr << "Error: " << err << "\n";
            return 1;
        }
    }

    std::string wErr;
    const bool ok = (format == "json")
                        ? earth::vws::writeVwsJson(outPath, series, &wErr)
                        : earth::vws::writeVwsCsv(outPath, series, &wErr);
    if (!ok) {
        std::cerr << "Write error: " << wErr << "\n";
        return 1;
    }
    std::cout << "Wrote " << series.steps.size() << " timesteps to " << outPath << "\n";
    return 0;
}

int cmdHybrid(int argc, char *argv[]) {
    earth::vws::VwsRequest req;
    bool offlineSynthetic = false;
    double pvKwp = 100.0;
    double windKw = 0.0;
    double hubM = 100.0;
    double bessKwh = 0.0;
    double gridKw = 0.0;
    double loadKwh = 0.0;
    std::string outPath = "hybrid_results.json";

    for (int i = 2; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--lat" && i + 1 < argc) req.latDeg = std::atof(argv[++i]);
        else if (a == "--lon" && i + 1 < argc) req.lonDeg = std::atof(argv[++i]);
        else if (a == "--elev" && i + 1 < argc) req.elevM = std::atof(argv[++i]);
        else if (a == "--pv-kwp" && i + 1 < argc) pvKwp = std::atof(argv[++i]);
        else if (a == "--wind-kw" && i + 1 < argc) windKw = std::atof(argv[++i]);
        else if (a == "--hub-m" && i + 1 < argc) hubM = std::atof(argv[++i]);
        else if (a == "--bess-kwh" && i + 1 < argc) bessKwh = std::atof(argv[++i]);
        else if (a == "--grid-kw" && i + 1 < argc) gridKw = std::atof(argv[++i]);
        else if (a == "--load-kwh" && i + 1 < argc) loadKwh = std::atof(argv[++i]);
        else if (a == "--offline-synthetic") offlineSynthetic = true;
        else if ((a == "-o" || a == "--out") && i + 1 < argc) outPath = argv[++i];
    }

    earth::vws::VwsSeries series;
    if (offlineSynthetic) {
        const double elev = std::isfinite(req.elevM) ? req.elevM : 100.0;
        series = earth::vws::buildSyntheticSeries(req.latDeg, req.lonDeg, elev, 30);
    } else {
        std::string err;
        if (!earth::vws::queryVirtualWeatherStation(req, series, &err)) {
            std::cerr << "Error: " << err << "\n";
            return 1;
        }
    }

    earth::energy::HybridSystemConfig cfg;
    cfg.pvConfig.mc_samples = 1;
    if (pvKwp > 0.0) {
        const double optAz = (req.latDeg >= 0.0) ? 180.0 : 0.0;
        cfg.pvConfig.planes.push_back(pv::PlaneConfig{"PV Array", 30.0, optAz, pvKwp});
    }
    if (windKw > 0.0) {
        cfg.wind.enabled = true;
        cfg.wind.ratedKw = windKw;
        cfg.wind.hubHeightM = hubM;
    }
    cfg.gridConnectionKw = gridKw;
    cfg.pvConfig.economics.enabled = true;
    cfg.pvConfig.economics.battery.capacity_kwh = bessKwh;
    if (loadKwh > 0.0) {
        cfg.pvConfig.economics.load.enabled = true;
        cfg.pvConfig.economics.load.annual_kwh = loadKwh;
    }

    const auto res = earth::energy::runHybridAnalysis(series, cfg);
    std::string wErr;
    if (!earth::energy::writeHybridJson(outPath, res, &wErr)) {
        std::cerr << "Write error: " << wErr << "\n";
        return 1;
    }
    std::cout << "Hybrid analysis complete -> " << outPath
              << " (PV=" << res.pvNetKwh << " kWh, Wind=" << res.windNetKwh
              << " kWh, Curtailed=" << res.curtailedKwh << " kWh)\n";
    return 0;
}

int cmdBatch(int argc, char *argv[]) {
    std::string sitesCsv;
    std::string outDir = "batch_out";
    bool offlineSynthetic = false;

    for (int i = 2; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--sites" && i + 1 < argc) sitesCsv = argv[++i];
        else if (a == "--out-dir" && i + 1 < argc) outDir = argv[++i];
        else if (a == "--offline-synthetic") offlineSynthetic = true;
    }
    if (sitesCsv.empty()) {
        std::cerr << "Missing --sites <sites.csv>\n";
        return 1;
    }

    std::ifstream in(sitesCsv);
    if (!in) {
        std::cerr << "Cannot open sites CSV: " << sitesCsv << "\n";
        return 1;
    }
    fs::create_directories(outDir);
    std::ofstream summary(fs::path(outDir) / "summary.csv");
    summary << "name,lat,lon,pv_net_kwh,wind_net_kwh,curtailed_kwh,autarky_pct,lcoe_eur_kwh,npv_eur\n";

    std::string line;
    bool first = true;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (first) {
            first = false;
            if (line.find("lat") != std::string::npos) continue; // header
        }
        std::stringstream ss(line);
        std::string tok;
        std::vector<std::string> cols;
        while (std::getline(ss, tok, ',')) cols.push_back(tok);
        if (cols.size() < 3) continue;

        const std::string name = cols[0].empty() ? "site" : cols[0];
        const double lat = std::atof(cols[1].c_str());
        const double lon = std::atof(cols[2].c_str());
        const double pvKwp = (cols.size() > 3) ? std::atof(cols[3].c_str()) : 100.0;
        const double windKw = (cols.size() > 4) ? std::atof(cols[4].c_str()) : 0.0;
        const double bessKwh = (cols.size() > 5) ? std::atof(cols[5].c_str()) : 0.0;
        const double gridKw = (cols.size() > 6) ? std::atof(cols[6].c_str()) : 0.0;

        earth::vws::VwsSeries series;
        if (offlineSynthetic) {
            series = earth::vws::buildSyntheticSeries(lat, lon, 100.0, 30);
        } else {
            earth::vws::VwsRequest req;
            req.latDeg = lat;
            req.lonDeg = lon;
            if (!earth::vws::queryVirtualWeatherStation(req, series)) continue;
        }

        earth::energy::HybridSystemConfig cfg;
        cfg.pvConfig.mc_samples = 1;
        if (pvKwp > 0.0) {
            cfg.pvConfig.planes.push_back(
                pv::PlaneConfig{"PV", 30.0, lat >= 0 ? 180.0 : 0.0, pvKwp});
        }
        if (windKw > 0.0) {
            cfg.wind.enabled = true;
            cfg.wind.ratedKw = windKw;
        }
        cfg.gridConnectionKw = gridKw;
        cfg.pvConfig.economics.enabled = true;
        cfg.pvConfig.economics.battery.capacity_kwh = bessKwh;

        const auto res = earth::energy::runHybridAnalysis(series, cfg);
        earth::energy::writeHybridJson(
            (fs::path(outDir) / (name + ".json")).string(), res);
        summary << name << "," << lat << "," << lon << "," << res.pvNetKwh
                << "," << res.windNetKwh << "," << res.curtailedKwh << ","
                << res.autarkyPct << "," << res.lcoeEurPerKwh << ","
                << res.npvEur << "\n";
    }
    return 0;
}

int cmdExport(int argc, char *argv[]) {
    earth::export_site::SiteExportRequest req;
    std::string varsCsv = "solar,temp,wind,pressure,humidity,precip,clouds";
    bool anyFmtFlag = false;

    for (int i = 2; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--lat" && i + 1 < argc) req.latDeg = std::atof(argv[++i]);
        else if (a == "--lon" && i + 1 < argc) req.lonDeg = std::atof(argv[++i]);
        else if (a == "--elev" && i + 1 < argc) req.elevM = std::atof(argv[++i]);
        else if (a == "--start" && i + 1 < argc) req.startDate = argv[++i];
        else if (a == "--end" && i + 1 < argc) req.endDate = argv[++i];
        else if (a == "--step" && i + 1 < argc) req.stepSec = std::atoll(argv[++i]);
        else if (a == "--tz" && i + 1 < argc) req.timezone = argv[++i];
        else if (a == "--out-dir" && i + 1 < argc) req.outDir = argv[++i];
        else if (a == "--vars" && i + 1 < argc) varsCsv = argv[++i];
        else if (a == "--no-sensors") req.useGroundSensors = false;
        else if (a == "--csv") {
            if (!anyFmtFlag) { req.exportCsv = req.exportXlsx = req.exportPdf = false; anyFmtFlag = true; }
            req.exportCsv = true;
        } else if (a == "--xlsx") {
            if (!anyFmtFlag) { req.exportCsv = req.exportXlsx = req.exportPdf = false; anyFmtFlag = true; }
            req.exportXlsx = true;
        } else if (a == "--pdf") {
            if (!anyFmtFlag) { req.exportCsv = req.exportXlsx = req.exportPdf = false; anyFmtFlag = true; }
            req.exportPdf = true;
        }
    }

    if (req.startDate.empty() || req.endDate.empty() ||
        !earth::export_site::parseUtcDateYmd(req.startDate.c_str(), false, req.startUtc) ||
        !earth::export_site::parseUtcDateYmd(req.endDate.c_str(), true, req.endUtc) ||
        req.endUtc <= req.startUtc) {
        std::cerr << "Invalid or missing --start / --end (YYYY-MM-DD)\n";
        return 1;
    }

    req.includeSolar = req.includeTemp = req.includeWind = req.includePressure =
        req.includeHumidity = req.includePrecip = req.includeClouds = false;
    std::stringstream vss(varsCsv);
    std::string tok;
    while (std::getline(vss, tok, ',')) {
        if (tok == "solar") req.includeSolar = true;
        else if (tok == "temp") req.includeTemp = true;
        else if (tok == "wind") req.includeWind = true;
        else if (tok == "pressure") req.includePressure = true;
        else if (tok == "humidity") req.includeHumidity = true;
        else if (tok == "precip") req.includePrecip = true;
        else if (tok == "clouds") req.includeClouds = true;
        else if (tok == "all") {
            req.includeSolar = req.includeTemp = req.includeWind = req.includePressure =
                req.includeHumidity = req.includePrecip = req.includeClouds = true;
        }
    }

    auto stationPool = req.useGroundSensors ? createDefaultStationPool() : nullptr;
    if (stationPool) {
        if (!stationPool->loadSnapshot(".cache/data/station_pool.bin", 1800)) {
            stationPool->loadSnapshot(".cache/data/station_pool.bin", 0);
        }
    }
    auto elevation = std::make_shared<ElevationService>(".cache/tiles");
    auto chelsa = std::make_shared<ChelsaBaseline>(".cache/baselines/cog");
    auto wind = std::make_shared<WindBaseline>(".cache/baselines/cog");
    auto cloud = std::make_shared<CloudBaseline>(".cache/baselines/cog");
    auto pressure = std::make_shared<PressureBaseline>();
    auto humidity = std::make_shared<HumidityBaseline>(".cache/baselines/cog", chelsa);
    auto precip = std::make_shared<PrecipBaseline>(".cache/baselines/cog");
    auto dynamical = std::make_shared<DynamicalBaseline>(".cache/data/dynamical");

    earth::export_site::SiteExportServices services;
    services.stationPool = stationPool.get();
    services.elevation = elevation;
    services.chelsa = chelsa;
    services.wind = wind;
    services.pressure = pressure;
    services.humidity = humidity;
    services.precip = precip;
    services.cloud = cloud;
    services.dynamical = dynamical;

    earth::export_site::SiteExportResult res;
    if (!earth::export_site::runUnifiedSiteExport(req, services, res)) {
        std::cerr << "Export failed: " << res.statusMessage << "\n";
        return 1;
    }
    std::cout << res.statusMessage << "\n";
    return 0;
}

} // namespace

void loadDotEnvFile(const std::string &path) {
    std::ifstream in(path);
    if (!in) return;
    std::string line;
    while (std::getline(in, line)) {
        const size_t first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos || line[first] == '#') continue;
        const size_t eq = line.find('=', first);
        if (eq == std::string::npos || eq == first) continue;
        std::string key = line.substr(first, eq - first);
        while (!key.empty() && (key.back() == ' ' || key.back() == '\t')) {
            key.pop_back();
        }
        std::string val = line.substr(eq + 1);
        const size_t v0 = val.find_first_not_of(" \t");
        if (v0 == std::string::npos) continue;
        val = val.substr(v0);
        while (!val.empty() &&
               (val.back() == ' ' || val.back() == '\t' || val.back() == '\r')) {
            val.pop_back();
        }
        if (val.size() >= 2 &&
            ((val.front() == '"' && val.back() == '"') ||
             (val.front() == '\'' && val.back() == '\''))) {
            val = val.substr(1, val.size() - 2);
        }
        if (!key.empty() && !val.empty()) {
            setenv(key.c_str(), val.c_str(), 0);
        }
    }
}

int main(int argc, char *argv[]) {
    loadDotEnvFile(".env");
    http_utils::HttpRuntime httpRuntime;
    if (argc < 2) {
        printUsage();
        return 1;
    }
    const std::string cmd = argv[1];
    if (cmd == "vws") return cmdVws(argc, argv);
    if (cmd == "hybrid") return cmdHybrid(argc, argv);
    if (cmd == "batch") return cmdBatch(argc, argv);
    if (cmd == "export") return cmdExport(argc, argv);
    if (cmd == "check-deps") return cmdCheckDeps();
    printUsage();
    return 1;
}
