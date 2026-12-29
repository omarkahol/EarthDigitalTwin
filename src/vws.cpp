#include "vws.hpp"

#include "elevation.hpp"
#include "solar_baseline.hpp"
#include "solar_mcp.hpp"
#include "wind_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <sstream>

namespace fs = std::filesystem;

namespace earth::vws {

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kRadToDeg = 180.0 / kPi;

double barometricPressureHpa(double elevM) {
    const double h = std::clamp(elevM, -500.0, 9000.0);
    return 1013.25 * std::pow(1.0 - 2.25577e-5 * h, 5.25588);
}

std::string jsonEscape(const std::string &s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (char c : s) {
        switch (c) {
        case '"': out += "\\\""; break;
        case '\\': out += "\\\\"; break;
        case '\n': out += "\\n"; break;
        case '\r': out += "\\r"; break;
        case '\t': out += "\\t"; break;
        default: out += c; break;
        }
    }
    return out;
}

} // namespace

VwsSeries buildFromSiteData(const pv::SiteData &site,
                            const std::string &groundSummary) {
    VwsSeries out;
    out.latDeg = site.meta.lat_deg;
    out.lonDeg = site.meta.lon_deg;
    out.elevM = site.meta.elev_m;
    out.svf = site.meta.svf;
    out.horizonDeg36 = site.meta.horizon_deg_36;
    out.stepHours = site.step_hours;

    out.provenance.archiveSource = site.meta.mcp.archive_source;
    out.provenance.archiveStartYear = site.meta.mcp.archive_start_year;
    out.provenance.archiveEndYear = site.meta.mcp.archive_end_year;
    out.provenance.missingGhiHours = site.meta.mcp.missing_ghi_hours;
    if (!groundSummary.empty()) {
        out.provenance.groundStationSummary = groundSummary;
    } else if (site.meta.use_ground_sensors) {
        out.provenance.groundStationSummary = site.meta.mcp.mode;
    }

    const double pHpa = barometricPressureHpa(site.meta.elev_m);
    out.steps.reserve(site.steps.size());
    for (const auto &st : site.steps) {
        VwsTimestep vt;
        vt.timestampUtc = st.timestamp_utc;
        vt.timestampSec = st.timestamp_sec;
        vt.ghiWm2 = st.ghi_wm2;
        vt.dniWm2 = st.dni_wm2;
        vt.dhiWm2 = st.dhi_wm2;
        vt.ghiClearskyWm2 = st.ghi_clearsky_wm2;
        vt.kc = st.clearness_kt;
        vt.ghiStdWm2 = st.solar_poa_std_wm2;
        vt.tempC = st.temp_c;
        vt.tempStdC = st.temp_std_c;
        vt.wind10mMs = st.wind_10m_ms;
        vt.wind100mMs =
            WindBaseline::shear10mTo100m(st.wind_10m_ms, site.meta.elev_m);
        vt.windDirDeg = 0.0;
        vt.windStdMs = std::max(0.3, 0.15 * vt.wind10mMs);
        vt.humidityPct = 60.0;
        vt.pressureHpa = pHpa;
        vt.precipMmH = 0.0;
        vt.albedo = st.albedo;
        vt.beamVis = st.beam_vis;
        out.steps.push_back(std::move(vt));
    }
    return out;
}

pv::SiteData toSiteData(const VwsSeries &series) {
    pv::SiteData site;
    site.meta.lat_deg = series.latDeg;
    site.meta.lon_deg = series.lonDeg;
    site.meta.elev_m = series.elevM;
    site.meta.svf = series.svf;
    site.meta.horizon_deg_36 = series.horizonDeg36;
    site.meta.mcp.archive_source = series.provenance.archiveSource;
    site.meta.mcp.archive_start_year = series.provenance.archiveStartYear;
    site.meta.mcp.archive_end_year = series.provenance.archiveEndYear;
    site.meta.mcp.missing_ghi_hours = series.provenance.missingGhiHours;
    site.step_hours = series.stepHours;
    site.steps.reserve(series.steps.size());

    for (const auto &vt : series.steps) {
        pv::SiteTimestep st;
        st.timestamp_utc = vt.timestampUtc;
        st.timestamp_sec = vt.timestampSec;
        st.ghi_wm2 = vt.ghiWm2;
        st.dni_wm2 = vt.dniWm2;
        st.dhi_wm2 = vt.dhiWm2;
        st.ghi_clearsky_wm2 = vt.ghiClearskyWm2;
        st.clearness_kt = vt.kc;
        st.solar_poa_std_wm2 = vt.ghiStdWm2;
        st.kt_std = (vt.ghiClearskyWm2 > 20.0)
                        ? std::clamp(vt.ghiStdWm2 / vt.ghiClearskyWm2, 0.02, 0.35)
                        : 0.08;
        const SolarAngles sa =
            computeSolarAngles(series.latDeg, series.lonDeg, vt.timestampSec);
        st.solar_elev_deg = sa.elevRad * kRadToDeg;
        st.solar_az_deg = sa.azRad * kRadToDeg;
        st.beam_vis = vt.beamVis;
        st.albedo = vt.albedo;
        st.wind_10m_ms = vt.wind10mMs;
        st.temp_c = vt.tempC;
        st.temp_std_c = vt.tempStdC;
        site.steps.push_back(std::move(st));
    }
    return site;
}

VwsSeries buildSyntheticSeries(double latDeg, double lonDeg, double elevM,
                               int numDays) {
    VwsSeries out;
    out.latDeg = latDeg;
    out.lonDeg = lonDeg;
    out.elevM = elevM;
    out.svf = 1.0;
    out.stepHours = 1.0;
    out.provenance.archiveSource = "Synthetic Clear-Sky + Diurnal Wind (Offline)";
    out.provenance.archiveStartYear = 2023;
    out.provenance.archiveEndYear = 2023;
    out.provenance.groundStationSummary = "synthetic_offline";

    const int days = std::max(1, numDays);
    const int64_t t0 = 1686787200; // 2023-06-15T00:00:00Z
    const double pHpa = barometricPressureHpa(elevM);
    out.steps.reserve(static_cast<size_t>(days) * 24ULL);

    for (int h = 0; h < days * 24; ++h) {
        const int64_t ts = t0 + static_cast<int64_t>(h) * 3600;
        std::time_t tt = static_cast<std::time_t>(ts);
        std::tm utc{};
#if defined(_WIN32)
        gmtime_s(&utc, &tt);
#else
        gmtime_r(&tt, &utc);
#endif
        char tsBuf[32];
        std::snprintf(tsBuf, sizeof(tsBuf), "%04d-%02d-%02dT%02d:00:00Z",
                      utc.tm_year + 1900, utc.tm_mon + 1, utc.tm_mday,
                      utc.tm_hour);

        const SolarAngles sa = computeSolarAngles(latDeg, lonDeg, ts);
        const ClearSkyResult cs = evaluateClearSky(latDeg, lonDeg, elevM, ts);
        const double lstHr = std::fmod(utc.tm_hour + lonDeg / 15.0 + 24.0, 24.0);
        const double diurnal = std::cos(2.0 * kPi * (lstHr - 14.5) / 24.0);

        VwsTimestep vt;
        vt.timestampUtc = tsBuf;
        vt.timestampSec = ts;
        vt.ghiWm2 = cs.ghi * 0.90;
        const double sinE = std::sin(sa.elevRad);
        vt.dniWm2 =
            (sinE > 0.05) ? (cs.direct * 0.88 / sinE) : 0.0;
        vt.dhiWm2 = cs.diffuse * 0.95;
        vt.ghiClearskyWm2 = cs.ghi;
        vt.kc = (cs.ghi > 20.0) ? (vt.ghiWm2 / cs.ghi) : 0.0;
        vt.ghiStdWm2 = (vt.ghiWm2 > 10.0) ? (0.06 * vt.ghiWm2) : 0.0;
        vt.tempC = 18.0 - 6.5 * (elevM * 1e-3) + 5.5 * diurnal;
        vt.tempStdC = 0.8;
        // Slightly stronger winds at night/evening to model realistic diurnal complementarity
        vt.wind10mMs = std::max(0.5, 4.5 - 1.5 * diurnal);
        vt.wind100mMs = WindBaseline::shear10mTo100m(vt.wind10mMs, elevM);
        vt.windStdMs = 0.6;
        vt.pressureHpa = pHpa;
        vt.albedo = 0.20;
        vt.beamVis = (sa.elevRad > 0.0) ? 1.0 : 0.0;
        out.steps.push_back(std::move(vt));
    }
    return out;
}

bool queryVirtualWeatherStation(const VwsRequest &req, VwsSeries &out,
                                std::string *err) {
    ElevationService elev(req.cacheDir + "/elevation");
    const double elevM = std::isfinite(req.elevM)
                             ? req.elevM
                             : elev.sampleDetailed(req.latDeg, req.lonDeg);
    const HorizonProfile hp =
        computeHorizonProfile(req.latDeg, req.lonDeg, elev);

    std::vector<pv::Era5HourlyStep> era5;
    if (!pv::fetchEra5HourlyArchive(req.latDeg, req.lonDeg, req.era5Years,
                                    req.endYearHint, req.cacheDir, era5, err)) {
        return false;
    }

    pv::SiteData ground;
    ground.meta.lat_deg = req.latDeg;
    ground.meta.lon_deg = req.lonDeg;
    ground.meta.elev_m = elevM;
    ground.meta.svf = hp.svf;
    for (int i = 0; i < 36; ++i) {
        ground.meta.horizon_deg_36[static_cast<size_t>(i)] =
            hp.horizonElevRad[static_cast<size_t>(i)] * kRadToDeg;
    }
    ground.meta.use_ground_sensors = req.useGroundSensors;

    pv::SiteData site;
    pv::McpDiagnostics diag;
    if (!pv::applyEra5Mcp(ground, era5, hp, 0, req.era5Years, site, diag)) {
        if (err) *err = "Failed to build VWS time series from reanalysis.";
        return false;
    }

    out = buildFromSiteData(site, req.useGroundSensors ? "ground_requested" : "reanalysis_only");
    return !out.steps.empty();
}

bool writeVwsCsv(const std::string &path, const VwsSeries &series,
                 std::string *err) {
    std::error_code ec;
    const fs::path p(path);
    if (p.has_parent_path()) {
        fs::create_directories(p.parent_path(), ec);
    }
    std::ofstream os(path);
    if (!os) {
        if (err) *err = "Cannot open output CSV path: " + path;
        return false;
    }
    os << "# earth Virtual Weather Station (VWS)\n";
    os << "# site: lat=" << std::fixed << std::setprecision(5) << series.latDeg
       << ", lon=" << series.lonDeg << ", elev_m=" << std::setprecision(1)
       << series.elevM << ", svf=" << std::setprecision(3) << series.svf << "\n";
    os << "# provenance: archive=" << series.provenance.archiveSource
       << " (" << series.provenance.archiveStartYear << "-"
       << series.provenance.archiveEndYear << "), dem="
       << series.provenance.demSource << ", climatology="
       << series.provenance.climatologySource << "\n";
    for (const auto &attr : series.provenance.attributions) {
        os << "# attribution: " << attr << "\n";
    }
    os << "timestamp_utc,ghi_wm2,dni_wm2,dhi_wm2,ghi_clearsky_wm2,kc,"
          "ghi_std_wm2,temp_c,temp_std_c,wind_10m_ms,wind_100m_ms,wind_std_ms,"
          "pressure_hpa,albedo,beam_vis\n";
    os << std::setprecision(3);
    for (const auto &s : series.steps) {
        os << s.timestampUtc << "," << s.ghiWm2 << "," << s.dniWm2 << ","
           << s.dhiWm2 << "," << s.ghiClearskyWm2 << "," << s.kc << ","
           << s.ghiStdWm2 << "," << s.tempC << "," << s.tempStdC << ","
           << s.wind10mMs << "," << s.wind100mMs << "," << s.windStdMs << ","
           << s.pressureHpa << "," << s.albedo << "," << s.beamVis << "\n";
    }
    return static_cast<bool>(os);
}

bool writeVwsJson(const std::string &path, const VwsSeries &series,
                  std::string *err) {
    std::error_code ec;
    const fs::path p(path);
    if (p.has_parent_path()) {
        fs::create_directories(p.parent_path(), ec);
    }
    std::ofstream os(path);
    if (!os) {
        if (err) *err = "Cannot open output JSON path: " + path;
        return false;
    }
    os << "{\n";
    os << "  \"schema_version\": 2,\n";
    os << "  \"site\": {\n";
    os << "    \"lat_deg\": " << series.latDeg << ",\n";
    os << "    \"lon_deg\": " << series.lonDeg << ",\n";
    os << "    \"elev_m\": " << series.elevM << ",\n";
    os << "    \"svf\": " << series.svf << ",\n";
    os << "    \"step_hours\": " << series.stepHours << "\n";
    os << "  },\n";
    os << "  \"provenance\": {\n";
    os << "    \"archive_source\": \"" << jsonEscape(series.provenance.archiveSource) << "\",\n";
    os << "    \"archive_start_year\": " << series.provenance.archiveStartYear << ",\n";
    os << "    \"archive_end_year\": " << series.provenance.archiveEndYear << ",\n";
    os << "    \"missing_ghi_hours\": " << series.provenance.missingGhiHours << ",\n";
    os << "    \"dem_source\": \"" << jsonEscape(series.provenance.demSource) << "\",\n";
    os << "    \"climatology_source\": \"" << jsonEscape(series.provenance.climatologySource) << "\",\n";
    os << "    \"attributions\": [";
    for (size_t i = 0; i < series.provenance.attributions.size(); ++i) {
        if (i > 0) os << ", ";
        os << "\"" << jsonEscape(series.provenance.attributions[i]) << "\"";
    }
    os << "]\n  },\n";
    os << "  \"steps\": [\n";
    for (size_t i = 0; i < series.steps.size(); ++i) {
        const auto &s = series.steps[i];
        os << "    {\"t\":\"" << jsonEscape(s.timestampUtc) << "\","
           << "\"ghi\":" << s.ghiWm2 << ","
           << "\"dni\":" << s.dniWm2 << ","
           << "\"dhi\":" << s.dhiWm2 << ","
           << "\"ghi_cs\":" << s.ghiClearskyWm2 << ","
           << "\"kc\":" << s.kc << ","
           << "\"temp_c\":" << s.tempC << ","
           << "\"wind_10m\":" << s.wind10mMs << ","
           << "\"wind_100m\":" << s.wind100mMs << ","
           << "\"pressure_hpa\":" << s.pressureHpa << "}";
        if (i + 1 < series.steps.size()) os << ",";
        os << "\n";
    }
    os << "  ]\n}\n";
    return static_cast<bool>(os);
}

} // namespace earth::vws
