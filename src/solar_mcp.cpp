#include "solar_mcp.hpp"

#include "http_utils.hpp"
#include "mini_json.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <map>
#include <numbers>
#include <unordered_map>

namespace pv {

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kRadToDeg = 180.0 / kPi;

int64_t parseIsoUtcSec(const std::string& iso) {
    int y = 0, m = 0, d = 0, H = 0, M = 0;
    if (std::sscanf(iso.c_str(), "%d-%d-%dT%d:%d", &y, &m, &d, &H, &M) < 5) {
        return 0;
    }
    std::tm tm{};
    tm.tm_year = y - 1900;
    tm.tm_mon = m - 1;
    tm.tm_mday = d;
    tm.tm_hour = H;
    tm.tm_min = M;
    tm.tm_sec = 0;
#if defined(_WIN32)
    return static_cast<int64_t>(_mkgmtime(&tm));
#else
    return static_cast<int64_t>(timegm(&tm));
#endif
}

int monthFromSec(int64_t ts) {
    std::time_t t = static_cast<std::time_t>(ts);
    std::tm tm{};
#if defined(_WIN32)
    gmtime_s(&tm, &t);
#else
    gmtime_r(&t, &tm);
#endif
    return std::clamp(tm.tm_mon, 0, 11);
}

std::string dateFromSec(int64_t ts) {
    std::time_t t = static_cast<std::time_t>(ts);
    std::tm tm{};
#if defined(_WIN32)
    gmtime_s(&tm, &t);
#else
    gmtime_r(&t, &tm);
#endif
    char buf[16];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02d", tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday);
    return std::string(buf);
}

double computeR2(const std::vector<double>& x, const std::vector<double>& y) {
    if (x.size() < 3 || x.size() != y.size()) return 0.0;
    double mx = 0.0, my = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        mx += x[i];
        my += y[i];
    }
    mx /= static_cast<double>(x.size());
    my /= static_cast<double>(y.size());
    double num = 0.0, dx2 = 0.0, dy2 = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        const double dx = x[i] - mx;
        const double dy = y[i] - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    const double den = std::sqrt(dx2 * dy2);
    if (den <= 1e-12) return 0.0;
    const double r = num / den;
    return std::clamp(r * r, 0.0, 1.0);
}

} // namespace

bool fetchEra5HourlyArchive(double lat_deg,
                            double lon_deg,
                            int num_years,
                            int end_year_hint,
                            const std::string& cache_dir,
                            std::vector<Era5HourlyStep>& out,
                            std::string* err) {
    out.clear();
    const int n_yrs = std::clamp(num_years, 1, 30);
    const std::string base_dir = cache_dir.empty() ? ".cache/data" : cache_dir;
    std::filesystem::create_directories(base_dir + "/era5_hist");

    std::string body;
    bool ok = false;
    for (int back = 0; back <= 3; ++back) {
        const int end_y = end_year_hint - back;
        const int start_y = end_y - n_yrs + 1;
        char url[512];
        std::snprintf(
            url, sizeof(url),
            "https://archive-api.open-meteo.com/v1/archive?"
            "latitude=%.4f&longitude=%.4f&start_date=%04d-01-01&end_date=%04d-12-31"
            "&hourly=temperature_2m,shortwave_radiation,direct_normal_irradiance,diffuse_radiation"
            "&timezone=UTC",
            lat_deg, lon_deg, start_y, end_y);

        char cpath[512];
        std::snprintf(
            cpath, sizeof(cpath),
            "%s/era5_hist/era5_%.3f_%.3f_%04d_%04d.json",
            base_dir.c_str(), lat_deg, lon_deg, start_y, end_y);

        if (http_utils::httpGetCached(url, cpath, 30 * 86400, body, 45L) && !body.empty()) {
            // Check for API error JSON
            if (body.find("\"hourly\"") != std::string::npos) {
                ok = true;
                break;
            }
        }
    }

    if (!ok) {
        if (err) *err = "Failed to fetch ERA5 hourly archive from Open-Meteo.";
        return false;
    }

    mini_json::JsonValue root;
    if (!mini_json::parseJson(body, root)) {
        if (err) *err = "Failed to parse ERA5 JSON response.";
        return false;
    }

    const auto* hourly = root.field("hourly");
    if (!hourly) {
        if (err) *err = "ERA5 JSON missing 'hourly' object.";
        return false;
    }

    const auto* times_arr = hourly->field("time") ? hourly->field("time")->asArray() : nullptr;
    const auto* t2m_arr = hourly->field("temperature_2m") ? hourly->field("temperature_2m")->asArray() : nullptr;
    const auto* ghi_arr = hourly->field("shortwave_radiation") ? hourly->field("shortwave_radiation")->asArray() : nullptr;
    const auto* dni_arr = hourly->field("direct_normal_irradiance") ? hourly->field("direct_normal_irradiance")->asArray() : nullptr;
    const auto* dhi_arr = hourly->field("diffuse_radiation") ? hourly->field("diffuse_radiation")->asArray() : nullptr;

    if (!times_arr || !ghi_arr || times_arr->empty()) {
        if (err) *err = "ERA5 JSON missing hourly time/radiation arrays.";
        return false;
    }

    const size_t N = times_arr->size();
    out.reserve(N);
    std::vector<bool> temp_valid(N, false);
    for (size_t i = 0; i < N; ++i) {
        Era5HourlyStep st;
        const std::string& ts = (*times_arr)[i].asString();
        st.timestamp_utc = (ts.size() == 16) ? (ts + ":00Z") : ts;
        st.timestamp_sec = parseIsoUtcSec(ts);
        st.ghi_wm2 = (i < ghi_arr->size() && !(*ghi_arr)[i].isNull()) ? (*ghi_arr)[i].asDouble(0.0) : 0.0;
        st.dni_wm2 = (dni_arr && i < dni_arr->size() && !(*dni_arr)[i].isNull()) ? (*dni_arr)[i].asDouble(0.0) : 0.0;
        st.dhi_wm2 = (dhi_arr && i < dhi_arr->size() && !(*dhi_arr)[i].isNull()) ? (*dhi_arr)[i].asDouble(0.0) : 0.0;
        if (t2m_arr && i < t2m_arr->size() && !(*t2m_arr)[i].isNull()) {
            st.temp_c = (*t2m_arr)[i].asDouble(15.0);
            temp_valid[i] = std::isfinite(st.temp_c);
        }
        out.push_back(std::move(st));
    }
    // Interpolate missing temperature_2m hours from nearest valid neighbors
    int last_valid = -1;
    for (size_t i = 0; i < N; ++i) {
        if (temp_valid[i]) {
            if (last_valid < 0) {
                for (size_t k = 0; k < i; ++k) out[k].temp_c = out[i].temp_c;
            } else if (static_cast<size_t>(last_valid) + 1 < i) {
                const double t0 = out[last_valid].temp_c;
                const double t1 = out[i].temp_c;
                const double span = static_cast<double>(i - static_cast<size_t>(last_valid));
                for (size_t k = static_cast<size_t>(last_valid) + 1; k < i; ++k) {
                    const double f = static_cast<double>(k - static_cast<size_t>(last_valid)) / span;
                    out[k].temp_c = t0 + f * (t1 - t0);
                }
            }
            last_valid = static_cast<int>(i);
        }
    }
    if (last_valid >= 0) {
        for (size_t k = static_cast<size_t>(last_valid) + 1; k < N; ++k) {
            out[k].temp_c = out[last_valid].temp_c;
        }
    } else {
        for (auto& st : out) st.temp_c = 15.0;
    }
    return !out.empty();
}

bool applyEra5Mcp(const SiteData& ground_site,
                  const std::vector<Era5HourlyStep>& era5,
                  const HorizonProfile& horizon,
                  int ground_years,
                  int era5_years,
                  SiteData& out_site,
                  McpDiagnostics& out_diag) {
    if (era5.empty()) return false;

    out_site = SiteData{};
    out_site.meta = ground_site.meta;
    out_site.step_hours = 1.0;

    out_diag = McpDiagnostics{};
    out_diag.applied = true;
    out_diag.ground_years = ground_years;
    out_diag.era5_years = era5_years;
    out_diag.monthly_ghi_scale.fill(1.0);
    out_diag.monthly_temp_offset_c.fill(0.0);

    const bool has_ground = (ground_years > 0 && !ground_site.steps.empty());
    double mean_solar_stn = 0.0, mean_solar_near = 0.0, mean_solar_std_ratio = 0.08;
    double mean_temp_stn = 0.0, mean_temp_near = 0.0, mean_temp_std = 1.2;

    if (has_ground) {
        int s_cnt = 0, t_cnt = 0, r_cnt = 0;
        double std_ratio_sum = 0.0, t_std_sum = 0.0;
        for (const auto& gs : ground_site.steps) {
            if (gs.solar_n_stations > 0) {
                mean_solar_stn += gs.solar_n_stations;
                mean_solar_near += gs.solar_nearest_km;
                ++s_cnt;
            }
            if (gs.temp_n_stations > 0) {
                mean_temp_stn += gs.temp_n_stations;
                mean_temp_near += gs.temp_nearest_km;
                t_std_sum += gs.temp_std_c;
                ++t_cnt;
            }
            if (gs.ghi_wm2 > 50.0 && gs.solar_poa_std_wm2 > 0.0) {
                std_ratio_sum += gs.solar_poa_std_wm2 / gs.ghi_wm2;
                ++r_cnt;
            }
        }
        if (s_cnt > 0) {
            mean_solar_stn /= s_cnt;
            mean_solar_near /= s_cnt;
        }
        if (t_cnt > 0) {
            mean_temp_stn /= t_cnt;
            mean_temp_near /= t_cnt;
            mean_temp_std = t_std_sum / t_cnt;
        }
        if (r_cnt > 0) {
            mean_solar_std_ratio = std::clamp(std_ratio_sum / r_cnt, 0.02, 0.35);
        }

        // 1. Try exact timestamp overlap
        std::unordered_map<int64_t, size_t> era5_idx;
        era5_idx.reserve(era5.size());
        for (size_t i = 0; i < era5.size(); ++i) {
            era5_idx[era5[i].timestamp_sec] = i;
        }

        struct DailyPair {
            double g_ghi = 0.0, e_ghi = 0.0, g_t = 0.0, e_t = 0.0;
            int cnt = 0;
        };
        std::map<std::string, DailyPair> daily_pairs;
        std::array<double, 12> m_g_ghi{}, m_e_ghi{}, m_g_t{}, m_e_t{};
        std::array<int, 12> m_cnt{};

        for (const auto& gs : ground_site.steps) {
            auto it = era5_idx.find(gs.timestamp_sec);
            if (it == era5_idx.end()) continue;
            const auto& es = era5[it->second];
            const std::string d = dateFromSec(gs.timestamp_sec);
            auto& dp = daily_pairs[d];
            dp.g_ghi += gs.ghi_wm2;
            dp.e_ghi += es.ghi_wm2;
            dp.g_t += gs.temp_c;
            dp.e_t += es.temp_c;
            dp.cnt += 1;

            const int m = monthFromSec(gs.timestamp_sec);
            m_g_ghi[m] += gs.ghi_wm2;
            m_e_ghi[m] += es.ghi_wm2;
            m_g_t[m] += gs.temp_c;
            m_e_t[m] += es.temp_c;
            m_cnt[m] += 1;
        }

        if (daily_pairs.size() >= 60) {
            out_diag.exact_overlap = true;
            out_diag.overlap_days = static_cast<int>(daily_pairs.size());
            out_diag.mode = "mcp_calibrated";

            std::vector<double> vg_ghi, ve_ghi, vg_t, ve_t;
            double sum_g_ghi = 0.0, sum_e_ghi = 0.0, sum_g_t = 0.0, sum_e_t = 0.0, sq_err = 0.0;
            for (const auto& [d, dp] : daily_pairs) {
                if (dp.cnt <= 0) continue;
                const double gg = dp.g_ghi / dp.cnt;
                const double eg = dp.e_ghi / dp.cnt;
                const double gt = dp.g_t / dp.cnt;
                const double et = dp.e_t / dp.cnt;
                vg_ghi.push_back(gg);
                ve_ghi.push_back(eg);
                vg_t.push_back(gt);
                ve_t.push_back(et);
                sum_g_ghi += gg;
                sum_e_ghi += eg;
                sum_g_t += gt;
                sum_e_t += et;
                sq_err += (gg - eg) * (gg - eg);
            }
            out_diag.ghi_r2 = computeR2(ve_ghi, vg_ghi);
            out_diag.temp_r2 = computeR2(ve_t, vg_t);
            out_diag.ghi_bias_pct = (sum_e_ghi > 1.0) ? (100.0 * (sum_g_ghi - sum_e_ghi) / sum_e_ghi) : 0.0;
            out_diag.temp_bias_c = !vg_t.empty() ? ((sum_g_t - sum_e_t) / static_cast<double>(vg_t.size())) : 0.0;
            const double mean_e = !ve_ghi.empty() ? (sum_e_ghi / static_cast<double>(ve_ghi.size())) : 1.0;
            out_diag.ghi_rmse_pct = (mean_e > 1.0 && !vg_ghi.empty())
                                        ? (100.0 * std::sqrt(sq_err / static_cast<double>(vg_ghi.size())) / mean_e)
                                        : 0.0;

            for (int m = 0; m < 12; ++m) {
                if (m_cnt[m] >= 24 && m_e_ghi[m] > 100.0) {
                    out_diag.monthly_ghi_scale[m] = std::clamp(m_g_ghi[m] / m_e_ghi[m], 0.75, 1.30);
                }
                if (m_cnt[m] >= 24) {
                    out_diag.monthly_temp_offset_c[m] = std::clamp((m_g_t[m] - m_e_t[m]) / m_cnt[m], -8.0, 8.0);
                }
            }
        } else {
            // 2. Monthly climatological MCP fallback (non-overlapping dates)
            out_diag.exact_overlap = false;
            out_diag.overlap_days = static_cast<int>(ground_site.steps.size() / 24);
            out_diag.mode = "mcp_calibrated";

            std::array<double, 12> gm_ghi{}, gm_t{}, em_ghi{}, em_t{};
            std::array<int, 12> gm_cnt{}, em_cnt{};
            for (const auto& gs : ground_site.steps) {
                const int m = monthFromSec(gs.timestamp_sec);
                gm_ghi[m] += gs.ghi_wm2;
                gm_t[m] += gs.temp_c;
                gm_cnt[m] += 1;
            }
            for (const auto& es : era5) {
                const int m = monthFromSec(es.timestamp_sec);
                em_ghi[m] += es.ghi_wm2;
                em_t[m] += es.temp_c;
                em_cnt[m] += 1;
            }
            std::vector<double> vg_ghi, ve_ghi, vg_t, ve_t;
            double sum_g_ghi = 0.0, sum_e_ghi = 0.0, sum_g_t = 0.0, sum_e_t = 0.0;
            int active_m = 0;
            for (int m = 0; m < 12; ++m) {
                if (gm_cnt[m] > 0 && em_cnt[m] > 0) {
                    const double gg = gm_ghi[m] / gm_cnt[m];
                    const double eg = em_ghi[m] / em_cnt[m];
                    const double gt = gm_t[m] / gm_cnt[m];
                    const double et = em_t[m] / em_cnt[m];
                    if (eg > 5.0) {
                        out_diag.monthly_ghi_scale[m] = std::clamp(gg / eg, 0.75, 1.30);
                    }
                    out_diag.monthly_temp_offset_c[m] = std::clamp(gt - et, -8.0, 8.0);
                    vg_ghi.push_back(gg);
                    ve_ghi.push_back(eg);
                    vg_t.push_back(gt);
                    ve_t.push_back(et);
                    sum_g_ghi += gg;
                    sum_e_ghi += eg;
                    sum_g_t += gt;
                    sum_e_t += et;
                    ++active_m;
                }
            }
            out_diag.ghi_r2 = computeR2(ve_ghi, vg_ghi);
            out_diag.temp_r2 = computeR2(ve_t, vg_t);
            out_diag.ghi_bias_pct = (sum_e_ghi > 1.0) ? (100.0 * (sum_g_ghi - sum_e_ghi) / sum_e_ghi) : 0.0;
            out_diag.temp_bias_c = active_m > 0 ? ((sum_g_t - sum_e_t) / active_m) : 0.0;
            double sq_err_m = 0.0;
            for (size_t i = 0; i < vg_ghi.size(); ++i) {
                const double d = vg_ghi[i] - ve_ghi[i];
                sq_err_m += d * d;
            }
            const double mean_em = !ve_ghi.empty() ? (sum_e_ghi / static_cast<double>(ve_ghi.size())) : 1.0;
            out_diag.ghi_rmse_pct = (mean_em > 1.0 && !vg_ghi.empty())
                                        ? (100.0 * std::sqrt(sq_err_m / static_cast<double>(vg_ghi.size())) / mean_em)
                                        : std::max(5.0, 15.0 * (1.0 - out_diag.ghi_r2));
        }
    } else {
        out_diag.mode = "era5_only";
        out_diag.ground_years = 0;
    }

    out_site.meta.mcp = out_diag;
    out_site.steps.reserve(era5.size());

    const double mcp_rel_unc =
        has_ground
            ? ((out_diag.ghi_rmse_pct > 0.0) ? (out_diag.ghi_rmse_pct / 100.0)
                                             : (0.12 * (1.0 - out_diag.ghi_r2)))
            : 0.08;
    const double eff_solar_std_ratio =
        std::clamp(std::hypot(mean_solar_std_ratio, mcp_rel_unc), 0.02, 0.40);

    const double lat = out_site.meta.lat_deg;
    const double lon = out_site.meta.lon_deg;
    for (const auto& es : era5) {
        const int m = monthFromSec(es.timestamp_sec);
        const double g_scale = out_diag.monthly_ghi_scale[m];
        const double t_off = out_diag.monthly_temp_offset_c[m];

        SiteTimestep st{};
        st.timestamp_utc = es.timestamp_utc;
        st.timestamp_sec = es.timestamp_sec;
        st.ghi_wm2 = std::max(0.0, es.ghi_wm2 * g_scale);
        st.temp_c = es.temp_c + t_off;

        // Open-Meteo ERA5 hourly radiation is hour-ending: evaluate solar geometry at midpoint (-1800s)
        const int64_t mid_sec = es.timestamp_sec - 1800;
        const SolarAngles eph = computeSolarAngles(lat, lon, mid_sec);
        st.solar_elev_deg = eph.elevRad * kRadToDeg;
        st.solar_az_deg = eph.azRad * kRadToDeg;
        if (st.solar_elev_deg > 0.0) {
            const double hor_el = horizon.horizonAngleAt(eph.azRad) * kRadToDeg;
            st.beam_vis = (st.solar_elev_deg >= hor_el) ? 1.0 : 0.0;
            const double sin_e = std::max(0.05, std::sin(eph.elevRad));
            std::time_t tt = static_cast<std::time_t>(mid_sec);
            std::tm utc{};
#if defined(_WIN32)
            gmtime_s(&utc, &tt);
#else
            gmtime_r(&tt, &utc);
#endif
            const int doy = std::clamp(utc.tm_yday + 1, 1, 366);
            const double ecc = 1.0 + 0.033 * std::cos(2.0 * kPi * doy / 365.0);
            const double toa_h = 1361.0 * ecc * sin_e;
            st.clearness_kt = (st.solar_elev_deg > 2.0 && toa_h > 20.0)
                                  ? std::clamp(st.ghi_wm2 / toa_h, 0.0, 1.20)
                                  : 0.0;
            // Re-separate calibrated GHI into DHI/DNI via Erbs (1982)
            if (st.solar_elev_deg > 2.0 && st.ghi_wm2 > 0.0) {
                const double kt = std::clamp(st.clearness_kt, 0.0, 1.0);
                double kd = 0.165;
                if (kt <= 0.22) {
                    kd = 1.0 - 0.09 * kt;
                } else if (kt <= 0.80) {
                    const double kt2 = kt * kt;
                    kd = 0.9511 - 0.1604 * kt + 4.388 * kt2 - 16.638 * kt2 * kt + 12.336 * kt2 * kt2;
                }
                kd = std::clamp(kd, 0.0, 1.0);
                st.dhi_wm2 = st.ghi_wm2 * kd;
                st.dni_wm2 = std::max(0.0, (st.ghi_wm2 - st.dhi_wm2) / sin_e);
            } else {
                st.dhi_wm2 = st.ghi_wm2;
                st.dni_wm2 = 0.0;
            }
        } else {
            st.beam_vis = 0.0;
            st.clearness_kt = 0.0;
            st.dhi_wm2 = 0.0;
            st.dni_wm2 = 0.0;
        }
        st.kt_std = std::clamp(eff_solar_std_ratio, 0.04, 0.35);
        st.solar_poa_std_wm2 = (st.ghi_wm2 > 0.0) ? (eff_solar_std_ratio * st.ghi_wm2) : 0.0;
        st.albedo = 0.20;
        st.solar_n_stations = static_cast<int>(std::round(mean_solar_stn));
        st.solar_nearest_km = mean_solar_near;
        st.temp_std_c = mean_temp_std;
        st.temp_n_stations = static_cast<int>(std::round(mean_temp_stn));
        st.temp_nearest_km = mean_temp_near;
        out_site.steps.push_back(std::move(st));
    }

    return !out_site.steps.empty();
}

} // namespace pv
