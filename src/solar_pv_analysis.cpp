#include "solar_pv_analysis.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <map>
#include <numbers>
#include <numeric>
#include <random>
#include <sstream>
#include <thread>

namespace pv {

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kDegToRad = kPi / 180.0;

std::string trim(const std::string& s) {
    size_t b = 0;
    while (b < s.size() && (s[b] == ' ' || s[b] == '\t' || s[b] == '\r' || s[b] == '\n')) {
        ++b;
    }
    size_t e = s.size();
    while (e > b && (s[e - 1] == ' ' || s[e - 1] == '\t' || s[e - 1] == '\r' || s[e - 1] == '\n')) {
        --e;
    }
    return s.substr(b, e - b);
}

std::vector<std::string> splitChar(const std::string& s, char delim) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, delim)) {
        out.push_back(item);
    }
    return out;
}

double parseDouble(const std::string& s, double def = 0.0) {
    try {
        size_t idx = 0;
        double v = std::stod(s, &idx);
        return idx > 0 ? v : def;
    } catch (...) {
        return def;
    }
}

int parseInt(const std::string& s, int def = 0) {
    try {
        size_t idx = 0;
        int v = std::stoi(s, &idx);
        return idx > 0 ? v : def;
    } catch (...) {
        return def;
    }
}

int64_t parseInt64(const std::string& s, int64_t def = 0) {
    try {
        size_t idx = 0;
        int64_t v = std::stoll(s, &idx);
        return idx > 0 ? v : def;
    } catch (...) {
        return def;
    }
}

std::string currentUtcIso8601() {
    auto now = std::chrono::system_clock::now();
    std::time_t t = std::chrono::system_clock::to_time_t(now);
    std::tm tm{};
#if defined(_WIN32)
    gmtime_s(&tm, &t);
#else
    gmtime_r(&t, &tm);
#endif
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", &tm);
    return std::string(buf);
}

std::string extractDate(const std::string& ts) {
    if (ts.size() >= 10) return ts.substr(0, 10);
    return ts;
}

std::string extractYearMonth(const std::string& ts) {
    if (ts.size() >= 7) return ts.substr(0, 7);
    return ts;
}

int extractMonth1To12(const std::string& ts) {
    if (ts.size() >= 7) {
        int m = parseInt(ts.substr(5, 2), 1);
        return std::clamp(m, 1, 12);
    }
    return 1;
}

int extractHour0To23(const std::string& ts) {
    if (ts.size() >= 13) {
        int h = parseInt(ts.substr(11, 2), 0);
        return std::clamp(h, 0, 23);
    }
    return 0;
}

// Compute cos(theta_i) for a tilted plane
double computeCosIncidence(double solar_elev_deg, double solar_az_deg, double tilt_deg, double plane_az_deg) {
    if (solar_elev_deg <= 0.0) return 0.0;
    const double elev = solar_elev_deg * kDegToRad;
    const double az_s = solar_az_deg * kDegToRad;
    const double tilt = tilt_deg * kDegToRad;
    const double az_p = plane_az_deg * kDegToRad;

    const double sin_e = std::sin(elev);
    const double cos_e = std::cos(elev);
    const double cos_t = std::cos(tilt);
    const double sin_t = std::sin(tilt);

    const double cos_i = sin_e * cos_t + cos_e * sin_t * std::cos(az_s - az_p);
    return std::max(0.0, cos_i);
}

// 36-sector DEM horizon shading with linear interpolation & +/-0.265 deg penumbra
double computeHorizonBeamVis(double solar_elev_deg, double solar_az_deg, const std::array<double, 36>& horizon_deg_36) {
    if (solar_elev_deg <= 0.0) return 0.0;
    double az = std::fmod(solar_az_deg, 360.0);
    if (az < 0.0) az += 360.0;
    const double pos = az / 10.0;
    const int s0 = static_cast<int>(std::floor(pos)) % 36;
    const int s1 = (s0 + 1) % 36;
    const double frac = pos - std::floor(pos);
    const double horDeg = horizon_deg_36[s0] * (1.0 - frac) + horizon_deg_36[s1] * frac;
    constexpr double kSunHalfDeg = 0.265;
    if (solar_elev_deg >= horDeg + kSunHalfDeg) return 1.0;
    if (solar_elev_deg <= horDeg - kSunHalfDeg) return 0.0;
    return (solar_elev_deg - (horDeg - kSunHalfDeg)) / (2.0 * kSunHalfDeg);
}

// Part-load inverter efficiency multiplier relative to nominal inverter_eff_pct
double inverterPartLoadScale(double load_ratio) {
    if (load_ratio <= 0.0) return 0.0;
    if (load_ratio >= 0.15) return 1.0;
    // Smooth roll-off below 15% load (tare/switching losses)
    return std::clamp(0.75 + 0.25 * (load_ratio / 0.15), 0.5, 1.0);
}

// Percentile on a sorted vector (p in [0, 100])
double percentileSorted(const std::vector<double>& sorted, double p) {
    if (sorted.empty()) return 0.0;
    if (sorted.size() == 1) return sorted[0];
    const double pos = (p / 100.0) * static_cast<double>(sorted.size() - 1);
    const size_t lo = static_cast<size_t>(std::floor(pos));
    const size_t hi = static_cast<size_t>(std::ceil(pos));
    const double frac = pos - static_cast<double>(lo);
    return sorted[lo] * (1.0 - frac) + sorted[hi] * frac;
}

struct PlaneSimStep {
    double poa_nominal_wm2 = 0.0;
    double poa_shaded_wm2 = 0.0;
    double poa_iam_wm2 = 0.0;
    double dc_kw = 0.0;
    double cell_temp_c = 25.0;
};

int dayOfYearFromSec(int64_t ts) {
    if (ts <= 0) return 182;
    std::time_t tt = static_cast<std::time_t>(ts);
    std::tm utc{};
#if defined(_WIN32)
    gmtime_s(&utc, &tt);
#else
    gmtime_r(&tt, &utc);
#endif
    return std::clamp(utc.tm_yday + 1, 1, 366);
}

PlaneSimStep simulatePlaneStep(
    double ghi_wm2,
    double dni_wm2,
    double dhi_wm2,
    double solar_elev_deg,
    double solar_az_deg,
    double albedo,
    double temp_c,
    double svf,
    const std::array<double, 36>& horizon_deg_36,
    const PlaneConfig& plane,
    double effective_noct_c,
    double temp_coeff_pct_per_c,
    double iam_b0,
    int day_of_year = 182,
    double wind_ms = 1.0) {
    PlaneSimStep out{};
    if (solar_elev_deg <= 0.0 || (ghi_wm2 <= 0.0 && dni_wm2 <= 0.0 && dhi_wm2 <= 0.0)) {
        out.cell_temp_c = temp_c;
        return out;
    }

    const double cos_i = computeCosIncidence(solar_elev_deg, solar_az_deg, plane.tilt_deg, plane.azimuth_deg);
    const double sin_e = std::max(0.0871557, std::sin(solar_elev_deg * kDegToRad));
    const double cos_t = std::cos(plane.tilt_deg * kDegToRad);
    const double sin_t = std::sin(plane.tilt_deg * kDegToRad);
    const double zenith_rad = std::max(0.0, (90.0 - solar_elev_deg) * kDegToRad);

    // Perez (1990) anisotropic diffuse transposition
    const double ecc = 1.0 + 0.033 * std::cos(2.0 * kPi * day_of_year / 365.0);
    const double i0 = 1361.0 * ecc;
    const double am = 1.0 / (sin_e + 0.50572 * std::pow(std::max(0.1, 96.07995 - (90.0 - solar_elev_deg)), -1.6364));
    const double delta = (dhi_wm2 * am) / i0;
    double f1 = 0.0, f2 = 0.0;
    if (dhi_wm2 > 1.0) {
        const double z3 = zenith_rad * zenith_rad * zenith_rad;
        const double eps = ((dhi_wm2 + dni_wm2) / dhi_wm2 + 1.041 * z3) / (1.0 + 1.041 * z3);
        struct PerezBin { double epsMax, f11, f12, f13, f21, f22, f23; };
        static constexpr PerezBin kPerez[8] = {
            {1.065, -0.008, 0.588, -0.062, -0.060, 0.072, -0.022},
            {1.230, 0.130, 0.683, -0.151, -0.019, 0.066, -0.029},
            {1.500, 0.330, 0.487, -0.221, 0.055, -0.064, -0.026},
            {1.950, 0.568, 0.187, -0.295, 0.109, -0.152, -0.014},
            {2.800, 0.873, -0.392, -0.362, 0.226, -0.462, 0.001},
            {4.500, 1.132, -1.237, -0.412, 0.288, -0.823, 0.056},
            {6.200, 1.060, -1.600, -0.359, 0.264, -1.127, 0.131},
            {1e9,   0.678, -0.327, -0.250, 0.156, -1.377, 0.251},
        };
        const PerezBin* bin = &kPerez[7];
        for (int b = 0; b < 8; ++b) {
            if (eps < kPerez[b].epsMax) { bin = &kPerez[b]; break; }
        }
        const double fade = std::clamp(sin_e / 0.0871557, 0.0, 1.0);
        f1 = std::max(0.0, bin->f11 + bin->f12 * delta + bin->f13 * zenith_rad) * fade * fade;
        f2 = (bin->f21 + bin->f22 * delta + bin->f23 * zenith_rad) * fade;
    }

    const double beam_unshaded = dni_wm2 * cos_i;
    const double circumsolar_unshaded = dhi_wm2 * f1 * (cos_i / sin_e);
    const double iso_poa = dhi_wm2 * (1.0 - f1) * 0.5 * (1.0 + cos_t) * svf;
    const double horiz_poa = std::max(0.0, dhi_wm2 * f2 * sin_t * svf);
    const double ground_poa_unshaded = ghi_wm2 * albedo * 0.5 * (1.0 - cos_t);

    out.poa_nominal_wm2 = std::max(0.0, beam_unshaded + circumsolar_unshaded + iso_poa + horiz_poa + ground_poa_unshaded);

    const double beam_vis = computeHorizonBeamVis(solar_elev_deg, solar_az_deg, horizon_deg_36);
    const double direct_and_circum_shaded = (beam_unshaded + circumsolar_unshaded) * beam_vis;
    const double ghi_eff = dni_wm2 * std::sin(solar_elev_deg * kDegToRad) * beam_vis + dhi_wm2 * svf;
    const double ground_poa_shaded = std::max(0.0, ghi_eff * albedo * 0.5 * (1.0 - cos_t));
    out.poa_shaded_wm2 = std::max(0.0, direct_and_circum_shaded + iso_poa + horiz_poa + ground_poa_shaded);

    // ASHRAE IAM on direct beam + circumsolar; Martin-Ruiz effective diffuse/ground IAM (0.955)
    double iam = 0.0;
    if (cos_i > 0.0) {
        iam = std::clamp(1.0 - iam_b0 * (1.0 / std::max(cos_i, 0.05) - 1.0), 0.0, 1.0);
    }
    constexpr double kDiffuseIam = 0.955;
    out.poa_iam_wm2 = std::max(0.0, direct_and_circum_shaded * iam + (iso_poa + horiz_poa + ground_poa_shaded) * kDiffuseIam);

    // Faiman-modulated NOCT thermal derating (matches NOCT exactly at wind_ms = 1.0)
    const double u_noct = 800.0 / std::max(5.0, effective_noct_c - 20.0);
    const double u_eff = u_noct * (0.85 + 0.15 * std::max(0.0, wind_ms));
    out.cell_temp_c = temp_c + (out.poa_iam_wm2 / u_eff);
    const double gamma = temp_coeff_pct_per_c / 100.0;
    const double thermal_factor = std::max(0.1, 1.0 + gamma * (out.cell_temp_c - 25.0));
    // Low-light module efficiency roll-off below 200 W/m2
    const double low_light_factor = (out.poa_iam_wm2 < 200.0)
                                      ? (0.94 + 0.06 * (out.poa_iam_wm2 / 200.0))
                                      : 1.0;

    out.dc_kw = plane.rated_kwp * (out.poa_iam_wm2 / 1000.0) * thermal_factor * low_light_factor;
    return out;
}

std::string jsonEscape(const std::string& s) {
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

void writeDoubleArray(std::ostream& os, const std::vector<double>& v, int prec = 4) {
    os << "[";
    os << std::fixed << std::setprecision(prec);
    for (size_t i = 0; i < v.size(); ++i) {
        if (i > 0) os << ", ";
        os << (std::isfinite(v[i]) ? v[i] : 0.0);
    }
    os << "]";
}

void writeStringArray(std::ostream& os, const std::vector<std::string>& v) {
    os << "[";
    for (size_t i = 0; i < v.size(); ++i) {
        if (i > 0) os << ", ";
        os << "\"" << jsonEscape(v[i]) << "\"";
    }
    os << "]";
}

EnergyDispatchResult runHourlyDispatch(
    const SiteData& site,
    const std::vector<double>& det_ac_kw,
    const LoadProfileConfig& load_cfg,
    const BatteryConfig& batt_cfg,
    bool export_enabled,
    int tz_offset_h,
    bool is_multi_year,
    double ann_div) {
    EnergyDispatchResult out{};
    const size_t N = site.steps.size();
    if (!load_cfg.enabled || N == 0 || det_ac_kw.size() != N) return out;

    out.active = true;
    const double dt = site.step_hours;

    // Normalize 24-hour weights
    std::array<double, 24> w = load_cfg.hourly_weights;
    double w_sum = 0.0;
    for (double v : w) w_sum += std::max(0.0, v);
    if (w_sum <= 1e-9) {
        w.fill(1.0 / 24.0);
    } else {
        for (double& v : w) v = std::max(0.0, v) / w_sum;
    }

    static constexpr int kDaysInMonth[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    static const char* kMonNames[12] = {"Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};

    const double c_usable = std::max(0.0, batt_cfg.capacity_kwh * (batt_cfg.dod_pct / 100.0));
    const double eta_rt = std::clamp(batt_cfg.round_trip_eff_pct / 100.0, 0.50, 1.0);
    const double eta_c = std::sqrt(eta_rt);
    const double eta_d = std::sqrt(eta_rt);
    const double p_max = (batt_cfg.max_power_kw > 0.0) ? batt_cfg.max_power_kw : (0.5 * batt_cfg.capacity_kwh);

    double soc = 0.5 * c_usable;
    // 48-hour warm-up pass so Jan 1 starts at realistic SoC
    const size_t warmup_steps = std::min<size_t>(N, static_cast<size_t>(std::round(48.0 / std::max(0.1, dt))));
    for (size_t i = 0; i < warmup_steps; ++i) {
        const auto& st = site.steps[i];
        const int m0 = extractMonth1To12(st.timestamp_utc) - 1;
        const int h_loc = (extractHour0To23(st.timestamp_utc) + tz_offset_h + 24) % 24;
        const double e_load = (load_cfg.monthly_kwh[m0] / kDaysInMonth[m0]) * w[h_loc] * dt;
        const double e_pv = det_ac_kw[i] * dt;
        const double e_dir = std::min(e_pv, e_load);
        if (c_usable > 0.0) {
            const double surp = e_pv - e_dir;
            const double def = e_load - e_dir;
            if (surp > 0.0) {
                const double e_chg = std::min({surp, p_max * dt, (c_usable - soc) / eta_c});
                soc += e_chg * eta_c;
            } else if (def > 0.0) {
                const double e_dis = std::min({def, p_max * dt, soc * eta_d});
                soc -= e_dis / eta_d;
            }
        }
    }

    std::array<double, 24> load_kw_sum{};
    std::array<int, 24> load_kw_cnt{};
    struct MonBalAgg {
        std::string label;
        double load = 0.0, dir = 0.0, dis = 0.0, imp = 0.0, exp = 0.0;
        int yr_cnt = 0;
    };
    std::map<std::string, MonBalAgg> mb_map;
    std::array<MonBalAgg, 12> mb_clim{};
    std::array<std::string, 12> last_ym{};

    for (size_t i = 0; i < N; ++i) {
        const auto& st = site.steps[i];
        const int m0 = extractMonth1To12(st.timestamp_utc) - 1;
        const int h_loc = (extractHour0To23(st.timestamp_utc) + tz_offset_h + 24) % 24;
        const double load_kw = (load_cfg.monthly_kwh[m0] / kDaysInMonth[m0]) * w[h_loc];
        const double e_load = load_kw * dt;
        const double e_pv = det_ac_kw[i] * dt;
        const double e_dir = std::min(e_pv, e_load);

        double e_chg = 0.0, e_dis = 0.0, e_exp = 0.0, e_imp = 0.0;
        const double surp = e_pv - e_dir;
        const double def = e_load - e_dir;
        if (surp > 0.0) {
            if (c_usable > 0.0) {
                e_chg = std::min({surp, p_max * dt, (c_usable - soc) / eta_c});
                soc += e_chg * eta_c;
            }
            if (export_enabled) e_exp = surp - e_chg;
        }
        if (def > 0.0) {
            if (c_usable > 0.0) {
                e_dis = std::min({def, p_max * dt, soc * eta_d});
                soc -= e_dis / eta_d;
            }
            e_imp = def - e_dis;
        }

        out.annual_load_kwh += e_load;
        out.annual_direct_pv_kwh += e_dir;
        out.annual_batt_charge_kwh += e_chg;
        out.annual_batt_discharge_kwh += e_dis;
        out.annual_grid_import_kwh += e_imp;
        out.annual_grid_export_kwh += e_exp;

        load_kw_sum[h_loc] += load_kw;
        load_kw_cnt[h_loc] += 1;

        const std::string ym = extractYearMonth(st.timestamp_utc);
        if (!is_multi_year) {
            auto& mb = mb_map[ym];
            mb.label = ym;
            mb.load += e_load;
            mb.dir += e_dir;
            mb.dis += e_dis;
            mb.imp += e_imp;
            mb.exp += e_exp;
        } else {
            auto& mc = mb_clim[m0];
            mc.label = kMonNames[m0];
            if (last_ym[m0] != ym) {
                mc.yr_cnt += 1;
                last_ym[m0] = ym;
            }
            mc.load += e_load;
            mc.dir += e_dir;
            mc.dis += e_dis;
            mc.imp += e_imp;
            mc.exp += e_exp;
        }
    }

    out.annual_load_kwh /= ann_div;
    out.annual_direct_pv_kwh /= ann_div;
    out.annual_batt_charge_kwh /= ann_div;
    out.annual_batt_discharge_kwh /= ann_div;
    out.annual_grid_import_kwh /= ann_div;
    out.annual_grid_export_kwh /= ann_div;

    double total_pv_ann = out.annual_direct_pv_kwh + out.annual_batt_charge_kwh + out.annual_grid_export_kwh;
    const double self_used = out.annual_direct_pv_kwh + out.annual_batt_discharge_kwh;
    out.self_consumption_pct = (total_pv_ann > 1e-6) ? std::min(100.0, 100.0 * self_used / total_pv_ann) : 0.0;
    out.autarky_pct = (out.annual_load_kwh > 1e-6) ? std::min(100.0, 100.0 * self_used / out.annual_load_kwh) : 0.0;
    out.batt_cycles_per_yr = (c_usable > 1e-6) ? (out.annual_batt_discharge_kwh / c_usable) : 0.0;

    for (int h = 0; h < 24; ++h) {
        out.diurnal_load_kw[h] = load_kw_cnt[h] > 0 ? (load_kw_sum[h] / load_kw_cnt[h]) : 0.0;
    }

    if (!is_multi_year) {
        for (const auto& [ym, mb] : mb_map) {
            out.monthly_balance.push_back(MonthlyEnergyBalance{mb.label, mb.load, mb.dir, mb.dis, mb.imp, mb.exp});
        }
    } else {
        for (int m = 0; m < 12; ++m) {
            const double d = static_cast<double>(std::max(1, mb_clim[m].yr_cnt));
            out.monthly_balance.push_back(MonthlyEnergyBalance{
                kMonNames[m], mb_clim[m].load / d, mb_clim[m].dir / d,
                mb_clim[m].dis / d, mb_clim[m].imp / d, mb_clim[m].exp / d});
        }
    }
    return out;
}

} // namespace

double PvSystemConfig::effectiveNoctC() const {
    if (noct_override_c > 0.0) return noct_override_c;
    if (mounting_type == "open_rack") return 45.0;
    if (mounting_type == "flush_bipv") return 58.0;
    return 50.0; // ventilated_roof default
}

double PvSystemConfig::totalRatedKwp() const {
    double sum = 0.0;
    for (const auto& p : planes) sum += p.rated_kwp;
    return sum;
}

double PvSystemConfig::ilr() const {
    const double total = totalRatedKwp();
    if (inverter_ac_max_kw > 0.0) return total / inverter_ac_max_kw;
    return 1.0;
}

bool loadSiteCsv(const std::string& path, SiteData& out, std::string* err) {
    std::ifstream ifs(path);
    if (!ifs.is_open()) {
        if (err) *err = "Failed to open site CSV: " + path;
        return false;
    }

    out = SiteData{};
    std::string line;
    std::map<std::string, int> col_idx;
    bool header_parsed = false;

    while (std::getline(ifs, line)) {
        line = trim(line);
        if (line.empty()) continue;

        if (line[0] == '#') {
            std::string body = trim(line.substr(1));
            auto parts = splitChar(body, ',');
            for (const auto& part : parts) {
                auto eq = part.find('=');
                if (eq == std::string::npos) continue;
                std::string k = trim(part.substr(0, eq));
                std::string v = trim(part.substr(eq + 1));
                if (k == "query_lat_deg") out.meta.lat_deg = parseDouble(v);
                else if (k == "query_lon_deg") out.meta.lon_deg = parseDouble(v);
                else if (k == "query_elev_m") out.meta.elev_m = parseDouble(v);
                else if (k == "svf") out.meta.svf = parseDouble(v, 1.0);
                else if (k == "use_ground_sensors") out.meta.use_ground_sensors = (parseInt(v, 1) != 0);
                else if (k == "solar_kernel") out.meta.solar_kernel = v;
                else if (k == "solar_range_km") out.meta.solar_range_km = parseDouble(v, 30.0);
                else if (k == "solar_time_range_hours") out.meta.solar_time_range_h = parseDouble(v, 1.0);
                else if (k == "solar_nugget") out.meta.solar_nugget = parseDouble(v, 0.0);
                else if (k == "solar_sill") out.meta.solar_sill = parseDouble(v, 0.2);
                else if (k == "temp_kernel") out.meta.temp_kernel = v;
                else if (k == "temp_range_km") out.meta.temp_range_km = parseDouble(v, 15.0);
                else if (k == "temp_time_range_hours") out.meta.temp_time_range_h = parseDouble(v, 12.0);
                else if (k == "temp_nugget") out.meta.temp_nugget = parseDouble(v, 1.0);
                else if (k == "temp_sill") out.meta.temp_sill = parseDouble(v, 50.0);
                else if (k == "horizon_deg") {
                    auto hvals = splitChar(v, ';');
                    for (size_t i = 0; i < 36 && i < hvals.size(); ++i) {
                        out.meta.horizon_deg_36[i] = parseDouble(hvals[i], 0.0);
                    }
                }
            }
            continue;
        }

        auto cols = splitChar(line, ',');
        if (!header_parsed) {
            for (size_t i = 0; i < cols.size(); ++i) {
                col_idx[trim(cols[i])] = static_cast<int>(i);
            }
            header_parsed = true;
            continue;
        }

        auto getStr = [&](const std::string& name) -> std::string {
            auto it = col_idx.find(name);
            if (it == col_idx.end() || it->second < 0 || static_cast<size_t>(it->second) >= cols.size()) {
                return "";
            }
            return trim(cols[it->second]);
        };

        SiteTimestep st{};
        st.timestamp_utc = getStr("timestamp_utc");
        st.timestamp_sec = parseInt64(getStr("timestamp_sec"));
        st.ghi_wm2 = parseDouble(getStr("ghi_wm2"));
        st.dni_wm2 = parseDouble(getStr("dni_wm2"));
        st.dhi_wm2 = parseDouble(getStr("dhi_wm2"));
        st.clearness_kt = parseDouble(getStr("clearness_kt"));
        st.kt_std = parseDouble(getStr("kt_std"));
        st.solar_poa_std_wm2 = parseDouble(getStr("solar_poa_std_wm2"));
        st.solar_elev_deg = parseDouble(getStr("solar_elev_deg"));
        st.solar_az_deg = parseDouble(getStr("solar_az_deg"));
        st.beam_vis = parseDouble(getStr("beam_vis"), 1.0);
        st.albedo = parseDouble(getStr("albedo"), 0.2);
        st.solar_n_stations = parseInt(getStr("solar_n_stations"));
        st.solar_nearest_km = parseDouble(getStr("solar_nearest_km"));
        st.temp_c = parseDouble(getStr("temp_c"), 15.0);
        st.temp_std_c = parseDouble(getStr("temp_std_c"));
        st.temp_n_stations = parseInt(getStr("temp_n_stations"));
        st.temp_nearest_km = parseDouble(getStr("temp_nearest_km"));
        out.steps.push_back(std::move(st));
    }

    if (out.steps.empty()) {
        if (err) *err = "No data rows found in site CSV: " + path;
        return false;
    }

    if (out.steps.size() >= 2 && out.steps[1].timestamp_sec > out.steps[0].timestamp_sec) {
        out.step_hours = static_cast<double>(out.steps[1].timestamp_sec - out.steps[0].timestamp_sec) / 3600.0;
    }
    return true;
}

double normalizeHouseNorthAzimuth(double any_axis_az_deg) {
    double a = std::fmod(any_axis_az_deg, 90.0);
    if (a < 0.0) a += 90.0;
    if (a >= 45.0) a -= 90.0; // now in [-45, +45)
    if (a < 0.0) a += 360.0;
    return a;
}

double houseOffsetFromNorthDeg(double north_az_deg) {
    double a = normalizeHouseNorthAzimuth(north_az_deg);
    if (a >= 180.0) a -= 360.0;
    return a;
}

bool loadSolarDefaults(const std::string& path, PvSystemConfig& cfg) {
    std::ifstream ifs(path);
    if (!ifs.is_open()) return false;
    std::string line;
    std::vector<PlaneConfig> loaded_planes;
    while (std::getline(ifs, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        auto eq = line.find('=');
        if (eq == std::string::npos) continue;
        std::string k = trim(line.substr(0, eq));
        std::string v = trim(line.substr(eq + 1));
        if (k == "mounting_type") cfg.mounting_type = v;
        else if (k == "noct_override_c") cfg.noct_override_c = parseDouble(v, -1.0);
        else if (k == "temp_coeff_pct_per_c") cfg.temp_coeff_pct_per_c = parseDouble(v, -0.35);
        else if (k == "iam_b0") cfg.iam_b0 = parseDouble(v, 0.05);
        else if (k == "system_loss_pct") cfg.system_loss_pct = parseDouble(v, 14.0);
        else if (k == "inverter_eff_pct") cfg.inverter_eff_pct = parseDouble(v, 96.0);
        else if (k == "inverter_ac_max_kw") cfg.inverter_ac_max_kw = parseDouble(v, 0.0);
        else if (k == "annual_degradation_pct") cfg.annual_degradation_pct = parseDouble(v, 0.5);
        else if (k == "lifetime_years") cfg.lifetime_years = parseInt(v, 25);
        else if (k == "mc_samples") cfg.mc_samples = parseInt(v, 250);
        else if (k == "mc_seed") cfg.mc_seed = static_cast<uint64_t>(parseInt64(v, 42LL));
        else if (k == "co2_kg_per_kwh") cfg.co2_kg_per_kwh = parseDouble(v, 0.285);
        else if (k == "module_eff_pct") cfg.module_eff_pct = parseDouble(v, 21.5);
        else if (k == "voc_temp_coeff_pct_per_c") cfg.voc_temp_coeff_pct_per_c = parseDouble(v, -0.27);
        else if (k == "loss_soiling_pct") cfg.loss_soiling_pct = parseDouble(v, 2.0);
        else if (k == "loss_mismatch_pct") cfg.loss_mismatch_pct = parseDouble(v, 2.0);
        else if (k == "loss_wiring_pct") cfg.loss_wiring_pct = parseDouble(v, 2.0);
        else if (k == "loss_lid_pct") cfg.loss_lid_pct = parseDouble(v, 1.5);
        else if (k == "loss_availability_pct") cfg.loss_availability_pct = parseDouble(v, 1.0);
        else if (k == "loss_other_pct") cfg.loss_other_pct = parseDouble(v, 5.5);
        else if (k == "iav_fallback_pct") cfg.iav_fallback_pct = parseDouble(v, 4.5);
        else if (k == "sigma_data_pct") cfg.sigma_data_pct = parseDouble(v, 2.5);
        else if (k == "sigma_model_pct") cfg.sigma_model_pct = parseDouble(v, 2.5);
        else if (k == "sigma_deg_pct") cfg.sigma_deg_pct = parseDouble(v, 1.5);
        else if (k == "economics.enabled") cfg.economics.enabled = (parseInt(v, 0) != 0);
        else if (k == "economics.installed_cost_eur_per_kwp") cfg.economics.installed_cost_eur_per_kwp = parseDouble(v, 1400.0);
        else if (k == "economics.electricity_price_eur_per_kwh") cfg.economics.electricity_price_eur_per_kwh = parseDouble(v, 0.28);
        else if (k == "economics.self_consumption_pct") cfg.economics.self_consumption_pct = parseDouble(v, 45.0);
        else if (k == "economics.feed_in_tariff_eur_per_kwh") cfg.economics.feed_in_tariff_eur_per_kwh = parseDouble(v, 0.08);
        else if (k == "economics.discount_rate_pct") cfg.economics.discount_rate_pct = parseDouble(v, 4.0);
        else if (k == "economics.om_eur_per_kwp_yr") cfg.economics.om_eur_per_kwp_yr = parseDouble(v, 20.0);
        else if (k == "economics.inverter_replacement_eur_per_kw") cfg.economics.inverter_replacement_eur_per_kw = parseDouble(v, 180.0);
        else if (k == "economics.inverter_replacement_year") cfg.economics.inverter_replacement_year = parseInt(v, 12);
        else if (k == "economics.tariff_escalation_pct") cfg.economics.tariff_escalation_pct = parseDouble(v, 2.0);
        else if (k == "economics.subsidy_pct") cfg.economics.subsidy_pct = parseDouble(v, 0.0);
        else if (k == "economics.tax_credit_pct") cfg.economics.tax_credit_pct = parseDouble(v, 0.0);
        else if (k == "economics.tax_credit_years") cfg.economics.tax_credit_years = std::clamp(parseInt(v, 10), 1, 30);
        else if (k == "economics.export_enabled") cfg.economics.export_enabled = (parseInt(v, 1) != 0);
        else if (k == "economics.annual_load_kwh") cfg.economics.annual_load_kwh = parseDouble(v, 0.0);
        else if (k == "battery.capacity_kwh") cfg.economics.battery.capacity_kwh = std::max(0.0, parseDouble(v, 0.0));
        else if (k == "battery.cost_eur_per_kwh") cfg.economics.battery.cost_eur_per_kwh = parseDouble(v, 550.0);
        else if (k == "battery.round_trip_eff_pct") cfg.economics.battery.round_trip_eff_pct = std::clamp(parseDouble(v, 90.0), 50.0, 100.0);
        else if (k == "battery.dod_pct") cfg.economics.battery.dod_pct = std::clamp(parseDouble(v, 90.0), 20.0, 100.0);
        else if (k == "battery.max_power_kw") cfg.economics.battery.max_power_kw = std::max(0.0, parseDouble(v, 0.0));
        else if (k == "battery.replacement_year") cfg.economics.battery.replacement_year = std::clamp(parseInt(v, 15), 0, 30);
        else if (k == "battery.replacement_cost_pct") cfg.economics.battery.replacement_cost_pct = std::clamp(parseDouble(v, 65.0), 0.0, 150.0);
        else if (k == "load.enabled") cfg.economics.load.enabled = (parseInt(v, 0) != 0);
        else if (k == "load.annual_kwh") cfg.economics.load.annual_kwh = std::max(0.0, parseDouble(v, 4500.0));
        else if (k == "load.monthly_kwh") {
            auto vals = splitChar(v, ';');
            for (size_t i = 0; i < 12 && i < vals.size(); ++i) {
                cfg.economics.load.monthly_kwh[i] = std::max(0.0, parseDouble(vals[i], 375.0));
            }
        } else if (k == "load.hourly_weights") {
            auto vals = splitChar(v, ';');
            for (size_t i = 0; i < 24 && i < vals.size(); ++i) {
                cfg.economics.load.hourly_weights[i] = std::max(0.0, parseDouble(vals[i], 1.0 / 24.0));
            }
        }
        else if (k == "house_frame.enabled") cfg.house_frame.enabled = (parseInt(v, 0) != 0);
        else if (k == "house_frame.auto_select_best_side") cfg.house_frame.auto_select_best_side = (parseInt(v, 0) != 0);
        else if (k == "house_frame.center_lat_deg") cfg.house_frame.center_lat_deg = parseDouble(v, 0.0);
        else if (k == "house_frame.center_lon_deg") cfg.house_frame.center_lon_deg = parseDouble(v, 0.0);
        else if (k == "house_frame.north_azimuth_deg") cfg.house_frame.north_azimuth_deg = normalizeHouseNorthAzimuth(parseDouble(v, 0.0));
        else if (k == "mcp.enabled") cfg.mcp.enabled = (parseInt(v, 1) != 0);
        else if (k == "mcp.ground_years") cfg.mcp.ground_years = std::clamp(parseInt(v, 1), 0, 5);
        else if (k == "mcp.era5_years") cfg.mcp.era5_years = std::clamp(parseInt(v, 10), 0, 30);
        else if (k == "compass_map_radius_m") cfg.compass_map_radius_m = std::clamp(parseDouble(v, 15.0), 10.0, 250.0);
        else if (k == "plane") {
            auto parts = splitChar(v, ';');
            if (parts.size() >= 4) {
                PlaneConfig p;
                p.name = parts[0];
                p.tilt_deg = parseDouble(parts[1], 30.0);
                p.azimuth_deg = parseDouble(parts[2], 180.0);
                p.rated_kwp = parseDouble(parts[3], 4.0);
                loaded_planes.push_back(p);
            }
        }
    }
    if (!loaded_planes.empty()) cfg.planes = std::move(loaded_planes);
    return true;
}

bool saveSolarDefaults(const std::string& path, const PvSystemConfig& cfg) {
    std::filesystem::path p(path);
    if (p.has_parent_path()) {
        std::filesystem::create_directories(p.parent_path());
    }
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    ofs << "mounting_type=" << cfg.mounting_type << "\n";
    ofs << "noct_override_c=" << cfg.noct_override_c << "\n";
    ofs << "temp_coeff_pct_per_c=" << cfg.temp_coeff_pct_per_c << "\n";
    ofs << "iam_b0=" << cfg.iam_b0 << "\n";
    ofs << "system_loss_pct=" << cfg.system_loss_pct << "\n";
    ofs << "inverter_eff_pct=" << cfg.inverter_eff_pct << "\n";
    ofs << "inverter_ac_max_kw=" << cfg.inverter_ac_max_kw << "\n";
    ofs << "annual_degradation_pct=" << cfg.annual_degradation_pct << "\n";
    ofs << "lifetime_years=" << cfg.lifetime_years << "\n";
    ofs << "mc_samples=" << cfg.mc_samples << "\n";
    ofs << "mc_seed=" << cfg.mc_seed << "\n";
    ofs << "co2_kg_per_kwh=" << cfg.co2_kg_per_kwh << "\n";
    ofs << "module_eff_pct=" << cfg.module_eff_pct << "\n";
    ofs << "voc_temp_coeff_pct_per_c=" << cfg.voc_temp_coeff_pct_per_c << "\n";
    ofs << "loss_soiling_pct=" << cfg.loss_soiling_pct << "\n";
    ofs << "loss_mismatch_pct=" << cfg.loss_mismatch_pct << "\n";
    ofs << "loss_wiring_pct=" << cfg.loss_wiring_pct << "\n";
    ofs << "loss_lid_pct=" << cfg.loss_lid_pct << "\n";
    ofs << "loss_availability_pct=" << cfg.loss_availability_pct << "\n";
    ofs << "loss_other_pct=" << cfg.loss_other_pct << "\n";
    ofs << "iav_fallback_pct=" << cfg.iav_fallback_pct << "\n";
    ofs << "sigma_data_pct=" << cfg.sigma_data_pct << "\n";
    ofs << "sigma_model_pct=" << cfg.sigma_model_pct << "\n";
    ofs << "sigma_deg_pct=" << cfg.sigma_deg_pct << "\n";
    ofs << "economics.enabled=" << (cfg.economics.enabled ? 1 : 0) << "\n";
    ofs << "economics.installed_cost_eur_per_kwp=" << cfg.economics.installed_cost_eur_per_kwp << "\n";
    ofs << "economics.electricity_price_eur_per_kwh=" << cfg.economics.electricity_price_eur_per_kwh << "\n";
    ofs << "economics.self_consumption_pct=" << cfg.economics.self_consumption_pct << "\n";
    ofs << "economics.feed_in_tariff_eur_per_kwh=" << cfg.economics.feed_in_tariff_eur_per_kwh << "\n";
    ofs << "economics.discount_rate_pct=" << cfg.economics.discount_rate_pct << "\n";
    ofs << "economics.om_eur_per_kwp_yr=" << cfg.economics.om_eur_per_kwp_yr << "\n";
    ofs << "economics.inverter_replacement_eur_per_kw=" << cfg.economics.inverter_replacement_eur_per_kw << "\n";
    ofs << "economics.inverter_replacement_year=" << cfg.economics.inverter_replacement_year << "\n";
    ofs << "economics.tariff_escalation_pct=" << cfg.economics.tariff_escalation_pct << "\n";
    ofs << "economics.subsidy_pct=" << cfg.economics.subsidy_pct << "\n";
    ofs << "economics.tax_credit_pct=" << cfg.economics.tax_credit_pct << "\n";
    ofs << "economics.tax_credit_years=" << cfg.economics.tax_credit_years << "\n";
    ofs << "economics.export_enabled=" << (cfg.economics.export_enabled ? 1 : 0) << "\n";
    ofs << "economics.annual_load_kwh=" << cfg.economics.annual_load_kwh << "\n";
    ofs << "battery.capacity_kwh=" << cfg.economics.battery.capacity_kwh << "\n";
    ofs << "battery.cost_eur_per_kwh=" << cfg.economics.battery.cost_eur_per_kwh << "\n";
    ofs << "battery.round_trip_eff_pct=" << cfg.economics.battery.round_trip_eff_pct << "\n";
    ofs << "battery.dod_pct=" << cfg.economics.battery.dod_pct << "\n";
    ofs << "battery.max_power_kw=" << cfg.economics.battery.max_power_kw << "\n";
    ofs << "battery.replacement_year=" << cfg.economics.battery.replacement_year << "\n";
    ofs << "battery.replacement_cost_pct=" << cfg.economics.battery.replacement_cost_pct << "\n";
    ofs << "load.enabled=" << (cfg.economics.load.enabled ? 1 : 0) << "\n";
    ofs << "load.annual_kwh=" << cfg.economics.load.annual_kwh << "\n";
    ofs << "load.monthly_kwh=";
    for (size_t i = 0; i < 12; ++i) {
        if (i > 0) ofs << ";";
        ofs << cfg.economics.load.monthly_kwh[i];
    }
    ofs << "\n";
    ofs << "load.hourly_weights=";
    for (size_t i = 0; i < 24; ++i) {
        if (i > 0) ofs << ";";
        ofs << cfg.economics.load.hourly_weights[i];
    }
    ofs << "\n";
    ofs << "house_frame.enabled=" << (cfg.house_frame.enabled ? 1 : 0) << "\n";
    ofs << "house_frame.auto_select_best_side=" << (cfg.house_frame.auto_select_best_side ? 1 : 0) << "\n";
    ofs << "house_frame.center_lat_deg=" << cfg.house_frame.center_lat_deg << "\n";
    ofs << "house_frame.center_lon_deg=" << cfg.house_frame.center_lon_deg << "\n";
    ofs << "house_frame.north_azimuth_deg=" << normalizeHouseNorthAzimuth(cfg.house_frame.north_azimuth_deg) << "\n";
    ofs << "mcp.enabled=" << (cfg.mcp.enabled ? 1 : 0) << "\n";
    ofs << "mcp.ground_years=" << std::clamp(cfg.mcp.ground_years, 0, 5) << "\n";
    ofs << "mcp.era5_years=" << std::clamp(cfg.mcp.era5_years, 0, 30) << "\n";
    ofs << "compass_map_radius_m=" << std::clamp(cfg.compass_map_radius_m, 10.0, 250.0) << "\n";
    for (const auto& pl : cfg.planes) {
        ofs << "plane=" << pl.name << ";" << pl.tilt_deg << ";" << pl.azimuth_deg << ";" << pl.rated_kwp << "\n";
    }
    return true;
}

PvAnalysisResult runPvAnalysis(const SiteData& site, const PvSystemConfig& cfg) {
    PvAnalysisResult res;
    res.generated_utc = currentUtcIso8601();
    res.site_meta = site.meta;
    res.step_hours = site.step_hours;
    res.config = cfg;

    if (res.config.planes.empty()) {
        res.config.planes.push_back(PlaneConfig{"Default", 30.0, site.meta.lat_deg < 0.0 ? 0.0 : 180.0, 4.0});
    }

    const size_t N = site.steps.size();
    if (N == 0) return res;

    // Auto-select the highest-yield of the 4 orthogonal reference sides if requested
    if (res.config.house_frame.enabled && res.config.house_frame.auto_select_best_side) {
        const double h_north = normalizeHouseNorthAzimuth(res.config.house_frame.north_azimuth_deg);
        const double ref_tilt = res.config.planes[0].tilt_deg;
        const double noct_pre = res.config.effectiveNoctC();
        struct SideDef { const char* label; double offset; };
        const SideDef defs[4] = {
            {"Ref S", 180.0},
            {"Ref E", 90.0},
            {"Ref W", 270.0},
            {"Ref N", 0.0},
        };
        double best_kwh = -1.0;
        double best_az = res.config.planes[0].azimuth_deg;
        std::string best_lbl = "Ref S";
        for (const auto& sd : defs) {
            double az = std::fmod(h_north + sd.offset, 360.0);
            if (az < 0.0) az += 360.0;
            PlaneConfig hp{sd.label, ref_tilt, az, 1.0};
            double kwh = 0.0;
            for (size_t i = 0; i < N; ++i) {
                const auto& st = site.steps[i];
                if (st.solar_elev_deg <= 0.0) continue;
                auto ps = simulatePlaneStep(
                    st.ghi_wm2, st.dni_wm2, st.dhi_wm2,
                    st.solar_elev_deg, st.solar_az_deg, st.albedo, st.temp_c,
                    site.meta.svf, site.meta.horizon_deg_36, hp, noct_pre,
                    res.config.temp_coeff_pct_per_c, res.config.iam_b0,
                    dayOfYearFromSec(st.timestamp_sec), st.wind_10m_ms);
                kwh += ps.dc_kw * site.step_hours;
            }
            if (kwh > best_kwh) {
                best_kwh = kwh;
                best_az = az;
                best_lbl = sd.label;
            }
        }
        res.config.planes[0].azimuth_deg = best_az;
        res.config.planes[0].name = best_lbl + " (Auto)";
    }

    res.start_date = extractDate(site.steps.front().timestamp_utc);
    res.end_date = extractDate(site.steps.back().timestamp_utc);
    res.span_days = static_cast<double>(N) * site.step_hours / 24.0;
    res.is_annual_eligible = (res.span_days >= 330.0);
    res.is_multi_year = (res.span_days >= 550.0);
    res.years_spanned = std::max(1.0 / 365.25, res.span_days / 365.25);

    const double dt = site.step_hours;
    const double noct = res.config.effectiveNoctC();
    const double itemized_factor =
        std::clamp(1.0 - res.config.loss_soiling_pct / 100.0, 0.0, 1.0) *
        std::clamp(1.0 - res.config.loss_mismatch_pct / 100.0, 0.0, 1.0) *
        std::clamp(1.0 - res.config.loss_wiring_pct / 100.0, 0.0, 1.0) *
        std::clamp(1.0 - res.config.loss_lid_pct / 100.0, 0.0, 1.0) *
        std::clamp(1.0 - res.config.loss_availability_pct / 100.0, 0.0, 1.0) *
        std::clamp(1.0 - res.config.loss_other_pct / 100.0, 0.0, 1.0);
    const bool itemized_customized =
        (std::abs(res.config.loss_soiling_pct - 2.0) > 1e-6) ||
        (std::abs(res.config.loss_mismatch_pct - 2.0) > 1e-6) ||
        (std::abs(res.config.loss_wiring_pct - 2.0) > 1e-6) ||
        (std::abs(res.config.loss_lid_pct - 1.5) > 1e-6) ||
        (std::abs(res.config.loss_availability_pct - 1.0) > 1e-6) ||
        (std::abs(res.config.loss_other_pct - 5.5) > 1e-6);
    double sys_factor = itemized_factor;
    if (!itemized_customized && std::abs(res.config.system_loss_pct - 14.0) > 1e-6) {
        sys_factor = std::max(0.0, 1.0 - res.config.system_loss_pct / 100.0);
    } else {
        res.config.system_loss_pct = 100.0 * (1.0 - sys_factor);
    }
    const double inv_factor = std::max(0.0, res.config.inverter_eff_pct / 100.0);
    const double ac_max = res.config.inverter_ac_max_kw;
    const double total_kwp = std::max(1e-6, res.config.totalRatedKwp());
    const double mod_eff = std::clamp(res.config.module_eff_pct / 100.0, 0.05, 0.35);
    res.net_array_area_m2 = total_kwp / mod_eff;
    res.gross_roof_area_m2 = res.net_array_area_m2 * 1.18;

    // Data confidence & climate accumulators
    double solar_backed = 0.0, temp_backed = 0.0;
    double solar_stn_sum = 0.0, solar_near_sum = 0.0, solar_near_cnt = 0.0;
    double temp_stn_sum = 0.0, temp_near_sum = 0.0, temp_near_cnt = 0.0;

    res.temp_min_c = 1e9;
    res.temp_max_c = -1e9;
    double temp_sum = 0.0;

    const size_t sp_stride = std::max<size_t>(1, static_cast<size_t>(std::llround(1.0 / std::max(0.05, dt))));
    struct DailyAgg {
        std::string date;
        double t_min = 1e9;
        double t_max = -1e9;
        double t_sum = 0.0;
        int count = 0;
        double ghi_kwh_m2 = 0.0;
        double kt_sum = 0.0;
        int day_count = 0;
        bool has_snow = false;
        double ac_det_kwh = 0.0;
        double ac_peak_kw = 0.0;
    };
    std::vector<DailyAgg> daily_list;
    std::map<std::string, size_t> daily_map;

    struct MonthAgg {
        std::string ym;
        double t_min = 1e9;
        double t_max = -1e9;
        double t_sum = 0.0;
        int count = 0;
        double peak_cell = -1e9;
        double thermal_eff_sum = 0.0;
        int day_steps = 0;
        double ghi_kwh_m2 = 0.0;
        double poa_kwh_m2 = 0.0;
        double direct_h_kwh_m2 = 0.0;
        double diffuse_kwh_m2 = 0.0;
        double clearsky_kwh_m2 = 0.0;
        double kt_sum = 0.0;
        double sunshine_h = 0.0;
        double ac_det_kwh = 0.0;
    };
    std::vector<MonthAgg> month_list;
    std::map<std::string, size_t> month_map;

    std::vector<double> det_ac_kw(N, 0.0);
    std::vector<double> det_ac_unclipped_kw(N, 0.0);
    std::vector<double> plane_det_kwh(res.config.planes.size(), 0.0);
    std::vector<double> plane_nom_poa_kwh(res.config.planes.size(), 0.0);
    std::vector<double> plane_shad_poa_kwh(res.config.planes.size(), 0.0);

    std::array<int, 24> djf_cnt{}, mam_cnt{}, jja_cnt{}, son_cnt{};
    std::array<std::array<int, 24>, 12> hm_cnt{};

    double daytime_kt_sum = 0.0;
    int daytime_kt_cnt = 0;

    for (size_t i = 0; i < N; ++i) {
        const auto& st = site.steps[i];
        if (st.solar_n_stations > 0) {
            solar_backed += 1.0;
            solar_near_sum += st.solar_nearest_km;
            solar_near_cnt += 1.0;
        }
        if (st.temp_n_stations > 0) {
            temp_backed += 1.0;
            temp_near_sum += st.temp_nearest_km;
            temp_near_cnt += 1.0;
        }
        solar_stn_sum += st.solar_n_stations;
        temp_stn_sum += st.temp_n_stations;

        if (st.temp_c < res.temp_min_c) {
            res.temp_min_c = st.temp_c;
            res.temp_min_date = extractDate(st.timestamp_utc);
        }
        if (st.temp_c > res.temp_max_c) {
            res.temp_max_c = st.temp_c;
            res.temp_max_date = extractDate(st.timestamp_utc);
        }
        temp_sum += st.temp_c;
        if (st.temp_c < 0.0) res.frost_hours += dt;

        const std::string date = extractDate(st.timestamp_utc);
        if (daily_map.find(date) == daily_map.end()) {
            daily_map[date] = daily_list.size();
            daily_list.push_back(DailyAgg{date});
        }
        auto& da = daily_list[daily_map[date]];
        da.t_min = std::min(da.t_min, st.temp_c);
        da.t_max = std::max(da.t_max, st.temp_c);
        da.t_sum += st.temp_c;
        da.count += 1;
        da.ghi_kwh_m2 += st.ghi_wm2 * dt / 1000.0;
        if (st.solar_elev_deg > 0.0) {
            da.kt_sum += st.clearness_kt;
            da.day_count += 1;
        }
        if (st.albedo > 0.35) da.has_snow = true;

        const std::string ym = extractYearMonth(st.timestamp_utc);
        if (month_map.find(ym) == month_map.end()) {
            month_map[ym] = month_list.size();
            month_list.push_back(MonthAgg{ym});
        }
        auto& ma = month_list[month_map[ym]];
        ma.t_min = std::min(ma.t_min, st.temp_c);
        ma.t_max = std::max(ma.t_max, st.temp_c);
        ma.t_sum += st.temp_c;
        ma.count += 1;
        ma.ghi_kwh_m2 += st.ghi_wm2 * dt / 1000.0;
        const double sin_e_pos = std::max(0.0, std::sin(st.solar_elev_deg * kDegToRad));
        ma.direct_h_kwh_m2 += st.dni_wm2 * sin_e_pos * dt / 1000.0;
        ma.diffuse_kwh_m2 += st.dhi_wm2 * dt / 1000.0;
        if (st.ghi_clearsky_wm2 > 0.0) {
            ma.clearsky_kwh_m2 += st.ghi_clearsky_wm2 * dt / 1000.0;
        } else if (st.clearness_kt > 0.05 && st.ghi_wm2 > 0.0) {
            ma.clearsky_kwh_m2 += (st.ghi_wm2 / st.clearness_kt) * dt / 1000.0;
        }
        if (st.solar_elev_deg > 0.0) {
            ma.kt_sum += st.clearness_kt;
            ma.day_steps += 1;
            daytime_kt_sum += st.clearness_kt;
            daytime_kt_cnt += 1;
            if (st.dni_wm2 >= 120.0) {
                ma.sunshine_h += dt;
                res.sunshine_hours += dt;
            }
        }
        res.total_ghi_kwh_m2 += st.ghi_wm2 * dt / 1000.0;

        // Simulate planes
        double step_dc_kw = 0.0;
        double step_poa_weighted = 0.0;
        std::vector<double> step_plane_dc_kw(res.config.planes.size(), 0.0);
        for (size_t p = 0; p < res.config.planes.size(); ++p) {
            const auto& pl = res.config.planes[p];
            auto ps = simulatePlaneStep(
                st.ghi_wm2, st.dni_wm2, st.dhi_wm2, st.solar_elev_deg, st.solar_az_deg,
                st.albedo, st.temp_c, site.meta.svf, site.meta.horizon_deg_36,
                pl, noct, res.config.temp_coeff_pct_per_c, res.config.iam_b0,
                dayOfYearFromSec(st.timestamp_sec), st.wind_10m_ms);

            const double nom_kwh = pl.rated_kwp * (ps.poa_nominal_wm2 / 1000.0) * dt;
            const double shad_kwh = pl.rated_kwp * (ps.poa_shaded_wm2 / 1000.0) * dt;
            const double iam_kwh = pl.rated_kwp * (ps.poa_iam_wm2 / 1000.0) * dt;
            const double dc_kwh = ps.dc_kw * dt;

            res.nominal_poa_kwh += nom_kwh;
            res.shadow_kwh += (nom_kwh - shad_kwh);
            res.iam_kwh += (shad_kwh - iam_kwh);
            res.thermal_kwh += (iam_kwh - dc_kwh);

            plane_nom_poa_kwh[p] += nom_kwh;
            plane_shad_poa_kwh[p] += shad_kwh;
            step_plane_dc_kw[p] = ps.dc_kw;

            step_dc_kw += ps.dc_kw;
            step_poa_weighted += ps.poa_nominal_wm2 * (pl.rated_kwp / total_kwp);

            if (st.solar_elev_deg > 0.0) {
                ma.peak_cell = std::max(ma.peak_cell, ps.cell_temp_c);
                const double tf = std::max(0.1, 1.0 + (res.config.temp_coeff_pct_per_c / 100.0) * (ps.cell_temp_c - 25.0));
                ma.thermal_eff_sum += tf * 100.0 / static_cast<double>(res.config.planes.size());
            }
        }

        res.total_poa_kwh_m2 += step_poa_weighted * dt / 1000.0;
        ma.poa_kwh_m2 += step_poa_weighted * dt / 1000.0;

        const double dc_after_sys = step_dc_kw * sys_factor;
        res.system_kwh += (step_dc_kw - dc_after_sys) * dt;

        const double inv_ref_kw = (ac_max > 0.0) ? ac_max : total_kwp;
        const double step_inv_eff =
            inv_factor * inverterPartLoadScale(dc_after_sys / std::max(1e-6, inv_ref_kw));
        const double ac_before_clip = dc_after_sys * step_inv_eff;
        res.inverter_eff_kwh += (dc_after_sys - ac_before_clip) * dt;

        double ac_net = ac_before_clip;
        if (ac_max > 0.0 && ac_net > ac_max) {
            res.clipping_kwh += (ac_net - ac_max) * dt;
            res.clipped_hours += dt;
            ac_net = ac_max;
        }
        const double clip_ratio = (ac_before_clip > 1e-9) ? (ac_net / ac_before_clip) : 1.0;
        for (size_t p = 0; p < res.config.planes.size(); ++p) {
            plane_det_kwh[p] += step_plane_dc_kw[p] * sys_factor * step_inv_eff * clip_ratio * dt;
        }
        res.net_ac_kwh += ac_net * dt;
        res.peak_dc_kw = std::max(res.peak_dc_kw, step_dc_kw);
        res.peak_ac_kw = std::max(res.peak_ac_kw, ac_net);

        det_ac_kw[i] = ac_net;
        det_ac_unclipped_kw[i] = ac_before_clip;
        da.ac_det_kwh += ac_net * dt;
        da.ac_peak_kw = std::max(da.ac_peak_kw, ac_net);
        ma.ac_det_kwh += ac_net * dt;

        const int m1 = extractMonth1To12(st.timestamp_utc);
        const int h0 = extractHour0To23(st.timestamp_utc);
        res.hour_month_heatmap_kw[m1 - 1][h0] += ac_net;
        hm_cnt[m1 - 1][h0] += 1;
        if (m1 == 12 || m1 == 1 || m1 == 2) {
            res.diurnal_djf[h0] += ac_net;
            djf_cnt[h0] += 1;
        } else if (m1 >= 3 && m1 <= 5) {
            res.diurnal_mam[h0] += ac_net;
            mam_cnt[h0] += 1;
        } else if (m1 >= 6 && m1 <= 8) {
            res.diurnal_jja[h0] += ac_net;
            jja_cnt[h0] += 1;
        } else {
            res.diurnal_son[h0] += ac_net;
            son_cnt[h0] += 1;
        }

        if (st.solar_elev_deg > 0.0 && (i % sp_stride == 0)) {
            res.sunpath_samples.push_back(SunpathSample{st.solar_az_deg, st.solar_elev_deg, ac_net});
        }
    }

    res.total_kwh_det = res.net_ac_kwh;
    res.solar_sensor_backed_pct = 100.0 * solar_backed / static_cast<double>(N);
    res.temp_sensor_backed_pct = 100.0 * temp_backed / static_cast<double>(N);
    res.solar_mean_stations = solar_stn_sum / static_cast<double>(N);
    res.temp_mean_stations = temp_stn_sum / static_cast<double>(N);
    res.solar_nearest_km = solar_near_cnt > 0.0 ? solar_near_sum / solar_near_cnt : 0.0;
    res.temp_nearest_km = temp_near_cnt > 0.0 ? temp_near_sum / temp_near_cnt : 0.0;
    res.temp_mean_c = temp_sum / static_cast<double>(N);
    res.mean_daytime_kt = daytime_kt_cnt > 0 ? daytime_kt_sum / static_cast<double>(daytime_kt_cnt) : 0.0;

    for (int h = 0; h < 24; ++h) {
        if (djf_cnt[h] > 0) res.diurnal_djf[h] /= djf_cnt[h];
        if (mam_cnt[h] > 0) res.diurnal_mam[h] /= mam_cnt[h];
        if (jja_cnt[h] > 0) res.diurnal_jja[h] /= jja_cnt[h];
        if (son_cnt[h] > 0) res.diurnal_son[h] /= son_cnt[h];
        for (int m = 0; m < 12; ++m) {
            if (hm_cnt[m][h] > 0) res.hour_month_heatmap_kw[m][h] /= hm_cnt[m][h];
        }
    }

    // Daily climate stats & seasonal daily averages (actual day counts)
    double sum_kwh = 0.0, win_kwh = 0.0;
    int sum_days_cnt = 0, win_days_cnt = 0;
    for (const auto& da : daily_list) {
        const double dmean = da.t_sum / std::max(1, da.count);
        res.daily_dates.push_back(da.date);
        res.daily_temp_min.push_back(da.t_min);
        res.daily_temp_mean.push_back(dmean);
        res.daily_temp_max.push_back(da.t_max);
        res.hdd18 += std::max(0.0, 18.0 - dmean);
        res.cdd18 += std::max(0.0, dmean - 18.0);

        const int m1 = parseInt(da.date.size() >= 7 ? da.date.substr(5, 2) : "1", 1);
        if (m1 >= 6 && m1 <= 8) { sum_kwh += da.ac_det_kwh; ++sum_days_cnt; }
        if (m1 == 12 || m1 == 1 || m1 == 2) { win_kwh += da.ac_det_kwh; ++win_days_cnt; }
    }
    res.summer_daily_kwh = sum_days_cnt > 0 ? sum_kwh / sum_days_cnt : 0.0;
    res.winter_daily_kwh = win_days_cnt > 0 ? win_kwh / win_days_cnt : 0.0;

    // Annual year-by-year stats (for multi-year track record & empirical IAV)
    {
        struct YearAgg {
            int year = 0;
            int days = 0;
            double ghi_kwh_m2 = 0.0;
            double poa_kwh_m2 = 0.0;
            double ac_det_kwh = 0.0;
            double t_sum = 0.0;
            int t_cnt = 0;
            double t_min = 1e9;
            double t_max = -1e9;
        };
        std::map<int, YearAgg> ymap;
        for (const auto& da : daily_list) {
            int y = parseInt(da.date.size() >= 4 ? da.date.substr(0, 4) : "0", 0);
            auto& ya = ymap[y];
            ya.year = y;
            ya.days += 1;
            ya.ghi_kwh_m2 += da.ghi_kwh_m2;
            ya.ac_det_kwh += da.ac_det_kwh;
            const double dmean = da.t_sum / std::max(1, da.count);
            ya.t_sum += dmean;
            ya.t_cnt += 1;
            ya.t_min = std::min(ya.t_min, da.t_min);
            ya.t_max = std::max(ya.t_max, da.t_max);
        }
        for (const auto& ma : month_list) {
            int y = parseInt(ma.ym.size() >= 4 ? ma.ym.substr(0, 4) : "0", 0);
            auto it = ymap.find(y);
            if (it != ymap.end()) it->second.poa_kwh_m2 += ma.poa_kwh_m2;
        }
        for (const auto& [y, ya] : ymap) {
            AnnualYearStats ays;
            ays.year = ya.year;
            ays.days = ya.days;
            ays.is_full_year = (ya.days >= 330);
            ays.ghi_kwh_m2 = ya.ghi_kwh_m2;
            ays.poa_kwh_m2 = ya.poa_kwh_m2;
            ays.ac_det_kwh = ya.ac_det_kwh;
            ays.specific_yield = ya.ac_det_kwh / total_kwp;
            ays.pr_pct = (ya.poa_kwh_m2 > 0.0) ? (100.0 * ays.specific_yield / ya.poa_kwh_m2) : 0.0;
            ays.temp_mean_c = ya.t_cnt > 0 ? ya.t_sum / ya.t_cnt : 0.0;
            ays.temp_min_c = ya.t_min < 1e8 ? ya.t_min : 0.0;
            ays.temp_max_c = ya.t_max > -1e8 ? ya.t_max : 0.0;
            if (ays.is_full_year) res.num_full_years += 1;
            res.annual_years.push_back(std::move(ays));
        }
    }

    // Monthly climate & resource
    std::map<std::string, std::array<int, 4>> month_regimes; // clear, partly, overcast, snow
    for (const auto& da : daily_list) {
        const std::string ym = da.date.size() >= 7 ? da.date.substr(0, 7) : "";
        const double d_kt = da.day_count > 0 ? da.kt_sum / da.day_count : 0.0;
        auto& reg = month_regimes[ym];
        if (d_kt >= 0.55) reg[0] += 1;
        else if (d_kt >= 0.30) reg[1] += 1;
        else reg[2] += 1;
        if (da.has_snow) reg[3] += 1;
    }

    for (const auto& ma : month_list) {
        MonthlyTempStats mt;
        mt.month = ma.ym;
        mt.temp_min = ma.t_min;
        mt.temp_mean = ma.t_sum / std::max(1, ma.count);
        mt.temp_max = ma.t_max;
        mt.peak_cell_temp_c = ma.peak_cell > -1e8 ? ma.peak_cell : mt.temp_max;
        mt.thermal_eff_pct = ma.day_steps > 0 ? ma.thermal_eff_sum / ma.day_steps : 100.0;
        res.monthly_temp.push_back(mt);

        MonthlyResourceStats mr;
        mr.month = ma.ym;
        mr.direct_horiz_kwh_m2 = ma.direct_h_kwh_m2;
        mr.diffuse_kwh_m2 = ma.diffuse_kwh_m2;
        mr.clearsky_kwh_m2 = ma.clearsky_kwh_m2;
        mr.mean_kt = ma.day_steps > 0 ? ma.kt_sum / ma.day_steps : 0.0;
        mr.sunshine_hours = ma.sunshine_h;
        const auto& reg = month_regimes[ma.ym];
        mr.clear_days = reg[0];
        mr.partly_cloudy_days = reg[1];
        mr.overcast_days = reg[2];
        mr.snow_albedo_days = reg[3];
        res.monthly_resource.push_back(mr);
    }

    // Correlated AR(1) (Matern-1/2) Monte Carlo UQ
    const int mc = std::max(1, res.config.mc_samples);
    res.has_uq = (mc > 1);
    res.kwh_samples.resize(mc, 0.0);

    const double phi_s = std::exp(-dt / std::max(0.1, site.meta.solar_time_range_h));
    const double sig_s = std::sqrt(std::max(0.0, 1.0 - phi_s * phi_s));
    const double phi_t = std::exp(-dt / std::max(0.1, site.meta.temp_time_range_h));
    const double sig_t = std::sqrt(std::max(0.0, 1.0 - phi_t * phi_t));

    const size_t num_days = daily_list.size();
    std::vector<std::vector<double>> cum_mwh(num_days, std::vector<double>(mc, 0.0));
    std::vector<double> mc_solar_only(mc, 0.0);
    std::vector<double> mc_temp_only(mc, 0.0);

    std::mt19937_64 rng(res.config.mc_seed);
    std::normal_distribution<double> norm(0.0, 1.0);

    for (int s = 0; s < mc; ++s) {
        double z_s = norm(rng);
        double z_t = norm(rng);
        double total_kwh = 0.0;
        double total_s_only = 0.0;
        double total_t_only = 0.0;
        size_t cur_day = 0;
        std::string cur_date = extractDate(site.steps[0].timestamp_utc);

        for (size_t i = 0; i < N; ++i) {
            const auto& st = site.steps[i];
            const std::string d = extractDate(st.timestamp_utc);
            if (d != cur_date && cur_day + 1 < num_days) {
                cum_mwh[cur_day][s] = total_kwh / 1000.0;
                cur_date = d;
                ++cur_day;
            }

            z_s = phi_s * z_s + sig_s * norm(rng);
            z_t = phi_t * z_t + sig_t * norm(rng);

            const double t_pert = st.temp_c + z_t * st.temp_std_c;
            double s_scale = 1.0;
            if (st.ghi_wm2 > 1.0 && st.kt_std > 0.0) {
                const double rel_std =
                    (st.clearness_kt > 0.05) ? (st.kt_std / st.clearness_kt)
                                             : (st.solar_poa_std_wm2 / std::max(10.0, st.ghi_wm2));
                s_scale = std::max(0.0, 1.0 + z_s * std::clamp(rel_std, 0.0, 0.6));
            } else if (st.ghi_wm2 > 1.0 && st.solar_poa_std_wm2 > 0.0) {
                s_scale = std::max(0.0, 1.0 + z_s * (st.solar_poa_std_wm2 / std::max(10.0, st.ghi_wm2)));
            }

            const double step_s_only = det_ac_kw[i] * s_scale * dt;
            // Include irradiance-induced cell heating delta alongside ambient temp uncertainty
            const double dT_irr = (s_scale - 1.0) * (st.ghi_wm2 * 0.028);
            const double dT = (t_pert - st.temp_c) + dT_irr;
            const double t_factor = std::max(0.1, 1.0 + (res.config.temp_coeff_pct_per_c / 100.0) * dT);
            const double step_t_only = det_ac_kw[i] * t_factor * dt;
            double step_both = det_ac_unclipped_kw[i] * s_scale * t_factor;
            if (ac_max > 0.0 && step_both > ac_max) step_both = ac_max;

            total_kwh += step_both * dt;
            total_s_only += step_s_only;
            total_t_only += step_t_only;
        }
        if (cur_day < num_days) cum_mwh[cur_day][s] = total_kwh / 1000.0;
        res.kwh_samples[s] = total_kwh;
        mc_solar_only[s] = total_s_only;
        mc_temp_only[s] = total_t_only;
    }

    auto calcVar = [](const std::vector<double>& v) -> double {
        if (v.size() < 2) return 0.0;
        double mean = std::accumulate(v.begin(), v.end(), 0.0) / static_cast<double>(v.size());
        double ss = 0.0;
        for (double x : v) ss += (x - mean) * (x - mean);
        return ss / static_cast<double>(v.size() - 1);
    };
    const double var_s = calcVar(mc_solar_only);
    const double var_t = calcVar(mc_temp_only);
    const double var_tot = var_s + var_t;
    if (var_tot > 0.0) {
        res.variance_attr_solar_pct = 100.0 * var_s / var_tot;
        res.variance_attr_temp_pct = 100.0 * var_t / var_tot;
    } else {
        res.variance_attr_solar_pct = 100.0;
        res.variance_attr_temp_pct = 0.0;
    }

    // Multi-year normalization: when span >= 550 days, normalize all annual totals to per-year averages
    const double ann_div = res.is_multi_year ? res.years_spanned : 1.0;
    if (res.is_multi_year) {
        res.total_kwh_det /= ann_div;
        res.net_ac_kwh /= ann_div;
        res.nominal_poa_kwh /= ann_div;
        res.shadow_kwh /= ann_div;
        res.iam_kwh /= ann_div;
        res.thermal_kwh /= ann_div;
        res.system_kwh /= ann_div;
        res.inverter_eff_kwh /= ann_div;
        res.clipping_kwh /= ann_div;
        res.clipped_hours /= ann_div;
        res.sunshine_hours /= ann_div;
        res.total_ghi_kwh_m2 /= ann_div;
        res.total_poa_kwh_m2 /= ann_div;
        res.frost_hours /= ann_div;
        res.hdd18 /= ann_div;
        res.cdd18 /= ann_div;
        for (double& s : res.kwh_samples) s /= ann_div;
        for (double& pk : plane_det_kwh) pk /= ann_div;
        for (double& pk : plane_nom_poa_kwh) pk /= ann_div;
        for (double& pk : plane_shad_poa_kwh) pk /= ann_div;
    }

    std::vector<double> sorted_samples = res.kwh_samples;
    std::sort(sorted_samples.begin(), sorted_samples.end());
    const double mc_p10 = percentileSorted(sorted_samples, 90.0);
    const double mc_p50 = percentileSorted(sorted_samples, 50.0);
    const double mc_p90 = percentileSorted(sorted_samples, 10.0);
    res.kwh_mean = std::accumulate(sorted_samples.begin(), sorted_samples.end(), 0.0) / static_cast<double>(mc);
    res.kriging_spread_pct = mc_p50 > 0.0 ? 100.0 * (mc_p50 - mc_p90) / mc_p50 : 0.0;

    // Kriging std dev (%)
    double mc_var = 0.0;
    if (mc > 1 && res.kwh_mean > 0.0) {
        for (double s : sorted_samples) mc_var += (s - res.kwh_mean) * (s - res.kwh_mean);
        mc_var /= static_cast<double>(mc - 1);
    }
    res.sigma_kriging_pct = (res.kwh_mean > 0.0) ? (100.0 * std::sqrt(mc_var) / res.kwh_mean) : 0.0;

    // Empirical IAV from full historical years (>= 3 full years), else fallback
    std::vector<double> full_yr_kwh;
    for (const auto& ay : res.annual_years) {
        if (ay.is_full_year && ay.ac_det_kwh > 0.0) full_yr_kwh.push_back(ay.ac_det_kwh);
    }
    if (full_yr_kwh.size() >= 3) {
        res.iav_is_empirical = true;
        double y_mean = std::accumulate(full_yr_kwh.begin(), full_yr_kwh.end(), 0.0) / static_cast<double>(full_yr_kwh.size());
        double y_ss = 0.0;
        for (double yv : full_yr_kwh) y_ss += (yv - y_mean) * (yv - y_mean);
        double y_std = std::sqrt(y_ss / static_cast<double>(full_yr_kwh.size() - 1));
        res.sigma_iav_pct = (y_mean > 0.0) ? (100.0 * y_std / y_mean) : res.config.iav_fallback_pct;
    } else {
        res.iav_is_empirical = false;
        res.sigma_iav_pct = res.config.iav_fallback_pct;
    }

    res.sigma_data_pct = res.config.sigma_data_pct;
    res.sigma_model_pct = res.config.sigma_model_pct;
    res.sigma_deg_pct = res.config.sigma_deg_pct;
    // When MCP is active, sigma_kriging_pct already incorporates MCP RMSE; avoid double-counting sigma_data_pct.
    const double eff_data_pct =
        res.site_meta.mcp.applied ? 0.0 : res.sigma_data_pct;
    const double sigma_sys_1yr = std::sqrt(
        res.sigma_kriging_pct * res.sigma_kriging_pct +
        eff_data_pct * eff_data_pct +
        res.sigma_model_pct * res.sigma_model_pct);
    const double sigma_sys_life = std::sqrt(
        sigma_sys_1yr * sigma_sys_1yr +
        res.sigma_deg_pct * res.sigma_deg_pct);
    res.sigma_total_1yr_pct = std::sqrt(res.sigma_iav_pct * res.sigma_iav_pct + sigma_sys_1yr * sigma_sys_1yr);
    const double life_yrs_d = static_cast<double>(std::max(1, res.config.lifetime_years));
    res.sigma_total_life_pct = std::sqrt((res.sigma_iav_pct * res.sigma_iav_pct) / life_yrs_d + sigma_sys_life * sigma_sys_life);

    // Bankable P50 & Exceedance Quantiles (1-yr & Lifetime)
    res.kwh_p50 = (mc > 1) ? mc_p50 : res.total_kwh_det;
    const double s1 = res.sigma_total_1yr_pct / 100.0;
    const double sl = res.sigma_total_life_pct / 100.0;
    res.kwh_p10_1yr = res.kwh_p50 * (1.0 + 1.28155 * s1);
    res.kwh_p75_1yr = res.kwh_p50 * std::max(0.0, 1.0 - 0.67449 * s1);
    res.kwh_p90_1yr = res.kwh_p50 * std::max(0.0, 1.0 - 1.28155 * s1);
    res.kwh_p99_1yr = res.kwh_p50 * std::max(0.0, 1.0 - 2.32635 * s1);
    res.kwh_cvar95_1yr = res.kwh_p50 * std::max(0.0, 1.0 - 2.0627 * s1);
    res.kwh_p90_life = res.kwh_p50 * std::max(0.0, 1.0 - 1.28155 * sl);

    res.kwh_p10 = res.kwh_p10_1yr;
    res.kwh_p75 = res.kwh_p75_1yr;
    res.kwh_p90 = res.kwh_p90_1yr;
    res.kwh_p99 = res.kwh_p99_1yr;
    res.kwh_cvar95 = res.kwh_cvar95_1yr;
    (void)mc_p10;

    res.bankability_spread_pct = res.kwh_p50 > 0.0 ? 100.0 * (res.kwh_p50 - res.kwh_p90) / res.kwh_p50 : 0.0;
    res.specific_yield_p50 = res.kwh_p50 / total_kwp;
    res.specific_yield_p90 = res.kwh_p90 / total_kwp;
    const double eff_span_days = res.is_multi_year ? 365.25 : res.span_days;
    res.capacity_factor_pct = (eff_span_days > 0.0) ? 100.0 * res.kwh_p50 / (total_kwp * eff_span_days * 24.0) : 0.0;
    res.performance_ratio_pct = (res.nominal_poa_kwh > 0.0) ? 100.0 * res.net_ac_kwh / res.nominal_poa_kwh : 0.0;

    // Exceedance S-curve (full 1-yr bankable normal distribution)
    for (int k = 0; k <= 20; ++k) {
        double p = 100.0 * static_cast<double>(k) / 20.0;
        // Approximate inverse normal for exceedance probability p%
        double z = 0.0;
        if (k == 0) z = 3.0;
        else if (k == 20) z = -3.0;
        else {
            double q = 1.0 - p / 100.0;
            // Beasley-Springer-Moro / simple rational approx
            double t = std::sqrt(-2.0 * std::log(q < 0.5 ? q : 1.0 - q));
            double val = t - (2.515517 + 0.802853 * t + 0.010328 * t * t) /
                             (1.0 + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t);
            z = (q < 0.5) ? -val : val;
        }
        res.exceedance_x_kwh.push_back(std::max(0.0, res.kwh_p50 * (1.0 + z * s1)));
        res.exceedance_prob_pct.push_back(p);
    }

    // Cumulative fan chart (single-year or typical-year)
    const size_t n_worst = std::max<size_t>(1, static_cast<size_t>(std::ceil(0.05 * static_cast<double>(mc))));
    if (!res.is_multi_year) {
        for (size_t d = 0; d < num_days; ++d) {
            res.cumulative_dates.push_back(daily_list[d].date);
            auto& row = cum_mwh[d];
            std::sort(row.begin(), row.end());
            res.cumulative_p10_mwh.push_back(percentileSorted(row, 90.0));
            res.cumulative_p50_mwh.push_back(percentileSorted(row, 50.0));
            res.cumulative_p90_mwh.push_back(percentileSorted(row, 10.0));
            res.cumulative_cvar95_mwh.push_back(std::accumulate(row.begin(), row.begin() + n_worst, 0.0) / static_cast<double>(n_worst));
        }
    }

    // Timeseries (daily) & climatological aggregation when multi-year
    res.ts_mode = "daily";
    const double p50_scale = res.total_kwh_det > 0.0 ? res.kwh_p50 / res.total_kwh_det : 1.0;
    const double p10_ratio = res.total_kwh_det > 0.0 ? res.kwh_p10 / res.total_kwh_det : 1.0;
    const double p90_ratio = res.total_kwh_det > 0.0 ? res.kwh_p90 / res.total_kwh_det : 1.0;
    if (!res.is_multi_year) {
        for (const auto& da : daily_list) {
            res.ts_labels.push_back(da.date);
            const double mean_kw = da.ac_det_kwh / 24.0;
            res.ts_ac_mean_kw.push_back(mean_kw * p50_scale);
            res.ts_ac_p10_kw.push_back(mean_kw * p10_ratio);
            res.ts_ac_p90_kw.push_back(mean_kw * p90_ratio);
            res.ts_ac_peak_kw.push_back(da.ac_peak_kw);
        }
    } else {
        // Aggregate daily_temp_* and ts_ac_* into 365 calendar day-of-year bins (2025-MM-DD)
        struct DoyAgg {
            double t_min_min = 1e9, t_max_max = -1e9, t_mean_sum = 0.0, ac_sum = 0.0, ac_peak_max = 0.0;
            int cnt = 0;
        };
        std::map<std::string, DoyAgg> doy_map;
        for (const auto& da : daily_list) {
            if (da.date.size() < 10) continue;
            std::string mmdd = da.date.substr(5, 5);
            if (mmdd == "02-29") mmdd = "02-28";
            auto& d = doy_map[mmdd];
            d.t_min_min = std::min(d.t_min_min, da.t_min);
            d.t_max_max = std::max(d.t_max_max, da.t_max);
            d.t_mean_sum += da.t_sum / std::max(1, da.count);
            d.ac_sum += da.ac_det_kwh;
            d.ac_peak_max = std::max(d.ac_peak_max, da.ac_peak_kw);
            d.cnt += 1;
        }
        res.daily_dates.clear();
        res.daily_temp_min.clear();
        res.daily_temp_mean.clear();
        res.daily_temp_max.clear();
        double cum_mwh_p50 = 0.0;
        for (const auto& [mmdd, d] : doy_map) {
            std::string ref_date = "2025-" + mmdd;
            res.daily_dates.push_back(ref_date);
            res.daily_temp_min.push_back(d.t_min_min);
            res.daily_temp_mean.push_back(d.t_mean_sum / std::max(1, d.cnt));
            res.daily_temp_max.push_back(d.t_max_max);

            res.ts_labels.push_back(ref_date);
            const double mean_kwh = d.ac_sum / std::max(1, d.cnt);
            const double mean_kw = mean_kwh / 24.0;
            res.ts_ac_mean_kw.push_back(mean_kw * p50_scale);
            res.ts_ac_p10_kw.push_back(mean_kw * p10_ratio);
            res.ts_ac_p90_kw.push_back(mean_kw * p90_ratio);
            res.ts_ac_peak_kw.push_back(d.ac_peak_max);

            cum_mwh_p50 += (mean_kwh * p50_scale) / 1000.0;
            res.cumulative_dates.push_back(ref_date);
            res.cumulative_p50_mwh.push_back(cum_mwh_p50);
            res.cumulative_p10_mwh.push_back(cum_mwh_p50 * (p50_scale > 0 ? p10_ratio / p50_scale : 1.0));
            res.cumulative_p90_mwh.push_back(cum_mwh_p50 * (p50_scale > 0 ? p90_ratio / p50_scale : 1.0));
            res.cumulative_cvar95_mwh.push_back(cum_mwh_p50 * (res.kwh_p50 > 0 ? res.kwh_cvar95 / res.kwh_p50 : 1.0));
        }
    }

    // Monthly yield & summer/winter daily
    res.worst_month_kwh = 1e12;
    res.best_month_kwh = -1e12;
    if (!res.is_multi_year) {
        for (size_t idx = 0; idx < month_list.size(); ++idx) {
            const auto& ma = month_list[idx];
            MonthlyYieldStats my;
            my.month = ma.ym;
            my.ghi_kwh_m2 = ma.ghi_kwh_m2;
            my.poa_kwh_m2 = ma.poa_kwh_m2;
            my.ac_p50_kwh = ma.ac_det_kwh * p50_scale;
            my.ac_p10_kwh = ma.ac_det_kwh * p10_ratio;
            my.ac_p90_kwh = ma.ac_det_kwh * p90_ratio;
            my.specific_yield_p50 = my.ac_p50_kwh / total_kwp;
            my.pr_pct = ma.poa_kwh_m2 > 0.0 ? 100.0 * my.specific_yield_p50 / ma.poa_kwh_m2 : 0.0;
            my.temp_mean_c = res.monthly_temp[idx].temp_mean;
            my.peak_cell_c = res.monthly_temp[idx].peak_cell_temp_c;
            res.monthly_yield.push_back(my);

            if (my.ac_p50_kwh < res.worst_month_kwh) {
                res.worst_month_kwh = my.ac_p50_kwh;
                res.worst_month_label = ma.ym;
            }
            if (my.ac_p50_kwh > res.best_month_kwh) {
                res.best_month_kwh = my.ac_p50_kwh;
                res.best_month_label = ma.ym;
            }
        }
    } else {
        // Aggregate monthly_temp, monthly_resource, and monthly_yield into 12 calendar months (Jan..Dec)
        static const char* kMonNames[12] = {"Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
        struct ClimMon {
            int cnt = 0;
            double t_min = 1e9, t_max = -1e9, t_mean_sum = 0.0, peak_cell = -1e9, th_eff_sum = 0.0;
            double direct_h = 0.0, diffuse = 0.0, clearsky = 0.0, kt_sum = 0.0, sun_h = 0.0;
            double clear_d = 0.0, partly_d = 0.0, overcast_d = 0.0, snow_d = 0.0;
            double ghi = 0.0, poa = 0.0, ac_det = 0.0;
        };
        std::array<ClimMon, 12> cm{};
        for (size_t idx = 0; idx < month_list.size(); ++idx) {
            const auto& ma = month_list[idx];
            int m1 = parseInt(ma.ym.size() >= 7 ? ma.ym.substr(5, 2) : "1", 1);
            int mi = std::clamp(m1 - 1, 0, 11);
            auto& c = cm[mi];
            c.cnt += 1;
            const auto& mt = res.monthly_temp[idx];
            const auto& mr = res.monthly_resource[idx];
            c.t_min = std::min(c.t_min, mt.temp_min);
            c.t_max = std::max(c.t_max, mt.temp_max);
            c.t_mean_sum += mt.temp_mean;
            c.peak_cell = std::max(c.peak_cell, mt.peak_cell_temp_c);
            c.th_eff_sum += mt.thermal_eff_pct;
            c.direct_h += mr.direct_horiz_kwh_m2;
            c.diffuse += mr.diffuse_kwh_m2;
            c.clearsky += mr.clearsky_kwh_m2;
            c.kt_sum += mr.mean_kt;
            c.sun_h += mr.sunshine_hours;
            c.clear_d += mr.clear_days;
            c.partly_d += mr.partly_cloudy_days;
            c.overcast_d += mr.overcast_days;
            c.snow_d += mr.snow_albedo_days;
            c.ghi += ma.ghi_kwh_m2;
            c.poa += ma.poa_kwh_m2;
            c.ac_det += ma.ac_det_kwh;
        }
        res.monthly_temp.clear();
        res.monthly_resource.clear();
        for (int mi = 0; mi < 12; ++mi) {
            const auto& c = cm[mi];
            const double dcnt = static_cast<double>(std::max(1, c.cnt));
            MonthlyTempStats mt;
            mt.month = kMonNames[mi];
            mt.temp_min = c.cnt > 0 ? c.t_min : 0.0;
            mt.temp_mean = c.t_mean_sum / dcnt;
            mt.temp_max = c.cnt > 0 ? c.t_max : 0.0;
            mt.peak_cell_temp_c = c.cnt > 0 ? c.peak_cell : 0.0;
            mt.thermal_eff_pct = c.th_eff_sum / dcnt;
            res.monthly_temp.push_back(mt);

            MonthlyResourceStats mr;
            mr.month = kMonNames[mi];
            mr.direct_horiz_kwh_m2 = c.direct_h / dcnt;
            mr.diffuse_kwh_m2 = c.diffuse / dcnt;
            mr.clearsky_kwh_m2 = c.clearsky / dcnt;
            mr.mean_kt = c.kt_sum / dcnt;
            mr.sunshine_hours = c.sun_h / dcnt;
            mr.clear_days = static_cast<int>(std::round(c.clear_d / dcnt));
            mr.partly_cloudy_days = static_cast<int>(std::round(c.partly_d / dcnt));
            mr.overcast_days = static_cast<int>(std::round(c.overcast_d / dcnt));
            mr.snow_albedo_days = static_cast<int>(std::round(c.snow_d / dcnt));
            res.monthly_resource.push_back(mr);

            MonthlyYieldStats my;
            my.month = kMonNames[mi];
            my.ghi_kwh_m2 = c.ghi / dcnt;
            my.poa_kwh_m2 = c.poa / dcnt;
            my.ac_p50_kwh = (c.ac_det / dcnt) * p50_scale;
            my.ac_p10_kwh = (c.ac_det / dcnt) * p10_ratio;
            my.ac_p90_kwh = (c.ac_det / dcnt) * p90_ratio;
            my.specific_yield_p50 = my.ac_p50_kwh / total_kwp;
            my.pr_pct = my.poa_kwh_m2 > 0.0 ? 100.0 * my.specific_yield_p50 / my.poa_kwh_m2 : 0.0;
            my.temp_mean_c = mt.temp_mean;
            my.peak_cell_c = mt.peak_cell_temp_c;
            res.monthly_yield.push_back(my);

            if (my.ac_p50_kwh < res.worst_month_kwh) {
                res.worst_month_kwh = my.ac_p50_kwh;
                res.worst_month_label = my.month;
            }
            if (my.ac_p50_kwh > res.best_month_kwh) {
                res.best_month_kwh = my.ac_p50_kwh;
                res.best_month_label = my.month;
            }
        }
    }

    // 25-year degradation & CO2 (annualized if single-year > 365.25d; already annual if multi-year)
    const double annual_scale = (!res.is_multi_year && res.is_annual_eligible && res.span_days > 365.25) ? (365.25 / res.span_days) : 1.0;
    const double annual_p50 = res.kwh_p50 * annual_scale;
    const double annual_p90 = res.kwh_p90_life * annual_scale;
    const double deg = res.config.annual_degradation_pct / 100.0;
    for (int y = 0; y < res.config.lifetime_years; ++y) {
        const double f = std::pow(1.0 - deg, y);
        res.lifetime_mwh_p50 += (annual_p50 * f) / 1000.0;
        res.lifetime_mwh_p90 += (annual_p90 * f) / 1000.0;
    }
    res.co2_annual_tonnes = (annual_p50 * res.config.co2_kg_per_kwh) / 1000.0;
    res.lifetime_co2_tonnes = res.lifetime_mwh_p50 * res.config.co2_kg_per_kwh;

    // Multi-threaded 1D & 2D Sensitivity Sweeps
    for (int t = 0; t <= 90; t += 5) res.tilt_grid_deg.push_back(static_cast<double>(t));
    for (int a = 0; a < 360; a += 15) res.az_grid_deg.push_back(static_cast<double>(a));

    const size_t nT = res.tilt_grid_deg.size();
    const size_t nA = res.az_grid_deg.size();
    std::vector<std::vector<double>> grid_sy_p50(nT, std::vector<double>(nA, 0.0));
    std::vector<std::vector<double>> grid_sy_winter(nT, std::vector<double>(nA, 0.0));

    auto evalOrientation = [&](double tilt, double az, double& out_sy_p50, double& out_sy_winter) {
        PlaneConfig p{"Sweep", tilt, az, 1.0};
        double kwh = 0.0, w_kwh = 0.0;
        for (size_t i = 0; i < N; ++i) {
            const auto& st = site.steps[i];
            if (st.solar_elev_deg <= 0.0) continue;
            auto ps = simulatePlaneStep(
                st.ghi_wm2, st.dni_wm2, st.dhi_wm2, st.solar_elev_deg, st.solar_az_deg,
                st.albedo, st.temp_c, site.meta.svf, site.meta.horizon_deg_36,
                p, noct, res.config.temp_coeff_pct_per_c, res.config.iam_b0,
                dayOfYearFromSec(st.timestamp_sec));
            const double step_kwh = ps.dc_kw * sys_factor * inv_factor * dt;
            kwh += step_kwh;
            int m1 = extractMonth1To12(st.timestamp_utc);
            bool is_winter = (site.meta.lat_deg >= 0.0) ? (m1 == 12 || m1 == 1 || m1 == 2) : (m1 >= 6 && m1 <= 8);
            bool is_shoulder_win = (site.meta.lat_deg >= 0.0) ? (m1 == 11 || m1 == 3) : (m1 == 5 || m1 == 9);
            w_kwh += step_kwh * (is_winter ? 10.0 : (is_shoulder_win ? 2.0 : 0.0));
        }
        out_sy_p50 = kwh / ann_div;
        out_sy_winter = w_kwh / ann_div;
    };

    unsigned int n_threads = std::max(1u, std::thread::hardware_concurrency());
    n_threads = std::min<unsigned int>(n_threads, static_cast<unsigned int>(nT));
    std::vector<std::thread> workers;
    for (unsigned int th = 0; th < n_threads; ++th) {
        workers.emplace_back([&, th]() {
            for (size_t ti = th; ti < nT; ti += n_threads) {
                for (size_t ai = 0; ai < nA; ++ai) {
                    evalOrientation(res.tilt_grid_deg[ti], res.az_grid_deg[ai],
                                    grid_sy_p50[ti][ai], grid_sy_winter[ti][ai]);
                }
            }
        });
    }
    for (auto& w : workers) w.join();

    size_t best_ti = 0, best_ai = 0, best_w_ti = 0, best_w_ai = 0;
    double best_sy = -1.0, best_w_sy = -1.0;
    for (size_t ti = 0; ti < nT; ++ti) {
        for (size_t ai = 0; ai < nA; ++ai) {
            if (grid_sy_p50[ti][ai] > best_sy) {
                best_sy = grid_sy_p50[ti][ai];
                best_ti = ti;
                best_ai = ai;
            }
            if (grid_sy_winter[ti][ai] > best_w_sy) {
                best_w_sy = grid_sy_winter[ti][ai];
                best_w_ti = ti;
                best_w_ai = ai;
            }
        }
    }

    // 2-stage local refinement down to 1 deg resolution around coarse grid peak
    auto refinePeak = [&](double init_tilt, double init_az, bool winter_obj,
                          double& out_tilt, double& out_az, double& out_sy_p50) {
        auto wrapAz = [](double a) {
            double r = std::fmod(a, 360.0);
            return r < 0.0 ? r + 360.0 : r;
        };
        double cur_t = init_tilt;
        double cur_a = wrapAz(init_az);
        double cur_sy_p50 = 0.0;
        double best_score = -1.0;
        // Stage 1: +/-4 deg tilt (step 2), +/-12 deg azimuth (step 3)
        for (int dt_i = -4; dt_i <= 4; dt_i += 2) {
            double t = std::clamp(init_tilt + dt_i, 0.0, 90.0);
            for (int da_i = -12; da_i <= 12; da_i += 3) {
                double a = wrapAz(init_az + da_i);
                double sy_p50 = 0.0, sy_win = 0.0;
                evalOrientation(t, a, sy_p50, sy_win);
                double score = winter_obj ? sy_win : sy_p50;
                if (score > best_score) {
                    best_score = score;
                    cur_t = t;
                    cur_a = a;
                    cur_sy_p50 = sy_p50;
                }
            }
        }
        // Stage 2: +/-2 deg tilt (step 1), +/-3 deg azimuth (step 1)
        const double s1_t = cur_t;
        const double s1_a = cur_a;
        for (int dt_i = -2; dt_i <= 2; ++dt_i) {
            double t = std::clamp(s1_t + dt_i, 0.0, 90.0);
            for (int da_i = -3; da_i <= 3; ++da_i) {
                double a = wrapAz(s1_a + da_i);
                double sy_p50 = 0.0, sy_win = 0.0;
                evalOrientation(t, a, sy_p50, sy_win);
                double score = winter_obj ? sy_win : sy_p50;
                if (score > best_score) {
                    best_score = score;
                    cur_t = t;
                    cur_a = a;
                    cur_sy_p50 = sy_p50;
                }
            }
        }
        out_tilt = cur_t;
        out_az = cur_a;
        out_sy_p50 = cur_sy_p50;
    };

    double opt_t = res.tilt_grid_deg[best_ti], opt_a = res.az_grid_deg[best_ai], opt_sy = best_sy;
    refinePeak(opt_t, opt_a, false, opt_t, opt_a, opt_sy);
    best_sy = opt_sy;

    double win_t = res.tilt_grid_deg[best_w_ti], win_a = res.az_grid_deg[best_w_ai], win_sy = grid_sy_p50[best_w_ti][best_w_ai];
    refinePeak(win_t, win_a, true, win_t, win_a, win_sy);

    res.opt_p50 = {opt_t, opt_a, opt_sy};
    res.opt_p90 = {opt_t, opt_a, opt_sy * p90_ratio};
    res.opt_winter = {win_t, win_a, win_sy};

    res.grid_2d_pct_of_opt.resize(nT, std::vector<double>(nA, 0.0));
    for (size_t ti = 0; ti < nT; ++ti) {
        const double sy = grid_sy_p50[ti][best_ai];
        res.tilt_curve_opt_az_p50.push_back(sy);
        res.tilt_curve_opt_az_p10.push_back(sy * p10_ratio);
        res.tilt_curve_opt_az_p90.push_back(sy * p90_ratio);
        for (size_t ai = 0; ai < nA; ++ai) {
            res.grid_2d_pct_of_opt[ti][ai] = best_sy > 0.0 ? 100.0 * grid_sy_p50[ti][ai] / best_sy : 0.0;
        }
    }

    const std::vector<std::pair<std::string, size_t>> ref_az = {
        {"North (0°)", 0}, {"East (90°)", 6}, {"South (180°)", 12}, {"West (270°)", 18}
    };
    for (const auto& [lbl, aidx] : ref_az) {
        TiltRefCurve rc;
        rc.label = lbl;
        rc.azimuth_deg = res.az_grid_deg[aidx];
        for (size_t ti = 0; ti < nT; ++ti) rc.specific_yield_p50.push_back(grid_sy_p50[ti][aidx]);
        res.tilt_curve_ref_curves.push_back(std::move(rc));
    }

    // Plane results
    for (size_t p = 0; p < res.config.planes.size(); ++p) {
        const auto& pl = res.config.planes[p];
        PlaneResult pr;
        pr.name = pl.name;
        pr.tilt_deg = pl.tilt_deg;
        pr.azimuth_deg = pl.azimuth_deg;
        pr.rated_kwp = pl.rated_kwp;
        pr.kwh_p50 = plane_det_kwh[p] * p50_scale;
        pr.kwh_p90 = plane_det_kwh[p] * p90_ratio;
        pr.specific_yield_p50 = pl.rated_kwp > 0.0 ? pr.kwh_p50 / pl.rated_kwp : 0.0;
        pr.pct_of_optimal = best_sy > 0.0 ? 100.0 * pr.specific_yield_p50 / best_sy : 0.0;
        pr.shadow_loss_pct = plane_nom_poa_kwh[p] > 0.0
                                 ? 100.0 * (plane_nom_poa_kwh[p] - plane_shad_poa_kwh[p]) / plane_nom_poa_kwh[p]
                                 : 0.0;
        pr.share_of_total_pct = res.kwh_p50 > 0.0 ? 100.0 * pr.kwh_p50 / res.kwh_p50 : 0.0;
        res.planes_results.push_back(pr);
    }

    // House reference frame 4-side evaluation
    if (res.config.house_frame.enabled) {
        const double h_north = normalizeHouseNorthAzimuth(res.config.house_frame.north_azimuth_deg);
        double ref_tilt = 30.0;
        if (!res.config.planes.empty()) {
            double sum_t = 0.0;
            for (const auto& pl : res.config.planes) sum_t += pl.tilt_deg;
            ref_tilt = sum_t / static_cast<double>(res.config.planes.size());
        }
        struct SideDef { const char* label; double offset; };
        const SideDef defs[4] = {
            {"Ref S", 180.0},
            {"Ref E", 90.0},
            {"Ref W", 270.0},
            {"Ref N", 0.0},
        };
        for (const auto& sd : defs) {
            double az = std::fmod(h_north + sd.offset, 360.0);
            if (az < 0.0) az += 360.0;
            PlaneConfig hp{sd.label, ref_tilt, az, 1.0};
            double kwh = 0.0;
            for (size_t i = 0; i < N; ++i) {
                const auto& st = site.steps[i];
                if (st.solar_elev_deg <= 0.0) continue;
                auto ps = simulatePlaneStep(
                    st.ghi_wm2, st.dni_wm2, st.dhi_wm2,
                    st.solar_elev_deg, st.solar_az_deg, st.albedo, st.temp_c,
                    site.meta.svf, site.meta.horizon_deg_36, hp, noct,
                    res.config.temp_coeff_pct_per_c, res.config.iam_b0,
                    dayOfYearFromSec(st.timestamp_sec), st.wind_10m_ms);
                kwh += ps.dc_kw * sys_factor * inv_factor * dt;
            }
            kwh /= ann_div;
            const double p50_ratio_hf = res.total_kwh_det > 0.0 ? res.kwh_p50 / res.total_kwh_det : 1.0;
            double sy_p50 = kwh * p50_ratio_hf;
            double d_az = std::remainder(az - res.opt_p50.azimuth_deg, 360.0);
            HouseSideResult hsr;
            hsr.label = sd.label;
            hsr.azimuth_deg = az;
            hsr.tilt_deg = ref_tilt;
            hsr.specific_yield_p50 = sy_p50;
            hsr.pct_of_optimal = best_sy > 0.0 ? 100.0 * sy_p50 / best_sy : 0.0;
            hsr.delta_az_from_opt_deg = d_az;
            res.house_sides_results.push_back(std::move(hsr));
        }
    }

    // Hourly Load + Battery Dispatch
    if (res.config.economics.load.enabled) {
        const int tz_off = static_cast<int>(std::round(site.meta.lon_deg / 15.0));
        res.dispatch = runHourlyDispatch(
            site, det_ac_kw, res.config.economics.load, res.config.economics.battery,
            res.config.economics.export_enabled, tz_off, res.is_multi_year, ann_div);
    }

    // Discounted Economics
    if (res.config.economics.enabled) {
        const auto& ec = res.config.economics;
        const double pv_capex = total_kwp * ec.installed_cost_eur_per_kwp;
        res.battery_capex_eur = (ec.battery.capacity_kwh > 0.0) ? (ec.battery.capacity_kwh * ec.battery.cost_eur_per_kwh) : 0.0;
        res.capex_eur = pv_capex + res.battery_capex_eur;
        res.net_capex_eur = res.capex_eur * std::max(0.0, 1.0 - ec.subsidy_pct / 100.0);
        res.total_tax_credit_eur = res.net_capex_eur * std::clamp(ec.tax_credit_pct / 100.0, 0.0, 1.0);
        const int tc_years = std::max(1, ec.tax_credit_years);
        const double annual_tc = (ec.tax_credit_pct > 0.0) ? (res.total_tax_credit_eur / tc_years) : 0.0;

        const double sc = std::clamp(ec.self_consumption_pct / 100.0, 0.0, 1.0);
        const double fit_rate = ec.export_enabled ? ec.feed_in_tariff_eur_per_kwh : 0.0;
        const double blended_rate0 = sc * ec.electricity_price_eur_per_kwh + (1.0 - sc) * fit_rate;
        res.annual_om_eur = total_kwp * ec.om_eur_per_kwp_yr;
        const double inv_kw_ref = (ac_max > 0.0) ? ac_max : total_kwp;
        res.inverter_replacement_eur = (ec.inverter_replacement_year > 0) ? (inv_kw_ref * ec.inverter_replacement_eur_per_kw) : 0.0;
        const double batt_repl_eur = (res.battery_capex_eur > 0.0 && ec.battery.replacement_year > 0)
                                         ? (res.battery_capex_eur * ec.battery.replacement_cost_pct / 100.0)
                                         : 0.0;

        const double annual_p90_1yr = res.kwh_p90_1yr * annual_scale;
        double yr1_rev_p50 = annual_p50 * blended_rate0;
        double yr1_rev_p90 = annual_p90 * blended_rate0;
        double yr1_rev_p90_1yr = annual_p90_1yr * blended_rate0;
        if (res.dispatch.active && res.total_kwh_det > 1e-6) {
            const double p50_f = annual_p50 / res.total_kwh_det;
            const double p90_f = annual_p90 / res.total_kwh_det;
            const double p90_1yr_f = annual_p90_1yr / res.total_kwh_det;
            const double self_kwh = res.dispatch.annual_direct_pv_kwh + res.dispatch.annual_batt_discharge_kwh;
            const double exp_kwh = res.dispatch.annual_grid_export_kwh;
            const double base_rev = self_kwh * ec.electricity_price_eur_per_kwh + exp_kwh * fit_rate;
            yr1_rev_p50 = base_rev * p50_f;
            yr1_rev_p90 = base_rev * p90_f;
            yr1_rev_p90_1yr = base_rev * p90_1yr_f;
        }
        res.annual_savings_p50_eur = yr1_rev_p50 - res.annual_om_eur;
        res.annual_savings_p90_eur = yr1_rev_p90_1yr - res.annual_om_eur;

        const double r_disc = std::max(0.0, ec.discount_rate_pct / 100.0);
        const double r_esc = ec.tariff_escalation_pct / 100.0;
        const int L = std::max(1, res.config.lifetime_years);

        auto simFinancials = [&](double base_kwh, double base_yr1_rev, double net_cap, double ann_tc,
                                 double b_repl_eur, int b_repl_yr,
                                 double& out_lcoe, double& out_npv, double& out_irr,
                                 double& out_pb_simple, double& out_pb_disc, double& out_net_25yr,
                                 std::vector<double>* out_cum_cf) {
            double disc_cost = net_cap;
            double disc_kwh = 0.0;
            double npv = -net_cap;
            double cum_nom = -net_cap;
            double cum_disc = -net_cap;
            out_pb_simple = static_cast<double>(L);
            out_pb_disc = static_cast<double>(L);
            bool found_simple = false, found_disc = false;
            std::vector<double> cfs(L + 1, 0.0);
            cfs[0] = -net_cap;
            if (out_cum_cf) {
                out_cum_cf->clear();
                out_cum_cf->push_back(cum_nom);
            }
            for (int y = 1; y <= L; ++y) {
                const double kwh_y = base_kwh * std::pow(1.0 - deg, y - 1);
                const double rev_y = base_yr1_rev * std::pow(1.0 - deg, y - 1) * std::pow(1.0 + r_esc, y - 1);
                const double tc_y = (y <= tc_years) ? ann_tc : 0.0;
                const double inv_r = (ec.inverter_replacement_year == y) ? res.inverter_replacement_eur : 0.0;
                const double bat_r = (b_repl_yr == y) ? b_repl_eur : 0.0;
                const double repl_y = inv_r + bat_r;
                const double cf_y = rev_y + tc_y - res.annual_om_eur - repl_y;
                cfs[y] = cf_y;

                const double df = std::pow(1.0 + r_disc, y);
                disc_cost += (res.annual_om_eur + repl_y) / df;
                disc_kwh += kwh_y / df;
                npv += cf_y / df;

                const double prev_nom = cum_nom;
                const double prev_disc = cum_disc;
                cum_nom += cf_y;
                cum_disc += cf_y / df;
                if (!found_simple && cum_nom >= 0.0 && cf_y > 0.0) {
                    out_pb_simple = (y - 1) + (-prev_nom / cf_y);
                    found_simple = true;
                }
                if (!found_disc && cum_disc >= 0.0 && cf_y > 0.0) {
                    out_pb_disc = (y - 1) + (-prev_disc / (cf_y / df));
                    found_disc = true;
                }
                if (out_cum_cf) out_cum_cf->push_back(cum_nom);
            }
            out_lcoe = disc_kwh > 0.0 ? std::max(0.0, disc_cost) / disc_kwh : 0.0;
            out_npv = npv;
            out_net_25yr = cum_nom;

            auto npvAt = [&](double r) {
                double v = cfs[0];
                for (int y = 1; y <= L; ++y) v += cfs[y] / std::pow(1.0 + r, y);
                return v;
            };
            double lo = -0.80, hi = 5.00;
            if (npvAt(lo) > 0.0 && npvAt(hi) < 0.0) {
                for (int it = 0; it < 60; ++it) {
                    double mid = 0.5 * (lo + hi);
                    if (npvAt(mid) > 0.0) lo = mid;
                    else hi = mid;
                }
                out_irr = 100.0 * 0.5 * (lo + hi);
            } else if (npvAt(hi) >= 0.0) {
                out_irr = 100.0 * hi;
            } else if (npvAt(lo) <= 0.0) {
                out_irr = 100.0 * lo;
            } else {
                out_irr = 0.0;
            }
        };

        res.cashflow_years.clear();
        for (int y = 0; y <= L; ++y) res.cashflow_years.push_back(y);

        simFinancials(annual_p50, yr1_rev_p50, res.net_capex_eur, annual_tc,
                      batt_repl_eur, ec.battery.replacement_year,
                      res.lcoe_p50, res.npv_p50_eur, res.irr_p50_pct,
                      res.payback_years_p50, res.discounted_payback_p50_yr,
                      res.net_25yr_savings_p50_eur, &res.cum_cashflow_p50_eur);
        simFinancials(annual_p90, yr1_rev_p90, res.net_capex_eur, annual_tc,
                      batt_repl_eur, ec.battery.replacement_year,
                      res.lcoe_p90, res.npv_p90_eur, res.irr_p90_pct,
                      res.payback_years_p90, res.discounted_payback_p90_yr,
                      res.net_25yr_savings_p90_eur, &res.cum_cashflow_p90_eur);

        // Counterfactual PV-Only when battery > 0
        if (ec.battery.capacity_kwh > 0.0 && res.dispatch.active && res.total_kwh_det > 1e-6) {
            const int tz_off = static_cast<int>(std::round(site.meta.lon_deg / 15.0));
            BatteryConfig no_batt = ec.battery;
            no_batt.capacity_kwh = 0.0;
            auto pv_only_disp = runHourlyDispatch(
                site, det_ac_kw, ec.load, no_batt, ec.export_enabled, tz_off, res.is_multi_year, ann_div);
            res.dispatch.pv_only_self_consumption_pct = pv_only_disp.self_consumption_pct;
            res.dispatch.pv_only_autarky_pct = pv_only_disp.autarky_pct;

            const double p50_f = annual_p50 / res.total_kwh_det;
            const double pv_only_rev = (pv_only_disp.annual_direct_pv_kwh * ec.electricity_price_eur_per_kwh +
                                        pv_only_disp.annual_grid_export_kwh * fit_rate) * p50_f;
            const double pv_net_cap = pv_capex * std::max(0.0, 1.0 - ec.subsidy_pct / 100.0);
            const double pv_ann_tc = (ec.tax_credit_pct > 0.0) ? ((pv_net_cap * std::clamp(ec.tax_credit_pct / 100.0, 0.0, 1.0)) / tc_years) : 0.0;
            double dummy_lcoe = 0.0, dummy_dpb = 0.0, dummy_net = 0.0;
            simFinancials(annual_p50, pv_only_rev, pv_net_cap, pv_ann_tc,
                          0.0, 0, dummy_lcoe, res.dispatch.pv_only_npv_p50_eur,
                          res.dispatch.pv_only_irr_p50_pct, res.dispatch.pv_only_payback_p50_yr,
                          dummy_dpb, dummy_net, &res.dispatch.pv_only_cum_cashflow_p50_eur);
        }

        // 3-scenario Electricity Tariff Sensitivity (-20%, Base, +20%)
        {
            const std::pair<const char*, double> kScen[3] = {
                {"-20% Tariff", 0.80}, {"Base Tariff", 1.00}, {"+20% Tariff", 1.20}
            };
            for (const auto& [lbl, mult] : kScen) {
                const double t_buy = ec.electricity_price_eur_per_kwh * mult;
                double rev_sc = 0.0;
                if (res.dispatch.active && res.total_kwh_det > 1e-6) {
                    const double p50_f = annual_p50 / res.total_kwh_det;
                    const double self_kwh = res.dispatch.annual_direct_pv_kwh + res.dispatch.annual_batt_discharge_kwh;
                    rev_sc = (self_kwh * t_buy + res.dispatch.annual_grid_export_kwh * fit_rate) * p50_f;
                } else {
                    const double br = sc * t_buy + (1.0 - sc) * fit_rate;
                    rev_sc = annual_p50 * br;
                }
                TariffScenario ts;
                ts.label = lbl;
                ts.tariff_eur_per_kwh = t_buy;
                double dlcoe = 0.0, ddpb = 0.0, dnet = 0.0;
                simFinancials(annual_p50, rev_sc, res.net_capex_eur, annual_tc,
                              batt_repl_eur, ec.battery.replacement_year,
                              dlcoe, ts.npv_p50_eur, ts.irr_p50_pct, ts.payback_yr, ddpb, dnet, nullptr);
                res.sizing_sweep.tariff_scenarios.push_back(std::move(ts));
            }
        }

        // Local 2D PV (kWp) x Battery (kWh) Sizing Sweep & Marginal Gradients
        if (res.dispatch.active && res.total_kwh_det > 1e-6) {
            auto& sw = res.sizing_sweep;
            sw.active = true;
            const int offsets[] = {-4, -3, -2, -1, 0, 1, 2, 3, 4};
            for (int off : offsets) {
                double pv_v = std::max(1.0, std::round((total_kwp + off) * 10.0) / 10.0);
                if (sw.pv_grid_kwp.empty() || std::abs(sw.pv_grid_kwp.back() - pv_v) > 0.05) {
                    sw.pv_grid_kwp.push_back(pv_v);
                }
            }
            sw.batt_grid_kwh.push_back(0.0);
            for (int off : offsets) {
                double b_v = std::max(0.0, std::round((ec.battery.capacity_kwh + off) * 10.0) / 10.0);
                if (std::abs(b_v - sw.batt_grid_kwh.back()) > 0.05) {
                    sw.batt_grid_kwh.push_back(b_v);
                }
            }
            std::sort(sw.batt_grid_kwh.begin(), sw.batt_grid_kwh.end());
            sw.batt_grid_kwh.erase(std::unique(sw.batt_grid_kwh.begin(), sw.batt_grid_kwh.end(),
                                               [](double a, double b) { return std::abs(a - b) < 0.05; }),
                                   sw.batt_grid_kwh.end());

            const size_t nP = sw.pv_grid_kwp.size();
            const size_t nB = sw.batt_grid_kwh.size();
            sw.npv_grid_eur.assign(nP, std::vector<double>(nB, 0.0));
            sw.autarky_grid_pct.assign(nP, std::vector<double>(nB, 0.0));
            const int tz_off = static_cast<int>(std::round(site.meta.lon_deg / 15.0));
            const double p50_over_det = annual_p50 / res.total_kwh_det;

            unsigned int n_th = std::min<unsigned int>(std::max(1u, std::thread::hardware_concurrency()), static_cast<unsigned int>(nP));
            std::vector<std::thread> sw_workers;
            for (unsigned int th = 0; th < n_th; ++th) {
                sw_workers.emplace_back([&, th]() {
                    for (size_t pi = th; pi < nP; pi += n_th) {
                        const double pv_k = sw.pv_grid_kwp[pi];
                        const double scale_k = pv_k / total_kwp;
                        std::vector<double> scaled_ac(N, 0.0);
                        for (size_t i = 0; i < N; ++i) {
                            double v = det_ac_unclipped_kw[i] * scale_k;
                            if (ac_max > 0.0 && v > ac_max) v = ac_max;
                            scaled_ac[i] = v;
                        }
                        const double pv_cap_k = pv_k * ec.installed_cost_eur_per_kwp;
                        const double om_k = pv_k * ec.om_eur_per_kwp_yr;
                        const double inv_kw_k = (ac_max > 0.0) ? ac_max : pv_k;
                        const double inv_repl_k = (ec.inverter_replacement_year > 0) ? (inv_kw_k * ec.inverter_replacement_eur_per_kw) : 0.0;

                        for (size_t bi = 0; bi < nB; ++bi) {
                            const double b_k = sw.batt_grid_kwh[bi];
                            BatteryConfig b_cfg = ec.battery;
                            b_cfg.capacity_kwh = b_k;
                            auto disp_k = runHourlyDispatch(site, scaled_ac, ec.load, b_cfg, ec.export_enabled, tz_off, res.is_multi_year, ann_div);
                            sw.autarky_grid_pct[pi][bi] = disp_k.autarky_pct;

                            const double batt_cap_k = (b_k > 0.0) ? (b_k * ec.battery.cost_eur_per_kwh) : 0.0;
                            const double tot_cap_k = pv_cap_k + batt_cap_k;
                            const double net_cap_k = tot_cap_k * std::max(0.0, 1.0 - ec.subsidy_pct / 100.0);
                            const double ann_tc_k = (ec.tax_credit_pct > 0.0) ? ((net_cap_k * std::clamp(ec.tax_credit_pct / 100.0, 0.0, 1.0)) / tc_years) : 0.0;
                            const double b_repl_k = (batt_cap_k > 0.0 && ec.battery.replacement_year > 0) ? (batt_cap_k * ec.battery.replacement_cost_pct / 100.0) : 0.0;
                            const double rev_k = (disp_k.annual_direct_pv_kwh + disp_k.annual_batt_discharge_kwh) * ec.electricity_price_eur_per_kwh +
                                                 disp_k.annual_grid_export_kwh * fit_rate;
                            const double rev_p50_k = rev_k * p50_over_det;

                            double npv_k = -net_cap_k;
                            for (int y = 1; y <= L; ++y) {
                                const double rev_y = rev_p50_k * std::pow(1.0 - deg, y - 1) * std::pow(1.0 + r_esc, y - 1);
                                const double tc_y = (y <= tc_years) ? ann_tc_k : 0.0;
                                const double repl_y = ((ec.inverter_replacement_year == y) ? inv_repl_k : 0.0) +
                                                      ((ec.battery.replacement_year == y) ? b_repl_k : 0.0);
                                npv_k += (rev_y + tc_y - om_k - repl_y) / std::pow(1.0 + r_disc, y);
                            }
                            sw.npv_grid_eur[pi][bi] = npv_k;
                        }
                    }
                });
            }
            for (auto& w : sw_workers) w.join();

            sw.opt_npv_eur = -1e18;
            size_t sel_pi = 0, sel_bi = 0;
            for (size_t pi = 0; pi < nP; ++pi) {
                if (std::abs(sw.pv_grid_kwp[pi] - total_kwp) < std::abs(sw.pv_grid_kwp[sel_pi] - total_kwp)) sel_pi = pi;
                for (size_t bi = 0; bi < nB; ++bi) {
                    if (pi == 0 && std::abs(sw.batt_grid_kwh[bi] - ec.battery.capacity_kwh) < std::abs(sw.batt_grid_kwh[sel_bi] - ec.battery.capacity_kwh)) sel_bi = bi;
                    if (sw.npv_grid_eur[pi][bi] > sw.opt_npv_eur) {
                        sw.opt_npv_eur = sw.npv_grid_eur[pi][bi];
                        sw.opt_pv_kwp = sw.pv_grid_kwp[pi];
                        sw.opt_batt_kwh = sw.batt_grid_kwh[bi];
                    }
                }
            }
            if (nP >= 2) {
                size_t p_lo = sel_pi > 0 ? sel_pi - 1 : 0;
                size_t p_hi = sel_pi + 1 < nP ? sel_pi + 1 : nP - 1;
                double dp = sw.pv_grid_kwp[p_hi] - sw.pv_grid_kwp[p_lo];
                if (dp > 1e-6) sw.dnpv_dpv_eur_per_kwp = (sw.npv_grid_eur[p_hi][sel_bi] - sw.npv_grid_eur[p_lo][sel_bi]) / dp;
            }
            if (nB >= 2) {
                size_t b_lo = sel_bi > 0 ? sel_bi - 1 : 0;
                size_t b_hi = sel_bi + 1 < nB ? sel_bi + 1 : nB - 1;
                double db = sw.batt_grid_kwh[b_hi] - sw.batt_grid_kwh[b_lo];
                if (db > 1e-6) sw.dnpv_dbatt_eur_per_kwh = (sw.npv_grid_eur[sel_pi][b_hi] - sw.npv_grid_eur[sel_pi][b_lo]) / db;
            }
        }
    }

    return res;
}

bool writeSolarAnalysisJson(const std::string& path, const PvAnalysisResult& res, std::string* err) {
    std::filesystem::path p(path);
    if (p.has_parent_path()) {
        std::filesystem::create_directories(p.parent_path());
    }
    std::ofstream os(path);
    if (!os.is_open()) {
        if (err) *err = "Failed to open output JSON: " + path;
        return false;
    }

    os << std::fixed << std::setprecision(4);
    os << "{\n";

    // meta
    os << "  \"meta\": {\n";
    os << "    \"generated_utc\": \"" << jsonEscape(res.generated_utc) << "\",\n";
    os << "    \"start_date\": \"" << jsonEscape(res.start_date) << "\",\n";
    os << "    \"end_date\": \"" << jsonEscape(res.end_date) << "\",\n";
    os << "    \"span_days\": " << res.span_days << ",\n";
    os << "    \"is_annual_eligible\": " << (res.is_annual_eligible ? "true" : "false") << ",\n";
    os << "    \"is_multi_year\": " << (res.is_multi_year ? "true" : "false") << ",\n";
    os << "    \"num_full_years\": " << res.num_full_years << ",\n";
    os << "    \"years_spanned\": " << res.years_spanned << ",\n";
    os << "    \"timezone\": \"" << jsonEscape(res.site_meta.timezone) << "\",\n";
    os << "    \"step_hours\": " << res.step_hours << ",\n";
    os << "    \"lat_deg\": " << res.site_meta.lat_deg << ",\n";
    os << "    \"lon_deg\": " << res.site_meta.lon_deg << ",\n";
    os << "    \"elev_m\": " << res.site_meta.elev_m << ",\n";
    os << "    \"svf\": " << res.site_meta.svf << ",\n";
    os << "    \"horizon_deg_36\": ";
    writeDoubleArray(os, std::vector<double>(res.site_meta.horizon_deg_36.begin(), res.site_meta.horizon_deg_36.end()));
    os << ",\n";
    os << "    \"use_ground_sensors\": " << (res.site_meta.use_ground_sensors ? "true" : "false") << ",\n";
    os << "    \"mcp\": {\n";
    os << "      \"applied\": " << (res.site_meta.mcp.applied ? "true" : "false") << ",\n";
    os << "      \"mode\": \"" << jsonEscape(res.site_meta.mcp.mode) << "\",\n";
    os << "      \"warning\": \"" << jsonEscape(res.site_meta.mcp.warning) << "\",\n";
    os << "      \"archive_source\": \"" << jsonEscape(res.site_meta.mcp.archive_source) << "\",\n";
    os << "      \"archive_start_year\": " << res.site_meta.mcp.archive_start_year << ",\n";
    os << "      \"archive_end_year\": " << res.site_meta.mcp.archive_end_year << ",\n";
    os << "      \"missing_ghi_hours\": " << res.site_meta.mcp.missing_ghi_hours << ",\n";
    os << "      \"rate_limited\": " << (res.site_meta.mcp.rate_limited ? "true" : "false") << ",\n";
    os << "      \"ground_years\": " << res.site_meta.mcp.ground_years << ",\n";
    os << "      \"era5_years\": " << res.site_meta.mcp.era5_years << ",\n";
    os << "      \"overlap_days\": " << res.site_meta.mcp.overlap_days << ",\n";
    os << "      \"exact_overlap\": " << (res.site_meta.mcp.exact_overlap ? "true" : "false") << ",\n";
    os << "      \"ghi_r2\": " << res.site_meta.mcp.ghi_r2 << ",\n";
    os << "      \"temp_r2\": " << res.site_meta.mcp.temp_r2 << ",\n";
    os << "      \"ghi_bias_pct\": " << res.site_meta.mcp.ghi_bias_pct << ",\n";
    os << "      \"temp_bias_c\": " << res.site_meta.mcp.temp_bias_c << ",\n";
    os << "      \"ghi_rmse_pct\": " << res.site_meta.mcp.ghi_rmse_pct << "\n";
    os << "    }\n";
    os << "  },\n";

    // data_confidence
    os << "  \"data_confidence\": {\n";
    os << "    \"solar_kernel\": \"" << jsonEscape(res.site_meta.solar_kernel) << "\",\n";
    os << "    \"solar_range_km\": " << res.site_meta.solar_range_km << ",\n";
    os << "    \"solar_time_range_h\": " << res.site_meta.solar_time_range_h << ",\n";
    os << "    \"solar_nugget\": " << res.site_meta.solar_nugget << ",\n";
    os << "    \"solar_sill\": " << res.site_meta.solar_sill << ",\n";
    os << "    \"temp_kernel\": \"" << jsonEscape(res.site_meta.temp_kernel) << "\",\n";
    os << "    \"temp_range_km\": " << res.site_meta.temp_range_km << ",\n";
    os << "    \"temp_time_range_h\": " << res.site_meta.temp_time_range_h << ",\n";
    os << "    \"temp_nugget\": " << res.site_meta.temp_nugget << ",\n";
    os << "    \"temp_sill\": " << res.site_meta.temp_sill << ",\n";
    os << "    \"solar_sensor_backed_pct\": " << res.solar_sensor_backed_pct << ",\n";
    os << "    \"temp_sensor_backed_pct\": " << res.temp_sensor_backed_pct << ",\n";
    os << "    \"solar_mean_stations\": " << res.solar_mean_stations << ",\n";
    os << "    \"solar_nearest_km\": " << res.solar_nearest_km << ",\n";
    os << "    \"temp_mean_stations\": " << res.temp_mean_stations << ",\n";
    os << "    \"temp_nearest_km\": " << res.temp_nearest_km << "\n";
    os << "  },\n";

    // config
    os << "  \"config\": {\n";
    os << "    \"mounting_type\": \"" << jsonEscape(res.config.mounting_type) << "\",\n";
    os << "    \"effective_noct_c\": " << res.config.effectiveNoctC() << ",\n";
    os << "    \"temp_coeff_pct_per_c\": " << res.config.temp_coeff_pct_per_c << ",\n";
    os << "    \"iam_b0\": " << res.config.iam_b0 << ",\n";
    os << "    \"system_loss_pct\": " << res.config.system_loss_pct << ",\n";
    os << "    \"inverter_eff_pct\": " << res.config.inverter_eff_pct << ",\n";
    os << "    \"inverter_ac_max_kw\": " << res.config.inverter_ac_max_kw << ",\n";
    os << "    \"total_rated_kwp\": " << res.config.totalRatedKwp() << ",\n";
    os << "    \"ilr\": " << res.config.ilr() << ",\n";
    os << "    \"annual_degradation_pct\": " << res.config.annual_degradation_pct << ",\n";
    os << "    \"lifetime_years\": " << res.config.lifetime_years << ",\n";
    os << "    \"mc_seed\": " << res.config.mc_seed << ",\n";
    os << "    \"co2_kg_per_kwh\": " << res.config.co2_kg_per_kwh << ",\n";
    os << "    \"module_eff_pct\": " << res.config.module_eff_pct << ",\n";
    os << "    \"voc_temp_coeff_pct_per_c\": " << res.config.voc_temp_coeff_pct_per_c << ",\n";
    os << "    \"loss_soiling_pct\": " << res.config.loss_soiling_pct << ",\n";
    os << "    \"loss_mismatch_pct\": " << res.config.loss_mismatch_pct << ",\n";
    os << "    \"loss_wiring_pct\": " << res.config.loss_wiring_pct << ",\n";
    os << "    \"loss_lid_pct\": " << res.config.loss_lid_pct << ",\n";
    os << "    \"loss_availability_pct\": " << res.config.loss_availability_pct << ",\n";
    os << "    \"loss_other_pct\": " << res.config.loss_other_pct << ",\n";
    os << "    \"compass_map_radius_m\": " << std::clamp(res.config.compass_map_radius_m, 10.0, 250.0) << ",\n";
    os << "    \"planes\": [\n";
    for (size_t i = 0; i < res.config.planes.size(); ++i) {
        const auto& pl = res.config.planes[i];
        os << "      {\"name\": \"" << jsonEscape(pl.name) << "\", \"tilt_deg\": " << pl.tilt_deg
           << ", \"azimuth_deg\": " << pl.azimuth_deg << ", \"rated_kwp\": " << pl.rated_kwp << "}";
        os << (i + 1 < res.config.planes.size() ? ",\n" : "\n");
    }
    os << "    ],\n";
    os << "    \"economics\": {\n";
    os << "      \"enabled\": " << (res.config.economics.enabled ? "true" : "false") << ",\n";
    os << "      \"installed_cost_eur_per_kwp\": " << res.config.economics.installed_cost_eur_per_kwp << ",\n";
    os << "      \"electricity_price_eur_per_kwh\": " << res.config.economics.electricity_price_eur_per_kwh << ",\n";
    os << "      \"self_consumption_pct\": " << res.config.economics.self_consumption_pct << ",\n";
    os << "      \"feed_in_tariff_eur_per_kwh\": " << res.config.economics.feed_in_tariff_eur_per_kwh << ",\n";
    os << "      \"discount_rate_pct\": " << res.config.economics.discount_rate_pct << ",\n";
    os << "      \"om_eur_per_kwp_yr\": " << res.config.economics.om_eur_per_kwp_yr << ",\n";
    os << "      \"inverter_replacement_eur_per_kw\": " << res.config.economics.inverter_replacement_eur_per_kw << ",\n";
    os << "      \"inverter_replacement_year\": " << res.config.economics.inverter_replacement_year << ",\n";
    os << "      \"tariff_escalation_pct\": " << res.config.economics.tariff_escalation_pct << ",\n";
    os << "      \"subsidy_pct\": " << res.config.economics.subsidy_pct << ",\n";
    os << "      \"tax_credit_pct\": " << res.config.economics.tax_credit_pct << ",\n";
    os << "      \"tax_credit_years\": " << res.config.economics.tax_credit_years << ",\n";
    os << "      \"export_enabled\": " << (res.config.economics.export_enabled ? "true" : "false") << ",\n";
    os << "      \"battery_kwh\": " << res.config.economics.battery.capacity_kwh << ",\n";
    os << "      \"battery_cost_eur_per_kwh\": " << res.config.economics.battery.cost_eur_per_kwh << ",\n";
    os << "      \"load_enabled\": " << (res.config.economics.load.enabled ? "true" : "false") << "\n";
    os << "    },\n";
    {
        const double h_north = normalizeHouseNorthAzimuth(res.config.house_frame.north_azimuth_deg);
        const double h_offset = houseOffsetFromNorthDeg(h_north);
        auto wrap360 = [](double a) {
            double r = std::fmod(a, 360.0);
            return r < 0.0 ? r + 360.0 : r;
        };
        os << "    \"house_frame\": {\n";
        os << "      \"enabled\": " << (res.config.house_frame.enabled ? "true" : "false") << ",\n";
        os << "      \"center_lat_deg\": " << res.config.house_frame.center_lat_deg << ",\n";
        os << "      \"center_lon_deg\": " << res.config.house_frame.center_lon_deg << ",\n";
        os << "      \"north_azimuth_deg\": " << h_north << ",\n";
        os << "      \"offset_from_north_deg\": " << h_offset << ",\n";
        os << "      \"sides\": [\n";
        os << "        {\"label\": \"Ref N\", \"azimuth_deg\": " << wrap360(h_north) << "},\n";
        os << "        {\"label\": \"Ref E\", \"azimuth_deg\": " << wrap360(h_north + 90.0) << "},\n";
        os << "        {\"label\": \"Ref S\", \"azimuth_deg\": " << wrap360(h_north + 180.0) << "},\n";
        os << "        {\"label\": \"Ref W\", \"azimuth_deg\": " << wrap360(h_north + 270.0) << "}\n";
        os << "      ]\n";
        os << "    },\n";
        os << "    \"mcp\": {\n";
        os << "      \"enabled\": " << (res.config.mcp.enabled ? "true" : "false") << ",\n";
        os << "      \"ground_years\": " << res.config.mcp.ground_years << ",\n";
        os << "      \"era5_years\": " << res.config.mcp.era5_years << "\n";
        os << "    }\n";
    }
    os << "  },\n";

    // summary
    os << "  \"summary\": {\n";
    os << "    \"total_kwh_det\": " << res.total_kwh_det << ",\n";
    os << "    \"kwh_p10\": " << res.kwh_p10 << ",\n";
    os << "    \"kwh_p50\": " << res.kwh_p50 << ",\n";
    os << "    \"kwh_p75\": " << res.kwh_p75 << ",\n";
    os << "    \"kwh_p90\": " << res.kwh_p90 << ",\n";
    os << "    \"kwh_p99\": " << res.kwh_p99 << ",\n";
    os << "    \"kwh_mean\": " << res.kwh_mean << ",\n";
    os << "    \"kwh_cvar95\": " << res.kwh_cvar95 << ",\n";
    os << "    \"bankability_spread_pct\": " << res.bankability_spread_pct << ",\n";
    os << "    \"specific_yield_p50\": " << res.specific_yield_p50 << ",\n";
    os << "    \"specific_yield_p90\": " << res.specific_yield_p90 << ",\n";
    os << "    \"capacity_factor_pct\": " << res.capacity_factor_pct << ",\n";
    os << "    \"performance_ratio_pct\": " << res.performance_ratio_pct << ",\n";
    os << "    \"peak_ac_kw\": " << res.peak_ac_kw << ",\n";
    os << "    \"peak_dc_kw\": " << res.peak_dc_kw << ",\n";
    os << "    \"clipped_hours\": " << res.clipped_hours << ",\n";
    os << "    \"summer_daily_kwh\": " << res.summer_daily_kwh << ",\n";
    os << "    \"winter_daily_kwh\": " << res.winter_daily_kwh << ",\n";
    os << "    \"worst_month_label\": \"" << jsonEscape(res.worst_month_label) << "\",\n";
    os << "    \"worst_month_kwh\": " << res.worst_month_kwh << ",\n";
    os << "    \"best_month_label\": \"" << jsonEscape(res.best_month_label) << "\",\n";
    os << "    \"best_month_kwh\": " << res.best_month_kwh << ",\n";
    os << "    \"sunshine_hours\": " << res.sunshine_hours << ",\n";
    os << "    \"mean_daytime_kt\": " << res.mean_daytime_kt << ",\n";
    os << "    \"total_ghi_kwh_m2\": " << res.total_ghi_kwh_m2 << ",\n";
    os << "    \"total_poa_kwh_m2\": " << res.total_poa_kwh_m2 << ",\n";
    os << "    \"co2_annual_tonnes\": " << res.co2_annual_tonnes << ",\n";
    os << "    \"lifetime_mwh_p50\": " << res.lifetime_mwh_p50 << ",\n";
    os << "    \"lifetime_mwh_p90\": " << res.lifetime_mwh_p90 << ",\n";
    os << "    \"lifetime_co2_tonnes\": " << res.lifetime_co2_tonnes << ",\n";
    os << "    \"net_array_area_m2\": " << res.net_array_area_m2 << ",\n";
    os << "    \"gross_roof_area_m2\": " << res.gross_roof_area_m2 << "\n";
    os << "  },\n";

    // losses
    os << "  \"losses\": {\n";
    os << "    \"nominal_poa_kwh\": " << res.nominal_poa_kwh << ",\n";
    os << "    \"shadow_kwh\": " << res.shadow_kwh << ",\n";
    os << "    \"iam_kwh\": " << res.iam_kwh << ",\n";
    os << "    \"thermal_kwh\": " << res.thermal_kwh << ",\n";
    os << "    \"system_kwh\": " << res.system_kwh << ",\n";
    os << "    \"inverter_eff_kwh\": " << res.inverter_eff_kwh << ",\n";
    os << "    \"clipping_kwh\": " << res.clipping_kwh << ",\n";
    os << "    \"net_ac_kwh\": " << res.net_ac_kwh << "\n";
    os << "  },\n";

    // uq
    os << "  \"uq\": {\n";
    os << "    \"has_uq\": " << (res.has_uq ? "true" : "false") << ",\n";
    os << "    \"mc_samples\": " << res.kwh_samples.size() << ",\n";
    os << "    \"kwh_samples\": "; writeDoubleArray(os, res.kwh_samples, 2); os << ",\n";
    os << "    \"variance_attr_solar_pct\": " << res.variance_attr_solar_pct << ",\n";
    os << "    \"variance_attr_temp_pct\": " << res.variance_attr_temp_pct << ",\n";
    os << "    \"exceedance_x_kwh\": "; writeDoubleArray(os, res.exceedance_x_kwh, 2); os << ",\n";
    os << "    \"exceedance_prob_pct\": "; writeDoubleArray(os, res.exceedance_prob_pct, 2); os << ",\n";
    os << "    \"cumulative_dates\": "; writeStringArray(os, res.cumulative_dates); os << ",\n";
    os << "    \"cumulative_p10_mwh\": "; writeDoubleArray(os, res.cumulative_p10_mwh, 4); os << ",\n";
    os << "    \"cumulative_p50_mwh\": "; writeDoubleArray(os, res.cumulative_p50_mwh, 4); os << ",\n";
    os << "    \"cumulative_p90_mwh\": "; writeDoubleArray(os, res.cumulative_p90_mwh, 4); os << ",\n";
    os << "    \"cumulative_cvar95_mwh\": "; writeDoubleArray(os, res.cumulative_cvar95_mwh, 4); os << ",\n";
    os << "    \"iav_is_empirical\": " << (res.iav_is_empirical ? "true" : "false") << ",\n";
    os << "    \"sigma_iav_pct\": " << res.sigma_iav_pct << ",\n";
    os << "    \"sigma_kriging_pct\": " << res.sigma_kriging_pct << ",\n";
    os << "    \"sigma_data_pct\": " << res.sigma_data_pct << ",\n";
    os << "    \"sigma_model_pct\": " << res.sigma_model_pct << ",\n";
    os << "    \"sigma_deg_pct\": " << res.sigma_deg_pct << ",\n";
    os << "    \"sigma_total_1yr_pct\": " << res.sigma_total_1yr_pct << ",\n";
    os << "    \"sigma_total_life_pct\": " << res.sigma_total_life_pct << ",\n";
    os << "    \"kriging_spread_pct\": " << res.kriging_spread_pct << ",\n";
    os << "    \"kwh_p90_1yr\": " << res.kwh_p90_1yr << ",\n";
    os << "    \"kwh_p90_life\": " << res.kwh_p90_life << ",\n";
    os << "    \"annual_years\": [\n";
    for (size_t i = 0; i < res.annual_years.size(); ++i) {
        const auto& ay = res.annual_years[i];
        os << "      {\"year\": " << ay.year << ", \"days\": " << ay.days
           << ", \"is_full_year\": " << (ay.is_full_year ? "true" : "false")
           << ", \"ghi_kwh_m2\": " << ay.ghi_kwh_m2 << ", \"poa_kwh_m2\": " << ay.poa_kwh_m2
           << ", \"ac_det_kwh\": " << ay.ac_det_kwh << ", \"specific_yield\": " << ay.specific_yield
           << ", \"pr_pct\": " << ay.pr_pct << ", \"temp_mean_c\": " << ay.temp_mean_c
           << ", \"temp_min_c\": " << ay.temp_min_c << ", \"temp_max_c\": " << ay.temp_max_c << "}";
        os << (i + 1 < res.annual_years.size() ? ",\n" : "\n");
    }
    os << "    ]\n";
    os << "  },\n";

    // climate
    os << "  \"climate\": {\n";
    os << "    \"temp_min_c\": " << res.temp_min_c << ",\n";
    os << "    \"temp_min_date\": \"" << jsonEscape(res.temp_min_date) << "\",\n";
    os << "    \"temp_max_c\": " << res.temp_max_c << ",\n";
    os << "    \"temp_max_date\": \"" << jsonEscape(res.temp_max_date) << "\",\n";
    os << "    \"temp_mean_c\": " << res.temp_mean_c << ",\n";
    os << "    \"frost_hours\": " << res.frost_hours << ",\n";
    os << "    \"hdd18\": " << res.hdd18 << ",\n";
    os << "    \"cdd18\": " << res.cdd18 << ",\n";
    os << "    \"daily_dates\": "; writeStringArray(os, res.daily_dates); os << ",\n";
    os << "    \"daily_temp_min\": "; writeDoubleArray(os, res.daily_temp_min, 2); os << ",\n";
    os << "    \"daily_temp_mean\": "; writeDoubleArray(os, res.daily_temp_mean, 2); os << ",\n";
    os << "    \"daily_temp_max\": "; writeDoubleArray(os, res.daily_temp_max, 2); os << ",\n";
    os << "    \"monthly_temp\": [\n";
    for (size_t i = 0; i < res.monthly_temp.size(); ++i) {
        const auto& mt = res.monthly_temp[i];
        os << "      {\"month\": \"" << jsonEscape(mt.month) << "\", \"temp_min\": " << mt.temp_min
           << ", \"temp_mean\": " << mt.temp_mean << ", \"temp_max\": " << mt.temp_max
           << ", \"peak_cell_temp_c\": " << mt.peak_cell_temp_c
           << ", \"thermal_eff_pct\": " << mt.thermal_eff_pct << "}";
        os << (i + 1 < res.monthly_temp.size() ? ",\n" : "\n");
    }
    os << "    ],\n";
    os << "    \"monthly_resource\": [\n";
    for (size_t i = 0; i < res.monthly_resource.size(); ++i) {
        const auto& mr = res.monthly_resource[i];
        os << "      {\"month\": \"" << jsonEscape(mr.month) << "\", \"direct_horiz_kwh_m2\": " << mr.direct_horiz_kwh_m2
           << ", \"diffuse_kwh_m2\": " << mr.diffuse_kwh_m2 << ", \"clearsky_kwh_m2\": " << mr.clearsky_kwh_m2
           << ", \"mean_kt\": " << mr.mean_kt << ", \"sunshine_hours\": " << mr.sunshine_hours
           << ", \"clear_days\": " << mr.clear_days << ", \"partly_cloudy_days\": " << mr.partly_cloudy_days
           << ", \"overcast_days\": " << mr.overcast_days << ", \"snow_albedo_days\": " << mr.snow_albedo_days << "}";
        os << (i + 1 < res.monthly_resource.size() ? ",\n" : "\n");
    }
    os << "    ]\n";
    os << "  },\n";

    // planes_results
    os << "  \"planes_results\": [\n";
    for (size_t i = 0; i < res.planes_results.size(); ++i) {
        const auto& pr = res.planes_results[i];
        os << "    {\"name\": \"" << jsonEscape(pr.name) << "\", \"tilt_deg\": " << pr.tilt_deg
           << ", \"azimuth_deg\": " << pr.azimuth_deg << ", \"rated_kwp\": " << pr.rated_kwp
           << ", \"kwh_p50\": " << pr.kwh_p50 << ", \"kwh_p90\": " << pr.kwh_p90
           << ", \"specific_yield_p50\": " << pr.specific_yield_p50 << ", \"pct_of_optimal\": " << pr.pct_of_optimal
           << ", \"shadow_loss_pct\": " << pr.shadow_loss_pct << ", \"share_of_total_pct\": " << pr.share_of_total_pct << "}";
        os << (i + 1 < res.planes_results.size() ? ",\n" : "\n");
    }
    os << "  ],\n";

    // sensitivity
    os << "  \"sensitivity\": {\n";
    os << "    \"opt_p50\": {\"tilt_deg\": " << res.opt_p50.tilt_deg << ", \"azimuth_deg\": " << res.opt_p50.azimuth_deg << ", \"specific_yield\": " << res.opt_p50.specific_yield << "},\n";
    os << "    \"opt_p90\": {\"tilt_deg\": " << res.opt_p90.tilt_deg << ", \"azimuth_deg\": " << res.opt_p90.azimuth_deg << ", \"specific_yield\": " << res.opt_p90.specific_yield << "},\n";
    os << "    \"opt_winter\": {\"tilt_deg\": " << res.opt_winter.tilt_deg << ", \"azimuth_deg\": " << res.opt_winter.azimuth_deg << ", \"specific_yield\": " << res.opt_winter.specific_yield << "},\n";
    os << "    \"tilt_grid_deg\": "; writeDoubleArray(os, res.tilt_grid_deg, 1); os << ",\n";
    os << "    \"tilt_curve_opt_az_p10\": "; writeDoubleArray(os, res.tilt_curve_opt_az_p10, 2); os << ",\n";
    os << "    \"tilt_curve_opt_az_p50\": "; writeDoubleArray(os, res.tilt_curve_opt_az_p50, 2); os << ",\n";
    os << "    \"tilt_curve_opt_az_p90\": "; writeDoubleArray(os, res.tilt_curve_opt_az_p90, 2); os << ",\n";
    os << "    \"tilt_curve_ref_curves\": [\n";
    for (size_t i = 0; i < res.tilt_curve_ref_curves.size(); ++i) {
        const auto& rc = res.tilt_curve_ref_curves[i];
        os << "      {\"label\": \"" << jsonEscape(rc.label) << "\", \"azimuth_deg\": " << rc.azimuth_deg
           << ", \"specific_yield_p50\": "; writeDoubleArray(os, rc.specific_yield_p50, 2); os << "}";
        os << (i + 1 < res.tilt_curve_ref_curves.size() ? ",\n" : "\n");
    }
    os << "    ],\n";
    os << "    \"az_grid_deg\": "; writeDoubleArray(os, res.az_grid_deg, 1); os << ",\n";
    os << "    \"grid_2d_pct_of_opt\": [\n";
    for (size_t i = 0; i < res.grid_2d_pct_of_opt.size(); ++i) {
        os << "      "; writeDoubleArray(os, res.grid_2d_pct_of_opt[i], 2);
        os << (i + 1 < res.grid_2d_pct_of_opt.size() ? ",\n" : "\n");
    }
    os << "    ],\n";
    os << "    \"house_sides\": [\n";
    for (size_t i = 0; i < res.house_sides_results.size(); ++i) {
        const auto& hs = res.house_sides_results[i];
        os << "      {\"label\": \"" << jsonEscape(hs.label) << "\", \"azimuth_deg\": " << hs.azimuth_deg
           << ", \"tilt_deg\": " << hs.tilt_deg << ", \"specific_yield_p50\": " << hs.specific_yield_p50
           << ", \"pct_of_optimal\": " << hs.pct_of_optimal
           << ", \"delta_az_from_opt_deg\": " << hs.delta_az_from_opt_deg << "}";
        os << (i + 1 < res.house_sides_results.size() ? ",\n" : "\n");
    }
    os << "    ]\n";
    os << "  },\n";

    // timeseries
    os << "  \"timeseries\": {\n";
    os << "    \"mode\": \"" << jsonEscape(res.ts_mode) << "\",\n";
    os << "    \"labels\": "; writeStringArray(os, res.ts_labels); os << ",\n";
    os << "    \"ac_mean_kw\": "; writeDoubleArray(os, res.ts_ac_mean_kw, 4); os << ",\n";
    os << "    \"ac_p10_kw\": "; writeDoubleArray(os, res.ts_ac_p10_kw, 4); os << ",\n";
    os << "    \"ac_p90_kw\": "; writeDoubleArray(os, res.ts_ac_p90_kw, 4); os << ",\n";
    os << "    \"ac_peak_kw\": "; writeDoubleArray(os, res.ts_ac_peak_kw, 4); os << ",\n";
    os << "    \"monthly_yield\": [\n";
    for (size_t i = 0; i < res.monthly_yield.size(); ++i) {
        const auto& my = res.monthly_yield[i];
        os << "      {\"month\": \"" << jsonEscape(my.month) << "\", \"ghi_kwh_m2\": " << my.ghi_kwh_m2
           << ", \"poa_kwh_m2\": " << my.poa_kwh_m2 << ", \"ac_p10_kwh\": " << my.ac_p10_kwh
           << ", \"ac_p50_kwh\": " << my.ac_p50_kwh << ", \"ac_p90_kwh\": " << my.ac_p90_kwh
           << ", \"specific_yield_p50\": " << my.specific_yield_p50 << ", \"pr_pct\": " << my.pr_pct
           << ", \"temp_mean_c\": " << my.temp_mean_c << ", \"peak_cell_c\": " << my.peak_cell_c << "}";
        os << (i + 1 < res.monthly_yield.size() ? ",\n" : "\n");
    }
    os << "    ],\n";
    os << "    \"seasonal_diurnal_kw\": {\n";
    os << "      \"DJF\": "; writeDoubleArray(os, std::vector<double>(res.diurnal_djf.begin(), res.diurnal_djf.end()), 4); os << ",\n";
    os << "      \"MAM\": "; writeDoubleArray(os, std::vector<double>(res.diurnal_mam.begin(), res.diurnal_mam.end()), 4); os << ",\n";
    os << "      \"JJA\": "; writeDoubleArray(os, std::vector<double>(res.diurnal_jja.begin(), res.diurnal_jja.end()), 4); os << ",\n";
    os << "      \"SON\": "; writeDoubleArray(os, std::vector<double>(res.diurnal_son.begin(), res.diurnal_son.end()), 4); os << "\n";
    os << "    },\n";
    os << "    \"hour_month_heatmap_kw\": [\n";
    for (int m = 0; m < 12; ++m) {
        os << "      "; writeDoubleArray(os, std::vector<double>(res.hour_month_heatmap_kw[m].begin(), res.hour_month_heatmap_kw[m].end()), 4);
        os << (m + 1 < 12 ? ",\n" : "\n");
    }
    os << "    ],\n";
    std::vector<double> sp_az, sp_el, sp_ac;
    sp_az.reserve(res.sunpath_samples.size());
    sp_el.reserve(res.sunpath_samples.size());
    sp_ac.reserve(res.sunpath_samples.size());
    for (const auto& sp : res.sunpath_samples) {
        sp_az.push_back(sp.az_deg);
        sp_el.push_back(sp.elev_deg);
        sp_ac.push_back(sp.ac_kw);
    }
    os << "    \"sunpath_samples\": {\"az_deg\": "; writeDoubleArray(os, sp_az, 2);
    os << ", \"elev_deg\": "; writeDoubleArray(os, sp_el, 2);
    os << ", \"ac_kw\": "; writeDoubleArray(os, sp_ac, 4); os << "}\n";
    os << "  },\n";

    // economics
    os << "  \"economics\": {\n";
    os << "    \"enabled\": " << (res.config.economics.enabled ? "true" : "false") << ",\n";
    os << "    \"capex_eur\": " << res.capex_eur << ",\n";
    os << "    \"battery_capex_eur\": " << res.battery_capex_eur << ",\n";
    os << "    \"net_capex_eur\": " << res.net_capex_eur << ",\n";
    os << "    \"total_tax_credit_eur\": " << res.total_tax_credit_eur << ",\n";
    os << "    \"lcoe_p50\": " << res.lcoe_p50 << ",\n";
    os << "    \"lcoe_p90\": " << res.lcoe_p90 << ",\n";
    os << "    \"annual_savings_p50_eur\": " << res.annual_savings_p50_eur << ",\n";
    os << "    \"annual_savings_p90_eur\": " << res.annual_savings_p90_eur << ",\n";
    os << "    \"payback_years_p50\": " << res.payback_years_p50 << ",\n";
    os << "    \"payback_years_p90\": " << res.payback_years_p90 << ",\n";
    os << "    \"discounted_payback_p50_yr\": " << res.discounted_payback_p50_yr << ",\n";
    os << "    \"discounted_payback_p90_yr\": " << res.discounted_payback_p90_yr << ",\n";
    os << "    \"npv_p50_eur\": " << res.npv_p50_eur << ",\n";
    os << "    \"npv_p90_eur\": " << res.npv_p90_eur << ",\n";
    os << "    \"irr_p50_pct\": " << res.irr_p50_pct << ",\n";
    os << "    \"irr_p90_pct\": " << res.irr_p90_pct << ",\n";
    os << "    \"annual_om_eur\": " << res.annual_om_eur << ",\n";
    os << "    \"inverter_replacement_eur\": " << res.inverter_replacement_eur << ",\n";
    os << "    \"net_25yr_savings_p50_eur\": " << res.net_25yr_savings_p50_eur << ",\n";
    os << "    \"net_25yr_savings_p90_eur\": " << res.net_25yr_savings_p90_eur << ",\n";
    os << "    \"cashflow_years\": [";
    for (size_t i = 0; i < res.cashflow_years.size(); ++i) {
        if (i > 0) os << ", ";
        os << res.cashflow_years[i];
    }
    os << "],\n";
    os << "    \"cum_cashflow_p50_eur\": "; writeDoubleArray(os, res.cum_cashflow_p50_eur, 2); os << ",\n";
    os << "    \"cum_cashflow_p90_eur\": "; writeDoubleArray(os, res.cum_cashflow_p90_eur, 2); os << "\n";
    os << "  },\n";
    os << "  \"dispatch\": {\n";
    os << "    \"active\": " << (res.dispatch.active ? "true" : "false") << ",\n";
    os << "    \"annual_load_kwh\": " << res.dispatch.annual_load_kwh << ",\n";
    os << "    \"annual_direct_pv_kwh\": " << res.dispatch.annual_direct_pv_kwh << ",\n";
    os << "    \"annual_batt_charge_kwh\": " << res.dispatch.annual_batt_charge_kwh << ",\n";
    os << "    \"annual_batt_discharge_kwh\": " << res.dispatch.annual_batt_discharge_kwh << ",\n";
    os << "    \"annual_grid_import_kwh\": " << res.dispatch.annual_grid_import_kwh << ",\n";
    os << "    \"annual_grid_export_kwh\": " << res.dispatch.annual_grid_export_kwh << ",\n";
    os << "    \"self_consumption_pct\": " << res.dispatch.self_consumption_pct << ",\n";
    os << "    \"autarky_pct\": " << res.dispatch.autarky_pct << ",\n";
    os << "    \"batt_cycles_per_yr\": " << res.dispatch.batt_cycles_per_yr << ",\n";
    os << "    \"diurnal_load_kw\": "; writeDoubleArray(os, std::vector<double>(res.dispatch.diurnal_load_kw.begin(), res.dispatch.diurnal_load_kw.end()), 4); os << ",\n";
    os << "    \"pv_only_self_consumption_pct\": " << res.dispatch.pv_only_self_consumption_pct << ",\n";
    os << "    \"pv_only_autarky_pct\": " << res.dispatch.pv_only_autarky_pct << ",\n";
    os << "    \"pv_only_npv_p50_eur\": " << res.dispatch.pv_only_npv_p50_eur << ",\n";
    os << "    \"pv_only_irr_p50_pct\": " << res.dispatch.pv_only_irr_p50_pct << ",\n";
    os << "    \"pv_only_payback_p50_yr\": " << res.dispatch.pv_only_payback_p50_yr << ",\n";
    os << "    \"pv_only_cum_cashflow_p50_eur\": "; writeDoubleArray(os, res.dispatch.pv_only_cum_cashflow_p50_eur, 2); os << ",\n";
    os << "    \"monthly_balance\": [\n";
    for (size_t i = 0; i < res.dispatch.monthly_balance.size(); ++i) {
        const auto& mb = res.dispatch.monthly_balance[i];
        os << "      {\"month\": \"" << jsonEscape(mb.month) << "\", \"load_kwh\": " << mb.load_kwh
           << ", \"direct_pv_kwh\": " << mb.direct_pv_kwh << ", \"batt_discharge_kwh\": " << mb.batt_discharge_kwh
           << ", \"grid_import_kwh\": " << mb.grid_import_kwh << ", \"grid_export_kwh\": " << mb.grid_export_kwh << "}";
        os << (i + 1 < res.dispatch.monthly_balance.size() ? ",\n" : "\n");
    }
    os << "    ]\n";
    os << "  },\n";
    os << "  \"sizing_sweep\": {\n";
    os << "    \"active\": " << (res.sizing_sweep.active ? "true" : "false") << ",\n";
    os << "    \"pv_grid_kwp\": "; writeDoubleArray(os, res.sizing_sweep.pv_grid_kwp, 1); os << ",\n";
    os << "    \"batt_grid_kwh\": "; writeDoubleArray(os, res.sizing_sweep.batt_grid_kwh, 1); os << ",\n";
    os << "    \"npv_grid_eur\": [\n";
    for (size_t i = 0; i < res.sizing_sweep.npv_grid_eur.size(); ++i) {
        os << "      "; writeDoubleArray(os, res.sizing_sweep.npv_grid_eur[i], 1);
        os << (i + 1 < res.sizing_sweep.npv_grid_eur.size() ? ",\n" : "\n");
    }
    os << "    ],\n";
    os << "    \"autarky_grid_pct\": [\n";
    for (size_t i = 0; i < res.sizing_sweep.autarky_grid_pct.size(); ++i) {
        os << "      "; writeDoubleArray(os, res.sizing_sweep.autarky_grid_pct[i], 1);
        os << (i + 1 < res.sizing_sweep.autarky_grid_pct.size() ? ",\n" : "\n");
    }
    os << "    ],\n";
    os << "    \"opt_pv_kwp\": " << res.sizing_sweep.opt_pv_kwp << ",\n";
    os << "    \"opt_batt_kwh\": " << res.sizing_sweep.opt_batt_kwh << ",\n";
    os << "    \"opt_npv_eur\": " << res.sizing_sweep.opt_npv_eur << ",\n";
    os << "    \"dnpv_dpv_eur_per_kwp\": " << res.sizing_sweep.dnpv_dpv_eur_per_kwp << ",\n";
    os << "    \"dnpv_dbatt_eur_per_kwh\": " << res.sizing_sweep.dnpv_dbatt_eur_per_kwh << ",\n";
    os << "    \"tariff_scenarios\": [\n";
    for (size_t i = 0; i < res.sizing_sweep.tariff_scenarios.size(); ++i) {
        const auto& ts = res.sizing_sweep.tariff_scenarios[i];
        os << "      {\"label\": \"" << jsonEscape(ts.label) << "\", \"tariff_eur_per_kwh\": " << ts.tariff_eur_per_kwh
           << ", \"npv_p50_eur\": " << ts.npv_p50_eur << ", \"irr_p50_pct\": " << ts.irr_p50_pct
           << ", \"payback_yr\": " << ts.payback_yr << "}";
        os << (i + 1 < res.sizing_sweep.tariff_scenarios.size() ? ",\n" : "\n");
    }
    os << "    ]\n";
    os << "  }\n";

    os << "}\n";
    return true;
}

} // namespace pv
