#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

namespace pv {

struct PlaneConfig {
    std::string name;
    double tilt_deg = 30.0;
    double azimuth_deg = 180.0; // 0=N, 90=E, 180=S, 270=W
    double rated_kwp = 4.0;
};

struct BatteryConfig {
    double capacity_kwh = 0.0; // 0 = no battery
    double cost_eur_per_kwh = 350.0;
    double round_trip_eff_pct = 90.0;
    double dod_pct = 90.0;
    double max_power_kw = 0.0; // <=0 means auto 0.5C
    int replacement_year = 15; // 0 = disabled
    double replacement_cost_pct = 65.0;
};

struct LoadProfileConfig {
    bool enabled = false;
    double annual_kwh = 4500.0;
    std::array<double, 12> monthly_kwh{460, 400, 380, 330, 320, 340, 380, 370, 340, 360, 400, 420};
    std::array<double, 24> hourly_weights{
        0.020, 0.018, 0.016, 0.016, 0.018, 0.022,
        0.035, 0.055, 0.050, 0.035, 0.030, 0.030,
        0.035, 0.035, 0.030, 0.030, 0.035, 0.050,
        0.075, 0.090, 0.095, 0.085, 0.060, 0.035};
};

struct EconomicsConfig {
    bool enabled = false;
    double installed_cost_eur_per_kwp = 1400.0;
    double electricity_price_eur_per_kwh = 0.28;
    double self_consumption_pct = 45.0;
    double feed_in_tariff_eur_per_kwh = 0.08;
    bool export_enabled = true;
    double discount_rate_pct = 4.0;
    double om_eur_per_kwp_yr = 20.0;
    double inverter_replacement_eur_per_kw = 180.0;
    int inverter_replacement_year = 12; // 0 = disabled
    double tariff_escalation_pct = 2.0;
    double subsidy_pct = 0.0;
    double tax_credit_pct = 0.0; // opt-in tax credit (e.g., 50.0 for Italian Detrazione)
    int tax_credit_years = 10;   // e.g., 10 years
    double annual_load_kwh = 0.0; // optional; 0 = unspecified
    BatteryConfig battery;
    LoadProfileConfig load;
};

struct HouseFrameConfig {
    bool enabled = false;
    bool auto_select_best_side = false;
    double center_lat_deg = 0.0;
    double center_lon_deg = 0.0;
    double north_azimuth_deg = 0.0; // [0, 360), closest to 0 (North); E=+90, S=+180, W=+270
};

// Normalize any orthogonal house axis azimuth to the equivalent axis closest to True North ([315, 360) U [0, 45)).
double normalizeHouseNorthAzimuth(double any_axis_az_deg);
// Signed rotation offset from True North in [-45, +45) degrees.
double houseOffsetFromNorthDeg(double north_az_deg);

struct McpConfig {
    bool enabled = true;
    int ground_years = 1; // 0..5 (0 = skip ground sensors)
    int era5_years = 10;  // 0..30 (0 = skip ERA5)
};

struct McpDiagnostics {
    bool applied = false;
    std::string mode = "ground_only"; // mcp_calibrated, era5_uncalibrated, era5_only, ground_only, baseline_only
    std::string warning;
    std::string archive_source = "PVGIS-ERA5 (Copernicus C3S)";
    int archive_start_year = 0;
    int archive_end_year = 0;
    int missing_ghi_hours = 0;
    bool rate_limited = false;
    int ground_years = 0;
    int era5_years = 0;
    int overlap_days = 0;
    bool exact_overlap = false;
    double ghi_r2 = 0.0;
    double temp_r2 = 0.0;
    double ghi_bias_pct = 0.0;
    double temp_bias_c = 0.0;
    double ghi_rmse_pct = 0.0;
    std::array<double, 12> monthly_ghi_scale{1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    std::array<double, 12> monthly_temp_offset_c{};
};

struct PvSystemConfig {
    std::string mounting_type = "ventilated_roof"; // open_rack, ventilated_roof, flush_bipv, custom
    double noct_override_c = -1.0;                 // >0 overrides mounting_type NOCT
    double temp_coeff_pct_per_c = -0.35;
    double iam_b0 = 0.05;
    double system_loss_pct = 14.0;
    double inverter_eff_pct = 96.0;
    double inverter_ac_max_kw = 0.0; // <=0 means no clipping (auto-sized or unlimited)
    double annual_degradation_pct = 0.5;
    int lifetime_years = 25;
    int mc_samples = 500;
    uint64_t mc_seed = 42ULL;
    double co2_kg_per_kwh = 0.285;
    double module_eff_pct = 21.5;
    double voc_temp_coeff_pct_per_c = -0.27;
    double loss_soiling_pct = 2.0;
    double loss_mismatch_pct = 2.0;
    double loss_wiring_pct = 2.0;
    double loss_lid_pct = 1.5;
    double loss_availability_pct = 1.0;
    double loss_other_pct = 5.5;
    double iav_fallback_pct = 4.5;
    double sigma_data_pct = 2.5;
    double sigma_model_pct = 2.5;
    double sigma_deg_pct = 1.5;
    std::vector<PlaneConfig> planes;
    EconomicsConfig economics;
    HouseFrameConfig house_frame;
    McpConfig mcp;
    double compass_map_radius_m = 15.0;

    double effectiveNoctC() const;
    double totalRatedKwp() const;
    double ilr() const;
};

struct SiteTimestep {
    std::string timestamp_utc;
    int64_t timestamp_sec = 0;
    double ghi_wm2 = 0.0;
    double dni_wm2 = 0.0;
    double dhi_wm2 = 0.0;
    double ghi_clearsky_wm2 = 0.0;
    double clearness_kt = 0.0;
    double kt_std = 0.0;
    double solar_poa_std_wm2 = 0.0;
    double solar_elev_deg = 0.0;
    double solar_az_deg = 0.0;
    double beam_vis = 1.0;
    double albedo = 0.2;
    double wind_10m_ms = 1.0;
    int solar_n_stations = 0;
    double solar_nearest_km = 0.0;
    double temp_c = 15.0;
    double temp_std_c = 0.0;
    int temp_n_stations = 0;
    double temp_nearest_km = 0.0;
};

struct SiteMetadata {
    double lat_deg = 0.0;
    double lon_deg = 0.0;
    double elev_m = 0.0;
    double svf = 1.0;
    bool use_ground_sensors = true;
    std::array<double, 36> horizon_deg_36{};
    std::string timezone = "UTC";

    std::string solar_kernel = "Matern32";
    double solar_range_km = 30.0;
    double solar_time_range_h = 1.0;
    double solar_nugget = 0.0;
    double solar_sill = 0.2;

    std::string temp_kernel = "Matern32";
    double temp_range_km = 15.0;
    double temp_time_range_h = 12.0;
    double temp_nugget = 1.0;
    double temp_sill = 50.0;

    McpDiagnostics mcp;
};

struct SiteData {
    SiteMetadata meta;
    std::vector<SiteTimestep> steps;
    double step_hours = 0.25;
};

struct MonthlyTempStats {
    std::string month;
    double temp_min = 0.0;
    double temp_mean = 0.0;
    double temp_max = 0.0;
    double peak_cell_temp_c = 0.0;
    double thermal_eff_pct = 100.0;
};

struct MonthlyResourceStats {
    std::string month;
    double direct_horiz_kwh_m2 = 0.0;
    double diffuse_kwh_m2 = 0.0;
    double clearsky_kwh_m2 = 0.0;
    double mean_kt = 0.0;
    double sunshine_hours = 0.0;
    int clear_days = 0;
    int partly_cloudy_days = 0;
    int overcast_days = 0;
    int snow_albedo_days = 0;
};

struct PlaneResult {
    std::string name;
    double tilt_deg = 0.0;
    double azimuth_deg = 0.0;
    double rated_kwp = 0.0;
    double kwh_p50 = 0.0;
    double kwh_p90 = 0.0;
    double specific_yield_p50 = 0.0;
    double pct_of_optimal = 0.0;
    double shadow_loss_pct = 0.0;
    double share_of_total_pct = 0.0;
};

struct OptimalOrientation {
    double tilt_deg = 0.0;
    double azimuth_deg = 0.0;
    double specific_yield = 0.0;
};

struct HouseSideResult {
    std::string label; // "House S", "House E", "House W", "House N"
    double azimuth_deg = 0.0;
    double tilt_deg = 30.0;
    double specific_yield_p50 = 0.0;
    double pct_of_optimal = 0.0;
    double delta_az_from_opt_deg = 0.0;
};

struct TiltRefCurve {
    std::string label;
    double azimuth_deg = 0.0;
    std::vector<double> specific_yield_p50;
};

struct MonthlyYieldStats {
    std::string month;
    double ghi_kwh_m2 = 0.0;
    double poa_kwh_m2 = 0.0;
    double ac_p10_kwh = 0.0;
    double ac_p50_kwh = 0.0;
    double ac_p90_kwh = 0.0;
    double specific_yield_p50 = 0.0;
    double pr_pct = 0.0;
    double temp_mean_c = 0.0;
    double peak_cell_c = 0.0;
};

struct AnnualYearStats {
    int year = 0;
    int days = 0;
    bool is_full_year = false;
    double ghi_kwh_m2 = 0.0;
    double poa_kwh_m2 = 0.0;
    double ac_det_kwh = 0.0;
    double specific_yield = 0.0;
    double pr_pct = 0.0;
    double temp_mean_c = 0.0;
    double temp_min_c = 0.0;
    double temp_max_c = 0.0;
};

struct MonthlyEnergyBalance {
    std::string month;
    double load_kwh = 0.0;
    double direct_pv_kwh = 0.0;
    double batt_discharge_kwh = 0.0;
    double grid_import_kwh = 0.0;
    double grid_export_kwh = 0.0;
};

struct EnergyDispatchResult {
    bool active = false;
    double annual_load_kwh = 0.0;
    double annual_direct_pv_kwh = 0.0;
    double annual_batt_charge_kwh = 0.0;
    double annual_batt_discharge_kwh = 0.0;
    double annual_grid_import_kwh = 0.0;
    double annual_grid_export_kwh = 0.0;
    double self_consumption_pct = 0.0;
    double autarky_pct = 0.0;
    double batt_cycles_per_yr = 0.0;
    std::array<double, 24> diurnal_load_kw{};
    std::vector<MonthlyEnergyBalance> monthly_balance;

    // Counterfactual PV-Only (when battery > 0)
    double pv_only_self_consumption_pct = 0.0;
    double pv_only_autarky_pct = 0.0;
    double pv_only_npv_p50_eur = 0.0;
    double pv_only_irr_p50_pct = 0.0;
    double pv_only_payback_p50_yr = 0.0;
    std::vector<double> pv_only_cum_cashflow_p50_eur;
};

struct TariffScenario {
    std::string label;
    double tariff_eur_per_kwh = 0.0;
    double npv_p50_eur = 0.0;
    double irr_p50_pct = 0.0;
    double payback_yr = 0.0;
};

struct SizingSweepResult {
    bool active = false;
    std::vector<double> pv_grid_kwp;
    std::vector<double> batt_grid_kwh;
    std::vector<std::vector<double>> npv_grid_eur;
    std::vector<std::vector<double>> autarky_grid_pct;
    double opt_pv_kwp = 0.0;
    double opt_batt_kwh = 0.0;
    double opt_npv_eur = 0.0;
    double dnpv_dpv_eur_per_kwp = 0.0;
    double dnpv_dbatt_eur_per_kwh = 0.0;
    std::vector<TariffScenario> tariff_scenarios;
};

struct SunpathSample {
    double az_deg = 0.0;
    double elev_deg = 0.0;
    double ac_kw = 0.0;
};

struct PvAnalysisResult {
    // meta
    std::string generated_utc;
    std::string start_date;
    std::string end_date;
    double span_days = 0.0;
    bool is_annual_eligible = false;
    bool is_multi_year = false;
    int num_full_years = 0;
    double years_spanned = 1.0;
    SiteMetadata site_meta;
    double step_hours = 0.25;

    // data_confidence
    double solar_sensor_backed_pct = 0.0;
    double temp_sensor_backed_pct = 0.0;
    double solar_mean_stations = 0.0;
    double solar_nearest_km = 0.0;
    double temp_mean_stations = 0.0;
    double temp_nearest_km = 0.0;

    // config
    PvSystemConfig config;

    // summary
    double total_kwh_det = 0.0;
    double kwh_p10 = 0.0; // 90th percentile (upside)
    double kwh_p50 = 0.0; // 50th percentile (median)
    double kwh_p75 = 0.0; // 25th percentile
    double kwh_p90 = 0.0; // 10th percentile (bankable)
    double kwh_p99 = 0.0; // 1st percentile
    double kwh_mean = 0.0;
    double kwh_cvar95 = 0.0;
    double bankability_spread_pct = 0.0;
    double specific_yield_p50 = 0.0;
    double specific_yield_p90 = 0.0;
    double capacity_factor_pct = 0.0;
    double performance_ratio_pct = 0.0;
    double peak_ac_kw = 0.0;
    double peak_dc_kw = 0.0;
    double clipped_hours = 0.0;
    double summer_daily_kwh = 0.0;
    double winter_daily_kwh = 0.0;
    std::string worst_month_label;
    double worst_month_kwh = 0.0;
    std::string best_month_label;
    double best_month_kwh = 0.0;
    double sunshine_hours = 0.0;
    double mean_daytime_kt = 0.0;
    double total_ghi_kwh_m2 = 0.0;
    double total_poa_kwh_m2 = 0.0;
    double co2_annual_tonnes = 0.0;
    double lifetime_mwh_p50 = 0.0;
    double lifetime_mwh_p90 = 0.0;
    double lifetime_co2_tonnes = 0.0;

    // losses
    double nominal_poa_kwh = 0.0;
    double shadow_kwh = 0.0;
    double iam_kwh = 0.0;
    double thermal_kwh = 0.0;
    double system_kwh = 0.0;
    double inverter_eff_kwh = 0.0;
    double clipping_kwh = 0.0;
    double net_ac_kwh = 0.0;

    // uq & bankability
    bool has_uq = false;
    std::vector<double> kwh_samples;
    double variance_attr_solar_pct = 0.0;
    double variance_attr_temp_pct = 0.0;
    std::vector<double> exceedance_x_kwh;
    std::vector<double> exceedance_prob_pct;
    std::vector<std::string> cumulative_dates;
    std::vector<double> cumulative_p10_mwh;
    std::vector<double> cumulative_p50_mwh;
    std::vector<double> cumulative_p90_mwh;
    std::vector<double> cumulative_cvar95_mwh;
    std::vector<AnnualYearStats> annual_years;
    bool iav_is_empirical = false;
    double sigma_iav_pct = 0.0;
    double sigma_kriging_pct = 0.0;
    double sigma_data_pct = 0.0;
    double sigma_model_pct = 0.0;
    double sigma_deg_pct = 0.0;
    double sigma_total_1yr_pct = 0.0;
    double sigma_total_life_pct = 0.0;
    double kriging_spread_pct = 0.0;
    double kwh_p90_1yr = 0.0;
    double kwh_p90_life = 0.0;
    double kwh_p10_1yr = 0.0;
    double kwh_p75_1yr = 0.0;
    double kwh_p99_1yr = 0.0;
    double kwh_cvar95_1yr = 0.0;
    double net_array_area_m2 = 0.0;
    double gross_roof_area_m2 = 0.0;

    // climate
    double temp_min_c = 0.0;
    std::string temp_min_date;
    double temp_max_c = 0.0;
    std::string temp_max_date;
    double temp_mean_c = 0.0;
    double frost_hours = 0.0;
    double hdd18 = 0.0;
    double cdd18 = 0.0;
    std::vector<std::string> daily_dates;
    std::vector<double> daily_temp_min;
    std::vector<double> daily_temp_mean;
    std::vector<double> daily_temp_max;
    std::vector<MonthlyTempStats> monthly_temp;
    std::vector<MonthlyResourceStats> monthly_resource;

    // planes_results
    std::vector<PlaneResult> planes_results;
    std::vector<HouseSideResult> house_sides_results;

    // sensitivity
    OptimalOrientation opt_p50;
    OptimalOrientation opt_p90;
    OptimalOrientation opt_winter;
    std::vector<double> tilt_grid_deg;
    std::vector<double> tilt_curve_opt_az_p10;
    std::vector<double> tilt_curve_opt_az_p50;
    std::vector<double> tilt_curve_opt_az_p90;
    std::vector<TiltRefCurve> tilt_curve_ref_curves;
    std::vector<double> az_grid_deg;
    std::vector<std::vector<double>> grid_2d_pct_of_opt;

    // timeseries
    std::string ts_mode = "daily";
    std::vector<std::string> ts_labels;
    std::vector<double> ts_ac_mean_kw;
    std::vector<double> ts_ac_p10_kw;
    std::vector<double> ts_ac_p90_kw;
    std::vector<double> ts_ac_peak_kw;
    std::vector<MonthlyYieldStats> monthly_yield;
    std::array<double, 24> diurnal_djf{};
    std::array<double, 24> diurnal_mam{};
    std::array<double, 24> diurnal_jja{};
    std::array<double, 24> diurnal_son{};
    std::array<std::array<double, 24>, 12> hour_month_heatmap_kw{};
    std::vector<SunpathSample> sunpath_samples;

    // economics
    double capex_eur = 0.0;
    double battery_capex_eur = 0.0;
    double net_capex_eur = 0.0;
    double total_tax_credit_eur = 0.0;
    double lcoe_p50 = 0.0;
    double lcoe_p90 = 0.0;
    double annual_savings_p50_eur = 0.0;
    double annual_savings_p90_eur = 0.0;
    double payback_years_p50 = 0.0;
    double payback_years_p90 = 0.0;
    double discounted_payback_p50_yr = 0.0;
    double discounted_payback_p90_yr = 0.0;
    double npv_p50_eur = 0.0;
    double npv_p90_eur = 0.0;
    double irr_p50_pct = 0.0;
    double irr_p90_pct = 0.0;
    double annual_om_eur = 0.0;
    double inverter_replacement_eur = 0.0;
    double net_25yr_savings_p50_eur = 0.0;
    double net_25yr_savings_p90_eur = 0.0;
    std::vector<int> cashflow_years;
    std::vector<double> cum_cashflow_p50_eur;
    std::vector<double> cum_cashflow_p90_eur;
    EnergyDispatchResult dispatch;
    SizingSweepResult sizing_sweep;
};

// Load a site_*.csv exported by Earth into SiteData
bool loadSiteCsv(const std::string& path, SiteData& out, std::string* err = nullptr);

// Config persistence (.cache/solar_defaults.cfg)
bool loadSolarDefaults(const std::string& path, PvSystemConfig& cfg);
bool saveSolarDefaults(const std::string& path, const PvSystemConfig& cfg);

// Run full PV simulation, Monte Carlo UQ, 1D/2D sensitivity sweeps, climate & economics
PvAnalysisResult runPvAnalysis(const SiteData& site, const PvSystemConfig& cfg);

// Serialize PvAnalysisResult to JSON matching the shared analysis_results.json schema
bool writeSolarAnalysisJson(const std::string& path, const PvAnalysisResult& res, std::string* err = nullptr);

} // namespace pv
