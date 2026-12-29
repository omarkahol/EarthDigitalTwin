#include "solar_pv_analysis.hpp"
#include "solar_mcp.hpp"
#include "camera.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>

#define TEST_ASSERT(cond) \
    do { \
        if (!(cond)) { \
            std::cerr << "ASSERTION FAILED at line " << __LINE__ << ": " #cond "\n"; \
            std::exit(1); \
        } \
    } while (0)

namespace {

pv::SiteData makeSyntheticSite(double lat_deg, double horizon_elev_deg = 0.0) {
    pv::SiteData site;
    site.meta.lat_deg = lat_deg;
    site.meta.lon_deg = 12.5;
    site.meta.elev_m = 100.0;
    site.meta.svf = 0.98;
    site.meta.horizon_deg_36.fill(horizon_elev_deg);
    site.meta.solar_time_range_h = 1.0;
    site.meta.temp_time_range_h = 12.0;
    site.step_hours = 1.0;

    // Generate 30 days (15 in Jan, 15 in Jul) of synthetic hourly data
    const int days[] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
    for (int m = 0; m < 2; ++m) {
        const std::string month_str = (m == 0) ? "2026-01" : "2026-07";
        for (int d : days) {
            for (int h = 0; h < 24; ++h) {
                pv::SiteTimestep st;
                char buf[32];
                std::snprintf(buf, sizeof(buf), "%s-%02dT%02d:00:00Z", month_str.c_str(), d, h);
                st.timestamp_utc = buf;
                st.timestamp_sec = 1767225600LL + (m * 180 + d) * 86400LL + h * 3600LL;
                st.temp_c = (m == 0 ? 5.0 : 25.0) + 5.0 * std::sin((h - 6) * 3.14159 / 12.0);
                st.temp_std_c = 1.5;
                st.albedo = 0.2;

                // Simple solar arc: peak at solar noon (h=12)
                double elev = 0.0;
                double az = 180.0;
                if (h >= 6 && h <= 18) {
                    double frac = std::sin((h - 6) * 3.14159265 / 12.0);
                    double max_el = (lat_deg >= 0.0) ? (m == 0 ? 25.0 : 65.0) : (m == 0 ? 65.0 : 25.0);
                    elev = max_el * frac;
                    if (lat_deg >= 0.0) {
                        az = 90.0 + (h - 6) * 15.0; // E -> S (180) -> W
                    } else {
                        az = 90.0 - (h - 6) * 15.0; // E -> N (0) -> W
                        if (az < 0.0) az += 360.0;
                    }
                } else {
                    elev = -10.0;
                }
                st.solar_elev_deg = elev;
                st.solar_az_deg = az;
                if (elev > 0.0) {
                    double sin_e = std::sin(elev * 3.14159265 / 180.0);
                    st.dni_wm2 = 750.0 * sin_e;
                    st.dhi_wm2 = 120.0 * sin_e;
                    st.ghi_wm2 = st.dni_wm2 * sin_e + st.dhi_wm2;
                    st.clearness_kt = 0.65;
                    st.solar_poa_std_wm2 = 60.0;
                }
                site.steps.push_back(st);
            }
        }
    }
    return site;
}

} // namespace

int main() {
    // 1. Physics: NOCT mounting & horizon shading
    {
        auto site_clear = makeSyntheticSite(45.0, 0.0);
        auto site_shaded = makeSyntheticSite(45.0, 20.0);

        pv::PvSystemConfig cfg;
        cfg.planes = {{"South", 30.0, 180.0, 4.0}};
        cfg.mc_samples = 20;

        cfg.mounting_type = "open_rack";
        auto r_open = pv::runPvAnalysis(site_clear, cfg);
        cfg.mounting_type = "flush_bipv";
        auto r_bipv = pv::runPvAnalysis(site_clear, cfg);
        TEST_ASSERT(r_open.total_kwh_det > r_bipv.total_kwh_det);

        auto r_shaded = pv::runPvAnalysis(site_shaded, cfg);
        TEST_ASSERT(r_shaded.shadow_kwh > r_bipv.shadow_kwh);
        TEST_ASSERT(r_shaded.total_kwh_det < r_bipv.total_kwh_det);
        std::cout << "[PASS] PV physics: NOCT mounting & 36-sector horizon shading\n";
    }

    // 2. Multi-plane clipping & UQ ordering
    {
        auto site = makeSyntheticSite(45.0, 0.0);
        pv::PvSystemConfig cfg;
        cfg.planes = {{"South", 32.0, 180.0, 4.5}, {"West", 25.0, 270.0, 2.0}};
        cfg.mc_samples = 100;

        cfg.inverter_ac_max_kw = 0.0;
        auto r_unclipped = pv::runPvAnalysis(site, cfg);

        cfg.inverter_ac_max_kw = 2.5;
        auto r_clipped = pv::runPvAnalysis(site, cfg);

        TEST_ASSERT(r_clipped.clipping_kwh > 0.0);
        TEST_ASSERT(r_clipped.clipped_hours > 0.0);
        TEST_ASSERT(r_clipped.net_ac_kwh < r_unclipped.net_ac_kwh);

        TEST_ASSERT(r_clipped.kwh_p10 >= r_clipped.kwh_p50);
        TEST_ASSERT(r_clipped.kwh_p50 >= r_clipped.kwh_p75);
        TEST_ASSERT(r_clipped.kwh_p75 >= r_clipped.kwh_p90);
        TEST_ASSERT(r_clipped.kwh_p90 >= r_clipped.kwh_cvar95);
        TEST_ASSERT(r_clipped.kwh_p90 >= r_clipped.kwh_p99);
        TEST_ASSERT(std::abs((r_clipped.variance_attr_solar_pct + r_clipped.variance_attr_temp_pct) - 100.0) < 1e-3);
        std::cout << "[PASS] Multi-plane clipping & UQ quantile ordering\n";
    }

    // 3. Southern Hemisphere optimal azimuth (~0 deg North)
    {
        auto site_sh = makeSyntheticSite(-33.9, 0.0);
        pv::PvSystemConfig cfg;
        cfg.planes = {{"North", 30.0, 0.0, 4.0}};
        cfg.mc_samples = 20;
        auto r_sh = pv::runPvAnalysis(site_sh, cfg);
        TEST_ASSERT(r_sh.opt_p50.azimuth_deg <= 15.0 || r_sh.opt_p50.azimuth_deg >= 345.0);
        std::cout << "[PASS] Southern Hemisphere optimal azimuth (" << r_sh.opt_p50.azimuth_deg << " deg)\n";
    }

    // 4. Config persistence (.cache/solar_defaults.cfg)
    {
        pv::PvSystemConfig cfg;
        cfg.mounting_type = "open_rack";
        cfg.system_loss_pct = 12.5;
        cfg.planes = {{"RoofA", 35.0, 175.0, 5.0}};
        cfg.economics.enabled = true;
        cfg.mcp.enabled = true;
        cfg.mcp.ground_years = 2;
        cfg.mcp.era5_years = 15;
        TEST_ASSERT(pv::saveSolarDefaults(".cache/solar_defaults_test.cfg", cfg));

        pv::PvSystemConfig loaded;
        TEST_ASSERT(pv::loadSolarDefaults(".cache/solar_defaults_test.cfg", loaded));
        TEST_ASSERT(loaded.mounting_type == "open_rack");
        TEST_ASSERT(std::abs(loaded.system_loss_pct - 12.5) < 1e-6);
        TEST_ASSERT(loaded.planes.size() == 1 && loaded.planes[0].name == "RoofA");
        TEST_ASSERT(loaded.economics.enabled);
        TEST_ASSERT(loaded.mcp.enabled == true);
        TEST_ASSERT(loaded.mcp.ground_years == 2);
        TEST_ASSERT(loaded.mcp.era5_years == 15);
        std::filesystem::remove(".cache/solar_defaults_test.cfg");
        std::cout << "[PASS] solar_defaults.cfg persistence round-trip\n";
    }

    // 5. Real site CSV + write .cache/test_analysis_results.json
    {
        const std::string csv_path = "exports/site_46.034_12.528_2025-12-20_2026-12-27.csv";
        if (std::filesystem::exists(csv_path)) {
            pv::SiteData site;
            std::string err;
            TEST_ASSERT(pv::loadSiteCsv(csv_path, site, &err));
            TEST_ASSERT(site.steps.size() > 1000);

            pv::PvSystemConfig cfg;
            cfg.mounting_type = "ventilated_roof";
            cfg.planes = {
                {"South", 32.0, 180.0, 4.5},
                {"West", 25.0, 270.0, 2.0}
            };
            cfg.inverter_ac_max_kw = 6.0;
            cfg.mc_samples = 500;
            cfg.economics.enabled = true;
            cfg.economics.installed_cost_eur_per_kwp = 1400.0;
            cfg.economics.electricity_price_eur_per_kwh = 0.28;
            cfg.economics.self_consumption_pct = 45.0;
            cfg.economics.feed_in_tariff_eur_per_kwh = 0.08;

            auto res = pv::runPvAnalysis(site, cfg);
            TEST_ASSERT(res.is_annual_eligible);
            TEST_ASSERT(res.kwh_p50 > 1000.0);
            TEST_ASSERT(res.capex_eur > 0.0);
            TEST_ASSERT(pv::writeSolarAnalysisJson(".cache/test_analysis_results.json", res, &err));
            std::cout << "[PASS] Real site CSV analysis & .cache/test_analysis_results.json written (P50="
                      << res.kwh_p50 << " kWh, P90=" << res.kwh_p90 << " kWh)\n";
        } else {
            std::cout << "[SKIP] Real site CSV not found: " << csv_path << "\n";
        }
    }

    // 6. House Reference Frame normalization, 4-side analysis, persistence, JSON & camera projection
    {
        TEST_ASSERT(std::fabs(pv::normalizeHouseNorthAzimuth(163.0) - 343.0) < 1e-6);
        TEST_ASSERT(std::fabs(pv::normalizeHouseNorthAzimuth(73.0) - 343.0) < 1e-6);
        TEST_ASSERT(std::fabs(pv::normalizeHouseNorthAzimuth(253.0) - 343.0) < 1e-6);
        TEST_ASSERT(std::fabs(pv::normalizeHouseNorthAzimuth(20.0) - 20.0) < 1e-6);
        TEST_ASSERT(std::fabs(pv::houseOffsetFromNorthDeg(343.0) - (-17.0)) < 1e-6);
        TEST_ASSERT(std::fabs(pv::houseOffsetFromNorthDeg(20.0) - 20.0) < 1e-6);

        auto site = makeSyntheticSite(45.0, 0.0);
        pv::PvSystemConfig cfg;
        cfg.planes = {{"Roof", 30.0, 163.0, 4.0}};
        cfg.mc_samples = 20;
        cfg.house_frame.enabled = true;
        cfg.house_frame.center_lat_deg = 45.0;
        cfg.house_frame.center_lon_deg = 12.5;
        cfg.house_frame.north_azimuth_deg = 343.0;

        auto res = pv::runPvAnalysis(site, cfg);
        TEST_ASSERT(res.house_sides_results.size() == 4);
        TEST_ASSERT(res.house_sides_results[0].label == "Ref S");
        TEST_ASSERT(res.house_sides_results[3].label == "Ref N");
        TEST_ASSERT(res.house_sides_results[0].specific_yield_p50 >
                    res.house_sides_results[3].specific_yield_p50);

        cfg.house_frame.auto_select_best_side = true;
        cfg.planes[0].azimuth_deg = 343.0; // start pointing North; auto-select must pick Ref S (163 deg)
        auto res_auto_n = pv::runPvAnalysis(site, cfg);
        TEST_ASSERT(std::fabs(res_auto_n.config.planes[0].azimuth_deg - 163.0) < 1e-6);

        auto site_south = makeSyntheticSite(-35.0, 0.0);
        auto res_auto_s = pv::runPvAnalysis(site_south, cfg);
        TEST_ASSERT(std::fabs(res_auto_s.config.planes[0].azimuth_deg - 343.0) < 1e-6);

        // Asymmetric West-side ridge (210-270 deg) must shift 1-deg optimal azimuth East (< 180 deg)
        auto site_west_shade = makeSyntheticSite(45.0, 0.0);
        for (int s = 21; s <= 27; ++s) {
            site_west_shade.meta.horizon_deg_36[s] = 35.0;
        }
        auto res_wshade = pv::runPvAnalysis(site_west_shade, cfg);
        TEST_ASSERT(res_wshade.opt_p50.azimuth_deg < 180.0);

        const std::string cfgPath = ".cache/test_house_defaults.cfg";
        TEST_ASSERT(pv::saveSolarDefaults(cfgPath, cfg));
        pv::PvSystemConfig loaded;
        TEST_ASSERT(pv::loadSolarDefaults(cfgPath, loaded));
        TEST_ASSERT(loaded.house_frame.enabled == true);
        TEST_ASSERT(std::fabs(loaded.house_frame.north_azimuth_deg - 343.0) < 1e-6);

        std::string err;
        TEST_ASSERT(pv::writeSolarAnalysisJson(".cache/test_house_analysis.json", res, &err));

        EarthCamera cam;
        cam.flyTo(45.0, 12.5, 250.0);
        for (int i = 0; i < 600; ++i) cam.update(0.016);
        double sx = 0.0, sy = 0.0, lat2 = 0.0, lon2 = 0.0;
        TEST_ASSERT(cam.latLonToScreen(45.0005, 12.5005, 1280.0, 800.0, sx, sy));
        TEST_ASSERT(cam.screenToLatLon(sx, sy, 1280.0, 800.0, lat2, lon2));
        TEST_ASSERT(std::fabs(lat2 - 45.0005) < 1e-6);
        TEST_ASSERT(std::fabs(lon2 - 12.5005) < 1e-6);
        std::cout << "[PASS] House Reference Frame & EarthCamera::latLonToScreen round-trip\n";
    }

    // 7. ERA5 MCP calibration (exact overlap) & 0-yr ground ERA5-only mode
    {
        std::vector<pv::Era5HourlyStep> era5;
        pv::SiteData ground;
        ground.meta.lat_deg = 46.044;
        ground.meta.lon_deg = 12.531;
        ground.meta.elev_m = 143.0;
        ground.meta.svf = 0.986;

        // 90 days of hourly synthetic overlap
        const int64_t t0 = 1704067200LL; // 2024-01-01T00:00:00Z
        for (int d = 0; d < 90; ++d) {
            for (int h = 0; h < 24; ++h) {
                const int64_t ts = t0 + (d * 24 + h) * 3600LL;
                double day_fac = 0.6 + 0.4 * std::sin(d * 0.2);
                double ghi = (h >= 7 && h <= 17) ? 500.0 * day_fac * std::sin((h - 7) * 3.14159 / 10.0) : 0.0;
                double temp = 10.0 + 5.0 * std::sin((h - 6) * 3.14159 / 12.0);
                pv::Era5HourlyStep es;
                es.timestamp_utc = "2024-01-01T00:00:00Z";
                es.timestamp_sec = ts;
                es.ghi_wm2 = ghi;
                es.dni_wm2 = ghi * 0.7;
                es.dhi_wm2 = ghi * 0.3;
                es.temp_c = temp;
                era5.push_back(es);

                pv::SiteTimestep gs;
                gs.timestamp_sec = ts;
                gs.ghi_wm2 = ghi * 1.08;
                gs.temp_c = temp - 1.5;
                gs.solar_n_stations = 24;
                gs.temp_n_stations = 24;
                ground.steps.push_back(gs);
            }
        }

        HorizonProfile hp;
        pv::SiteData out_cal;
        pv::McpDiagnostics diag_cal;
        TEST_ASSERT(pv::applyEra5Mcp(ground, era5, hp, 1, 10, out_cal, diag_cal));
        TEST_ASSERT(diag_cal.applied && diag_cal.mode == "mcp_calibrated");
        TEST_ASSERT(diag_cal.exact_overlap && diag_cal.overlap_days == 90);
        TEST_ASSERT(diag_cal.ghi_r2 > 0.99);
        TEST_ASSERT(std::abs(diag_cal.ghi_bias_pct - 8.0) < 0.5);
        TEST_ASSERT(std::abs(diag_cal.temp_bias_c - (-1.5)) < 0.1);
        TEST_ASSERT(out_cal.steps.size() == era5.size());

        pv::SiteData empty_ground;
        empty_ground.meta = ground.meta;
        pv::SiteData out_era5;
        pv::McpDiagnostics diag_era5;
        TEST_ASSERT(pv::applyEra5Mcp(empty_ground, era5, hp, 0, 10, out_era5, diag_era5));
        TEST_ASSERT(diag_era5.applied && diag_era5.mode == "era5_only");
        TEST_ASSERT(diag_era5.ground_years == 0);
        TEST_ASSERT(out_era5.steps.size() == era5.size());
        std::cout << "[PASS] ERA5 MCP calibration & 0-yr ground ERA5-only mode\n";
    }

    // 8. Hourly Load + Battery Dispatch + Tax Credit
    {
        auto site = makeSyntheticSite(45.0, 0.0);
        pv::PvSystemConfig cfg;
        cfg.planes = {{"South", 30.0, 180.0, 6.0}};
        cfg.mc_samples = 20;
        cfg.economics.enabled = true;
        cfg.economics.load.enabled = true;
        cfg.economics.load.annual_kwh = 4500.0;
        cfg.economics.battery.capacity_kwh = 0.0;
        auto r_nobatt = pv::runPvAnalysis(site, cfg);
        TEST_ASSERT(r_nobatt.dispatch.active);

        cfg.economics.battery.capacity_kwh = 10.0;
        cfg.economics.tax_credit_pct = 50.0;
        cfg.economics.tax_credit_years = 10;
        auto r_batt = pv::runPvAnalysis(site, cfg);
        TEST_ASSERT(r_batt.dispatch.active);
        TEST_ASSERT(r_batt.dispatch.autarky_pct > r_nobatt.dispatch.autarky_pct);
        TEST_ASSERT(r_batt.total_tax_credit_eur > 0.0);
        TEST_ASSERT(r_batt.npv_p50_eur > r_batt.dispatch.pv_only_npv_p50_eur - 10000.0);
        TEST_ASSERT(r_batt.sizing_sweep.active);
        TEST_ASSERT(!r_batt.sizing_sweep.pv_grid_kwp.empty() && !r_batt.sizing_sweep.batt_grid_kwh.empty());
        TEST_ASSERT(r_batt.sizing_sweep.opt_npv_eur >= r_batt.npv_p50_eur - 1e-3);
        TEST_ASSERT(r_batt.sizing_sweep.tariff_scenarios.size() == 3);
        TEST_ASSERT(r_batt.sizing_sweep.tariff_scenarios[2].npv_p50_eur > r_batt.sizing_sweep.tariff_scenarios[1].npv_p50_eur);
        std::cout << "[PASS] Hourly load, battery dispatch & tax credit (autarky="
                  << r_batt.dispatch.autarky_pct << "% vs " << r_nobatt.dispatch.autarky_pct << "%)\n";
    }

    // 9. Phase 3 Regression: Year-1 P90 vs lifetime P90, post-subsidy tax credit base & daily ts_ac_peak_kw
    {
        auto site = makeSyntheticSite(45.0, 0.0);
        pv::PvSystemConfig cfg;
        cfg.planes = {{"South", 30.0, 180.0, 6.0}};
        cfg.mc_samples = 40;
        cfg.economics.enabled = true;
        cfg.economics.subsidy_pct = 20.0;
        cfg.economics.tax_credit_pct = 50.0;
        cfg.economics.tax_credit_years = 10;

        auto r_tc = pv::runPvAnalysis(site, cfg);
        cfg.economics.tax_credit_pct = 0.0;
        auto r_notc = pv::runPvAnalysis(site, cfg);

        // Tax credit computed on post-subsidy net_capex_eur
        TEST_ASSERT(std::abs(r_tc.total_tax_credit_eur - r_tc.net_capex_eur * 0.50) < 1e-3);
        // Year-1 operating savings exclude annual_tc
        TEST_ASSERT(std::abs(r_tc.annual_savings_p50_eur - r_notc.annual_savings_p50_eur) < 1e-3);
        TEST_ASSERT(std::abs(r_tc.annual_savings_p90_eur - r_notc.annual_savings_p90_eur) < 1e-3);
        // Year-1 P90 < Lifetime P90 when IAV > 0 and mc_samples > 1
        TEST_ASSERT(r_tc.kwh_p90_1yr < r_tc.kwh_p90_life);
        // Daily ts_ac_peak_kw tracks true daily max (distinct from 2.5 * mean_kw)
        TEST_ASSERT(!r_tc.ts_ac_peak_kw.empty() && r_tc.ts_ac_peak_kw.size() == r_tc.ts_ac_mean_kw.size());
        bool hasRealPeak = false;
        for (size_t i = 0; i < r_tc.ts_ac_peak_kw.size(); ++i) {
            TEST_ASSERT(r_tc.ts_ac_peak_kw[i] >= r_tc.ts_ac_mean_kw[i] - 1e-6);
            if (r_tc.ts_ac_mean_kw[i] > 0.1 &&
                std::abs(r_tc.ts_ac_peak_kw[i] - 2.5 * r_tc.ts_ac_mean_kw[i]) > 0.05) {
                hasRealPeak = true;
            }
        }
        TEST_ASSERT(hasRealPeak);
        std::cout << "[PASS] Year-1 vs lifetime P90, post-subsidy tax credit & true daily ts_ac_peak_kw\n";
    }

    return 0;
}
