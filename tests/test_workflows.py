#!/usr/bin/env python3
"""Workflow & Solar Analysis regression tests (scripts + earth-cli)."""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))


def build_synthetic_solar_data() -> dict:
    """Build a complete synthetic analysis_results.json payload for report tests."""
    months = [
        "2025-01", "2025-02", "2025-03", "2025-04", "2025-05", "2025-06",
        "2025-07", "2025-08", "2025-09", "2025-10", "2025-11", "2025-12",
    ]
    days_per_m = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    monthly_yield = []
    monthly_temp = []
    monthly_resource = []
    daily_dates = []
    daily_tmin, daily_tmean, daily_tmax = [], [], []
    ts_labels, ts_mean, ts_p10, ts_p90, ts_peak = [], [], [], [], []
    cum_dates, cum_p10, cum_p50, cum_p90, cum_cvar = [], [], [], [], []
    c10 = c50 = c90 = ccvar = 0.0

    for mi, m in enumerate(months):
        season = math.sin((mi - 2.5) * math.pi / 6.0)
        ghi = 85.0 + 65.0 * season
        poa = ghi * 1.12
        ac50 = poa * 5.2
        ac10 = ac50 * 1.08
        ac90 = ac50 * 0.92
        tmean = 13.0 + 10.0 * season
        monthly_yield.append({
            "month": m,
            "ghi_kwh_m2": round(ghi, 2),
            "poa_kwh_m2": round(poa, 2),
            "ac_p10_kwh": round(ac10, 2),
            "ac_p50_kwh": round(ac50, 2),
            "ac_p90_kwh": round(ac90, 2),
            "specific_yield_p50": round(ac50 / 6.5, 2),
            "pr_pct": 81.5,
            "temp_mean_c": round(tmean, 2),
            "peak_cell_c": round(tmean + 28.0, 2),
        })
        monthly_temp.append({
            "month": m,
            "temp_min": round(tmean - 6.0, 2),
            "temp_mean": round(tmean, 2),
            "temp_max": round(tmean + 7.0, 2),
            "peak_cell_temp_c": round(tmean + 28.0, 2),
            "thermal_eff_pct": round(96.0 - 0.35 * max(0.0, tmean - 10.0), 2),
        })
        monthly_resource.append({
            "month": m,
            "direct_horiz_kwh_m2": round(ghi * 0.65, 2),
            "diffuse_kwh_m2": round(ghi * 0.35, 2),
            "clearsky_kwh_m2": round(ghi * 1.35, 2),
            "mean_kt": round(0.55 + 0.1 * season, 3),
            "sunshine_hours": round(120.0 + 90.0 * season, 1),
            "clear_days": 12,
            "partly_cloudy_days": 10,
            "overcast_days": max(1, days_per_m[mi] - 22),
            "snow_albedo_days": 2 if mi in (0, 1, 11) else 0,
        })
        for d in range(1, days_per_m[mi] + 1):
            dstr = f"{m}-{d:02d}"
            daily_dates.append(dstr)
            daily_tmin.append(round(tmean - 4.0, 2))
            daily_tmean.append(round(tmean, 2))
            daily_tmax.append(round(tmean + 5.0, 2))
            ts_labels.append(dstr)
            dkwh = ac50 / days_per_m[mi]
            ts_mean.append(round(dkwh / 24.0, 3))
            ts_p10.append(round((dkwh * 1.08) / 24.0, 3))
            ts_p90.append(round((dkwh * 0.92) / 24.0, 3))
            ts_peak.append(round(min(6.0, dkwh / 5.5), 3))
            c10 += (dkwh * 1.08) / 1000.0
            c50 += dkwh / 1000.0
            c90 += (dkwh * 0.92) / 1000.0
            ccvar += (dkwh * 0.88) / 1000.0
            cum_dates.append(dstr)
            cum_p10.append(round(c10, 4))
            cum_p50.append(round(c50, 4))
            cum_p90.append(round(c90, 4))
            cum_cvar.append(round(ccvar, 4))

    total_p50 = sum(x["ac_p50_kwh"] for x in monthly_yield)
    total_p10 = sum(x["ac_p10_kwh"] for x in monthly_yield)
    total_p90 = sum(x["ac_p90_kwh"] for x in monthly_yield)

    tilt_grid = list(range(0, 91, 5))
    az_grid = list(range(0, 360, 15))
    tilt_p50 = [round(1150.0 - 0.18 * (t - 33.0) ** 2, 1) for t in tilt_grid]
    tilt_p10 = [round(v * 1.06, 1) for v in tilt_p50]
    tilt_p90 = [round(v * 0.94, 1) for v in tilt_p50]
    grid_2d = [
        [
            round(max(20.0, 100.0 - 0.015 * (t - 33.0) ** 2 - 0.002 * ((a - 180.0) ** 2)), 1)
            for a in az_grid
        ]
        for t in tilt_grid
    ]

    diurnal = {
        s: [round(max(0.0, 4.2 * math.sin((h - 6) * math.pi / 12.0)), 3) if 6 <= h <= 18 else 0.0 for h in range(24)]
        for s in ("winter", "spring", "summer", "autumn")
    }
    heatmap = [
        [round(max(0.0, (2.5 + 1.8 * math.sin((mi - 2.5) * math.pi / 6.0)) * math.sin((h - 6) * math.pi / 12.0)), 3) if 6 <= h <= 18 else 0.0 for h in range(24)]
        for mi in range(12)
    ]
    sunpath = [
        {"az_deg": 90.0 + i * 10.0, "elev_deg": 10.0 + 45.0 * math.sin(i * math.pi / 18.0), "ac_kw": 3.2 * math.sin(i * math.pi / 18.0)}
        for i in range(1, 18)
    ]
    kwh_samples = [round(total_p50 * (0.90 + 0.20 * (i / 49.0)), 1) for i in range(50)]
    exc_x = sorted(kwh_samples)
    exc_p = [round(100.0 * (1.0 - i / (len(exc_x) - 1)), 2) for i in range(len(exc_x))]

    return {
        "meta": {
            "generated_utc": "2026-12-30T09:00:00Z",
            "start_date": "2025-01-01",
            "end_date": "2025-12-31",
            "span_days": 365.0,
            "is_annual_eligible": True,
            "is_multi_year": False,
            "num_full_years": 1,
            "years_spanned": 1.0,
            "timezone": "Europe/Rome",
            "step_hours": 0.5,
            "lat_deg": 46.0438,
            "lon_deg": 12.5310,
            "elev_m": 141.3,
            "svf": 0.9838,
            "horizon_deg_36": [5.0 + 4.0 * math.cos(i * math.pi / 18.0) for i in range(36)],
            "mcp": {
                "applied": False,
                "mode": "ground_only",
                "warning": "",
                "archive_source": "PVGIS-ERA5 (Copernicus C3S)",
                "archive_start_year": 0,
                "archive_end_year": 0,
                "ground_years": 1,
                "era5_years": 0,
                "overlap_days": 0,
                "exact_overlap": False,
                "ghi_r2": 0.0,
                "temp_r2": 0.0,
                "ghi_bias_pct": 0.0,
                "temp_bias_c": 0.0,
                "ghi_rmse_pct": 0.0,
            },
        },
        "data_confidence": {
            "solar_kernel": "Matern32",
            "solar_range_km": 45.0,
            "solar_time_range_h": 1.0,
            "solar_nugget": 0.01,
            "solar_sill": 0.10,
            "temp_kernel": "Matern32",
            "temp_range_km": 20.0,
            "temp_time_range_h": 12.0,
            "temp_nugget": 0.5,
            "temp_sill": 12.0,
            "solar_sensor_backed_pct": 98.5,
            "temp_sensor_backed_pct": 99.2,
            "solar_mean_stations": 14.0,
            "solar_nearest_km": 8.0,
            "temp_mean_stations": 18.0,
            "temp_nearest_km": 5.5,
            "use_ground_sensors": True,
        },
        "config": {
            "mounting_type": "ventilated_roof",
            "effective_noct_c": 45.0,
            "temp_coeff_pct_per_c": -0.35,
            "iam_b0": 0.05,
            "system_loss_pct": 14.0,
            "inverter_eff_pct": 96.0,
            "inverter_ac_max_kw": 6.0,
            "total_rated_kwp": 6.5,
            "ilr": 1.08,
            "annual_degradation_pct": 0.5,
            "lifetime_years": 25,
            "mc_seed": 42,
            "co2_kg_per_kwh": 0.285,
            "module_eff_pct": 21.5,
            "voc_temp_coeff_pct_per_c": -0.27,
            "loss_soiling_pct": 2.0,
            "loss_mismatch_pct": 2.0,
            "loss_wiring_pct": 2.0,
            "loss_lid_pct": 1.5,
            "loss_availability_pct": 1.0,
            "loss_other_pct": 5.5,
            "compass_map_radius_m": 25.0,
            "planes": [
                {"name": "South Roof", "tilt_deg": 32.0, "azimuth_deg": 180.0, "rated_kwp": 4.5},
                {"name": "West Roof", "tilt_deg": 25.0, "azimuth_deg": 270.0, "rated_kwp": 2.0},
            ],
            "house_frame": {
                "enabled": True,
                "auto_select_best_side": False,
                "center_lat_deg": 46.0438,
                "center_lon_deg": 12.5310,
                "north_azimuth_deg": 343.0,
                "offset_from_north_deg": -17.0,
            },
        },
        "summary": {
            "total_kwh_det": round(total_p50, 1),
            "kwh_p10": round(total_p10, 1),
            "kwh_p50": round(total_p50, 1),
            "kwh_p75": round(total_p50 * 0.96, 1),
            "kwh_p90": round(total_p90, 1),
            "kwh_p99": round(total_p50 * 0.85, 1),
            "kwh_mean": round(total_p50, 1),
            "kwh_cvar95": round(total_p50 * 0.88, 1),
            "bankability_spread_pct": 8.0,
            "specific_yield_p50": round(total_p50 / 6.5, 1),
            "specific_yield_p90": round(total_p90 / 6.5, 1),
            "capacity_factor_pct": round(100.0 * total_p50 / (6.5 * 8760.0), 2),
            "performance_ratio_pct": 81.5,
            "peak_ac_kw": 5.95,
            "peak_dc_kw": 6.20,
            "clipped_hours": 14.5,
            "summer_daily_kwh": 28.4,
            "winter_daily_kwh": 9.2,
            "worst_month_label": "2025-12",
            "worst_month_kwh": monthly_yield[-1]["ac_p50_kwh"],
            "best_month_label": "2025-07",
            "best_month_kwh": monthly_yield[6]["ac_p50_kwh"],
            "sunshine_hours": 1950.0,
            "mean_daytime_kt": 0.56,
            "total_ghi_kwh_m2": round(sum(x["ghi_kwh_m2"] for x in monthly_yield), 1),
            "total_poa_kwh_m2": round(sum(x["poa_kwh_m2"] for x in monthly_yield), 1),
            "co2_annual_tonnes": round(total_p50 * 0.285 / 1000.0, 2),
            "lifetime_mwh_p50": round(total_p50 * 23.5 / 1000.0, 1),
            "lifetime_mwh_p90": round(total_p90 * 23.5 / 1000.0, 1),
            "lifetime_co2_tonnes": round(total_p50 * 23.5 * 0.285 / 1000.0, 1),
            "net_array_area_m2": 30.2,
            "gross_roof_area_m2": 36.3,
        },
        "losses": {
            "nominal_poa_kwh": round(total_p50 / 0.815, 1),
            "shadow_kwh": 140.0,
            "iam_kwh": 180.0,
            "thermal_kwh": 320.0,
            "system_kwh": 650.0,
            "inverter_eff_kwh": 260.0,
            "clipping_kwh": 45.0,
            "net_ac_kwh": round(total_p50, 1),
        },
        "uq": {
            "has_uq": True,
            "mc_samples": 50,
            "kwh_samples": kwh_samples,
            "variance_attr_solar_pct": 94.2,
            "variance_attr_temp_pct": 5.8,
            "exceedance_x_kwh": exc_x,
            "exceedance_prob_pct": exc_p,
            "cumulative_dates": cum_dates,
            "cumulative_p10_mwh": cum_p10,
            "cumulative_p50_mwh": cum_p50,
            "cumulative_p90_mwh": cum_p90,
            "cumulative_cvar95_mwh": cum_cvar,
            "annual_years": [],
            "iav_is_empirical": False,
            "sigma_iav_pct": 4.5,
            "sigma_kriging_pct": 2.8,
            "sigma_data_pct": 2.5,
            "sigma_model_pct": 2.5,
            "sigma_deg_pct": 1.5,
            "sigma_total_1yr_pct": 6.4,
            "sigma_total_life_pct": 4.9,
            "kriging_spread_pct": 3.5,
            "kwh_p90_1yr": round(total_p50 * 0.918, 1),
            "kwh_p90_life": round(total_p50 * 0.937, 1),
            "kwh_p10_1yr": round(total_p50 * 1.082, 1),
            "kwh_p75_1yr": round(total_p50 * 0.957, 1),
            "kwh_p99_1yr": round(total_p50 * 0.851, 1),
            "kwh_cvar95_1yr": round(total_p50 * 0.868, 1),
        },
        "climate": {
            "temp_min_c": -3.2,
            "temp_min_date": "2025-01-18",
            "temp_max_c": 34.8,
            "temp_max_date": "2025-07-22",
            "temp_mean_c": 13.0,
            "frost_hours": 185.0,
            "hdd18": 2210.0,
            "cdd18": 420.0,
            "daily_dates": daily_dates,
            "daily_temp_min": daily_tmin,
            "daily_temp_mean": daily_tmean,
            "daily_temp_max": daily_tmax,
            "monthly_temp": monthly_temp,
            "monthly_resource": monthly_resource,
        },
        "planes_results": [
            {
                "name": "South Roof",
                "tilt_deg": 32.0,
                "azimuth_deg": 180.0,
                "rated_kwp": 4.5,
                "kwh_p50": round(total_p50 * 0.72, 1),
                "kwh_p90": round(total_p90 * 0.72, 1),
                "specific_yield_p50": round(total_p50 * 0.72 / 4.5, 1),
                "pct_of_optimal": 99.2,
                "shadow_loss_pct": 1.8,
                "share_of_total_pct": 72.0,
            },
            {
                "name": "West Roof",
                "tilt_deg": 25.0,
                "azimuth_deg": 270.0,
                "rated_kwp": 2.0,
                "kwh_p50": round(total_p50 * 0.28, 1),
                "kwh_p90": round(total_p90 * 0.28, 1),
                "specific_yield_p50": round(total_p50 * 0.28 / 2.0, 1),
                "pct_of_optimal": 85.4,
                "shadow_loss_pct": 3.1,
                "share_of_total_pct": 28.0,
            },
        ],
        "sensitivity": {
            "opt_p50": {"tilt_deg": 33.0, "azimuth_deg": 180.0, "specific_yield": 1150.0},
            "opt_p90": {"tilt_deg": 33.0, "azimuth_deg": 180.0, "specific_yield": 1081.0},
            "opt_winter": {"tilt_deg": 55.0, "azimuth_deg": 180.0, "specific_yield": 320.0},
            "tilt_grid_deg": tilt_grid,
            "tilt_curve_opt_az_p10": tilt_p10,
            "tilt_curve_opt_az_p50": tilt_p50,
            "tilt_curve_opt_az_p90": tilt_p90,
            "tilt_curve_ref_curves": [
                {"label": "Ref S (163 deg)", "azimuth_deg": 163.0, "specific_yield_p50": [round(v * 0.99, 1) for v in tilt_p50]},
                {"label": "Ref W (253 deg)", "azimuth_deg": 253.0, "specific_yield_p50": [round(v * 0.87, 1) for v in tilt_p50]},
            ],
            "az_grid_deg": az_grid,
            "grid_2d_pct_of_opt": grid_2d,
            "house_sides": [
                {"label": "Ref S", "azimuth_deg": 163.0, "tilt_deg": 30.0, "specific_yield_p50": 1135.0, "pct_of_optimal": 98.7, "delta_az_from_opt_deg": -17.0},
                {"label": "Ref W", "azimuth_deg": 253.0, "tilt_deg": 30.0, "specific_yield_p50": 980.0, "pct_of_optimal": 85.2, "delta_az_from_opt_deg": 73.0},
                {"label": "Ref E", "azimuth_deg": 73.0, "tilt_deg": 30.0, "specific_yield_p50": 965.0, "pct_of_optimal": 83.9, "delta_az_from_opt_deg": -107.0},
                {"label": "Ref N", "azimuth_deg": 343.0, "tilt_deg": 30.0, "specific_yield_p50": 620.0, "pct_of_optimal": 53.9, "delta_az_from_opt_deg": 163.0},
            ],
        },
        "timeseries": {
            "mode": "daily",
            "labels": ts_labels,
            "ac_mean_kw": ts_mean,
            "ac_p10_kw": ts_p10,
            "ac_p90_kw": ts_p90,
            "ac_peak_kw": ts_peak,
            "monthly_yield": monthly_yield,
            "seasonal_diurnal_kw": diurnal,
            "hour_month_heatmap_kw": heatmap,
            "sunpath_samples": sunpath,
        },
        "economics": {
            "enabled": True,
            "installed_cost_eur_per_kwp": 1400.0,
            "electricity_price_eur_per_kwh": 0.28,
            "self_consumption_pct": 45.0,
            "feed_in_tariff_eur_per_kwh": 0.08,
            "export_enabled": True,
            "discount_rate_pct": 4.0,
            "om_eur_per_kwp_yr": 20.0,
            "inverter_replacement_eur_per_kw": 180.0,
            "inverter_replacement_year": 12,
            "tariff_escalation_pct": 2.0,
            "subsidy_pct": 0.0,
            "tax_credit_pct": 0.0,
            "tax_credit_years": 10,
            "capex_eur": 9100.0,
            "battery_capex_eur": 0.0,
            "net_capex_eur": 9100.0,
            "total_tax_credit_eur": 0.0,
            "lcoe_p50": 0.068,
            "lcoe_p90": 0.074,
            "annual_savings_p50_eur": 1250.0,
            "annual_savings_p90_eur": 1150.0,
            "payback_years_p50": 7.4,
            "payback_years_p90": 8.1,
            "discounted_payback_p50_yr": 8.9,
            "discounted_payback_p90_yr": 9.8,
            "npv_p50_eur": 11200.0,
            "npv_p90_eur": 9400.0,
            "irr_p50_pct": 12.8,
            "irr_p90_pct": 11.4,
            "cum_cashflow_p50_eur": [round(-9100.0 + y * 1200.0, 1) for y in range(26)],
            "cum_cashflow_p90_eur": [round(-9100.0 + y * 1100.0, 1) for y in range(26)],
        },
        "dispatch": {
            "active": False,
            "annual_load_kwh": 0.0,
            "annual_direct_pv_kwh": 0.0,
            "annual_batt_charge_kwh": 0.0,
            "annual_batt_discharge_kwh": 0.0,
            "annual_grid_import_kwh": 0.0,
            "annual_grid_export_kwh": 0.0,
            "self_consumption_pct": 45.0,
            "autarky_pct": 0.0,
            "batt_cycles_per_yr": 0.0,
            "diurnal_load_kw": [0.0] * 24,
            "monthly_balance": [],
            "pv_only_self_consumption_pct": 45.0,
            "pv_only_autarky_pct": 0.0,
            "pv_only_npv_p50_eur": 11200.0,
            "pv_only_irr_p50_pct": 12.8,
            "pv_only_payback_p50_yr": 7.4,
            "pv_only_cum_cashflow_p50_eur": [],
        },
        "sizing_sweep": {
            "active": False,
            "pv_grid_kwp": [],
            "batt_grid_kwh": [],
            "npv_grid_eur": [],
            "autarky_grid_pct": [],
            "opt_pv_kwp": 0.0,
            "opt_batt_kwh": 0.0,
            "opt_npv_eur": 0.0,
            "dnpv_dpv_eur_per_kwp": 0.0,
            "dnpv_dbatt_eur_per_kwh": 0.0,
            "tariff_scenarios": [],
        },
    }


def test_report_narrative_and_diagrams() -> None:
    import report_diagrams
    import report_narrative

    data = build_synthetic_solar_data()

    exec_sum = report_narrative.build_executive_summary(data)
    assert len(exec_sum) > 100 and not re.search(r"\bnan\b", exec_sum, re.I), f"Bad exec summary: {exec_sum[:200]}"

    glossary = report_narrative.build_glossary_rows(data)
    assert "P50" in glossary and "P90" in glossary

    guides = report_narrative.build_section_guides(data)
    assert isinstance(guides, dict) and len(guides) >= 4
    assert all(isinstance(v, str) and len(v) > 20 for v in guides.values())

    loss_txt = report_narrative.build_loss_commentary(data)
    assert len(loss_txt) > 30 and not re.search(r"\bnan\b", loss_txt, re.I)

    dispatch_rows = report_narrative.build_seasonal_dispatch_rows(data, tz_offset_h=1)
    assert "Winter" in dispatch_rows and "Summer" in dispatch_rows

    seasonal_txt = report_narrative.build_seasonal_commentary(data)
    assert len(seasonal_txt) > 30

    bank_txt = report_narrative.build_bankability_commentary(data)
    assert len(bank_txt) > 30 and "P90" in bank_txt

    plan_txt = report_narrative.build_planning_recommendations(data)
    assert len(plan_txt) > 30

    with tempfile.TemporaryDirectory(prefix="earth_diag_test_") as tmp:
        tmp_dir = Path(tmp)
        compass_pdf = tmp_dir / "compass.pdf"
        tilt_pdf = tmp_dir / "tilt.pdf"
        # Block any outbound network fetch inside report_diagrams so test is strictly offline
        with patch.object(urllib.request, "urlopen", side_effect=OSError("offline test")):
            report_diagrams.make_fig_orientation_compass(data, compass_pdf)
            report_diagrams.make_fig_house_tilt_geometry(data, tilt_pdf)

        assert compass_pdf.exists() and compass_pdf.stat().st_size > 2000
        assert compass_pdf.read_bytes()[:5] == b"%PDF-"
        assert tilt_pdf.exists() and tilt_pdf.stat().st_size > 2000
        assert tilt_pdf.read_bytes()[:5] == b"%PDF-"

    print("[PASS] report_narrative.py & report_diagrams.py offline unit/smoke tests")


def test_build_solar_report_end_to_end() -> None:
    import build_solar_report

    data = build_synthetic_solar_data()
    template_path = ROOT / "assets" / "templates" / "solar_report.tex"
    assert template_path.exists(), f"Missing template: {template_path}"

    with tempfile.TemporaryDirectory(prefix="earth_solar_report_test_") as tmp:
        tmp_dir = Path(tmp)
        json_path = tmp_dir / "analysis_results.json"
        pdf_path = tmp_dir / "solar_report.pdf"
        json_path.write_text(json.dumps(data), encoding="utf-8")

        # Always verify LaTeX template population cleanly resolves placeholders
        dummy_figs = {
            "@@FIG_SITE_MAP@@": "fig_site_map.pdf",
            "@@FIG_HORIZON_SUNPATH@@": "fig_horizon_sunpath.pdf",
            "@@FIG_RESOURCE_CLIMATE@@": "fig_resource_climate.pdf",
            "@@FIG_TEMP_THERMAL@@": "fig_temp_thermal.pdf",
            "@@FIG_ORIENTATION_SENSITIVITY@@": "fig_orientation_sensitivity.pdf",
            "@@FIG_PRODUCTION_WATERFALL@@": "fig_production_waterfall.pdf",
            "@@FIG_DIURNAL_HEATMAP@@": "fig_diurnal_heatmap.pdf",
            "@@FIG_UQ_BANKABILITY@@": "fig_uq_bankability.pdf",
            "@@FIG_SIZING_SENSITIVITY@@": "fig_sizing_sensitivity.pdf",
            "@@FIG_ORIENTATION_COMPASS@@": "fig_orientation_compass.pdf",
            "@@FIG_HOUSE_TILT_GEOMETRY@@": "fig_house_tilt_geometry.pdf",
        }
        tex = build_solar_report.populate_template(
            template_path.read_text(encoding="utf-8"), data, dummy_figs
        )
        unresolved = re.findall(r"@@[A-Z0-9_]+@@", tex)
        assert not unresolved, f"Unresolved LaTeX placeholders: {unresolved}"
        assert "46.04" in tex and "12.53" in tex

        pdflatex = build_solar_report.find_pdflatex()
        if pdflatex:
            res = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPTS_DIR / "build_solar_report.py"),
                    str(json_path),
                    "-o",
                    str(pdf_path),
                    "--template",
                    str(template_path),
                ],
                capture_output=True,
                text=True,
                check=False,
                timeout=120,
            )
            assert res.returncode == 0, f"build_solar_report.py failed:\n{res.stdout}\n{res.stderr}"
            assert pdf_path.exists() and pdf_path.stat().st_size > 20000
            assert pdf_path.read_bytes()[:5] == b"%PDF-"

            if shutil.which("pdfinfo"):
                info = subprocess.run(["pdfinfo", str(pdf_path)], capture_output=True, text=True, check=True)
                m = re.search(r"Pages:\s+(\d+)", info.stdout)
                assert m and int(m.group(1)) >= 6, f"Expected >=6 pages, got:\n{info.stdout}"
                pages = int(m.group(1))
            else:
                pages = -1

            if shutil.which("pdftotext"):
                txt = subprocess.run(["pdftotext", str(pdf_path), "-"], capture_output=True, text=True, check=True).stdout
                for expected in ("Solar", "P50", "P90", "46.04"):
                    assert expected in txt, f"Expected {expected!r} in Solar PDF text"

            print(f"[PASS] build_solar_report.py end-to-end JSON->LaTeX->PDF ({pages} pages)")
        else:
            print("[PASS] build_solar_report.py LaTeX template generation (pdflatex not installed)")


def find_earth_cli() -> Path | None:
    env_bin = os.environ.get("EARTH_CLI_BIN")
    if env_bin:
        p = Path(env_bin)
        return p if p.exists() else None
    for rel in ("output/release/earth-cli", "output/san/earth-cli", "build/san/earth-cli"):
        p = ROOT / rel
        if p.exists() and os.access(p, os.X_OK):
            return p
    return None


def test_earth_cli_subcommands() -> None:
    cli = find_earth_cli()
    if cli is None:
        print("[SKIP] earth-cli binary not found (set EARTH_CLI_BIN or build output/release/earth-cli)")
        return

    # 1. No args prints usage and exits non-zero
    r_usage = subprocess.run([str(cli)], capture_output=True, text=True, check=False)
    assert r_usage.returncode != 0
    assert "earth-cli export" in r_usage.stdout and "earth-cli vws" in r_usage.stdout

    # 2. check-deps returns valid JSON
    r_deps = subprocess.run([str(cli), "check-deps"], capture_output=True, text=True, check=False, cwd=str(ROOT))
    assert r_deps.returncode == 0, f"check-deps failed: {r_deps.stderr}"
    deps = json.loads(r_deps.stdout)
    assert deps["python_ok"] is True and deps["matplotlib_numpy_ok"] is True

    with tempfile.TemporaryDirectory(prefix="earth_cli_test_") as tmp:
        tmp_dir = Path(tmp)

        # 3. vws offline-synthetic (CSV + JSON)
        vws_csv = tmp_dir / "vws.csv"
        vws_json = tmp_dir / "vws.json"
        r_vws_c = subprocess.run(
            [str(cli), "vws", "--lat", "46.04", "--lon", "12.53", "--offline-synthetic", "--format", "csv", "-o", str(vws_csv)],
            capture_output=True, text=True, check=False,
        )
        assert r_vws_c.returncode == 0 and vws_csv.exists() and vws_csv.stat().st_size > 1000
        r_vws_j = subprocess.run(
            [str(cli), "vws", "--lat", "46.04", "--lon", "12.53", "--offline-synthetic", "--format", "json", "-o", str(vws_json)],
            capture_output=True, text=True, check=False,
        )
        assert r_vws_j.returncode == 0 and vws_json.exists()
        vj = json.loads(vws_json.read_text(encoding="utf-8"))
        assert len(vj.get("steps", vj.get("timesteps", []))) > 0 or len(vj) > 0

        # 4. hybrid offline-synthetic
        hyb_json = tmp_dir / "hybrid.json"
        r_hyb = subprocess.run(
            [
                str(cli), "hybrid", "--lat", "46.04", "--lon", "12.53",
                "--pv-kwp", "100", "--wind-kw", "50", "--bess-kwh", "200",
                "--grid-kw", "80", "--load-kwh", "250000",
                "--offline-synthetic", "-o", str(hyb_json),
            ],
            capture_output=True, text=True, check=False,
        )
        assert r_hyb.returncode == 0 and hyb_json.exists(), f"hybrid failed: {r_hyb.stderr}"
        hj = json.loads(hyb_json.read_text(encoding="utf-8"))
        assert hj.get("schema_version") == 2

        # 5. batch offline-synthetic
        sites_csv = tmp_dir / "sites.csv"
        batch_dir = tmp_dir / "batch_out"
        sites_csv.write_text(
            "name,lat,lon,pv_kwp,wind_kw,bess_kwh,grid_kw\n"
            "budoia,46.0438,12.5310,100,50,100,80\n",
            encoding="utf-8",
        )
        r_batch = subprocess.run(
            [str(cli), "batch", "--sites", str(sites_csv), "--out-dir", str(batch_dir), "--offline-synthetic"],
            capture_output=True, text=True, check=False,
        )
        assert r_batch.returncode == 0 and (batch_dir / "summary.csv").exists()
        summary_txt = (batch_dir / "summary.csv").read_text(encoding="utf-8")
        assert "budoia,46.0438,12.531" in summary_txt

        # 6. export argument validation (--no-sensors, --vars, missing/inverted dates)
        r_exp_missing = subprocess.run(
            [str(cli), "export", "--lat", "46.04", "--lon", "12.53", "--no-sensors", "--vars", "temp"],
            capture_output=True, text=True, check=False,
        )
        assert r_exp_missing.returncode != 0
        assert "Invalid or missing --start / --end" in r_exp_missing.stderr

        r_exp_inverted = subprocess.run(
            [
                str(cli), "export", "--lat", "46.04", "--lon", "12.53",
                "--start", "2026-12-29", "--end", "2026-11-29",
                "--no-sensors", "--vars", "temp,solar", "--csv",
            ],
            capture_output=True, text=True, check=False,
        )
        assert r_exp_inverted.returncode != 0
        assert "Invalid or missing --start / --end" in r_exp_inverted.stderr

    print(f"[PASS] earth-cli subcommands verified ({cli.relative_to(ROOT)})")


def main() -> int:
    test_report_narrative_and_diagrams()
    test_build_solar_report_end_to_end()
    test_earth_cli_subcommands()
    print("\nALL WORKFLOW & SOLAR ANALYSIS TESTS PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
