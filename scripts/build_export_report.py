#!/usr/bin/env python3
"""Build formatted Excel (.xlsx) workbooks and publication-grade PDF reports
from Earth's unified multi-variable site export CSV."""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import math
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any
from zoneinfo import ZoneInfo, ZoneInfoNotFoundError

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import xlsxwriter

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from report_diagrams import apply_report_style, make_fig_vector_site_map  # noqa: E402


def parse_tz(tz_str: str) -> tuple[dt.tzinfo, str]:
    s = (tz_str or "").strip()
    if not s or s.lower() == "local":
        local_tz = dt.datetime.now().astimezone().tzinfo or dt.timezone.utc
        return local_tz, dt.datetime.now(local_tz).tzname() or "Local"
    if s.upper() in ("UTC", "Z"):
        return dt.timezone.utc, "UTC"
    m = re.fullmatch(r"(?:UTC)?([+-])(\d{1,2})(?::?(\d{2}))?", s, re.IGNORECASE)
    if m:
        sign = 1 if m.group(1) == "+" else -1
        h, mins = int(m.group(2)), int(m.group(3) or 0)
        lbl = f"UTC{m.group(1)}{h:02d}:{mins:02d}"
        return dt.timezone(dt.timedelta(hours=sign * h, minutes=sign * mins), name=lbl), lbl
    try:
        return ZoneInfo(s), s
    except ZoneInfoNotFoundError:
        return dt.timezone.utc, "UTC"


def tex_unit(unit: str) -> str:
    if unit == "W/m2":
        return r"W/m$^2$"
    if unit == "C":
        return r"$^\circ$C"
    return tex_escape(unit)


def fmt_num(val: float, decimals: int = 2) -> str:
    return f"{val:.{decimals}f}" if math.isfinite(val) else "-"


def compute_provenance(rows: list[dict[str, Any]], sp: dict[str, Any]) -> tuple[str, str, str]:
    """Return (stations_str, nearest_km_str, provenance_str) for a variable spec."""
    nstn_col = sp.get("nstn")
    nkm_col = sp.get("nkm")
    if not nstn_col:
        arr = col_array(rows, sp["col"])
        has_data = bool(arr.size and np.any(np.isfinite(arr)))
        return ("NWP" if has_data else "-"), "-", ("NWP only" if has_data else "No data")

    nstn_vals = [int(r.get(nstn_col, 0)) for r in rows if r.get(nstn_col, 0) is not None]
    max_stn = max(nstn_vals) if nstn_vals else 0
    nkm_vals = [
        float(r.get(nkm_col, float("nan")))
        for r in rows
        if nkm_col and r.get(nkm_col) is not None
    ]
    valid_km = [v for v in nkm_vals if math.isfinite(v) and v >= 0.0]
    min_km = min(valid_km) if valid_km else float("nan")
    if max_stn > 0:
        return str(max_stn), fmt_num(min_km, 1), "Kriged"
    return "0", "-", "Climatology only"


def tex_escape(text: Any) -> str:
    s = str(text)
    repl = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }
    return "".join(repl.get(ch, ch) for ch in s)


def parse_unified_csv(csv_path: Path) -> tuple[dict[str, str], list[str], list[dict[str, Any]]]:
    meta: dict[str, str] = {}
    headers: list[str] = []
    rows: list[dict[str, Any]] = []
    with csv_path.open("r", encoding="utf-8") as f:
        data_lines: list[str] = []
        for line in f:
            if line.startswith("#"):
                for part in re.split(r",\s*(?=[a-zA-Z0-9_]+=)", line[1:].strip()):
                    if "=" in part:
                        k, v = part.split("=", 1)
                        meta[k.strip()] = v.strip()
            else:
                data_lines.append(line)
        reader = csv.DictReader(data_lines)
        headers = list(reader.fieldnames or [])
        for raw in reader:
            row: dict[str, Any] = {}
            for k, v in raw.items():
                if k == "timestamp_utc":
                    row[k] = v or ""
                elif k == "timestamp_sec" or k.endswith("_n_stations"):
                    try:
                        row[k] = int(float(v)) if v not in (None, "") else 0
                    except ValueError:
                        row[k] = 0
                else:
                    try:
                        row[k] = float(v) if v not in (None, "") else float("nan")
                    except ValueError:
                        row[k] = float("nan")
            rows.append(row)
    return meta, headers, rows


VARIABLE_SPECS = [
    {
        "key": "solar",
        "title": "Solar POA Irradiance",
        "kpi_label": "SOLAR POA",
        "unit": "W/m2",
        "col": "solar_poa_wm2",
        "std": "solar_poa_std_wm2",
        "lo": "solar_poa_ci95_low",
        "hi": "solar_poa_ci95_high",
        "base": "solar_poa_baseline_wm2",
        "nstn": "solar_n_stations",
        "nkm": "solar_nearest_km",
        "color": "#D97706",
    },
    {
        "key": "temp",
        "title": "Air Temperature (2 m)",
        "kpi_label": "TEMPERATURE",
        "unit": "C",
        "col": "temp_c",
        "std": "temp_std_c",
        "lo": "temp_ci95_low",
        "hi": "temp_ci95_high",
        "base": "temp_baseline_c",
        "nstn": "temp_n_stations",
        "nkm": "temp_nearest_km",
        "color": "#DC2626",
    },
    {
        "key": "wind",
        "title": "Surface Wind Speed",
        "kpi_label": "WIND SPEED",
        "unit": "m/s",
        "col": "wind_ms",
        "std": "wind_std_ms",
        "lo": "wind_ci95_low",
        "hi": "wind_ci95_high",
        "base": "wind_baseline_ms",
        "nstn": "wind_n_stations",
        "nkm": "wind_nearest_km",
        "color": "#0284C7",
    },
    {
        "key": "pressure",
        "title": "Atmospheric Pressure (MSLP)",
        "kpi_label": "PRESSURE (MSLP)",
        "unit": "hPa",
        "col": "pressure_mslp_hpa",
        "std": "pressure_std_hpa",
        "lo": "pressure_ci95_low",
        "hi": "pressure_ci95_high",
        "base": "pressure_baseline_hpa",
        "nstn": "pressure_n_stations",
        "nkm": "pressure_nearest_km",
        "color": "#4F46E5",
    },
    {
        "key": "humidity",
        "title": "Relative Humidity",
        "kpi_label": "HUMIDITY",
        "unit": "%",
        "col": "rh_pct",
        "std": "rh_std_pct",
        "lo": "rh_ci95_low",
        "hi": "rh_ci95_high",
        "base": "humidity_baseline_rh",
        "nstn": "humidity_n_stations",
        "nkm": "humidity_nearest_km",
        "color": "#059669",
    },
    {
        "key": "precip",
        "title": "Precipitation Rate",
        "kpi_label": "PRECIPITATION",
        "unit": "mm/h",
        "col": "precip_mmh",
        "std": "precip_std_mmh",
        "lo": "precip_ci95_low",
        "hi": "precip_ci95_high",
        "base": "precip_baseline_mmh",
        "nstn": "precip_n_stations",
        "nkm": "precip_nearest_km",
        "color": "#0369A1",
    },
    {
        "key": "clouds",
        "title": "Cloud Cover (Total)",
        "kpi_label": "CLOUD COVER",
        "unit": "%",
        "col": "cloud_total_pct",
        "std": None,
        "lo": None,
        "hi": None,
        "base": None,
        "nstn": None,
        "nkm": None,
        "color": "#475569",
    },
]


LOOCV_VARS = [
    ("solar", "Solar POA", "W/m2"),
    ("temp", "Air Temp (2 m)", "C"),
    ("wind", "Wind Speed", "m/s"),
    ("pressure", "Pressure (MSLP)", "hPa"),
    ("humidity", "Rel. Humidity", "%"),
    ("precip", "Precip Rate", "mm/h"),
    ("precip_occ", "Precip Occur.", "prob"),
]


def parse_loocv_metrics(meta: dict[str, str]) -> dict[str, dict[str, Any]]:
    """Parse per-variable LOOCV validation metrics from CSV '#' metadata."""
    out: dict[str, dict[str, Any]] = {}
    for key, label, default_unit in LOOCV_VARS:
        n_raw = meta.get(f"{key}_loocv_n", "")
        rmse_raw = meta.get(f"{key}_loocv_rmse", "")
        if not n_raw and not rmse_raw:
            continue
        try:
            n_val = int(float(n_raw)) if n_raw else 0
        except ValueError:
            n_val = 0

        def _f(suffix: str) -> float:
            raw = meta.get(f"{key}_loocv_{suffix}", "")
            try:
                return float(raw) if raw else float("nan")
            except ValueError:
                return float("nan")

        cov = _f("ci95_cov")
        cov_pct = cov * 100.0 if (math.isfinite(cov) and 0.0 <= cov <= 1.0) else cov
        unit = meta.get(f"{key}_loocv_unit", "").strip() or default_unit
        out[key] = {
            "key": key,
            "label": label,
            "n": n_val,
            "rmse": _f("rmse"),
            "mae": _f("mae"),
            "bias": _f("bias"),
            "ci95_cov": cov_pct,
            "unit": unit,
        }
    return out


def parse_l1_rho_metrics(meta: dict[str, str]) -> dict[str, float]:
    """Parse optional per-variable dynamical L1 coupling (rho) metadata from CSV '#' headers."""
    out: dict[str, float] = {}
    for key in ("solar", "temp", "wind", "pressure", "humidity", "precip"):
        raw = meta.get(f"{key}_l1_rho", "")
        if raw:
            try:
                val = float(raw)
                if math.isfinite(val):
                    out[key] = val
            except ValueError:
                pass
    for extra_key in ("solar_cloud_rho", "precip_occ_rho"):
        raw = meta.get(extra_key, "")
        if raw:
            try:
                val = float(raw)
                if math.isfinite(val):
                    out[extra_key] = val
            except ValueError:
                pass
    return out


def discover_audit_csv(csv_path: Path, audit_csv: Path | None = None) -> Path | None:
    """Resolve explicit --audit-csv or auto-discover <stem>_audit.csv next to csv_path."""
    if audit_csv is not None:
        if not audit_csv.exists():
            raise FileNotFoundError(f"Audit CSV not found: {audit_csv}")
        return audit_csv
    cand = csv_path.with_name(f"{csv_path.stem}_audit.csv")
    return cand if cand.exists() else None


def parse_audit_csv(audit_path: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Parse <stem>_audit.csv into (station_records, qc_rejection_records)."""
    stations: list[dict[str, Any]] = []
    rejections: list[dict[str, Any]] = []

    def _f(val: str | None) -> float:
        try:
            return float(val) if val not in (None, "") else float("nan")
        except ValueError:
            return float("nan")

    def _i(val: str | None) -> int:
        try:
            return int(float(val)) if val not in (None, "") else 0
        except ValueError:
            return 0

    with audit_path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for raw in reader:
            rtype = (raw.get("record_type") or "").strip().lower()
            if rtype == "station":
                stations.append(
                    {
                        "variable": (raw.get("variable") or "").strip(),
                        "station_id": (raw.get("station_id") or "").strip(),
                        "lat_deg": _f(raw.get("lat_deg")),
                        "lon_deg": _f(raw.get("lon_deg")),
                        "elev_m": _f(raw.get("elev_m")),
                        "distance_km": _f(raw.get("distance_km")),
                        "quality_tier": (raw.get("quality_tier") or "").strip(),
                        "raw_count": _i(raw.get("raw_count")),
                        "kept_count": _i(raw.get("kept_count")),
                        "qc_rejected_count": _i(raw.get("qc_rejected_count")),
                        "learned_bias": _f(raw.get("learned_bias")),
                        "empirical_noise_std": _f(raw.get("empirical_noise_std")),
                        "effective_weight": _f(raw.get("effective_weight")),
                        "bias_sample_count": _i(raw.get("bias_sample_count")),
                    }
                )
            elif rtype == "qc_rejection":
                rejections.append(
                    {
                        "variable": (raw.get("variable") or "").strip(),
                        "station_id": (raw.get("station_id") or "").strip(),
                        "timestamp_utc": (raw.get("timestamp_utc") or "").strip(),
                        "lat_deg": _f(raw.get("lat_deg")),
                        "lon_deg": _f(raw.get("lon_deg")),
                        "elev_m": _f(raw.get("elev_m")),
                        "residual_value": _f(raw.get("residual_value")),
                        "reason": (raw.get("reason") or "").strip(),
                    }
                )
    return stations, rejections


def active_specs(headers: list[str]) -> list[dict[str, Any]]:
    hset = set(headers)
    return [sp for sp in VARIABLE_SPECS if sp["col"] in hset]


def col_array(rows: list[dict[str, Any]], col: str | None) -> np.ndarray:
    if not col:
        return np.array([], dtype=float)
    return np.array([float(r.get(col, float("nan"))) for r in rows], dtype=float)


def compute_stats(arr: np.ndarray) -> dict[str, float]:
    valid = arr[np.isfinite(arr)]
    if valid.size == 0:
        return {k: float("nan") for k in ("min", "p10", "p50", "mean", "p90", "max")}
    return {
        "min": float(np.min(valid)),
        "p10": float(np.percentile(valid, 10)),
        "p50": float(np.percentile(valid, 50)),
        "mean": float(np.mean(valid)),
        "p90": float(np.percentile(valid, 90)),
        "max": float(np.max(valid)),
    }


def format_audit_summary(
    meta: dict[str, str],
    audit_data: tuple[list[dict[str, Any]], list[dict[str, Any]]] | None,
) -> str:
    if audit_data is not None:
        stations, rejections = audit_data
        base = f"{len(stations)} station-var records, {len(rejections)} QC-rejected obs"
        n_bias_cal = sum(
            1
            for s in stations
            if s.get("bias_sample_count", 0) > 0
            and math.isfinite(s.get("learned_bias", float("nan")))
            and abs(s["learned_bias"]) > 1e-6
        )
        if n_bias_cal > 0:
            return f"{base}, {n_bias_cal} bias calibrated"
        return base
    if "audit_stations_total" in meta or "audit_qc_rejected_total" in meta:
        try:
            n_stn = int(float(meta.get("audit_stations_total", 0) or 0))
        except ValueError:
            n_stn = 0
        try:
            n_rej = int(float(meta.get("audit_qc_rejected_total", 0) or 0))
        except ValueError:
            n_rej = 0
        return f"{n_stn} station-var records, {n_rej} QC-rejected obs"
    return "-"


def write_xlsx(
    xlsx_path: Path,
    meta: dict[str, str],
    headers: list[str],
    rows: list[dict[str, Any]],
    tz: dt.tzinfo,
    tz_label: str,
    audit_data: tuple[list[dict[str, Any]], list[dict[str, Any]]] | None = None,
) -> None:
    xlsx_path.parent.mkdir(parents=True, exist_ok=True)
    wb = xlsxwriter.Workbook(str(xlsx_path), {"nan_inf_to_errors": True})

    hdr_fmt = wb.add_format(
        {"bold": True, "font_color": "#FFFFFF", "bg_color": "#0F2942", "border": 1, "align": "center"}
    )
    sec_fmt = wb.add_format({"bold": True, "font_size": 12, "font_color": "#0F2942"})
    key_fmt = wb.add_format({"bold": True, "bg_color": "#F4F7FA", "border": 1})
    val_fmt = wb.add_format({"border": 1})
    num_fmt = wb.add_format({"num_format": "0.00", "border": 1})
    coord_fmt = wb.add_format({"num_format": "0.0000", "border": 1})
    int_fmt = wb.add_format({"num_format": "0", "border": 1})
    ts_fmt = wb.add_format({"border": 1, "font_name": "Courier New"})

    loocv = parse_loocv_metrics(meta)
    l1_rhos = parse_l1_rho_metrics(meta)

    # Sheet 1: Summary & Reproducibility
    ws_sum = wb.add_worksheet("Summary & Reproducibility")
    ws_sum.set_column(0, 0, 28)
    ws_sum.set_column(1, 17, 15)
    ws_sum.write(0, 0, "Earth Site Environmental Export — Summary & Reproducibility", sec_fmt)

    meta_items = [
        ("Latitude (deg)", meta.get("query_lat_deg", "")),
        ("Longitude (deg)", meta.get("query_lon_deg", "")),
        ("Elevation (m)", meta.get("query_elev_m", "")),
        ("Sky View Factor", meta.get("svf", "")),
        ("Start Date", meta.get("start_date", "")),
        ("End Date", meta.get("end_date", "")),
        ("Step (sec)", meta.get("step_sec", "")),
        ("Timezone", tz_label),
        ("Ground Sensors Used", meta.get("use_ground_sensors", "")),
        ("Audit Trail", format_audit_summary(meta, audit_data)),
    ]
    if l1_rhos:
        rho_str = ", ".join(f"{k}={v:.3f}" for k, v in l1_rhos.items())
        meta_items.append(("Dynamical L1 Coupling (rho)", rho_str))
    meta_items.append(("Generated UTC", meta.get("generated_utc", "")))
    r_idx = 2
    ws_sum.write(r_idx, 0, "Site & Run Parameter", hdr_fmt)
    ws_sum.write(r_idx, 1, "Value", hdr_fmt)
    r_idx += 1
    for k, v in meta_items:
        ws_sum.write(r_idx, 0, k, key_fmt)
        ws_sum.write(r_idx, 1, v, val_fmt)
        r_idx += 1

    r_idx += 1
    ws_sum.write(r_idx, 0, "Variable Summary Statistics & LOOCV Validation", sec_fmt)
    r_idx += 1
    stat_cols = [
        "Variable", "Unit", "Min", "P10", "Median", "Mean", "P90", "Max",
        "Baseline Mean", "Stations", "Nearest (km)", "Provenance",
        "LOOCV N", "LOOCV RMSE", "LOOCV MAE", "LOOCV Bias", "LOOCV 95% CI Cov (%)", "LOOCV Unit",
    ]
    for c_i, h in enumerate(stat_cols):
        ws_sum.write(r_idx, c_i, h, hdr_fmt)
    r_idx += 1

    def _write_loocv_cells(row_out: int, m: dict[str, Any] | None) -> None:
        if not m or m["n"] <= 0:
            for c_i in range(12, 18):
                ws_sum.write(row_out, c_i, "-", val_fmt)
            return
        ws_sum.write_number(row_out, 12, m["n"], int_fmt)
        for c_i, k in enumerate(("rmse", "mae", "bias", "ci95_cov"), start=13):
            if math.isfinite(m[k]):
                ws_sum.write_number(row_out, c_i, m[k], num_fmt)
            else:
                ws_sum.write(row_out, c_i, "-", val_fmt)
        ws_sum.write(row_out, 17, m["unit"], val_fmt)

    specs = active_specs(headers)
    for sp in specs:
        arr = col_array(rows, sp["col"])
        st = compute_stats(arr)
        b_arr = col_array(rows, sp["base"])
        b_mean = float(np.nanmean(b_arr)) if b_arr.size and np.any(np.isfinite(b_arr)) else float("nan")
        stn_str, nkm_str, prov_str = compute_provenance(rows, sp)
        ws_sum.write(r_idx, 0, sp["title"], key_fmt)
        ws_sum.write(r_idx, 1, sp["unit"], val_fmt)
        for c_i, k in enumerate(("min", "p10", "p50", "mean", "p90", "max"), start=2):
            if math.isfinite(st[k]):
                ws_sum.write_number(r_idx, c_i, st[k], num_fmt)
            else:
                ws_sum.write(r_idx, c_i, "-", val_fmt)
        if math.isfinite(b_mean):
            ws_sum.write_number(r_idx, 8, b_mean, num_fmt)
        else:
            ws_sum.write(r_idx, 8, "-", val_fmt)
        ws_sum.write(r_idx, 9, stn_str, val_fmt)
        ws_sum.write(r_idx, 10, nkm_str, val_fmt)
        ws_sum.write(r_idx, 11, prov_str, val_fmt)
        _write_loocv_cells(r_idx, loocv.get(sp["key"]))
        r_idx += 1

    if "precip_occ" in loocv and loocv["precip_occ"]["n"] > 0:
        ws_sum.write(r_idx, 0, "Precipitation Occurrence (LOOCV)", key_fmt)
        ws_sum.write(r_idx, 1, loocv["precip_occ"]["unit"], val_fmt)
        for c_i in range(2, 12):
            ws_sum.write(r_idx, c_i, "-", val_fmt)
        _write_loocv_cells(r_idx, loocv["precip_occ"])
        r_idx += 1

    # Sheet 2: Time Series
    ws_ts = wb.add_worksheet("Time Series")
    ws_ts.freeze_panes(1, 1)
    ts_headers = [f"timestamp ({tz_label})"] + [h for h in headers if h != "timestamp_utc"]
    for c_i, h in enumerate(ts_headers):
        ws_ts.write(0, c_i, h, hdr_fmt)
        ws_ts.set_column(c_i, c_i, max(14, len(h) + 2))
    ws_ts.set_column(0, 0, 22)

    for row_i, row in enumerate(rows, start=1):
        t_sec = int(row.get("timestamp_sec", 0))
        t_loc = dt.datetime.fromtimestamp(t_sec, tz=dt.timezone.utc).astimezone(tz)
        ws_ts.write(row_i, 0, t_loc.strftime("%Y-%m-%d %H:%M"), ts_fmt)
        col_out = 1
        for h in headers:
            if h == "timestamp_utc":
                continue
            v = row.get(h, float("nan"))
            if isinstance(v, int):
                ws_ts.write_number(row_i, col_out, v, val_fmt)
            else:
                ws_ts.write_number(row_i, col_out, float(v), num_fmt)
            col_out += 1

    # Sheet 3: Daily Summary
    ws_day = wb.add_worksheet("Daily Summary")
    ws_day.freeze_panes(1, 1)
    day_headers = ["Date"]
    for sp in specs:
        day_headers.extend([f"{sp['key']}_mean ({sp['unit']})", f"{sp['key']}_max"])
    for c_i, h in enumerate(day_headers):
        ws_day.write(0, c_i, h, hdr_fmt)
        ws_day.set_column(c_i, c_i, max(14, len(h) + 2))

    by_day: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        t_sec = int(row.get("timestamp_sec", 0))
        d_str = dt.datetime.fromtimestamp(t_sec, tz=dt.timezone.utc).astimezone(tz).strftime("%Y-%m-%d")
        by_day[d_str].append(row)

    for r_i, d_str in enumerate(sorted(by_day.keys()), start=1):
        d_rows = by_day[d_str]
        ws_day.write(r_i, 0, d_str, ts_fmt)
        c_i = 1
        for sp in specs:
            arr = col_array(d_rows, sp["col"])
            valid = arr[np.isfinite(arr)]
            ws_day.write_number(r_i, c_i, float(np.mean(valid)) if valid.size else float("nan"), num_fmt)
            ws_day.write_number(r_i, c_i + 1, float(np.max(valid)) if valid.size else float("nan"), num_fmt)
            c_i += 2

    if audit_data is not None:
        station_rows, rejection_rows = audit_data

        # Sheet 4: Station Provenance
        ws_stn = wb.add_worksheet("Station Provenance")
        ws_stn.freeze_panes(1, 0)
        stn_headers = [
            "Variable", "Station ID", "Lat (deg)", "Lon (deg)", "Elev (m)",
            "Distance (km)", "Quality Tier", "Raw Count", "Kept Count", "QC Rejected",
            "Learned Bias", "Empirical Noise Std", "Effective Weight", "Calib. Samples",
        ]
        for c_i, h in enumerate(stn_headers):
            ws_stn.write(0, c_i, h, hdr_fmt)
            ws_stn.set_column(c_i, c_i, max(13, len(h) + 2))
        ws_stn.set_column(1, 1, 18)
        for r_i, rec in enumerate(station_rows, start=1):
            ws_stn.write(r_i, 0, rec["variable"], val_fmt)
            ws_stn.write(r_i, 1, rec["station_id"], ts_fmt)
            for c_i, k, fmt in (
                (2, "lat_deg", coord_fmt),
                (3, "lon_deg", coord_fmt),
                (4, "elev_m", num_fmt),
                (5, "distance_km", num_fmt),
            ):
                if math.isfinite(rec[k]):
                    ws_stn.write_number(r_i, c_i, rec[k], fmt)
                else:
                    ws_stn.write(r_i, c_i, "-", val_fmt)
            ws_stn.write(r_i, 6, rec["quality_tier"] or "-", val_fmt)
            ws_stn.write_number(r_i, 7, rec["raw_count"], int_fmt)
            ws_stn.write_number(r_i, 8, rec["kept_count"], int_fmt)
            ws_stn.write_number(r_i, 9, rec["qc_rejected_count"], int_fmt)
            for c_i, k in (
                (10, "learned_bias"),
                (11, "empirical_noise_std"),
                (12, "effective_weight"),
            ):
                val = rec.get(k, float("nan"))
                if math.isfinite(val):
                    ws_stn.write_number(r_i, c_i, val, num_fmt)
                else:
                    ws_stn.write(r_i, c_i, "-", val_fmt)
            ws_stn.write_number(r_i, 13, rec.get("bias_sample_count", 0), int_fmt)

        # Sheet 5: QC Rejections
        ws_rej = wb.add_worksheet("QC Rejections")
        ws_rej.freeze_panes(1, 0)
        rej_headers = [
            "Variable", "Station ID", "Timestamp (UTC)", "Lat (deg)",
            "Lon (deg)", "Elev (m)", "Residual", "Reason",
        ]
        for c_i, h in enumerate(rej_headers):
            ws_rej.write(0, c_i, h, hdr_fmt)
            ws_rej.set_column(c_i, c_i, max(13, len(h) + 2))
        ws_rej.set_column(1, 1, 18)
        ws_rej.set_column(2, 2, 22)
        ws_rej.set_column(7, 7, 28)
        for r_i, rec in enumerate(rejection_rows, start=1):
            ws_rej.write(r_i, 0, rec["variable"], val_fmt)
            ws_rej.write(r_i, 1, rec["station_id"], ts_fmt)
            ws_rej.write(r_i, 2, rec["timestamp_utc"], ts_fmt)
            for c_i, k, fmt in (
                (3, "lat_deg", coord_fmt),
                (4, "lon_deg", coord_fmt),
                (5, "elev_m", num_fmt),
                (6, "residual_value", num_fmt),
            ):
                if math.isfinite(rec[k]):
                    ws_rej.write_number(r_i, c_i, rec[k], fmt)
                else:
                    ws_rej.write(r_i, c_i, "-", val_fmt)
            ws_rej.write(r_i, 7, rec["reason"] or "-", val_fmt)

    wb.close()


def find_pdflatex() -> str | None:
    for cand in ("pdflatex", "/Library/TeX/texbin/pdflatex", "/usr/local/texlive/2024/bin/universal-darwin/pdflatex"):
        p = shutil.which(cand) or (cand if Path(cand).exists() else None)
        if p:
            return p
    return None


def configure_time_axis(ax: plt.Axes, times: list[dt.datetime]) -> None:
    if len(times) < 2:
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%m-%d %H:%M"))
        return
    span_hours = (times[-1] - times[0]).total_seconds() / 3600.0
    tz = times[0].tzinfo
    if span_hours <= 0.5:
        ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=3, maxticks=5, tz=tz))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M:%S", tz=tz))
    elif span_hours <= 36.0:
        same_day = (times[0].date() == times[-1].date()) and (span_hours < 18.0)
        fmt = "%H:%M" if same_day else "%m-%d %H:%M"
        ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=6, tz=tz))
        ax.xaxis.set_major_formatter(mdates.DateFormatter(fmt, tz=tz))
    elif span_hours <= 96.0:
        ax.xaxis.set_major_locator(mdates.HourLocator(byhour=[0, 12], tz=tz))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%m-%d %H:%M", tz=tz))
        ax.tick_params(axis="x", labelsize=7.0)
    elif span_hours <= 21.0 * 24.0:
        interval = max(1, int(math.ceil((span_hours / 24.0) / 6.0)))
        ax.xaxis.set_major_locator(mdates.DayLocator(interval=interval, tz=tz))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%m-%d", tz=tz))
    elif span_hours <= 365.0 * 24.0:
        ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=6, tz=tz))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %d", tz=tz))
    else:
        ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4, maxticks=6, tz=tz))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m", tz=tz))


def plot_variable_figure(
    sp: dict[str, Any],
    times: list[dt.datetime],
    rows: list[dict[str, Any]],
    out_pdf: Path,
    tz_label: str,
) -> None:
    y = col_array(rows, sp["col"])
    lo = col_array(rows, sp["lo"])
    hi = col_array(rows, sp["hi"])
    base = col_array(rows, sp["base"])

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(7.6, 2.15), gridspec_kw={"width_ratios": [2.2, 1.0]}
    )
    apply_report_style(ax1)
    apply_report_style(ax2)

    has_ci = (
        lo.size == len(times)
        and hi.size == len(times)
        and bool(np.any(np.isfinite(lo) & np.isfinite(hi) & ((hi - lo) > 1e-9)))
    )
    if has_ci:
        ax1.fill_between(
            times, lo, hi, color=sp["color"], alpha=0.18, lw=0, edgecolor="none", label="95% CI"
        )
    if base.size == len(times) and np.any(np.isfinite(base)):
        ax1.plot(times, base, color="#64748B", lw=1.0, ls="--", label="Physics Baseline")
    ax1.plot(times, y, color=sp["color"], lw=1.4, label=f"Series ({sp['unit']})")
    ax1.set_title(f"{sp['title']} ({tz_label})", fontsize=9.2, fontweight="bold", color="#0F2942")
    ax1.set_ylabel(sp["unit"], fontsize=8.2)
    ax1.tick_params(labelsize=7.2)
    configure_time_axis(ax1, times)
    ax1.legend(fontsize=6.8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.26), ncol=3)

    # Right subplot: Diurnal cycle (hour 0..23)
    # Pair Median with IQR (P25-P75) for general variables, and Mean +/- SE for
    # zero-inflated precipitation so the central tendency stays inside its band.
    hr_vals: dict[int, list[float]] = defaultdict(list)
    for t_dt, val in zip(times, y):
        if math.isfinite(val):
            hr_vals[t_dt.hour].append(float(val))
    hrs = sorted(hr_vals.keys())
    if hrs:
        if sp["key"] == "precip":
            center = [float(np.mean(hr_vals[h])) for h in hrs]
            se = [
                float(np.std(hr_vals[h], ddof=1) / math.sqrt(len(hr_vals[h])))
                if len(hr_vals[h]) > 1
                else 0.0
                for h in hrs
            ]
            band_lo = [max(0.0, m - s) for m, s in zip(center, se)]
            band_hi = [m + s for m, s in zip(center, se)]
            band_label = "Mean \u00b1 SE"
            line_label = "Mean"
        else:
            center = [float(np.median(hr_vals[h])) for h in hrs]
            band_lo = [float(np.percentile(hr_vals[h], 25)) for h in hrs]
            band_hi = [float(np.percentile(hr_vals[h], 75)) for h in hrs]
            band_label = "IQR (P25\u2013P75)"
            line_label = "Median"
        ax2.fill_between(
            hrs,
            band_lo,
            band_hi,
            color=sp["color"],
            alpha=0.16,
            lw=0,
            edgecolor="none",
            label=band_label,
        )
        ax2.plot(hrs, center, color=sp["color"], lw=1.5, marker="o", ms=2.2, label=line_label)
        ax2.legend(fontsize=6.8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.34), ncol=2)
    ax2.set_title("Diurnal Profile", fontsize=9.2, fontweight="bold", color="#0F2942")
    ax2.set_xlabel(f"Hour ({tz_label})", fontsize=7.8, labelpad=3)
    ax2.set_xlim(0, 23)
    ax2.set_xticks([0, 6, 12, 18, 23])
    ax2.tick_params(labelsize=7.2)

    fig.tight_layout(pad=0.6)
    fig.savefig(str(out_pdf), format="pdf", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def write_pdf_report(
    pdf_path: Path,
    meta: dict[str, str],
    headers: list[str],
    rows: list[dict[str, Any]],
    tz: dt.tzinfo,
    tz_label: str,
    audit_data: tuple[list[dict[str, Any]], list[dict[str, Any]]] | None = None,
) -> None:
    pdflatex = find_pdflatex()
    if not pdflatex:
        raise RuntimeError("pdflatex not found in PATH or /Library/TeX/texbin")

    tmpl_path = SCRIPT_DIR.parent / "assets" / "templates" / "export_report.tex"
    tex_src = tmpl_path.read_text(encoding="utf-8")

    lat_deg = float(meta.get("query_lat_deg", "0") or 0)
    lon_deg = float(meta.get("query_lon_deg", "0") or 0)
    elev_m = float(meta.get("query_elev_m", "0") or 0)
    svf = float(meta.get("svf", "1") or 1)

    times = [
        dt.datetime.fromtimestamp(int(r.get("timestamp_sec", 0)), tz=dt.timezone.utc).astimezone(tz)
        for r in rows
    ]
    specs = active_specs(headers)

    with tempfile.TemporaryDirectory(prefix="earth_export_pdf_") as tmp:
        tmp_dir = Path(tmp)
        site_map_pdf = tmp_dir / "fig_site_map.pdf"
        make_fig_vector_site_map(
            {"meta": {"lat_deg": lat_deg, "lon_deg": lon_deg}},
            site_map_pdf,
        )

        var_fig_tex: list[str] = []
        for idx, sp in enumerate(specs):
            fig_pdf = tmp_dir / f"fig_var_{sp['key']}.pdf"
            plot_variable_figure(sp, times, rows, fig_pdf, tz_label)
            var_fig_tex.append(
                f"\\noindent\\makebox[\\textwidth][c]{{\\includegraphics[width=0.98\\textwidth]{{{fig_pdf.name}}}}}\\par\\vspace{{4pt}}"
            )
            if (idx % 4 == 3) and (idx + 1 < len(specs)):
                var_fig_tex.append("\\clearpage")

        # Build KPI cards from up to 4 available variables without duplicating labels
        kpi_defaults: list[tuple[str, str, str]] = [("NOT EXPORTED", "-", "—") for _ in range(4)]
        for k_i, sp in enumerate(specs[:4]):
            st = compute_stats(col_array(rows, sp["col"]))
            val_str = f"{st['mean']:.1f} {sp['unit']}" if math.isfinite(st["mean"]) else "-"
            sub_str = f"Range [{st['min']:.1f}, {st['max']:.1f}]" if math.isfinite(st["min"]) else "-"
            kpi_defaults[k_i] = (sp.get("kpi_label", sp["title"].upper()), val_str, sub_str)

        kriging_rows: list[str] = []
        for key, label in [
            ("solar", "Solar"),
            ("temp", "Temp"),
            ("wind", "Wind"),
            ("pressure", "Pressure"),
            ("humidity", "Humidity"),
            ("precip", "Precip"),
        ]:
            if f"{key}_kernel" in meta:
                kriging_rows.append(
                    f"{tex_escape(label)} & {tex_escape(meta.get(key + '_kernel', '-'))} & "
                    f"{tex_escape(meta.get(key + '_range_km', '-'))}\\,km & "
                    f"{tex_escape(meta.get(key + '_nugget', '-'))} \\\\"
                )
        if not kriging_rows:
            kriging_rows.append("All & Baseline & - & - \\\\")

        loocv = parse_loocv_metrics(meta)
        loocv_rows: list[str] = []
        for key, label, _ in LOOCV_VARS:
            m = loocv.get(key)
            if m and m["n"] > 0:
                cov_str = f"{fmt_num(m['ci95_cov'], 1)}\\%" if math.isfinite(m["ci95_cov"]) else "-"
                loocv_rows.append(
                    f"{tex_escape(label)} ({tex_unit(m['unit'])}) & {m['n']} & "
                    f"{fmt_num(m['rmse'])} & {fmt_num(m['mae'])} & "
                    f"{fmt_num(m['bias'])} & {cov_str} \\\\"
                )
        if not loocv_rows:
            loocv_rows.append("All & - & - & - & - & - \\\\")

        stat_rows: list[str] = []
        for sp in specs:
            st = compute_stats(col_array(rows, sp["col"]))
            b_arr = col_array(rows, sp["base"])
            b_mean = float(np.nanmean(b_arr)) if b_arr.size and np.any(np.isfinite(b_arr)) else float("nan")
            stn_str, nkm_str, prov_str = compute_provenance(rows, sp)
            stat_rows.append(
                f"{tex_escape(sp['title'])} ({tex_unit(sp['unit'])}) & "
                f"{fmt_num(st['min'])} & {fmt_num(st['p10'])} & {fmt_num(st['p50'])} & "
                f"{fmt_num(st['mean'])} & {fmt_num(st['p90'])} & {fmt_num(st['max'])} & "
                f"{fmt_num(b_mean)} & {tex_escape(stn_str)} & {tex_escape(nkm_str)} & "
                f"{tex_escape(prov_str)} \\\\"
            )

        lat_hem = "N" if lat_deg >= 0 else "S"
        lon_hem = "E" if lon_deg >= 0 else "W"
        coords_str = f"{abs(lat_deg):.4f}$^\\circ${lat_hem}, {abs(lon_deg):.4f}$^\\circ${lon_hem}"
        period_str = f"{meta.get('start_date', '')} to {meta.get('end_date', '')}".strip()
        if period_str == "to":
            period_str = f"{times[0].strftime('%Y-%m-%d')} to {times[-1].strftime('%Y-%m-%d')}" if times else "-"
        step_sec = int(float(meta.get("step_sec", "3600") or 3600))
        step_str = f"{step_sec // 60} min" if step_sec < 3600 else (f"{step_sec // 3600} h" if step_sec < 86400 else "1 day")

        repls = {
            "@@SITE_COORDS@@": coords_str,
            "@@SITE_ELEV@@": f"{elev_m:.0f}",
            "@@SITE_SVF@@": f"{svf:.3f}",
            "@@PERIOD_STR@@": tex_escape(period_str),
            "@@TIMEZONE@@": tex_escape(tz_label),
            "@@STEP_STR@@": tex_escape(step_str),
            "@@N_ROWS@@": str(len(rows)),
            "@@SENSORS_ENABLED@@": "Enabled" if meta.get("use_ground_sensors", "1") == "1" else "Baseline only",
            "@@AUDIT_TRAIL_STR@@": tex_escape(format_audit_summary(meta, audit_data)),
            "@@GENERATED_UTC@@": tex_escape(meta.get("generated_utc", "") or dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")),
            "@@FIG_SITE_MAP@@": site_map_pdf.name,
            "@@KRIGING_META_ROWS@@": "\n    ".join(kriging_rows),
            "@@LOOCV_ROWS@@": "\n  ".join(loocv_rows),
            "@@SUMMARY_STAT_ROWS@@": "\n  ".join(stat_rows),
            "@@VARIABLE_FIGURES@@": "\n".join(var_fig_tex),
        }
        for i, (lbl, val, sub) in enumerate(kpi_defaults, start=1):
            repls[f"@@KPI_{i}_LABEL@@"] = tex_escape(lbl)
            repls[f"@@KPI_{i}_VAL@@"] = tex_escape(val)
            repls[f"@@KPI_{i}_SUB@@"] = tex_escape(sub)

        for tok, val in repls.items():
            tex_src = tex_src.replace(tok, val)

        tex_file = tmp_dir / "report.tex"
        tex_file.write_text(tex_src, encoding="utf-8")

        for _ in range(2):
            proc = subprocess.run(
                [pdflatex, "-interaction=nonstopmode", "-halt-on-error", "report.tex"],
                cwd=str(tmp_dir),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(f"pdflatex failed:\n{proc.stdout[-2000:]}")

        pdf_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(tmp_dir / "report.pdf", pdf_path)


def main() -> int:
    ap = argparse.ArgumentParser(description="Build Earth Excel (.xlsx) and PDF reports from unified CSV")
    ap.add_argument("csv_path", type=Path, help="Input unified site CSV")
    ap.add_argument("--audit-csv", type=Path, default=None, help="Optional station/QC audit CSV (defaults to <stem>_audit.csv)")
    ap.add_argument("--xlsx", type=Path, default=None, help="Output Excel .xlsx path")
    ap.add_argument("--pdf", type=Path, default=None, help="Output PDF report path")
    ap.add_argument("--tz", type=str, default="Local", help="Display timezone (Local, UTC, Europe/Rome, ...)")
    args = ap.parse_args()

    meta, headers, rows = parse_unified_csv(args.csv_path)
    audit_path = discover_audit_csv(args.csv_path, args.audit_csv)
    audit_data = parse_audit_csv(audit_path) if audit_path is not None else None
    tz, tz_label = parse_tz(args.tz)

    if args.xlsx:
        write_xlsx(args.xlsx, meta, headers, rows, tz, tz_label, audit_data=audit_data)
    if args.pdf:
        write_pdf_report(args.pdf, meta, headers, rows, tz, tz_label, audit_data=audit_data)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
