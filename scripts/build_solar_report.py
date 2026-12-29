#!/usr/bin/env python3
"""
Build a publication-grade multi-page (8--9 page) Solar PV Bankability & Resource Report PDF
from analysis_results.json using matplotlib vector PDF figures and pdflatex.
"""

import argparse
from datetime import datetime
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np

_SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
if _SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, _SCRIPTS_DIR)

from report_diagrams import (
    apply_report_style,
    make_fig_orientation_compass,
    make_fig_house_tilt_geometry,
    make_fig_vector_site_map,
)
from report_narrative import (
    build_executive_summary,
    build_glossary_rows,
    build_section_guides,
    build_loss_commentary,
    build_seasonal_dispatch_rows,
    build_seasonal_commentary,
    build_bankability_commentary,
    build_planning_recommendations,
)

# Pure vector PDF font embedding
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]
plt.rcParams["axes.edgecolor"] = "#CBD5E1"
plt.rcParams["axes.linewidth"] = 0.8

NAVY = "#0F2942"
AMBER = "#D97706"
EMERALD = "#059669"
SLATE = "#475569"
ICE = "#F4F7FA"
CRIMSON = "#DC2626"
SKY = "#0284C7"


def tex_escape(text):
    if text is None:
        return ""
    s = str(text)
    replacements = [
        ("\\", r"\textbackslash{}"),
        ("&", r"\&"),
        ("%", r"\%"),
        ("$", r"\$"),
        ("#", r"\#"),
        ("_", r"\_"),
        ("{", r"\{"),
        ("}", r"\}"),
        ("~", r"\textasciitilde{}"),
        ("^", r"\textasciicircum{}"),
    ]
    for k, v in replacements:
        s = s.replace(k, v)
    return s


def fmt_num(val, decimals=1, default="0"):
    if val is None:
        return default
    try:
        v = float(val)
        if math.isnan(v) or math.isinf(v):
            return default
        if decimals == 0:
            return f"{v:,.0f}"
        return f"{v:,.{decimals}f}"
    except (TypeError, ValueError):
        return default


def get_local_tz_offset(data):
    """Return (offset_hours, label) for local solar/standard time conversion."""
    meta = data.get("meta", {})
    tz_str = str(meta.get("timezone", "UTC")).strip()
    lon = float(meta.get("lon_deg", 0.0))
    if tz_str.upper() in ("", "UTC", "Z"):
        off = int(round(lon / 15.0))
        lbl = f"UTC{off:+d}" if off != 0 else "UTC"
        return off, lbl
    import re
    m = re.fullmatch(r"(?:UTC)?([+-])(\d{1,2})(?::?(\d{2}))?", tz_str, re.IGNORECASE)
    if m:
        sign = 1 if m.group(1) == "+" else -1
        off = sign * int(m.group(2))
        return off, tz_str
    off = int(round(lon / 15.0))
    return off, f"{tz_str} (solar UTC{off:+d})"


def detect_partial_months(data):
    """Return dict {month_str: bool} where True means <25 days in that month."""
    mr = data.get("climate", {}).get("monthly_resource", [])
    partial = {}
    for m in mr:
        mon = str(m.get("month", ""))
        days = int(m.get("clear_days", 0)) + int(m.get("partly_cloudy_days", 0)) + int(m.get("overcast_days", 0))
        if mon:
            partial[mon] = (0 < days < 25)
    return partial


def parse_dates(date_strs):
    """Parse YYYY-MM-DD strings into datetime objects."""
    out = []
    for s in date_strs:
        try:
            out.append(datetime.strptime(str(s)[:10], "%Y-%m-%d"))
        except Exception:
            pass
    return out


def format_month_axis(ax, dates):
    """Format x-axis with clean monthly ticks (%b) when dates are available."""
    if not dates:
        return
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    ax.tick_params(axis="x", labelsize=7)


def rolling_mean_edge_padded(arr, win=15):
    """Compute centered rolling mean with edge padding (no zero-drop at boundaries)."""
    if len(arr) < 3:
        return arr.copy()
    w = min(win, len(arr))
    if w % 2 == 0:
        w = max(3, w - 1)
    pad = w // 2
    padded = np.pad(arr, pad, mode="edge")
    kernel = np.ones(w) / w
    return np.convolve(padded, kernel, mode="valid")[: len(arr)]


def build_qa_diagnostics_rows(data):
    """Build automated engineering & testing QA rows (PASS/WARN/INFO) for Page 7."""
    meta = data.get("meta", {})
    cfg = data.get("config", {})
    summ = data.get("summary", {})
    dc = data.get("data_confidence", {})
    cl = data.get("climate", {})
    mr = cl.get("monthly_resource", [])
    partial_map = detect_partial_months(data)

    def badge(status):
        if status == "PASS":
            return r"\textbf{\color{Emerald}PASS}"
        if status == "WARN":
            return r"\textbf{\color{Amber}WARN}"
        return r"\textbf{\color{Navy}INFO}"

    rows = []

    # 1. Det vs MC P50 reconciliation
    det = float(summ.get("total_kwh_det", 0.0))
    p50 = float(summ.get("kwh_p50", 0.0))
    delta_pct = ((p50 - det) / det * 100.0) if det > 0 else 0.0
    st1 = "PASS" if abs(delta_pct) <= 2.0 else "WARN"
    rows.append(
        f"{badge(st1)} & Det. vs. MC P50 Reconciliation & "
        f"Det. {det:,.0f}\\,kWh vs. P50 {p50:,.0f}\\,kWh ({delta_pct:+.2f}\\%) \\\\"
    )

    # 2. Clear-Sky Index (Kc) sanity
    mean_kt = float(summ.get("mean_daytime_kt", 0.0))
    max_kt = max((float(m.get("mean_kt", 0.0)) for m in mr), default=0.0)
    st2 = "WARN" if (mean_kt > 1.05 or max_kt > 1.15) else "PASS"
    rows.append(
        f"{badge(st2)} & Clear-Sky Index ($K_c$) Plausibility & "
        f"Mean daytime $K_c={mean_kt:.3f}$, peak monthly $K_c={max_kt:.2f}$ \\\\"
    )

    # 3. Thermal plausibility & Voc design
    t_min = float(cl.get("temp_min_c", 0.0))
    t_mean = float(cl.get("temp_mean_c", 0.0))
    t_max = float(cl.get("temp_max_c", 0.0))
    cdd18 = float(cl.get("cdd18", 0.0))
    lat = abs(float(meta.get("lat_deg", 0.0)))
    elev = float(meta.get("elev_m", 0.0))
    voc_coeff = abs(float(cfg.get("voc_temp_coeff_pct_per_c", -0.27)))
    voc_boost = max(0.0, (25.0 - t_min) * voc_coeff)
    st3 = "WARN" if (lat < 50.0 and elev < 500.0 and (t_max < 20.0 or cdd18 == 0.0)) else "PASS"
    rows.append(
        f"{badge(st3)} & Thermal Range \\& Cold-$V_{{oc}}$ Margin & "
        f"{t_min:.1f}/{t_mean:.1f}/{t_max:.1f}$^\\circ$C (CDD18={cdd18:.0f}); $V_{{oc}}$ boost +{voc_boost:.1f}\\% at $T_{{\\min}}$ \\\\"
    )

    # 4. Inverter sizing (ILR) & clipping
    ilr = float(cfg.get("ilr", 1.0))
    clip_h = float(summ.get("clipped_hours", 0.0))
    st4 = "WARN" if (ilr < 0.90 or ilr > 1.35) else "PASS"
    rows.append(
        f"{badge(st4)} & Inverter Sizing (ILR) \\& Clipping & "
        f"ILR {ilr:.2f} (DC {cfg.get('total_rated_kwp',0):.2f}\\,kWp / AC {cfg.get('inverter_ac_max_kw',0):.1f}\\,kW), {clip_h:.0f}\\,h clipped \\\\"
    )

    # 5. Calendar completeness
    n_tot = len(partial_map)
    n_part = sum(1 for v in partial_map.values() if v)
    st5 = "WARN" if n_part > 0 else "PASS"
    rows.append(
        f"{badge(st5)} & Calendar Completeness & "
        f"{n_tot - n_part}/{n_tot} full months ({n_part} partial boundary month(s) excluded from extremes) \\\\"
    )

    # 6. Kriging geostatistics
    s_nug = float(dc.get("solar_nugget", 0.0))
    s_sill = float(dc.get("solar_sill", 1.0)) or 1.0
    t_nug = float(dc.get("temp_nugget", 0.0))
    t_sill = float(dc.get("temp_sill", 1.0)) or 1.0
    rows.append(
        f"{badge('INFO')} & Kriging Geostatistics & "
        f"Solar: {dc.get('solar_mean_stations',0):.0f} stn, nug/sill {s_nug/s_sill:.2f}; "
        f"Temp: {dc.get('temp_mean_stations',0):.0f} stn, nug/sill {t_nug/t_sill:.2f} \\\\"
    )

    mcp = meta.get("mcp", {})
    if mcp.get("applied") or mcp.get("warning"):
        mode = str(mcp.get("mode", "ground_only"))
        warn_msg = str(mcp.get("warning", "")).strip()
        if warn_msg or mcp.get("rate_limited"):
            st_mcp = "WARN"
            note = tex_escape(warn_msg or "Fallback triggered.")
        elif mode == "mcp_calibrated":
            r2 = float(mcp.get("ghi_r2", 0.0))
            st_mcp = "PASS" if r2 >= 0.70 else "INFO"
            ov_lbl = "exact" if mcp.get("exact_overlap") else "clim."
            note = (
                f"{int(mcp.get('ground_years',1))}-yr Ground $\\to$ {int(mcp.get('era5_years',10))}-yr ERA5 "
                f"({ov_lbl}, $R^2={r2:.2f}$, GHI {float(mcp.get('ghi_bias_pct',0)):+.1f}\\%, "
                f"T {float(mcp.get('temp_bias_c',0)):+.1f}$^\\circ$C)"
            )
        else:
            st_mcp = "INFO"
            note = f"Mode: {tex_escape(mode)} ({int(mcp.get('era5_years',0))}-yr ERA5)"
        rows.append(f"{badge(st_mcp)} & MCP \\& Data Provenance & {note} \\\\")

    return "\n".join(rows)


# ---------------------------------------------------------------------------
# 2. Horizon & Sun-Path
# ---------------------------------------------------------------------------
def solar_track(lat_deg, decl_deg):
    lat = math.radians(lat_deg)
    decl = math.radians(decl_deg)
    az_list, el_list, hr_list = [], [], []
    for h_min in range(-720, 721, 10):
        ha = math.radians(h_min / 60.0 * 15.0)
        sin_el = math.sin(lat) * math.sin(decl) + math.cos(lat) * math.cos(decl) * math.cos(ha)
        el = math.degrees(math.asin(max(-1.0, min(1.0, sin_el))))
        if el > -1.0:
            cos_az = (math.sin(decl) - math.sin(lat) * sin_el) / (math.cos(lat) * math.cos(math.radians(el)) + 1e-9)
            az = math.degrees(math.acos(max(-1.0, min(1.0, cos_az))))
            if ha > 0:
                az = 360.0 - az
            az_list.append(az)
            el_list.append(el)
            hr_list.append(12.0 + h_min / 60.0)
    return np.array(az_list), np.array(el_list), np.array(hr_list)


def solar_analemma(lat_deg, hour_local_mean):
    """Return (az_deg, el_deg) arrays over days 1..366 using Spencer's (1971) EoT."""
    lat = math.radians(lat_deg)
    az_list, el_list = [], []
    for day in range(1, 367):
        d = (day - 1) % 365 + 1
        b = 2.0 * math.pi * (d - 1) / 365.0
        decl = (
            0.006918
            - 0.399912 * math.cos(b)
            + 0.070257 * math.sin(b)
            - 0.006758 * math.cos(2.0 * b)
            + 0.000907 * math.sin(2.0 * b)
            - 0.002697 * math.cos(3.0 * b)
            + 0.001480 * math.sin(3.0 * b)
        )
        eot_min = 229.18 * (
            0.000075
            + 0.001868 * math.cos(b)
            - 0.032077 * math.sin(b)
            - 0.014615 * math.cos(2.0 * b)
            - 0.040849 * math.sin(2.0 * b)
        )
        tst = hour_local_mean + eot_min / 60.0
        ha = math.radians(15.0 * (tst - 12.0))
        sin_el = math.sin(lat) * math.sin(decl) + math.cos(lat) * math.cos(decl) * math.cos(ha)
        el = math.degrees(math.asin(max(-1.0, min(1.0, sin_el))))
        if el <= 0.0:
            az_list.append(float("nan"))
            el_list.append(float("nan"))
            continue
        cos_az = (math.sin(decl) - math.sin(lat) * sin_el) / (math.cos(lat) * math.cos(math.radians(el)) + 1e-9)
        az = math.degrees(math.acos(max(-1.0, min(1.0, cos_az))))
        if ha > 0.0:
            az = 360.0 - az
        az_list.append(az)
        el_list.append(el)
    return np.array(az_list), np.array(el_list)


def make_fig_horizon_sunpath(data, out_path):
    apply_report_style()
    meta = data.get("meta", {})
    lat = float(meta.get("lat_deg", 46.0))
    horizon_36 = meta.get("horizon_deg_36", [0.0] * 36)
    if len(horizon_36) != 36:
        horizon_36 = [0.0] * 36
    az_h = np.linspace(0, 360, 37)
    el_h = np.array(list(horizon_36) + [horizon_36[0]])

    fig, ax = plt.subplots(figsize=(8.2, 3.1))
    apply_report_style(ax)

    # Annual figure-8 solar analemmas (Equation of Time + declination)
    for h_an in [8, 10, 12, 14, 16]:
        an_az, an_el = solar_analemma(lat, float(h_an))
        ax.plot(
            an_az,
            an_el,
            color=SLATE,
            linewidth=1.0 if h_an == 12 else 0.85,
            alpha=0.72 if h_an == 12 else 0.55,
            label="Analemma (8–16h)" if h_an == 12 else None,
            zorder=3.5,
        )

    # June 21, Equinox, Dec 21 vector arcs + shaded-loss highlighting
    for decl, label, col, ls in [
        (23.44, "Jun 21 (Summer)", AMBER, "-"),
        (0.0, "Equinox", EMERALD, "--"),
        (-23.44, "Dec 21 (Winter)", SKY, "-."),
    ]:
        az, el, hrs = solar_track(lat, decl)
        order = np.argsort(az)
        az_s, el_s = az[order], el[order]
        ax.plot(az_s, el_s, color=col, linestyle=ls, linewidth=1.8, label=label, zorder=4)
        # Highlight horizon-shaded segments
        hor_interp = np.interp(az_s, az_h, el_h)
        shaded = el_s < hor_interp
        if np.any(shaded):
            ax.fill_between(az_s, np.maximum(0.0, el_s), hor_interp, where=shaded,
                            color=CRIMSON, alpha=0.22, lw=0, zorder=3)
        # Solar hour labels with white halo
        for h_target in [6, 9, 12, 15, 18]:
            idx = np.argmin(np.abs(hrs - h_target))
            if len(hrs) > 0 and abs(hrs[idx] - h_target) < 0.25 and el[idx] > 2.0:
                ax.scatter([az[idx]], [el[idx]], color=col, s=16, zorder=5)
                if decl == 23.44 or h_target == 12:
                    ax.text(az[idx], el[idx] + 2.2, f"{h_target}h", fontsize=6.8, fontweight="bold",
                            color=NAVY, ha="center", va="bottom",
                            bbox=dict(boxstyle="round,pad=0.10", facecolor="white", edgecolor="none", alpha=0.82), zorder=6)

    # DEM horizon silhouette
    ax.fill_between(az_h, 0, el_h, color=NAVY, alpha=0.78, lw=0, zorder=7, label="DEM Horizon")
    ax.plot(az_h, el_h, color=NAVY, linewidth=1.2, zorder=8)

    shadow_kwh = float(data.get("losses", {}).get("shadow_kwh", 0.0))
    nom_poa = float(data.get("losses", {}).get("nominal_poa_kwh", 1.0)) or 1.0
    ax.text(0.015, 0.93, f"Terrain Shading Loss: {shadow_kwh:.1f} kWh ({100.0*shadow_kwh/nom_poa:.2f}%)",
            transform=ax.transAxes, fontsize=7.5, fontweight="bold", color=NAVY, va="top",
            bbox=dict(boxstyle="round,pad=0.22", facecolor=ICE, edgecolor="#CBD5E1", lw=0.6), zorder=9)

    ax.set_xlim(0, 360)
    ax.set_ylim(0, 82)
    ax.set_xticks([0, 45, 90, 135, 180, 225, 270, 315, 360])
    ax.set_xticklabels(["N (0°)", "NE", "E (90°)", "SE", "S (180°)", "SW", "W (270°)", "NW", "N (360°)"], fontsize=7.5)
    ax.set_ylabel("Solar Elevation (°)", fontsize=8.5, color=SLATE)
    ax.set_title("360° Terrain Horizon Silhouette & Solar Ephemeris Tracks", fontsize=10, fontweight="bold", color=NAVY)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), fontsize=7.0, frameon=False, ncol=3)
    fig.tight_layout()
    fig.savefig(out_path, format="pdf", bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 3. Resource & Climate
# ---------------------------------------------------------------------------
def make_fig_resource_climate(data, out_path):
    apply_report_style()
    mr = data.get("climate", {}).get("monthly_resource", [])
    partial_map = detect_partial_months(data)
    months_raw = [m.get("month", "") for m in mr]
    def _short_mon(m):
        return m[2:] if (len(m) >= 7 and m[4] == "-") else m
    months_lbl = [f"{_short_mon(m)}*" if partial_map.get(m) else _short_mon(m) for m in months_raw]
    direct = np.array([m.get("direct_horiz_kwh_m2", 0.0) for m in mr], dtype=float)
    diffuse = np.array([m.get("diffuse_kwh_m2", 0.0) for m in mr], dtype=float)
    clearsky = np.array([m.get("clearsky_kwh_m2", 0.0) for m in mr], dtype=float)
    kt = np.array([m.get("mean_kt", 0.0) for m in mr], dtype=float)
    clear_d = np.array([m.get("clear_days", 0) for m in mr], dtype=float)
    partly_d = np.array([m.get("partly_cloudy_days", 0) for m in mr], dtype=float)
    overcast_d = np.array([m.get("overcast_days", 0) for m in mr], dtype=float)

    x = np.arange(len(months_raw))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.4, 3.1), gridspec_kw={"width_ratios": [1.3, 1.0]})
    apply_report_style(ax1)
    apply_report_style(ax2)

    # Left: Direct vs Diffuse GHI + Clear-Sky Ceiling + Kt overlay
    b1 = ax1.bar(x, direct, width=0.58, color=AMBER, label="Direct GHI", zorder=3)
    b2 = ax1.bar(x, diffuse, width=0.58, bottom=direct, color=SKY, alpha=0.85, label="Diffuse GHI", zorder=3)
    for idx, m in enumerate(months_raw):
        if partial_map.get(m):
            b1[idx].set_alpha(0.45)
            b2[idx].set_alpha(0.45)
    ax1.plot(x, clearsky, color=NAVY, linestyle="--", marker="o", markersize=3.2, linewidth=1.2, label="Clear-Sky", zorder=4)
    ax1.set_xticks(x)
    ax1.set_xticklabels(months_lbl, fontsize=6.8, rotation=30, ha="right")
    ax1.set_ylabel("Irradiation (kWh/m²)", fontsize=8, color=SLATE)
    ax1.set_title("Monthly GHI & Clear-Sky Ceiling", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)

    ax1_kt = ax1.twinx()
    ax1_kt.spines["top"].set_visible(False)
    ax1_kt.plot(x, kt, color=EMERALD, marker="s", markersize=2.8, linewidth=1.2, label="Mean Kt", zorder=5)
    kt_top = max(1.08, min(1.35, float(np.nanmax(kt)) + 0.08)) if len(kt) > 0 else 1.1
    ax1_kt.set_ylim(0, kt_top)
    ax1_kt.axhline(1.0, color=EMERALD, linestyle=":", linewidth=0.7, alpha=0.5)
    ax1_kt.set_ylabel("Clear-Sky Index (Kc)", fontsize=8, color=EMERALD)
    ax1_kt.tick_params(axis="y", labelsize=7, colors=EMERALD)

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1_kt.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, bbox_to_anchor=(0.5, -0.22), loc="upper center", fontsize=6.3, frameon=False, ncol=4)

    # Right: Weather regime bars
    ax2.bar(x, clear_d, width=0.6, color=AMBER, label="Clear", zorder=3)
    ax2.bar(x, partly_d, width=0.6, bottom=clear_d, color=SKY, alpha=0.75, label="Partly Cloudy", zorder=3)
    ax2.bar(x, overcast_d, width=0.6, bottom=clear_d + partly_d, color=SLATE, alpha=0.65, label="Overcast", zorder=3)
    ax2.set_xticks(x)
    ax2.set_xticklabels(months_lbl, fontsize=6.8, rotation=30, ha="right")
    ax2.set_ylabel("Days per Month", fontsize=8, color=SLATE)
    ax2.set_title("Monthly Weather Regimes (* = partial)", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)
    ax2.legend(bbox_to_anchor=(0.5, -0.22), loc="upper center", fontsize=6.5, frameon=False, ncol=3)

    fig.tight_layout()
    fig.savefig(out_path, format="pdf", bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 4. Temperature & Thermal
# ---------------------------------------------------------------------------
def make_fig_temp_thermal(data, out_path):
    apply_report_style()
    cl = data.get("climate", {})
    tmin = np.array(cl.get("daily_temp_min", []), dtype=float)
    tmean = np.array(cl.get("daily_temp_mean", []), dtype=float)
    tmax = np.array(cl.get("daily_temp_max", []), dtype=float)
    dates = parse_dates(cl.get("daily_dates", []))
    mt = cl.get("monthly_temp", [])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.4, 3.1), gridspec_kw={"width_ratios": [1.35, 1.0]})
    apply_report_style(ax1)
    apply_report_style(ax2)

    # Left: Daily Min-Max Ribbon + Mean + Edge-Padded Trend + 0C Frost Line
    if len(tmean) > 0:
        x_vals = dates if len(dates) == len(tmean) else np.arange(len(tmean))
        ax1.fill_between(x_vals, tmin, tmax, color=SKY, alpha=0.22, lw=0, label="Daily Min–Max", zorder=2)
        ax1.plot(x_vals, tmean, color=SLATE, linewidth=0.65, alpha=0.65, label="Daily Mean", zorder=3)
        smooth = rolling_mean_edge_padded(tmean, win=15)
        ax1.plot(x_vals, smooth, color=NAVY, linewidth=1.6, label="15-day Trend", zorder=4)
        ax1.axhline(0.0, color=CRIMSON, linestyle="--", linewidth=0.9, alpha=0.75, label="0 °C Frost", zorder=3)

        idx_min = int(np.argmin(tmin))
        idx_max = int(np.argmax(tmax))
        # Smart horizontal offset so annotations never collide with y-axis
        dx_min = 25 if idx_min < 40 else (-25 if idx_min > len(tmin) - 40 else 0)
        dx_max = 25 if idx_max < 40 else (-25 if idx_max > len(tmax) - 40 else 0)
        ax1.annotate(
            f"Min {tmin[idx_min]:.1f}°C",
            xy=(x_vals[idx_min], tmin[idx_min]),
            xytext=(dx_min, -14),
            textcoords="offset points",
            fontsize=6.8, color=NAVY, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color=NAVY, lw=0.7),
            ha="center", va="top",
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.8),
        )
        ax1.annotate(
            f"Max {tmax[idx_max]:.1f}°C",
            xy=(x_vals[idx_max], tmax[idx_max]),
            xytext=(dx_max, 12),
            textcoords="offset points",
            fontsize=6.8, color=CRIMSON, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=0.7),
            ha="center", va="bottom",
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.8),
        )
        ax1.set_ylim(float(np.min(tmin)) - 6.5, float(np.max(tmax)) + 7.5)
        if len(dates) == len(tmean):
            format_month_axis(ax1, dates)
        else:
            ax1.set_xlabel("Day of Analysis Period", fontsize=8, color=SLATE)

    ax1.set_ylabel("Ambient Temperature (°C)", fontsize=8, color=SLATE)
    ax1.set_title("Daily Temperature Envelope & Extremes", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)
    ax1.tick_params(labelsize=7)
    ax1.legend(bbox_to_anchor=(0.5, -0.22), loc="upper center", fontsize=6.3, frameon=False, ncol=4)

    # Right: Monthly Ambient vs Peak Cell Temp & Thermal Efficiency %
    months = [m.get("month", "")[2:] if (len(m.get("month", "")) >= 7 and m.get("month", "")[4] == "-") else m.get("month", "") for m in mt]
    m_amb = np.array([m.get("temp_mean", 0.0) for m in mt], dtype=float)
    m_cell = np.array([m.get("peak_cell_temp_c", 0.0) for m in mt], dtype=float)
    m_eff = np.array([m.get("thermal_eff_pct", 100.0) for m in mt], dtype=float)
    x = np.arange(len(months))
    w = 0.36
    ax2.bar(x - w / 2, m_amb, width=w, color=SKY, label="Mean Amb (°C)", zorder=3)
    ax2.bar(x + w / 2, m_cell, width=w, color=AMBER, label="Peak Cell (°C)", zorder=3)
    ax2.set_xticks(x)
    ax2.set_xticklabels(months, fontsize=6.8, rotation=30, ha="right")
    ax2.set_ylabel("Temperature (°C)", fontsize=8, color=SLATE)
    ax2.set_title("Cell Thermal Loading & Efficiency", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)

    ax2_eff = ax2.twinx()
    ax2_eff.spines["top"].set_visible(False)
    ax2_eff.plot(x, m_eff, color=EMERALD, marker="o", markersize=3.2, linewidth=1.3, label="Thermal Eff. (%)", zorder=5)
    ax2_eff.set_ylabel("Thermal Eff. (%)", fontsize=8, color=EMERALD)
    ax2_eff.tick_params(axis="y", labelsize=7, colors=EMERALD)

    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2_eff.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, bbox_to_anchor=(0.5, -0.22), loc="upper center", fontsize=6.2, frameon=False, ncol=3)

    fig.tight_layout()
    fig.savefig(out_path, format="pdf", bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 5. Orientation Sensitivity
# ---------------------------------------------------------------------------
def make_fig_orientation_sensitivity(data, out_path):
    apply_report_style()
    sens = data.get("sensitivity", {})
    planes = data.get("planes_results", [])
    tilts = np.array(sens.get("tilt_grid_deg", []), dtype=float)
    p10 = np.array(sens.get("tilt_curve_opt_az_p10", []), dtype=float)
    p50 = np.array(sens.get("tilt_curve_opt_az_p50", []), dtype=float)
    p90 = np.array(sens.get("tilt_curve_opt_az_p90", []), dtype=float)

    az_grid = np.array(sens.get("az_grid_deg", []), dtype=float)
    grid_2d = np.array(sens.get("grid_2d_pct_of_opt", []), dtype=float)
    opt_p50 = sens.get("opt_p50", {})

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.4, 3.2), gridspec_kw={"width_ratios": [1.05, 1.15]})
    apply_report_style(ax1)
    apply_report_style(ax2)

    # Left: 1D Yield(tilt)
    if len(tilts) > 0 and len(p50) == len(tilts):
        if np.any(p10 < p50):
            summ = data.get("summary", {})
            k50 = float(summ.get("kwh_p50", 0.0))
            k10 = float(summ.get("kwh_p10", 0.0))
            k90 = float(summ.get("kwh_p90", 0.0))
            if k50 > 0.0 and k10 >= k50 >= k90 > 0.0:
                p10 = p50 * (k10 / k50)
                p90 = p50 * (k90 / k50)
            else:
                p10 = np.maximum(p10, p50)
                p90 = np.minimum(p90, p50)
        ax1.fill_between(tilts, p90, p10, color=SKY, alpha=0.22, lw=0, label="P10–P90 Band", zorder=2)
        ax1.plot(tilts, p50, color=NAVY, linewidth=1.8, label="P50 (Opt. Az)", zorder=4)
        ax1.plot(tilts, p90, color=AMBER, linestyle="--", linewidth=1.3, label="Bankable P90", zorder=4)

    for i, pl in enumerate(planes):
        pt = float(pl.get("tilt_deg", 0.0))
        py = float(pl.get("specific_yield_p50", 0.0))
        pl_lbl = f"P{i+1}" if len(planes) > 1 else pl.get("name", "Selected").replace(" (Auto)", "")
        ax1.axvline(pt, color=EMERALD, linestyle=":", linewidth=1.0, zorder=3)
        ax1.scatter([pt], [py], color=EMERALD, edgecolor="white", s=45, zorder=6)
        ax1.annotate(
            pl_lbl,
            xy=(pt, py),
            xytext=(0, -14 if i % 2 == 0 else 12),
            textcoords="offset points",
            fontsize=7.5, fontweight="bold", color=EMERALD, ha="center", va="center",
            arrowprops=dict(arrowstyle="-", color=EMERALD, lw=0.7),
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85),
            zorder=7,
        )

    ax1.set_xlabel("Tilt Angle (°)", fontsize=8, color=SLATE)
    ax1.set_ylabel("Specific Yield (kWh/kWp)", fontsize=8, color=SLATE)
    ax1.set_title("1D Tilt Sensitivity & Roof Planes", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)
    ax1.tick_params(labelsize=7)
    ax1.legend(bbox_to_anchor=(0.5, -0.22), loc="upper center", fontsize=6.4, frameon=False, ncol=3)

    # Right: 2D Tilt x Azimuth % of Optimal contour heatmap
    if grid_2d.ndim == 2 and len(az_grid) > 0 and len(tilts) > 0:
        if grid_2d.shape == (len(tilts), len(az_grid)):
            Z = grid_2d
        elif grid_2d.shape == (len(az_grid), len(tilts)):
            Z = grid_2d.T
        else:
            Z = grid_2d
        cf = ax2.contourf(az_grid, tilts, Z, levels=16, cmap="viridis", zorder=1)
        cs = ax2.contour(az_grid, tilts, Z, levels=[70, 80, 90, 95, 98], colors="white", linewidths=0.6, alpha=0.75, zorder=2)
        ax2.clabel(cs, inline=True, fontsize=6.5, fmt="%.0f%%")
        cbar = fig.colorbar(cf, ax=ax2, pad=0.02)
        cbar.set_label("% of Optimal", fontsize=7.5, color=SLATE)
        cbar.ax.tick_params(labelsize=7)

    opt_az = float(opt_p50.get("azimuth_deg", 180)) if opt_p50 else 180.0
    opt_t = float(opt_p50.get("tilt_deg", 35)) if opt_p50 else 35.0
    if opt_p50:
        ax2.scatter([opt_az], [opt_t], marker="*", s=115, color=AMBER, edgecolor="white", linewidth=0.8, zorder=6)

    # Numbered roof-side pins with smart offset away from Optimum star
    for i, pl in enumerate(planes):
        paz = float(pl.get("azimuth_deg", 180))
        pt = float(pl.get("tilt_deg", 30))
        pl_lbl = f"P{i+1}" if len(planes) > 1 else pl.get("name", "Selected").replace(" (Auto)", "")
        ax2.scatter([paz], [pt], s=50, color=CRIMSON, edgecolor="white", linewidth=0.8, zorder=7)
        near_opt = abs(paz - opt_az) < 25.0 and abs(pt - opt_t) < 15.0
        ox = 16 if (near_opt and paz >= opt_az) else (-16 if near_opt else 0)
        oy = -14 if near_opt else 12
        ax2.annotate(
            pl_lbl,
            xy=(paz, pt),
            xytext=(ox, oy),
            textcoords="offset points",
            fontsize=7.0, fontweight="bold", color="white", ha="center", va="center",
            bbox=dict(boxstyle="circle,pad=0.14", facecolor=CRIMSON, edgecolor="white", lw=0.6),
            arrowprops=dict(arrowstyle="-", color="white", lw=0.8) if near_opt else None,
            zorder=8,
        )

    # House Reference Frame vertical lines & markers
    house_frame = data.get("config", {}).get("house_frame", {})
    house_sides = sens.get("house_sides", [])
    if house_frame.get("enabled"):
        for sd in house_frame.get("sides", []):
            haz = float(sd.get("azimuth_deg", 0.0))
            lbl = sd.get("label", "").replace("Ref ", "R-").replace("House ", "R-")
            ax2.axvline(haz, color="#38BDF8", linestyle="--", linewidth=1.0, alpha=0.85, zorder=4)
            ax2.text(haz, 84.0, lbl, fontsize=6.3, fontweight="bold", color="#0284C7",
                     ha="center", va="top",
                     bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="#38BDF8", lw=0.5, alpha=0.88),
                     zorder=8)
        for hs in house_sides:
            ax2.scatter([hs.get("azimuth_deg", 180)], [hs.get("tilt_deg", 30)],
                        marker="D", s=36, color="#0D9488", edgecolor="white", linewidth=0.7, zorder=7)

    ax2.set_xlabel("Azimuth (°; 180=South)", fontsize=8, color=SLATE)
    ax2.set_ylabel("Tilt (°)", fontsize=8, color=SLATE)
    ax2.set_title("2D Orientation Surface (% of Optimal)", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)
    ax2.tick_params(labelsize=7)

    fig.tight_layout()
    fig.savefig(out_path, format="pdf", bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 6. Production Time-Series & Loss Waterfall
# ---------------------------------------------------------------------------
def make_fig_production_waterfall(data, out_path):
    apply_report_style()
    ts = data.get("timeseries", {})
    ac_mean = np.array(ts.get("ac_mean_kw", []), dtype=float)
    ac_p10 = np.array(ts.get("ac_p10_kw", []), dtype=float)
    ac_p90 = np.array(ts.get("ac_p90_kw", []), dtype=float)
    dates = parse_dates(ts.get("labels", []))

    losses = data.get("losses", {})
    nom = float(losses.get("nominal_poa_kwh", 1.0))
    stages = [
        ("Nominal POA", nom, 0.0, NAVY),
        ("Shadow", -float(losses.get("shadow_kwh", 0.0)), None, CRIMSON),
        ("IAM", -float(losses.get("iam_kwh", 0.0)), None, CRIMSON),
        ("Thermal", -float(losses.get("thermal_kwh", 0.0)), None, AMBER),
        ("System", -float(losses.get("system_kwh", 0.0)), None, AMBER),
        ("Inv. Eff.", -float(losses.get("inverter_eff_kwh", 0.0)), None, SLATE),
        ("Clipping", -float(losses.get("clipping_kwh", 0.0)), None, SLATE),
        ("Net AC", float(losses.get("net_ac_kwh", 0.0)), None, EMERALD),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.4, 3.2), gridspec_kw={"width_ratios": [1.15, 1.05]})
    apply_report_style(ax1)
    apply_report_style(ax2)

    # Left: Daily AC Power Profile (translucent daily + crisp 14-day rolling mean on calendar dates)
    if len(ac_mean) > 0:
        x_vals = dates if len(dates) == len(ac_mean) else np.arange(len(ac_mean))
        if len(ac_p10) == len(ac_mean) and len(ac_p90) == len(ac_mean):
            ax1.fill_between(x_vals, ac_p90, ac_p10, color=SKY, alpha=0.18, lw=0, label="P10–P90", zorder=2)
        ax1.plot(x_vals, ac_mean, color=SKY, linewidth=0.55, alpha=0.45, label="Daily Mean", zorder=3)
        smooth = rolling_mean_edge_padded(ac_mean, win=15)
        ax1.plot(x_vals, smooth, color=NAVY, linewidth=1.7, label="14-day Trend", zorder=4)
        if len(dates) == len(ac_mean):
            format_month_axis(ax1, dates)
        else:
            ax1.set_xlabel(f"Time ({ts.get('mode', 'daily').capitalize()} steps)", fontsize=8, color=SLATE)
    ax1.set_ylabel("Daily Mean AC Power (kW)", fontsize=8, color=SLATE)
    ax1.set_title("Daily AC Power Profile & 14-Day Trend", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)
    ax1.tick_params(labelsize=7)
    ax1.legend(bbox_to_anchor=(0.5, -0.22), loc="upper center", fontsize=6.5, frameon=False, ncol=3)

    # Right: Step-down Energy Loss Waterfall with connecting lines
    running = nom
    x_pos = np.arange(len(stages))
    for i, (lbl, val, _, col) in enumerate(stages):
        if i == 0 or i == len(stages) - 1:
            ax2.bar(i, val, width=0.56, color=col, zorder=3)
            ax2.text(i, val + nom * 0.02, f"{val:,.0f}", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color=col)
            if i == 0:
                ax2.plot([i + 0.28, i + 0.72], [val, val], color=SLATE, linestyle=":", linewidth=0.7, zorder=2)
        else:
            bottom = running + val
            ax2.bar(i, -val, bottom=bottom, width=0.56, color=col, zorder=3)
            pct = (val / nom * 100.0) if nom > 0 else 0.0
            if abs(val) >= 1.0:
                ax2.text(i, bottom - val + nom * 0.02, f"{pct:.1f}%", ha="center", va="bottom", fontsize=6.2, color=col)
            else:
                ax2.text(i, bottom - val + nom * 0.02, "0%", ha="center", va="bottom", fontsize=6.0, color=SLATE)
            ax2.plot([i + 0.28, i + 0.72], [bottom, bottom], color=SLATE, linestyle=":", linewidth=0.7, zorder=2)
            running = bottom

    ax2.set_xticks(x_pos)
    ax2.set_xticklabels([s[0] for s in stages], fontsize=6.8, rotation=30, ha="right")
    ax2.set_ylabel("Energy (kWh)", fontsize=8, color=SLATE)
    ax2.set_ylim(0, nom * 1.15)
    ax2.set_title("Energy Loss Cascade (Deterministic)", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)
    ax2.tick_params(axis="y", labelsize=7)

    fig.tight_layout()
    fig.savefig(out_path, format="pdf", bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 7. Seasonal Diurnal & Hour x Month Heatmap
# ---------------------------------------------------------------------------
def make_fig_diurnal_heatmap(data, out_path):
    apply_report_style()
    ts = data.get("timeseries", {})
    diurnal = ts.get("seasonal_diurnal_kw", {})
    hm = np.array(ts.get("hour_month_heatmap_kw", np.zeros((12, 24))), dtype=float)
    if hm.shape == (24, 12):
        hm = hm.T

    tz_off, tz_lbl = get_local_tz_offset(data)
    if tz_off != 0:
        hm = np.roll(hm, shift=tz_off, axis=1)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.4, 3.2), gridspec_kw={"width_ratios": [1.0, 1.15]})
    apply_report_style(ax1)
    apply_report_style(ax2)

    hrs = np.arange(24)
    for season, col, ls in [("DJF", SKY, "-."), ("MAM", EMERALD, "--"), ("JJA", AMBER, "-"), ("SON", NAVY, ":")]:
        vals = np.array(diurnal.get(season, [0.0] * 24), dtype=float)
        if len(vals) == 24:
            if tz_off != 0:
                vals = np.roll(vals, shift=tz_off)
            ax1.plot(hrs, vals, color=col, linestyle=ls, linewidth=1.7, label=season, zorder=3)

    disp = data.get("dispatch", {})
    if disp.get("active"):
        d_load = np.array(disp.get("diurnal_load_kw", [0.0] * 24), dtype=float)
        if len(d_load) == 24:
            ax1.plot(hrs, d_load, color=CRIMSON, linestyle="--", linewidth=1.6, label="Load", zorder=4)

    ax1.axvline(12, color=SLATE, linestyle=":", linewidth=0.8, alpha=0.6, zorder=2)
    ax1.set_xlim(0, 23)
    ax1.set_xticks([0, 4, 8, 12, 16, 20])
    ax1.set_xlabel(f"Hour of Day ({tz_lbl})", fontsize=8, color=SLATE)
    ax1.set_ylabel("Mean Power (kW)", fontsize=8, color=SLATE)
    ax1.set_title("Seasonal Diurnal AC & Load Profile", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)
    ax1.tick_params(labelsize=7)
    ax1.legend(bbox_to_anchor=(0.5, -0.22), loc="upper center", fontsize=6.5, frameon=False, ncol=5)

    mb = disp.get("monthly_balance", [])
    if disp.get("active") and len(mb) > 0:
        m_lbls = [str(m.get("month", ""))[2:] if (len(str(m.get("month", ""))) >= 7 and str(m.get("month", ""))[4] == "-") else str(m.get("month", "")) for m in mb]
        dir_v = np.array([float(m.get("direct_pv_kwh", 0.0)) for m in mb], dtype=float)
        dis_v = np.array([float(m.get("batt_discharge_kwh", 0.0)) for m in mb], dtype=float)
        imp_v = np.array([float(m.get("grid_import_kwh", 0.0)) for m in mb], dtype=float)
        exp_v = np.array([float(m.get("grid_export_kwh", 0.0)) for m in mb], dtype=float)
        xm = np.arange(len(m_lbls))
        ax2.bar(xm, dir_v, width=0.58, color=EMERALD, label="Direct PV", zorder=3)
        if np.any(dis_v > 0.1):
            ax2.bar(xm, dis_v, width=0.58, bottom=dir_v, color=SKY, label="Battery", zorder=3)
        ax2.bar(xm, imp_v, width=0.58, bottom=dir_v + dis_v, color=SLATE, alpha=0.65, label="Grid Buy", zorder=3)
        ax2.set_xticks(xm)
        ax2.set_xticklabels(m_lbls, fontsize=6.8, rotation=30, ha="right")
        ax2.set_ylabel("Load & Supply (kWh/mo)", fontsize=8, color=SLATE)
        ax2.set_title("Monthly Household Energy Balance", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)
        ax2.tick_params(axis="y", labelsize=7)
        h1, l1 = ax2.get_legend_handles_labels()
        if np.any(exp_v > 0.1):
            ax2_exp = ax2.twinx()
            ax2_exp.spines["top"].set_visible(False)
            ax2_exp.plot(xm, exp_v, color=AMBER, marker="o", markersize=2.8, linewidth=1.3, label="Grid Sell", zorder=4)
            ax2_exp.set_ylabel("Grid Sell (kWh/mo)", fontsize=7.5, color=AMBER)
            ax2_exp.tick_params(axis="y", labelsize=7, colors=AMBER)
            ax2_exp.set_ylim(0, float(np.max(exp_v)) * 1.18)
            h2, l2 = ax2_exp.get_legend_handles_labels()
            ax2.legend(h1 + h2, l1 + l2, bbox_to_anchor=(0.5, -0.22), loc="upper center", fontsize=6.0, frameon=False, ncol=4)
        else:
            ax2.legend(h1, l1, bbox_to_anchor=(0.5, -0.22), loc="upper center", fontsize=6.2, frameon=False, ncol=4)
    else:
        im = ax2.imshow(hm, aspect="auto", origin="lower", cmap="inferno", interpolation="nearest")
        ax2.axvline(12, color="white", linestyle=":", linewidth=0.7, alpha=0.55)
        ax2.set_xticks([0, 4, 8, 12, 16, 20, 23])
        ax2.set_yticks(np.arange(12))
        ax2.set_yticklabels(["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"], fontsize=7)
        ax2.set_xlabel(f"Hour of Day ({tz_lbl})", fontsize=8, color=SLATE)
        ax2.set_title("Hour × Month Generation Heatmap (kW)", fontsize=9.5, fontweight="bold", color=NAVY, pad=28)
        ax2.tick_params(axis="x", labelsize=7)
        cbar = fig.colorbar(im, ax=ax2, pad=0.02)
        cbar.set_label("AC Power (kW)", fontsize=7.5, color=SLATE)
        cbar.ax.tick_params(labelsize=7)

    fig.tight_layout()
    fig.savefig(out_path, format="pdf", bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 8. UQ & Bankability
# ---------------------------------------------------------------------------
def make_fig_uq_bankability(data, out_path):
    apply_report_style()
    uq = data.get("uq", {})
    summ = data.get("summary", {})
    dc = data.get("data_confidence", {})
    my = data.get("timeseries", {}).get("monthly_yield", [])
    partial_map = detect_partial_months(data)
    dates = parse_dates(data.get("timeseries", {}).get("labels", []))

    fig, axes = plt.subplots(2, 2, figsize=(8.4, 4.8))
    ax_bar, ax_fan, ax_hist, ax_attr = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]
    for a in (ax_bar, ax_fan, ax_hist, ax_attr):
        apply_report_style(a)

    # Top-left: 10-Year Historical Track Record (if >=3 years) else Monthly P50 Yield bars
    annual_years = uq.get("annual_years", [])
    full_yrs = [ay for ay in annual_years if ay.get("is_full_year")]
    if len(full_yrs) >= 3:
        yrs = [str(ay.get("year", "")) for ay in full_yrs]
        y_vals = np.array([float(ay.get("ac_det_kwh", 0.0)) for ay in full_yrs], dtype=float)
        x = np.arange(len(yrs))
        ax_bar.bar(x, y_vals, width=0.58, color=NAVY, alpha=0.88, zorder=3)
        p50_v = float(summ.get("kwh_p50", 0.0))
        p90_1y = float(uq.get("kwh_p90_1yr", summ.get("kwh_p90", 0.0)))
        p90_lf = float(uq.get("kwh_p90_life", p90_1y))
        ax_bar.axhline(p50_v, color=EMERALD, linestyle="-", linewidth=1.3, label=f"Mean P50 ({p50_v:,.0f})", zorder=4)
        ax_bar.axhline(p90_1y, color=AMBER, linestyle="--", linewidth=1.2, label=f"1-yr P90 ({p90_1y:,.0f})", zorder=4)
        ax_bar.axhline(p90_lf, color=SKY, linestyle=":", linewidth=1.2, label=f"25-yr P90 ({p90_lf:,.0f})", zorder=4)
        ax_bar.set_xticks(x)
        ax_bar.set_xticklabels(yrs, fontsize=6.5, rotation=30, ha="right")
        ax_bar.set_ylim(0, max(float(np.max(y_vals)), p50_v) * 1.18)
        ax_bar.set_ylabel("Annual Energy (kWh)", fontsize=7.5, color=SLATE)
        ax_bar.set_title(f"Historical Annual Yield ({len(full_yrs)}-Yr Track Record)", fontsize=8.8, fontweight="bold", color=NAVY, pad=14)
        ax_bar.tick_params(axis="y", labelsize=7)
        ax_bar.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), fontsize=6.0, frameon=False, ncol=2)
    else:
        months_raw = [m.get("month", "") for m in my]
        months_lbl = [f"{m[2:]}*" if (partial_map.get(m) and len(m) >= 7 and m[4] == "-") else (m[2:] if (len(m) >= 7 and m[4] == "-") else m) for m in months_raw]
        m_p10 = np.array([m.get("ac_p10_kwh", 0.0) for m in my], dtype=float)
        m_p50 = np.array([m.get("ac_p50_kwh", 0.0) for m in my], dtype=float)
        m_p90 = np.array([m.get("ac_p90_kwh", 0.0) for m in my], dtype=float)
        x = np.arange(len(months_raw))
        yerr_lo = np.maximum(0.0, m_p50 - m_p90)
        yerr_hi = np.maximum(0.0, m_p10 - m_p50)
        bars = ax_bar.bar(x, m_p50, width=0.58, color=NAVY, alpha=0.88, label="P50", zorder=3)
        for idx, m in enumerate(months_raw):
            if partial_map.get(m):
                bars[idx].set_alpha(0.45)
        ax_bar.errorbar(x, m_p50, yerr=[yerr_lo, yerr_hi], fmt="none", ecolor=AMBER, elinewidth=1.4, capsize=2.5, label="P10–P90", zorder=4)
        ax_bar.set_xticks(x)
        ax_bar.set_xticklabels(months_lbl, fontsize=6.2, rotation=30, ha="right")
        ax_bar.set_ylabel("Energy (kWh)", fontsize=7.5, color=SLATE)
        ax_bar.set_title("Monthly P50 Yield & P10–P90 Spread", fontsize=8.8, fontweight="bold", color=NAVY, pad=14)
        ax_bar.tick_params(axis="y", labelsize=7)
        ax_bar.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=6.5, frameon=False, ncol=2)

    # Top-right: 25-Year Cumulative Cash Flow (if economics enabled) else Cumulative Yield Fan Chart
    econ = data.get("economics", {})
    cf_yrs = econ.get("cashflow_years", [])
    cf_p50 = econ.get("cum_cashflow_p50_eur", [])
    cf_p90 = econ.get("cum_cashflow_p90_eur", [])
    if econ.get("enabled") and len(cf_yrs) > 1 and len(cf_p50) == len(cf_yrs):
        cy = np.array(cf_yrs, dtype=float)
        c50 = np.array(cf_p50, dtype=float) / 1000.0
        c90 = np.array(cf_p90, dtype=float) / 1000.0
        ax_fan.axhline(0.0, color=SLATE, linestyle="-", linewidth=0.8, alpha=0.7, zorder=2)
        ax_fan.fill_between(cy, c90, c50, color=EMERALD, alpha=0.18, lw=0, zorder=2)
        ax_fan.plot(cy, c50, color=NAVY, linewidth=1.7, label="P50 Cash Flow", zorder=4)
        ax_fan.plot(cy, c90, color=AMBER, linestyle="--", linewidth=1.2, label="P90 Cash Flow", zorder=4)
        pv_only_cf = data.get("dispatch", {}).get("pv_only_cum_cashflow_p50_eur", [])
        if len(pv_only_cf) == len(cy):
            ax_fan.plot(cy, np.array(pv_only_cf, dtype=float) / 1000.0, color=SKY, linestyle=":", linewidth=1.4, label="PV-Only (P50)", zorder=3)
        pb50 = float(econ.get("payback_years_p50", 0.0))
        if 0.0 < pb50 < cy[-1]:
            ax_fan.scatter([pb50], [0.0], color=EMERALD, s=36, zorder=5)
            ax_fan.annotate(f"Payback {pb50:.1f} yr", xy=(pb50, 0.0), xytext=(pb50 + 1.5, -max(2.0, abs(c50[0]) * 0.45)),
                            fontsize=6.5, fontweight="bold", color=EMERALD,
                            arrowprops=dict(arrowstyle="->", color=EMERALD, lw=0.8))
        ax_fan.set_xlabel("Project Year", fontsize=7.5, color=SLATE)
        ax_fan.set_ylabel("Cumulative Cash Flow (k€)", fontsize=7.5, color=SLATE)
        ax_fan.set_title("25-Year Cumulative Cash Flow (incl. O&M & Inv.)", fontsize=8.8, fontweight="bold", color=NAVY, pad=14)
        ax_fan.tick_params(labelsize=7)
        ax_fan.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=6.3, frameon=False, ncol=2)
    else:
        c_p10 = np.array(uq.get("cumulative_p10_mwh", []), dtype=float)
        c_p50 = np.array(uq.get("cumulative_p50_mwh", []), dtype=float)
        c_p90 = np.array(uq.get("cumulative_p90_mwh", []), dtype=float)
        c_cvar = np.array(uq.get("cumulative_cvar95_mwh", []), dtype=float)
        if len(c_p50) > 0:
            cx = dates if len(dates) == len(c_p50) else np.arange(len(c_p50))
            ax_fan.fill_between(cx, c_p90, c_p10, color=SKY, alpha=0.25, lw=0, label="P10–P90", zorder=2)
            ax_fan.plot(cx, c_p50, color=NAVY, linewidth=1.6, label="P50", zorder=4)
            ax_fan.plot(cx, c_p90, color=AMBER, linestyle="--", linewidth=1.2, label="P90", zorder=4)
            if len(c_cvar) == len(c_p50):
                ax_fan.plot(cx, c_cvar, color=CRIMSON, linestyle=":", linewidth=1.2, label="CVaR-95%", zorder=4)
            if len(dates) == len(c_p50):
                format_month_axis(ax_fan, dates)
            else:
                ax_fan.set_xlabel("Time Step", fontsize=7.5, color=SLATE)
            ax_fan.text(0.97, 0.08, f"Final P90–P10:\n{c_p90[-1]:.2f}–{c_p10[-1]:.2f} MWh",
                        transform=ax_fan.transAxes, fontsize=6.5, color=NAVY, ha="right", va="bottom",
                        bbox=dict(boxstyle="round,pad=0.2", facecolor=ICE, edgecolor="#CBD5E1", lw=0.6))
        ax_fan.set_ylabel("Cumulative Yield (MWh)", fontsize=7.5, color=SLATE)
        ax_fan.set_title("Cumulative Yield Fan Chart", fontsize=8.8, fontweight="bold", color=NAVY, pad=14)
        ax_fan.tick_params(axis="y", labelsize=7)
        ax_fan.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=6.3, ncol=2, frameon=False)

    # Bottom-left: Full Bankable 1-Year Yield PDF + Exceedance S-Curve + P90/P50/P10 markers
    p50_val = float(summ.get("kwh_p50", 0.0))
    sig_1yr = float(uq.get("sigma_total_1yr_pct", 0.0))
    if p50_val > 0 and sig_1yr > 0.1:
        std_1yr = p50_val * sig_1yr / 100.0
        xs = np.linspace(p50_val - 3.2 * std_1yr, p50_val + 3.2 * std_1yr, 160)
        pdf = np.exp(-0.5 * ((xs - p50_val) / std_1yr) ** 2)
        ax_hist.fill_between(xs, 0, pdf, color=NAVY, alpha=0.28, lw=0, zorder=2)
        ax_hist.plot(xs, pdf, color=NAVY, linewidth=1.3, zorder=3)
        ax_hist.set_ylim(0, 1.18)
        ax_hist.set_yticks([])
        ax_hist.set_ylabel("Rel. Density", fontsize=7.5, color=NAVY)
    else:
        samples = np.array(uq.get("kwh_samples", []), dtype=float)
        if len(samples) > 0:
            ax_hist.hist(samples, bins=22, color=NAVY, alpha=0.72, edgecolor="white", linewidth=0.5, zorder=2)
        ax_hist.set_ylabel("MC Count", fontsize=7.5, color=NAVY)
    ex_x = np.array(uq.get("exceedance_x_kwh", []), dtype=float)
    ex_p = np.array(uq.get("exceedance_prob_pct", []), dtype=float)
    ax_hist_s = ax_hist.twinx()
    ax_hist_s.spines["top"].set_visible(False)
    if len(ex_x) > 0 and len(ex_p) == len(ex_x):
        ax_hist_s.plot(ex_x, ex_p, color=AMBER, linewidth=1.6, zorder=5)
    for val, lbl, col in [
        (summ.get("kwh_p90"), "P90", AMBER),
        (summ.get("kwh_p50"), "P50", EMERALD),
        (summ.get("kwh_p10"), "P10", SKY),
    ]:
        if val is not None:
            ax_hist.axvline(float(val), color=col, linestyle="--", linewidth=1.1, zorder=6)
            ax_hist.text(float(val), ax_hist.get_ylim()[1] * 0.94, lbl, fontsize=6.2, fontweight="bold",
                         color=col, ha="center", va="top",
                         bbox=dict(boxstyle="round,pad=0.1", facecolor="white", edgecolor="none", alpha=0.85), zorder=7)
    ax_hist.set_xlabel("Annual Yield (kWh)", fontsize=7.5, color=SLATE)
    ax_hist_s.set_ylabel("Exceedance Prob. (%)", fontsize=7.5, color=AMBER)
    ax_hist.set_title("Bankable 1-Yr Yield Distribution & Exceedance", fontsize=8.8, fontweight="bold", color=NAVY, pad=10)
    ax_hist.tick_params(labelsize=6.8)
    ax_hist_s.tick_params(labelsize=6.8, colors=AMBER)

    # Bottom-right: 1-Yr Uncertainty Budget (matches C++ sigma_total_1yr_pct; excludes multi-yr degradation)
    s_iav = float(uq.get("sigma_iav_pct", 4.5))
    s_krg = float(uq.get("sigma_kriging_pct", 0.5))
    mcp_applied = bool(data.get("site_meta", {}).get("mcp", {}).get("applied", False))
    s_dat = 0.0 if mcp_applied else float(uq.get("sigma_data_pct", 2.5))
    s_mod = float(uq.get("sigma_model_pct", 2.5))
    tot_v = s_iav**2 + s_krg**2 + s_dat**2 + s_mod**2
    if tot_v <= 0:
        tot_v = 1.0
    iav_lbl = "IAV (Empirical)" if uq.get("iav_is_empirical") else "IAV (Est.)"
    items = [
        (iav_lbl, 100.0 * (s_iav**2) / tot_v, s_iav, NAVY),
        ("PV Model", 100.0 * (s_mod**2) / tot_v, s_mod, AMBER),
        ("Kriging/MCP", 100.0 * (s_krg**2) / tot_v, s_krg, SLATE),
    ]
    if s_dat > 0.0:
        items.insert(1, ("Data/Sensor", 100.0 * (s_dat**2) / tot_v, s_dat, SKY))
    y_pos = np.arange(len(items))
    ax_attr.barh(y_pos, [it[1] for it in items], color=[it[3] for it in items], height=0.58, zorder=3)
    for idx, (lbl, pct, sig, col) in enumerate(items):
        ax_attr.text(pct + 1.5, idx, f"{pct:.1f}% (σ={sig:.1f}%)", va="center", ha="left", fontsize=6.2, color=NAVY)
    ax_attr.set_yticks(y_pos)
    ax_attr.set_yticklabels([it[0] for it in items], fontsize=6.8)
    ax_attr.invert_yaxis()
    ax_attr.set_xlim(0, 100)
    ax_attr.set_xlabel("1-Yr Variance Share (%)", fontsize=7.5, color=SLATE)
    ax_attr.set_title("Bankability Uncertainty Budget (1-Yr)", fontsize=8.8, fontweight="bold", color=NAVY, pad=10)
    ax_attr.tick_params(axis="x", labelsize=7)

    fig.tight_layout()
    fig.savefig(out_path, format="pdf", bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


def make_fig_sizing_sensitivity(data, out_path):
    apply_report_style()
    sw = data.get("sizing_sweep", {})
    cfg = data.get("config", {})
    econ_cfg = cfg.get("economics", {})
    if not sw.get("active"):
        fig, ax = plt.subplots(figsize=(8.4, 3.2))
        ax.axis("off")
        fig.savefig(out_path, format="pdf", bbox_inches="tight", pad_inches=0.06)
        plt.close(fig)
        return

    pv_g = np.array(sw.get("pv_grid_kwp", []), dtype=float)
    b_g = np.array(sw.get("batt_grid_kwh", []), dtype=float)
    npv_g = np.array(sw.get("npv_grid_eur", []), dtype=float) / 1000.0
    aut_g = np.array(sw.get("autarky_grid_pct", []), dtype=float)
    sel_pv = float(cfg.get("total_rated_kwp", 10.0))
    sel_b = float(econ_cfg.get("battery_kwh", 0.0))
    opt_pv = float(sw.get("opt_pv_kwp", sel_pv))
    opt_b = float(sw.get("opt_batt_kwh", sel_b))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8.4, 3.4), gridspec_kw={"width_ratios": [1.15, 1.0]})
    apply_report_style(ax1)
    apply_report_style(ax2)

    if npv_g.ndim == 2 and len(pv_g) > 1 and len(b_g) > 1:
        cf = ax1.contourf(b_g, pv_g, npv_g, levels=16, cmap="viridis", zorder=1)
        cs = ax1.contour(b_g, pv_g, npv_g, levels=6, colors="white", linewidths=0.6, alpha=0.8, zorder=2)
        ax1.clabel(cs, inline=True, fontsize=6.2, fmt="€%.1fk")
        cbar = fig.colorbar(cf, ax=ax1, pad=0.02)
        cbar.set_label("25-yr NPV (k€)", fontsize=7.5, color=SLATE)
        cbar.ax.tick_params(labelsize=7)
        ax1.scatter([sel_b], [sel_pv], s=60, color=CRIMSON, edgecolor="white", linewidth=1.0, zorder=6, label="Selected")
        ax1.scatter([opt_b], [opt_pv], marker="*", s=120, color=AMBER, edgecolor="white", linewidth=0.8, zorder=7, label="Optimum")
        ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=6.3, frameon=False, ncol=2)
    ax1.set_xlabel("Battery Capacity (kWh)", fontsize=8, color=SLATE)
    ax1.set_ylabel("Array Size (kWp)", fontsize=8, color=SLATE)
    ax1.set_title("2D NPV Sizing Surface (PV kWp × Battery kWh)", fontsize=9.2, fontweight="bold", color=NAVY, pad=12)
    ax1.tick_params(labelsize=7)

    # Right: Battery Sizing Curve at Selected PV
    if npv_g.ndim == 2 and len(pv_g) > 0 and len(b_g) > 0:
        sel_pi = int(np.argmin(np.abs(pv_g - sel_pv)))
        npv_curve = npv_g[sel_pi, :]
        aut_curve = aut_g[sel_pi, :] if aut_g.ndim == 2 else np.zeros_like(b_g)
        ax2.plot(b_g, npv_curve, color=NAVY, marker="o", markersize=3.5, linewidth=1.7, label="NPV (k€)", zorder=4)
        ax2.axvline(sel_b, color=CRIMSON, linestyle=":", linewidth=1.1, label="Selected", zorder=3)
        ax2.set_xlabel("Battery Capacity (kWh)", fontsize=8, color=SLATE)
        ax2.set_ylabel("25-yr NPV (k€)", fontsize=8, color=NAVY)
        ax2.tick_params(labelsize=7)

        ax2_r = ax2.twinx()
        ax2_r.spines["top"].set_visible(False)
        ax2_r.plot(b_g, aut_curve, color=EMERALD, linestyle="--", marker="s", markersize=3.0, linewidth=1.4, label="Autarky (%)", zorder=4)
        ax2_r.set_ylabel("Autarky (%)", fontsize=8, color=EMERALD)
        ax2_r.tick_params(axis="y", labelsize=7, colors=EMERALD)
        ax2_r.set_ylim(0, 105)

        h1, l1 = ax2.get_legend_handles_labels()
        h2, l2 = ax2_r.get_legend_handles_labels()
        ax2.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=6.2, frameon=False, ncol=2)
    ax2.set_title(f"Battery Sizing Trade-Off (at {sel_pv:.1f} kWp)", fontsize=9.2, fontweight="bold", color=NAVY, pad=12)

    fig.tight_layout()
    fig.savefig(out_path, format="pdf", bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Template population & compilation
# ---------------------------------------------------------------------------
def _build_house_frame_section(cfg, sens):
    hf = cfg.get("house_frame", {})
    sides = sens.get("house_sides", [])
    if not hf.get("enabled") or not sides:
        return ""
    best_side = max(sides, key=lambda s: float(s.get("pct_of_optimal", 0.0)))
    best_pct = float(best_side.get("pct_of_optimal", 0.0))
    best_lbl = tex_escape(best_side.get("label", "Ref S"))
    best_az = float(best_side.get("azimuth_deg", 180.0))
    h_off = float(hf.get("offset_from_north_deg", 0.0))
    ref_tilt = float(sides[0].get("tilt_deg", 30.0))
    opt_p50 = sens.get("opt_p50", {})
    opt_tilt = float(opt_p50.get("tilt_deg", ref_tilt))
    opt_az = float(opt_p50.get("azimuth_deg", 180.0))
    d_tilt = opt_tilt - ref_tilt
    gain_pct = max(0.0, 100.0 - best_pct)
    rows = []
    for s in sides:
        lbl = tex_escape(s.get("label", ""))
        az = float(s.get("azimuth_deg", 0.0))
        d_az = float(s.get("delta_az_from_opt_deg", 0.0))
        sy = float(s.get("specific_yield_p50", 0.0))
        pct = float(s.get("pct_of_optimal", 0.0))
        is_best = abs(pct - best_pct) < 1e-6
        if is_best:
            rows.append(
                f"  \\textbf{{\\color{{Emerald}}{lbl}}} & \\textbf{{{az:.0f}$^\\circ$}} & "
                f"\\textbf{{{d_az:+.0f}$^\\circ$}} & \\textbf{{{sy:,.1f}}} & \\textbf{{\\color{{Emerald}}{pct:.1f}\\%}} \\\\"
            )
        else:
            rows.append(
                f"  {lbl} & {az:.0f}$^\\circ$ & {d_az:+.0f}$^\\circ$ & {sy:,.1f} & {pct:.1f}\\% \\\\"
            )
    return (
        "\\par\\vspace{6pt}\n"
        f"\\noindent\\textbf{{Site Reference System Evaluation}} "
        f"{{\\scriptsize\\color{{Slate}}(Site axis rotated {h_off:+.1f}$^\\circ$ from True North, "
        f"evaluated at {ref_tilt:.1f}$^\\circ$ available inclination)}}\n"
        "\\begin{center}\n\\footnotesize\n"
        "\\begin{tabularx}{\\textwidth}{@{}>{\\raggedright\\arraybackslash}X r r r r@{}}\n"
        "  \\toprule\n"
        "  \\textbf{Reference Side} & \\textbf{Azimuth} & \\textbf{$\\Delta$ from Opt} & "
        "\\textbf{Specific Yield (kWh/kWp)} & \\textbf{\\% of Optimal} \\\\\n"
        "  \\midrule\n"
        + "\n".join(rows) + "\n"
        "  \\bottomrule\n"
        "\\end{tabularx}\n\\end{center}\n"
        f"{{\\scriptsize\\color{{Navy}}\\textbf{{Positioning \\& Tilt Takeaway:}} "
        f"Best site-aligned face is \\textbf{{{best_lbl}}} ({best_az:.0f}$^\\circ$, "
        f"\\textbf{{{best_pct:.1f}\\%}} of global optimum). "
        f"Adjusting inclination by \\textbf{{{d_tilt:+.1f}$^\\circ$}} (to {opt_tilt:.1f}$^\\circ$) "
        f"and/or orienting toward {opt_az:.0f}$^\\circ$ recovers up to \\textbf{{+{gain_pct:.1f}\\%}} yield.}}\n"
    )


def populate_template(template_text, data, fig_paths):
    meta = data.get("meta", {})
    dc = data.get("data_confidence", {})
    cfg = data.get("config", {})
    summ = data.get("summary", {})
    losses = data.get("losses", {})
    uq = data.get("uq", {})
    cl = data.get("climate", {})
    sens = data.get("sensitivity", {})
    planes = data.get("planes_results", [])
    my = data.get("timeseries", {}).get("monthly_yield", [])
    econ = data.get("economics", {})

    is_annual = bool(meta.get("is_annual_eligible", True))
    is_multi = bool(meta.get("is_multi_year", False))
    n_full_yrs = int(meta.get("num_full_years", 0))
    mcp_info = meta.get("mcp", {})
    mcp_cal = (mcp_info.get("mode") == "mcp_calibrated") and bool(mcp_info.get("exact_overlap", False))
    if is_multi and n_full_yrs >= 10 and mcp_cal:
        period_badge = f"{n_full_yrs}-YR BANKABLE"
    elif is_multi and n_full_yrs >= 2:
        period_badge = f"PRE-FEASIBILITY ({n_full_yrs}-YR)"
    elif is_annual:
        period_badge = "FULL-YEAR PRE-FEASIBILITY"
    else:
        period_badge = f"SUB-ANNUAL ({meta.get('span_days', 0):.0f}d)"
    yield_prefix = "ANNUAL" if is_annual else "PERIOD"

    # Planes rows (7 columns: Plane, Tilt, Azimuth, Rated, P50, % Opt, Share)
    planes_rows = []
    for i, pl in enumerate(planes):
        prefix = f"P{i+1}: " if len(planes) > 1 else ""
        planes_rows.append(
            f"{prefix}{tex_escape(pl.get('name', ''))} & "
            f"{fmt_num(pl.get('tilt_deg'), 0)}$^\\circ$ & "
            f"{fmt_num(pl.get('azimuth_deg'), 0)}$^\\circ$ & "
            f"{fmt_num(pl.get('rated_kwp'), 2)} & "
            f"{fmt_num(pl.get('kwh_p50'), 0)} & "
            f"{fmt_num(pl.get('pct_of_optimal'), 1)}\\% & "
            f"{fmt_num(pl.get('share_of_total_pct'), 1)}\\% \\\\"
        )

    # Losses rows
    nom = float(losses.get("nominal_poa_kwh", 1.0))
    def loss_row(label, key):
        v = float(losses.get(key, 0.0))
        pct = (v / nom * 100.0) if nom > 0 else 0.0
        return f"{label} & {fmt_num(v, 0)} & {pct:.1f}\\% \\\\"

    losses_rows = "\n".join([
        f"Nominal POA & {fmt_num(nom, 0)} & 100.0\\% \\\\",
        loss_row("Terrain Shadow", "shadow_kwh"),
        loss_row("IAM Reflection", "iam_kwh"),
        loss_row("Thermal Derating", "thermal_kwh"),
        loss_row("System Losses", "system_kwh"),
        loss_row("Inverter Eff.", "inverter_eff_kwh"),
        loss_row("AC Clipping", "clipping_kwh"),
        f"\\midrule\nNet AC Yield & {fmt_num(losses.get('net_ac_kwh'), 0)} & {(float(losses.get('net_ac_kwh',0))/nom*100 if nom>0 else 0):.1f}\\% \\\\",
    ])

    # Monthly rows (flag partial boundary months with *)
    partial_map = detect_partial_months(data)
    has_partial = any(partial_map.values())
    monthly_rows_list = []
    for m in my:
        m_str = str(m.get("month", ""))
        m_disp = f"{tex_escape(m_str)}*" if partial_map.get(m_str) else tex_escape(m_str)
        monthly_rows_list.append(
            f"{m_disp} & {fmt_num(m.get('ghi_kwh_m2'),0)} & {fmt_num(m.get('poa_kwh_m2'),0)} & "
            f"{fmt_num(m.get('ac_p50_kwh'),0)} & {fmt_num(m.get('ac_p90_kwh'),0)} & {fmt_num(m.get('pr_pct'),1)} & {fmt_num(m.get('peak_cell_c'),1)} \\\\"
        )
    monthly_rows = "\n".join(monthly_rows_list)
    monthly_partial_note = (
        r"{\scriptsize\color{Slate} *Partial boundary month ($<$25\,days); excluded from full-month extremes and peak-to-trough ratio.}"
        if has_partial
        else ""
    )

    # Lifetime rows
    if is_annual:
        lifetime_rows = (
            f"25-yr Lifetime P50 / P90 & {fmt_num(summ.get('lifetime_mwh_p50'), 1)} / {fmt_num(summ.get('lifetime_mwh_p90'), 1)}\\,MWh \\\\\n"
            f"25-yr CO$_2$ Avoided & {fmt_num(summ.get('lifetime_co2_tonnes'), 1)}\\,t \\\\"
        )
    else:
        lifetime_rows = r"25-yr Extrapolation & \textit{Sub-annual ($<$330d)} \\"

    # Economics block
    econ_cfg = cfg.get("economics", {})
    disp = data.get("dispatch", {})
    if econ.get("enabled", False):
        net_capex = float(econ.get("net_capex_eur", econ.get("capex_eur", 0.0)))
        batt_cap = float(econ.get("battery_capex_eur", 0.0))
        tc_tot = float(econ.get("total_tax_credit_eur", 0.0))
        tc_pct = float(econ_cfg.get("tax_credit_pct", 0.0))
        tc_yrs = int(econ_cfg.get("tax_credit_years", 10))
        sub_pct = float(econ_cfg.get("subsidy_pct", 0.0))
        capex_lbl = "Net CAPEX" if sub_pct > 0.0 else "Total CAPEX"
        capex_val = f"\\texteuro {fmt_num(net_capex, 0)}" + (f" (incl. \\texteuro {fmt_num(batt_cap, 0)} batt)" if batt_cap > 0 else "")
        tc_row = f"Tax Credit ({tc_pct:.0f}\\% / {tc_yrs} yr) & \\texteuro {fmt_num(tc_tot, 0)} \\\\\n" if tc_tot > 0 else ""
        pv_only_note = ""
        if batt_cap > 0 and disp.get("active"):
            pv_only_note = (
                f" PV-Only: {fmt_num(disp.get('pv_only_autarky_pct'), 0)}\\% autarky, "
                f"NPV \\texteuro {fmt_num(disp.get('pv_only_npv_p50_eur'), 0)}, "
                f"PB {fmt_num(disp.get('pv_only_payback_p50_yr'), 1)}\\,yr."
            )
        econ_block = (
            r"\begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}X r@{}}" + "\n"
            r"\toprule \textbf{Financial Metric} & \textbf{Value} \\ \midrule" + "\n"
            f"{capex_lbl} & {capex_val} \\\\\n"
            f"{tc_row}"
            f"Disc. LCOE (P50 / P90) & \\texteuro {fmt_num(econ.get('lcoe_p50'), 3)} / \\texteuro {fmt_num(econ.get('lcoe_p90'), 3)}/kWh \\\\\n"
            f"Yr-1 Net Savings (P50 / P90) & \\texteuro {fmt_num(econ.get('annual_savings_p50_eur'), 0)} / \\texteuro {fmt_num(econ.get('annual_savings_p90_eur'), 0)} \\\\\n"
            f"Simple / Disc. Payback (P50) & {fmt_num(econ.get('payback_years_p50'), 1)} / {fmt_num(econ.get('discounted_payback_p50_yr'), 1)}\\,yr \\\\\n"
            f"NPV (P50 / P90) & \\texteuro {fmt_num(econ.get('npv_p50_eur'), 0)} / \\texteuro {fmt_num(econ.get('npv_p90_eur'), 0)} \\\\\n"
            f"IRR (P50 / P90) & {fmt_num(econ.get('irr_p50_pct'), 1)}\\% / {fmt_num(econ.get('irr_p90_pct'), 1)}\\% \\\\\n"
            f"25-yr Net Cash Flow (P50 / P90) & \\texteuro {fmt_num(econ.get('net_25yr_savings_p50_eur'), 0)} / \\texteuro {fmt_num(econ.get('net_25yr_savings_p90_eur'), 0)} \\\\\n"
            r"\bottomrule \end{tabularx}"
            f"\\par\\vspace{{2pt}}{{\\scriptsize\\color{{Slate}} Assumptions: tariff \\texteuro {fmt_num(econ_cfg.get('electricity_price_eur_per_kwh'), 2)}/kWh "
            f"(+{fmt_num(econ_cfg.get('tariff_escalation_pct', 2.0), 1)}\\%/yr), "
            f"export \\texteuro {fmt_num(econ_cfg.get('feed_in_tariff_eur_per_kwh'), 2)}/kWh, "
            f"WACC {fmt_num(econ_cfg.get('discount_rate_pct', 4.0), 1)}\\%, "
            f"O\\&M \\texteuro {fmt_num(econ.get('annual_om_eur'), 0)}/yr.{pv_only_note}}}"
        )
    else:
        econ_block = r"\begin{tcolorbox}[kpicard] \textbf{Economics:} Financial modeling disabled. \end{tcolorbox}"

    # Electrical & Inverter Sizing rows (Page 6)
    dc_kwp = float(cfg.get("total_rated_kwp", 0.0))
    ac_kw = float(cfg.get("inverter_ac_max_kw", 0.0))
    ilr_val = float(cfg.get("ilr", 1.0))
    rec_lo = dc_kwp / 1.25 if dc_kwp > 0 else 0.0
    rec_hi = dc_kwp / 1.10 if dc_kwp > 0 else 0.0
    t_min_c = float(cl.get("temp_min_c", 0.0))
    voc_coeff = abs(float(cfg.get("voc_temp_coeff_pct_per_c", -0.27)))
    voc_boost_pct = max(0.0, (25.0 - t_min_c) * voc_coeff)
    mt_list = cl.get("monthly_temp", [])
    peak_tcell = max((float(m.get("peak_cell_temp_c", 25.0)) for m in mt_list), default=45.0)
    tcoeff = float(cfg.get("temp_coeff_pct_per_c", -0.35))
    vmp_derate_pct = (peak_tcell - 25.0) * tcoeff
    electrical_sizing_rows = "\n".join([
        f"Array DC / Inverter AC Max / ILR & {dc_kwp:.2f}\\,kWp / {ac_kw:.2f}\\,kW / {ilr_val:.2f} \\\\",
        f"Peak DC / Peak AC / Clipped Hours & {fmt_num(summ.get('peak_dc_kw'), 2)}\\,kW / {fmt_num(summ.get('peak_ac_kw'), 2)}\\,kW / {fmt_num(summ.get('clipped_hours'), 0)}\\,h \\\\",
        f"Target Inverter Window (ILR 1.10--1.25) & {rec_lo:.1f}--{rec_hi:.1f}\\,kW AC \\\\",
        f"Cold-Morning $V_{{oc}}$ Margin ($T_{{\\min}}={t_min_c:.1f}^\\circ$C) & +{voc_boost_pct:.1f}\\% vs. STC (25\\,$^\\circ$C) \\\\",
        f"Hot-Afternoon $P_{{mp}}$ Derating (Peak $T_{{\\text{{cell}}}}={peak_tcell:.1f}^\\circ$C) & {vmp_derate_pct:+.1f}\\% at {tcoeff:.2f}\\%/$^\\circ$C \\\\",
    ])
    if disp.get("active"):
        electrical_sizing_rows += (
            f"\nHousehold Load / Self-Cons. / Autarky & {fmt_num(disp.get('annual_load_kwh'), 0)}\\,kWh/yr / "
            f"{fmt_num(disp.get('self_consumption_pct'), 1)}\\% / {fmt_num(disp.get('autarky_pct'), 1)}\\% \\\\"
            f"\nGrid Import / Export / Batt. Cycles & {fmt_num(disp.get('annual_grid_import_kwh'), 0)}\\,kWh / "
            f"{fmt_num(disp.get('annual_grid_export_kwh'), 0)}\\,kWh / {fmt_num(disp.get('batt_cycles_per_yr'), 0)}\\,cyc/yr \\\\"
        )

    mcp = meta.get("mcp", {})
    mcp_mode = str(mcp.get("mode", "ground_only"))
    if mcp.get("applied") and mcp_mode == "mcp_calibrated":
        mcp_profile_row = (
            f"Long-Term MCP & {int(mcp.get('ground_years',1))}-yr Ground $\\to$ {int(mcp.get('era5_years',10))}-yr ERA5 "
            f"($R^2={float(mcp.get('ghi_r2',0)):.2f}$, GHI {float(mcp.get('ghi_bias_pct',0)):+.1f}\\%) \\\\"
        )
    elif mcp.get("applied") and mcp_mode == "era5_only":
        mcp_profile_row = f"Long-Term MCP & ERA5-only ({int(mcp.get('era5_years',10))}\\,yr, 0-yr ground) \\\\"
    else:
        mcp_profile_row = r"Long-Term MCP & Disabled (Ground / Baseline only) \\"

    if mcp.get("applied") and mcp_mode == "mcp_calibrated":
        mcp_fp_val = (
            f"mcp\\_calibrated: {int(mcp.get('ground_years',1))}\\,yr ground / "
            f"{int(mcp.get('era5_years',10))}\\,yr ERA5"
        )
    elif mcp.get("applied") and mcp_mode == "era5_only":
        mcp_fp_val = f"era5\\_only: 0\\,yr ground / {int(mcp.get('era5_years',10))}\\,yr ERA5"
    else:
        mcp_fp_val = "Disabled (Ground / Baseline only)"
    # Config & Reproducibility Fingerprint rows (Page 8)
    iav_src_str = f"Empirical ({n_full_yrs} yr)" if uq.get("iav_is_empirical") else f"Fallback ({fmt_num(uq.get('sigma_iav_pct'), 1)}%)"
    config_fingerprint_rows = "\n".join([
        f"Site Coordinates \\& Elevation & {fmt_num(meta.get('lat_deg'), 4)}$^\\circ$, {fmt_num(meta.get('lon_deg'), 4)}$^\\circ$ / {fmt_num(meta.get('elev_m'), 1)}\\,m \\\\",
        f"Simulation Window \\& Step & {tex_escape(meta.get('start_date',''))} to {tex_escape(meta.get('end_date',''))} ({fmt_num(meta.get('step_hours'), 2)}\\,h, input TZ: {tex_escape(meta.get('timezone','UTC'))}) \\\\",
        f"MCP Mode / Years & {mcp_fp_val} \\\\",
        f"Mounting / Effective NOCT / $T_{{\\text{{coeff}}}}$ & {tex_escape(str(cfg.get('mounting_type','')))} / {fmt_num(cfg.get('effective_noct_c'), 1)}\\,$^\\circ$C / {tcoeff:.2f}\\%/$^\\circ$C \\\\",
        f"Module Eff. / $V_{{oc}}$ Coeff / CO$_2$ Factor & {fmt_num(cfg.get('module_eff_pct', 21.5), 1)}\\% / -{voc_coeff:.2f}\\%/$^\\circ$C / {fmt_num(cfg.get('co2_kg_per_kwh', 0.285), 3)}\\,kg/kWh \\\\",
        f"Optical IAM $b_0$ / System Loss / Inv. Eff. & {fmt_num(cfg.get('iam_b0'), 3)} / {fmt_num(cfg.get('system_loss_pct'), 1)}\\% / {fmt_num(cfg.get('inverter_eff_pct'), 1)}\\% \\\\",
        f"Monte Carlo / Seed / IAV Source & {fmt_num(uq.get('mc_samples'), 0)} samples / seed {int(cfg.get('mc_seed', 42))} / {tex_escape(iav_src_str)} \\\\",
        f"Degradation / Lifetime & {fmt_num(cfg.get('annual_degradation_pct'), 2)}\\%/yr / {fmt_num(cfg.get('lifetime_years'), 0)}\\,yr \\\\",
        f"Solar Kriging ($R$, $T$, nug/sill) & {tex_escape(dc.get('solar_kernel',''))}: {fmt_num(dc.get('solar_range_km'),1)}\\,km, {fmt_num(dc.get('solar_time_range_h'),1)}\\,h, {fmt_num(dc.get('solar_nugget'),3)}/{fmt_num(dc.get('solar_sill'),3)} \\\\",
        f"Temp Kriging ($R$, $T$, nug/sill) & {tex_escape(dc.get('temp_kernel',''))}: {fmt_num(dc.get('temp_range_km'),1)}\\,km, {fmt_num(dc.get('temp_time_range_h'),1)}\\,h, {fmt_num(dc.get('temp_nugget'),2)}/{fmt_num(dc.get('temp_sill'),2)} \\\\",
    ])

    tz_off, tz_lbl = get_local_tz_offset(data)
    exec_summary = build_executive_summary(data)
    glossary_rows = build_glossary_rows(data)
    guides = build_section_guides(data)
    if len(planes) == 1:
        pl = planes[0]
        orient_parts = [f"{tex_escape(pl.get('name',''))} captures {fmt_num(pl.get('pct_of_optimal'), 1)}\\% of optimal"]
    else:
        orient_parts = [f"Plane {i+1} ({tex_escape(pl.get('name',''))}) captures {fmt_num(pl.get('pct_of_optimal'), 1)}\\% of optimal" for i, pl in enumerate(planes)]
    orient_takeaway = "; ".join(orient_parts) + "." if orient_parts else ""

    opt_p50 = sens.get("opt_p50", {})
    opt_p90 = sens.get("opt_p90", {})
    opt_win = sens.get("opt_winter", {})

    net_area = float(summ.get("net_array_area_m2", dc_kwp / 0.215 if dc_kwp > 0 else 0.0))
    gross_area = float(summ.get("gross_roof_area_m2", net_area * 1.18))
    roof_area_note = f"Estimated array footprint: {net_area:.1f}\\,m$^2$ net ({gross_area:.1f}\\,m$^2$ gross roof area)."
    sys_loss_note = (
        f"System losses ({fmt_num(cfg.get('system_loss_pct'), 1)}\\% combined): "
        f"soiling {fmt_num(cfg.get('loss_soiling_pct', 2.0), 1)}\\%, "
        f"mismatch {fmt_num(cfg.get('loss_mismatch_pct', 2.0), 1)}\\%, "
        f"wiring {fmt_num(cfg.get('loss_wiring_pct', 2.0), 1)}\\%, "
        f"LID {fmt_num(cfg.get('loss_lid_pct', 1.5), 1)}\\%, "
        f"avail. {fmt_num(cfg.get('loss_availability_pct', 1.0), 1)}\\%, "
        f"other {fmt_num(cfg.get('loss_other_pct', 5.5), 1)}\\%."
    )

    sec_diurnal_title = (
        r"Seasonal Diurnal Profiles \& Household Energy Balance"
        if disp.get("active")
        else r"Seasonal Diurnal Profiles \& Generation Heatmap"
    )

    sw = data.get("sizing_sweep", {})
    if sw.get("active"):
        d_pv = float(sw.get("dnpv_dpv_eur_per_kwp", 0.0))
        d_b = float(sw.get("dnpv_dbatt_eur_per_kwh", 0.0))
        opt_pv = float(sw.get("opt_pv_kwp", 0.0))
        opt_b = float(sw.get("opt_batt_kwh", 0.0))
        opt_npv = float(sw.get("opt_npv_eur", 0.0))
        ts_rows = []
        for ts in sw.get("tariff_scenarios", []):
            ts_rows.append(
                f"{tex_escape(ts.get('label',''))} (\\texteuro {fmt_num(ts.get('tariff_eur_per_kwh'), 2)}) & "
                f"\\texteuro {fmt_num(ts.get('npv_p50_eur'), 0)} & "
                f"{fmt_num(ts.get('irr_p50_pct'), 1)}\\% & "
                f"{fmt_num(ts.get('payback_yr'), 1)}\\,yr \\\\"
            )
        ts_rows_str = "\n".join(ts_rows)
        sizing_page = (
            r"\section{System Sizing Optimization \& Tariff Sensitivity}" + "\n"
            r"{\footnotesize\color{Slate} Local 2D sensitivity sweep ($\pm 4$\,kWp PV $\times$ $\pm 4$\,kWh Battery) "
            r"evaluates marginal NPV returns around the selected design.}" + "\n"
            r"\begin{center}" + "\n"
            f"  \\includegraphics[width=\\textwidth]{{{fig_paths['@@FIG_SIZING_SENSITIVITY@@']}}}" + "\n"
            r"\end{center}" + "\n"
            r"\noindent" + "\n"
            r"\begin{minipage}[t]{0.49\textwidth}" + "\n"
            r"  \begin{tcolorbox}[callout]" + "\n"
            r"    \footnotesize\color{Navy}" + "\n"
            f"    \\textbf{{Marginal Sizing Gradient:}} At the selected design, adding PV changes NPV by "
            f"\\textbf{{{d_pv:+,.0f}\\,\\texteuro/kWp}}, while adding battery changes NPV by "
            f"\\textbf{{{d_b:+,.0f}\\,\\texteuro/kWh}}. "
            f"The local NPV optimum within the sweep occurs at \\textbf{{{opt_pv:.1f}\\,kWp}} PV and "
            f"\\textbf{{{opt_b:.1f}\\,kWh}} battery (NPV \\textbf{{\\texteuro {opt_npv:,.0f}}})." + "\n"
            r"  \end{tcolorbox}" + "\n"
            r"\end{minipage}\hfill" + "\n"
            r"\begin{minipage}[t]{0.49\textwidth}" + "\n"
            r"  \footnotesize" + "\n"
            r"  \begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}X r r r@{}}" + "\n"
            r"    \toprule \textbf{Tariff Scenario} & \textbf{NPV} & \textbf{IRR} & \textbf{Payback} \\ \midrule" + "\n"
            f"    {ts_rows_str}" + "\n"
            r"    \bottomrule" + "\n"
            r"  \end{tabularx}" + "\n"
            r"\end{minipage}" + "\n"
            r"\newpage"
        )
    else:
        sizing_page = ""

    replacements = {
        "@@SEC_DIURNAL_TITLE@@": sec_diurnal_title,
        "@@SIZING_SENSITIVITY_PAGE@@": sizing_page,
        "@@MCP_PROFILE_ROW@@": mcp_profile_row,
        "@@ROOF_AREA_NOTE@@": roof_area_note,
        "@@SYSTEM_LOSS_NOTE@@": sys_loss_note,
        "@@IAV_SOURCE@@": tex_escape(iav_src_str),
        "@@KWH_P90_LIFE@@": fmt_num(uq.get("kwh_p90_life", summ.get("kwh_p90")), 0),
        "@@KRIGING_SPREAD_PCT@@": fmt_num(uq.get("kriging_spread_pct"), 2),
        "@@LOCAL_TZ_LABEL@@": tex_escape(tz_lbl),
        "@@QA_DIAGNOSTICS_ROWS@@": build_qa_diagnostics_rows(data),
        "@@PLANNING_RECOMMENDATIONS@@": build_planning_recommendations(data),
        "@@ELECTRICAL_SIZING_ROWS@@": electrical_sizing_rows,
        "@@CONFIG_FINGERPRINT_ROWS@@": config_fingerprint_rows,
        "@@MONTHLY_PARTIAL_NOTE@@": monthly_partial_note,
        "@@DET_KWH@@": fmt_num(summ.get("total_kwh_det"), 0),
        "@@LAT_LON_SHORT@@": f"{fmt_num(meta.get('lat_deg'), 3)}$^\\circ$, {fmt_num(meta.get('lon_deg'), 3)}$^\\circ$",
        "@@PERIOD_BADGE@@": period_badge,
        "@@GENERATED_UTC@@": tex_escape(meta.get("generated_utc", "")),
        "@@LAT_DEG@@": fmt_num(meta.get("lat_deg"), 3),
        "@@LON_DEG@@": fmt_num(meta.get("lon_deg"), 3),
        "@@ELEV_M@@": fmt_num(meta.get("elev_m"), 0),
        "@@START_DATE@@": tex_escape(meta.get("start_date", "")),
        "@@END_DATE@@": tex_escape(meta.get("end_date", "")),
        "@@SPAN_DAYS@@": fmt_num(meta.get("span_days"), 0),
        "@@TOTAL_RATED_KWP@@": fmt_num(cfg.get("total_rated_kwp"), 2),
        "@@INVERTER_AC_MAX_KW@@": fmt_num(cfg.get("inverter_ac_max_kw"), 2),
        "@@YIELD_LABEL_PREFIX@@": yield_prefix,
        "@@KWH_P50@@": fmt_num(summ.get("kwh_p50"), 0),
        "@@SPEC_YIELD_P50@@": fmt_num(summ.get("specific_yield_p50"), 0),
        "@@KWH_P90@@": fmt_num(summ.get("kwh_p90"), 0),
        "@@BANKABILITY_SPREAD_PCT@@": fmt_num(summ.get("bankability_spread_pct"), 1),
        "@@PR_PCT@@": fmt_num(summ.get("performance_ratio_pct"), 1),
        "@@CF_PCT@@": fmt_num(summ.get("capacity_factor_pct"), 1),
        "@@PEAK_AC_KW@@": fmt_num(summ.get("peak_ac_kw"), 2),
        "@@CLIPPED_HOURS@@": fmt_num(summ.get("clipped_hours"), 0),
        "@@ILR@@": fmt_num(cfg.get("ilr"), 2),
        "@@SVF@@": fmt_num(meta.get("svf"), 3),
        "@@STEP_HOURS@@": fmt_num(meta.get("step_hours"), 2),
        "@@TIMEZONE@@": tex_escape(meta.get("timezone", "UTC")),
        "@@MOUNTING_TYPE@@": tex_escape(str(cfg.get("mounting_type", "")).replace("_", " ").title()),
        "@@EFFECTIVE_NOCT_C@@": fmt_num(cfg.get("effective_noct_c"), 1),
        "@@SYSTEM_LOSS_PCT@@": fmt_num(cfg.get("system_loss_pct"), 1),
        "@@INVERTER_EFF_PCT@@": fmt_num(cfg.get("inverter_eff_pct"), 1),
        "@@SOLAR_KERNEL@@": tex_escape(dc.get("solar_kernel", "")),
        "@@SOLAR_RANGE_KM@@": fmt_num(dc.get("solar_range_km"), 1),
        "@@SOLAR_SENSOR_BACKED_PCT@@": fmt_num(dc.get("solar_sensor_backed_pct"), 1),
        "@@TEMP_KERNEL@@": tex_escape(dc.get("temp_kernel", "")),
        "@@TEMP_RANGE_KM@@": fmt_num(dc.get("temp_range_km"), 1),
        "@@TEMP_SENSOR_BACKED_PCT@@": fmt_num(dc.get("temp_sensor_backed_pct"), 1),
        "@@SOLAR_NEAREST_KM@@": fmt_num(dc.get("solar_nearest_km"), 1),
        "@@TEMP_NEAREST_KM@@": fmt_num(dc.get("temp_nearest_km"), 1),
        "@@PLANES_ROWS@@": "\n".join(planes_rows),
        "@@EXEC_SUMMARY_TEXT@@": exec_summary,
        "@@GLOSSARY_ROWS@@": glossary_rows,
        "@@GUIDE_SEC_GEOMETRY@@": guides.get("sec_geometry", ""),
        "@@GUIDE_SEC_HORIZON@@": guides.get("sec_horizon", ""),
        "@@GUIDE_SEC_RESOURCE@@": guides.get("sec_resource", ""),
        "@@GUIDE_SEC_THERMAL@@": guides.get("sec_thermal", ""),
        "@@GUIDE_SEC_ORIENTATION@@": guides.get("sec_orientation", ""),
        "@@GUIDE_SEC_PRODUCTION@@": guides.get("sec_production", ""),
        "@@GUIDE_SEC_DIURNAL@@": guides.get("sec_diurnal", ""),
        "@@GUIDE_SEC_UQ@@": guides.get("sec_uq", ""),
        "@@LOSS_COMMENTARY@@": build_loss_commentary(data),
        "@@SEASONAL_DISPATCH_ROWS@@": build_seasonal_dispatch_rows(data, tz_offset_h=tz_off),
        "@@SEASONAL_COMMENTARY@@": build_seasonal_commentary(data),
        "@@BANKABILITY_COMMENTARY@@": build_bankability_commentary(data),
        "@@ORIENTATION_TAKEAWAY@@": orient_takeaway,
        "@@TOTAL_GHI@@": fmt_num(summ.get("total_ghi_kwh_m2"), 0),
        "@@TOTAL_POA@@": fmt_num(summ.get("total_poa_kwh_m2"), 0),
        "@@MEAN_KT@@": fmt_num(summ.get("mean_daytime_kt"), 2),
        "@@SUNSHINE_HOURS@@": fmt_num(summ.get("sunshine_hours"), 0),
        "@@TEMP_MIN_C@@": fmt_num(cl.get("temp_min_c"), 1),
        "@@TEMP_MIN_DATE@@": tex_escape(cl.get("temp_min_date", "")),
        "@@TEMP_MEAN_C@@": fmt_num(cl.get("temp_mean_c"), 1),
        "@@TEMP_MAX_C@@": fmt_num(cl.get("temp_max_c"), 1),
        "@@TEMP_MAX_DATE@@": tex_escape(cl.get("temp_max_date", "")),
        "@@FROST_HOURS@@": fmt_num(cl.get("frost_hours"), 0),
        "@@HDD18@@": fmt_num(cl.get("hdd18"), 0),
        "@@CDD18@@": fmt_num(cl.get("cdd18"), 0),
        "@@OPT_P50_TILT@@": fmt_num(opt_p50.get("tilt_deg"), 1),
        "@@OPT_P50_AZ@@": fmt_num(opt_p50.get("azimuth_deg"), 1),
        "@@OPT_P50_YIELD@@": fmt_num(opt_p50.get("specific_yield"), 0),
        "@@OPT_P90_TILT@@": fmt_num(opt_p90.get("tilt_deg"), 1),
        "@@OPT_P90_AZ@@": fmt_num(opt_p90.get("azimuth_deg"), 1),
        "@@OPT_P90_YIELD@@": fmt_num(opt_p90.get("specific_yield"), 0),
        "@@OPT_WIN_TILT@@": fmt_num(opt_win.get("tilt_deg"), 1),
        "@@OPT_WIN_AZ@@": fmt_num(opt_win.get("azimuth_deg"), 1),
        "@@OPT_WIN_YIELD@@": fmt_num(opt_win.get("specific_yield"), 0),
        "@@HOUSE_FRAME_SECTION@@": _build_house_frame_section(cfg, sens),
        "@@LOSSES_ROWS@@": losses_rows,
        "@@MONTHLY_ROWS@@": monthly_rows,
        "@@SUMMER_DAILY_KWH@@": fmt_num(summ.get("summer_daily_kwh"), 1),
        "@@WINTER_DAILY_KWH@@": fmt_num(summ.get("winter_daily_kwh"), 1),
        "@@BEST_MONTH_LABEL@@": tex_escape(summ.get("best_month_label", "")),
        "@@BEST_MONTH_KWH@@": fmt_num(summ.get("best_month_kwh"), 0),
        "@@WORST_MONTH_LABEL@@": tex_escape(summ.get("worst_month_label", "")),
        "@@WORST_MONTH_KWH@@": fmt_num(summ.get("worst_month_kwh"), 0),
        "@@MC_SAMPLES@@": fmt_num(uq.get("mc_samples"), 0),
        "@@KWH_P10@@": fmt_num(summ.get("kwh_p10"), 0),
        "@@KWH_P75@@": fmt_num(summ.get("kwh_p75"), 0),
        "@@KWH_P99@@": fmt_num(summ.get("kwh_p99"), 0),
        "@@KWH_CVAR95@@": fmt_num(summ.get("kwh_cvar95"), 0),
        "@@VAR_SOLAR_PCT@@": fmt_num(uq.get("variance_attr_solar_pct"), 1),
        "@@VAR_TEMP_PCT@@": fmt_num(uq.get("variance_attr_temp_pct"), 1),
        "@@CO2_ANNUAL_TONNES@@": fmt_num(summ.get("co2_annual_tonnes"), 2),
        "@@LIFETIME_ROWS@@": lifetime_rows,
        "@@ECONOMICS_BLOCK@@": econ_block,
    }
    replacements.update(fig_paths)

    out = template_text
    for k, v in replacements.items():
        out = out.replace(k, str(v))
    return out


def find_pdflatex():
    preferred = "/Library/TeX/texbin/pdflatex"
    if os.path.isfile(preferred) and os.access(preferred, os.X_OK):
        return preferred
    return shutil.which("pdflatex")


def render_previews(pdf_path, preview_dir):
    os.makedirs(preview_dir, exist_ok=True)
    pdftoppm = shutil.which("pdftoppm")
    if pdftoppm:
        prefix = os.path.join(preview_dir, "page")
        subprocess.run([pdftoppm, "-png", "-r", "180", pdf_path, prefix], check=True)
        return sorted(str(p) for p in Path(preview_dir).glob("page*.png"))
    gs = shutil.which("gs")
    if gs:
        out_pat = os.path.join(preview_dir, "page-%d.png")
        subprocess.run(
            [gs, "-dNOPAUSE", "-dBATCH", "-sDEVICE=png16m", "-r180", f"-sOutputFile={out_pat}", pdf_path],
            check=True,
        )
        return sorted(str(p) for p in Path(preview_dir).glob("page-*.png"))
    raise RuntimeError("Neither pdftoppm nor gs found for preview rendering.")


def main():
    parser = argparse.ArgumentParser(description="Build multi-page Solar PV Report PDF")
    parser.add_argument("input_json", help="Path to analysis_results.json")
    parser.add_argument("-o", "--output", required=True, help="Target output PDF path")
    parser.add_argument("--template", default="assets/templates/solar_report.tex", help="LaTeX template path")
    parser.add_argument("--render-preview-dir", default=None, help="Optional directory to render page PNGs")
    parser.add_argument("--compass-radius-m", type=float, default=None, help="Override compass map radius in meters (10-250)")
    args = parser.parse_args()

    with open(args.input_json, "r", encoding="utf-8") as f:
        data = json.load(f)
    if args.compass_radius_m is not None:
        data.setdefault("config", {})["compass_map_radius_m"] = args.compass_radius_m
    with open(args.template, "r", encoding="utf-8") as f:
        template_text = f.read()

    pdflatex = find_pdflatex()
    if not pdflatex:
        print("ERROR: pdflatex not found", file=sys.stderr)
        sys.exit(1)

    with tempfile.TemporaryDirectory(prefix="solar_report_") as tmpdir:
        fig_paths = {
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

        make_fig_vector_site_map(data, os.path.join(tmpdir, "fig_site_map.pdf"))
        make_fig_horizon_sunpath(data, os.path.join(tmpdir, "fig_horizon_sunpath.pdf"))
        make_fig_resource_climate(data, os.path.join(tmpdir, "fig_resource_climate.pdf"))
        make_fig_temp_thermal(data, os.path.join(tmpdir, "fig_temp_thermal.pdf"))
        make_fig_orientation_sensitivity(data, os.path.join(tmpdir, "fig_orientation_sensitivity.pdf"))
        make_fig_production_waterfall(data, os.path.join(tmpdir, "fig_production_waterfall.pdf"))
        make_fig_diurnal_heatmap(data, os.path.join(tmpdir, "fig_diurnal_heatmap.pdf"))
        make_fig_uq_bankability(data, os.path.join(tmpdir, "fig_uq_bankability.pdf"))
        make_fig_sizing_sensitivity(data, os.path.join(tmpdir, "fig_sizing_sensitivity.pdf"))
        make_fig_orientation_compass(data, os.path.join(tmpdir, "fig_orientation_compass.pdf"))
        make_fig_house_tilt_geometry(data, os.path.join(tmpdir, "fig_house_tilt_geometry.pdf"))

        tex_content = populate_template(template_text, data, fig_paths)
        tex_file = os.path.join(tmpdir, "report.tex")
        with open(tex_file, "w", encoding="utf-8") as f:
            f.write(tex_content)

        for pass_num in (1, 2):
            res = subprocess.run(
                [pdflatex, "-interaction=nonstopmode", "-halt-on-error", "report.tex"],
                cwd=tmpdir,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
            if res.returncode != 0:
                print(res.stdout[-3000:], file=sys.stderr)
                sys.exit(res.returncode)

        log_path = os.path.join(tmpdir, "report.log")
        if os.path.exists(log_path):
            with open(log_path, "r", encoding="utf-8", errors="ignore") as lf:
                log_txt = lf.read()
            overfull = [ln for ln in log_txt.splitlines() if "Overfull" in ln]
            if overfull:
                print(f"WARNING: {len(overfull)} Overfull warnings:", file=sys.stderr)
                for ln in overfull[:10]:
                    print("  ", ln, file=sys.stderr)

        os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
        shutil.copyfile(os.path.join(tmpdir, "report.pdf"), args.output)
        print(f"Generated PDF: {args.output}")

    if args.render_preview_dir:
        pngs = render_previews(args.output, args.render_preview_dir)
        print(f"Rendered {len(pngs)} preview PNGs in {args.render_preview_dir}")


if __name__ == "__main__":
    main()
