#!/usr/bin/env python3
"""Plot exported spatio-temporal Kriging CSVs (Kriged vs. Baseline) to PDF/PNG/SVG."""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone, tzinfo
from pathlib import Path
from zoneinfo import ZoneInfo, ZoneInfoNotFoundError

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np


@dataclass
class VarSeries:
    times: list[datetime]
    est: np.ndarray
    std: np.ndarray
    ci_lo: np.ndarray
    ci_hi: np.ndarray
    baseline: np.ndarray | None = None
    ghi: np.ndarray | None = None
    ghi_baseline: np.ndarray | None = None
    dni: np.ndarray | None = None
    kt: np.ndarray | None = None
    elev_deg: np.ndarray | None = None
    n_stations: np.ndarray | None = None
    nearest_km: np.ndarray | None = None


def parse_tz(tz_str: str) -> tuple[tzinfo, str]:
    s = tz_str.strip()
    if s.lower() == "local":
        local_tz = datetime.now().astimezone().tzinfo or timezone.utc
        return local_tz, datetime.now(local_tz).tzname() or "Local"
    if not s or s.upper() in ("UTC", "Z"):
        return timezone.utc, "UTC"
    m = re.fullmatch(r"(?:UTC)?([+-])(\d{1,2})(?::?(\d{2}))?", s, re.IGNORECASE)
    if m:
        sign = 1 if m.group(1) == "+" else -1
        h, mins = int(m.group(2)), int(m.group(3) or 0)
        lbl = f"UTC{m.group(1)}{h:02d}:{mins:02d}"
        return timezone(timedelta(hours=sign * h, minutes=sign * mins), name=lbl), lbl
    try:
        return ZoneInfo(s), s
    except ZoneInfoNotFoundError as exc:
        raise ValueError(f"Unknown timezone: {tz_str!r}") from exc


def parse_metadata(csv_path: Path) -> dict[str, str]:
    meta: dict[str, str] = {}
    with csv_path.open("r", encoding="utf-8") as f:
        for line in f:
            if not line.startswith("#"):
                break
            for part in re.split(r",\s*(?=[a-zA-Z0-9_]+=)", line[1:].strip()):
                if "=" in part:
                    k, v = part.split("=", 1)
                    meta[k.strip()] = v.strip()
    return meta


def _f(row: dict[str, str], key: str) -> float:
    v = row.get(key, "")
    if not v:
        return float("nan")
    try:
        return float(v)
    except ValueError:
        return float("nan")


def _col(rows: list[tuple[datetime, dict[str, str]]], cols: set[str], name: str) -> np.ndarray | None:
    if name not in cols:
        return None
    arr = np.array([_f(r, name) for _, r in rows], dtype=float)
    return arr if np.any(np.isfinite(arr)) else None


def load_csv(csv_path: Path, tz: tzinfo) -> tuple[dict[str, str], VarSeries | None, VarSeries | None]:
    meta = parse_metadata(csv_path)
    rows_raw: list[tuple[datetime, dict[str, str]]] = []
    with csv_path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(l for l in f if not l.startswith("#") and l.strip())
        cols = set(reader.fieldnames or [])
        for row in reader:
            ts_str = row.get("timestamp_sec", "")
            if not ts_str:
                continue
            try:
                dt = datetime.fromtimestamp(int(float(ts_str)), tz=timezone.utc).astimezone(tz)
                rows_raw.append((dt, row))
            except ValueError:
                continue
    rows_raw.sort(key=lambda x: x[0])

    def build_var(
        est_k: str, std_k: str, lo_k: str, hi_k: str, base_k: str | None,
        stn_k: str, km_k: str, is_solar: bool,
    ) -> VarSeries | None:
        if est_k not in cols or std_k not in cols:
            return None
        sub = [(dt, r) for dt, r in rows_raw if math.isfinite(_f(r, est_k)) and math.isfinite(_f(r, std_k))]
        if not sub:
            return None
        est = np.array([float(r[est_k]) for _, r in sub], dtype=float)
        std = np.array([max(0.0, float(r[std_k])) for _, r in sub], dtype=float)
        lo = _col(sub, cols, lo_k)
        hi = _col(sub, cols, hi_k)
        if lo is None:
            lo = est - 1.96 * std
        if hi is None:
            hi = est + 1.96 * std
        if is_solar:
            lo = np.maximum(0.0, lo)
        return VarSeries(
            times=[dt for dt, _ in sub],
            est=est,
            std=std,
            ci_lo=lo,
            ci_hi=hi,
            baseline=_col(sub, cols, base_k) if base_k else None,
            ghi=_col(sub, cols, "ghi_wm2") if is_solar else None,
            ghi_baseline=_col(sub, cols, "ghi_baseline_wm2") if is_solar else None,
            dni=_col(sub, cols, "dni_wm2") if is_solar else None,
            kt=_col(sub, cols, "clearness_kt") if is_solar else None,
            elev_deg=_col(sub, cols, "solar_elev_deg") if is_solar else None,
            n_stations=_col(sub, cols, stn_k),
            nearest_km=_col(sub, cols, km_k),
        )

    if "solar_poa_wm2" in cols or "temp_c" in cols:
        solar = build_var(
            "solar_poa_wm2", "solar_poa_std_wm2", "solar_poa_ci95_low", "solar_poa_ci95_high",
            "solar_poa_baseline_wm2", "solar_n_stations", "solar_nearest_km", True,
        )
        temp = build_var(
            "temp_c", "temp_std_c", "temp_ci95_low", "temp_ci95_high",
            "temp_baseline_c", "temp_n_stations", "temp_nearest_km", False,
        )
        return meta, solar, temp

    # Minimal fallback for legacy single-variable CSVs (estimate / std_dev)
    did = meta.get("dataset_id", "").lower()
    is_sol = "solar" in did or "ghi" in did or "w/m" in meta.get("unit", "").lower()
    legacy = build_var("estimate", "std_dev", "ci95_low", "ci95_high", None, "n_stations", "nearest_km", is_sol)
    return meta, (legacy if is_sol else None), (None if is_sol else legacy)


def matern32_corr(dt_h: float, range_h: float) -> float:
    if range_h <= 0.0:
        return 1.0 if dt_h == 0.0 else 0.0
    x = math.sqrt(3.0) * abs(dt_h) / range_h
    return (1.0 + x) * math.exp(-x)


def integrate_daily_energy(
    times: list[datetime], vals: np.ndarray, stds: np.ndarray | None, range_h: float, tz: tzinfo,
) -> tuple[list[datetime], np.ndarray, np.ndarray, list[bool]]:
    by_day: dict = defaultdict(list)
    for idx, (t, v) in enumerate(zip(times, vals)):
        s = float(stds[idx]) if stds is not None else 0.0
        if math.isfinite(v) and math.isfinite(s):
            by_day[t.date()].append((t, max(0.0, float(v)), max(0.0, s)))

    days = sorted(by_day)
    centers, kwh, std_out, partial = [], [], [], []
    for i, d in enumerate(days):
        pts = sorted(by_day[d], key=lambda p: p[0])
        if i + 1 < len(days) and days[i + 1] == d + timedelta(days=1):
            nxt = min(by_day[days[i + 1]], key=lambda p: p[0])
            if (nxt[0] - pts[-1][0]).total_seconds() <= 3 * 3600:
                pts.append(nxt)
        if len(pts) < 2:
            continue
        m = len(pts)
        w = np.zeros(m, dtype=float)
        big_gap = False
        for k in range(m - 1):
            dt_h = (pts[k + 1][0] - pts[k][0]).total_seconds() / 3600.0
            if dt_h > 6.0:
                big_gap = True
            elif dt_h > 0.0:
                hw = 0.5 * dt_h / 1000.0
                w[k] += hw
                w[k + 1] += hw
        span_h = (pts[-1][0] - pts[0][0]).total_seconds() / 3600.0
        partial.append(span_h < 18.0 or m < 6 or big_gap)
        v_arr = np.array([p[1] for p in pts], dtype=float)
        s_arr = np.array([p[2] for p in pts], dtype=float)
        kwh.append(float(np.dot(w, v_arr)))

        ws = w * s_arr
        var = float(np.dot(ws, ws))
        if stds is not None and np.any(ws > 0.0):
            for a in range(m):
                if ws[a] == 0.0:
                    continue
                for b in range(a + 1, m):
                    if ws[b] > 0.0:
                        dt_h = abs((pts[b][0] - pts[a][0]).total_seconds()) / 3600.0
                        var += 2.0 * ws[a] * ws[b] * matern32_corr(dt_h, range_h)
        std_out.append(math.sqrt(max(0.0, var)))
        centers.append(datetime(d.year, d.month, d.day, 12, 0, tzinfo=tz))
    return centers, np.array(kwh), np.array(std_out), partial


def _plot_diurnal(ax, s: VarSeries, ylabel: str, tz_lbl: str, col: str, fill: str) -> None:
    hrs = np.array([t.hour + t.minute / 60.0 for t in s.times])
    bins = np.arange(24)
    m_arr = np.array([np.mean(s.est[(hrs >= h) & (hrs < h + 1)]) if np.any((hrs >= h) & (hrs < h + 1)) else np.nan for h in bins])
    s_arr = np.array([np.std(s.est[(hrs >= h) & (hrs < h + 1)]) if np.any((hrs >= h) & (hrs < h + 1)) else np.nan for h in bins])
    ok = np.isfinite(m_arr)
    ax.fill_between(bins[ok], m_arr[ok] - s_arr[ok], m_arr[ok] + s_arr[ok], color=fill, alpha=0.2, linewidth=0)
    ax.plot(bins[ok], m_arr[ok], color=col, linewidth=1.3, marker="o", markersize=3.0, label="Kriged")
    if s.baseline is not None:
        b_arr = np.array([np.nanmean(s.baseline[(hrs >= h) & (hrs < h + 1)]) if np.any((hrs >= h) & (hrs < h + 1)) else np.nan for h in bins])
        bok = np.isfinite(b_arr)
        ax.plot(bins[bok], b_arr[bok], color="#475569", linewidth=1.1, linestyle="--", label="Baseline")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=8.0, frameon=False, ncol=2)
    ax.set_xlabel(f"Hour of Day ({tz_lbl})")
    ax.set_ylabel(f"Diurnal {ylabel}")
    ax.set_xlim(0, 23)
    ax.set_xticks(range(0, 24, 3))
    ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.55)


def _baseline_diff_metrics(est: np.ndarray, base: np.ndarray | None, mask: np.ndarray | None = None) -> str:
    if base is None:
        return "n/a"
    m = np.isfinite(est) & np.isfinite(base)
    if mask is not None:
        m &= mask
    if not np.any(m):
        return "n/a"
    diff = est[m] - base[m]
    return f"bias={np.mean(diff):+.2f}, MAE={np.mean(np.abs(diff)):.2f}, RMSE={np.sqrt(np.mean(diff**2)):.2f}"


def plot_single(
    csv_path: Path, out_path: Path, fmt: str, tz: tzinfo, tz_lbl: str,
    show_energy: bool, show_kt: bool, show_diurnal: bool, show_diag: bool, var: str,
) -> None:
    meta, solar, temp = load_csv(csv_path, tz)
    if var == "solar":
        temp = None
    elif var == "temp":
        solar = None
    if solar is None and temp is None:
        print(f"Error: No valid data rows found in {csv_path}", file=sys.stderr)
        sys.exit(1)

    panels: list[str] = []
    if solar is not None:
        panels.append("solar")
        if show_energy:
            panels.append("energy")
        if show_kt and solar.kt is not None:
            panels.append("kt")
    if temp is not None:
        panels.append("temp")
    if show_diurnal:
        if solar is not None:
            panels.append("diurnal_solar")
        if temp is not None:
            panels.append("diurnal_temp")
    if show_diag and any(s is not None and (s.n_stations is not None or s.nearest_km is not None) for s in (solar, temp)):
        panels.append("diag")

    fig_h = 3.2 * len(panels) + 0.8
    fig, axes = plt.subplots(len(panels), 1, figsize=(11, fig_h), squeeze=False)
    ax_map = dict(zip(panels, [axes[i, 0] for i in range(len(panels))]))

    loc = [f"({meta['query_lat_deg']}°, {meta['query_lon_deg']}°)" if "query_lat_deg" in meta else ""]
    if "query_elev_m" in meta:
        loc.append(f"{meta['query_elev_m']} m")
    if "svf" in meta:
        loc.append(f"SVF={meta['svf']}")
    loc_str = " | ".join(p for p in loc if p)
    title = meta.get("dataset_name", csv_path.stem)
    fig.suptitle(f"{title}  {loc_str}".strip(), fontsize=11, fontweight="bold", y=1.0 - 0.14 / fig_h)

    day_kwh = np.array([])
    base_kwh = np.array([])
    if solar is not None:
        ax = ax_map["solar"]
        has_uq = np.any(solar.std > 0.0)
        solar_base_lbl = "Cloud Baseline" if meta.get("solar_baseline", "") == "cloud_nwp" else "Clear-Sky Baseline"
        if has_uq:
            ax.fill_between(solar.times, solar.ci_lo, solar.ci_hi, color="#2563eb", alpha=0.22, linewidth=0, label="POA 95% CI")
        ax.plot(solar.times, solar.est, color="#1d4ed8", linewidth=1.0, label="POA Kriged (W/m²)")
        if solar.baseline is not None:
            ax.plot(solar.times, solar.baseline, color="#475569", linewidth=0.95, linestyle="--", alpha=0.8, label=f"POA {solar_base_lbl}")
        if solar.ghi is not None:
            ax.plot(solar.times, solar.ghi, color="#f59e0b", linewidth=0.8, linestyle=":", alpha=0.7, label="GHI (W/m²)")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=8.0, frameon=False, ncol=2)
        ax.set_ylabel("Solar Irradiance (W/m²)")
        ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.55)
        ax.margins(x=0.01)

        if "energy" in ax_map:
            ax_e = ax_map["energy"]
            tr_h = float(meta.get("solar_time_range_hours", meta.get("time_range_hours", "4.0")))
            dt_k, day_kwh, day_s, part = integrate_daily_energy(solar.times, solar.est, solar.std, tr_h, tz)
            if dt_k:
                if has_uq:
                    ax_e.fill_between(dt_k, np.maximum(0.0, day_kwh - 1.96 * day_s), day_kwh + 1.96 * day_s, color="#d97706", alpha=0.22, linewidth=0)
                ax_e.plot(dt_k, day_kwh, color="#b45309", linewidth=1.2, label="Kriged (kWh/m²)")
                if len(dt_k) <= 45:
                    for t, v, p in zip(dt_k, day_kwh, part):
                        ax_e.plot(t, v, marker="o", markersize=4.0, color="#b45309", markerfacecolor="white" if p else "#b45309")
                if solar.baseline is not None:
                    bt_k, base_kwh, _, _ = integrate_daily_energy(solar.times, solar.baseline, None, tr_h, tz)
                    if bt_k:
                        ax_e.plot(bt_k, base_kwh, color="#475569", linewidth=1.0, linestyle="--", label=solar_base_lbl)
                ax_e.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=8.0, frameon=False, ncol=2)
            ax_e.set_ylabel("Daily Solar Energy (kWh/m²)")
            ax_e.grid(True, linestyle="--", linewidth=0.5, alpha=0.55)
            ax_e.margins(x=0.01)

        if "kt" in ax_map and solar.kt is not None:
            ax_k = ax_map["kt"]
            ok = np.isfinite(solar.kt) & ((solar.elev_deg > 2.0) if solar.elev_deg is not None else True)
            if np.any(ok):
                ax_k.plot([t for t, m in zip(solar.times, ok) if m], solar.kt[ok], color="#059669", linewidth=0.9)
                ax_k.axhline(1.0, color="#6b7280", linestyle=":", linewidth=0.8)
            ax_k.set_ylabel("Clearness Index ($K_t$)")
            ax_k.set_ylim(0.0, max(1.2, float(np.nanmax(solar.kt[ok])) * 1.05) if np.any(ok) else 1.2)
            ax_k.grid(True, linestyle="--", linewidth=0.5, alpha=0.55)
            ax_k.margins(x=0.01)

        if "diurnal_solar" in ax_map:
            _plot_diurnal(ax_map["diurnal_solar"], solar, "POA (W/m²)", tz_lbl, "#6d28d9", "#7c3aed")

    if temp is not None:
        ax = ax_map["temp"]
        if np.any(temp.std > 0.0):
            ax.fill_between(temp.times, temp.ci_lo, temp.ci_hi, color="#ef4444", alpha=0.20, linewidth=0, label="95% CI")
        ax.plot(temp.times, temp.est, color="#dc2626", linewidth=1.0, label="Temp Kriged (°C)")
        if temp.baseline is not None:
            ax.plot(temp.times, temp.baseline, color="#475569", linewidth=0.95, linestyle="--", alpha=0.85, label="CHELSA Baseline (°C)")
        if np.min(temp.est) <= 0.0 <= np.max(temp.est):
            ax.axhline(0.0, color="#6b7280", linestyle=":", linewidth=0.8)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=8.0, frameon=False, ncol=2)
        ax.set_ylabel("Temperature (°C)")
        ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.55)
        ax.margins(x=0.01)

        if "diurnal_temp" in ax_map:
            _plot_diurnal(ax_map["diurnal_temp"], temp, "Temp (°C)", tz_lbl, "#b91c1c", "#ef4444")

    if "diag" in ax_map:
        ax_d = ax_map["diag"]
        handles, labels = [], []
        ax_r = None
        for tag, s, c1, c2 in (("solar", solar, "#0284c7", "#dc2626"), ("temp", temp, "#059669", "#d97706")):
            if s is None:
                continue
            if s.n_stations is not None:
                ln, = ax_d.plot(s.times, s.n_stations, color=c1, linewidth=0.9, label=f"{tag}_n_stations")
                handles.append(ln); labels.append(f"{tag}_n_stations")
            if s.nearest_km is not None:
                valid = (s.nearest_km >= 0.0) & ((s.n_stations > 0) if s.n_stations is not None else True)
                nkm = np.where(valid, s.nearest_km, np.nan)
                if np.any(np.isfinite(nkm)):
                    if ax_r is None:
                        ax_r = ax_d.twinx()
                        ax_r.set_ylabel("nearest_km", color="#dc2626")
                    lk, = ax_r.plot(s.times, nkm, color=c2, linewidth=0.9, linestyle="--", label=f"{tag}_nearest_km")
                    handles.append(lk); labels.append(f"{tag}_nearest_km")
        ax_d.set_ylabel("n_stations", color="#0284c7")
        if handles:
            ax_d.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=8.0, frameon=False, ncol=2)
        ax_d.grid(True, linestyle="--", linewidth=0.5, alpha=0.55)
        ax_d.margins(x=0.01)

    time_axes = [ax_map[p] for p in panels if not p.startswith("diurnal")]
    if time_axes:
        all_t = (solar.times if solar else []) + (temp.times if temp else [])
        t_min, t_max = min(all_t), max(all_t)
        loc_x = mdates.AutoDateLocator(tz=tz)
        fmt_x = mdates.ConciseDateFormatter(loc_x, tz=tz)
        for ax in time_axes:
            if t_max > t_min:
                ax.set_xlim(t_min - max(timedelta(minutes=30), (t_max - t_min) * 0.01),
                            t_max + max(timedelta(minutes=30), (t_max - t_min) * 0.01))
            ax.xaxis.set_major_locator(loc_x)
            ax.xaxis.set_major_formatter(fmt_x)
        for ax in time_axes[:-1]:
            ax.tick_params(axis="x", labelbottom=False)
            ax.xaxis.get_offset_text().set_visible(False)
        time_axes[-1].set_xlabel(f"Time ({tz_lbl})")

    fig.tight_layout(rect=[0, 0, 1, 1.0 - 0.34 / fig_h])
    fig.savefig(out_path, format=fmt, bbox_inches="tight")
    plt.close(fig)

    # Compact summary output
    n_pts = len(solar.times if solar else temp.times)  # type: ignore[union-attr]
    print(f"Saved {out_path} ({n_pts} pts, tz={tz_lbl})")
    if solar is not None:
        day_m = (solar.elev_deg > 0.0) if solar.elev_deg is not None else (solar.est > 0.0)
        print(f"  Solar POA : min={np.min(solar.est):.1f}, mean={np.mean(solar.est):.1f}, max={np.max(solar.est):.1f} W/m^2 | mean_std={np.mean(solar.std):.1f} W/m^2")
        if solar.baseline is not None:
            print(f"  vs Base   : {_baseline_diff_metrics(solar.est, solar.baseline, day_m)} W/m^2 (daytime)")
        if len(day_kwh):
            b_str = f" vs baseline={np.sum(base_kwh):.2f} kWh/m^2 ({np.mean(base_kwh):.2f}/day)" if len(base_kwh) else ""
            print(f"  Yield     : {len(day_kwh)} days, total={np.sum(day_kwh):.2f} kWh/m^2 ({np.mean(day_kwh):.2f}/day){b_str}")
        if solar.kt is not None and solar.elev_deg is not None and np.any(solar.elev_deg > 5.0):
            print(f"  Mean K_t  : {np.nanmean(solar.kt[solar.elev_deg > 5.0]):.3f} (elev>5 deg)")
    if temp is not None:
        by_d: dict = defaultdict(list)
        for t, v in zip(temp.times, temp.est):
            by_d[t.date()].append(float(v))
        hdd = sum(max(0.0, 18.0 - sum(v) / len(v)) for v in by_d.values())
        frost = sum(
            (temp.times[i + 1] - temp.times[i]).total_seconds() / 3600.0
            for i in range(len(temp.times) - 1)
            if 0.0 < (temp.times[i + 1] - temp.times[i]).total_seconds() / 3600.0 <= 6.0
            and 0.5 * (temp.est[i] + temp.est[i + 1]) < 0.0
        )
        print(f"  Temp      : min={np.min(temp.est):.2f}, mean={np.mean(temp.est):.2f}, max={np.max(temp.est):.2f} C | mean_std={np.mean(temp.std):.2f} C | frost={frost:.1f}h, HDD18={hdd:.1f}")
        if temp.baseline is not None:
            print(f"  vs Base   : {_baseline_diff_metrics(temp.est, temp.baseline)} C")


def plot_compare(csv_paths: list[Path], out_path: Path, fmt: str, tz: tzinfo, tz_lbl: str, var: str) -> None:
    loaded: list[tuple[Path, str, VarSeries]] = []
    unit, name = "", "Comparison"
    for p in csv_paths:
        m, s, t = load_csv(p, tz)
        use_s = (var == "solar") or (var == "auto" and s is not None)
        d = s if use_s else t
        if d is None:
            print(f"Error: No {var} data in {p}", file=sys.stderr)
            sys.exit(1)
        unit = "W/m²" if use_s else "°C"
        name = "Solar POA" if use_s else "Temperature"
        k_lbl = m.get("solar_kernel" if use_s else "temp_kernel", m.get("kernel", "?"))
        loaded.append((p, k_lbl, d))

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True, gridspec_kw={"height_ratios": [2.0, 1.0]})
    colors = ["#1d4ed8", "#dc2626", "#059669", "#d97706", "#7c3aed"]
    fig.suptitle(f"{name} - Comparison", fontsize=11, fontweight="bold", y=0.99)
    for i, (p, k_lbl, d) in enumerate(loaded):
        ax1.plot(d.times, d.est, color=colors[i % len(colors)], linewidth=1.1, label=f"{p.stem} ({k_lbl})")
    ax1.set_ylabel(f"{name} ({unit})")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=8.5, frameon=False, ncol=2)
    ax1.grid(True, linestyle="--", linewidth=0.5, alpha=0.55)

    p0, _, d0 = loaded[0]
    p1, _, d1 = loaded[1]
    m1 = dict(zip(d1.times, d1.est))
    ov_t = [t for t in d0.times if t in m1]
    if ov_t:
        diff = np.array([float(e) - float(m1[t]) for t, e in zip(d0.times, d0.est) if t in m1])
        ax2.axhline(0.0, color="#6b7280", linestyle=":", linewidth=0.8)
        ax2.plot(ov_t, diff, color="#111827", linewidth=0.9)
        ax2.set_ylabel(f"Diff ({p0.stem} - {p1.stem})")
        print(f"Compare ({p0.stem} vs {p1.stem}, n={len(ov_t)}): bias={np.mean(diff):+.3f}, MAE={np.mean(np.abs(diff)):.3f}, RMSE={np.sqrt(np.mean(diff**2)):.3f} {unit}")
    ax2.grid(True, linestyle="--", linewidth=0.5, alpha=0.55)
    ax2.set_xlabel(f"Time ({tz_lbl})")
    loc_x = mdates.AutoDateLocator(tz=tz)
    ax2.xaxis.set_major_locator(loc_x)
    ax2.xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc_x, tz=tz))
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(out_path, format=fmt, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved comparison plot: {out_path}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Plot exported spatio-temporal Kriging CSVs.")
    ap.add_argument("csv_files", nargs="*", help="Input CSV file(s). Defaults to latest in exports/.")
    ap.add_argument("-o", "--output", help="Output file path (single input or --compare).")
    ap.add_argument("--tz", default="UTC", help="Timezone (IANA name or UTC offset).")
    ap.add_argument("--format", dest="fmt", choices=["pdf", "png", "svg"], default="pdf")
    ap.add_argument("--no-solar-energy", action="store_true")
    ap.add_argument("--no-kt", action="store_true")
    ap.add_argument("--diurnal", action="store_true")
    ap.add_argument("--diagnostics", action="store_true")
    ap.add_argument("--compare", action="store_true")
    ap.add_argument("--var", choices=["auto", "solar", "temp"], default="auto")
    args = ap.parse_args()

    tz, tz_lbl = parse_tz(args.tz)
    if args.csv_files:
        inputs = [Path(p) for p in args.csv_files]
    else:
        csvs = sorted(Path("exports").glob("*.csv"), key=lambda p: p.stat().st_mtime, reverse=True)
        if not csvs:
            sys.exit("Error: No .csv files found in exports/")
        inputs = [csvs[0]]

    if args.compare:
        if len(inputs) < 2:
            sys.exit("Error: --compare requires at least 2 CSV files.")
        out = Path(args.output) if args.output else inputs[0].with_name(f"{inputs[0].stem}_compare.{args.fmt}")
        plot_compare(inputs, out, out.suffix.lstrip(".").lower() or args.fmt, tz, tz_lbl, args.var)
        return

    if args.output and len(inputs) > 1:
        sys.exit("Error: --output cannot be used with multiple CSVs without --compare.")

    for p in inputs:
        out = Path(args.output) if args.output else p.with_suffix(f".{args.fmt}")
        fmt = out.suffix.lstrip(".").lower() or args.fmt
        plot_single(p, out, fmt, tz, tz_lbl, not args.no_solar_energy, not args.no_kt, args.diurnal, args.diagnostics, args.var)


if __name__ == "__main__":
    main()
