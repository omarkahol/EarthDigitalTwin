"""Publication-grade pure-vector PDF diagrams for solar analysis reports."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import matplotlib as mpl
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.path import Path as MplPath

# Palette
NAVY = "#0F2942"
AMBER = "#D97706"
AMBER_LIGHT = "#F59E0B"
EMERALD = "#059669"
SLATE = "#475569"
SLATE_LIGHT = "#94A3B8"
CRIMSON = "#DC2626"
SKY = "#0284C7"
ICE = "#F4F7FA"
WHITE = "#FFFFFF"

PLANE_COLORS = [NAVY, SKY, EMERALD, CRIMSON, SLATE]


def apply_report_style(ax: plt.Axes | None = None) -> None:
    """Apply consistent publication-grade sans-serif styling to matplotlib figures."""
    mpl.rcParams["pdf.fonttype"] = 42
    mpl.rcParams["ps.fonttype"] = 42
    mpl.rcParams["font.family"] = "sans-serif"
    mpl.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]
    mpl.rcParams["axes.edgecolor"] = "#CBD5E1"
    mpl.rcParams["axes.linewidth"] = 0.8
    if ax is not None:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, linestyle=":", color="#E2E8F0", linewidth=0.7, alpha=0.8)


def _configure_rc() -> None:
    apply_report_style(None)


def _az_to_xy(az_deg: float, r: float) -> tuple[float, float]:
    """Convert compass azimuth (0=N, 90=E, 180=S, 270=W) to Cartesian (x, y)."""
    rad = math.radians(az_deg)
    return r * math.sin(rad), r * math.cos(rad)


def _get_opt_p50(data: dict[str, Any]) -> dict[str, Any]:
    return data.get("opt_p50") or data.get("sensitivity", {}).get("opt_p50") or {}


def make_fig_orientation_compass(data: dict[str, Any], out_path: str | Path) -> Path:
    """Create a polar orientation compass PDF (~5.2 x 4.8 in)."""
    _configure_rc()
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    opt_p50 = _get_opt_p50(data)
    opt_az = float(opt_p50.get("azimuth_deg", 180.0))
    planes = data.get("planes_results", [])

    fig, ax = plt.subplots(figsize=(5.2, 4.6), dpi=300)
    fig.patch.set_facecolor(WHITE)
    ax.set_facecolor(WHITE)
    ax.set_aspect("equal")
    ax.axis("off")

    R_MAX = 1.0
    R_BEZEL_IN = 1.04
    R_BEZEL_OUT = 1.11

    # 0. Micro-scale OpenFreeMap z14 vector map underlay (buildings, streets, landcover)
    import urllib.request
    from matplotlib.lines import Line2D

    radius_m = max(10.0, min(250.0, float(data.get("config", {}).get("compass_map_radius_m", 15.0))))
    house_frame = data.get("config", {}).get("house_frame", {})
    meta = data.get("meta", {})
    if house_frame.get("enabled") and float(house_frame.get("center_lat_deg", 0.0)) != 0.0:
        lat0 = float(house_frame["center_lat_deg"])
        lon0 = float(house_frame["center_lon_deg"])
    else:
        lat0 = float(meta.get("lat_deg", 46.0337))
        lon0 = float(meta.get("lon_deg", 12.5282))

    zoom_micro = 14
    cdir = Path(".cache/tiles/openfreemap")
    cdir.mkdir(parents=True, exist_ok=True)
    tilejson_path = cdir / "tilejson.json"
    tile_url_tmpl = None
    try:
        if not tilejson_path.exists():
            req = urllib.request.Request(
                "https://tiles.openfreemap.org/planet",
                headers={"User-Agent": "SolarReportBuilder/1.0"},
            )
            with urllib.request.urlopen(req, timeout=8) as resp:
                tilejson_path.write_bytes(resp.read())
        tj = json.loads(tilejson_path.read_text(encoding="utf-8"))
        tiles_list = tj.get("tiles", [])
        if tiles_list:
            tile_url_tmpl = tiles_list[0]
    except Exception:
        tile_url_tmpl = None

    clip_circle = patches.Circle((0, 0), R_MAX, transform=ax.transData)
    ax.add_patch(patches.Circle((0, 0), R_MAX, facecolor="#F8FAFC", edgecolor="none", zorder=0))

    if tile_url_tmpl:
        cx_m, cy_m = _deg2num(lat0, lon0, zoom_micro)
        seen_streets: set[str] = set()
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                tx, ty = cx_m + dx, cy_m + dy
                pbf_path = cdir / f"{zoom_micro}_{tx}_{ty}.pbf"
                if not pbf_path.exists():
                    url = tile_url_tmpl.format(z=zoom_micro, x=tx, y=ty)
                    try:
                        req = urllib.request.Request(url, headers={"User-Agent": "SolarReportBuilder/1.0"})
                        with urllib.request.urlopen(req, timeout=8) as resp:
                            pbf_path.write_bytes(resp.read())
                    except Exception:
                        continue
                try:
                    layers = _decode_mvt_tile(pbf_path.read_bytes())
                except Exception:
                    continue

                def _to_norm(px: float, py: float, ext: float) -> tuple[float, float]:
                    ekm, nkm = _tile_xy_to_km(tx, ty, px, py, ext, zoom_micro, lat0, lon0)
                    return (ekm * 1000.0) / radius_m, (nkm * 1000.0) / radius_m

                for lname in ("landcover", "park"):
                    for feat in layers.get(lname, []):
                        ext = feat["extent"]
                        for ring in feat["coords"]:
                            if len(ring) < 3:
                                continue
                            pts = [_to_norm(p[0], p[1], ext) for p in ring]
                            poly = patches.Polygon(pts, closed=True, facecolor="#E8F3EB", edgecolor="none", alpha=0.8, zorder=0.5)
                            poly.set_clip_path(clip_circle)
                            ax.add_patch(poly)

                for feat in layers.get("landuse", []):
                    ext = feat["extent"]
                    for ring in feat["coords"]:
                        if len(ring) < 3:
                            continue
                        pts = [_to_norm(p[0], p[1], ext) for p in ring]
                        poly = patches.Polygon(pts, closed=True, facecolor="#F1F5F9", edgecolor="none", alpha=0.8, zorder=0.6)
                        poly.set_clip_path(clip_circle)
                        ax.add_patch(poly)

                for feat in layers.get("transportation", []):
                    cls = str(feat["props"].get("class", ""))
                    if cls in ("motorway", "trunk", "primary", "secondary"):
                        lw_case, lw_core = 4.2, 2.8
                    elif cls in ("tertiary", "minor", "residential", "service"):
                        lw_case, lw_core = 3.2, 2.0
                    else:
                        lw_case, lw_core = 1.6, 0.9
                    ext = feat["extent"]
                    for line in feat["coords"]:
                        if len(line) < 2:
                            continue
                        pts = [_to_norm(p[0], p[1], ext) for p in line]
                        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
                        ln_c, = ax.plot(xs, ys, color="#94A3B8", linewidth=lw_case, solid_capstyle="round", alpha=0.75, zorder=0.8)
                        ln_f, = ax.plot(xs, ys, color="#FFFFFF", linewidth=lw_core, solid_capstyle="round", alpha=0.95, zorder=0.85)
                        ln_c.set_clip_path(clip_circle)
                        ln_f.set_clip_path(clip_circle)

                for feat in layers.get("building", []):
                    ext = feat["extent"]
                    for ring in feat["coords"]:
                        if len(ring) < 3:
                            continue
                        pts = [_to_norm(p[0], p[1], ext) for p in ring]
                        poly = patches.Polygon(
                            pts, closed=True, facecolor="#CBD5E1", edgecolor="#475569", linewidth=0.9, alpha=0.82, zorder=1.0
                        )
                        poly.set_clip_path(clip_circle)
                        ax.add_patch(poly)

                for feat in layers.get("transportation_name", []):
                    sname = feat["props"].get("name") or feat["props"].get("name:en")
                    if not sname or str(sname) in seen_streets:
                        continue
                    ext = feat["extent"]
                    for grp in feat["coords"]:
                        if not grp:
                            continue
                        mid = grp[len(grp) // 2]
                        nx, ny = _to_norm(mid[0], mid[1], ext)
                        if math.hypot(nx, ny) <= 0.78:
                            seen_streets.add(str(sname))
                            t_lbl = ax.text(
                                nx, ny, str(sname), fontsize=5.8, color=SLATE, ha="center", va="center",
                                bbox=dict(boxstyle="round,pad=0.10", facecolor=WHITE, edgecolor="none", alpha=0.78),
                                zorder=1.1,
                            )
                            t_lbl.set_clip_path(clip_circle)
                            break

    # 1. Concentric dashed rings (25%, 50%, 75%, 100%)
    for frac in (0.25, 0.50, 0.75, 1.00):
        ring = patches.Circle(
            (0, 0),
            frac * R_MAX,
            fill=False,
            edgecolor=SLATE_LIGHT,
            linewidth=0.7 if frac < 1.0 else 1.0,
            linestyle=(0, (3, 3)) if frac < 1.0 else "-",
            alpha=0.55 if frac < 1.0 else 0.75,
            zorder=1,
        )
        ax.add_patch(ring)

    # 2. Radial spokes every 15 deg, bold at 45 deg
    for deg in range(0, 360, 15):
        is_major = deg % 45 == 0
        x1, y1 = _az_to_xy(deg, 0.0)
        x2, y2 = _az_to_xy(deg, R_MAX)
        ax.plot(
            [x1, x2],
            [y1, y2],
            color=SLATE if is_major else SLATE_LIGHT,
            linewidth=0.85 if is_major else 0.45,
            alpha=0.55 if is_major else 0.35,
            zorder=1,
        )

    # 3. Subtle 8-point architectural compass rose watermark at center
    rose_r_outer = 0.34
    rose_r_inner = 0.10
    for i in range(8):
        az = i * 45.0
        r_tip = rose_r_outer if i % 2 == 0 else rose_r_outer * 0.74
        p_tip = _az_to_xy(az, r_tip)
        p_left = _az_to_xy(az - 22.5, rose_r_inner)
        p_right = _az_to_xy(az + 22.5, rose_r_inner)

        # Right half of point
        poly_r = patches.Polygon(
            [(0, 0), p_tip, p_right],
            closed=True,
            facecolor=CRIMSON if i == 0 else SLATE_LIGHT,
            edgecolor=CRIMSON if i == 0 else SLATE,
            linewidth=0.4,
            alpha=0.65 if i == 0 else 0.18,
            zorder=2,
        )
        # Left half of point
        poly_l = patches.Polygon(
            [(0, 0), p_tip, p_left],
            closed=True,
            facecolor=CRIMSON if i == 0 else ICE,
            edgecolor=CRIMSON if i == 0 else SLATE,
            linewidth=0.4,
            alpha=0.38 if i == 0 else 0.25,
            zorder=2,
        )
        ax.add_patch(poly_r)
        ax.add_patch(poly_l)

    center_cap = patches.Circle(
        (0, 0), 0.032, facecolor=WHITE, edgecolor=NAVY, linewidth=0.9, zorder=6
    )
    ax.add_patch(center_cap)

    # 4. Optimal Azimuth Window (+-20 deg around opt_p50.azimuth_deg)
    # Convert compass azimuth to matplotlib Wedge angles (0 deg = +x, CCW)
    # compass az -> math angle = 90 - az
    theta1 = 90.0 - (opt_az + 20.0)
    theta2 = 90.0 - (opt_az - 20.0)
    opt_wedge = patches.Wedge(
        (0, 0),
        R_MAX,
        theta1,
        theta2,
        facecolor=AMBER_LIGHT,
        edgecolor=AMBER,
        linewidth=1.1,
        linestyle="--",
        alpha=0.20,
        zorder=3,
    )
    ax.add_patch(opt_wedge)

    # Gold star marker at exact optimal azimuth
    sx, sy = _az_to_xy(opt_az, R_MAX * 0.96)
    ax.plot(
        sx,
        sy,
        marker="*",
        markersize=11,
        color=AMBER_LIGHT,
        markeredgecolor=NAVY,
        markeredgewidth=0.7,
        zorder=8,
    )

    # 5. Outer bezel with tick marks every 5 deg and degree labels every 30 deg
    bezel_ring = patches.Circle(
        (0, 0), R_BEZEL_IN, fill=False, edgecolor=NAVY, linewidth=1.2, zorder=4
    )
    ax.add_patch(bezel_ring)

    for deg in range(0, 360, 5):
        if deg % 30 == 0:
            r0, r1, lw = R_BEZEL_IN, R_BEZEL_OUT, 1.0
        elif deg % 15 == 0:
            r0, r1, lw = R_BEZEL_IN, R_BEZEL_IN + 0.045, 0.7
        else:
            r0, r1, lw = R_BEZEL_IN, R_BEZEL_IN + 0.025, 0.45
        x0, y0 = _az_to_xy(deg, r0)
        x1, y1 = _az_to_xy(deg, r1)
        ax.plot([x0, x1], [y0, y1], color=NAVY, linewidth=lw, zorder=4)

        if deg % 30 == 0:
            lx, ly = _az_to_xy(deg, R_BEZEL_OUT + 0.075)
            ax.text(
                lx,
                ly,
                f"{deg}°",
                ha="center",
                va="center",
                fontsize=7.2,
                color=SLATE,
                fontweight="normal",
                zorder=5,
            )

    # Cardinal & intercardinal labels
    cardinals = [
        (0, "N", True),
        (45, "NE", False),
        (90, "E", True),
        (135, "SE", False),
        (180, "S", True),
        (225, "SW", False),
        (270, "W", True),
        (315, "NW", False),
    ]
    for deg, label, is_cardinal in cardinals:
        cx, cy = _az_to_xy(deg, 0.86 if is_cardinal else 0.90)
        ax.text(
            cx,
            cy,
            label,
            ha="center",
            va="center",
            fontsize=9.5 if is_cardinal else 7.5,
            fontweight="bold",
            color=CRIMSON if deg == 0 else NAVY,
            bbox=dict(
                boxstyle="round,pad=0.14",
                facecolor=WHITE,
                edgecolor="none",
                alpha=0.90,
            ),
            zorder=8,
        )

    # 5b. House Reference Frame (if enabled)
    house_frame = data.get("config", {}).get("house_frame", {})
    if house_frame.get("enabled"):
        h_north = float(house_frame.get("north_azimuth_deg", 0.0))
        h_offset = float(house_frame.get("offset_from_north_deg", 0.0))
        # Subtle rotated house footprint square at center
        sq_r = 0.24
        sq_pts = [
            _az_to_xy(h_north + a, sq_r) for a in (45.0, 135.0, 225.0, 315.0)
        ]
        house_poly = patches.Polygon(
            sq_pts,
            closed=True,
            facecolor="#0D9488",
            edgecolor="#0F766E",
            linewidth=1.1,
            alpha=0.14,
            zorder=4,
        )
        ax.add_patch(house_poly)
        for tag, off in (("R-N", 0.0), ("R-E", 90.0), ("R-S", 180.0), ("R-W", 270.0)):
            haz = (h_north + off) % 360.0
            hx, hy = _az_to_xy(haz, R_MAX)
            ax.plot([0, hx], [0, hy], color="#0D9488", linestyle="--", linewidth=1.15, alpha=0.85, zorder=5)
            mx, my = _az_to_xy(haz, R_MAX * 0.96)
            ax.plot(mx, my, marker="D", markersize=4.5, color="#0D9488", markeredgecolor=WHITE, markeredgewidth=0.5, zorder=6)
            lx, ly = _az_to_xy(haz, R_MAX * 0.78)
            ax.text(
                lx, ly, tag, ha="center", va="center", fontsize=6.5, fontweight="bold",
                color="#0F766E",
                bbox=dict(boxstyle="round,pad=0.12", facecolor=WHITE, edgecolor="#0D9488", lw=0.5, alpha=0.88),
                zorder=6,
            )
        ax.text(
            -1.65, -1.48,
            f"Site Ref System: {h_offset:+.1f}° from True N",
            ha="left", va="center", fontsize=6.8, color="#0F766E", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.18", facecolor=WHITE, edgecolor="#0D9488", lw=0.6, alpha=0.92),
            zorder=8,
        )

    # 6. Bold directional arrows for each configured roof plane
    max_kwp = max((float(p.get("rated_kwp", 1.0)) for p in planes), default=1.0)
    max_kwp = max(max_kwp, 0.1)
    used_badge_angles: list[float] = []

    for idx, plane in enumerate(planes):
        az = float(plane.get("azimuth_deg", 180.0))
        tilt = float(plane.get("tilt_deg", 30.0))
        kwp = float(plane.get("rated_kwp", 1.0))
        name = plane.get("name", f"Plane {idx + 1}")
        color = PLANE_COLORS[idx % len(PLANE_COLORS)]

        # Length proportional to rated_kwp, capped at 0.74 so cardinal labels remain clear
        arrow_r = 0.30 + 0.44 * (kwp / max_kwp)
        ax_end, ay_end = _az_to_xy(az, arrow_r)

        ax.annotate(
            "",
            xy=(ax_end, ay_end),
            xytext=(0, 0),
            arrowprops=dict(
                arrowstyle="-|>,head_width=0.35,head_length=0.55",
                color=color,
                lw=2.8,
                shrinkA=2,
                shrinkB=0,
            ),
            zorder=7,
        )

        # Non-overlapping callout badge with angular repulsion from cardinals & prior badges
        badge_az = az % 360.0
        for card in (0.0, 90.0, 180.0, 270.0, 360.0):
            if abs(badge_az - card) < 15.0:
                badge_az = (badge_az + (26.0 if idx % 2 == 0 else -26.0)) % 360.0
                break
        for prev_az in used_badge_angles:
            diff = abs((badge_az - prev_az + 180.0) % 360.0 - 180.0)
            if diff < 28.0:
                badge_az = (badge_az + 30.0) % 360.0
        used_badge_angles.append(badge_az)

        prefix = f"P{idx + 1}: " if len(planes) > 1 else ""
        badge_text = f"{prefix}{name}\n({az:.0f}°, {tilt:.0f}° tilt, {kwp:.1f} kWp)"
        bx, by = _az_to_xy(badge_az, R_BEZEL_OUT + 0.36)
        ha = "center"
        if bx > 0.25:
            ha = "left"
        elif bx < -0.25:
            ha = "right"

        ax.annotate(
            badge_text,
            xy=(ax_end, ay_end),
            xytext=(bx, by),
            ha=ha,
            va="center",
            fontsize=7.2,
            fontweight="bold",
            color=NAVY,
            bbox=dict(
                boxstyle="round,pad=0.30",
                facecolor=ICE,
                edgecolor=color,
                linewidth=1.1,
            ),
            arrowprops=dict(
                arrowstyle="-",
                color=color,
                linewidth=0.9,
                linestyle=":",
                shrinkA=2,
                shrinkB=4,
            ),
            zorder=9,
        )

    # Clean legend at bottom-right using real matplotlib handles (no missing Unicode glyphs)
    handles = [
        Line2D([0], [0], marker="*", color="w", markerfacecolor=AMBER_LIGHT, markeredgecolor=NAVY, markersize=8, label="Opt ±20°")
    ]
    if house_frame.get("enabled"):
        handles.append(
            Line2D([0], [0], marker="D", color="w", markerfacecolor="#0D9488", markeredgecolor=WHITE, markersize=5.5, label="House Axis")
        )
    ax.legend(
        handles=handles, loc="lower right", bbox_to_anchor=(1.0, -0.02),
        fontsize=6.5, frameon=True, facecolor=WHITE, edgecolor=SLATE_LIGHT, framealpha=0.92, ncol=2,
        handletextpad=0.3, columnspacing=0.6,
    )
    if not house_frame.get("enabled"):
        ax.text(
            -1.65, -1.48,
            f"Map radius: {radius_m:.0f} m",
            ha="left", va="center", fontsize=6.8, color=SLATE, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.18", facecolor=WHITE, edgecolor=SLATE_LIGHT, lw=0.6, alpha=0.92),
            zorder=8,
        )
    else:
        ax.text(
            -1.65, -1.32,
            f"Map radius: {radius_m:.0f} m",
            ha="left", va="center", fontsize=6.5, color=SLATE,
            bbox=dict(boxstyle="round,pad=0.14", facecolor=WHITE, edgecolor=SLATE_LIGHT, lw=0.5, alpha=0.90),
            zorder=8,
        )

    # Title & Legend strip
    ax.set_xlim(-1.72, 1.72)
    ax.set_ylim(-1.62, 1.55)
    ax.set_title(
        "Array Azimuth & Optimal Window",
        fontsize=10.5,
        fontweight="bold",
        color=NAVY,
        pad=6,
    )

    fig.tight_layout(pad=0.4)
    fig.savefig(out, format="pdf", bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig_house_tilt_geometry(data: dict[str, Any], out_path: str | Path) -> Path:
    """Create a cross-section architectural house & solar tilt geometry PDF (~5.8 x 4.6 in)."""
    _configure_rc()
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    opt_p50 = _get_opt_p50(data)
    opt_tilt = float(opt_p50.get("tilt_deg", 35.0))
    planes = data.get("planes_results", [])
    inst_tilt = float(planes[0].get("tilt_deg", opt_tilt)) if planes else opt_tilt
    vis_tilt = max(15.0, min(60.0, inst_tilt))
    tilt_rad = math.radians(vis_tilt)

    lat_deg = float(data.get("meta", {}).get("lat_deg", 45.0))
    alpha_eq = max(15.0, min(75.0, 90.0 - abs(lat_deg)))
    alpha_sum = max(25.0, min(82.0, alpha_eq + 23.44))
    alpha_win = max(8.0, min(55.0, alpha_eq - 23.44))

    fig, ax = plt.subplots(figsize=(5.8, 4.6), dpi=300)
    fig.patch.set_facecolor(WHITE)
    ax.set_facecolor(WHITE)
    ax.set_aspect("equal")
    ax.axis("off")

    # 1. Hatched horizontal terrain
    ground_y = 0.0
    ax.plot([-1.2, 8.6], [ground_y, ground_y], color=NAVY, linewidth=1.6, zorder=3)
    terrain = patches.Rectangle(
        (-1.2, -0.45),
        9.8,
        0.45,
        facecolor=ICE,
        edgecolor="none",
        hatch="///",
        zorder=1,
    )
    ax.add_patch(terrain)
    # Subtle hatch color override
    terrain.set_edgecolor(SLATE_LIGHT)
    terrain.set_linewidth(0.0)

    # 2. Bilaterally symmetric pitched-roof house cross-section
    wall_left = 1.0
    wall_right = 4.6
    center_x = 0.5 * (wall_left + wall_right)  # 2.80 exact center
    wall_h = 2.0
    eave_x = 0.38

    # Foundation slab
    slab = patches.Rectangle(
        (wall_left - 0.12, ground_y),
        (wall_right - wall_left) + 0.24,
        0.10,
        facecolor=SLATE_LIGHT,
        edgecolor=NAVY,
        linewidth=0.8,
        zorder=2,
    )
    ax.add_patch(slab)

    # House body
    house_body = patches.Rectangle(
        (wall_left, ground_y + 0.10),
        wall_right - wall_left,
        wall_h - 0.10,
        facecolor=ICE,
        edgecolor=SLATE,
        linewidth=1.3,
        zorder=2,
    )
    ax.add_patch(house_body)

    # Centered front door + symmetric mullioned windows
    door = patches.Rectangle(
        (center_x - 0.28, ground_y + 0.10),
        0.56,
        1.10,
        facecolor=WHITE,
        edgecolor=SLATE,
        linewidth=1.0,
        zorder=3,
    )
    ax.add_patch(door)
    ax.plot(center_x + 0.18, ground_y + 0.62, marker="o", markersize=2.5, color=SLATE, zorder=4)

    for wx0, wx1 in ((1.38, 2.10), (3.50, 4.22)):
        win = patches.Rectangle(
            (wx0, 0.72),
            wx1 - wx0,
            0.76,
            facecolor=WHITE,
            edgecolor=SLATE,
            linewidth=1.0,
            zorder=3,
        )
        ax.add_patch(win)
        wmx = 0.5 * (wx0 + wx1)
        ax.plot([wmx, wmx], [0.72, 1.48], color=SLATE_LIGHT, lw=0.8, zorder=3)
        ax.plot([wx0, wx1], [1.10, 1.10], color=SLATE_LIGHT, lw=0.8, zorder=3)

    # Exact symmetric pitched roof: peak_x == center_x
    left_eave_x = wall_left - eave_x
    right_eave_x = wall_right + eave_x
    left_eave_y = wall_h
    right_eave_y = wall_h
    half_span = right_eave_x - center_x  # 2.18
    peak_x = center_x
    peak_y = wall_h + half_span * math.tan(tilt_rad)

    roof_poly = patches.Polygon(
        [
            (left_eave_x, left_eave_y),
            (peak_x, peak_y),
            (right_eave_x, right_eave_y),
        ],
        closed=True,
        facecolor="#E2E8F0",
        edgecolor=NAVY,
        linewidth=1.5,
        zorder=4,
    )
    ax.add_patch(roof_poly)

    # 3. PV Solar Panel mounted on rails along the right roof slope
    # Panel base near right eave, extending up-slope
    panel_len = 2.15
    rail_offset = 0.12
    ux = -math.cos(tilt_rad)  # unit vector up-slope (left & up)
    uy = math.sin(tilt_rad)
    nx = math.sin(tilt_rad)   # unit normal (right & up)
    ny = math.cos(tilt_rad)

    p_base_x = right_eave_x - 0.25 * math.cos(tilt_rad) + rail_offset * nx
    p_base_y = right_eave_y + 0.25 * math.sin(tilt_rad) + rail_offset * ny
    p_top_x = p_base_x + panel_len * ux
    p_top_y = p_base_y + panel_len * uy

    # Mounting rails
    for frac in (0.18, 0.82):
        rx = p_base_x + frac * panel_len * ux
        ry = p_base_y + frac * panel_len * uy
        ax.plot(
            [rx, rx - rail_offset * nx],
            [ry, ry - rail_offset * ny],
            color=SLATE,
            linewidth=2.0,
            zorder=5,
        )

    # Panel thickness
    panel_thick = 0.09
    panel_verts = [
        (p_base_x, p_base_y),
        (p_top_x, p_top_y),
        (p_top_x + panel_thick * nx, p_top_y + panel_thick * ny),
        (p_base_x + panel_thick * nx, p_base_y + panel_thick * ny),
    ]
    panel_patch = patches.Polygon(
        panel_verts,
        closed=True,
        facecolor=NAVY,
        edgecolor=NAVY,
        linewidth=1.2,
        zorder=6,
    )
    ax.add_patch(panel_patch)

    # Crisp white silicon cell-grid lines along panel
    for i in range(1, 6):
        f = i / 6.0
        gx = p_base_x + f * panel_len * ux
        gy = p_base_y + f * panel_len * uy
        ax.plot(
            [gx, gx + panel_thick * nx],
            [gy, gy + panel_thick * ny],
            color=WHITE,
            linewidth=0.7,
            alpha=0.85,
            zorder=7,
        )

    # Panel center (on top surface)
    pc_x = 0.5 * (p_base_x + p_top_x) + panel_thick * nx
    pc_y = 0.5 * (p_base_y + p_top_y) + panel_thick * ny

    # 4. Extended dashed horizontal reference line at panel base + Amber tilt arc
    ax.plot(
        [p_base_x - 1.55, p_base_x + 0.6],
        [p_base_y, p_base_y],
        color=SLATE,
        linestyle="--",
        linewidth=1.0,
        zorder=5,
    )
    tilt_arc = patches.Arc(
        (p_base_x, p_base_y),
        1.15,
        1.15,
        angle=0,
        theta1=180.0 - vis_tilt,
        theta2=180.0,
        color=AMBER,
        linewidth=2.0,
        zorder=7,
    )
    ax.add_patch(tilt_arc)
    ax.text(
        p_base_x - 0.72,
        p_base_y + 0.25,
        f"Installed β = {inst_tilt:.1f}°",
        ha="right",
        va="bottom",
        fontsize=8.0,
        fontweight="bold",
        color=AMBER,
        bbox=dict(boxstyle="round,pad=0.2", facecolor=WHITE, edgecolor="none", alpha=0.88),
        zorder=8,
    )

    # Optional dashed Amber reference line for optimal tilt if different from installed
    if abs(inst_tilt - opt_tilt) >= 1.5:
        opt_rad = math.radians(max(15.0, min(60.0, opt_tilt)))
        opt_top_x = p_base_x - panel_len * math.cos(opt_rad)
        opt_top_y = p_base_y + panel_len * math.sin(opt_rad)
        ax.plot(
            [p_base_x, opt_top_x],
            [p_base_y, opt_top_y],
            color=AMBER,
            linestyle="--",
            linewidth=1.5,
            zorder=7,
        )
        ax.text(
            left_eave_x + 0.15,
            peak_y + 0.55,
            f"Installed {inst_tilt:.1f}° vs. Opt {opt_tilt:.1f}°",
            ha="left",
            va="bottom",
            fontsize=7.6,
            fontweight="bold",
            color=NAVY,
            bbox=dict(boxstyle="round,pad=0.25", facecolor=ICE, edgecolor=AMBER, lw=0.8, alpha=0.95),
            zorder=8,
        )

    # 5. Bold Emerald Panel Surface Normal Vector n + 90-deg right-angle symbol
    n_len = 1.45
    n_end_x = pc_x + n_len * nx
    n_end_y = pc_y + n_len * ny
    ax.annotate(
        "",
        xy=(n_end_x, n_end_y),
        xytext=(pc_x, pc_y),
        arrowprops=dict(arrowstyle="-|>,head_width=0.25,head_length=0.4", color=EMERALD, lw=2.2),
        zorder=8,
    )
    ax.text(
        n_end_x - 0.08,
        n_end_y + 0.12,
        "n (Normal)",
        fontsize=8.0,
        fontweight="bold",
        color=EMERALD,
        ha="right",
        va="bottom",
        bbox=dict(boxstyle="round,pad=0.15", facecolor=WHITE, edgecolor="none", alpha=0.85),
        zorder=8,
    )

    # 90-deg right angle symbol at panel center
    sq = 0.16
    ra_pts = [
        (pc_x + sq * ux, pc_y + sq * uy),
        (pc_x + sq * ux + sq * nx, pc_y + sq * uy + sq * ny),
        (pc_x + sq * nx, pc_y + sq * ny),
    ]
    ax.plot([p[0] for p in ra_pts], [p[1] for p in ra_pts], color=EMERALD, lw=1.0, zorder=7)

    # 6. Radiant Vector Sun + Incoming Solar Beam Vector s
    sun_x, sun_y = 8.1, 4.55
    for r_glow, alp in ((0.52, 0.10), (0.38, 0.20)):
        ax.add_patch(
            patches.Circle((sun_x, sun_y), r_glow, facecolor=AMBER_LIGHT, edgecolor="none", alpha=alp, zorder=4)
        )
    for k in range(12):
        ang = math.radians(k * 30.0)
        ax.plot(
            [sun_x + 0.28 * math.cos(ang), sun_x + 0.48 * math.cos(ang)],
            [sun_y + 0.28 * math.sin(ang), sun_y + 0.48 * math.sin(ang)],
            color=AMBER,
            linewidth=1.3,
            zorder=5,
        )
    ax.add_patch(
        patches.Circle((sun_x, sun_y), 0.23, facecolor=AMBER_LIGHT, edgecolor=AMBER, linewidth=1.2, zorder=6)
    )

    dx_s = pc_x - sun_x
    dy_s = pc_y - sun_y
    dist_s = math.hypot(dx_s, dy_s)
    sx_start = sun_x + 0.55 * (dx_s / dist_s)
    sy_start = sun_y + 0.55 * (dy_s / dist_s)
    ax.annotate(
        "",
        xy=(pc_x, pc_y),
        xytext=(sx_start, sy_start),
        arrowprops=dict(arrowstyle="-|>,head_width=0.25,head_length=0.4", color=AMBER, lw=2.2),
        zorder=8,
    )
    ax.text(
        0.5 * (sx_start + pc_x) + 0.35,
        0.5 * (sy_start + pc_y) - 0.35,
        "s (Solar Beam)",
        fontsize=8.0,
        fontweight="bold",
        color=AMBER,
        ha="left",
        va="top",
        bbox=dict(boxstyle="round,pad=0.15", facecolor=WHITE, edgecolor="none", alpha=0.85),
        zorder=8,
    )

    # Separate clean seasonal solar elevation reference at right ground (6.8, 0.0)
    ref_x, ref_y = 6.8, ground_y
    for label, alp_deg, col, r_g in (
        (f"Jun 21 ({alpha_sum:.0f}°)", alpha_sum, CRIMSON, 1.85),
        (f"Dec 21 ({alpha_win:.0f}°)", alpha_win, SKY, 1.85),
    ):
        gx = ref_x + r_g * math.cos(math.radians(alp_deg))
        gy = ref_y + r_g * math.sin(math.radians(alp_deg))
        ax.plot([ref_x, gx], [ref_y, gy], color=col, linestyle="--", linewidth=1.2, alpha=0.80, zorder=4)
        ax.text(
            gx + 0.08,
            gy + (0.06 if col == CRIMSON else -0.06),
            label,
            fontsize=7.2,
            fontweight="bold",
            color=col,
            ha="left",
            va="center",
            zorder=5,
        )

    # 7. Incidence Angle theta_i arc between s (reversed, pointing to sun) and n
    ang_n = math.degrees(math.atan2(ny, nx))
    ang_s_rev = math.degrees(math.atan2(-dy_s, -dx_s))
    th1, th2 = min(ang_n, ang_s_rev), max(ang_n, ang_s_rev)
    inc_arc = patches.Arc(
        (pc_x, pc_y),
        1.1,
        1.1,
        angle=0,
        theta1=th1,
        theta2=th2,
        color=NAVY,
        linewidth=1.4,
        zorder=7,
    )
    ax.add_patch(inc_arc)
    mid_ang = math.radians(0.5 * (th1 + th2))
    ax.text(
        pc_x + 0.70 * math.cos(mid_ang),
        pc_y + 0.70 * math.sin(mid_ang),
        "θᵢ",
        fontsize=9.0,
        fontweight="bold",
        color=NAVY,
        ha="center",
        va="center",
        zorder=8,
    )

    # 8. Solar Elevation alpha_s arc above horizontal ground
    # Extend beam line down to ground_y
    t_ground = (ground_y - sun_y) / dy_s
    g_hit_x = sun_x + t_ground * dx_s
    if 0 < g_hit_x < 8.5:
        ax.plot([pc_x, g_hit_x], [pc_y, ground_y], color=AMBER, linestyle=":", linewidth=1.0, alpha=0.6, zorder=3)
        elev_ang = math.degrees(math.atan2(sun_y - ground_y, sun_x - g_hit_x))
        elev_arc = patches.Arc(
            (g_hit_x, ground_y),
            1.2,
            1.2,
            angle=0,
            theta1=0.0,
            theta2=elev_ang,
            color=SLATE,
            linewidth=1.3,
            zorder=5,
        )
        ax.add_patch(elev_arc)
        ax.text(
            g_hit_x + 0.75,
            ground_y + 0.22,
            "αₛ",
            fontsize=8.5,
            fontweight="bold",
            color=SLATE,
            ha="left",
            va="bottom",
            zorder=6,
        )

    ax.set_xlim(-0.8, 9.2)
    ax.set_ylim(-0.7, 5.4)
    ax.set_title(
        "Solar Panel Tilt Geometry & Incidence Angle",
        fontsize=10.5,
        fontweight="bold",
        color=NAVY,
        pad=6,
    )

    fig.tight_layout(pad=0.4)
    fig.savefig(out, format="pdf", bbox_inches="tight")
    plt.close(fig)
    return out


# ---------------------------------------------------------------------------
# Zero-dependency MVT (.pbf) decoder & Pure-Vector Site Map
# ---------------------------------------------------------------------------


def _read_varint(buf: bytes, pos: int) -> tuple[int, int]:
    val = 0
    shift = 0
    while pos < len(buf):
        b = buf[pos]
        pos += 1
        val |= (b & 0x7F) << shift
        if not (b & 0x80):
            return val, pos
        shift += 7
    return val, pos


def _zigzag(n: int) -> int:
    return (n >> 1) ^ -(n & 1)


def _decode_mvt_geometry(geom_ints: list[int], geom_type: int) -> list[list[tuple[int, int]]]:
    """Decode MVT geometry command stream into list of rings/lines/points."""
    coords: list[list[tuple[int, int]]] = []
    cur: list[tuple[int, int]] = []
    x, y = 0, 0
    i = 0
    n = len(geom_ints)
    while i < n:
        cmd_int = geom_ints[i]
        i += 1
        cmd = cmd_int & 0x7
        count = cmd_int >> 3
        if cmd == 1:  # MoveTo
            if cur:
                coords.append(cur)
                cur = []
            for _ in range(count):
                if i + 1 >= n:
                    break
                x += _zigzag(geom_ints[i])
                y += _zigzag(geom_ints[i + 1])
                i += 2
                cur.append((x, y))
        elif cmd == 2:  # LineTo
            for _ in range(count):
                if i + 1 >= n:
                    break
                x += _zigzag(geom_ints[i])
                y += _zigzag(geom_ints[i + 1])
                i += 2
                cur.append((x, y))
        elif cmd == 7:  # ClosePath
            if cur and cur[0] != cur[-1]:
                cur.append(cur[0])
            if cur:
                coords.append(cur)
                cur = []
    if cur:
        coords.append(cur)
    return coords


def _decode_mvt_tile(raw_bytes: bytes) -> dict[str, list[dict[str, Any]]]:
    """Decode a gzip-aware Mapbox Vector Tile (.pbf) into {layer_name: [features]}."""
    import gzip

    if raw_bytes[:2] == b"\x1f\x8b":
        raw_bytes = gzip.decompress(raw_bytes)

    layers: dict[str, list[dict[str, Any]]] = {}
    pos = 0
    end = len(raw_bytes)

    while pos < end:
        tag, pos = _read_varint(raw_bytes, pos)
        field_num = tag >> 3
        wire_type = tag & 0x7
        if wire_type == 2:
            length, pos = _read_varint(raw_bytes, pos)
            chunk = raw_bytes[pos : pos + length]
            pos += length
            if field_num == 3:  # Tile.layers
                lname, lfeats = _decode_mvt_layer(chunk)
                if lname:
                    layers[lname] = lfeats
        elif wire_type == 0:
            _, pos = _read_varint(raw_bytes, pos)
        else:
            break

    return layers


def _decode_mvt_layer(buf: bytes) -> tuple[str, list[dict[str, Any]]]:
    name = ""
    extent = 4096
    keys: list[str] = []
    values: list[Any] = []
    raw_features: list[bytes] = []

    pos = 0
    end = len(buf)
    while pos < end:
        tag, pos = _read_varint(buf, pos)
        fn = tag >> 3
        wt = tag & 0x7
        if wt == 2:
            ln, pos = _read_varint(buf, pos)
            sub = buf[pos : pos + ln]
            pos += ln
            if fn == 1:
                name = sub.decode("utf-8", errors="replace")
            elif fn == 2:
                raw_features.append(sub)
            elif fn == 3:
                keys.append(sub.decode("utf-8", errors="replace"))
            elif fn == 4:
                values.append(_decode_mvt_value(sub))
        elif wt == 0:
            val, pos = _read_varint(buf, pos)
            if fn == 5:
                extent = val
        else:
            break

    features: list[dict[str, Any]] = []
    for fbuf in raw_features:
        f = _decode_mvt_feature(fbuf, keys, values, extent)
        if f is not None:
            features.append(f)
    return name, features


def _decode_mvt_value(buf: bytes) -> Any:
    pos = 0
    end = len(buf)
    while pos < end:
        tag, pos = _read_varint(buf, pos)
        fn = tag >> 3
        wt = tag & 0x7
        if wt == 2 and fn == 1:
            ln, pos = _read_varint(buf, pos)
            return buf[pos : pos + ln].decode("utf-8", errors="replace")
        elif wt == 0:
            val, pos = _read_varint(buf, pos)
            if fn == 4:
                return val
            if fn == 5:
                return _zigzag(val)
            if fn == 6:
                return bool(val)
        elif wt == 1:
            pos += 8
        elif wt == 5:
            pos += 4
        else:
            break
    return None


def _decode_mvt_feature(
    buf: bytes, keys: list[str], values: list[Any], extent: int
) -> dict[str, Any] | None:
    tags_packed: list[int] = []
    geom_type = 0
    geom_packed: list[int] = []

    pos = 0
    end = len(buf)
    while pos < end:
        tag, pos = _read_varint(buf, pos)
        fn = tag >> 3
        wt = tag & 0x7
        if wt == 0:
            val, pos = _read_varint(buf, pos)
            if fn == 3:
                geom_type = val
        elif wt == 2:
            ln, pos = _read_varint(buf, pos)
            sub = buf[pos : pos + ln]
            pos += ln
            if fn == 2:
                sp = 0
                while sp < len(sub):
                    v, sp = _read_varint(sub, sp)
                    tags_packed.append(v)
            elif fn == 4:
                sp = 0
                while sp < len(sub):
                    v, sp = _read_varint(sub, sp)
                    geom_packed.append(v)
        else:
            break

    props: dict[str, Any] = {}
    for i in range(0, len(tags_packed) - 1, 2):
        ki, vi = tags_packed[i], tags_packed[i + 1]
        if ki < len(keys) and vi < len(values):
            props[keys[ki]] = values[vi]

    coords = _decode_mvt_geometry(geom_packed, geom_type)
    return {"type": geom_type, "props": props, "coords": coords, "extent": extent}


def _deg2num(lat_deg: float, lon_deg: float, zoom: int) -> tuple[int, int]:
    lat_rad = math.radians(lat_deg)
    n = 2.0**zoom
    xtile = int((lon_deg + 180.0) / 360.0 * n)
    ytile = int((1.0 - math.asinh(math.tan(lat_rad)) / math.pi) / 2.0 * n)
    return xtile, ytile


def _tile_xy_to_km(
    tx: int, ty: int, px: float, py: float, extent: float, zoom: int, lat0: float, lon0: float
) -> tuple[float, float]:
    """Convert MVT tile-local (px, py) to local (east_km, north_km) relative to (lat0, lon0)."""
    n = 2.0**zoom
    gx = tx + px / extent
    gy = ty + py / extent
    lon = gx / n * 360.0 - 180.0
    lat_rad = math.atan(math.sinh(math.pi * (1.0 - 2.0 * gy / n)))
    lat = math.degrees(lat_rad)

    km_per_deg_lat = 111.32
    km_per_deg_lon = 111.32 * math.cos(math.radians(lat0))
    return (lon - lon0) * km_per_deg_lon, (lat - lat0) * km_per_deg_lat


def make_fig_vector_site_map(
    data: dict[str, Any],
    out_path: str | Path,
    cache_dir: str | Path = ".cache/tiles/openfreemap",
) -> Path:
    """Create a 100% pure-vector circular 5 km site context map PDF (~4.8 x 4.8 in)."""
    import urllib.request

    _configure_rc()
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    cdir = Path(cache_dir)
    cdir.mkdir(parents=True, exist_ok=True)

    meta = data.get("meta", {})
    lat0 = float(meta.get("lat_deg", 46.0337))
    lon0 = float(meta.get("lon_deg", 12.5282))
    zoom = 13
    cx, cy = _deg2num(lat0, lon0, zoom)

    # Fetch / load TileJSON
    tilejson_path = cdir / "tilejson.json"
    tile_url_tmpl = None
    try:
        if not tilejson_path.exists():
            req = urllib.request.Request(
                "https://tiles.openfreemap.org/planet",
                headers={"User-Agent": "SolarReportBuilder/1.0"},
            )
            with urllib.request.urlopen(req, timeout=8) as resp:
                tilejson_path.write_bytes(resp.read())
        tj = json.loads(tilejson_path.read_text(encoding="utf-8"))
        tiles_list = tj.get("tiles", [])
        if tiles_list:
            tile_url_tmpl = tiles_list[0]
    except Exception:
        tile_url_tmpl = None

    fig, ax = plt.subplots(figsize=(4.8, 4.4), dpi=300)
    fig.patch.set_facecolor(WHITE)
    ax.set_facecolor("#F8FAFC")
    ax.set_aspect("equal")

    X_LIM, Y_LIM = 5.0, 4.6
    R_KM = 5.0
    ax.set_xlim(-X_LIM, X_LIM)
    ax.set_ylim(-Y_LIM, Y_LIM)

    # Crisp Navy map frame
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color(NAVY)
        spine.set_linewidth(1.1)

    # Lat/Lon graticule ticks on TOP and LEFT borders
    km_per_deg_lat = 111.32
    km_per_deg_lon = 111.32 * math.cos(math.radians(lat0))
    lon_ticks_deg = [lon0 + d / km_per_deg_lon for d in (-3.5, 0.0, 3.5)]
    lat_ticks_deg = [lat0 + d / km_per_deg_lat for d in (-3.2, 0.0, 3.2)]
    ax.set_xticks([-3.5, 0.0, 3.5])
    ax.set_xticklabels([f"{v:.2f}°E" if v >= 0 else f"{-v:.2f}°W" for v in lon_ticks_deg], fontsize=6.5, color=SLATE)
    ax.set_yticks([-3.2, 0.0, 3.2])
    ax.set_yticklabels([f"{v:.2f}°N" if v >= 0 else f"{-v:.2f}°S" for v in lat_ticks_deg], fontsize=6.5, color=SLATE)
    ax.tick_params(
        top=True, labeltop=True, bottom=False, labelbottom=False,
        left=True, labelleft=True, right=False, labelright=False,
        length=3, pad=2, colors=SLATE,
    )
    ax.grid(True, linestyle="--", color="#94A3B8", linewidth=0.55, alpha=0.38, zorder=5)

    # Rectangular clip path for all map layers
    clip_circle = patches.Rectangle((-X_LIM, -Y_LIM), 2 * X_LIM, 2 * Y_LIM, transform=ax.transData)

    tiles_loaded = 0
    placed_labels: list[tuple[float, float]] = []
    seen_names: set[str] = set()

    if tile_url_tmpl:
        for dx in range(-2, 3):
            for dy in range(-2, 3):
                tx, ty = cx + dx, cy + dy
                cpp_pbf = Path(f".cache/tiles/openfreemap/{zoom}/{tx}/{ty}.pbf")
                pbf_path = cpp_pbf if cpp_pbf.exists() else (cdir / f"{zoom}_{tx}_{ty}.pbf")
                if not pbf_path.exists():
                    url = tile_url_tmpl.format(z=zoom, x=tx, y=ty)
                    try:
                        req = urllib.request.Request(
                            url, headers={"User-Agent": "SolarReportBuilder/1.0"}
                        )
                        with urllib.request.urlopen(req, timeout=8) as resp:
                            pbf_path.write_bytes(resp.read())
                    except Exception:
                        continue
                try:
                    layers = _decode_mvt_tile(pbf_path.read_bytes())
                    tiles_loaded += 1
                except Exception:
                    continue

                # 1. Landcover / Park
                for lname in ("landcover", "park"):
                    for feat in layers.get(lname, []):
                        ext = feat["extent"]
                        for ring in feat["coords"]:
                            if len(ring) < 3:
                                continue
                            pts = [_tile_xy_to_km(tx, ty, p[0], p[1], ext, zoom, lat0, lon0) for p in ring]
                            poly = patches.Polygon(pts, closed=True, facecolor="#E3F0E6", edgecolor="none", zorder=1)
                            poly.set_clip_path(clip_circle)
                            ax.add_patch(poly)

                # 2. Landuse
                for feat in layers.get("landuse", []):
                    ext = feat["extent"]
                    for ring in feat["coords"]:
                        if len(ring) < 3:
                            continue
                        pts = [_tile_xy_to_km(tx, ty, p[0], p[1], ext, zoom, lat0, lon0) for p in ring]
                        poly = patches.Polygon(pts, closed=True, facecolor="#ECEFF4", edgecolor="none", zorder=1)
                        poly.set_clip_path(clip_circle)
                        ax.add_patch(poly)

                # 3. Water / Waterway
                for feat in layers.get("water", []):
                    ext = feat["extent"]
                    for ring in feat["coords"]:
                        if len(ring) < 3:
                            continue
                        pts = [_tile_xy_to_km(tx, ty, p[0], p[1], ext, zoom, lat0, lon0) for p in ring]
                        poly = patches.Polygon(pts, closed=True, facecolor="#C7E7F8", edgecolor="none", zorder=2)
                        poly.set_clip_path(clip_circle)
                        ax.add_patch(poly)
                for feat in layers.get("waterway", []):
                    ext = feat["extent"]
                    for line in feat["coords"]:
                        if len(line) < 2:
                            continue
                        pts = [_tile_xy_to_km(tx, ty, p[0], p[1], ext, zoom, lat0, lon0) for p in line]
                        (ln,) = ax.plot(
                            [p[0] for p in pts],
                            [p[1] for p in pts],
                            color="#7DD3FC",
                            linewidth=1.1,
                            zorder=2,
                        )
                        ln.set_clip_path(clip_circle)

                # 4. Transportation
                for feat in layers.get("transportation", []):
                    cls = str(feat["props"].get("class", ""))
                    if cls in ("motorway", "trunk"):
                        col, lw, zo = "#E5A93C", 1.35, 4
                    elif cls in ("primary", "secondary"):
                        col, lw, zo = "#94A3B8", 0.95, 3
                    else:
                        col, lw, zo = "#CBD5E1", 0.45, 3
                    ext = feat["extent"]
                    for line in feat["coords"]:
                        if len(line) < 2:
                            continue
                        pts = [_tile_xy_to_km(tx, ty, p[0], p[1], ext, zoom, lat0, lon0) for p in line]
                        (ln,) = ax.plot(
                            [p[0] for p in pts],
                            [p[1] for p in pts],
                            color=col,
                            linewidth=lw,
                            solid_capstyle="round",
                            zorder=zo,
                        )
                        ln.set_clip_path(clip_circle)

                # 5. Place labels (at most 7, >= 2.2 km apart)
                for feat in layers.get("place", []):
                    if len(placed_labels) >= 7:
                        break
                    name = feat["props"].get("name") or feat["props"].get("name:en")
                    if not name or str(name) in seen_names:
                        continue
                    ext = feat["extent"]
                    for grp in feat["coords"]:
                        if not grp:
                            continue
                        kx, ky = _tile_xy_to_km(tx, ty, grp[0][0], grp[0][1], ext, zoom, lat0, lon0)
                        if math.hypot(kx, ky) > R_KM * 0.85:
                            break
                        if any(math.hypot(kx - px, ky - py) < 2.2 for px, py in placed_labels):
                            break
                        seen_names.add(str(name))
                        placed_labels.append((kx, ky))
                        # Avoid overlapping the red site pin at (0, 0)
                        tx_lbl, ty_lbl = kx, ky
                        if math.hypot(kx, ky) < 1.1:
                            ty_lbl = ky + (0.80 if ky >= 0 else -0.80)
                            ax.plot([kx, tx_lbl], [ky, ty_lbl], color=SLATE, linestyle=":", linewidth=0.8, zorder=5)
                        ax.text(
                            tx_lbl,
                            ty_lbl,
                            str(name),
                            fontsize=6.8,
                            fontweight="bold",
                            color=NAVY,
                            ha="center",
                            va="center",
                            bbox=dict(
                                boxstyle="round,pad=0.14",
                                facecolor=WHITE,
                                edgecolor="none",
                                alpha=0.85,
                            ),
                            zorder=6,
                        )
                        break

    # Graceful DEM/topographic contour fallback if offline
    if tiles_loaded == 0:
        gx = np.linspace(-R_KM, R_KM, 80)
        gy = np.linspace(-R_KM, R_KM, 80)
        GX, GY = np.meshgrid(gx, gy)
        GZ = 120.0 + 35.0 * np.sin(GX * 0.55) * np.cos(GY * 0.6) + 18.0 * np.cos(GX * 0.3 - GY * 0.35)
        cs = ax.contour(GX, GY, GZ, levels=8, colors=SLATE_LIGHT, linewidths=0.7, alpha=0.6, zorder=2)
        if hasattr(cs, "collections"):
            for coll in cs.collections:
                coll.set_clip_path(clip_circle)
        else:
            cs.set_clip_path(clip_circle)
        ax.text(
            0.0, 4.15, "Offline fallback (synthetic contours)",
            fontsize=6.2, color=SLATE, ha="center", va="top",
            bbox=dict(boxstyle="round,pad=0.14", facecolor=WHITE, edgecolor=SLATE_LIGHT, lw=0.5, alpha=0.88),
            zorder=8,
        )

    # Subtle 2 km & 4 km dashed distance rings with SW (225 deg) labels
    for r_ring, lbl_r in ((2.0, "2 km"), (4.0, "4 km")):
        ax.add_patch(
            patches.Circle((0, 0), r_ring, fill=False, edgecolor=NAVY, linestyle="--", linewidth=0.75, alpha=0.45, zorder=7)
        )
        lx, ly = _az_to_xy(225.0, r_ring)
        ax.text(
            lx, ly, lbl_r, fontsize=6.0, color=NAVY, ha="center", va="center", alpha=0.82,
            bbox=dict(boxstyle="round,pad=0.10", facecolor=WHITE, edgecolor="none", alpha=0.82), zorder=7,
        )

    # Red target pin at (0, 0)
    ax.plot(0, 0, marker="o", markersize=7.5, color=CRIMSON, markeredgecolor=WHITE, markeredgewidth=1.3, zorder=9)

    # Compact North arrow tucked neatly inside top-right corner of the map frame
    na_x, na_y = 4.45, 3.55
    ax.annotate(
        "",
        xy=(na_x, na_y + 0.62),
        xytext=(na_x, na_y),
        arrowprops=dict(arrowstyle="-|>,head_width=0.20,head_length=0.32", color=NAVY, lw=1.4),
        zorder=9,
    )
    ax.text(na_x, na_y + 0.68, "N", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=CRIMSON,
            bbox=dict(boxstyle="round,pad=0.08", facecolor=WHITE, edgecolor="none", alpha=0.85), zorder=9)

    # Crisp 2 km scale bar inside bottom-left corner
    ax.add_patch(
        patches.FancyBboxPatch((-4.75, -4.40), 2.35, 0.55, boxstyle="round,pad=0.08",
                               facecolor=WHITE, edgecolor=SLATE_LIGHT, linewidth=0.6, alpha=0.90, zorder=8)
    )
    ax.plot([-4.55, -2.55], [-4.22, -4.22], color=NAVY, linewidth=2.0, solid_capstyle="butt", zorder=9)
    ax.plot([-4.55, -4.55], [-4.30, -4.14], color=NAVY, linewidth=1.2, zorder=9)
    ax.plot([-2.55, -2.55], [-4.30, -4.14], color=NAVY, linewidth=1.2, zorder=9)
    ax.text(-3.55, -4.12, "2 km", ha="center", va="bottom", fontsize=6.5, fontweight="bold", color=NAVY, zorder=9)

    # Mandatory OSM ODbL attribution watermark
    ax.text(
        4.75, -4.38, "© OpenStreetMap contributors",
        ha="right", va="bottom", fontsize=5.5, color=SLATE,
        bbox=dict(boxstyle="round,pad=0.12", facecolor=WHITE, edgecolor="none", alpha=0.82),
        zorder=9,
    )

    fig.tight_layout(pad=0.2)
    fig.savefig(out, format="pdf", bbox_inches="tight")
    plt.close(fig)
    return out


if __name__ == "__main__":
    data_path = Path(".cache/test_analysis_results.json")
    with data_path.open("r", encoding="utf-8") as f:
        analysis_data = json.load(f)

    compass_pdf = make_fig_orientation_compass(analysis_data, ".cache/test_compass.pdf")
    house_pdf = make_fig_house_tilt_geometry(analysis_data, ".cache/test_house.pdf")
    map_pdf = make_fig_vector_site_map(analysis_data, ".cache/test_site_map.pdf")
    print(f"Generated: {compass_pdf}, {house_pdf}, {map_pdf}")

    # Render PNG previews if pdftoppm is available
    import shutil
    import subprocess

    if shutil.which("pdftoppm"):
        for pdf_p, stem in (
            (compass_pdf, ".cache/test_compass"),
            (house_pdf, ".cache/test_house"),
            (map_pdf, ".cache/test_site_map"),
        ):
            subprocess.run(
                ["pdftoppm", "-png", "-r", "180", "-singlefile", str(pdf_p), stem],
                check=True,
            )
        print("Rendered PNG previews via pdftoppm.")
