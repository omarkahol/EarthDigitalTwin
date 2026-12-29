"""LaTeX-escaped engineering narrative builders for the solar feasibility report."""

from __future__ import annotations

from typing import Any


def _tex_escape(text: str) -> str:
    """Escape special LaTeX characters in plain text."""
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
    out = str(text)
    for old, new in replacements:
        out = out.replace(old, new)
    return out


def _annualize(value: float, span_days: float) -> float:
    """Scale a period total to an annualized 365.25-day equivalent."""
    if span_days <= 0:
        return value
    return value * (365.25 / span_days)


def build_executive_summary(data: dict[str, Any]) -> str:
    """Build a 3-paragraph LaTeX-escaped Executive Summary."""
    meta = data.get("meta", {})
    cfg = data.get("config", {})
    summary = data.get("summary", {})
    losses = data.get("losses", {})
    climate = data.get("climate", {})
    planes = data.get("planes_results", [])
    sens = data.get("sensitivity", {})
    econ = data.get("economics", {})
    uq = data.get("uq", {})

    span_days = float(meta.get("span_days", 365.25))
    is_multi_year = bool(meta.get("is_multi_year", False)) or span_days >= 550.0
    start_date = _tex_escape(meta.get("start_date", "N/A"))
    end_date = _tex_escape(meta.get("end_date", "N/A"))
    total_kwp = float(cfg.get("total_rated_kwp", 0.0))

    kwh_p50 = float(summary.get("kwh_p50", 0.0))
    kwh_p90 = float(summary.get("kwh_p90", 0.0))
    ann_p50 = kwh_p50 if is_multi_year else _annualize(kwh_p50, span_days)
    ann_p90 = kwh_p90 if is_multi_year else _annualize(kwh_p90, span_days)
    spec_p50 = float(summary.get("specific_yield_p50", 0.0))
    spec_p90 = float(summary.get("specific_yield_p90", 0.0))
    pr = float(summary.get("performance_ratio_pct", 0.0))
    cf = float(summary.get("capacity_factor_pct", 0.0))
    spread = float(summary.get("bankability_spread_pct", 0.0))
    mc_samples = int(uq.get("mc_samples", 0))

    if is_multi_year:
        yield_clause = (
            f"delivers a mean annual P50 yield of {kwh_p50:,.0f}\\,kWh/yr "
            f"and a bankable 1-year P90 yield of {kwh_p90:,.0f}\\,kWh/yr."
        )
    else:
        yield_clause = (
            f"delivers a period P50 yield of {kwh_p50:,.0f}\\,kWh "
            f"({ann_p50:,.0f}\\,kWh/yr annualized) and a bankable 1-year P90 yield of {kwh_p90:,.0f}\\,kWh "
            f"({ann_p90:,.0f}\\,kWh/yr annualized)."
        )

    p1 = (
        f"\\textbf{{Production \\& Bankability.}} "
        f"Over the {span_days:.0f}-day evaluation window ({start_date} to {end_date}), "
        f"the {total_kwp:.2f}\\,kWp array {yield_clause} "
        f"Specific yield reaches {spec_p50:,.1f}\\,kWh/kWp (P50) and {spec_p90:,.1f}\\,kWh/kWp (P90), "
        f"with a Performance Ratio (PR) of {pr:.1f}\\% and a Capacity Factor (CF) of {cf:.1f}\\%. "
        f"Combining {mc_samples} Kriging realizations with inter-annual weather, sensor, model, and "
        f"degradation uncertainties yields a full 1-year P50--P90 bankability spread of {spread:.1f}\\%."
    )

    opt_p50 = sens.get("opt_p50", {})
    opt_tilt = float(opt_p50.get("tilt_deg", 0.0))
    opt_az = float(opt_p50.get("azimuth_deg", 180.0))
    opt_sy = float(opt_p50.get("specific_yield", 0.0))

    plane_bits = []
    for p in planes:
        pname = _tex_escape(p.get("name", "Plane"))
        ptilt = float(p.get("tilt_deg", 0.0))
        paz = float(p.get("azimuth_deg", 0.0))
        pct_opt = float(p.get("pct_of_optimal", 0.0))
        plane_bits.append(f"{pname} ({ptilt:.0f}$^\\circ$ tilt, {paz:.0f}$^\\circ$ az., {pct_opt:.1f}\\% of optimal)")
    planes_str = "; ".join(plane_bits) if plane_bits else "configured array planes"

    mppt_note = (
        "Because the array spans multiple orientations, independent MPPT channels or module-level "
        "optimizers are recommended to prevent string mismatch losses."
        if len(planes) > 1
        else "Single-orientation geometry allows straightforward stringing into a single MPPT tracker."
    )

    svf = float(meta.get("svf", 1.0))
    shadow_kwh = float(losses.get("shadow_kwh", 0.0))
    nom_poa = float(losses.get("nominal_poa_kwh", 1.0)) or 1.0
    shadow_pct = 100.0 * shadow_kwh / nom_poa
    summer_d = float(summary.get("summer_daily_kwh", 0.0))
    winter_d = float(summary.get("winter_daily_kwh", 0.0))
    t_min = float(climate.get("temp_min_c", 0.0))
    t_min_date = _tex_escape(climate.get("temp_min_date", "N/A"))

    p2 = (
        f"\\textbf{{Site Geometry, Shading \\& Climate Fit.}} "
        f"The unobstructed site optimum occurs at {opt_tilt:.0f}$^\\circ$ tilt and "
        f"{opt_az:.0f}$^\\circ$ azimuth ({opt_sy:,.1f}\\,kWh/kWp). "
        f"The proposed planes compare as follows: {planes_str}. {mppt_note} "
        f"DEM horizon analysis yields a Sky View Factor (SVF) of {svf:.3f}, restricting horizon "
        f"shading losses to {shadow_kwh:,.1f}\\,kWh ({shadow_pct:.2f}\\% of nominal POA). "
        f"Seasonal output averages {summer_d:.1f}\\,kWh/day in summer versus {winter_d:.1f}\\,kWh/day in winter. "
        f"An extreme minimum ambient temperature of {t_min:.1f}$^\\circ$C (recorded {t_min_date}) "
        f"must be used when verifying cold-morning open-circuit voltage ($V_{{oc}}$) limits for string sizing."
    )

    ilr = float(cfg.get("ilr", 1.0))
    ac_max = float(cfg.get("inverter_ac_max_kw", 0.0))
    clip_kwh = float(losses.get("clipping_kwh", 0.0))
    clip_hrs = float(summary.get("clipped_hours", 0.0))
    life_mwh_p50 = float(summary.get("lifetime_mwh_p50", 0.0))
    life_co2 = float(summary.get("lifetime_co2_tonnes", 0.0))
    deg_pct = float(cfg.get("annual_degradation_pct", 0.5))
    life_yrs = int(cfg.get("lifetime_years", 25))

    econ_str = ""
    if econ.get("enabled"):
        lcoe_p50 = float(econ.get("lcoe_p50", 0.0))
        lcoe_p90 = float(econ.get("lcoe_p90", 0.0))
        sav_p50 = float(econ.get("annual_savings_p50_eur", 0.0))
        sav_p90 = float(econ.get("annual_savings_p90_eur", 0.0))
        pb_p50 = float(econ.get("payback_years_p50", 0.0))
        npv_p50 = float(econ.get("npv_p50_eur", 0.0))
        irr_p50 = float(econ.get("irr_p50_pct", 0.0))
        econ_cfg = cfg.get("economics", {})
        has_tc = float(econ.get("total_tax_credit_eur", 0.0)) > 0.0
        has_sub = float(econ_cfg.get("subsidy_pct", 0.0)) > 0.0
        inc_tag = "after-incentive " if (has_tc or has_sub) else ""
        tc_note = ", incl. amortized tax credit" if has_tc else ""
        econ_str = (
            f" Economically, the system achieves an {inc_tag}discounted LCOE of \\texteuro{{}}{lcoe_p50:.4f}/kWh (P50) and "
            f"\\texteuro{{}}{lcoe_p90:.4f}/kWh (lifetime P90), generating \\texteuro{{}}{sav_p50:,.0f}/yr "
            f"(\\texteuro{{}}{sav_p90:,.0f}/yr under Year-1 P90, excl. tax credit) in Year-1 net cash flow with a simple payback of "
            f"{pb_p50:.1f}\\,years (NPV \\texteuro{{}}{npv_p50:,.0f}, IRR {irr_p50:.1f}\\%)."
        )

    p3 = (
        f"\\textbf{{Inverter Sizing \\& Financial/Carbon Outlook.}} "
        f"With a {ac_max:.1f}\\,kW AC inverter, the Inverter Loading Ratio (ILR) is {ilr:.2f}, "
        f"resulting in {clip_kwh:.1f}\\,kWh of clipping loss across {clip_hrs:.1f}\\,hours "
        f"(modeled with constant inverter efficiency and nominal flat O\\&M). "
        f"Assuming {deg_pct:.2f}\\%/yr compound (exponential) degradation over {life_yrs}\\,years, cumulative P50 "
        f"generation reaches {life_mwh_p50:,.1f}\\,MWh, offsetting {life_co2:,.1f}\\,tonnes of CO$_2$. "
        f"Horizon shading reflects 10\\,m DEM terrain only; near-field obstacles require an on-site shade audit."
        f"{econ_str}"
    )

    return f"{p1}\n\\par\\vspace{{3pt}}\n{p2}\n\\par\\vspace{{3pt}}\n{p3}"


def build_glossary_rows(data: dict[str, Any]) -> str:
    """Return 2-column LaTeX table rows defining 12 essential solar engineering terms."""
    _ = data  # Signature kept uniform with other narrative builders.
    entries = [
        ("P10 / P50 / P90", "Exceedance probability yields: P50 is the median expected output, P10 is exceeded only 10\\% of the time (upside), and P90 is exceeded 90\\% of the time (bankable downside)."),
        ("CVaR-95\\%", "Conditional Value at Risk at 95\\%: expected yield in the worst 5\\% tail, computed analytically from the Gaussian 1-yr bankable distribution (and empirically from Kriging samples in the cumulative fan chart)."),
        ("GHI / DNI / DHI", "Global Horizontal, Direct Normal, and Diffuse Horizontal Irradiance (W/m$^2$ or kWh/m$^2$); GHI combines direct beam on a horizontal surface plus diffuse sky radiation."),
        ("POA Irradiance", "Plane-of-Array Irradiance: total solar irradiance incident on the tilted, oriented module surface, including direct, diffuse, and ground-reflected components."),
        ("Clear-Sky Index ($K_c$)", "Ratio of surface GHI to clear-sky GHI; values near 0.7--1.0 indicate clear skies (short cloud-enhancement spikes can briefly exceed 1.0), while low values indicate overcast conditions."),
        ("Sky View Factor (SVF)", "Fraction of the sky hemisphere visible from the site (0 to 1) after accounting for surrounding terrain or obstructions; 1.000 means a completely unobstructed horizon."),
        ("Performance Ratio (PR)", "Ratio of actual AC energy output to the theoretical nameplate output under the same POA irradiance, capturing thermal, shading, wiring, and inverter losses."),
        ("Capacity Factor (CF)", "Ratio of actual AC energy produced over a period to the maximum possible energy if the array ran continuously at full rated DC capacity."),
        ("ILR (DC/AC Ratio)", "Inverter Loading Ratio: total DC array nameplate power (kWp) divided by inverter maximum AC output (kW). Moderate oversizing (>1.0) improves low-light harvest."),
        ("NOCT \\& $T_{\\text{cell}}$", "Nominal Operating Cell Temperature (under 800\\,W/m$^2$, 20$^\\circ$C ambient, 1\\,m/s wind) used to estimate operating cell temperature $T_{\\text{cell}}$ and thermal derating."),
        ("Spatio-Temporal Kriging", "Geostatistical interpolation that models spatial and temporal correlation across ground weather stations to estimate site irradiance, temperature, and uncertainty."),
        ("LCOE", "Levelized Cost of Energy (\\texteuro{}/kWh): total lifecycle system cost divided by total discounted or lifetime energy production, enabling direct comparison with grid tariffs."),
    ]
    rows = [f"\\textbf{{{term}}} & {defn} \\\\" for term, defn in entries]
    return "\n\\addlinespace[2pt]\n".join(rows)


def _full_month_extremes(data: dict[str, Any]) -> tuple[str, float, str, float]:
    """Return (best_label, best_kwh, worst_label, worst_kwh) across full (>=25d) months."""
    mr = data.get("climate", {}).get("monthly_resource", [])
    partial = set()
    for m in mr:
        mon = str(m.get("month", ""))
        days = int(m.get("clear_days", 0)) + int(m.get("partly_cloudy_days", 0)) + int(m.get("overcast_days", 0))
        if mon and 0 < days < 25:
            partial.add(mon)
    my = data.get("timeseries", {}).get("monthly_yield", [])
    full = [m for m in my if str(m.get("month", "")) not in partial]
    if not full:
        full = my
    if not full:
        return "N/A", 0.0, "N/A", 0.0
    best = max(full, key=lambda m: float(m.get("ac_p50_kwh", 0.0)))
    worst = min(full, key=lambda m: float(m.get("ac_p50_kwh", 0.0)))
    return (
        _tex_escape(best.get("month", "N/A")),
        float(best.get("ac_p50_kwh", 0.0)),
        _tex_escape(worst.get("month", "N/A")),
        float(worst.get("ac_p50_kwh", 0.0)),
    )


def build_section_guides(data: dict[str, Any]) -> dict[str, str]:
    """Return direct, authoritative 2-3 sentence site summaries for each report section."""
    meta = data.get("meta", {})
    cfg = data.get("config", {})
    summary = data.get("summary", {})
    losses = data.get("losses", {})
    climate = data.get("climate", {})
    planes = data.get("planes_results", [])
    sens = data.get("sensitivity", {})

    svf = float(meta.get("svf", 1.0))
    total_kwp = float(cfg.get("total_rated_kwp", 0.0))

    opt_p50 = sens.get("opt_p50", {})
    opt_tilt = float(opt_p50.get("tilt_deg", 0.0))
    opt_az = float(opt_p50.get("azimuth_deg", 180.0))
    opt_sy = float(opt_p50.get("specific_yield", 0.0))

    shadow_kwh = float(losses.get("shadow_kwh", 0.0))
    ghi = float(summary.get("total_ghi_kwh_m2", 0.0))
    poa = float(summary.get("total_poa_kwh_m2", 0.0))
    poa_gain_pct = 100.0 * (poa / ghi - 1.0) if ghi else 0.0
    kt = float(summary.get("mean_daytime_kt", 0.0))
    sun_hrs = float(summary.get("sunshine_hours", 0.0))

    t_min = float(climate.get("temp_min_c", 0.0))
    t_max = float(climate.get("temp_max_c", 0.0))
    t_mean = float(climate.get("temp_mean_c", 0.0))
    frost_hrs = float(climate.get("frost_hours", 0.0))
    therm_kwh = float(losses.get("thermal_kwh", 0.0))

    kwh_p50 = float(summary.get("kwh_p50", 0.0))
    kwh_p90 = float(summary.get("kwh_p90", 0.0))
    kwh_cvar = float(summary.get("kwh_cvar95", 0.0))
    spread = float(summary.get("bankability_spread_pct", 0.0))
    best_m, best_kwh, worst_m, worst_kwh = _full_month_extremes(data)
    diurnal_note = (
        "The multi-orientation profile broadens midday generation into the afternoon shoulder."
        if len(planes) > 1
        else "The single-orientation array produces a symmetric midday generation bell curve."
    )
    summer_d = float(summary.get("summer_daily_kwh", 0.0))
    winter_d = float(summary.get("winter_daily_kwh", 0.0))
    peak_ac = float(summary.get("peak_ac_kw", 0.0))

    lead_plane = planes[0] if planes else {}
    lead_name = _tex_escape(lead_plane.get("name", "Primary"))
    lead_pct = float(lead_plane.get("pct_of_optimal", 0.0))

    if lead_pct >= 97.0:
        geom_note = "confirms minimal geometric penalty ($\\le 3\\%$) on the primary subarray."
    elif lead_pct >= 90.0:
        geom_note = f"indicates a moderate {100.0 - lead_pct:.1f}\\% geometric penalty relative to the unobstructed optimum."
    else:
        geom_note = f"represents a notable {100.0 - lead_pct:.1f}\\% geometric penalty relative to the unobstructed optimum."

    return {
        "sec_geometry": (
            f"The {total_kwp:.2f}\\,kWp array is distributed across {len(planes)} roof plane(s), "
            f"led by {lead_name} at {lead_pct:.1f}\\% of the site-optimal specific yield. "
            f"Comparing the installed tilt and azimuth against the {opt_tilt:.0f}$^\\circ$ / "
            f"{opt_az:.0f}$^\\circ$ optimum {geom_note}"
        ),
        "sec_horizon": (
            f"DEM terrain profiling yields a Sky View Factor of {svf:.3f}, leaving the solar window "
            f"largely unobstructed across all seasons. Annual terrain shading losses total just "
            f"{shadow_kwh:.1f}\\,kWh, with minor morning and late-afternoon horizon clipping."
        ),
        "sec_resource": (
            f"Tilted Plane-of-Array irradiance ({poa:,.0f}\\,kWh/m$^2$) exceeds horizontal GHI "
            f"({ghi:,.0f}\\,kWh/m$^2$) by {poa_gain_pct:.1f}\\%, confirming strong seasonal tilt alignment. "
            f"The site records {sun_hrs:,.0f}\\,annual sunshine hours with a mean daytime clear-sky index "
            f"($K_c$) of {kt:.3f}."
        ),
        "sec_thermal": (
            f"Ambient temperatures span {t_min:.1f}$^\\circ$C to {t_max:.1f}$^\\circ$C (mean "
            f"{t_mean:.1f}$^\\circ$C, {frost_hrs:.0f}\\,frost hours), driving {therm_kwh:,.0f}\\,kWh "
            f"of thermal derating during peak summer irradiance. The {t_min:.1f}$^\\circ$C minimum "
            f"establishes the cold-morning $V_{{oc}}$ design boundary for string sizing."
        ),
        "sec_orientation": (
            f"Unobstructed site-optimal P50 yield ({opt_sy:,.1f}\\,kWh/kWp) occurs at "
            f"{opt_tilt:.0f}$^\\circ$ tilt and {opt_az:.0f}$^\\circ$ azimuth. "
            f"The {lead_name} plane captures {lead_pct:.1f}\\% of this maximum, while the broad "
            f"high-yield plateau shows low sensitivity to small tilt deviations."
        ),
        "sec_production": (
            f"Net AC generation totals {kwh_p50:,.0f}\\,kWh (P50), peaking in {best_m} "
            f"({best_kwh:,.0f}\\,kWh) and troughing in {worst_m} ({worst_kwh:,.0f}\\,kWh). "
            f"The loss waterfall traces each derating stage from nominal POA energy down to delivered AC output."
        ),
        "sec_diurnal": (
            f"Average daily output ranges from {summer_d:.1f}\\,kWh in summer to {winter_d:.1f}\\,kWh "
            f"in winter, with peak AC power reaching {peak_ac:.2f}\\,kW. {diurnal_note}"
        ),
        "sec_uq": (
            f"Combining Kriging interpolation with inter-annual weather, sensor, model, and degradation "
            f"uncertainties yields a 1-year P50--P90 bankability spread of {spread:.1f}\\% "
            f"(P50 {kwh_p50:,.0f}\\,kWh vs. 1-yr P90 {kwh_p90:,.0f}\\,kWh, CVaR-95\\% {kwh_cvar:,.0f}\\,kWh)."
        ),
    }


def build_loss_commentary(data: dict[str, Any]) -> str:
    """Summarize dominant loss drivers (dynamically ranked) and full-month peak-to-trough ratio."""
    losses = data.get("losses", {})
    nom = float(losses.get("nominal_poa_kwh", 1.0)) or 1.0
    stages = [
        ("system derating", float(losses.get("system_kwh", 0.0))),
        ("inverter conversion", float(losses.get("inverter_eff_kwh", 0.0))),
        ("IAM reflection", float(losses.get("iam_kwh", 0.0))),
        ("thermal derating", float(losses.get("thermal_kwh", 0.0))),
        ("terrain shading", float(losses.get("shadow_kwh", 0.0))),
        ("inverter clipping", float(losses.get("clipping_kwh", 0.0))),
    ]
    stages.sort(key=lambda x: x[1], reverse=True)
    top_parts = [f"{name} ({100.0 * val / nom:.1f}\\%, {val:,.0f}\\,kWh)" for name, val in stages[:3] if val > 0]
    rest_parts = [f"{name} ({100.0 * val / nom:.1f}\\%)" for name, val in stages[3:]]

    best_m, best_kwh, worst_m, worst_kwh = _full_month_extremes(data)
    ratio = best_kwh / worst_kwh if worst_kwh > 0 else 0.0

    return (
        f"The energy balance is led by {', '.join(top_parts)}, while {', '.join(rest_parts)} "
        f"contribute smaller reductions. Across full calendar months, monthly AC output exhibits a "
        f"{ratio:.1f}$\\times$ peak-to-trough ratio between {best_m} ({best_kwh:,.0f}\\,kWh) "
        f"and {worst_m} ({worst_kwh:,.0f}\\,kWh)."
    )


def build_seasonal_dispatch_rows(data: dict[str, Any], tz_offset_h: int = 0) -> str:
    """Build 4 LaTeX table rows (DJF, MAM, JJA, SON) for seasonal dispatch in local time."""
    diurnal = data.get("timeseries", {}).get("seasonal_diurnal_kw", {})
    season_labels = [
        ("DJF", "Winter (DJF)"),
        ("MAM", "Spring (MAM)"),
        ("JJA", "Summer (JJA)"),
        ("SON", "Autumn (SON)"),
    ]
    rows = []
    for key, label in season_labels:
        raw_vals = [float(v) for v in diurnal.get(key, [])]
        if len(raw_vals) == 24 and tz_offset_h != 0:
            shift = tz_offset_h % 24
            vals = raw_vals[-shift:] + raw_vals[:-shift]
        else:
            vals = raw_vals
        if vals:
            peak_kw = max(vals)
            peak_hr = vals.index(peak_kw)
            daily_kwh = sum(vals)
            morn_kwh = sum(vals[6:10])
            mid_kwh = sum(vals[10:14])
            aft_kwh = sum(vals[14:18])
            daylight_hrs = sum(1 for v in vals if v > 0.01)
            peak_hr_str = f"{peak_hr:02d}:00"
        else:
            peak_kw, daily_kwh, morn_kwh, mid_kwh, aft_kwh, daylight_hrs, peak_hr_str = (
                0.0, 0.0, 0.0, 0.0, 0.0, 0, "N/A"
            )
        rows.append(
            f"{label} & {peak_hr_str} & {peak_kw:.2f}\\,kW & {daily_kwh:.1f}\\,kWh & "
            f"{morn_kwh:.1f}\\,kWh & {mid_kwh:.1f}\\,kWh & {aft_kwh:.1f}\\,kWh & {daylight_hrs}\\,h \\\\"
        )
    return "\n".join(rows)


def build_planning_recommendations(data: dict[str, Any]) -> str:
    """Build a concise 3-bullet Planning & Sizing Recommendations card for Page 6."""
    cfg = data.get("config", {})
    cl = data.get("climate", {})
    summary = data.get("summary", {})
    econ = cfg.get("economics", {})

    ilr = float(cfg.get("ilr", 1.0))
    dc_kwp = float(cfg.get("total_rated_kwp", 0.0))
    ac_kw = float(cfg.get("inverter_ac_max_kw", 0.0))
    if ilr < 0.90:
        inv_msg = (
            f"Inverter is oversized (ILR {ilr:.2f}: {dc_kwp:.2f}\\,kWp DC / {ac_kw:.1f}\\,kW AC, 0\\,h clipping). "
            f"Downsizing to a {max(3.0, dc_kwp / 1.15):.1f}\\,kW inverter (ILR $\\approx 1.15$) can reduce CAPEX."
        )
    elif ilr > 1.35:
        inv_msg = (
            f"High DC/AC ratio (ILR {ilr:.2f}) drives {float(summary.get('clipped_hours', 0.0)):.0f}\\,h of clipping; "
            f"verify inverter thermal derating."
        )
    else:
        inv_msg = f"Inverter sizing is well-balanced (ILR {ilr:.2f}) with minimal clipping."

    t_min = float(cl.get("temp_min_c", 0.0))
    voc_coeff = abs(float(cfg.get("voc_temp_coeff_pct_per_c", -0.27)))
    voc_boost = max(0.0, (25.0 - t_min) * voc_coeff)
    voc_msg = (
        f"At $T_{{\\min}}={t_min:.1f}^\\circ$C, module $V_{{oc}}$ rises by $\\approx +{voc_boost:.1f}\\%$ above STC; "
        f"verify max string voltage against inverter $V_{{\\max}}$."
    )

    summer_d = float(summary.get("summer_daily_kwh", 0.0))
    winter_d = float(summary.get("winter_daily_kwh", 0.0))
    disp = data.get("dispatch", {})
    if disp.get("active"):
        sc_pct = float(disp.get("self_consumption_pct", 0.0))
        aut_pct = float(disp.get("autarky_pct", 0.0))
        batt_kwh = float(econ.get("battery_kwh", 0.0))
        cyc = float(disp.get("batt_cycles_per_yr", 0.0))
        if batt_kwh > 0.0:
            stor_msg = (
                f"With a {batt_kwh:.0f}\\,kWh battery ({cyc:.0f}\\,cycles/yr), household autarky reaches "
                f"{aut_pct:.1f}\\% ({sc_pct:.1f}\\% self-consumption), capturing evening peak demand."
            )
        else:
            stor_msg = (
                f"Without storage, direct PV self-consumption is {sc_pct:.1f}\\% ({aut_pct:.1f}\\% autarky); "
                f"adding a 10\\,kWh battery can lift autarky above 80\\%."
            )
    else:
        sc_pct = float(econ.get("self_consumption_pct", 65.0)) if econ.get("enabled") else 65.0
        stor_msg = (
            f"Summer surplus ({summer_d:.1f}\\,kWh/d vs. {winter_d:.1f}\\,kWh/d winter) supports daytime load shifting "
            f"or a {max(5.0, round(summer_d * 0.4, 0)):.0f}\\,kWh battery to lift self-consumption above {sc_pct:.0f}\\%."
        )

    return (
        f"\\textbf{{Planning \\& Sizing Recommendations:}}\n"
        f"\\begin{{itemize}}\\setlength{{\\itemsep}}{{1pt}}\\setlength{{\\parskip}}{{0pt}}\\setlength{{\\parsep}}{{0pt}}\n"
        f"  \\item \\textbf{{Inverter Sizing:}} {inv_msg}\n"
        f"  \\item \\textbf{{Cold-Weather Stringing:}} {voc_msg}\n"
        f"  \\item \\textbf{{Dispatch \\& Storage:}} {stor_msg}\n"
        f"\\end{{itemize}}"
    )


def build_seasonal_commentary(data: dict[str, Any]) -> str:
    """Summarize seasonal dispatch and self-consumption fit for Page 6."""
    summary = data.get("summary", {})
    cfg = data.get("config", {})
    econ = cfg.get("economics", {})
    summer_d = float(summary.get("summer_daily_kwh", 0.0))
    winter_d = float(summary.get("winter_daily_kwh", 0.0))
    peak_ac = float(summary.get("peak_ac_kw", 0.0))
    sc_pct = float(econ.get("self_consumption_pct", 0.0))

    disp = data.get("dispatch", {})
    if disp.get("active"):
        sc_actual = float(disp.get("self_consumption_pct", 0.0))
        aut_actual = float(disp.get("autarky_pct", 0.0))
        imp_kwh = float(disp.get("annual_grid_import_kwh", 0.0))
        exp_kwh = float(disp.get("annual_grid_export_kwh", 0.0))
        return (
            f"Seasonal generation shifts from {winter_d:.1f}\\,kWh/day in winter to {summer_d:.1f}\\,kWh/day "
            f"in summer, with midday AC peaks reaching {peak_ac:.2f}\\,kW. "
            f"Hourly dispatch achieves {sc_actual:.1f}\\% self-consumption and {aut_actual:.1f}\\% autarky "
            f"({imp_kwh:,.0f}\\,kWh/yr grid import, {exp_kwh:,.0f}\\,kWh/yr export)."
        )

    sc_note = (
        f"With {sc_pct:.0f}\\% modeled self-consumption, "
        if econ.get("enabled")
        else ""
    )
    return (
        f"Seasonal generation shifts from {winter_d:.1f}\\,kWh/day in winter to {summer_d:.1f}\\,kWh/day "
        f"in summer, with midday AC peaks reaching {peak_ac:.2f}\\,kW. "
        f"{sc_note}daytime load shifting or battery buffering can capture surplus JJA/MAM midday "
        f"production while minimizing grid export."
    )


def build_bankability_commentary(data: dict[str, Any]) -> str:
    """Summarize P50/P90 spread, UQ attribution, and 25-year financial/carbon return for Page 7."""
    summary = data.get("summary", {})
    dc = data.get("data_confidence", {})
    econ = data.get("economics", {})

    spread = float(summary.get("bankability_spread_pct", 0.0))
    solar_pct = float(dc.get("solar_sensor_backed_pct", 0.0))
    temp_pct = float(dc.get("temp_sensor_backed_pct", 0.0))
    life_mwh = float(summary.get("lifetime_mwh_p50", 0.0))
    life_co2 = float(summary.get("lifetime_co2_tonnes", 0.0))

    fin_note = ""
    if econ.get("enabled"):
        net_p90 = float(econ.get("net_25yr_savings_p90_eur", 0.0))
        pb_p90 = float(econ.get("payback_years_p90", 0.0))
        fin_note = (
            f" Under conservative P90 assumptions, the project achieves a {pb_p90:.1f}-year simple "
            f"payback and \\texteuro{{}}{net_p90:,.0f} in net 25-year savings."
        )

    mcp_mode = str(data.get("site_meta", {}).get("mcp", {}).get("mode", ""))
    if solar_pct >= 50.0 and mcp_mode != "era5_only":
        cov_str = (
            f"Dense ground-station coverage ({solar_pct:.1f}\\% solar, {temp_pct:.0f}\\% temperature "
            f"sensor-backed)"
        )
    else:
        cov_str = (
            f"Reanalysis-backed resource modeling ({solar_pct:.1f}\\% solar, {temp_pct:.0f}\\% temperature "
            f"local ground-station backed)"
        )

    return (
        f"{cov_str} constrains the P50--P90 spread to {spread:.2f}\\%, with solar "
        f"irradiance variance dominating thermal uncertainty. Over 25\\,years, the array delivers "
        f"{life_mwh:,.1f}\\,MWh (P50) and offsets {life_co2:,.1f}\\,tonnes of CO$_2$.{fin_note}"
    )
