#!/usr/bin/env python3
"""End-to-end test for scripts/build_export_report.py (.xlsx + .pdf generation)."""

from __future__ import annotations

import datetime as dt
import math
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def write_synthetic_csv(csv_path: Path) -> None:
    lines = [
        "# dataset_id=unified_site, dataset_name=Unified Site Export",
        "# query_lat_deg=46.0400, query_lon_deg=12.5300, query_elev_m=150.0000, svf=0.9800",
        "# include_solar=1, include_temp=1, include_wind=1, include_pressure=1, include_humidity=1, include_precip=1, include_clouds=1, use_ground_sensors=1",
        "# timezone=Europe/Rome, step_sec=3600, start_date=2026-12-28, end_date=2026-12-29, generated_utc=2026-12-29T23:00:00Z",
        "# solar_kernel=Matern32, solar_range_km=45.0, solar_time_range_hours=6.0, solar_nugget=0.01, solar_sill=0.08",
        "# temp_kernel=Matern32, temp_range_km=60.0, temp_time_range_hours=8.0, temp_nugget=0.20, temp_sill=2.00",
        "# wind_kernel=Matern32, wind_range_km=100.0, wind_time_range_hours=4.0, wind_nugget=0.08, wind_sill=0.50",
        "# pressure_kernel=Matern32, pressure_range_km=650.0, pressure_time_range_hours=12.0, pressure_nugget=0.25, pressure_sill=80.0",
        "# humidity_kernel=Matern32, humidity_range_km=180.0, humidity_time_range_hours=8.0, humidity_nugget=0.60, humidity_sill=12.0",
        "# precip_kernel=Exponential, precip_range_km=35.0, precip_time_range_hours=1.0, precip_nugget=0.15, precip_sill=1.00",
        (
            "timestamp_utc,timestamp_sec,"
            "solar_poa_wm2,solar_poa_std_wm2,solar_poa_ci95_low,solar_poa_ci95_high,solar_poa_baseline_wm2,"
            "ghi_wm2,ghi_baseline_wm2,dni_wm2,dhi_wm2,clearness_kt,kt_std,solar_elev_deg,solar_az_deg,beam_vis,albedo,solar_n_stations,solar_nearest_km,"
            "temp_c,temp_std_c,temp_ci95_low,temp_ci95_high,temp_baseline_c,temp_n_stations,temp_nearest_km,"
            "wind_ms,wind_std_ms,wind_ci95_low,wind_ci95_high,wind_baseline_ms,wind_n_stations,wind_nearest_km,"
            "pressure_mslp_hpa,pressure_station_hpa,pressure_std_hpa,pressure_ci95_low,pressure_ci95_high,pressure_baseline_hpa,pressure_n_stations,pressure_nearest_km,"
            "rh_pct,rh_std_pct,rh_ci95_low,rh_ci95_high,dew_point_c,vpd_hpa,humidity_baseline_rh,humidity_n_stations,humidity_nearest_km,"
            "precip_mmh,precip_std_mmh,precip_ci95_low,precip_ci95_high,precip_pop,precip_baseline_mmh,precip_n_stations,precip_nearest_km,"
            "cloud_total_pct,cloud_low_pct,cloud_mid_pct,cloud_high_pct"
        ),
    ]
    t0 = 1766880000
    for h in range(48):
        ts = t0 + h * 3600
        t_iso = dt.datetime.fromtimestamp(ts, tz=dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        ang = 2.0 * math.pi * ((h % 24) - 6) / 24.0
        ghi = max(0.0, 500.0 * math.sin(ang))
        temp = 6.0 + 4.5 * math.sin(ang)
        wind = 3.5 + 1.2 * math.cos(ang)
        mslp = 1016.0 + 1.5 * math.sin(h / 12.0)
        rh = 75.0 - 15.0 * math.sin(ang)
        pr = 0.8 if (14 <= h <= 18) else 0.0
        cld = 35.0 if pr > 0 else 15.0
        lines.append(
            f"{t_iso},{ts},"
            f"{ghi:.2f},25.0,{max(0.0, ghi-50):.2f},{ghi+50:.2f},{ghi*1.05:.2f},"
            f"{ghi:.2f},{ghi*1.05:.2f},{ghi*0.7:.2f},{ghi*0.3:.2f},0.72,0.05,25.0,180.0,1.0,0.2,8,12.5,"
            f"{temp:.2f},0.7,{temp-1.4:.2f},{temp+1.4:.2f},{temp-0.3:.2f},14,8.2,"
            f"{wind:.2f},0.5,{max(0.0, wind-1.0):.2f},{wind+1.0:.2f},{wind*0.95:.2f},10,11.0,"
            f"{mslp:.2f},{mslp-18:.2f},0.4,{mslp-0.8:.2f},{mslp+0.8:.2f},1014.5,12,15.0,"
            f"{rh:.2f},4.0,{max(0.0, rh-8):.2f},{min(100.0, rh+8):.2f},{temp-4:.2f},3.2,{rh-2:.2f},11,9.0,"
            f"{pr:.2f},0.2,0.0,{pr*2:.2f},{0.7 if pr>0 else 0.05:.2f},0.1,9,10.5,"
            f"{cld:.1f},{cld*0.5:.1f},{cld*0.3:.1f},{cld*0.2:.1f}"
        )
    csv_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="earth_export_test_") as tmp:
        tmp_dir = Path(tmp)
        csv_path = tmp_dir / "site_test.csv"
        xlsx_path = tmp_dir / "site_test.xlsx"
        pdf_path = tmp_dir / "site_test_report.pdf"
        write_synthetic_csv(csv_path)

        res = subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts" / "build_export_report.py"),
                str(csv_path),
                "--xlsx",
                str(xlsx_path),
                "--pdf",
                str(pdf_path),
                "--tz",
                "Europe/Rome",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode != 0:
            print(res.stdout)
            print(res.stderr, file=sys.stderr)
            return 1

        assert xlsx_path.exists() and xlsx_path.stat().st_size > 4000, "XLSX missing or too small"
        with zipfile.ZipFile(xlsx_path, "r") as zf:
            wb_xml = zf.read("xl/workbook.xml").decode("utf-8")
            assert "Summary &amp; Reproducibility" in wb_xml or "Summary" in wb_xml
            assert "Time Series" in wb_xml
            assert "Daily Summary" in wb_xml

        assert pdf_path.exists() and pdf_path.stat().st_size > 20000, "PDF missing or too small"
        head = pdf_path.read_bytes()[:5]
        assert head == b"%PDF-", f"Unexpected PDF header: {head!r}"

    # Regression: x-axis tick labels must never repeat (e.g. "12-29 12-29 12-29")
    sys.path.insert(0, str(ROOT / "scripts"))
    import matplotlib.pyplot as plt  # noqa: E402
    from build_export_report import (  # noqa: E402
        VARIABLE_SPECS,
        compute_provenance,
        configure_time_axis,
        fmt_num,
        parse_unified_csv,
    )

    t_start = dt.datetime(2026, 12, 28, 0, 0, tzinfo=dt.timezone.utc)
    for hours in (24, 48, 14 * 24, 90 * 24, 730 * 24):
        times = [t_start + dt.timedelta(hours=h) for h in range(hours)]
        fig, ax = plt.subplots()
        ax.plot(times, list(range(hours)))
        configure_time_axis(ax, times)
        fig.canvas.draw()
        labels = [t.get_text() for t in ax.get_xticklabels() if t.get_text()]
        plt.close(fig)
        assert len(labels) >= 2, f"Too few ticks for {hours}h: {labels}"
        assert len(labels) == len(set(labels)), f"Duplicate x-ticks for {hours}h: {labels}"

    # Regression: NaN formatting and 0-sensor / NWP provenance
    assert fmt_num(float("nan")) == "-"
    assert fmt_num(12.345) == "12.35"
    zero_rows = [{"temp_n_stations": 0, "temp_nearest_km": -1.0, "cloud_total_pct": float("nan")}]
    temp_sp = next(s for s in VARIABLE_SPECS if s["key"] == "temp")
    cloud_sp = next(s for s in VARIABLE_SPECS if s["key"] == "clouds")
    assert compute_provenance(zero_rows, temp_sp) == ("0", "-", "Climatology only")
    assert compute_provenance(zero_rows, cloud_sp) == ("-", "-", "No data")

    # Regression: single-variable CSV with 0 stations and NaNs must succeed cleanly
    with tempfile.TemporaryDirectory(prefix="earth_export_zerosens_") as tmp2:
        t2 = Path(tmp2)
        c2 = t2 / "zero.csv"
        x2 = t2 / "zero.xlsx"
        p2 = t2 / "zero.pdf"
        c2.write_text(
            "# query_lat_deg=46.0, query_lon_deg=12.5, query_elev_m=150.0, svf=1.0\n"
            "# use_ground_sensors=0, step_sec=3600, start_date=2026-12-28, end_date=2026-12-28\n"
            "timestamp_utc,timestamp_sec,temp_c,temp_std_c,temp_ci95_low,temp_ci95_high,temp_baseline_c,temp_n_stations,temp_nearest_km\n"
            "2026-12-28T00:00:00Z,1766880000,5.0,0.0,5.0,5.0,5.0,0,-1.0\n"
            "2026-12-28T06:00:00Z,1766901600,nan,0.0,nan,nan,5.0,0,-1.0\n",
            encoding="utf-8",
        )
        res2 = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "build_export_report.py"), str(c2), "--xlsx", str(x2), "--pdf", str(p2)],
            capture_output=True, text=True, check=False,
        )
        assert res2.returncode == 0, f"Zero-sensor report failed: {res2.stderr}"
        assert x2.exists() and p2.exists()

    print("[PASS] Export report pipeline (.xlsx 3-sheet workbook + vector PDF report + unique ticks + provenance)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
