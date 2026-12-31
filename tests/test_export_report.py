#!/usr/bin/env python3
"""End-to-end test for scripts/build_export_report.py (.xlsx + .pdf generation)."""

from __future__ import annotations

import datetime as dt
import math
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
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
        "# solar_loocv_n=120, solar_loocv_rmse=0.18, solar_loocv_mae=0.12, solar_loocv_bias=-0.01, solar_loocv_ci95_cov=0.942, solar_loocv_unit=kt",
        "# temp_loocv_n=140, temp_loocv_rmse=1.15, temp_loocv_mae=0.84, temp_loocv_bias=0.05, temp_loocv_ci95_cov=0.950, temp_loocv_unit=C",
        "# wind_loocv_n=110, wind_loocv_rmse=0.92, wind_loocv_mae=0.68, wind_loocv_bias=-0.03, wind_loocv_ci95_cov=0.936, wind_loocv_unit=m/s",
        "# pressure_loocv_n=95, pressure_loocv_rmse=0.75, pressure_loocv_mae=0.52, pressure_loocv_bias=0.02, pressure_loocv_ci95_cov=0.958, pressure_loocv_unit=hPa",
        "# humidity_loocv_n=130, humidity_loocv_rmse=5.40, humidity_loocv_mae=4.10, humidity_loocv_bias=-0.25, humidity_loocv_ci95_cov=0.946, humidity_loocv_unit=%",
        "# precip_loocv_n=85, precip_loocv_rmse=0.45, precip_loocv_mae=0.22, precip_loocv_bias=0.01, precip_loocv_ci95_cov=0.929, precip_loocv_unit=mm/h",
        "# precip_occ_loocv_n=85, precip_occ_loocv_rmse=0.28, precip_occ_loocv_mae=0.19, precip_occ_loocv_bias=-0.02, precip_occ_loocv_ci95_cov=0.941, precip_occ_loocv_unit=prob",
        "# audit_stations_total=3, audit_qc_rejected_total=2",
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


def write_synthetic_audit_csv(audit_path: Path) -> None:
    lines = [
        "record_type,variable,station_id,timestamp_utc,lat_deg,lon_deg,elev_m,distance_km,quality_tier,raw_count,kept_count,qc_rejected_count,residual_value,reason",
        "station,temp,STN001,,46.0500,12.5400,155.0,1.35,A,48,47,1,,",
        "station,solar,STN002,,46.0800,12.5000,180.0,5.02,B,48,47,1,,",
        "station,wind,STN003,,46.1200,12.6000,210.0,10.40,A,48,48,0,,",
        "qc_rejection,temp,STN001,2026-12-28T12:00:00Z,46.0500,12.5400,155.0,,,,,,14.8,spatial_mad_outlier",
        "qc_rejection,solar,STN002,2026-12-28T13:00:00Z,46.0800,12.5000,180.0,,,,,,-0.62,spatial_mad_outlier",
    ]
    audit_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_calibrated_audit_csv(audit_path: Path) -> None:
    lines = [
        "record_type,variable,station_id,timestamp_utc,lat_deg,lon_deg,elev_m,distance_km,quality_tier,raw_count,kept_count,qc_rejected_count,residual_value,reason,learned_bias,empirical_noise_std,effective_weight,bias_sample_count",
        "station,temp,STN001,,46.0500,12.5400,155.0,1.35,2,48,47,1,,,1.2500,0.4800,1.0000,47",
        "station,solar,STN002,,46.0800,12.5000,180.0,5.02,0,48,47,1,,,-0.0450,0.1100,0.4200,47",
        "station,wind,STN003,,46.1200,12.6000,210.0,10.40,2,48,48,0,,,0.0000,0.1800,1.0000,48",
        "qc_rejection,temp,STN001,2026-12-28T12:00:00Z,46.0500,12.5400,155.0,,,,,,14.8,spatial_mad_outlier,,,,",
        "qc_rejection,solar,STN002,2026-12-28T13:00:00Z,46.0800,12.5000,180.0,,,,,,-0.62,spatial_mad_outlier,,,,",
    ]
    audit_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def xlsx_shared_strings_and_sheets(xlsx_path: Path) -> tuple[list[str], dict[str, str]]:
    with zipfile.ZipFile(xlsx_path, "r") as zf:
        wb_xml = zf.read("xl/workbook.xml").decode("utf-8")
        shared: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root:
                shared.append("".join(t.text or "" for t in si.iter() if t.tag.endswith("}t")))
        sheets = {
            name: zf.read(name).decode("utf-8")
            for name in zf.namelist()
            if name.startswith("xl/worksheets/sheet") and name.endswith(".xml")
        }
        sheets["xl/workbook.xml"] = wb_xml
        return shared, sheets


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="earth_export_test_") as tmp:
        tmp_dir = Path(tmp)
        csv_path = tmp_dir / "site_test.csv"
        audit_path = tmp_dir / "site_test_audit.csv"
        xlsx_path = tmp_dir / "site_test.xlsx"
        pdf_path = tmp_dir / "site_test_report.pdf"
        write_synthetic_csv(csv_path)
        write_synthetic_audit_csv(audit_path)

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
        shared, sheets = xlsx_shared_strings_and_sheets(xlsx_path)
        wb_xml = sheets["xl/workbook.xml"]
        assert "Summary &amp; Reproducibility" in wb_xml or "Summary" in wb_xml
        assert "Time Series" in wb_xml
        assert "Daily Summary" in wb_xml
        assert "Station Provenance" in wb_xml, "Missing Station Provenance sheet"
        assert "QC Rejections" in wb_xml, "Missing QC Rejections sheet"
        shared_blob = "\n".join(shared)
        for expected in ("LOOCV N", "LOOCV RMSE", "LOOCV 95% CI Cov (%)", "Precipitation Occurrence (LOOCV)", "STN001", "spatial_mad_outlier", "3 station-var records, 2 QC-rejected obs"):
            assert expected in shared_blob, f"Missing {expected!r} in XLSX shared strings"

        assert pdf_path.exists() and pdf_path.stat().st_size > 20000, "PDF missing or too small"
        head = pdf_path.read_bytes()[:5]
        assert head == b"%PDF-", f"Unexpected PDF header: {head!r}"

        # Verify Page 1 stays strictly 1 page (total 3 pages for 7 variables: 1 cover + 2 figure pages)
        info = subprocess.run(["pdfinfo", str(pdf_path)], capture_output=True, text=True, check=True)
        m_pages = re.search(r"Pages:\s+(\d+)", info.stdout)
        assert m_pages and int(m_pages.group(1)) == 3, f"Expected 3 pages (no Page 1 overflow), got:\n{info.stdout}"

        p1_txt = subprocess.run(["pdftotext", "-f", "1", "-l", "1", str(pdf_path), "-"], capture_output=True, text=True, check=True).stdout
        for expected in ("LOOCV Validation", "Precip Occur.", "94.2%", "Audit Trail", "3 station-var records, 2 QC-rejected obs"):
            assert expected in p1_txt, f"Expected {expected!r} on Page 1, got:\n{p1_txt}"

        # Also verify explicit --audit-csv override with new 18-column calibrated audit CSV
        cal_audit = tmp_dir / "calibrated_audit.csv"
        write_calibrated_audit_csv(cal_audit)
        audit_path.unlink()
        xlsx_override = tmp_dir / "site_override.xlsx"
        pdf_override = tmp_dir / "site_override_report.pdf"
        res_ov = subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts" / "build_export_report.py"),
                str(csv_path),
                "--audit-csv",
                str(cal_audit),
                "--xlsx",
                str(xlsx_override),
                "--pdf",
                str(pdf_override),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert res_ov.returncode == 0, f"--audit-csv override failed: {res_ov.stderr}"
        ov_shared, ov_sheets = xlsx_shared_strings_and_sheets(xlsx_override)
        assert "Station Provenance" in ov_sheets["xl/workbook.xml"]
        assert "QC Rejections" in ov_sheets["xl/workbook.xml"]
        ov_blob = "\n".join(ov_shared)
        for col_hdr in ("Learned Bias", "Empirical Noise Std", "Effective Weight", "Calib. Samples", "3 station-var records, 2 QC-rejected obs, 2 bias calibrated"):
            assert col_hdr in ov_blob, f"Missing {col_hdr!r} in calibrated XLSX"
        info_ov = subprocess.run(["pdfinfo", str(pdf_override)], capture_output=True, text=True, check=True)
        m_ov_pages = re.search(r"Pages:\s+(\d+)", info_ov.stdout)
        assert m_ov_pages and int(m_ov_pages.group(1)) == 3, f"Calibrated PDF overflowed Page 1:\n{info_ov.stdout}"
        p1_ov = subprocess.run(["pdftotext", "-f", "1", "-l", "1", str(pdf_override), "-"], capture_output=True, text=True, check=True).stdout
        assert "3 station-var records, 2 QC-rejected obs, 2 bias calibrated" in p1_ov or "2 bias calibrated" in p1_ov, f"Missing bias-calibrated summary on Page 1:\n{p1_ov}"

    # Regression: x-axis tick labels must never repeat (e.g. "12-29 12-29 12-29")
    sys.path.insert(0, str(ROOT / "scripts"))
    import matplotlib.pyplot as plt  # noqa: E402
    from build_export_report import (  # noqa: E402
        VARIABLE_SPECS,
        compute_provenance,
        configure_time_axis,
        fmt_num,
        parse_l1_rho_metrics,
        parse_loocv_metrics,
        parse_unified_csv,
    )

    l1_parsed = parse_l1_rho_metrics({"temp_l1_rho": "0.62", "wind_l1_rho": "0.45", "solar_cloud_rho": "0.88"})
    assert abs(l1_parsed["temp"] - 0.62) < 1e-6 and abs(l1_parsed["wind"] - 0.45) < 1e-6 and abs(l1_parsed["solar_cloud_rho"] - 0.88) < 1e-6

    loocv_parsed = parse_loocv_metrics(
        {
            "solar_loocv_n": "100",
            "solar_loocv_rmse": "0.15",
            "solar_loocv_mae": "0.10",
            "solar_loocv_bias": "0.01",
            "solar_loocv_ci95_cov": "0.95",
            "solar_loocv_unit": "kt",
            "precip_occ_loocv_n": "50",
            "precip_occ_loocv_rmse": "0.25",
            "precip_occ_loocv_mae": "0.18",
            "precip_occ_loocv_bias": "-0.01",
            "precip_occ_loocv_ci95_cov": "94.0",
            "precip_occ_loocv_unit": "prob",
        }
    )
    assert loocv_parsed["solar"]["n"] == 100
    assert abs(loocv_parsed["solar"]["ci95_cov"] - 95.0) < 1e-6
    assert abs(loocv_parsed["precip_occ"]["ci95_cov"] - 94.0) < 1e-6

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

    # Regression: Diurnal profile pairs Median+IQR for temp and Mean+SE for precip
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from unittest.mock import patch
    from build_export_report import plot_variable_figure

    precip_sp = next(s for s in VARIABLE_SPECS if s["key"] == "precip")
    diurnal_times = [dt.datetime(2026, 12, d, h, 0, tzinfo=dt.timezone.utc) for d in range(1, 5) for h in range(24)]
    diurnal_rows = []
    for t_dt in diurnal_times:
        is_storm = (t_dt.day == 4)
        diurnal_rows.append({
            "temp_c": 5.0 + (2.0 if t_dt.hour == 12 else 0.0),
            "temp_ci95_low": 4.0,
            "temp_ci95_high": 6.0,
            "temp_baseline_c": 5.0,
            "precip_mmh": 4.0 if is_storm else 0.0,
            "precip_ci95_low": 0.0,
            "precip_ci95_high": 5.0 if is_storm else 0.1,
            "precip_baseline_mmh": 0.1,
        })
    captured_legends: dict[str, list[str]] = {}
    orig_legend = plt.Axes.legend
    def spy_legend(ax, *args, **kwargs):
        _, labels = ax.get_legend_handles_labels()
        captured_legends[ax.get_title() or "diurnal"] = labels
        return orig_legend(ax, *args, **kwargs)

    with tempfile.TemporaryDirectory(prefix="earth_diurnal_test_") as tmp_d:
        with patch.object(plt.Axes, "legend", spy_legend):
            plot_variable_figure(temp_sp, diurnal_times, diurnal_rows, Path(tmp_d) / "t.pdf", "UTC")
            assert "Median" in captured_legends.get("diurnal", []), captured_legends
            assert "IQR (P25\u2013P75)" in captured_legends.get("diurnal", []), captured_legends
            plot_variable_figure(precip_sp, diurnal_times, diurnal_rows, Path(tmp_d) / "p.pdf", "UTC")
            assert "Mean" in captured_legends.get("diurnal", []), captured_legends
            assert "Mean \u00b1 SE" in captured_legends.get("diurnal", []), captured_legends

    print("[PASS] Export report pipeline (.xlsx 3-sheet workbook + vector PDF report + unique ticks + provenance)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
