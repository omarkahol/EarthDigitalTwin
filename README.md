# Earth Digital Twin: Planetary Kriging, Virtual Weather Stations & Solar Planning

*A native C++20 spatio-temporal inference engine fusing physical climate models with 100k+ global sensors for uncertainty-aware environmental modeling and PV/battery sizing.*

> **[Project Page & Interactive Solar Report Viewer →](https://omarkahol.github.io/projects/earth-digital-twin/)**

| Global Sensor Feeds | LOOCV 95% CI Coverage | Physics Baseline | Core Stack |
| :--- | :--- | :--- | :--- |
| **100k+ (40+ Networks)** | **95.0%** | **1 km · 10 m DEM** | **C++20 · Metal · SDL3** |

---

## Digital Twins & Why Kriging

Building a reliable digital twin of a physical system requires combining two imperfect sources of truth: **first-principles physical models** (which capture large-scale structure and conservation laws, but carry local bias) and **real-world sensors** (which are accurate locally, but sparse and noisy).

**Kriging** (Gaussian Process regression) is one of the simplest yet most effective tools for bridging them as a **spatio-temporal interpolator**:

- **Physics-informed prior:** It decomposes any field into a deterministic physical trend (elevation lapse rates, climatology, radiative transfer) plus a spatially and temporally correlated residual.
- **Exact closed-form uncertainty:** Unlike black-box neural interpolators, Kriging returns both the best linear unbiased estimate and a calibrated **posterior variance** at every unsampled point, naturally widening where sensors are sparse.
- **Principled data fusion:** Multi-fidelity Co-Kriging lets dense, noisy citizen/IoT stations and sparse, high-precision meteorological networks inform the same latent field without ad-hoc blending.

---

## Earth as a Testbed: A Virtual Weather Station Anywhere

The Earth's surface is the ideal testbed for spatio-temporal Kriging. We have high-resolution physical climate baselines (1 km CHELSA v2.1 temperature, 10 m AWS Terrarium DEM horizon/sky-view-factor, wind-shear profiles, Ineichen-Perez clear-sky solar radiation, and PVGIS-ERA5 reanalysis) alongside **100,000+ live and historical ground sensors** across 40+ global networks (NMHS, METAR, SYNOP, GHCNh, MADIS, ocean buoys, and citizen IoT).

By detrending observations against the physical baseline, filtering outliers via **CrowdQC** and elevation-aware deduplication, and running Bayesian Universal Kriging on the sphere $S^2$, the engine synthesizes a **Virtual Weather Station (VWS)** at any coordinate on Earth with calibrated 95% confidence intervals.

| VWS Site Report — Page 1 (Sensor Audit & LOOCV) | VWS Site Report — Page 2 (Reconstructed Time Series) |
| :---: | :---: |
| [![VWS Site Report Page 1](https://omarkahol.github.io/images/projects/earth/vws_report-1.png)](https://omarkahol.github.io/images/projects/earth/vws_site_report.pdf) | [![VWS Site Report Page 2](https://omarkahol.github.io/images/projects/earth/vws_report-2.png)](https://omarkahol.github.io/images/projects/earth/vws_site_report.pdf) |
| *144-station sensor audit, Kriging variogram parameters, and 95.0% LOOCV CI calibration ([PDF](https://omarkahol.github.io/images/projects/earth/vws_site_report.pdf)).* | *30-min reconstructed solar, temperature, wind, and pressure series with 95% credible bands.* |

---

## Native 3D Globe & Live Kriging Interface

![Native C++20 Earth 3D Metal globe showing European temperature sensors and live LOOCV Kriging hyperparameters](https://omarkahol.github.io/images/projects/earth/earth_app_screenshot.png)

*Native C++20 / Metal / SDL3 3D globe rendering thousands of live European ground stations, the interpolated temperature field, and LOOCV-fitted Matérn-3/2 Kriging hyperparameters.*

---

## Mathematical Grounding

On the spherical Earth manifold $S^2$, the environmental field $Z(\mathbf{x}, t)$ at coordinate $\mathbf{x} = (\phi, \lambda, z)$ and time $t$ is modeled as a physical baseline trend $m(\mathbf{x}, t)$ plus a zero-mean Gaussian Process residual:

$$Z(\mathbf{x}, t) = m(\mathbf{x}, t) + \eta(\mathbf{x}, t), \qquad \eta \sim \mathcal{GP}\left(0,\, k_{\text{space}}(d_{S^2}(\mathbf{x}, \mathbf{x}')) \cdot k_{\text{time}}(|t - t'|) + \sigma_{\text{nugget}}^2 \delta\right)$$

Using geodesic distance $d_{S^2}$ with Matérn-3/2 or exponential kernels, conditioning on $N$ quality-controlled sensor residuals $\mathbf{r} = \mathbf{y} - m(\mathbf{X})$ yields the closed-form Virtual Weather Station posterior mean and variance at any target $(\mathbf{x}_*, t_*)$:

$$\hat{Z}(\mathbf{x}_*, t_*) = m(\mathbf{x}_*, t_*) + \mathbf{k}_*^\top (\mathbf{K} + \boldsymbol{\Sigma}_e)^{-1} \mathbf{r}, \qquad \sigma^2(\mathbf{x}_*, t_*) = k_{**} - \mathbf{k}_*^\top (\mathbf{K} + \boldsymbol{\Sigma}_e)^{-1} \mathbf{k}_*$$

When multiple sensor tiers or reanalysis products are combined, a 3-level autoregressive **Multi-Fidelity Co-Kriging** hierarchy propagates cross-fidelity correlations directly into $\sigma^2(\mathbf{x}_*, t_*)$.

---

## Major Use Case: Solar Panel & Battery Sizing Planner

A Virtual Weather Station with calibrated uncertainty becomes immediately actionable when coupled to **solar cell physics** and an **economics & battery dispatch module**.

For any site on Earth, the planner combines:
1. **Site-Specific Solar & Thermal Physics:** 10 m DEM horizon shading (Dozier-Frew), Perez 1990 tilted irradiance transposition, Martin-Ruiz incidence angle modifiers (IAM), and Faiman NOCT cell-temperature derating.
2. **20-Year Monte Carlo Bankability:** Jointly propagates Kriging interpolation error, inter-annual weather variability (IAV), sensor uncertainty, and panel degradation to produce bankable **P50 / P90** yield distributions.
3. **PV + Battery (BESS) Economics:** Simulates hourly household load, self-consumption, grid export, and battery cycling to answer the two questions that matter most to homeowners and project developers: **where to position and tilt the array**, and **how much PV and battery capacity is economically worth adding** given local tariffs and CAPEX.

### Example Output: 10 kWp PV + 10 kWh BESS Pre-Feasibility Report

For a site in Northern Italy ($46.044^\circ\text{N}, 12.531^\circ\text{E}$), the engine generates a 9-page automated pre-feasibility report evaluating a 10 kWp array with a 6 kW inverter and 10 kWh battery — achieving **88.6% household autarky**, **8.9-year simple payback**, and **9.8% IRR** ([Full 9-Page PDF Report](https://omarkahol.github.io/images/projects/earth/solar_analysis_report.pdf) · [Interactive Viewer](https://omarkahol.github.io/projects/earth-digital-twin/)).

[![Solar PV + BESS Pre-Feasibility Report Page 1](https://omarkahol.github.io/images/projects/earth/solar_report-1.png)](https://omarkahol.github.io/images/projects/earth/solar_analysis_report.pdf)

---

## Repository Architecture

- **`libearth_core.a`** (`include/`, `src/`): Headless C++20 core (zero GUI dependencies, links only `libcurl`, `zlib`, `glm`):
  - **Networking & I/O**: Unified `http_utils` runtime, PID-safe atomic `DataCache`, hardened MVT/PMTiles/COG/NetCDF-3/JSON parsers, `ProcessRunner` (`posix_spawn`).
  - **Global Observation Ingestion**: 40+ zero-auth NMHS, METAR, SYNOP, GHCNh, MADIS, ocean buoy, and citizen IoT networks with elevation-aware deduplication, `QualityTier` priority, and CrowdQC.
  - **Spatial Inference & Physics Baselines**: Bayesian Universal Kriging on $S^2$ with elevation lapse-rate priors, DEM terrain covariates, geostrophic/Lagrangian advection steering, 3-level Multi-Fidelity Co-Kriging, CHELSA v2.1 temperature, 10 m→100 m wind shear, 3-layer cloud transmittance, and Ineichen-Perez + Dozier-Frew 10 m DEM horizon/SVF solar modeling.
  - **Energy & VWS (`earth::vws`, `earth::energy`)**: Headless Virtual Weather Station, PVGIS-ERA5 (Copernicus C3S) reanalysis MCP, Perez 1990 + Martin-Ruiz IAM + Faiman NOCT PV simulation, wind turbine power curves with air-density correction, and joint PV + Wind + BESS + grid-cap dispatch.
- **`earth-cli`** (`src/cli_main.cpp`): Headless CLI for VWS time series, site environmental exports (`CSV`/`XLSX`/`PDF`), hybrid PV+Wind+BESS sizing, CSV portfolio batching, and dependency checks.
- **`earth`** (`src/main.cpp`): Interactive 3D Metal/SDL3/ImGui globe viewer with live local refinement, point inspector, and Solar PV + BESS planner.
- **`scripts/`**: Vector matplotlib + LaTeX (`pdflatex`) pre-feasibility report & plot generators.

## Dependencies

- **Core / CLI**: C++20 compiler, `libcurl`, `zlib`, `glm` (`pkg-config`, or `cmake`)
- **Desktop GUI**: `sdl3`, `freetype2`
- **Reports (optional)**: Python 3.11+, `matplotlib`, `numpy`, `openpyxl`, `pdflatex`

## Build & Test

```bash
# Build release desktop GUI (earth) and headless CLI (earth-cli)
make release

# Build headless CLI only
make cli

# Build macOS .app bundle
make app

# Run offline core unit tests (or with ASan/UBSan / ThreadSanitizer)
make test-unit
make MODE=san test-unit
make MODE=tsan test-unit

# Cross-platform CMake build (Linux / macOS)
cmake -B build/cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/cmake -j
ctest --test-dir build/cmake --output-on-failure
```

## Headless CLI (`earth-cli`)

```bash
# Virtual Weather Station time series (CSV or JSON)
./output/release/earth-cli vws --lat 46.04 --lon 12.53 --offline-synthetic --format csv -o vws.csv

# Site environmental export (CSV, XLSX, audit CSV, and PDF report)
./output/release/earth-cli export --lat 46.04 --lon 12.53 --start 2026-12-28 --end 2026-12-30 \
  --vars solar,temp,wind,pressure,humidity,precip,clouds --csv --xlsx --pdf --out-dir exports/

# Hybrid Solar + Wind + BESS + Grid-Cap analysis
./output/release/earth-cli hybrid --lat 46.04 --lon 12.53 \
  --pv-kwp 500 --wind-kw 1000 --bess-kwh 500 --grid-kw 800 --load-kwh 800000 \
  --offline-synthetic -o hybrid.json

# Batch portfolio run
./output/release/earth-cli batch --sites portfolio.csv --out-dir batch_out/ --offline-synthetic

# Check Python / pdflatex report dependencies
./output/release/earth-cli check-deps
```

## Desktop GUI Shortcuts

- **Right-click globe**: Open Point Inspector (site time series, Solar Analysis & export)
- **Drag / Scroll**: Pan & zoom
- **`V`**: Cycle active weather dataset
- **`1` / `2` / `3` / `4`**: Cycle map theme / boundaries / roads / grid
- **`S` / `U` / `R`**: Toggle stations / Metric-Imperial units / Reset camera
- **`Esc`**: Dismiss active overlay (`House Align` → `Solar Analysis` → `Point Inspector` → Quit)

## Scientific Scope & Data Attributions

Energy yield and financial outputs are **desktop pre-feasibility estimates** (not Independent Engineer / IEC 61724 bankable studies).

- Reanalysis: *Contains modified Copernicus Climate Change Service information* (PVGIS-ERA5, European Commission JRC).
- Climatology: *CHELSA v2.1*.
- Elevation: *AWS Terrarium Elevation Tiles*.
- Vector Maps: *Map data © OpenStreetMap contributors (ODbL)*.
