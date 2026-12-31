# Earth Digital Twin

A native C++20 planetary environmental digital twin, spatio-temporal inference engine, Virtual Weather Station (VWS), and Solar/Wind/BESS pre-feasibility suite.

## Digital Twins & Why Kriging

Building a reliable digital twin of a physical system requires combining two imperfect sources of truth: **first-principles physical models** (which capture large-scale structure and conservation laws, but carry local bias) and **real-world sensors** (which are accurate locally, but sparse and noisy).

**Kriging** (Gaussian Process regression) is one of the simplest yet most effective tools for bridging them as a **spatio-temporal interpolator**:

- **Physics-informed prior:** It decomposes any field into a deterministic physical trend (elevation lapse rates, climatology, radiative transfer) plus a spatially and temporally correlated residual.
- **Exact closed-form uncertainty:** Unlike black-box neural interpolators, Kriging returns both the best linear unbiased estimate and a calibrated posterior variance at every unsampled point, naturally widening where sensors are sparse.
- **Principled data fusion:** Multi-fidelity Co-Kriging lets dense, noisy citizen/IoT stations and sparse, high-precision meteorological networks inform the same latent field without ad-hoc blending.

## Earth as a Testbed: A Virtual Weather Station Anywhere

The Earth's surface is the ideal testbed for spatio-temporal Kriging. We have high-resolution physical climate baselines (1 km CHELSA v2.1 temperature, 10 m AWS Terrarium DEM horizon and sky-view factor, wind-shear profiles, Ineichen-Perez clear-sky solar radiation, and PVGIS-ERA5 reanalysis) alongside **100,000+ live and historical ground sensors** across 40+ global networks (NMHS, METAR, SYNOP, GHCNh, MADIS, ocean buoys, and citizen IoT).

By detrending observations against the physical baseline, filtering outliers via **CrowdQC** and elevation-aware deduplication, and running Bayesian Universal Kriging on the sphere S², the engine synthesizes a **Virtual Weather Station (VWS)** at any coordinate on Earth with calibrated 95% confidence intervals.

## Solar Panel & Battery Sizing Planner

A Virtual Weather Station with calibrated uncertainty becomes immediately actionable when coupled to solar cell physics and an economics and battery dispatch module. For any site on Earth, the planner combines:

- **Site-Specific Solar & Thermal Physics:** 10 m DEM horizon shading (Dozier-Frew), Perez 1990 tilted irradiance transposition, Martin-Ruiz incidence angle modifiers (IAM), and Faiman NOCT cell-temperature derating.
- **20-Year Monte Carlo Bankability:** Jointly propagates Kriging interpolation error, inter-annual weather variability, sensor uncertainty, and panel degradation to produce P50 / P90 yield distributions.
- **PV + Battery (BESS) Economics:** Simulates hourly household load, self-consumption, grid export, and battery cycling to evaluate where to position and tilt the array and how much PV and battery capacity is worth adding given local tariffs and CAPEX.

## Components

- `libearth_core.a` (`include/`, `src/`): Headless C++20 core (zero GUI dependencies; links `libcurl`, `zlib`, `glm`).
- `earth-cli` (`src/cli_main.cpp`): Headless CLI for VWS time series, site environmental exports (CSV, XLSX, PDF), hybrid PV+Wind+BESS sizing, and batch portfolio runs.
- `earth` (`src/main.cpp`): Interactive 3D Metal / SDL3 / ImGui globe viewer with live local refinement, point inspector, and Solar PV + BESS planner.
- `scripts/`: Vector matplotlib and LaTeX (`pdflatex`) report and plot generators.

## Build & Test

```bash
# Build release desktop GUI (earth) and headless CLI (earth-cli)
make release

# Build headless CLI only
make cli

# Run offline core unit tests
make test-unit
```

## Scientific Scope & Data Attributions

Energy yield and financial outputs are desktop pre-feasibility estimates (not bankable Independent Engineer / IEC 61724 studies).

- Reanalysis: Contains modified Copernicus Climate Change Service information (PVGIS-ERA5, European Commission JRC).
- Climatology: CHELSA v2.1.
- Elevation: AWS Terrarium Elevation Tiles.
- Vector Maps: Map data © OpenStreetMap contributors (ODbL).
