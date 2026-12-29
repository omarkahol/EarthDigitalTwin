# earth

A native C++20 planetary environmental digital twin, multi-fidelity geospatial inference engine, Virtual Weather Station (VWS), and Solar/Wind/BESS pre-feasibility suite.

## Architecture

- **`libearth_core.a`** (`include/`, `src/`): Headless C++20 core (zero GUI dependencies, links only `libcurl`, `zlib`, `glm`):
  - **Networking & I/O**: Unified `http_utils` runtime, PID-safe atomic `DataCache`, hardened MVT/PMTiles/COG/NetCDF-3/JSON parsers, `ProcessRunner` (`posix_spawn`).
  - **Global Observation Ingestion**: 40+ zero-auth NMHS, METAR, SYNOP, GHCNh, MADIS, ocean buoy, and citizen IoT networks with elevation-aware deduplication, `QualityTier` priority, and CrowdQC.
  - **Spatial Inference & Physics Baselines**: Bayesian Universal Kriging on $S^2$ with elevation lapse-rate priors, 3-level Multi-Fidelity Co-Kriging, CHELSA v2.1 temperature, 10m→100m wind shear, 3-layer cloud transmittance, and Ineichen-Perez + Dozier-Frew 10m DEM horizon/SVF solar modeling.
  - **Energy & VWS (`earth::vws`, `earth::energy`)**: Headless Virtual Weather Station, PVGIS-ERA5 (Copernicus C3S) reanalysis MCP, Perez 1990 + Martin-Ruiz IAM + Faiman NOCT PV simulation, wind turbine power curves with air-density correction, and joint PV + Wind + BESS + grid-cap dispatch.
- **`earth-cli`** (`src/cli_main.cpp`): Headless CLI for VWS time series, hybrid PV+Wind+BESS sizing, CSV portfolio batching, and dependency checks.
- **`earth`** (`src/main.cpp`): Interactive 3D Metal/SDL3/ImGui globe viewer.
- **`scripts/`**: Vector matplotlib + LaTeX (`pdflatex`) pre-feasibility report & plot generators.

## Dependencies

- **Core / CLI**: C++20 compiler, `libcurl`, `zlib`, `glm` (`pkg-config`, or `cmake`)
- **Desktop GUI**: `sdl3`, `freetype2`
- **Reports (optional)**: Python 3.11+, `matplotlib`, `numpy`, `pdflatex`

## Build & Test

```bash
# Build release desktop GUI (earth) and headless CLI (earth-cli)
make release

# Build headless CLI only
make cli

# Build macOS .app bundle
make app

# Run offline core unit tests with ASan/UBSan or ThreadSanitizer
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

- **Right-click globe**: Open Point Inspector (site time series & CSV export)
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
