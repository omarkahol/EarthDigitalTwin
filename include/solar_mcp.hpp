#pragma once

#include "solar_baseline.hpp"
#include "solar_pv_analysis.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace pv {

struct Era5HourlyStep {
    std::string timestamp_utc;
    int64_t timestamp_sec = 0;
    double ghi_wm2 = 0.0;
    double dni_wm2 = 0.0;
    double dhi_wm2 = 0.0;
    double temp_c = 15.0;
    double wind_10m_ms = 1.0;
    bool ghi_valid = true;
};

// Fetch hourly ERA5 reanalysis archive from PVGIS v5.3 (PVGIS-ERA5 / Copernicus C3S,
// cached under <cache_dir>/pvgis_era5/).
// Clamps requested years to PVGIS-ERA5 coverage [2005, 2023].
bool fetchEra5HourlyArchive(double lat_deg,
                            double lon_deg,
                            int num_years,
                            int end_year_hint,
                            const std::string& cache_dir,
                            std::vector<Era5HourlyStep>& out,
                            std::string* err = nullptr);

// Calibrate ERA5 hourly archive against local ground-station Kriged data (MCP).
// Supports:
//  - ground_site.steps empty or ground_years == 0 -> pure ERA5 ("era5_only")
//  - exact timestamp overlap (>= 60 days) -> daily R^2, bias, RMSE, monthly scaling ("mcp_calibrated")
//  - non-overlapping / < 60 overlap days -> uncalibrated ERA5 with warning ("era5_uncalibrated")
bool applyEra5Mcp(const SiteData& ground_site,
                  const std::vector<Era5HourlyStep>& era5,
                  const HorizonProfile& horizon,
                  int ground_years,
                  int era5_years,
                  SiteData& out_site,
                  McpDiagnostics& out_diag);

} // namespace pv
