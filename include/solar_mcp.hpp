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
};

// Fetch hourly ERA5 archive from Open-Meteo (cached under <cache_dir>/era5_hist/).
// Automatically steps end_year_hint back up to 3 years if the latest calendar year is incomplete.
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
//  - exact timestamp overlap (>= 60 days) -> daily R^2, bias, RMSE, monthly scaling
//  - non-overlapping dates -> monthly climatological MCP fallback
bool applyEra5Mcp(const SiteData& ground_site,
                  const std::vector<Era5HourlyStep>& era5,
                  const HorizonProfile& horizon,
                  int ground_years,
                  int era5_years,
                  SiteData& out_site,
                  McpDiagnostics& out_diag);

} // namespace pv
