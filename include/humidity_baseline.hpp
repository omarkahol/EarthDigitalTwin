#pragma once

#include "chelsa_baseline.hpp"
#include "cog_reader.hpp"
#include "kriging.hpp"
#include "station_provider.hpp"

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

// Reconstructed surface humidity state at a target (lat, lon, elevM) combining
// Kriged air temperature (T +/- sigma_T) and Kriged dew point (Td +/- sigma_Td).
struct HumidityReconstruction {
    double tempC{0.0};
    double dewPointC{0.0};
    double dewPointStdC{0.0};
    double rhPct{0.0};
    double rhStdPct{0.0};
    double ci95RhLow{0.0};
    double ci95RhHigh{0.0};
    double vpdHpa{0.0};
    double specificHumidityKgKg{0.0};
    double lclMeters{0.0};
};

// Global 1 km (30 arc-sec) CHELSA v2.1 monthly near-surface relative humidity
// (hurs) climatology baseline + Dew-Point (Td) Kriging psychrometric suite.
//
// Design:
// - Never Krige raw RH directly (bounded [0, 100%], strongly coupled to T).
// - L0 climatology pairs CHELSA v2.1 `hurs` (uint16, scale 0.01, %) with
//   daily-mean CHELSA `tas` (no diurnal T swing, since Td is nearly conserved
//   diurnally) to yield 1 km climatological dew point Td_clim(x, DOY).
// - Kriging operates in unconstrained dew-point residual space:
//       dTd = Td_obs - Td_base
//   with Bayesian elevation lapse prior Gamma_d = -2.0 C/km (sigma = 2.5 C/km).
// - Reconstruction recombines Kriged T and Td at 10 m DEM elevation z with
//   supersaturation clamping (Td* = min(Td, T)) to output physically consistent
//   RH, VPD, specific humidity q, and LCL cloud base.
//
// Thread-safe for concurrent sample*() calls.
class HumidityBaseline {
  public:
    static constexpr double kDefaultDewPointLapsePerKm = -2.0;

    explicit HumidityBaseline(
        std::string cacheDir = ".cache/baselines/cog",
        std::shared_ptr<const ChelsaBaseline> chelsaTemp = nullptr);

    // Full 1 km resolution CHELSA v2.1 climatological RH (%) for DOY (1..366).
    // Falls back to 0.5-deg coarse overview and then zonal analytic fallback.
    double sampleRhPct(double latDeg, double lonDeg, int dayOfYear) const;

    // Fast 0.5-deg global CHELSA overview RH (%).
    double sampleRhPctCoarse(double latDeg, double lonDeg, int dayOfYear) const;

    // Climatological dew-point temperature Td (deg C) at 1 km resolution,
    // combining daily-mean CHELSA tas + CHELSA hurs + sub-grid lapse adjustment.
    double sampleDewPointC(
        double latDeg, double lonDeg, int dayOfYear, double elevM = 0.0,
        double refElevM = std::numeric_limits<double>::quiet_NaN()) const;

    // Fast 0.5-deg global overview dew-point temperature Td (deg C).
    double sampleDewPointCCoarse(
        double latDeg, double lonDeg, int dayOfYear, double elevM = 0.0,
        double refElevM = std::numeric_limits<double>::quiet_NaN()) const;

    // Convenience timestamp overloads (uses UTC DOY; no diurnal Td swing).
    double sampleDewPointCAtTimestamp(
        double latDeg, double lonDeg, int64_t timestampSec, double elevM = 0.0,
        double refElevM = std::numeric_limits<double>::quiet_NaN()) const;
    double sampleDewPointCCoarseAtTimestamp(
        double latDeg, double lonDeg, int64_t timestampSec, double elevM = 0.0,
        double refElevM = std::numeric_limits<double>::quiet_NaN()) const;

    // URL for a specific CHELSA v2.1 hurs month (1..12).
    static std::string monthUrl(int month1to12);

    // Sub-grid dew-point lapse-rate adjustment (deg C), clamped to [-12, +12].
    static double subgridDewPointLapseC(double elevM, double refElevM,
                                        double lapsePerKm = kDefaultDewPointLapsePerKm);

    // Analytic zonal fallback RH (%) and dew-point (deg C) when offline.
    static double fallbackRhPct(double latDeg);
    static double fallbackDewPointC(double latDeg, double elevM);

    // ---- Psychrometrics (Alduchov & Eskridge 1996 / WMO standard) ----

    // Saturation vapor pressure over liquid water (hPa) — WMO standard for RH.
    static double satVaporPressureWaterHpa(double tempC);

    // Saturation vapor pressure over ice (hPa) — glaciology / icing diagnostics.
    static double satVaporPressureIceHpa(double tempC);

    // Dew-point temperature Td (deg C) from (T, RH%) using WMO liquid-water curve.
    static double dewPointFromTempRh(double tempC, double rhPct);

    // Frost-point temperature Tf (deg C) from (T, WMO liquid-water RH%).
    // For T < 0 C, Tf > Td for the same actual vapor pressure.
    static double frostPointFromTempRh(double tempC, double rhPct);

    // Relative humidity (%) in [0, 100] from (T, Td) with Td clamped <= T.
    static double rhFromTempDewPoint(double tempC, double dewPointC);

    // Vapor Pressure Deficit (hPa) >= 0 from (T, Td).
    static double vpdHpa(double tempC, double dewPointC);

    // Specific humidity q (kg/kg) from Td and station pressure (hPa).
    static double specificHumidity(double dewPointC,
                                   double pressureHpa = 1013.25);

    // Standard barometric pressure estimate (hPa) from elevation (m) when no
    // pressure baseline is supplied.
    static double standardPressureHpa(double elevM);

    // Lifting Condensation Level (cloud base AGL, meters) via Espy's equation:
    //   z_LCL = 125 * max(0, T - Td*).
    static double lclMeters(double tempC, double dewPointC);

    // Reconstructs physically consistent RH, VPD, q, LCL, and propagated RH
    // uncertainty / clamped 95% CI from Kriged T and Td posteriors.
    static HumidityReconstruction reconstruct(double tempC, double tempStdC,
                                              double tdMeanC, double tdStdC,
                                              double pressureHpa = 1013.25,
                                              double tempTdCorr = 0.35);

    // Correlated (T, Td) psychrometric UQ propagation with corrTTd in [0.0, 0.95]
    // and truncated/censored-normal near-saturation variance reduction when
    // tdMeanC approaches tempC.
    static HumidityReconstruction reconstructCorrelated(
        double tempC, double tempStdC, double tdMeanC, double tdStdC,
        double corrTTd, double pressureHpa = 1013.25);

    // Empirical Pearson correlation rho_{T, Td} in [0.0, 0.90] estimated from
    // co-located station-timestamp (T, Td) residual pairs (defaults to 0.65
    // when fewer than 12 matched pairs are available).
    static double estimateTempTdCorrelation(
        const std::vector<KrigingSample> &tempSamps,
        const std::vector<KrigingSample> &tdSamps);

    // ---- Station QC, Noise Tiers & Variogram Priors ----

    // Default dew-point observation noise std (deg C) by provider QualityTier.
    static double defaultTdNoiseStd(QualityTier qt);

    // Validates co-located observation (tempC + optional rhPct / rawTdC) and
    // converts to a clean dew-point temperature Td (deg C).
    // Rejects non-finite values, T outside [-90, 65] C, RH < 0.5% (stuck zero)
    // or RH > 100.5%, and Td > T + 0.5 C; clamps [100, 100.5]% -> 100% and
    // [T, T + 0.5] C -> T.
    static bool sanitizeAndConvertToTd(double tempC,
                                       std::optional<double> rhPct,
                                       std::optional<double> rawTdC,
                                       double &outTdC);

    // Spatial MAD + Huber anti-outlier QC in detrended dTd (deg C) space.
    // Returns the number of hard-rejected outlier stations removed.
    static size_t filterHumidityOutliers(
        std::vector<KrigingSample> &tdResidualSamples,
        double minScaleC = 1.5, double rejectZ = 4.0, double huberZ = 2.8,
        double maxRadiusKm = 250.0);

    // MAP hyperparameter priors for LocalKriging::fitVariogramLOOCV() in dTd space.
    static LocalKriging::HyperparamPriors forHumidityTd();

    // Recommended ElevationPrior for dTd Kriging (adaptive lapse in coarse mode).
    static ElevationPrior elevationPrior(bool useCoarseGlobal);

  private:
    bool ensureMonthOpen(int idx) const;
    bool sampleMonthRhPct(int monthIndex0to11, double latDeg, double lonDeg,
                          bool coarseOnly, double &outRhPct) const;
    double sampleRhInternal(double latDeg, double lonDeg, int dayOfYear,
                            bool coarseOnly) const;

    std::string cacheDir_;
    std::shared_ptr<const ChelsaBaseline> chelsaTemp_;
    mutable std::array<CogReader, 12> readers_;
    mutable std::array<std::mutex, 12> initMutexes_;
    mutable std::array<std::atomic<int>, 12> initState_; // 0=uninit, 1=ok, -1=fail
};
