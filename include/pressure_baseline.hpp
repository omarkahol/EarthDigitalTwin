#pragma once

#include "kriging.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

// Reference frame of a raw barometric pressure observation.
// Providers in earth report three incompatible physical quantities:
//   - Mslp: WMO QFF / sea-level reduced pressure (METAR slp, BrightSky, DWD
//     Synoptic, SwissMetNet pp0qffs0, ARSO, IEM, MADIS seaLevelPressure, buoys)
//   - Station: raw station-level pressure at elevation z (Sensor.Community,
//     DWD-10min PP_10, ItaliaMeteo-MeteoHub B10004, NLR-MIDC, NOAA-GML)
//   - AltimeterQnh: ICAO standard-atmosphere altimeter setting (METAR A-code,
//     MADIS altimeter, CWOP APRS bXXXXX)
enum class PressureRef : uint8_t {
    Unknown = 0,
    Mslp = 1,
    Station = 2,
    AltimeterQnh = 3
};

struct PressureObsInput {
    std::string stationId;
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    double rawPressureHpa{0.0};
    double tempC{15.0};
    double rhPct{std::numeric_limits<double>::quiet_NaN()};
    int64_t timestampSec{0};
    double noiseVar{0.0};          // <= 0 uses tier default
    double elevUncertaintyM{0.0};  // optional DEM/barometer height uncertainty
    uint8_t qualityTier{2};        // matches QualityTier enum (0=CitizenIoT..3=Ref)
    PressureRef ref{PressureRef::Unknown};
};

struct PressureReconstruction {
    double mslpHpa{1013.25};
    double mslpStdHpa{0.0};
    double mslpCi95Low{1013.25};
    double mslpCi95High{1013.25};

    double stationHpa{1013.25};
    double stationStdHpa{0.0};
    double stationCi95Low{1013.25};
    double stationCi95High{1013.25};

    double airDensityKgM3{1.225};
    double airMassPressureFactor{1.0};
};

// Physics-based Atmospheric Pressure (MSLP + Local Station Pressure) Baseline:
//   - L0 prior: zonal MSLP climatology P_clim(lat, doy) + semidiurnal/diurnal
//     solar atmospheric tide (S2 + S1), with optional L1 open-NWP MSLP hook.
//   - WMO virtual-temperature hypsometric reduction (with Somigliana g(lat)
//     and plateau cold-bias clamping) + ICAO QNH-to-station inversion.
//   - Exact round-trip inversion at 10 m DEM elevation z returning both MSLP
//     and local station pressure (feeding moist air density and air mass).
//   - Provider reference-frame disambiguator + CitizenIoT/Spatial-MAD QC.
// Thread-safe (pure stateless math functions).
class PressureBaseline {
  public:
    static constexpr double kStandardSeaLevelHpa = 1013.25;
    static constexpr double kMinMslpHpa = 870.0;
    static constexpr double kMaxMslpHpa = 1085.0;
    static constexpr double kMinStationHpa = 450.0;
    static constexpr double kMaxStationHpa = 1090.0;

    // Latitude-dependent standard gravity g(phi) in m/s^2 (Somigliana/WMO).
    static double gravityMs2(double latDeg);

    // Standard ISA station pressure (hPa) at elevation elevM (used as reference
    // for ICAO QNH and pressure-frame disambiguation).
    static double stdStationPressureHpa(double elevM);

    // Saturation vapor pressure e_s(T) in hPa (Alduchov-Eskridge over water/ice).
    static double saturationVaporPressureHpa(double tempC);

    // Virtual temperature T_v in Kelvin. When rhPct is NaN, returns dry T_K.
    static double virtualTempK(
        double tempC,
        double rhPct = std::numeric_limits<double>::quiet_NaN(),
        double pressureHpa = kStandardSeaLevelHpa);

    // WMO hypsometric reduction: local station pressure -> MSLP (hPa).
    // Uses Somigliana g(lat), column mean virtual temperature, and plateau
    // cold-bias clamping [255, 308] K. Exact inverse of mslpToStation().
    static double stationToMslp(
        double stationHpa, double elevM, double tempC, double latDeg = 45.0,
        double rhPct = std::numeric_limits<double>::quiet_NaN());

    // Exact inverse of stationToMslp(): MSLP -> local station pressure (hPa)
    // at elevation elevM.
    static double mslpToStation(
        double mslpHpa, double elevM, double tempC, double latDeg = 45.0,
        double rhPct = std::numeric_limits<double>::quiet_NaN());

    // ICAO altimeter setting (QNH) -> local station pressure (hPa).
    static double qnhToStation(double qnhHpa, double elevM);

    // ICAO altimeter setting (QNH) -> WMO MSLP (hPa) via station pressure.
    // Eliminates the 5-10 hPa high-altitude QNH/QFF divergence in extreme T.
    static double qnhToMslp(
        double qnhHpa, double elevM, double tempC, double latDeg = 45.0,
        double rhPct = std::numeric_limits<double>::quiet_NaN());

    // Physics-based reference-frame disambiguator for Unknown or potentially
    // misconfigured CitizenIoT stations at elevM > 150 m.
    static PressureRef inferPressureRef(
        double rawHpa, double elevM, PressureRef hint,
        bool allowOverrideIfGrosslyInconsistent = false);

    // Normalizes any pressure observation (Mslp, Station, AltimeterQnh, Unknown)
    // to WMO MSLP (hPa), enforcing physical bounds. Returns false if invalid.
    static bool normalizeToMslp(
        double rawHpa, PressureRef ref, double elevM, double tempC,
        double latDeg, double &outMslpHpa,
        double rhPct = std::numeric_limits<double>::quiet_NaN(),
        bool allowOverrideIfGrosslyInconsistent = false);

    // Convert UTC Unix timestamp to 1-indexed day-of-year (1..366).
    static int dayOfYearFromTimestamp(int64_t timestampSec);

    // Analytic zonal-mean MSLP climatology (hPa) with seasonal shift:
    // captures equatorial trough, subtropical highs, and subpolar lows.
    static double climatologyMslpHpa(double latDeg, int dayOfYear);

    // Semidiurnal (S2) + diurnal (S1) solar atmospheric tide offset (hPa).
    static double atmosphericTideHpa(double latDeg, double lonDeg,
                                     int64_t timestampSec);

    // Full L0 MSLP baseline = climatologyMslpHpa + atmosphericTideHpa (hPa).
    static double baselineMslpHpa(double latDeg, double lonDeg,
                                  int64_t timestampSec);

    // Detrend MSLP to Kriging residual space (hPa). Optional L1 open-NWP MSLP
    // blend when l1NwpMslpHpa is finite and l1Rho in (0, 1].
    static double toMslpResidual(
        double mslpHpa, double latDeg, double lonDeg, int64_t timestampSec,
        double l1NwpMslpHpa = std::numeric_limits<double>::quiet_NaN(),
        double l1Rho = 0.0);

    // Reconstruct both MSLP and local station pressure (plus 95% CIs, moist
    // air density, and Ineichen-Perez air-mass pressure factor) at elevM.
    static PressureReconstruction reconstruct(
        double residualMeanHpa, double residualStdHpa, double latDeg,
        double lonDeg, double elevM, int64_t timestampSec, double tempC,
        double rhPct = std::numeric_limits<double>::quiet_NaN(),
        double l1NwpMslpHpa = std::numeric_limits<double>::quiet_NaN(),
        double l1Rho = 0.0);

    // Moist (or dry when rhPct is NaN) air density rho in kg/m^3.
    static double moistAirDensityKgM3(
        double stationHpa, double tempC,
        double rhPct = std::numeric_limits<double>::quiet_NaN());

    // Relative pressure factor P_stn / 1013.25 for radiative air mass scaling.
    static double airMassPressureFactor(double stationHpa);

    // Recommended LOOCV variogram priors for synoptic MSLP residuals.
    static LocalKriging::HyperparamPriors krigingPriors();

    // Recommended ElevationPrior for MSLP Kriging (disabled; elevation is
    // handled exactly via hypsometric physics).
    static ElevationPrior elevationPrior();

    // Default measurement noise std (hPa) by QualityTier (0=CitizenIoT..3=Ref).
    static double tierNoiseStdHpa(uint8_t qualityTier);

    // Additional variance (hPa^2) from elevation uncertainty (~0.12 hPa/m).
    static double stationElevNoiseVarHpa2(double elevUncertaintyM);

    // End-to-end detrending + QC pipeline for MSLP Kriging:
    //   1. Disambiguate & normalize each obs to WMO MSLP (hard bounds check)
    //   2. Detrend against L0 MSLP baseline (climatology + S2/S1 tide)
    //   3. Assign tier + elevation-uncertainty noise variance
    //   4. CitizenIoT cross-check vs official neighbors within 80 km (6 hPa)
    //   5. Universal Spatial-MAD + Huber QC (minScale=1.0 hPa, maxRadius=400 km)
    static std::vector<KrigingSample> prepareKrigingSamples(
        const std::vector<PressureObsInput> &obs, int64_t fallbackTimestamp,
        size_t *outRejectedCount = nullptr);
};
