#pragma once

#include "elevation.hpp"

#include <glm/vec3.hpp>

#include <array>
#include <cstdint>
#include <limits>

struct SolarAngles {
    double azRad{0.0};   // Azimuth clockwise from North [0, 2*pi)
    double elevRad{0.0}; // Solar elevation above horizon [-pi/2, pi/2]
    glm::dvec3 sunEnu{0.0, 0.0, 0.0}; // Unit sun vector in local (East, North, Up)
};

struct HorizonProfile {
    static constexpr int kNumSectors = 36; // 10-degree azimuth resolution

    std::array<double, kNumSectors> horizonElevRad{};
    double svf{1.0};                     // Sky View Factor in [0, 1]
    glm::dvec3 normal{0.0, 0.0, 1.0};    // Terrain unit normal in local ENU
    double slopeRad{0.0};                // Terrain slope angle (radians)

    // Smoothly interpolated horizon elevation angle (radians) at azimuth azRad.
    double horizonAngleAt(double azRad) const;
};

struct ClearSkyResult {
    double ghi{0.0};
    double direct{0.0};
    double diffuse{0.0};
    bool inShadow{false};
};

struct ClearnessReconstruction {
    double mean{0.0};
    double stdDev{0.0};
    double ci95Low{0.0};
    double ci95High{0.0};
    double ghiHoriz{0.0};
    double dni{0.0};
    double dhi{0.0};
    double beamVis{0.0};
    double albedo{0.20};
};

// Exact astronomical solar azimuth & elevation for (latDeg, lonDeg, UTC timestamp).
SolarAngles computeSolarAngles(double latDeg, double lonDeg,
                               int64_t timestampSec);

// Computes 36-sector 360-degree multi-scale terrain horizon profile (48 DEM
// steps from 10 m to 25 km: z=14 out to 1 km, z=12 for 1-5 km, z=10 for
// 5-25 km), Sky View Factor (SVF), and 10 m DEM slope/aspect unit normal.
HorizonProfile computeHorizonProfile(double latDeg, double lonDeg,
                                     ElevationService &elev);

// Estimates analytical Linke turbidity T_L (1.5..7.0) from latitude,
// elevation, day-of-year, and optional longitude (regional dust/maritime).
double estimateLinkeTurbidity(double latDeg, double elevM, int dayOfYear,
                              double lonDeg = 0.0);

// Estimates surface ground albedo (0.20 bare ground -> 0.60 snow-covered)
// using temperature (or latitude/elevation/season heuristic when NaN).
double estimateSurfaceAlbedo(
    double latDeg, double elevM, int dayOfYear,
    double tempC = std::numeric_limits<double>::quiet_NaN());

// Evaluates Ineichen-Perez clear-sky irradiance with Kasten-Young air mass,
// Linke turbidity, exact DEM horizon shadow, Sky View Factor diffuse scaling,
// and optional terrain-tilted POA projection (Hay-Davies + snow albedo).
ClearSkyResult evaluateClearSky(
    double latDeg, double lonDeg, double elevM, int64_t timestampSec,
    const HorizonProfile &hp = HorizonProfile{}, bool terrainTiltedPOA = false,
    double tempC = std::numeric_limits<double>::quiet_NaN());

// Convert observed irradiance (W/m^2) to dimensionless clearness index k_t.
double toClearnessIndex(double obsWm2, double clearWm2);

// Reconstruct irradiance (W/m^2) and 95% CI from Kriging k_t posterior.
// Strictly 0 at night (clearWm2 <= 0).
ClearnessReconstruction fromClearnessIndex(double ktMean, double ktStd,
                                           double clearWm2);

struct CloudTransmission {
    double ktCloud{1.0};      // Horizontal GHI transmittance in [0.08, 1.0]
    double diffuseFloor{0.0}; // Minimum diffuse fraction induced by clouds [0, 1]
};

// Evaluates 3-layer cloud transmittance (low, mid, high in [0, 1]) with
// solar zenith path-length scaling and snow-cloud multiple-scattering boost.
CloudTransmission evaluateCloudTransmission(double lowFrac, double midFrac,
                                            double highFrac, double sinElev,
                                            double albedo = 0.20);

// Full physics reconstruction from Kriging clear-sky index (k_t) posterior:
// uses Ineichen-Perez clear-sky horizontal GHI, Erbs cloud-aware beam/diffuse
// separation, Hay-Davies anisotropic diffuse transposition, DEM horizon
// shadows, Sky View Factor (SVF), and snow-aware ground albedo.
ClearnessReconstruction reconstructSolarIrradiance(
    double latDeg, double lonDeg, double elevM, int64_t timestampSec,
    double ktMean, double ktStd, const HorizonProfile &hp = HorizonProfile{},
    bool terrainTiltedPOA = false,
    double tempC = std::numeric_limits<double>::quiet_NaN(),
    double cloudDiffuseFloor = 0.0);
