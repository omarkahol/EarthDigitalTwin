#pragma once

#include <glm/vec3.hpp>

#include <cstdint>
#include <functional>
#include <memory>
#include <vector>

struct WindVec2;
struct WindVectorObs;
struct SpatioTemporalModel;
class WindBaseline;
class ElevationService;

// Local mean horizontal advection velocity in a tangent plane at
// (refLatDeg, refLonDeg) on S^2.
//   uMs > 0: eastward advection (m/s)
//   vMs > 0: northward advection (m/s)
// When enabled == false (or uMs == 0 && vMs == 0), advectedDistanceKm()
// reduces identically to static chordal distance on S^2.
struct AdvectionVelocity {
    double uMs{0.0};
    double vMs{0.0};
    double refLatDeg{0.0};
    double refLonDeg{0.0};
    bool enabled{false};
};

struct GeostrophicPriorConfig {
    double stepKm{50.0};
    double minAbsLatDeg{5.0};
    double fullWeightLatDeg{15.0};
    double landDragFactor{0.55};
    double oceanDragFactor{0.75};
    double airDensityKgM3{1.225};
    double maxSpeedMs{45.0};
    int minStationsUsed{2};
    bool isLand{true};
};

struct GeostrophicWindResult {
    double uMs{0.0};
    double vMs{0.0};
    double speedMs{0.0};
    double dirFromDeg{0.0};
    double equatorialWeight{0.0};
    bool valid{false};
};

namespace advection {

inline constexpr double kDefaultMinAdvectionMs = 1.5;
inline constexpr double kDefaultMaxAdvectionMs = 35.0;
inline constexpr double kDefaultMinCoherence = 0.35;

// Converts a local tangent-plane advection velocity (uMs, vMs) at
// (refLatDeg, refLonDeg) into a 3D velocity vector (km/h) in the Earth
// unit-sphere coordinate frame (+Y = North Pole, +X = 0N 0E, -Z = 0N 90E).
// Returns (0, 0, 0) when disabled or non-finite.
glm::dvec3 advectionVelocity3DKmH(const AdvectionVelocity &adv);

// Guaranteed symmetric, Euclidean-embedded Lagrangian separation (km):
//   Phi(p, t) = R_earth * p - (t_hr - t_ref) * v3DKmH
//   d_adv((a, ta), (b, tb)) = ||R_earth * (a - b) - ((ta - tb)/3600) * v3DKmH||_2
// Because Phi maps space-time into R^3, any isotropic R^3 positive-definite
// kernel (Matern32, Exponential, Spherical) composed with d_adv is strictly
// symmetric and positive semi-definite, and reduces identically to chordal
// distance when v3DKmH == 0 or ta == tb.
double advectedDistanceKmFast(const glm::dvec3 &a, int64_t taSec,
                              const glm::dvec3 &b, int64_t tbSec,
                              const glm::dvec3 &v3DKmH);

double advectedDistanceKm(const glm::dvec3 &a, int64_t taSec,
                          const glm::dvec3 &b, int64_t tbSec,
                          const AdvectionVelocity &adv);

// Builds a clamped, calm-guarded AdvectionVelocity from a single 2D wind
// vector (e.g., L1 synoptic wind or geostrophic wind).
// - Disables when invalid, non-finite, or |v| < minSpeedMs.
// - Clamps |v| <= maxSpeedMs while preserving direction.
AdvectionVelocity estimateAdvectionFromWindVec(
    const WindVec2 &uv, double refLatDeg, double refLonDeg,
    double steeringScale = 1.0, double minSpeedMs = kDefaultMinAdvectionMs,
    double maxSpeedMs = kDefaultMaxAdvectionMs);

// Estimates a robust mean advection velocity from local station wind vector
// observations using component-wise median (u, v).
// - Filters calm/invalid direction observations via WindVectorBaseline.
// - Disables when directional coherence R < minCoherence or median speed
//   < minSpeedMs; clamps |v| <= maxSpeedMs.
AdvectionVelocity estimateAdvectionFromWindObs(
    const std::vector<WindVectorObs> &obs, double refLatDeg, double refLonDeg,
    double steeringScale = 1.0, double minSpeedMs = kDefaultMinAdvectionMs,
    double maxSpeedMs = kDefaultMaxAdvectionMs,
    double minCoherence = kDefaultMinCoherence);

// Evaluates local geostrophic + Ekman surface wind from a Kriged MSLP
// SpatioTemporalModel via 4-point central differences of MSLP.
// - Returns valid=false when pressStm has no sensors or |latDeg| < minAbsLatDeg.
// - Smoothly ramps equatorialWeight from 0 at minAbsLatDeg to 1 at
//   fullWeightLatDeg.
GeostrophicWindResult evaluateGeostrophicWindFromKriging(
    const SpatioTemporalModel &pressStm, double latDeg, double lonDeg,
    int64_t tsSec, const GeostrophicPriorConfig &cfg = {});

// Wraps a Kriged MSLP SpatioTemporalModel as an MSLP(lat, lon, ts) -> hPa
// sampler compatible with WindVectorBaseline::setMslpFallback().
// Caller must keep `pressStm` alive for the lifetime of the returned callback.
std::function<double(double, double, int64_t)>
makeKrigedMslpSampler(const SpatioTemporalModel &pressStm,
                      int minStationsUsed = 1);

// Creates an L1OffsetCallback (compatible with fitSpatioTemporalVar) that
// supplies geostrophic wind log-ratio anomaly:
//   log((V_geo + kLogRatioEpsMs) / (V_clim + kLogRatioEpsMs))
// for BaselineMode::WindLogRatio. Returns false cleanly when pressure is
// unavailable or near-equatorial so the caller falls back to L0-only.
// Caller must keep `pressStm` alive for the lifetime of the returned callback.
std::function<bool(double, double, int64_t, double &)>
makeGeostrophicWindL1Callback(
    const SpatioTemporalModel &pressStm,
    const std::shared_ptr<const WindBaseline> &windBaseline,
    const std::shared_ptr<ElevationService> &elevation, double fallbackElevM,
    const GeostrophicPriorConfig &cfg = {});

} // namespace advection
