#include "camera.hpp"

#include <glm/geometric.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kRadToDeg = 180.0 / kPi;

constexpr double kDefaultLatRad = 25.0 * kDegToRad;
constexpr double kDefaultLonRad = 12.0 * kDegToRad;
constexpr double kDefaultAltitudeMeters = 14'500'000.0;

constexpr double kMaxLatRad = 89.5 * kDegToRad;
constexpr double kZoomStep = 0.16; // log-altitude step per scroll notch
constexpr double kDampingRate = 16.0; // higher = snappier, lower = floatier

double wrapLongitude(double lonRad) {
    lonRad = std::fmod(lonRad + kPi, 2.0 * kPi);
    if (lonRad < 0.0) {
        lonRad += 2.0 * kPi;
    }
    return lonRad - kPi;
}

} // namespace

EarthCamera::EarthCamera() { reset(); }

void EarthCamera::reset() {
    lat_ = targetLat_ = kDefaultLatRad;
    lon_ = targetLon_ = kDefaultLonRad;
    altitudeMeters_ = kDefaultAltitudeMeters;
    targetLogAlt_ = std::log(kDefaultAltitudeMeters);
}

void EarthCamera::flyTo(double latDeg, double lonDeg, double altitudeMeters) {
    constexpr double kDegToRad = 3.14159265358979323846 / 180.0;
    constexpr double kPi = 3.14159265358979323846;
    targetLat_ = std::clamp(latDeg, -89.5, 89.5) * kDegToRad;
    const double lonRad = lonDeg * kDegToRad;
    const double dLon = std::fmod(lonRad - lon_ + 3.0 * kPi, 2.0 * kPi) - kPi;
    targetLon_ = lon_ + dLon;
    targetLogAlt_ = std::log(std::clamp(altitudeMeters, kMinAltitudeMeters, kMaxAltitudeMeters));
}

void EarthCamera::rotate(double deltaX, double deltaY, double viewportHeight) {
    if (viewportHeight <= 0.0) {
        return;
    }

    // Match surface drag speed to the visible ground patch at current altitude
    const double metersPerPx = metersPerPixel(viewportHeight);
    const double radPerPx = metersPerPx / kEarthRadiusMeters;

    // Clamp max angular speed when zoomed far out so full-globe drag feels natural
    const double effectiveRadPerPx = std::min(radPerPx, 0.0055);
    const double cosLat = std::max(std::cos(targetLat_), 0.08);

    targetLon_ -= (deltaX * effectiveRadPerPx) / cosLat;
    targetLat_ = std::clamp(targetLat_ + deltaY * effectiveRadPerPx,
                            -kMaxLatRad, kMaxLatRad);
}

void EarthCamera::zoom(double scrollDelta) {
    const double minLog = std::log(kMinAltitudeMeters);
    const double maxLog = std::log(kMaxAltitudeMeters);
    targetLogAlt_ = std::clamp(targetLogAlt_ - scrollDelta * kZoomStep,
                               minLog, maxLog);
}

void EarthCamera::update(double dtSeconds) {
    const double dt = std::clamp(dtSeconds, 0.0, 0.05);
    const double alpha = 1.0 - std::exp(-kDampingRate * dt);

    lat_ += (targetLat_ - lat_) * alpha;
    lon_ += (targetLon_ - lon_) * alpha;

    const double curLogAlt = std::log(altitudeMeters_);
    const double nextLogAlt = curLogAlt + (targetLogAlt_ - curLogAlt) * alpha;
    altitudeMeters_ = std::clamp(std::exp(nextLogAlt),
                                 kMinAltitudeMeters, kMaxAltitudeMeters);

    // Keep lon_ and targetLon_ near [-pi, pi] together to avoid drift
    if (std::abs(lon_) > 2.0 * kPi && std::abs(targetLon_ - lon_) < 1e-4) {
        const double wrapped = wrapLongitude(lon_);
        const double shift = wrapped - lon_;
        lon_ += shift;
        targetLon_ += shift;
    }
}

double EarthCamera::latDeg() const { return lat_ * kRadToDeg; }

double EarthCamera::lonDeg() const {
    return wrapLongitude(lon_) * kRadToDeg;
}

glm::dvec3 EarthCamera::surfaceNormal() const {
    const double cosLat = std::cos(lat_);
    return {
        cosLat * std::cos(lon_),
        std::sin(lat_),
        -cosLat * std::sin(lon_),
    };
}

glm::dvec3 EarthCamera::localEast() const {
    return {
        -std::sin(lon_),
        0.0,
        -std::cos(lon_),
    };
}

glm::dvec3 EarthCamera::localNorth() const {
    const double sinLat = std::sin(lat_);
    return {
        -sinLat * std::cos(lon_),
        std::cos(lat_),
        sinLat * std::sin(lon_),
    };
}

double EarthCamera::metersPerPixel(double viewportHeight) const {
    if (viewportHeight <= 0.0) {
        return 1.0;
    }
    const double worldHeightMeters =
        2.0 * altitudeMeters_ * std::tan(fovY_ * 0.5);
    return worldHeightMeters / viewportHeight;
}

double EarthCamera::visibleVerticalDegrees() const {
    const double worldHeightMeters =
        2.0 * altitudeMeters_ * std::tan(fovY_ * 0.5);
    const double approxRad = worldHeightMeters / kEarthRadiusMeters;
    return std::min(approxRad * kRadToDeg, 180.0);
}

bool EarthCamera::screenToLatLon(double screenX, double screenY,
                                 double viewportW, double viewportH,
                                 double &outLatDeg, double &outLonDeg) const {
    if (viewportW <= 0.0 || viewportH <= 0.0) {
        return false;
    }

    const double aspect = viewportW / viewportH;
    const double tanHalfFov = std::tan(fovY_ * 0.5);
    const double ndcX = (2.0 * screenX / viewportW) - 1.0;
    const double ndcY = 1.0 - (2.0 * screenY / viewportH);

    const glm::dvec3 d = glm::normalize(
        glm::dvec3(ndcX * aspect * tanHalfFov, ndcY * tanHalfFov, -1.0));

    const double h = altitudeRadiusUnits();
    const double onePlusH = 1.0 + h;
    const double rPerp2 = d.x * d.x + d.y * d.y;
    const double disc = 1.0 - (onePlusH * onePlusH) * rPerp2;
    if (disc < 0.0) {
        return false;
    }

    const double c = h * (h + 2.0);
    const double m = -onePlusH * d.z;
    const double t = c / (m + std::sqrt(disc));

    const glm::dvec3 pRel(t * d.x, t * d.y, h + t * d.z);
    const glm::dvec3 pLocal =
        glm::normalize(glm::dvec3(pRel.x, pRel.y, 1.0 + pRel.z));

    const glm::dvec3 pWorld = glm::normalize(
        pLocal.x * localEast() + pLocal.y * localNorth() +
        pLocal.z * surfaceNormal());

    outLatDeg = std::asin(std::clamp(pWorld.y, -1.0, 1.0)) * kRadToDeg;
    outLonDeg = std::atan2(-pWorld.z, pWorld.x) * kRadToDeg;
    return true;
}

bool EarthCamera::latLonToScreen(double latDeg, double lonDeg,
                                 double viewportW, double viewportH,
                                 double &outScreenX,
                                 double &outScreenY) const {
    if (viewportW <= 0.0 || viewportH <= 0.0) {
        return false;
    }

    const double latRad = latDeg * kDegToRad;
    const double lonRad = lonDeg * kDegToRad;
    const double cosLat = std::cos(latRad);
    const glm::dvec3 pWorld(cosLat * std::cos(lonRad), std::sin(latRad),
                            -cosLat * std::sin(lonRad));

    const glm::dvec3 pLocal(glm::dot(pWorld, localEast()),
                            glm::dot(pWorld, localNorth()),
                            glm::dot(pWorld, surfaceNormal()));

    const double h = altitudeRadiusUnits();
    const double onePlusH = 1.0 + h;
    // Point must be on the visible front cap of the sphere
    if (pLocal.z <= 1.0 / onePlusH) {
        return false;
    }

    const double vz = pLocal.z - onePlusH;
    if (vz >= -1e-12) {
        return false;
    }

    const double aspect = viewportW / viewportH;
    const double tanHalfFov = std::tan(fovY_ * 0.5);
    const double ndcX = (pLocal.x / -vz) / (aspect * tanHalfFov);
    const double ndcY = (pLocal.y / -vz) / tanHalfFov;

    outScreenX = (ndcX + 1.0) * 0.5 * viewportW;
    outScreenY = (1.0 - ndcY) * 0.5 * viewportH;
    return true;
}
