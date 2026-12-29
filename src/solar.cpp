#include "solar.hpp"

#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kRadToDeg = 180.0 / kPi;

double normalizeDeg360(double deg) {
    double r = std::fmod(deg, 360.0);
    if (r < 0.0) {
        r += 360.0;
    }
    return r;
}

double wrapDeg180(double deg) {
    double r = std::fmod(deg + 180.0, 360.0);
    if (r < 0.0) {
        r += 360.0;
    }
    return r - 180.0;
}

} // namespace

SolarPosition computeSolarPositionUTC(int64_t unixTimeSeconds) {
    // Julian Date from UTC Unix epoch (1970-01-01T00:00:00Z = JD 2440587.5)
    const double jd =
        static_cast<double>(unixTimeSeconds) / 86400.0 + 2440587.5;
    // Days since J2000.0 (2000-01-01T12:00:00Z = JD 2451545.0)
    const double n = jd - 2451545.0;

    // Astronomical Almanac analytical solar coordinates (accurate to ~0.01 deg)
    const double meanLonDeg = normalizeDeg360(280.460 + 0.9856474 * n);
    const double meanAnomDeg = normalizeDeg360(357.528 + 0.9856003 * n);
    const double meanAnomRad = meanAnomDeg * kDegToRad;

    const double eclipticLonDeg =
        meanLonDeg + 1.915 * std::sin(meanAnomRad) +
        0.020 * std::sin(2.0 * meanAnomRad);
    const double eclipticLonRad = eclipticLonDeg * kDegToRad;

    const double obliquityDeg = 23.439 - 0.0000004 * n;
    const double obliquityRad = obliquityDeg * kDegToRad;

    const double sinLambda = std::sin(eclipticLonRad);
    const double cosLambda = std::cos(eclipticLonRad);
    const double sinEps = std::sin(obliquityRad);
    const double cosEps = std::cos(obliquityRad);

    // Right ascension and declination
    const double rightAscRad = std::atan2(cosEps * sinLambda, cosLambda);
    const double declRad =
        std::asin(std::clamp(sinEps * sinLambda, -1.0, 1.0));

    // Greenwich Mean Sidereal Time (degrees, IAU 1982)
    const double gmstDeg =
        normalizeDeg360(280.46061837 + 360.98564736629 * n);

    // Subsolar East longitude: LST = GMST + lonE = RA  =>  lonE = RA - GMST
    const double subsolarLatDeg = declRad * kRadToDeg;
    const double subsolarLonDeg =
        wrapDeg180(rightAscRad * kRadToDeg - gmstDeg);

    // Unit sun direction in Earth coordinate frame:
    // +Y = North Pole, +X = 0°N 0°E, -Z = 0°N 90°E
    const double lonRad = subsolarLonDeg * kDegToRad;
    const double cosLat = std::cos(declRad);
    const glm::dvec3 sunDirD{
        cosLat * std::cos(lonRad),
        std::sin(declRad),
        -cosLat * std::sin(lonRad),
    };

    SolarPosition result{};
    result.subsolarLatDeg = subsolarLatDeg;
    result.subsolarLonDeg = subsolarLonDeg;
    result.sunDir = glm::normalize(glm::vec3(sunDirD));
    return result;
}
