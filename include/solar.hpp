#pragma once

#include <glm/vec3.hpp>

#include <cstdint>

struct SolarPosition {
    double subsolarLatDeg;
    double subsolarLonDeg;
    glm::vec3 sunDir;
};

// Computes Earth's subsolar latitude/longitude and unit sun direction vector
// in our Earth coordinate frame (+Y = North Pole, +X = 0°N 0°E, -Z = 0°N 90°E)
// for the given UTC Unix timestamp (seconds since 1970-01-01T00:00:00Z).
SolarPosition computeSolarPositionUTC(int64_t unixTimeSeconds);
