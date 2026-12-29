#pragma once

#include <cstdint>
#include <string>
#include <vector>

enum class UnitSystem {
    Metric,
    Imperial,
};

struct HudVertex {
    float x, y;
    float r, g, b, a;
};

struct HudState {
    double metersPerPixel{1000.0};
    double altitudeMeters{14'500'000.0};
    double latDeg{0.0};
    double lonDeg{0.0};
    UnitSystem units{UnitSystem::Metric};
    const char *themeName{"DARK"};
    bool showBoundaries{true};
    bool showRoads{true};
    bool showGrid{true};
    bool showLabels{true};
    float viewportWidth{1280.0f};
    float viewportHeight{720.0f};
};

// Generates 2D triangle vertices (in logical pixel coordinates) for the top scale-bar HUD.
std::vector<HudVertex> buildHudGeometry(const HudState &state);
