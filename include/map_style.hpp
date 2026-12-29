#pragma once

#include <SDL3/SDL.h>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

enum class ThemePreset {
    MeteoDark = 0,
    CartoLight = 1,
    MinimalBorders = 2,
};

struct MapStyle {
    ThemePreset theme{ThemePreset::MeteoDark};
    bool showBoundaries{true};
    bool showRoads{true};
    bool showGrid{true};
    bool showLabels{true};

    void nextTheme() {
        theme = static_cast<ThemePreset>((static_cast<int>(theme) + 1) % 3);
    }

    const char *themeName() const {
        switch (theme) {
        case ThemePreset::MeteoDark: return "DARK";
        case ThemePreset::CartoLight: return "LIGHT";
        case ThemePreset::MinimalBorders: return "MINIMAL";
        }
        return "DARK";
    }

    SDL_FColor landClearColor() const {
        switch (theme) {
        case ThemePreset::MeteoDark: return {0.085f, 0.125f, 0.175f, 1.0f};
        case ThemePreset::CartoLight: return {0.88f, 0.87f, 0.84f, 1.0f};
        case ThemePreset::MinimalBorders: return {0.055f, 0.080f, 0.115f, 1.0f};
        }
        return {0.085f, 0.125f, 0.175f, 1.0f};
    }

    glm::vec3 oceanFallbackColor() const {
        switch (theme) {
        case ThemePreset::MeteoDark: return {0.035f, 0.075f, 0.135f};
        case ThemePreset::CartoLight: return {0.58f, 0.75f, 0.88f};
        case ThemePreset::MinimalBorders: return {0.025f, 0.045f, 0.080f};
        }
        return {0.035f, 0.075f, 0.135f};
    }

    glm::vec3 polarNorthColor() const {
        switch (theme) {
        case ThemePreset::MeteoDark: return {0.06f, 0.11f, 0.18f};
        case ThemePreset::CartoLight: return {0.72f, 0.83f, 0.91f};
        case ThemePreset::MinimalBorders: return {0.035f, 0.060f, 0.100f};
        }
        return {0.06f, 0.11f, 0.18f};
    }

    glm::vec3 polarSouthColor() const {
        switch (theme) {
        case ThemePreset::MeteoDark: return {0.24f, 0.32f, 0.40f};
        case ThemePreset::CartoLight: return {0.93f, 0.95f, 0.97f};
        case ThemePreset::MinimalBorders: return {0.10f, 0.14f, 0.19f};
        }
        return {0.24f, 0.32f, 0.40f};
    }

    glm::vec4 labelTextColor() const {
        if (theme == ThemePreset::CartoLight) {
            return {0.10f, 0.14f, 0.20f, 0.96f};
        }
        return {0.92f, 0.96f, 1.0f, 0.95f};
    }

    glm::vec4 labelHaloColor() const {
        if (theme == ThemePreset::CartoLight) {
            return {0.96f, 0.97f, 0.98f, 0.88f};
        }
        return {0.02f, 0.04f, 0.08f, 0.88f};
    }
};
