#include "hud.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace {

struct Color {
    float r, g, b, a;
};

void pushRect(std::vector<HudVertex> &verts, float x, float y, float w, float h,
              Color c) {
    const float x1 = x + w;
    const float y1 = y + h;
    verts.push_back({x, y, c.r, c.g, c.b, c.a});
    verts.push_back({x, y1, c.r, c.g, c.b, c.a});
    verts.push_back({x1, y, c.r, c.g, c.b, c.a});
    verts.push_back({x1, y, c.r, c.g, c.b, c.a});
    verts.push_back({x, y1, c.r, c.g, c.b, c.a});
    verts.push_back({x1, y1, c.r, c.g, c.b, c.a});
}

// Compact 5x7 uppercase/digit bitmap font (5 columns x 7 rows, bit 4 = leftmost pixel)
std::array<uint8_t, 7> glyphRows(char ch) {
    if (ch >= 'a' && ch <= 'z') {
        ch = static_cast<char>(ch - 'a' + 'A');
    }
    switch (ch) {
    case '0': return {0x0E, 0x11, 0x13, 0x15, 0x19, 0x11, 0x0E};
    case '1': return {0x04, 0x0C, 0x04, 0x04, 0x04, 0x04, 0x0E};
    case '2': return {0x0E, 0x11, 0x01, 0x02, 0x04, 0x08, 0x1F};
    case '3': return {0x1F, 0x02, 0x04, 0x02, 0x01, 0x11, 0x0E};
    case '4': return {0x02, 0x06, 0x0A, 0x12, 0x1F, 0x02, 0x02};
    case '5': return {0x1F, 0x10, 0x1E, 0x01, 0x01, 0x11, 0x0E};
    case '6': return {0x06, 0x08, 0x10, 0x1E, 0x11, 0x11, 0x0E};
    case '7': return {0x1F, 0x01, 0x02, 0x04, 0x08, 0x08, 0x08};
    case '8': return {0x0E, 0x11, 0x11, 0x0E, 0x11, 0x11, 0x0E};
    case '9': return {0x0E, 0x11, 0x11, 0x0F, 0x01, 0x02, 0x0C};
    case 'A': return {0x0E, 0x11, 0x11, 0x1F, 0x11, 0x11, 0x11};
    case 'B': return {0x1E, 0x11, 0x11, 0x1E, 0x11, 0x11, 0x1E};
    case 'C': return {0x0E, 0x11, 0x10, 0x10, 0x10, 0x11, 0x0E};
    case 'D': return {0x1C, 0x12, 0x11, 0x11, 0x11, 0x12, 0x1C};
    case 'E': return {0x1F, 0x10, 0x10, 0x1E, 0x10, 0x10, 0x1F};
    case 'F': return {0x1F, 0x10, 0x10, 0x1E, 0x10, 0x10, 0x10};
    case 'G': return {0x0E, 0x11, 0x10, 0x17, 0x11, 0x11, 0x0F};
    case 'H': return {0x11, 0x11, 0x11, 0x1F, 0x11, 0x11, 0x11};
    case 'I': return {0x0E, 0x04, 0x04, 0x04, 0x04, 0x04, 0x0E};
    case 'J': return {0x07, 0x02, 0x02, 0x02, 0x12, 0x12, 0x0C};
    case 'K': return {0x11, 0x12, 0x14, 0x18, 0x14, 0x12, 0x11};
    case 'L': return {0x10, 0x10, 0x10, 0x10, 0x10, 0x10, 0x1F};
    case 'M': return {0x11, 0x1B, 0x15, 0x15, 0x11, 0x11, 0x11};
    case 'N': return {0x11, 0x19, 0x15, 0x13, 0x11, 0x11, 0x11};
    case 'O': return {0x0E, 0x11, 0x11, 0x11, 0x11, 0x11, 0x0E};
    case 'P': return {0x1E, 0x11, 0x11, 0x1E, 0x10, 0x10, 0x10};
    case 'Q': return {0x0E, 0x11, 0x11, 0x11, 0x15, 0x12, 0x0D};
    case 'R': return {0x1E, 0x11, 0x11, 0x1E, 0x14, 0x12, 0x11};
    case 'S': return {0x0F, 0x10, 0x10, 0x0E, 0x01, 0x01, 0x1E};
    case 'T': return {0x1F, 0x04, 0x04, 0x04, 0x04, 0x04, 0x04};
    case 'U': return {0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x0E};
    case 'V': return {0x11, 0x11, 0x11, 0x11, 0x11, 0x0A, 0x04};
    case 'W': return {0x11, 0x11, 0x11, 0x15, 0x15, 0x1B, 0x11};
    case 'X': return {0x11, 0x11, 0x0A, 0x04, 0x0A, 0x11, 0x11};
    case 'Y': return {0x11, 0x11, 0x0A, 0x04, 0x04, 0x04, 0x04};
    case 'Z': return {0x1F, 0x01, 0x02, 0x04, 0x08, 0x10, 0x1F};
    case '.': return {0x00, 0x00, 0x00, 0x00, 0x00, 0x0C, 0x0C};
    case ',': return {0x00, 0x00, 0x00, 0x00, 0x04, 0x04, 0x08};
    case ':': return {0x00, 0x0C, 0x0C, 0x00, 0x0C, 0x0C, 0x00};
    case '-': return {0x00, 0x00, 0x00, 0x1F, 0x00, 0x00, 0x00};
    case '[': return {0x0E, 0x08, 0x08, 0x08, 0x08, 0x08, 0x0E};
    case ']': return {0x0E, 0x02, 0x02, 0x02, 0x02, 0x02, 0x0E};
    case '(': return {0x02, 0x04, 0x08, 0x08, 0x08, 0x04, 0x02};
    case ')': return {0x08, 0x04, 0x02, 0x02, 0x02, 0x04, 0x08};
    case '/': return {0x01, 0x02, 0x02, 0x04, 0x08, 0x08, 0x10};
    default:  return {0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00};
    }
}

void pushText(std::vector<HudVertex> &verts, float x, float y, float scale,
              const std::string &text, Color c) {
    float cursorX = x;
    for (char ch : text) {
        const auto rows = glyphRows(ch);
        for (int r = 0; r < 7; ++r) {
            for (int col = 0; col < 5; ++col) {
                if ((rows[r] & (1u << (4 - col))) != 0) {
                    pushRect(verts, cursorX + col * scale, y + r * scale, scale,
                             scale, c);
                }
            }
        }
        cursorX += 6.0f * scale;
    }
}

struct ScaleStep {
    double meters;
    const char *label;
};

constexpr double kFootMeters = 0.3048;
constexpr double kMileMeters = 1609.344;

constexpr ScaleStep kMetricSteps[] = {
    {10.0, "10 M"},
    {20.0, "20 M"},
    {50.0, "50 M"},
    {100.0, "100 M"},
    {200.0, "200 M"},
    {500.0, "500 M"},
    {1'000.0, "1 KM"},
    {2'000.0, "2 KM"},
    {5'000.0, "5 KM"},
    {10'000.0, "10 KM"},
    {20'000.0, "20 KM"},
    {50'000.0, "50 KM"},
    {100'000.0, "100 KM"},
    {200'000.0, "200 KM"},
    {500'000.0, "500 KM"},
    {1'000'000.0, "1000 KM"},
    {2'000'000.0, "2000 KM"},
    {5'000'000.0, "5000 KM"},
    {10'000'000.0, "10000 KM"},
    {12'742'000.0, "12742 KM (EARTH DIA)"},
};

constexpr ScaleStep kImperialSteps[] = {
    {30.0 * kFootMeters, "30 FT"},
    {50.0 * kFootMeters, "50 FT"},
    {100.0 * kFootMeters, "100 FT"},
    {200.0 * kFootMeters, "200 FT"},
    {500.0 * kFootMeters, "500 FT"},
    {1'000.0 * kFootMeters, "1000 FT"},
    {0.5 * kMileMeters, "0.5 MI"},
    {1.0 * kMileMeters, "1 MI"},
    {2.0 * kMileMeters, "2 MI"},
    {5.0 * kMileMeters, "5 MI"},
    {10.0 * kMileMeters, "10 MI"},
    {20.0 * kMileMeters, "20 MI"},
    {50.0 * kMileMeters, "50 MI"},
    {100.0 * kMileMeters, "100 MI"},
    {200.0 * kMileMeters, "200 MI"},
    {500.0 * kMileMeters, "500 MI"},
    {1'000.0 * kMileMeters, "1000 MI"},
    {2'000.0 * kMileMeters, "2000 MI"},
    {5'000.0 * kMileMeters, "5000 MI"},
    {7'917.5 * kMileMeters, "7918 MI (EARTH DIA)"},
};

void pushScaleSegment(std::vector<HudVertex> &verts, float x, float y,
                      float lengthPx, const char *label, Color barColor,
                      Color textColor) {
    constexpr float kLineThickness = 2.0f;
    constexpr float kTickHeight = 8.0f;

    // Horizontal segment + left/right end ticks + midpoint tick
    pushRect(verts, x, y + kTickHeight * 0.5f - kLineThickness * 0.5f,
             lengthPx, kLineThickness, barColor);
    pushRect(verts, x, y, kLineThickness, kTickHeight, barColor);
    pushRect(verts, x + lengthPx - kLineThickness, y, kLineThickness,
             kTickHeight, barColor);
    if (lengthPx >= 48.0f) {
        pushRect(verts, x + lengthPx * 0.5f - 1.0f, y + 2.0f, 1.5f,
                 kTickHeight - 4.0f,
                 {barColor.r, barColor.g, barColor.b, barColor.a * 0.7f});
    }

    pushText(verts, x + lengthPx + 10.0f, y - 2.0f, 1.7f, label, textColor);
}

[[maybe_unused]] std::string formatAltitude(double altitudeMeters, UnitSystem units) {
    char buf[64];
    if (units == UnitSystem::Metric) {
        if (altitudeMeters >= 1000.0) {
            std::snprintf(buf, sizeof(buf), "ALT %.1f KM",
                          altitudeMeters / 1000.0);
        } else {
            std::snprintf(buf, sizeof(buf), "ALT %.0f M", altitudeMeters);
        }
    } else {
        const double miles = altitudeMeters / kMileMeters;
        if (miles >= 1.0) {
            std::snprintf(buf, sizeof(buf), "ALT %.1f MI", miles);
        } else {
            std::snprintf(buf, sizeof(buf), "ALT %.0f FT",
                          altitudeMeters / kFootMeters);
        }
    }
    return buf;
}

} // namespace

std::vector<HudVertex> buildHudGeometry(const HudState &state) {
    std::vector<HudVertex> verts;
    verts.reserve(2048);

    const ScaleStep *steps =
        (state.units == UnitSystem::Metric) ? kMetricSteps : kImperialSteps;
    const size_t stepCount = (state.units == UnitSystem::Metric)
                                 ? std::size(kMetricSteps)
                                 : std::size(kImperialSteps);

    const double maxBarPx = 150.0;

    // Pick the largest round step that fits within maxBarPx
    size_t primaryIdx = 0;
    for (size_t i = 0; i < stepCount; ++i) {
        const double px = steps[i].meters / state.metersPerPixel;
        if (px <= maxBarPx) {
            primaryIdx = i;
        } else {
            break;
        }
    }

    const float primaryPx = static_cast<float>(
        std::clamp(steps[primaryIdx].meters / state.metersPerPixel, 14.0,
                   maxBarPx));

    // Top HUD panel background (compact 2-row strip)
    const float panelX = 16.0f;
    const float panelY = 14.0f;
    const float barX = panelX + 12.0f;
    const char *unitTag =
        (state.units == UnitSystem::Metric) ? "[U] METRIC" : "[U] IMPERIAL";
    const float labelWidthPx =
        static_cast<float>(std::strlen(steps[primaryIdx].label)) * 6.0f * 1.7f;
    const float unitX = barX + primaryPx + 10.0f + labelWidthPx + 18.0f;
    const float row1EndX =
        unitX + static_cast<float>(std::strlen(unitTag)) * 6.0f * 1.35f;

    const float ts = 1.45f;
    const std::string t1 = std::string("[1] ") + state.themeName;
    const float row2EndX =
        barX +
        static_cast<float>(t1.size() + 2 + 7 + 2 + 6 + 2 + 7 + 2 + 7 + 2) *
            6.0f * ts;

    const float panelW =
        std::min(state.viewportWidth - 32.0f,
                 std::max(row1EndX, row2EndX) - panelX + 14.0f);
    const float panelH = 48.0f;

    pushRect(verts, panelX, panelY, panelW, panelH, {0.03f, 0.06f, 0.11f, 0.76f});
    // Subtle top border accent
    pushRect(verts, panelX, panelY, panelW, 1.5f, {0.35f, 0.72f, 0.96f, 0.65f});

    const Color primaryBar{0.92f, 0.96f, 1.0f, 0.95f};
    const Color labelColor{0.92f, 0.96f, 1.0f, 0.95f};
    const Color mutedColor{0.68f, 0.80f, 0.92f, 0.85f};
    const Color activeTag{0.52f, 0.86f, 1.0f, 0.95f};
    const Color dimTag{0.42f, 0.50f, 0.60f, 0.55f};

    // Row 1: primary scale bar + [U] METRIC/IMPERIAL
    pushScaleSegment(verts, barX, panelY + 10.0f, primaryPx,
                     steps[primaryIdx].label, primaryBar, labelColor);
    pushText(verts, unitX, panelY + 10.0f, 1.35f, unitTag, mutedColor);

    // Row 2: theme & live layer toggles
    float tx = barX;
    const float ty = panelY + 28.0f;
    auto pushToggle = [&](const std::string &txt, bool on) {
        pushText(verts, tx, ty, ts, txt, on ? activeTag : dimTag);
        tx += static_cast<float>(txt.size() + 2) * 6.0f * ts;
    };
    pushToggle(std::string("[1] ") + state.themeName, true);
    pushToggle("[2] BDR", state.showBoundaries);
    pushToggle("[3] RD", state.showRoads);
    pushToggle("[4] GRD", state.showGrid);
    pushToggle("[5] LBL", state.showLabels);

    return verts;
}
