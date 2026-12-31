#include "ui_overlay.hpp"
#include "solar_pv_analysis.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <ctime>

#include "imgui.h"
#include "imgui_impl_sdl3.h"
#include "imgui_impl_sdlgpu3.h"

namespace {

// Google Turbo colormap polynomial approximation (t in [0, 1]).
ImU32 sampleTurboColor(float t) {
    t = std::clamp(t, 0.0f, 1.0f);
    const float t2 = t * t;
    const float t3 = t2 * t;
    const float t4 = t2 * t2;
    const float t5 = t4 * t;

    const float r = std::clamp(
        0.13572138f + 4.61539260f * t - 42.66032258f * t2 + 132.13108234f * t3 -
            152.94239396f * t4 + 59.28637943f * t5,
        0.0f, 1.0f);
    const float g = std::clamp(
        0.09140261f + 2.19418839f * t + 4.84296658f * t2 - 14.18503333f * t3 +
            4.27729857f * t4 + 2.82956604f * t5,
        0.0f, 1.0f);
    const float b = std::clamp(
        0.10667330f + 12.64194608f * t - 60.58204836f * t2 + 110.36276771f * t3 -
            89.90310912f * t4 + 27.34824973f * t5,
        0.0f, 1.0f);

    return IM_COL32(static_cast<int>(r * 255.0f + 0.5f), static_cast<int>(g * 255.0f + 0.5f),
                    static_cast<int>(b * 255.0f + 0.5f), 255);
}

ImU32 sampleCloudColor(float t, bool isLightTheme = false) {
    t = std::clamp(t, 0.0f, 1.0f);
    const float bgR = isLightTheme ? 0.58f : 0.09f;
    const float bgG = isLightTheme ? 0.75f : 0.13f;
    const float bgB = isLightTheme ? 0.88f : 0.19f;
    float r = 0.0f, g = 0.0f, b = 0.0f;
    if (t < 0.5f) {
        const float u = t * 2.0f;
        r = 0.38f + (0.72f - 0.38f) * u;
        g = 0.56f + (0.79f - 0.56f) * u;
        b = 0.78f + (0.87f - 0.78f) * u;
    } else {
        const float u = (t - 0.5f) * 2.0f;
        r = 0.72f + (0.96f - 0.72f) * u;
        g = 0.79f + (0.98f - 0.79f) * u;
        b = 0.87f + (1.00f - 0.87f) * u;
    }
    const float s = std::clamp((t - 0.05f) / 0.95f, 0.0f, 1.0f);
    const float smooth = s * s * (3.0f - 2.0f * s);
    const float alpha = std::pow(smooth, 1.15f) * 0.90f;
    const float outR = bgR + (r - bgR) * alpha;
    const float outG = bgG + (g - bgG) * alpha;
    const float outB = bgB + (b - bgB) * alpha;
    return IM_COL32(static_cast<int>(outR * 255.0f + 0.5f),
                    static_cast<int>(outG * 255.0f + 0.5f),
                    static_cast<int>(outB * 255.0f + 0.5f), 255);
}

void drawTurboColorbar(double minVal, double maxVal, const std::string &unit,
                       bool isCloud = false, bool isLightTheme = false) {
    const float barWidth = std::max(180.0f, ImGui::GetContentRegionAvail().x);
    constexpr float kBarHeight = 14.0f;
    constexpr int kSegments = 48;

    const ImVec2 origin = ImGui::GetCursorScreenPos();
    ImDrawList *drawList = ImGui::GetWindowDrawList();

    for (int i = 0; i < kSegments; ++i) {
        const float t0 = static_cast<float>(i) / static_cast<float>(kSegments);
        const float t1 = static_cast<float>(i + 1) / static_cast<float>(kSegments);
        const float x0 = origin.x + t0 * barWidth;
        const float x1 = origin.x + t1 * barWidth;
        const ImU32 c0 = isCloud ? sampleCloudColor(t0, isLightTheme) : sampleTurboColor(t0);
        const ImU32 c1 = isCloud ? sampleCloudColor(t1, isLightTheme) : sampleTurboColor(t1);
        drawList->AddRectFilledMultiColor(ImVec2(x0, origin.y), ImVec2(x1, origin.y + kBarHeight),
                                          c0, c1, c1, c0);
    }

    drawList->AddRect(origin, ImVec2(origin.x + barWidth, origin.y + kBarHeight),
                      IM_COL32(190, 205, 225, 110), 2.0f, 0, 1.0f);

    ImGui::Dummy(ImVec2(barWidth, kBarHeight + 2.0f));

    char minBuf[48];
    char midBuf[48];
    char maxBuf[48];
    const double midVal = 0.5 * (minVal + maxVal);
    if (unit.empty()) {
        std::snprintf(minBuf, sizeof(minBuf), "%.1f", minVal);
        std::snprintf(midBuf, sizeof(midBuf), "%.1f", midVal);
        std::snprintf(maxBuf, sizeof(maxBuf), "%.1f", maxVal);
    } else {
        std::snprintf(minBuf, sizeof(minBuf), "%.1f %s", minVal, unit.c_str());
        std::snprintf(midBuf, sizeof(midBuf), "%.1f %s", midVal, unit.c_str());
        std::snprintf(maxBuf, sizeof(maxBuf), "%.1f %s", maxVal, unit.c_str());
    }

    const float midTextW = ImGui::CalcTextSize(midBuf).x;
    const float maxTextW = ImGui::CalcTextSize(maxBuf).x;
    const float startX = ImGui::GetCursorPosX();

    ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(0.76f, 0.82f, 0.90f, 0.95f));
    ImGui::TextUnformatted(minBuf);
    ImGui::SameLine();
    ImGui::SetCursorPosX(startX + (barWidth - midTextW) * 0.5f);
    ImGui::TextUnformatted(midBuf);
    ImGui::SameLine();
    ImGui::SetCursorPosX(startX + barWidth - maxTextW);
    ImGui::TextUnformatted(maxBuf);
    ImGui::PopStyleColor();
}

void applyDarkGlassStyle() {
    ImGui::StyleColorsDark();
    ImGuiStyle &style = ImGui::GetStyle();
    style.WindowRounding = 8.0f;
    style.ChildRounding = 6.0f;
    style.FrameRounding = 4.0f;
    style.GrabRounding = 4.0f;
    style.PopupRounding = 6.0f;
    style.ScrollbarRounding = 6.0f;
    style.WindowBorderSize = 1.0f;
    style.FrameBorderSize = 0.0f;
    style.WindowPadding = ImVec2(12.0f, 10.0f);
    style.FramePadding = ImVec2(8.0f, 4.0f);
    style.ItemSpacing = ImVec2(8.0f, 6.0f);

    ImVec4 *colors = style.Colors;
    colors[ImGuiCol_WindowBg] = ImVec4(0.07f, 0.09f, 0.12f, 0.86f);
    colors[ImGuiCol_TitleBg] = ImVec4(0.09f, 0.12f, 0.16f, 0.92f);
    colors[ImGuiCol_TitleBgActive] = ImVec4(0.11f, 0.16f, 0.22f, 0.95f);
    colors[ImGuiCol_TitleBgCollapsed] = ImVec4(0.07f, 0.09f, 0.12f, 0.72f);
    colors[ImGuiCol_Border] = ImVec4(0.30f, 0.38f, 0.48f, 0.50f);
    colors[ImGuiCol_FrameBg] = ImVec4(0.14f, 0.18f, 0.24f, 0.85f);
    colors[ImGuiCol_FrameBgHovered] = ImVec4(0.20f, 0.27f, 0.36f, 0.92f);
    colors[ImGuiCol_FrameBgActive] = ImVec4(0.24f, 0.34f, 0.46f, 1.00f);
    colors[ImGuiCol_CheckMark] = ImVec4(0.34f, 0.76f, 0.98f, 1.00f);
    colors[ImGuiCol_SliderGrab] = ImVec4(0.28f, 0.66f, 0.92f, 0.95f);
    colors[ImGuiCol_SliderGrabActive] = ImVec4(0.40f, 0.78f, 1.00f, 1.00f);
    colors[ImGuiCol_Button] = ImVec4(0.17f, 0.40f, 0.62f, 0.88f);
    colors[ImGuiCol_ButtonHovered] = ImVec4(0.23f, 0.52f, 0.78f, 0.96f);
    colors[ImGuiCol_ButtonActive] = ImVec4(0.15f, 0.36f, 0.56f, 1.00f);
    colors[ImGuiCol_Header] = ImVec4(0.18f, 0.36f, 0.54f, 0.80f);
    colors[ImGuiCol_HeaderHovered] = ImVec4(0.24f, 0.48f, 0.70f, 0.90f);
    colors[ImGuiCol_HeaderActive] = ImVec4(0.28f, 0.56f, 0.80f, 1.00f);
    colors[ImGuiCol_Separator] = ImVec4(0.30f, 0.38f, 0.48f, 0.45f);
    colors[ImGuiCol_PlotHistogram] = ImVec4(0.28f, 0.68f, 0.94f, 1.00f);
}

} // namespace

UiOverlay::~UiOverlay() { destroy(); }

bool UiOverlay::init(SDL_GPUDevice *device, SDL_Window *window) {
    if (initialized_) {
        return true;
    }
    if (!device || !window) {
        return false;
    }

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();

    ImGuiIO &io = ImGui::GetIO();
    io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;
    io.IniFilename = nullptr;

    applyDarkGlassStyle();

    if (!ImGui_ImplSDL3_InitForSDLGPU(window)) {
        ImGui::DestroyContext();
        return false;
    }

    ImGui_ImplSDLGPU3_InitInfo gpuInfo{};
    gpuInfo.Device = device;
    gpuInfo.ColorTargetFormat = SDL_GetGPUSwapchainTextureFormat(device, window);
    gpuInfo.MSAASamples = SDL_GPU_SAMPLECOUNT_1;

    if (!ImGui_ImplSDLGPU3_Init(&gpuInfo)) {
        ImGui_ImplSDL3_Shutdown();
        ImGui::DestroyContext();
        return false;
    }

    device_ = device;
    initialized_ = true;
    frameBuilt_ = false;
    drawDataReady_ = false;
    return true;
}

void UiOverlay::destroy() {
    if (!initialized_) {
        return;
    }
    if (device_) {
        SDL_WaitForGPUIdle(device_);
    }
    ImGui_ImplSDLGPU3_Shutdown();
    ImGui_ImplSDL3_Shutdown();
    ImGui::DestroyContext();

    device_ = nullptr;
    initialized_ = false;
    frameBuilt_ = false;
    drawDataReady_ = false;
}

void UiOverlay::processEvent(const SDL_Event &event) {
    if (!initialized_) {
        return;
    }
    ImGui_ImplSDL3_ProcessEvent(&event);
}

bool UiOverlay::wantCaptureMouse() const {
    if (!initialized_) {
        return false;
    }
    return ImGui::GetIO().WantCaptureMouse;
}

bool UiOverlay::wantCaptureKeyboard() const {
    if (!initialized_) {
        return false;
    }
    return ImGui::GetIO().WantCaptureKeyboard;
}

void UiOverlay::buildFrame(UiControlState &controls, InspectorState &inspector,
                           SolarAnalysisState &solar,
                           ExportWindowState &exportWin,
                           ClosePromptState *closePrompt) {
    if (!initialized_) {
        return;
    }

    controls.requestRefreshData = false;
    controls.paramsChanged = false;
    // Note: controls.datasetChanged is cleared by main.cpp after handling
    // both keyboard [V] shortcuts and UI combo selections.
    inspector.requestBrowseExportDir = false;
    inspector.requestExport = false;

    ImGui_ImplSDLGPU3_NewFrame();
    ImGui_ImplSDL3_NewFrame();
    ImGui::NewFrame();

    const ImGuiIO &io = ImGui::GetIO();
    const float displayW = std::max(io.DisplaySize.x, 320.0f);
    const float displayH = std::max(io.DisplaySize.y, 240.0f);

    // -------------------------------------------------------------------------
    // Top-Center: Address Search Bar
    // -------------------------------------------------------------------------
    {
        if (displayW > 760.0f) {
            ImGui::SetNextWindowPos(
                ImVec2(std::max(displayW * 0.5f - 180.0f, 400.0f), 14.0f),
                ImGuiCond_Always, ImVec2(0.0f, 0.0f));
        } else {
            ImGui::SetNextWindowPos(ImVec2(displayW * 0.5f, 14.0f),
                                    ImGuiCond_Always, ImVec2(0.5f, 0.0f));
        }
        ImGui::SetNextWindowSizeConstraints(ImVec2(360.0f, 0.0f), ImVec2(480.0f, 280.0f));
        ImGui::SetNextWindowBgAlpha(0.86f);
        constexpr ImGuiWindowFlags kSearchFlags =
            ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_AlwaysAutoResize |
            ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoMove;
        if (ImGui::Begin("##SearchBar", nullptr, kSearchFlags)) {
            const float goW =
                ImGui::CalcTextSize("Go").x + ImGui::GetStyle().FramePadding.x * 2.0f + 8.0f;
            ImGui::SetNextItemWidth(
                std::max(220.0f, ImGui::GetContentRegionAvail().x - goW - 8.0f));
            if (ImGui::InputTextWithHint("##SearchInput",
                                         "Search address, city, or lat, lon...",
                                         controls.search.query, sizeof(controls.search.query),
                                         ImGuiInputTextFlags_EnterReturnsTrue)) {
                controls.search.requestSearch = true;
            }
            ImGui::SameLine();
            ImGui::BeginDisabled(controls.search.searching);
            if (ImGui::Button("Go", ImVec2(goW, 0.0f))) {
                controls.search.requestSearch = true;
            }
            ImGui::EndDisabled();

            if (!controls.search.status.empty()) {
                ImGui::TextDisabled("%s", controls.search.status.c_str());
            }
            if (!controls.search.results.empty()) {
                ImGui::Separator();
                for (int i = 0; i < static_cast<int>(controls.search.results.size()); ++i) {
                    const auto &r = controls.search.results[i];
                    if (ImGui::Selectable(r.displayName.c_str(), false)) {
                        controls.search.selectedResultIndex = i;
                    }
                }
            }
        }
        ImGui::End();
    }

    // -------------------------------------------------------------------------
    // Top-Left: Vector Compass Rose + Coordinates/Altitude
    // -------------------------------------------------------------------------
    {
        ImGui::SetNextWindowPos(ImVec2(16.0f, 72.0f), ImGuiCond_Always, ImVec2(0.0f, 0.0f));
        ImGui::SetNextWindowBgAlpha(0.78f);
        constexpr ImGuiWindowFlags kCompassFlags =
            ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_AlwaysAutoResize |
            ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoMove;
        if (ImGui::Begin("##Compass", nullptr, kCompassFlags)) {
            const float radius = 32.0f;
            const float pad = 22.0f;
            const float dialH = (radius + pad) * 2.0f;
            const float availW = ImGui::GetContentRegionAvail().x;
            const ImVec2 p0 = ImGui::GetCursorScreenPos();
            const ImVec2 center(p0.x + availW * 0.5f, p0.y + dialH * 0.5f);
            if (ImGui::InvisibleButton("##CompassBtn", ImVec2(std::max(availW, dialH), dialH))) {
                controls.requestResetCamera = true;
            }
            if (ImGui::IsItemHovered()) {
                ImGui::SetTooltip("Click to reset camera\nSun: Az %.0f° | Elev %+.1f° (%s)",
                                  controls.sunAzDeg, controls.sunElevDeg,
                                  controls.sunElevDeg > 0.0 ? "Day" : "Night");
            }
            ImDrawList *dl = ImGui::GetWindowDrawList();
            dl->AddCircleFilled(center, radius, IM_COL32(15, 23, 42, 210), 48);
            dl->AddCircle(center, radius, IM_COL32(148, 163, 184, 150), 48, 1.5f);

            constexpr float kPi = 3.14159265358979323846f;
            for (int i = 0; i < 24; ++i) {
                const float ang = (static_cast<float>(i) / 24.0f) * 2.0f * kPi - kPi * 0.5f;
                const bool major = (i % 6 == 0);
                const float rIn = radius - 4.0f;
                const float rOut = radius;
                dl->AddLine(
                    ImVec2(center.x + std::cos(ang) * rIn, center.y + std::sin(ang) * rIn),
                    ImVec2(center.x + std::cos(ang) * rOut, center.y + std::sin(ang) * rOut),
                    major ? IM_COL32(226, 232, 240, 220) : IM_COL32(148, 163, 184, 130),
                    major ? 1.5f : 1.0f);
            }

            // 4-point compass rose needle (N/S = 22px, E/W = 18px)
            const float nLen = 22.0f;
            const float ewLen = 18.0f;
            const float wLen = 4.5f;
            dl->AddTriangleFilled(ImVec2(center.x, center.y - nLen),
                                  ImVec2(center.x - wLen, center.y),
                                  ImVec2(center.x + wLen, center.y),
                                  IM_COL32(230, 57, 70, 240));
            dl->AddTriangleFilled(ImVec2(center.x, center.y + nLen),
                                  ImVec2(center.x - wLen, center.y),
                                  ImVec2(center.x + wLen, center.y),
                                  IM_COL32(148, 163, 184, 200));
            dl->AddTriangleFilled(ImVec2(center.x + ewLen, center.y),
                                  ImVec2(center.x, center.y - wLen),
                                  ImVec2(center.x, center.y + wLen),
                                  IM_COL32(203, 213, 225, 180));
            dl->AddTriangleFilled(ImVec2(center.x - ewLen, center.y),
                                  ImVec2(center.x, center.y - wLen),
                                  ImVec2(center.x, center.y + wLen),
                                  IM_COL32(203, 213, 225, 180));
            dl->AddCircleFilled(center, 2.5f, IM_COL32(248, 250, 252, 255));

            // Cardinal letters cleanly OUTSIDE the circle at r + 10px
            const float lblR = radius + 10.0f;
            dl->AddText(ImVec2(center.x - 4.0f, center.y - lblR - 6.0f),
                        IM_COL32(230, 57, 70, 255), "N");
            dl->AddText(ImVec2(center.x - 3.5f, center.y + lblR - 6.0f),
                        IM_COL32(203, 213, 225, 220), "S");
            dl->AddText(ImVec2(center.x + lblR - 3.5f, center.y - 6.5f),
                        IM_COL32(203, 213, 225, 220), "E");
            dl->AddText(ImVec2(center.x - lblR - 4.5f, center.y - 6.5f),
                        IM_COL32(203, 213, 225, 220), "W");

            // Site Reference System ticks when Solar Analysis is open
            if (solar.open && solar.houseFrameEnabled) {
                const float hNorth = static_cast<float>(
                    pv::normalizeHouseNorthAzimuth(solar.housePrimaryAzDeg));
                // k: 0=N, 1=E, 2=S, 3=W; selectedRefSide: 1=S, 2=E, 3=W, 4=N
                const int activeK = (solar.selectedRefSide == 1) ? 2
                                  : (solar.selectedRefSide == 2) ? 1
                                  : (solar.selectedRefSide == 3) ? 3
                                  : (solar.selectedRefSide == 4) ? 0
                                                                 : -1;
                for (int k = 0; k < 4; ++k) {
                    const float haz = std::fmod(hNorth + k * 90.0f, 360.0f);
                    const float hrad = (haz - 90.0f) * (kPi / 180.0f);
                    const ImVec2 p0(center.x + std::cos(hrad) * (radius - 6.0f),
                                    center.y + std::sin(hrad) * (radius - 6.0f));
                    const ImVec2 p1(center.x + std::cos(hrad) * (radius + 3.0f),
                                    center.y + std::sin(hrad) * (radius + 3.0f));
                    const ImU32 tickCol = (k == activeK) ? IM_COL32(245, 158, 11, 245)
                                                         : IM_COL32(20, 184, 166, 220);
                    dl->AddLine(p0, p1, tickCol, (k == activeK) ? 2.5f : 2.0f);
                }
            }

            // Daily solar arc + live sun rays / orb
            if (controls.hasSunArc) {
                const double refLat = solar.open ? solar.latDeg : controls.camLatDeg;
                const float noonAz = (refLat >= 0.0) ? 180.0f : 0.0f;
                float a0 = static_cast<float>(controls.sunArcStartAzDeg);
                float a1 = static_cast<float>(controls.sunArcEndAzDeg);
                if (noonAz == 0.0f) {
                    // Southern Hemisphere: sweep through 0 deg (North)
                    if (a0 > 180.0f) a0 -= 360.0f;
                    if (a1 < 180.0f) a1 += 360.0f;
                    if (a0 > a1) std::swap(a0, a1);
                } else {
                    if (a0 > a1) std::swap(a0, a1);
                }
                const int segs = 24;
                const float arcR = radius - 2.0f;
                for (int s = 0; s < segs; ++s) {
                    const float t0 = static_cast<float>(s) / segs;
                    const float t1 = static_cast<float>(s + 1) / segs;
                    const float rad0 = (a0 + (a1 - a0) * t0 - 90.0f) * (kPi / 180.0f);
                    const float rad1 = (a0 + (a1 - a0) * t1 - 90.0f) * (kPi / 180.0f);
                    dl->AddLine(
                        ImVec2(center.x + std::cos(rad0) * arcR, center.y + std::sin(rad0) * arcR),
                        ImVec2(center.x + std::cos(rad1) * arcR, center.y + std::sin(rad1) * arcR),
                        IM_COL32(251, 191, 36, 110), 2.5f);
                }
            }
            {
                const float sunRad = static_cast<float>(controls.sunAzDeg) * (kPi / 180.0f);
                const ImVec2 sunDir(std::sin(sunRad), -std::cos(sunRad));
                const ImVec2 perp(-sunDir.y, sunDir.x);
                const ImVec2 sunPos(center.x + sunDir.x * radius, center.y + sunDir.y * radius);
                if (controls.sunElevDeg > 0.0) {
                    for (float off : {-4.0f, 0.0f, 4.0f}) {
                        const ImVec2 rStart(center.x + sunDir.x * (radius - 2.0f) + perp.x * off,
                                            center.y + sunDir.y * (radius - 2.0f) + perp.y * off);
                        const ImVec2 rEnd(center.x + sunDir.x * (radius - 12.0f) + perp.x * off,
                                          center.y + sunDir.y * (radius - 12.0f) + perp.y * off);
                        dl->AddLine(rStart, rEnd, IM_COL32(253, 224, 71, 225), 1.4f);
                    }
                    // Tiny chevron on center ray pointing inward
                    const ImVec2 tip(center.x + sunDir.x * (radius - 12.0f),
                                     center.y + sunDir.y * (radius - 12.0f));
                    dl->AddTriangleFilled(
                        tip,
                        ImVec2(tip.x + sunDir.x * 3.5f + perp.x * 2.5f,
                               tip.y + sunDir.y * 3.5f + perp.y * 2.5f),
                        ImVec2(tip.x + sunDir.x * 3.5f - perp.x * 2.5f,
                               tip.y + sunDir.y * 3.5f - perp.y * 2.5f),
                        IM_COL32(253, 224, 71, 240));
                    dl->AddCircleFilled(sunPos, 6.5f, IM_COL32(245, 158, 11, 80));
                    dl->AddCircleFilled(sunPos, 3.5f, IM_COL32(253, 224, 71, 255));
                } else {
                    dl->AddCircle(sunPos, 3.5f, IM_COL32(245, 158, 11, 140), 16, 1.5f);
                }
            }

            // Two centered lines below the dial: coords + altitude
            const char latHem = controls.camLatDeg >= 0.0 ? 'N' : 'S';
            const char lonHem = controls.camLonDeg >= 0.0 ? 'E' : 'W';
            char coordBuf[64], altBuf[32];
            std::snprintf(coordBuf, sizeof(coordBuf), "%.4f°%c, %.4f°%c",
                          std::fabs(controls.camLatDeg), latHem,
                          std::fabs(controls.camLonDeg), lonHem);
            if (controls.camAltM >= 1000.0) {
                std::snprintf(altBuf, sizeof(altBuf), "Alt: %.1f km", controls.camAltM * 0.001);
            } else {
                std::snprintf(altBuf, sizeof(altBuf), "Alt: %.0f m", controls.camAltM);
            }
            const float winW = ImGui::GetWindowSize().x;
            ImGui::SetCursorPosX(std::max(4.0f, (winW - ImGui::CalcTextSize(coordBuf).x) * 0.5f));
            ImGui::TextUnformatted(coordBuf);
            ImGui::SetCursorPosX(std::max(4.0f, (winW - ImGui::CalcTextSize(altBuf).x) * 0.5f));
            ImGui::TextDisabled("%s", altBuf);
        }
        ImGui::End();
    }

    // -------------------------------------------------------------------------
    // Bottom-left: Data & Kriging panel
    // -------------------------------------------------------------------------
    ImGui::SetNextWindowPos(ImVec2(16.0f, displayH - 16.0f), ImGuiCond_FirstUseEver,
                            ImVec2(0.0f, 1.0f));
    ImGui::SetNextWindowSizeConstraints(ImVec2(310.0f, 0.0f), ImVec2(420.0f, displayH - 48.0f));
    ImGui::SetNextWindowBgAlpha(0.86f);

    constexpr ImGuiWindowFlags kPanelFlags =
        ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoSavedSettings;

    if (ImGui::Begin("Data & Kriging", nullptr, kPanelFlags)) {
        if (!controls.datasetNames.empty()) {
            const int count = static_cast<int>(controls.datasetNames.size());
            controls.activeDatasetIndex = std::clamp(controls.activeDatasetIndex, 0, count - 1);
            const float availW = ImGui::GetContentRegionAvail().x;
            const int activeIdx =
                std::clamp(controls.activeDatasetIndex, 0, count - 1);
            const char *previewLabel =
                (activeIdx < static_cast<int>(controls.datasetNames.size()))
                    ? controls.datasetNames[activeIdx].c_str()
                    : "Select Dataset";
            ImGui::SetNextItemWidth(-1.0f);
            if (ImGui::BeginCombo("##DatasetCombo", previewLabel)) {
                for (int i = 0; i < count; ++i) {
                    const bool isSelected = (i == activeIdx);
                    const char *itemLabel = controls.datasetNames[i].c_str();
                    if (ImGui::Selectable(itemLabel, isSelected)) {
                        if (!isSelected) {
                            controls.activeDatasetIndex = i;
                            controls.datasetChanged = true;
                        }
                    }
                    if (isSelected) {
                        ImGui::SetItemDefaultFocus();
                    }
                }
                ImGui::EndCombo();
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                ImGui::SetTooltip("Switch active layer ([V] to cycle)");
            }
            if (!controls.useSensorData) {
                ImGui::TextColored(ImVec4(0.68f, 0.78f, 0.88f, 0.95f),
                                   "Baseline only - Ready");
            } else {
                switch (controls.syncPhase) {
                case SyncPhase::Syncing:
                    if (controls.stationCount > 0) {
                        ImGui::TextColored(ImVec4(0.96f, 0.74f, 0.28f, 0.95f),
                                           "Syncing — %d stations...",
                                           controls.stationCount);
                    } else {
                        ImGui::TextColored(ImVec4(0.96f, 0.74f, 0.28f, 0.95f),
                                           "Syncing stations...");
                    }
                    break;
                case SyncPhase::OfflineCached:
                    ImGui::TextColored(ImVec4(0.92f, 0.56f, 0.24f, 0.95f),
                                       "Offline — %d cached stations",
                                       controls.stationCount);
                    break;
                case SyncPhase::OfflineEmpty:
                    ImGui::TextColored(ImVec4(0.92f, 0.36f, 0.32f, 0.95f),
                                       "Offline — no cached stations");
                    break;
                case SyncPhase::Ready:
                default:
                    if (controls.isCloudDataset) {
                        ImGui::TextColored(ImVec4(0.36f, 0.84f, 0.52f, 0.95f),
                                           "Open-Meteo 3-Layer NWP — Ready");
                    } else {
                        ImGui::TextColored(ImVec4(0.36f, 0.84f, 0.52f, 0.95f),
                                           "Loaded %d stations — Ready",
                                           controls.stationCount);
                    }
                    break;
                }
            }
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_DelayShort)) {
                ImGui::BeginTooltip();
                if (!controls.baselineInfo.empty()) {
                    ImGui::TextUnformatted(controls.baselineInfo.c_str());
                }
                if (!controls.sourceBreakdown.empty()) {
                    ImGui::TextUnformatted(controls.sourceBreakdown.c_str());
                }
                if (!controls.datasetStatus.empty() &&
                    controls.datasetStatus != "Ready" &&
                    controls.datasetStatus != "Ready (viewport refined)") {
                    ImGui::TextUnformatted(controls.datasetStatus.c_str());
                }
                if (controls.syncPhase == SyncPhase::OfflineCached ||
                    controls.syncPhase == SyncPhase::OfflineEmpty) {
                    ImGui::TextDisabled("Offline — auto-retrying every 6s");
                } else if (controls.lastLiveSyncSec > 0) {
                    const int64_t ageSec = std::max<int64_t>(
                        0, static_cast<int64_t>(std::time(nullptr)) -
                               controls.lastLiveSyncSec);
                    if (ageSec < 60) {
                        ImGui::TextDisabled("Live sync %llds ago",
                                            static_cast<long long>(ageSec));
                    } else {
                        ImGui::TextDisabled("Live sync %lldm ago",
                                            static_cast<long long>(ageSec / 60));
                    }
                }
                ImGui::EndTooltip();
            }
        } else {
            ImGui::Text("%s", controls.datasetName.c_str());
            ImGui::SameLine();
            if (controls.useSensorData) {
                ImGui::TextDisabled("(%d stations)", controls.stationCount);
            } else {
                ImGui::TextDisabled("(Baseline Only)");
            }
        }
        if (controls.computingGlobal || controls.computingLocal) {
            ImGui::TextColored(
                ImVec4(0.96f, 0.74f, 0.28f, 0.95f), "%s",
                controls.computingGlobal ? "Computing global Kriging grid..."
                                         : "Refining local viewport patch...");
        }

        ImGui::Spacing();
        drawTurboColorbar(controls.minVal, controls.maxVal, controls.datasetUnit,
                          controls.isCloudDataset, controls.isLightTheme);

        ImGui::Separator();
        ImGui::Checkbox("Show Data Overlay", &controls.showDataOverlay);
        if (ImGui::Checkbox("Use Ground Sensors", &controls.useSensorData)) {
            controls.paramsChanged = true;
        }
        ImGui::Checkbox("Uncertainty Fade", &controls.showUncertaintyFade);
        ImGui::Checkbox("Show Stations", &controls.showStations);
        ImGui::Checkbox("Auto Contrast", &controls.autoContrast);
        if (!controls.autoContrast) {
            ImGui::PushItemWidth(110.0f);
            if (ImGui::DragScalar("Min", ImGuiDataType_Double, &controls.minVal, 0.5f, nullptr,
                                  nullptr, "%.2f")) {
                controls.minVal = std::min(controls.minVal, controls.maxVal - 1e-3);
            }
            ImGui::SameLine();
            if (ImGui::DragScalar("Max", ImGuiDataType_Double, &controls.maxVal, 0.5f, nullptr,
                                  nullptr, "%.2f")) {
                controls.maxVal = std::max(controls.maxVal, controls.minVal + 1e-3);
            }
            ImGui::PopItemWidth();
        }
        if (controls.isSolarDataset) {
            if (ImGui::Checkbox("Terrain-Tilted POA", &controls.solarTerrainTilted)) {
                controls.paramsChanged = true;
            }
            if (ImGui::Checkbox("Use Cloud Baseline", &controls.solarUseCloudBaseline)) {
                controls.paramsChanged = true;
            }
        }
        if (controls.isCloudDataset) {
            static constexpr const char *kCloudLayers[4] = {"Total", "Low", "Mid", "High"};
            const float availW = ImGui::GetContentRegionAvail().x;
            const float spacing = ImGui::GetStyle().ItemSpacing.x;
            const float btnW = std::max(44.0f, (availW - spacing * 3.0f) / 4.0f);
            for (int l = 0; l < 4; ++l) {
                if (l > 0) ImGui::SameLine();
                const bool sel = (controls.cloudLayerMode == l);
                if (sel) {
                    ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.18f, 0.52f, 0.86f, 1.0f));
                }
                if (ImGui::Button(kCloudLayers[l], ImVec2(btnW, 0.0f))) {
                    if (!sel) {
                        controls.cloudLayerMode = l;
                        controls.paramsChanged = true;
                    }
                }
                if (sel) {
                    ImGui::PopStyleColor();
                }
            }
        }
        if (controls.isWindDataset) {
            if (ImGui::Checkbox("100m Hub Height", &controls.windHubHeight100m)) {
                controls.paramsChanged = true;
            }
        }

        ImGui::Spacing();
        if (ImGui::Button("Refresh Data", ImVec2(-1.0f, 0.0f))) {
            controls.requestRefreshData = true;
        }
    }
    ImGui::End();

    // -------------------------------------------------------------------------
    // Bottom-right: Compact Kriging Hyperparameters (LOOCV) window
    // -------------------------------------------------------------------------
    {
        ImGui::SetNextWindowPos(ImVec2(displayW - 16.0f, displayH - 16.0f),
                                ImGuiCond_FirstUseEver, ImVec2(1.0f, 1.0f));
        ImGui::SetNextWindowSizeConstraints(ImVec2(240.0f, 0.0f),
                                            ImVec2(320.0f, 240.0f));
        ImGui::SetNextWindowBgAlpha(0.84f);
        if (ImGui::Begin("Kriging Hyperparams (LOOCV)", nullptr, kPanelFlags)) {
            if (!controls.useSensorData) {
                ImGui::TextDisabled("Mode: Baseline Only (L0)");
            } else {
                ImGui::Text("Mode: Ordinary Kriging (Matern-3/2)");
                const double sigmaF =
                    std::sqrt(std::max(0.0, static_cast<double>(controls.sill)));
                const double sigmaN =
                    std::sqrt(std::max(0.0, static_cast<double>(controls.nugget)));
                const double snr = (sigmaN > 1e-6) ? (sigmaF / sigmaN) : 0.0;
                ImGui::Text("Length scale l: %.1f km | tau: %.1f h",
                            controls.rangeKm, controls.timeRangeHours);
                if (controls.isSolarDataset) {
                    ImGui::Text("Signal sigma_f: %.3f kt (sill %.4f)", sigmaF,
                                controls.sill);
                    ImGui::Text("Nugget sigma_n: %.3f kt (nug %.4f)", sigmaN,
                                controls.nugget);
                } else {
                    const char *u = controls.datasetUnit.c_str();
                    ImGui::Text("Signal sigma_f: %.2f %s (sill %.2f)", sigmaF,
                                u, controls.sill);
                    ImGui::Text("Nugget sigma_n: %.2f %s (nug %.3f)", sigmaN,
                                u, controls.nugget);
                }
                ImGui::TextDisabled("SNR: %.2f  (auto-fitted via LOOCV)", snr);
            }
        }
        ImGui::End();
    }

    // -------------------------------------------------------------------------
    // Top-right: Point Inspector & Spatio-Temporal Export panel
    // -------------------------------------------------------------------------
    if (inspector.open) {
        ImGui::SetNextWindowPos(ImVec2(displayW - 16.0f, 52.0f), ImGuiCond_FirstUseEver,
                                ImVec2(1.0f, 0.0f));
        ImGui::SetNextWindowSizeConstraints(ImVec2(320.0f, 0.0f),
                                            ImVec2(440.0f, std::max(260.0f, displayH - 185.0f)));
        ImGui::SetNextWindowBgAlpha(0.88f);

        if (ImGui::Begin("Point Inspector", &inspector.open, kPanelFlags)) {
            const char latHem = inspector.latDeg >= 0.0 ? 'N' : 'S';
            const char lonHem = inspector.lonDeg >= 0.0 ? 'E' : 'W';
            ImGui::Text("Location: %.4f%c, %.4f%c", std::fabs(inspector.latDeg), latHem,
                        std::fabs(inspector.lonDeg), lonHem);
            ImGui::TextDisabled("Elevation: %.0f m", inspector.elevationM);

            ImGui::Separator();
            if (inspector.refining) {
                ImGui::ProgressBar(
                    std::clamp(inspector.refineProgress, 0.0f, 1.0f),
                    ImVec2(-1.0f, 0.0f),
                    inspector.refineStatus.empty()
                        ? "Refining..."
                        : inspector.refineStatus.c_str());
                ImGui::TextColored(ImVec4(0.96f, 0.76f, 0.28f, 0.95f),
                                   "Coarse preview (refining...)");
            } else if (inspector.refinedHighPrecision) {
                ImGui::TextColored(ImVec4(0.32f, 0.88f, 0.62f, 0.95f),
                                   "High-precision local estimate");
            }
            if (inspector.valid) {
                const char *unit = controls.datasetUnit.c_str();
                if (controls.isCloudDataset) {
                    ImGui::TextColored(ImVec4(0.65f, 0.88f, 1.00f, 1.00f),
                                       "Cloud Density: %.1f %%", inspector.mean);
                    if (inspector.hasCloudInfo) {
                        ImGui::Text("Total: %.0f%%  (L: %.0f%%  M: %.0f%%  H: %.0f%%)",
                                    inspector.cloudTotalPct, inspector.cloudLowPct,
                                    inspector.cloudMidPct, inspector.cloudHighPct);
                        ImGui::Text("Solar Transmittance: %.2f",
                                    inspector.cloudTransmittance);
                    }
                } else {
                    ImGui::TextColored(ImVec4(0.45f, 0.84f, 1.00f, 1.00f),
                                       "Estimate: %.2f +/- %.2f %s", inspector.mean, inspector.stdDev,
                                       unit);
                    ImGui::Text("95%% CI: [%.2f, %.2f] %s", inspector.ci95Low, inspector.ci95High,
                                unit);
                    ImGui::Text("Local Lapse Rate: %.2f %s/km", inspector.localLapsePerKm, unit);
                    ImGui::Text("Nearest Station: %.1f km (%d used)", inspector.nearestKm,
                                inspector.stationsUsed);
                    if (controls.isSolarDataset && inspector.hasCloudInfo) {
                        ImGui::TextDisabled("Clouds: %.0f%% (L:%.0f%% M:%.0f%% H:%.0f%%) | T=%.2f",
                                            inspector.cloudTotalPct, inspector.cloudLowPct,
                                            inspector.cloudMidPct, inspector.cloudHighPct,
                                            inspector.cloudTransmittance);
                    }
                    if (!inspector.selectedStationInfo.empty()) {
                        ImGui::TextWrapped("%s", inspector.selectedStationInfo.c_str());
                    }
                }
            } else {
                ImGui::TextDisabled("No valid kriging estimate at this point.");
            }

            if (!inspector.previewValues.empty()) {
                ImGui::Spacing();
                const char *plotLabel = inspector.previewLabel.empty()
                                            ? "##Preview"
                                            : inspector.previewLabel.c_str();
                ImGui::PlotLines(plotLabel, inspector.previewValues.data(),
                                 static_cast<int>(inspector.previewValues.size()), 0, nullptr,
                                 FLT_MAX, FLT_MAX, ImVec2(-1.0f, 64.0f));
            }

            ImGui::Separator();
            if (exportWin.running) {
                ImGui::TextColored(ImVec4(0.45f, 0.84f, 1.00f, 0.95f),
                                   "Export running: %.0f%%",
                                   std::clamp(exportWin.progress, 0.0f, 1.0f) *
                                       100.0f);
            } else if (solar.running) {
                ImGui::TextColored(ImVec4(0.96f, 0.76f, 0.28f, 0.95f),
                                   "Solar Analysis running: %.0f%%",
                                   std::clamp(solar.progress, 0.0f, 1.0f) *
                                       100.0f);
            }

            ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.15f, 0.45f, 0.85f, 1.0f));
            ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.22f, 0.54f, 0.95f, 1.0f));
            if (ImGui::Button("Analysis...", ImVec2(-1.0f, 32.0f))) {
                ImGui::OpenPopup("##InspectorAnalysisPopup");
            }
            ImGui::PopStyleColor(2);

            if (ImGui::BeginPopup("##InspectorAnalysisPopup")) {
                if (ImGui::MenuItem("Solar Analysis...")) {
                    inspector.requestOpenSolarAnalysis = true;
                }
                if (ImGui::MenuItem("Export Data & Report...")) {
                    inspector.requestOpenExportWindow = true;
                }
                ImGui::EndPopup();
            }
        }
        ImGui::End();
    }

    // -------------------------------------------------------------------------
    // Solar Analysis Configuration Window
    // -------------------------------------------------------------------------
    if (solar.open) {
        ImGui::SetNextWindowSize(ImVec2(480.0f, 620.0f), ImGuiCond_FirstUseEver);
        ImGui::SetNextWindowBgAlpha(0.92f);
        if (ImGui::Begin("Solar Analysis Configuration", &solar.open,
                         ImGuiWindowFlags_NoSavedSettings)) {
            const char latHem = solar.latDeg >= 0.0 ? 'N' : 'S';
            const char lonHem = solar.lonDeg >= 0.0 ? 'E' : 'W';
            ImGui::Text("Site: %.4f%c, %.4f%c (Elev: %.0f m)", std::fabs(solar.latDeg), latHem,
                        std::fabs(solar.lonDeg), lonHem, solar.elevationM);
            ImGui::SameLine();
            if (ImGui::SmallButton("Reset to Defaults")) {
                solar.requestResetDefaults = true;
            }

            ImGui::Separator();
            ImGui::BeginDisabled(solar.running);

            if (ImGui::CollapsingHeader("Time Window & Data", ImGuiTreeNodeFlags_DefaultOpen)) {
                ImGui::Checkbox("ERA5 MCP Long-Term Extension", &solar.mcpEnabled);
                if (solar.mcpEnabled) {
                    ImGui::SetNextItemWidth(100.0f);
                    ImGui::DragInt("Ground Kriging (yr)", &solar.mcpGroundYears, 0.1f, 0, 5, "%d yr");
                    solar.mcpGroundYears = std::clamp(solar.mcpGroundYears, 0, 5);
                    ImGui::SameLine();
                    ImGui::SetNextItemWidth(100.0f);
                    ImGui::DragInt("ERA5 Archive (yr)", &solar.mcpEra5Years, 0.2f, 0, 30, "%d yr");
                    solar.mcpEra5Years = std::clamp(solar.mcpEra5Years, 0, 30);
                    if (solar.mcpGroundYears > 0 && solar.mcpEra5Years > 0) {
                        ImGui::TextDisabled("%d-yr Ground Kriging -> %d-yr calibrated ERA5 (MCP)",
                                            solar.mcpGroundYears, solar.mcpEra5Years);
                    } else if (solar.mcpGroundYears == 0 && solar.mcpEra5Years > 0) {
                        ImGui::TextDisabled("0-yr Ground -> %d-yr pure ERA5 archive", solar.mcpEra5Years);
                    } else if (solar.mcpGroundYears > 0 && solar.mcpEra5Years == 0) {
                        ImGui::TextDisabled("%d-yr pure Ground Kriging (ERA5 off)", solar.mcpGroundYears);
                    } else {
                        ImGui::TextColored(ImVec4(0.85f, 0.47f, 0.02f, 1.0f),
                                           "Both 0 yr -> using Time Window / clear-sky baseline");
                    }
                }
                if (!solar.mcpEnabled || (solar.mcpGroundYears == 0 && solar.mcpEra5Years == 0)) {
                    static constexpr const char *kPresets[] = {
                        "Past 1 Month", "Past 3 Months", "Past 6 Months",
                        "Past 1 Year",  "Past 2 Years",  "Past 10 Years", "Custom Dates"};
                    ImGui::Combo("Time Window", &solar.timePresetIndex, kPresets, 7);
                    if (solar.timePresetIndex == 6) {
                        ImGui::InputText("Start Date", solar.startDate, sizeof(solar.startDate));
                        ImGui::InputText("End Date", solar.endDate, sizeof(solar.endDate));
                    }
                    if (!solar.mcpEnabled) {
                        ImGui::Checkbox("Use Ground Sensors", &solar.useGroundSensors);
                    }
                }
                static constexpr const char *kStepLabels[] = {"15m", "30m", "1h", "6h", "1d"};
                solar.stepIndex = std::clamp(solar.stepIndex, 0, 4);
                ImGui::Combo("Step", &solar.stepIndex, kStepLabels, 5);
            }

            if (ImGui::CollapsingHeader("Site Reference System & Array", ImGuiTreeNodeFlags_DefaultOpen)) {
                if (solar.houseFrameAlignMode) {
                    ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.05f, 0.58f, 0.53f, 1.0f));
                    if (ImGui::Button("Done Aligning (Esc)")) {
                        solar.houseFrameAlignMode = false;
                        solar.houseDragMode = 0;
                    }
                    ImGui::PopStyleColor();
                } else {
                    if (ImGui::Button("Align Site Reference on Map")) {
                        solar.houseFrameAlignMode = true;
                        solar.houseFrameEnabled = true;
                    }
                }
                ImGui::SameLine();
                if (ImGui::SmallButton("Reset 0°##SiteRef")) {
                    solar.housePrimaryAzDeg = 0.0f;
                }

                const float hNorth = static_cast<float>(
                    pv::normalizeHouseNorthAzimuth(solar.housePrimaryAzDeg));
                float hOffset = static_cast<float>(pv::houseOffsetFromNorthDeg(hNorth));
                ImGui::SetNextItemWidth(130.0f);
                if (ImGui::DragFloat("Site Rotation", &hOffset, 0.5f, -45.0f, 44.9f, "%+.1f deg")) {
                    solar.housePrimaryAzDeg = hOffset < 0.0f ? hOffset + 360.0f : hOffset;
                }
                ImGui::SameLine();
                ImGui::SetNextItemWidth(100.0f);
                ImGui::DragFloat("Radius", &solar.compassMapRadiusM, 1.0f, 10.0f, 250.0f, "%.0f m");

                auto wrap360f = [](float a) {
                    float r = std::fmod(a, 360.0f);
                    return r < 0.0f ? r + 360.0f : r;
                };
                const float azN = wrap360f(hNorth);
                const float azE = wrap360f(hNorth + 90.0f);
                const float azS = wrap360f(hNorth + 180.0f);
                const float azW = wrap360f(hNorth + 270.0f);
                ImGui::TextDisabled("Ref S: %.0f°  |  Ref E: %.0f°  |  Ref W: %.0f°  |  Ref N: %.0f°",
                                    azS, azE, azW, azN);

                constexpr float kDegToRadF = 3.14159265358979323846f / 180.0f;
                ImGui::SetNextItemWidth(130.0f);
                if (!solar.tiltInputAsPercent) {
                    ImGui::DragFloat("Available Inclination", &solar.baseTiltDeg, 0.5f, 0.0f, 90.0f, "%.1f°");
                    if (ImGui::IsItemHovered()) {
                        if (solar.baseTiltDeg >= 89.5f) {
                            ImGui::SetTooltip("Vertical (90.0 deg)");
                        } else {
                            const float pct = std::tan(solar.baseTiltDeg * kDegToRadF) * 100.0f;
                            ImGui::SetTooltip("%.1f° tilt = %.1f%% slope", solar.baseTiltDeg, pct);
                        }
                    }
                } else {
                    float slopePct = (solar.baseTiltDeg >= 89.0f)
                                         ? 400.0f
                                         : std::tan(std::clamp(solar.baseTiltDeg, 0.0f, 89.0f) * kDegToRadF) * 100.0f;
                    if (ImGui::DragFloat("Available Slope", &slopePct, 1.0f, 0.0f, 400.0f, "%.1f%%")) {
                        solar.baseTiltDeg = std::atan(std::max(0.0f, slopePct) / 100.0f) / kDegToRadF;
                    }
                    if (ImGui::IsItemHovered()) {
                        ImGui::SetTooltip("%.1f%% slope = %.1f° tilt", slopePct, solar.baseTiltDeg);
                    }
                }
                ImGui::SameLine();
                if (ImGui::SmallButton(solar.tiltInputAsPercent ? "deg" : "%")) {
                    solar.tiltInputAsPercent = !solar.tiltInputAsPercent;
                }

                ImGui::SetNextItemWidth(130.0f);
                ImGui::DragFloat("System Power (kWp)", &solar.systemRatedKwp, 0.1f, 0.5f, 500.0f, "%.1f kWp");

                static constexpr const char *kRefSideModes[] = {
                    "Auto (Best of 4 Ref Sides)", "Ref S", "Ref E", "Ref W", "Ref N"};
                solar.selectedRefSide = std::clamp(solar.selectedRefSide, 0, 4);
                ImGui::SetNextItemWidth(210.0f);
                ImGui::Combo("Target Orientation", &solar.selectedRefSide, kRefSideModes, 5);
            }

            if (ImGui::CollapsingHeader("PV System & Thermal")) {
                static constexpr const char *kMountings[] = {
                    "Open Rack", "Ventilated Roof", "Flush BIPV"};
                solar.mountingTypeIndex = std::clamp(solar.mountingTypeIndex, 0, 2);
                ImGui::Combo("Mounting Type", &solar.mountingTypeIndex, kMountings, 3);
                ImGui::Checkbox("Override NOCT (C)", &solar.noctOverrideEnabled);
                if (solar.noctOverrideEnabled) {
                    ImGui::SameLine();
                    ImGui::SetNextItemWidth(100.0f);
                    ImGui::DragFloat("##NOCT", &solar.noctOverrideC, 0.5f, 30.0f, 75.0f, "%.1f C");
                }
                ImGui::DragFloat("Temp Coeff (%/C)", &solar.tempCoeffPctPerC, 0.01f, -0.8f, 0.0f,
                                 "%.2f");
                ImGui::DragFloat("IAM b0", &solar.iamB0, 0.005f, 0.0f, 0.2f, "%.3f");
                ImGui::DragFloat("System Loss (%)", &solar.systemLossPct, 0.5f, 0.0f, 40.0f,
                                 "%.1f");
                ImGui::DragFloat("Inverter Eff (%)", &solar.inverterEffPct, 0.2f, 80.0f, 99.5f,
                                 "%.1f");
                ImGui::DragFloat("Inverter AC Max (kW)", &solar.inverterAcMaxKw, 0.1f, 0.5f,
                                 200.0f, "%.1f");
                ImGui::DragFloat("Annual Degradation (%)", &solar.annualDegradationPct, 0.05f, 0.0f,
                                 2.0f, "%.2f");
                ImGui::DragInt("Lifetime (Years)", &solar.lifetimeYears, 1, 5, 40);
                ImGui::DragFloat("Grid CO2 (kg/kWh)", &solar.co2KgPerKwh, 0.01f, 0.0f, 1.2f, "%.3f");
                ImGui::DragFloat("Module Eff (%)", &solar.moduleEffPct, 0.5f, 10.0f, 26.0f, "%.1f");
                ImGui::DragFloat("Voc Temp Coeff (%/C)", &solar.vocTempCoeffPctPerC, 0.01f, -0.6f, 0.0f, "%.2f");
                ImGui::DragInt("MC UQ Samples", &solar.mcSamples, 10, 0, 2000);
            }

            if (ImGui::CollapsingHeader("Economics (Optional)")) {
                ImGui::Checkbox("Enable Economics", &solar.economicsEnabled);
                if (solar.economicsEnabled) {
                    ImGui::DragFloat("PV Installed Cost (EUR/kWp)", &solar.installedCostEurPerKwp,
                                     10.0f, 200.0f, 5000.0f, "%.0f");
                    ImGui::DragFloat("Buy Price (EUR/kWh)",
                                     &solar.electricityPriceEurPerKwh, 0.01f, 0.02f, 1.5f, "%.2f");
                    ImGui::Checkbox("Export Excess to Grid", &solar.exportEnabled);
                    if (solar.exportEnabled) {
                        ImGui::SameLine();
                        ImGui::SetNextItemWidth(100.0f);
                        ImGui::DragFloat("Sell Price", &solar.feedInTariffEurPerKwh,
                                         0.01f, 0.0f, 0.5f, "%.2f EUR");
                    }
                    ImGui::SetNextItemWidth(100.0f);
                    ImGui::DragFloat("Tax Credit (%)", &solar.taxCreditPct, 1.0f, 0.0f, 100.0f, "%.0f");
                    ImGui::SameLine();
                    ImGui::SetNextItemWidth(90.0f);
                    ImGui::DragInt("Over (yr)", &solar.taxCreditYears, 0.2f, 1, 25, "%d yr");
                    ImGui::DragFloat("Upfront Subsidy (%)", &solar.subsidyPct, 1.0f, 0.0f, 80.0f, "%.0f");

                    ImGui::Separator();
                    ImGui::Checkbox("Enable Household Load Profile", &solar.loadProfileEnabled);
                    if (!solar.loadProfileEnabled) {
                        ImGui::DragFloat("Self-Consumption (%)", &solar.selfConsumptionPct, 1.0f, 0.0f,
                                         100.0f, "%.0f");
                    } else {
                        float prevAnn = solar.annualLoadKwh;
                        ImGui::SetNextItemWidth(120.0f);
                        if (ImGui::DragFloat("Annual Load (kWh)", &solar.annualLoadKwh, 50.0f, 500.0f, 50000.0f, "%.0f")) {
                            if (prevAnn > 1.0f) {
                                const float ratio = solar.annualLoadKwh / prevAnn;
                                for (int m = 0; m < 12; ++m) solar.monthlyLoadKwh[m] *= ratio;
                            }
                        }
                        ImGui::SameLine();
                        if (ImGui::SmallButton("Reset Seasonal")) {
                            static constexpr float kMonShape[12] = {
                                0.102f, 0.089f, 0.084f, 0.073f, 0.071f, 0.076f,
                                0.084f, 0.082f, 0.076f, 0.080f, 0.089f, 0.094f};
                            for (int m = 0; m < 12; ++m) solar.monthlyLoadKwh[m] = solar.annualLoadKwh * kMonShape[m];
                        }
                        float monthSum = 0.0f;
                        for (int m = 0; m < 12; ++m) monthSum += solar.monthlyLoadKwh[m];
                        char treeLbl[64];
                        std::snprintf(treeLbl, sizeof(treeLbl), "Monthly Consumption (Sum: %.0f kWh)##MonLoad", monthSum);
                        if (ImGui::TreeNode(treeLbl)) {
                            static constexpr const char *kMonLbls[12] = {
                                "Jan", "Feb", "Mar", "Apr", "May", "Jun",
                                "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
                            bool changed = false;
                            for (int m = 0; m < 12; ++m) {
                                if (m % 3 != 0) ImGui::SameLine();
                                ImGui::SetNextItemWidth(72.0f);
                                if (ImGui::DragFloat(kMonLbls[m], &solar.monthlyLoadKwh[m], 5.0f, 0.0f, 10000.0f, "%.0f")) {
                                    changed = true;
                                }
                            }
                            if (changed) {
                                float newSum = 0.0f;
                                for (int m = 0; m < 12; ++m) newSum += solar.monthlyLoadKwh[m];
                                solar.annualLoadKwh = newSum;
                            }
                            ImGui::TreePop();
                        }

                        auto applyPreset = [&](const float w[24]) {
                            for (int h = 0; h < 24; ++h) solar.hourlyLoadWeights[h] = w[h];
                        };
                        if (ImGui::SmallButton("Working Family")) {
                            static constexpr float kW[24] = {
                                0.020f, 0.018f, 0.016f, 0.016f, 0.018f, 0.022f, 0.035f, 0.055f,
                                0.050f, 0.035f, 0.030f, 0.030f, 0.035f, 0.035f, 0.030f, 0.030f,
                                0.035f, 0.050f, 0.075f, 0.090f, 0.095f, 0.085f, 0.060f, 0.035f};
                            applyPreset(kW);
                        }
                        ImGui::SameLine();
                        if (ImGui::SmallButton("Home Daytime")) {
                            static constexpr float kW[24] = {
                                0.020f, 0.018f, 0.016f, 0.016f, 0.018f, 0.022f, 0.032f, 0.045f,
                                0.052f, 0.055f, 0.055f, 0.058f, 0.062f, 0.058f, 0.052f, 0.048f,
                                0.048f, 0.052f, 0.060f, 0.065f, 0.060f, 0.048f, 0.035f, 0.025f};
                            applyPreset(kW);
                        }
                        ImGui::SameLine();
                        if (ImGui::SmallButton("Heat Pump")) {
                            static constexpr float kW[24] = {
                                0.035f, 0.035f, 0.035f, 0.035f, 0.038f, 0.042f, 0.048f, 0.052f,
                                0.050f, 0.042f, 0.038f, 0.036f, 0.038f, 0.038f, 0.036f, 0.038f,
                                0.042f, 0.048f, 0.055f, 0.058f, 0.055f, 0.048f, 0.042f, 0.038f};
                            applyPreset(kW);
                        }

                        // Draggable 24-Hour Load Curve (exact 24 bars + aligned axis labels)
                        ImGui::TextDisabled("24h Load Profile (drag bars to shape):");
                        const ImVec2 cPos = ImGui::GetCursorScreenPos();
                        const float cW = std::max(180.0f, ImGui::GetContentRegionAvail().x);
                        const float cH = 72.0f;
                        ImGui::InvisibleButton("##LoadCurve24h", ImVec2(cW, cH));
                        ImDrawList *dl = ImGui::GetWindowDrawList();
                        dl->AddRectFilled(cPos, ImVec2(cPos.x + cW, cPos.y + cH), IM_COL32(24, 34, 48, 220), 4.0f);
                        const float barW = cW / 24.0f;
                        for (int h : {6, 12, 18}) {
                            const float gx = cPos.x + h * barW;
                            dl->AddLine(ImVec2(gx, cPos.y), ImVec2(gx, cPos.y + cH), IM_COL32(255, 255, 255, 35), 1.0f);
                        }
                        float maxW = 0.01f;
                        for (int h = 0; h < 24; ++h) maxW = std::max(maxW, solar.hourlyLoadWeights[h]);
                        const float scaleMax = std::max(0.12f, maxW * 1.1f);
                        if (ImGui::IsItemActive() && ImGui::IsMouseDown(0)) {
                            const ImVec2 mp = ImGui::GetIO().MousePos;
                            int hIdx = std::clamp(static_cast<int>((mp.x - cPos.x) / barW), 0, 23);
                            float frac = std::clamp(1.0f - (mp.y - cPos.y) / cH, 0.02f, 1.0f);
                            solar.hourlyLoadWeights[hIdx] = frac * scaleMax;
                            float sumW = 0.0f;
                            for (int h = 0; h < 24; ++h) sumW += solar.hourlyLoadWeights[h];
                            if (sumW > 1e-6f) {
                                for (int h = 0; h < 24; ++h) solar.hourlyLoadWeights[h] /= sumW;
                            }
                        }
                        for (int h = 0; h < 24; ++h) {
                            float hFrac = std::clamp(solar.hourlyLoadWeights[h] / scaleMax, 0.0f, 1.0f);
                            ImVec2 p0(cPos.x + h * barW + 1.0f, cPos.y + cH * (1.0f - hFrac));
                            ImVec2 p1(cPos.x + (h + 1) * barW - 1.0f, cPos.y + cH - 1.0f);
                            dl->AddRectFilled(p0, p1, IM_COL32(217, 119, 6, 230), 1.5f);
                        }
                        if (ImGui::IsItemHovered()) {
                            const ImVec2 mp = ImGui::GetIO().MousePos;
                            int hHov = std::clamp(static_cast<int>((mp.x - cPos.x) / barW), 0, 23);
                            ImGui::SetTooltip("%02d:00 - %02d:59: %.1f%% of daily load",
                                              hHov, hHov, solar.hourlyLoadWeights[hHov] * 100.0f);
                        }
                        for (int h : {0, 6, 12, 18, 23}) {
                            char hLbl[8];
                            std::snprintf(hLbl, sizeof(hLbl), "%02dh", h);
                            float lx = cPos.x + h * barW;
                            if (h == 23) lx = cPos.x + cW - 22.0f;
                            dl->AddText(ImVec2(lx, cPos.y + cH + 2.0f), IM_COL32(148, 163, 184, 255), hLbl);
                        }
                        ImGui::Dummy(ImVec2(cW, 14.0f));
                    }

                    ImGui::Separator();
                    ImGui::DragFloat("Battery Storage (kWh)", &solar.batteryKwh, 0.5f, 0.0f, 50.0f, "%.1f kWh");
                    if (solar.batteryKwh > 0.0f) {
                        ImGui::SetNextItemWidth(110.0f);
                        ImGui::DragFloat("Batt Cost (EUR/kWh)", &solar.batteryCostEurPerKwh, 10.0f, 100.0f, 1500.0f, "%.0f");
                        ImGui::SameLine();
                        ImGui::SetNextItemWidth(90.0f);
                        ImGui::DragFloat("RT Eff (%)", &solar.batteryRtEffPct, 0.5f, 60.0f, 99.0f, "%.0f%%");
                    }

                    if (ImGui::TreeNode("Advanced Financial Assumptions")) {
                        ImGui::DragFloat("Discount Rate / WACC (%)", &solar.discountRatePct, 0.25f, 0.0f, 15.0f, "%.2f");
                        ImGui::DragFloat("Tariff Escalation (%/yr)", &solar.tariffEscalationPct, 0.25f, 0.0f, 10.0f, "%.2f");
                        ImGui::DragFloat("O&M Cost (EUR/kWp/yr)", &solar.omEurPerKwpYr, 1.0f, 0.0f, 100.0f, "%.0f");
                        ImGui::DragInt("Inv. Replacement Yr", &solar.inverterReplacementYear, 1, 0, 30);
                        ImGui::DragFloat("Inv. Repl. Cost (EUR/kW)", &solar.inverterReplacementEurPerKw, 10.0f, 0.0f, 500.0f, "%.0f");
                        if (solar.batteryKwh > 0.0f) {
                            ImGui::DragInt("Battery Repl. Yr", &solar.batteryReplYear, 0.2f, 0, 30, "%d yr");
                        }
                        ImGui::TreePop();
                    }
                }
            }

            if (ImGui::CollapsingHeader("Output", ImGuiTreeNodeFlags_DefaultOpen)) {
                const float browseW =
                    ImGui::CalcTextSize("Browse...").x + ImGui::GetStyle().FramePadding.x * 2.0f;
                const float availW = ImGui::GetContentRegionAvail().x;
                ImGui::SetNextItemWidth(std::max(120.0f, availW - browseW - 8.0f));
                ImGui::InputText("##OutDir", solar.outputDir, sizeof(solar.outputDir));
                ImGui::SameLine();
                if (ImGui::Button("Browse...##SolarOut")) {
                    solar.requestBrowseOutputDir = true;
                }
                ImGui::Checkbox("Auto-open PDF when done", &solar.autoOpenPdf);
            }

            ImGui::EndDisabled();
            ImGui::Separator();

            if (!solar.running) {
                ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.02f, 0.59f, 0.41f, 1.0f));
                ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.04f, 0.68f, 0.48f, 1.0f));
                if (ImGui::Button("Analyze", ImVec2(-1.0f, 34.0f))) {
                    solar.requestAnalyze = true;
                }
                ImGui::PopStyleColor(2);
            } else {
                ImGui::ProgressBar(std::clamp(solar.progress, 0.0f, 1.0f), ImVec2(-1.0f, 0.0f));
                if (ImGui::Button("Cancel", ImVec2(-1.0f, 0.0f))) {
                    solar.requestCancel = true;
                }
            }

            if (!solar.status.empty()) {
                ImGui::TextWrapped("%s", solar.status.c_str());
            }
            if (!solar.lastPdfPath.empty() && !solar.running) {
                if (ImGui::Button("Open PDF Report", ImVec2(-1.0f, 30.0f))) {
                    solar.requestOpenPdf = true;
                }
            }
        }
        ImGui::End();
    }

    // -------------------------------------------------------------------------
    // On-Map House Reference Frame Overlay
    // -------------------------------------------------------------------------
    if (solar.open && (solar.houseFrameEnabled || solar.houseFrameAlignMode) &&
        solar.houseCenterVisible) {
        ImDrawList *bg = ImGui::GetBackgroundDrawList();
        const ImVec2 c(solar.houseCenterScreenX, solar.houseCenterScreenY);
        const float r = solar.houseFrameAlignMode ? solar.houseRadiusPx : 68.0f;
        const float hNorth = static_cast<float>(
            pv::normalizeHouseNorthAzimuth(solar.housePrimaryAzDeg));
        constexpr float kPi = 3.14159265358979323846f;
        auto azToDir = [&](float azDeg) -> ImVec2 {
            const float rad = azDeg * (kPi / 180.0f);
            return ImVec2(std::sin(rad), -std::cos(rad));
        };

        // Translucent rotated house footprint square
        const float boxHalf = r * 0.52f;
        const ImVec2 dN = azToDir(hNorth);
        const ImVec2 dE = azToDir(hNorth + 90.0f);
        ImVec2 corners[4] = {
            ImVec2(c.x + (dN.x + dE.x) * boxHalf, c.y + (dN.y + dE.y) * boxHalf),
            ImVec2(c.x + (-dN.x + dE.x) * boxHalf, c.y + (-dN.y + dE.y) * boxHalf),
            ImVec2(c.x + (-dN.x - dE.x) * boxHalf, c.y + (-dN.y - dE.y) * boxHalf),
            ImVec2(c.x + (dN.x - dE.x) * boxHalf, c.y + (dN.y - dE.y) * boxHalf),
        };
        if (solar.houseFrameAlignMode) {
            bg->AddQuadFilled(corners[0], corners[1], corners[2], corners[3],
                              IM_COL32(20, 184, 166, 14));
        }
        bg->AddQuad(corners[0], corners[1], corners[2], corners[3],
                    IM_COL32(45, 212, 191, 200), 1.6f);

        // Outer protractor ring
        bg->AddCircle(c, r,
                      IM_COL32(45, 212, 191, solar.houseFrameAlignMode ? 200 : 120),
                      64, solar.houseFrameAlignMode ? 2.0f : 1.2f);

        // 4 orthogonal axis arrows + pill labels
        struct AxisSpec { const char *tag; float offset; ImU32 col; };
        const AxisSpec axes[4] = {
            {"N", 0.0f, IM_COL32(239, 68, 68, 240)},
            {"E", 90.0f, IM_COL32(56, 189, 248, 240)},
            {"S", 180.0f, IM_COL32(245, 158, 11, 245)},
            {"W", 270.0f, IM_COL32(56, 189, 248, 240)},
        };
        for (const auto &ax : axes) {
            float az = std::fmod(hNorth + ax.offset, 360.0f);
            if (az < 0.0f) az += 360.0f;
            const ImVec2 dir = azToDir(az);
            const ImVec2 tip(c.x + dir.x * r, c.y + dir.y * r);
            bg->AddLine(c, tip, ax.col, 2.2f);
            if (solar.houseFrameAlignMode) {
                bg->AddCircleFilled(tip, 5.5f, ax.col);
                bg->AddCircle(tip, 5.5f, IM_COL32(15, 23, 42, 220), 16, 1.5f);
            }
            char lbl[24];
            std::snprintf(lbl, sizeof(lbl), "%s %.0f°", ax.tag, az);
            const ImVec2 tsz = ImGui::CalcTextSize(lbl);
            const ImVec2 lpos(c.x + dir.x * (r + 22.0f) - tsz.x * 0.5f,
                              c.y + dir.y * (r + 22.0f) - tsz.y * 0.5f);
            bg->AddRectFilled(ImVec2(lpos.x - 4.0f, lpos.y - 2.0f),
                              ImVec2(lpos.x + tsz.x + 4.0f, lpos.y + tsz.y + 2.0f),
                              IM_COL32(15, 23, 42, 210), 4.0f);
            bg->AddText(lpos, ax.col, lbl);
        }

        // Open crosshair / hollow ring at center so the underlying roof stays visible
        const float cr = solar.houseFrameAlignMode ? 7.0f : 4.5f;
        bg->AddCircle(c, cr, IM_COL32(20, 184, 166, 255), 20, 1.8f);
        bg->AddCircleFilled(c, 1.5f, IM_COL32(248, 250, 252, 230));

        if (solar.houseFrameAlignMode && solar.houseDragMode == 3) {
            bg->AddLine(ImVec2(solar.houseDrawStartX, solar.houseDrawStartY),
                        ImVec2(solar.houseDrawCurX, solar.houseDrawCurY),
                        IM_COL32(245, 158, 11, 230), 2.5f);
        }

        if (solar.houseFrameAlignMode) {
            const char *hint =
                "Align Site Reference: Drag ring/tips to rotate  |  Drag center to move  |  "
                "Drag across site to trace  |  Scroll to zoom  |  Esc to finish";
            const ImVec2 hsz = ImGui::CalcTextSize(hint);
            const float hx = (displayW - hsz.x) * 0.5f;
            const float hy = 64.0f;
            bg->AddRectFilled(ImVec2(hx - 12.0f, hy - 6.0f),
                              ImVec2(hx + hsz.x + 12.0f, hy + hsz.y + 6.0f),
                              IM_COL32(15, 23, 42, 225), 6.0f);
            bg->AddText(ImVec2(hx, hy), IM_COL32(226, 232, 240, 255), hint);
        }
    }

    // -------------------------------------------------------------------------
    // Data Export & Report Floating Window (Symmetric with Solar Analysis)
    // -------------------------------------------------------------------------
    if (exportWin.open) {
        ImGui::SetNextWindowSize(ImVec2(460.0f, 540.0f), ImGuiCond_FirstUseEver);
        ImGui::SetNextWindowBgAlpha(0.92f);
        if (ImGui::Begin("Data Export & Report", &exportWin.open,
                         ImGuiWindowFlags_NoSavedSettings)) {
            const char latHem = exportWin.latDeg >= 0.0 ? 'N' : 'S';
            const char lonHem = exportWin.lonDeg >= 0.0 ? 'E' : 'W';
            ImGui::Text("Site: %.4f%c, %.4f%c  (Elev: %.0f m)",
                        std::fabs(exportWin.latDeg), latHem,
                        std::fabs(exportWin.lonDeg), lonHem,
                        exportWin.elevationM);
            ImGui::SameLine();
            ImGui::BeginDisabled(exportWin.running);
            if (ImGui::SmallButton("Reset")) {
                exportWin.requestResetDefaults = true;
            }
            ImGui::EndDisabled();
            ImGui::Separator();

            ImGui::BeginDisabled(exportWin.running);

            if (ImGui::CollapsingHeader("Time Window & Resolution",
                                        ImGuiTreeNodeFlags_DefaultOpen)) {
                static constexpr const char *kPresets[] = {
                    "Last 24 hours", "Last 7 days", "Last 30 days", "Custom"};
                exportWin.timePresetIndex =
                    std::clamp(exportWin.timePresetIndex, 0, 3);
                ImGui::PushItemWidth(180.0f);
                ImGui::Combo("Preset", &exportWin.timePresetIndex, kPresets, 4);
                if (exportWin.timePresetIndex == 3) {
                    ImGui::InputText("Start Date", exportWin.startDate,
                                     sizeof(exportWin.startDate));
                    ImGui::InputText("End Date", exportWin.endDate,
                                     sizeof(exportWin.endDate));
                }
                static constexpr const char *kSteps[] = {
                    "15 min", "30 min", "1 hour", "6 hours", "1 day"};
                exportWin.stepIndex = std::clamp(exportWin.stepIndex, 0, 4);
                ImGui::Combo("Step", &exportWin.stepIndex, kSteps, 5);
                ImGui::InputText("Timezone", exportWin.timezone,
                                 sizeof(exportWin.timezone));
                if (ImGui::IsItemHovered()) {
                    ImGui::SetTooltip(
                        "e.g. Local, UTC, Europe/Rome, America/Los_Angeles");
                }
                ImGui::PopItemWidth();
            }

            if (ImGui::CollapsingHeader("Variables to Export",
                                        ImGuiTreeNodeFlags_DefaultOpen)) {
                ImGui::Checkbox("Temperature (C)", &exportWin.includeTemp);
                ImGui::SameLine(220.0f);
                ImGui::Checkbox("Solar Irradiance (W/m2)",
                                &exportWin.includeSolar);

                ImGui::Checkbox("Wind Speed (m/s)", &exportWin.includeWind);
                ImGui::SameLine(220.0f);
                ImGui::Checkbox("Pressure (hPa)", &exportWin.includePressure);

                ImGui::Checkbox("Humidity & VPD (%)",
                                &exportWin.includeHumidity);
                ImGui::SameLine(220.0f);
                ImGui::Checkbox("Precipitation (mm/h)",
                                &exportWin.includePrecip);

                ImGui::Checkbox("Cloud Cover (%)", &exportWin.includeClouds);
            }

            if (ImGui::CollapsingHeader("Output Formats & Folder",
                                        ImGuiTreeNodeFlags_DefaultOpen)) {
                ImGui::Checkbox("CSV (.csv)", &exportWin.exportCsv);
                ImGui::SameLine();
                ImGui::Checkbox("Excel (.xlsx)", &exportWin.exportXlsx);
                ImGui::SameLine();
                ImGui::Checkbox("PDF Report (.pdf)", &exportWin.exportPdf);

                const float browseW =
                    ImGui::CalcTextSize("Browse...").x +
                    ImGui::GetStyle().FramePadding.x * 2.0f;
                const float availW = ImGui::GetContentRegionAvail().x;
                const float inputW = std::max(
                    120.0f, availW - browseW - ImGui::GetStyle().ItemSpacing.x);
                ImGui::SetNextItemWidth(inputW);
                ImGui::InputText("##ExportWinDir", exportWin.outputDir,
                                 sizeof(exportWin.outputDir));
                ImGui::SameLine();
                if (ImGui::Button("Browse...##ExportWin")) {
                    exportWin.requestBrowseOutputDir = true;
                }
                ImGui::Checkbox("Auto-open generated report / workbook",
                                &exportWin.autoOpenOutput);
            }

            ImGui::EndDisabled();
            ImGui::Separator();

            const bool anyVar = exportWin.includeTemp || exportWin.includeSolar ||
                                exportWin.includeWind ||
                                exportWin.includePressure ||
                                exportWin.includeHumidity ||
                                exportWin.includePrecip ||
                                exportWin.includeClouds;
            const bool anyFmt = exportWin.exportCsv || exportWin.exportXlsx ||
                                exportWin.exportPdf;

            if (!exportWin.running) {
                ImGui::BeginDisabled(!anyVar || !anyFmt);
                ImGui::PushStyleColor(ImGuiCol_Button,
                                      ImVec4(0.02f, 0.59f, 0.41f, 1.0f));
                ImGui::PushStyleColor(ImGuiCol_ButtonHovered,
                                      ImVec4(0.04f, 0.70f, 0.49f, 1.0f));
                if (ImGui::Button("Generate Export / Report",
                                  ImVec2(-1.0f, 34.0f))) {
                    exportWin.requestExport = true;
                }
                ImGui::PopStyleColor(2);
                ImGui::EndDisabled();
            } else {
                ImGui::ProgressBar(
                    std::clamp(exportWin.progress, 0.0f, 1.0f),
                    ImVec2(-1.0f, 0.0f));
                const bool cancelling =
                    (exportWin.status == "Cancelling...");
                ImGui::BeginDisabled(cancelling);
                if (ImGui::Button(cancelling ? "Cancelling..." : "Cancel Export",
                                  ImVec2(-1.0f, 0.0f))) {
                    exportWin.requestCancel = true;
                }
                ImGui::EndDisabled();
            }

            if (!exportWin.status.empty()) {
                ImGui::TextWrapped("%s", exportWin.status.c_str());
            }
            if (!exportWin.lastOutputPath.empty() && !exportWin.running) {
                if (ImGui::Button("Open Generated Output",
                                  ImVec2(-1.0f, 30.0f))) {
                    exportWin.requestOpenLastOutput = true;
                }
            }
        }
        ImGui::End();
    }

    // -------------------------------------------------------------------------
    // Export-in-Progress Close Prompt Modal
    // -------------------------------------------------------------------------
    if (closePrompt && (closePrompt->open || closePrompt->waitingToClose)) {
        if (!ImGui::IsPopupOpen("Export in Progress##ClosePrompt")) {
            ImGui::OpenPopup("Export in Progress##ClosePrompt");
        }
        const ImVec2 center(displayW * 0.5f, displayH * 0.5f);
        ImGui::SetNextWindowPos(center, ImGuiCond_Appearing, ImVec2(0.5f, 0.5f));
        ImGui::SetNextWindowSize(ImVec2(400.0f, 0.0f), ImGuiCond_Always);
        if (ImGui::BeginPopupModal("Export in Progress##ClosePrompt", nullptr,
                                   ImGuiWindowFlags_AlwaysAutoResize |
                                       ImGuiWindowFlags_NoMove)) {
            if (!closePrompt->waitingToClose) {
                ImGui::TextWrapped(
                    "Data export is currently in progress. Closing now will cancel it.");
            } else {
                ImGui::TextWrapped(
                    "Waiting for export to finish, then closing automatically...");
            }
            ImGui::Spacing();
            ImGui::ProgressBar(std::clamp(closePrompt->progress, 0.0f, 1.0f),
                               ImVec2(-1.0f, 0.0f));
            if (!closePrompt->status.empty()) {
                ImGui::TextWrapped("%s", closePrompt->status.c_str());
            }
            ImGui::Spacing();
            ImGui::Separator();
            ImGui::Spacing();

            if (!closePrompt->waitingToClose) {
                ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.15f, 0.45f, 0.85f, 1.0f));
                ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.22f, 0.54f, 0.95f, 1.0f));
                if (ImGui::Button("Wait & Close", ImVec2(120.0f, 0.0f))) {
                    closePrompt->waitingToClose = true;
                    closePrompt->open = false;
                }
                ImGui::PopStyleColor(2);
                ImGui::SameLine();

                ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.76f, 0.18f, 0.18f, 1.0f));
                ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.88f, 0.24f, 0.24f, 1.0f));
                if (ImGui::Button("Close Now", ImVec2(120.0f, 0.0f))) {
                    closePrompt->confirmCloseNow = true;
                }
                ImGui::PopStyleColor(2);
                ImGui::SameLine();

                if (ImGui::Button("Cancel", ImVec2(120.0f, 0.0f))) {
                    closePrompt->cancelClose = true;
                    ImGui::CloseCurrentPopup();
                }
            } else {
                ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.76f, 0.18f, 0.18f, 1.0f));
                ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(0.88f, 0.24f, 0.24f, 1.0f));
                if (ImGui::Button("Close Now", ImVec2(184.0f, 0.0f))) {
                    closePrompt->confirmCloseNow = true;
                }
                ImGui::PopStyleColor(2);
                ImGui::SameLine();

                if (ImGui::Button("Keep Open", ImVec2(184.0f, 0.0f))) {
                    closePrompt->cancelClose = true;
                    ImGui::CloseCurrentPopup();
                }
            }
            ImGui::EndPopup();
        }
    }

    frameBuilt_ = true;
}

void UiOverlay::prepareDrawData(SDL_GPUCommandBuffer *cmd) {
    if (!initialized_ || !frameBuilt_ || !cmd) {
        return;
    }

    ImGui::Render();
    ImDrawData *drawData = ImGui::GetDrawData();
    if (drawData) {
        Imgui_ImplSDLGPU3_PrepareDrawData(drawData, cmd);
        drawDataReady_ = true;
    } else {
        drawDataReady_ = false;
    }
    frameBuilt_ = false;
}

void UiOverlay::renderDrawData(SDL_GPUCommandBuffer *cmd, SDL_GPURenderPass *pass) {
    if (!initialized_ || !drawDataReady_ || !cmd || !pass) {
        return;
    }
    ImDrawData *drawData = ImGui::GetDrawData();
    if (drawData) {
        ImGui_ImplSDLGPU3_RenderDrawData(drawData, cmd, pass);
    }
    drawDataReady_ = false;
}
