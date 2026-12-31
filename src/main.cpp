#include "camera.hpp"
#include "chelsa_baseline.hpp"
#include "cloud_baseline.hpp"
#include "data_overlay.hpp"
#include "dataset.hpp"
#include "dynamical_baseline.hpp"
#include "elevation.hpp"
#include "europe_providers.hpp"
#include "http_utils.hpp"
#include "hud.hpp"
#include "humidity_baseline.hpp"
#include "kriging.hpp"
#include "kriging_pipeline.hpp"
#include "label_renderer.hpp"
#include "map_style.hpp"
#include "mini_json.hpp"
#include "multifidelity.hpp"
#include "pmtiles_source.hpp"
#include "precip_baseline.hpp"
#include "pressure_baseline.hpp"
#include "process_runner.hpp"
#include "site_export.hpp"
#include "solar_baseline.hpp"
#include "solar_mcp.hpp"
#include "solar_pv_analysis.hpp"
#include "station_provider.hpp"
#include "tile_atlas.hpp"
#include "tile_cache.hpp"
#include "tile_id.hpp"
#include "tile_source.hpp"
#include "ui_overlay.hpp"
#include "wind_baseline.hpp"
#include "wind_particles.hpp"
#include "wind_vector_baseline.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <glm/glm.hpp>

#include "stb_image.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace {

constexpr int kWindowWidth = 1280;
constexpr int kWindowHeight = 720;
constexpr uint32_t kMaxHudVertices = 262144; // supports HUD + 21,000+ station markers

#ifdef DEBUG
constexpr bool kGpuDebugMode = true;
#else
constexpr bool kGpuDebugMode = false;
#endif

struct SphereUniforms {
    glm::vec4 camEast;
    glm::vec4 camNorth;
    glm::vec4 camNormal;
    glm::vec4 lightDir;
    glm::vec4 gridParams;
    glm::vec4 phaseMajor;
    glm::vec4 phaseMinor;
    glm::vec4 tileParams;
    glm::vec4 tileCenter;
    glm::vec4 oceanFallback;
    glm::vec4 polarNorth;
    glm::vec4 polarSouth;
    glm::vec4 dataParams;   // x = showOverlay, y = showUncFade, z = minVal, w = maxVal
    glm::vec4 dataExtra;    // x = uncFadeScale, y = hasLocalPatch, z = inspectorOpen, w = 0
    glm::vec4 localBounds;  // x = minLon, y = maxLon, z = minLat, w = maxLat
    glm::vec4 inspectorPin; // x = latDeg, y = lonDeg, z = 0, w = 0
};

struct HudUniforms {
    glm::vec2 viewportSize;
    glm::vec2 pad;
};

constexpr double kGridStepsDeg[] = {
    30.0,   15.0,   5.0,    2.0,    1.0,    0.5,    0.2,    0.1,   0.05,
    0.02,   0.01,   0.005,  0.002,  0.001,  0.0005, 0.0002, 0.0001,
};

struct GridSelection {
    double majorDeg;
    double minorDeg;
    float minorFade;
};

GridSelection selectGridSteps(double visibleVerticalDeg) {
    const double targetStep = std::max(visibleVerticalDeg / 5.5, 0.00005);
    const size_t n = std::size(kGridStepsDeg);

    size_t majorIdx = n - 1;
    for (size_t i = 0; i < n; ++i) {
        if (kGridStepsDeg[i] >= targetStep) {
            majorIdx = i;
        } else {
            break;
        }
    }

    const double majorDeg = kGridStepsDeg[majorIdx];
    const double minorDeg =
        (majorIdx + 1 < n) ? kGridStepsDeg[majorIdx + 1] : majorDeg * 0.5;

    const double denom = std::log(majorDeg) - std::log(minorDeg);
    const double t =
        (denom > 0.0)
            ? std::clamp((std::log(majorDeg) - std::log(targetStep)) / denom,
                         0.0, 1.0)
            : 0.0;
    const double s = std::clamp((t - 0.15) / 0.80, 0.0, 1.0);
    const float minorFade = static_cast<float>(s * s * (3.0 - 2.0 * s));

    return {majorDeg, minorDeg, minorFade};
}

std::string loadTextFile(const std::string &path) {
    std::ifstream file(path, std::ios::in | std::ios::binary);
    if (!file) return {};
    std::ostringstream ss;
    ss << file.rdbuf();
    return ss.str();
}

KrigingResult reconstructKrigingResult(
    const OverlayBaselineConfig &baseline, const KrigingResult &rawRes,
    double latDeg, double lonDeg, double elevM, int64_t timestampSec,
    const HorizonProfile *hp, bool useCoarse = false) {
    if (!rawRes.valid) {
        return rawRes;
    }
    KrigingResult out = rawRes;
    switch (baseline.mode) {
    case BaselineMode::ChelsaTemp: {
        double baseT =
            baseline.chelsa
                ? (useCoarse
                       ? baseline.chelsa->sampleCoarseAtTimestamp(
                             latDeg, lonDeg, timestampSec, elevM)
                       : baseline.chelsa->sampleAtTimestamp(
                             latDeg, lonDeg, timestampSec, elevM))
                : ChelsaBaseline::fallbackTempC(latDeg, elevM);
        if (baseline.dynamical && baseline.l1Rho > 0.0) {
            double l1Anom = 0.0;
            if (baseline.dynamical->sampleLiveAnomaly(
                    latDeg, lonDeg, timestampSec, DynamicalVar::Temperature,
                    l1Anom)) {
                baseT += baseline.l1Rho * l1Anom;
            }
        }
        out.mean += baseT;
        out.ci95Low += baseT;
        out.ci95High += baseT;
        break;
    }
    case BaselineMode::SolarClearSky: {
        const double tempC =
            baseline.chelsa
                ? baseline.chelsa->sampleCoarseAtTimestamp(
                      latDeg, lonDeg, timestampSec, elevM)
                : std::numeric_limits<double>::quiet_NaN();
        double ktEff = rawRes.mean;
        double cloudDiffFloor = 0.0;
        if (baseline.solarUseCloudBaseline && baseline.cloud) {
            const CloudSample csCloud =
                baseline.cloud->sample(latDeg, lonDeg, timestampSec);
            if (csCloud.valid) {
                const SolarAngles sa =
                    computeSolarAngles(latDeg, lonDeg, timestampSec);
                const double sinElev = std::sin(std::max(0.0, sa.elevRad));
                const double albedo = estimateSurfaceAlbedo(
                    latDeg, elevM,
                    ChelsaBaseline::dayOfYearFromTimestamp(timestampSec),
                    tempC);
                const CloudTransmission ct = evaluateCloudTransmission(
                    csCloud.low, csCloud.mid, csCloud.high, sinElev, albedo);
                const double rho = std::clamp(baseline.solarCloudRho, 0.0, 1.0);
                const double ktCloudEff = 1.0 + rho * (ct.ktCloud - 1.0);
                ktEff = std::clamp(ktCloudEff + rawRes.mean, 0.0, 1.35);
                cloudDiffFloor = rho * ct.diffuseFloor;
            }
        }
        const ClearnessReconstruction rec = reconstructSolarIrradiance(
            latDeg, lonDeg, elevM, timestampSec, ktEff, rawRes.stdDev,
            hp ? *hp : HorizonProfile{}, baseline.solarTerrainTilted, tempC,
            cloudDiffFloor);
        out.mean = rec.mean;
        out.stdDev = rec.stdDev;
        out.ci95Low = rec.ci95Low;
        out.ci95High = rec.ci95High;
        break;
    }
    case BaselineMode::CloudCover: {
        double pct = 0.0;
        if (baseline.cloud) {
            const CloudSample csCloud =
                baseline.cloud->sample(latDeg, lonDeg, timestampSec);
            if (csCloud.valid) {
                double frac = csCloud.total;
                if (baseline.cloudLayerMode == 1) frac = csCloud.low;
                else if (baseline.cloudLayerMode == 2) frac = csCloud.mid;
                else if (baseline.cloudLayerMode == 3) frac = csCloud.high;
                pct = std::clamp(frac * 100.0, 0.0, 100.0);
            }
        }
        out.mean = pct;
        out.stdDev = 0.0;
        out.ci95Low = pct;
        out.ci95High = pct;
        break;
    }
    case BaselineMode::WindLogRatio: {
        const double base10m =
            baseline.wind
                ? (useCoarse
                       ? baseline.wind->sample10mCoarseAtTimestamp(
                             latDeg, lonDeg, timestampSec, elevM)
                       : baseline.wind->sample10mAtTimestamp(
                             latDeg, lonDeg, timestampSec, elevM))
                : WindBaseline::fallbackWind10m(elevM);
        const double base100m =
            baseline.windHubHeight100m
                ? (baseline.wind
                       ? (useCoarse
                              ? baseline.wind->sample100mCoarseAtTimestamp(
                                    latDeg, lonDeg, timestampSec, elevM)
                              : baseline.wind->sample100mAtTimestamp(
                                    latDeg, lonDeg, timestampSec, elevM))
                       : WindBaseline::shear10mTo100m(base10m, elevM))
                : base10m;
        double l1WindShift = 0.0;
        if (baseline.dynamical && baseline.l1Rho > 0.0) {
            double l1Anom = 0.0;
            if (baseline.dynamical->sampleLiveAnomaly(
                    latDeg, lonDeg, timestampSec, DynamicalVar::WindLogSpeed,
                    l1Anom)) {
                l1WindShift = baseline.l1Rho * l1Anom;
            }
        }
        const WindReconstruction rec = WindBaseline::fromLogRatio(
            rawRes.mean + l1WindShift, rawRes.stdDev, base10m, base100m,
            baseline.windHubHeight100m);
        out.mean = rec.mean;
        out.stdDev = rec.stdDev;
        out.ci95Low = rec.ci95Low;
        out.ci95High = rec.ci95High;
        break;
    }
    case BaselineMode::PressureMslp: {
        const double tempC =
            baseline.chelsa
                ? (useCoarse
                       ? baseline.chelsa->sampleCoarseAtTimestamp(
                             latDeg, lonDeg, timestampSec, elevM)
                       : baseline.chelsa->sampleAtTimestamp(
                             latDeg, lonDeg, timestampSec, elevM))
                : ChelsaBaseline::fallbackTempC(latDeg, elevM);
        double l1PressShift = 0.0;
        if (baseline.dynamical && baseline.l1Rho > 0.0) {
            double l1Anom = 0.0;
            if (baseline.dynamical->sampleLiveAnomaly(
                    latDeg, lonDeg, timestampSec, DynamicalVar::PressureMslp,
                    l1Anom)) {
                l1PressShift = baseline.l1Rho * l1Anom;
            }
        }
        const PressureReconstruction rec = PressureBaseline::reconstruct(
            rawRes.mean + l1PressShift, rawRes.stdDev, latDeg, lonDeg, elevM,
            timestampSec, tempC, 50.0);
        out.mean = rec.mslpHpa;
        out.stdDev = rec.mslpStdHpa;
        out.ci95Low = rec.mslpCi95Low;
        out.ci95High = rec.mslpCi95High;
        break;
    }
    case BaselineMode::HumidityRh: {
        double tempC =
            baseline.chelsa
                ? (useCoarse
                       ? baseline.chelsa->sampleCoarseAtTimestamp(
                             latDeg, lonDeg, timestampSec, elevM)
                       : baseline.chelsa->sampleAtTimestamp(
                             latDeg, lonDeg, timestampSec, elevM))
                : ChelsaBaseline::fallbackTempC(latDeg, elevM);
        double tempStdC = 0.0;
        if (baseline.useSensorData && baseline.tempModel &&
            baseline.tempModel->isBuilt()) {
            const KrigingResult tRes =
                (timestampSec > 0)
                    ? baseline.tempModel->querySpatioTemporalAt(
                          latDeg, lonDeg, elevM, timestampSec, 16)
                    : baseline.tempModel->query(latDeg, lonDeg, elevM, 16);
            if (tRes.valid) {
                tempC += tRes.mean;
                tempStdC = std::max(0.0, tRes.stdDev);
            }
        }
        const double baseTd =
            baseline.humidity
                ? (useCoarse
                       ? baseline.humidity->sampleDewPointCCoarseAtTimestamp(
                             latDeg, lonDeg, timestampSec, elevM)
                       : baseline.humidity->sampleDewPointCAtTimestamp(
                             latDeg, lonDeg, timestampSec, elevM))
                : HumidityBaseline::fallbackDewPointC(latDeg, elevM);
        double l1TdShift = 0.0;
        if (baseline.dynamical && baseline.l1Rho > 0.0) {
            double l1Anom = 0.0;
            if (baseline.dynamical->sampleLiveAnomaly(
                    latDeg, lonDeg, timestampSec, DynamicalVar::DewPoint,
                    l1Anom)) {
                l1TdShift = baseline.l1Rho * l1Anom;
            }
        }
        const HumidityReconstruction rec =
            HumidityBaseline::reconstructCorrelated(
                tempC, tempStdC, baseTd + l1TdShift + rawRes.mean, rawRes.stdDev,
                baseline.tempTdCorr);
        out.mean = rec.rhPct;
        out.stdDev = rec.rhStdPct;
        out.ci95Low = rec.ci95RhLow;
        out.ci95High = rec.ci95RhHigh;
        break;
    }
    case BaselineMode::Precipitation: {
        if (baseline.useSensorData && baseline.precipHurdle &&
            baseline.precipHurdle->isBuilt()) {
            const PrecipReconstruction rec = baseline.precipHurdle->query(
                latDeg, lonDeg, elevM, timestampSec, baseline.precip.get(),
                nullptr, 1.0, useCoarse, 24);
            out.mean = rec.expectedMmH;
            out.stdDev = rec.stdDevMmH;
            out.ci95Low = rec.ci95LowMmH;
            out.ci95High = rec.ci95HighMmH;
            break;
        }
        const double climMmH =
            baseline.precip
                ? (useCoarse
                       ? baseline.precip->sampleCoarseClimatologyAtTimestamp(
                             latDeg, lonDeg, timestampSec)
                       : baseline.precip->sampleClimatologyAtTimestamp(
                             latDeg, lonDeg, timestampSec))
                : PrecipBaseline::fallbackClimatologyMmH(latDeg);
        const double pClim = PrecipBaseline::climatologicalPop(climMmH);
        const double wetBase = PrecipBaseline::climatologicalWetRateMmH(climMmH);
        const PrecipReconstruction rec = PrecipBaseline::reconstructHurdle(
            0.0, 0.0, pClim, rawRes.mean, rawRes.stdDev, wetBase);
        out.mean = rec.expectedMmH;
        out.stdDev = rec.stdDevMmH;
        out.ci95Low = rec.ci95LowMmH;
        out.ci95High = rec.ci95HighMmH;
        break;
    }
    case BaselineMode::None:
    default:
        break;
    }
    return out;
}

bool parseUtcDateYmd(const char *str, bool endOfDay, int64_t &outUtcSec) {
    int y = 0, m = 0, d = 0;
    if (!str || std::sscanf(str, "%d-%d-%d", &y, &m, &d) != 3) {
        return false;
    }
    if (y < 1970 || y > 2100 || m < 1 || m > 12 || d < 1 || d > 31) {
        return false;
    }
    std::tm tmVal{};
    tmVal.tm_year = y - 1900;
    tmVal.tm_mon = m - 1;
    tmVal.tm_mday = d;
    tmVal.tm_hour = endOfDay ? 23 : 0;
    tmVal.tm_min = endOfDay ? 59 : 0;
    tmVal.tm_sec = endOfDay ? 59 : 0;
    const std::time_t t = timegm(&tmVal);
    if (t == static_cast<std::time_t>(-1)) {
        return false;
    }
    outUtcSec = static_cast<int64_t>(t);
    return true;
}

std::string resolveResourcePath(const std::string &relPath) {
    std::error_code ec;
    if (std::filesystem::exists(relPath, ec)) {
        return relPath;
    }
    if (const char *basePath = SDL_GetBasePath()) {
        const std::filesystem::path base(basePath);
        const std::filesystem::path p1 = base / ".." / "Resources" / relPath;
        if (std::filesystem::exists(p1, ec)) return p1.string();
        const std::filesystem::path p2 = base / ".." / ".." / relPath;
        if (std::filesystem::exists(p2, ec)) return p2.string();
    }
    return relPath;
}

struct FolderDialogState {
    std::mutex mutex;
    std::string selectedDir;
    bool hasSelection{false};
};

void SDLCALL onFolderDialogComplete(void *userdata,
                                    const char *const *filelist, int filter) {
    (void)filter;
    if (!userdata || !filelist || !filelist[0]) {
        return;
    }
    auto *state = static_cast<FolderDialogState *>(userdata);
    std::lock_guard<std::mutex> lock(state->mutex);
    state->selectedDir = filelist[0];
    state->hasSelection = true;
}

SDL_GPUShader *createMetalShader(SDL_GPUDevice *device,
                                 const std::string &source,
                                 SDL_GPUShaderStage stage,
                                 const char *entrypoint,
                                 uint32_t numUniformBuffers,
                                 uint32_t numSamplers = 0) {
    SDL_GPUShaderCreateInfo info{};
    info.code_size = source.size();
    info.code = reinterpret_cast<const Uint8 *>(source.data());
    info.entrypoint = entrypoint;
    info.format = SDL_GPU_SHADERFORMAT_MSL;
    info.stage = stage;
    info.num_uniform_buffers = numUniformBuffers;
    info.num_samplers = numSamplers;

    SDL_GPUShader *shader = SDL_CreateGPUShader(device, &info);
    if (!shader) {
        std::cerr << "SDL_CreateGPUShader (" << entrypoint
                  << ") failed: " << SDL_GetError() << '\n';
    }
    return shader;
}

SDL_GPUGraphicsPipeline *createSpherePipeline(SDL_GPUDevice *device,
                                              SDL_Window *window) {
    const std::string src = loadTextFile(resolveResourcePath("shaders/sphere.metal"));
    if (src.empty()) {
        std::cerr << "Failed to read shaders/sphere.metal\n";
        return nullptr;
    }

    SDL_GPUShader *vs = createMetalShader(device, src, SDL_GPU_SHADERSTAGE_VERTEX,
                                          "sphere_vs", 0, 0);
    SDL_GPUShader *fs = createMetalShader(
        device, src, SDL_GPU_SHADERSTAGE_FRAGMENT, "sphere_fs", 2, 5);
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(device, vs);
        if (fs) SDL_ReleaseGPUShader(device, fs);
        return nullptr;
    }

    SDL_GPUColorTargetDescription colorDesc{};
    colorDesc.format = SDL_GetGPUSwapchainTextureFormat(device, window);

    SDL_GPUGraphicsPipelineCreateInfo info{};
    info.vertex_shader = vs;
    info.fragment_shader = fs;
    info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    info.target_info.color_target_descriptions = &colorDesc;
    info.target_info.num_color_targets = 1;

    SDL_GPUGraphicsPipeline *pipe = SDL_CreateGPUGraphicsPipeline(device, &info);
    SDL_ReleaseGPUShader(device, vs);
    SDL_ReleaseGPUShader(device, fs);
    if (!pipe) {
        std::cerr << "SDL_CreateGPUGraphicsPipeline (sphere) failed: "
                  << SDL_GetError() << '\n';
    }
    return pipe;
}

SDL_GPUGraphicsPipeline *createHudPipeline(SDL_GPUDevice *device,
                                           SDL_Window *window) {
    const std::string src = loadTextFile(resolveResourcePath("shaders/hud.metal"));
    if (src.empty()) {
        std::cerr << "Failed to read shaders/hud.metal\n";
        return nullptr;
    }

    SDL_GPUShader *vs =
        createMetalShader(device, src, SDL_GPU_SHADERSTAGE_VERTEX, "hud_vs", 1);
    SDL_GPUShader *fs = createMetalShader(
        device, src, SDL_GPU_SHADERSTAGE_FRAGMENT, "hud_fs", 0);
    if (!vs || !fs) {
        if (vs) SDL_ReleaseGPUShader(device, vs);
        if (fs) SDL_ReleaseGPUShader(device, fs);
        return nullptr;
    }

    SDL_GPUVertexBufferDescription vbDesc{};
    vbDesc.slot = 0;
    vbDesc.pitch = sizeof(HudVertex);
    vbDesc.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

    SDL_GPUVertexAttribute attrs[2]{};
    attrs[0].location = 0;
    attrs[0].buffer_slot = 0;
    attrs[0].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2;
    attrs[0].offset = offsetof(HudVertex, x);

    attrs[1].location = 1;
    attrs[1].buffer_slot = 0;
    attrs[1].format = SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4;
    attrs[1].offset = offsetof(HudVertex, r);

    SDL_GPUColorTargetDescription colorDesc{};
    colorDesc.format = SDL_GetGPUSwapchainTextureFormat(device, window);
    colorDesc.blend_state.enable_blend = true;
    colorDesc.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
    colorDesc.blend_state.dst_color_blendfactor =
        SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    colorDesc.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    colorDesc.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    colorDesc.blend_state.dst_alpha_blendfactor =
        SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    colorDesc.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo info{};
    info.vertex_shader = vs;
    info.fragment_shader = fs;
    info.vertex_input_state.vertex_buffer_descriptions = &vbDesc;
    info.vertex_input_state.num_vertex_buffers = 1;
    info.vertex_input_state.vertex_attributes = attrs;
    info.vertex_input_state.num_vertex_attributes = 2;
    info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    info.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    info.target_info.color_target_descriptions = &colorDesc;
    info.target_info.num_color_targets = 1;

    SDL_GPUGraphicsPipeline *pipe = SDL_CreateGPUGraphicsPipeline(device, &info);
    SDL_ReleaseGPUShader(device, vs);
    SDL_ReleaseGPUShader(device, fs);
    if (!pipe) {
        std::cerr << "SDL_CreateGPUGraphicsPipeline (hud) failed: "
                  << SDL_GetError() << '\n';
    }
    return pipe;
}

SDL_GPUTexture *loadTexture2D(SDL_GPUDevice *device, const std::string &path) {
    int w = 0, h = 0, channels = 0;
    unsigned char *pixels = stbi_load(path.c_str(), &w, &h, &channels, 4);
    if (!pixels || w <= 0 || h <= 0) {
        std::cerr << "Warning: failed to load texture " << path << '\n';
        return nullptr;
    }

    SDL_GPUTextureCreateInfo texInfo{};
    texInfo.type = SDL_GPU_TEXTURETYPE_2D;
    texInfo.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    texInfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    texInfo.width = static_cast<uint32_t>(w);
    texInfo.height = static_cast<uint32_t>(h);
    texInfo.layer_count_or_depth = 1;
    texInfo.num_levels = 1;
    texInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture *tex = SDL_CreateGPUTexture(device, &texInfo);
    if (!tex) {
        stbi_image_free(pixels);
        return nullptr;
    }

    const uint32_t totalBytes = static_cast<uint32_t>(w) * h * 4;
    SDL_GPUTransferBufferCreateInfo txInfo{};
    txInfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    txInfo.size = totalBytes;
    SDL_GPUTransferBuffer *transfer =
        SDL_CreateGPUTransferBuffer(device, &txInfo);
    if (!transfer) {
        SDL_ReleaseGPUTexture(device, tex);
        stbi_image_free(pixels);
        return nullptr;
    }

    void *mapped = SDL_MapGPUTransferBuffer(device, transfer, false);
    if (mapped) {
        std::memcpy(mapped, pixels, totalBytes);
        SDL_UnmapGPUTransferBuffer(device, transfer);

        SDL_GPUCommandBuffer *cmd = SDL_AcquireGPUCommandBuffer(device);
        if (cmd) {
            SDL_GPUCopyPass *cp = SDL_BeginGPUCopyPass(cmd);
            SDL_GPUTextureTransferInfo src{};
            src.transfer_buffer = transfer;
            src.offset = 0;
            SDL_GPUTextureRegion dst{};
            dst.texture = tex;
            dst.w = static_cast<uint32_t>(w);
            dst.h = static_cast<uint32_t>(h);
            dst.d = 1;
            SDL_UploadToGPUTexture(cp, &src, &dst, false);
            SDL_EndGPUCopyPass(cp);
            SDL_SubmitGPUCommandBuffer(cmd);
        }
    }

    SDL_ReleaseGPUTransferBuffer(device, transfer);
    stbi_image_free(pixels);
    return tex;
}

SDL_GPUTexture *createFallback1x1Texture(SDL_GPUDevice *device) {
    SDL_GPUTextureCreateInfo texInfo{};
    texInfo.type = SDL_GPU_TEXTURETYPE_2D;
    texInfo.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    texInfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    texInfo.width = 1;
    texInfo.height = 1;
    texInfo.layer_count_or_depth = 1;
    texInfo.num_levels = 1;
    texInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
    return SDL_CreateGPUTexture(device, &texInfo);
}

void applyKrigingResultToInspector(InspectorState &inspector, double elevM,
                                   const KrigingResult &res) {
    inspector.elevationM = elevM;
    inspector.valid = res.valid;
    inspector.mean = res.mean;
    inspector.stdDev = res.stdDev;
    inspector.ci95Low = res.ci95Low;
    inspector.ci95High = res.ci95High;
    inspector.localLapsePerKm = res.localLapsePerKm;
    inspector.nearestKm = res.nearestKm;
    inspector.stationsUsed = res.stationsUsed;
}

void populateInspectorCloudInfo(InspectorState &inspector,
                                const std::shared_ptr<const CloudBaseline> &cloud,
                                double latDeg, double lonDeg, double elevM,
                                int64_t tsSec) {
    if (!cloud) {
        inspector.hasCloudInfo = false;
        return;
    }
    const CloudSample cs = cloud->sample(latDeg, lonDeg, tsSec);
    if (!cs.valid) {
        inspector.hasCloudInfo = false;
        return;
    }
    const SolarAngles sa = computeSolarAngles(latDeg, lonDeg, tsSec);
    const double sinElev = std::sin(std::max(0.0, sa.elevRad));
    const double albedo = estimateSurfaceAlbedo(
        latDeg, elevM, ChelsaBaseline::dayOfYearFromTimestamp(tsSec));
    const CloudTransmission ct = evaluateCloudTransmission(
        cs.low, cs.mid, cs.high, sinElev, albedo);
    inspector.hasCloudInfo = true;
    inspector.cloudTotalPct = cs.total * 100.0;
    inspector.cloudLowPct = cs.low * 100.0;
    inspector.cloudMidPct = cs.mid * 100.0;
    inspector.cloudHighPct = cs.high * 100.0;
    inspector.cloudTransmittance = ct.ktCloud;
}

KrigingResult queryModelOrBaseline(
    const std::shared_ptr<const LocalKriging> &model,
    const OverlayBaselineConfig &baseCfg, double latDeg, double lonDeg,
    double elevM) {
    if (baseCfg.useSensorData && model && model->isBuilt()) {
        return (baseCfg.timestampSec > 0)
                   ? model->querySpatioTemporalAt(latDeg, lonDeg, elevM,
                                                  baseCfg.timestampSec, 24)
                   : model->query(latDeg, lonDeg, elevM, 24);
    }
    KrigingResult res{};
    const bool solarWithCloud =
        (baseCfg.mode == BaselineMode::SolarClearSky) &&
        baseCfg.solarUseCloudBaseline && baseCfg.cloud &&
        baseCfg.cloud->hasGlobalData();
    res.mean = (baseCfg.mode == BaselineMode::SolarClearSky && !solarWithCloud)
                   ? 1.0
                   : 0.0;
    res.stdDev = 0.0;
    res.ci95Low = res.mean;
    res.ci95High = res.mean;
    res.nearestKm = -1.0;
    res.stationsUsed = 0;
    res.valid = true;
    return res;
}

void loadDotEnvFile(const std::string &path) {
    std::ifstream in(path);
    if (!in) return;
    std::string line;
    while (std::getline(in, line)) {
        const size_t first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos || line[first] == '#') continue;
        const size_t eq = line.find('=', first);
        if (eq == std::string::npos || eq == first) continue;
        std::string key = line.substr(first, eq - first);
        while (!key.empty() && (key.back() == ' ' || key.back() == '\t')) {
            key.pop_back();
        }
        std::string val = line.substr(eq + 1);
        const size_t v0 = val.find_first_not_of(" \t");
        if (v0 == std::string::npos) continue;
        val = val.substr(v0);
        while (!val.empty() &&
               (val.back() == ' ' || val.back() == '\t' || val.back() == '\r')) {
            val.pop_back();
        }
        if (val.size() >= 2 &&
            ((val.front() == '"' && val.back() == '"') ||
             (val.front() == '\'' && val.back() == '\''))) {
            val = val.substr(1, val.size() - 2);
        }
        if (!key.empty() && !val.empty()) {
            setenv(key.c_str(), val.c_str(), 0);
        }
    }
}

} // namespace

int main(int argc, char *argv[]) {
    loadDotEnvFile(".env");
    loadDotEnvFile(resolveResourcePath(".env"));
    http_utils::HttpRuntime httpRuntime;

    std::string pmtilesPath;
    std::string csvPath;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--pmtiles") == 0 && i + 1 < argc) {
            pmtilesPath = argv[++i];
        } else if (std::strcmp(argv[i], "--csv") == 0 && i + 1 < argc) {
            csvPath = argv[++i];
        }
    }

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::cerr << "SDL_Init failed: " << SDL_GetError() << '\n';
        return 1;
    }

    SDL_Window *window = SDL_CreateWindow(
        "Earth", kWindowWidth, kWindowHeight,
        SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY);
    if (!window) {
        std::cerr << "SDL_CreateWindow failed: " << SDL_GetError() << '\n';
        SDL_Quit();
        return 1;
    }

    {
        std::vector<std::string> iconCandidates = {"assets/app_icon.png"};
        if (const char *basePath = SDL_GetBasePath()) {
            const std::string base(basePath);
            iconCandidates.push_back(base + "../Resources/app_icon.png");
            iconCandidates.push_back(base + "../../assets/app_icon.png");
        }
        for (const auto &iconPath : iconCandidates) {
            int iconW = 0;
            int iconH = 0;
            int iconComp = 0;
            unsigned char *iconPixels = stbi_load(
                iconPath.c_str(), &iconW, &iconH, &iconComp, 4);
            if (iconPixels && iconW > 0 && iconH > 0) {
                SDL_Surface *iconSurface = SDL_CreateSurfaceFrom(
                    iconW, iconH, SDL_PIXELFORMAT_RGBA32, iconPixels,
                    iconW * 4);
                if (iconSurface) {
                    SDL_SetWindowIcon(window, iconSurface);
                    SDL_DestroySurface(iconSurface);
                }
                stbi_image_free(iconPixels);
                break;
            }
            if (iconPixels) stbi_image_free(iconPixels);
        }
    }

    SDL_GPUDevice *device =
        SDL_CreateGPUDevice(SDL_GPU_SHADERFORMAT_MSL, kGpuDebugMode, nullptr);
    if (!device) {
        std::cerr << "SDL_CreateGPUDevice failed: " << SDL_GetError() << '\n';
        SDL_DestroyWindow(window);
        SDL_Quit();
        return 1;
    }

    if (!SDL_ClaimWindowForGPUDevice(device, window)) {
        std::cerr << "SDL_ClaimWindowForGPUDevice failed: " << SDL_GetError()
                  << '\n';
        SDL_DestroyGPUDevice(device);
        SDL_DestroyWindow(window);
        SDL_Quit();
        return 1;
    }

    SDL_GPUGraphicsPipeline *spherePipeline =
        createSpherePipeline(device, window);
    SDL_GPUGraphicsPipeline *hudPipeline = createHudPipeline(device, window);

    TileAtlas tileAtlas;
    const bool atlasOk =
        tileAtlas.init(device, resolveResourcePath("shaders/tile_raster.metal"));

    LabelRenderer labelRenderer;
    labelRenderer.init(device, window, resolveResourcePath("shaders/label.metal"));

    DataOverlay dataOverlay;
    const bool overlayOk = dataOverlay.init(device);
    WindParticleSystem windParticles;
    windParticles.init(device, window);

    UiOverlay ui;
    const bool uiOk = ui.init(device, window);

    SDL_GPUTexture *starfieldTex =
        loadTexture2D(device, resolveResourcePath("assets/starmap_8k.jpg"));
    const bool hasStarfield = (starfieldTex != nullptr);
    if (!starfieldTex) {
        starfieldTex = createFallback1x1Texture(device);
    }

    SDL_GPUSamplerCreateInfo starSampInfo{};
    starSampInfo.min_filter = SDL_GPU_FILTER_LINEAR;
    starSampInfo.mag_filter = SDL_GPU_FILTER_LINEAR;
    starSampInfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    starSampInfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    SDL_GPUSampler *starSampler = SDL_CreateGPUSampler(device, &starSampInfo);

    const uint32_t hudBufferBytes = kMaxHudVertices * sizeof(HudVertex);
    SDL_GPUBufferCreateInfo hudVbInfo{};
    hudVbInfo.usage = SDL_GPU_BUFFERUSAGE_VERTEX;
    hudVbInfo.size = hudBufferBytes;
    SDL_GPUBuffer *hudVertexBuffer = SDL_CreateGPUBuffer(device, &hudVbInfo);

    SDL_GPUTransferBufferCreateInfo hudTxInfo{};
    hudTxInfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    hudTxInfo.size = hudBufferBytes;
    SDL_GPUTransferBuffer *hudTransfer =
        SDL_CreateGPUTransferBuffer(device, &hudTxInfo);

    if (!spherePipeline || !hudPipeline || !atlasOk || !overlayOk || !uiOk ||
        !starfieldTex || !starSampler || !hudVertexBuffer || !hudTransfer) {
        if (hudTransfer) SDL_ReleaseGPUTransferBuffer(device, hudTransfer);
        if (hudVertexBuffer) SDL_ReleaseGPUBuffer(device, hudVertexBuffer);
        if (starSampler) SDL_ReleaseGPUSampler(device, starSampler);
        if (starfieldTex) SDL_ReleaseGPUTexture(device, starfieldTex);
        ui.destroy();
        dataOverlay.destroy();
        windParticles.destroy();
        labelRenderer.destroy();
        tileAtlas.destroy();
        if (hudPipeline) SDL_ReleaseGPUGraphicsPipeline(device, hudPipeline);
        if (spherePipeline) SDL_ReleaseGPUGraphicsPipeline(device, spherePipeline);
        SDL_ReleaseWindowFromGPUDevice(device, window);
        SDL_DestroyGPUDevice(device);
        SDL_DestroyWindow(window);
        SDL_Quit();
        return 1;
    }

    // Select TileSource: optional --pmtiles <path|url>, otherwise OpenFreeMap
    std::unique_ptr<TileSource> tileSource;
    if (!pmtilesPath.empty()) {
        auto pm = std::make_unique<PMTilesSource>(pmtilesPath);
        if (pm->isValid()) {
            tileSource = std::move(pm);
        } else {
            std::cerr << "Falling back to OpenFreeMap\n";
        }
    }
    if (!tileSource) {
        tileSource = std::make_unique<OpenFreeMapSource>(".cache/tiles");
    }

    AsyncTileCache tileCache(std::move(tileSource), ".cache/tiles", 4);

    // Pure ground-station shared provider pool & physics baselines
    auto stationPool = createDefaultStationPool();
    if (!stationPool->loadSnapshot(".cache/data/station_pool.bin", 1800)) {
        stationPool->loadSnapshot(".cache/data/station_pool.bin", 0);
    }
    auto elevationService = std::make_shared<ElevationService>(".cache/tiles");
    auto chelsaBaseline =
        std::make_shared<ChelsaBaseline>(".cache/baselines/cog");
    auto windBaseline = std::make_shared<WindBaseline>(".cache/baselines/cog");
    auto cloudBaseline =
        std::make_shared<CloudBaseline>(".cache/baselines/clouds");
    cloudBaseline->refreshGlobalAsync(false);
    auto pressureBaseline = std::make_shared<PressureBaseline>();
    auto humidityBaseline = std::make_shared<HumidityBaseline>(
        ".cache/baselines/cog", chelsaBaseline);
    auto dynamicalBaseline =
        std::make_shared<DynamicalBaseline>(".cache/data/dynamical");
    auto windVectorBaseline = std::make_shared<WindVectorBaseline>();
    auto precipBaseline =
        std::make_shared<PrecipBaseline>(".cache/baselines/cog");

    std::mutex windFieldMutex;
    std::vector<float> pendingWindFieldUV;
    bool windFieldDirty = false;
    auto rebuildWindParticles =
        [&](const std::shared_ptr<const LocalKriging> &speedModel,
            int64_t tsSec, bool hub100m) {
            if (!speedModel || !speedModel->isBuilt()) return;
            std::vector<PoolWindObs> rawVecs;
            stationPool->extractWindVectors(rawVecs);
            auto mslpBaselineFn = [](double latDeg, double lonDeg,
                                     int64_t tSec) {
                return PressureBaseline::baselineMslpHpa(latDeg, lonDeg, tSec);
            };
            auto unitBaselineAt = [&](double latDeg, double lonDeg,
                                      int64_t tSec) -> WindVec2 {
                const WindVec2 g = WindVectorBaseline::geostrophicFromMslp(
                    latDeg, lonDeg, tSec, mslpBaselineFn, true);
                const double gNorm = std::hypot(g.u, g.v);
                if (g.valid && gNorm > 1e-3) {
                    return {g.u / gNorm, g.v / gNorm, true};
                }
                // Fallback mid-latitude westerly unit vector
                return {1.0, 0.0, true};
            };
            std::vector<WindDirSample> dirSamples;
            dirSamples.reserve(rawVecs.size());
            for (const auto &w : rawVecs) {
                if (!WindVectorBaseline::isValidDirectionObs(w.speedMs,
                                                             w.dirFromDeg)) {
                    continue;
                }
                const WindVec2 unitObs =
                    WindVectorBaseline::metDirSpeedToUV(w.dirFromDeg, 1.0);
                const int64_t wTs = (w.timestampSec > 0) ? w.timestampSec : tsSec;
                const WindVec2 baseUnit = unitBaselineAt(w.latDeg, w.lonDeg, wTs);
                WindDirSample ds{};
                ds.latDeg = w.latDeg;
                ds.lonDeg = w.lonDeg;
                ds.elevationM = w.elevationM;
                ds.du = unitObs.u - baseUnit.u;
                ds.dv = unitObs.v - baseUnit.v;
                ds.speedMs = w.speedMs;
                ds.dirFromDeg = w.dirFromDeg;
                ds.timestampSec = wTs;
                ds.stationId = w.stationId;
                ds.noiseVar = WindVectorBaseline::directionNoiseVar(
                    w.speedMs, static_cast<QualityTier>(w.qualityTier));
                dirSamples.push_back(std::move(ds));
            }
            if (dirSamples.empty()) return;
            filterDirectionOutliersCircularMAD(dirSamples);
            WindDirectionKriging dirModel;
            dirModel.build(dirSamples,
                           WindDirectionKriging::defaultVariogramParams());
            constexpr int kW = 256;
            constexpr int kH = 128;
            std::vector<float> uvBuf(static_cast<size_t>(kW) * kH * 2u, 0.0f);
            const unsigned hw = std::thread::hardware_concurrency();
            const unsigned nThreads = std::clamp(hw == 0 ? 4u : hw, 2u, 8u);
            std::atomic<int> nextRow{0};
            std::vector<std::thread> workers;
            workers.reserve(nThreads);
            for (unsigned t = 0; t < nThreads; ++t) {
                workers.emplace_back([&]() {
                    while (true) {
                        const int r =
                            nextRow.fetch_add(1, std::memory_order_relaxed);
                        if (r >= kH) break;
                        const double latDeg =
                            90.0 - (static_cast<double>(r) + 0.5) *
                                       (180.0 / static_cast<double>(kH));
                        for (int c = 0; c < kW; ++c) {
                            const double lonDeg =
                                -180.0 + (static_cast<double>(c) + 0.5) *
                                             (360.0 / static_cast<double>(kW));
                            const double elevM = elevationService->sampleGlobal(
                                latDeg, lonDeg);
                            const double base10m =
                                windBaseline->sample10mCoarseAtTimestamp(
                                    latDeg, lonDeg, tsSec, elevM);
                            const double base100m =
                                hub100m
                                    ? windBaseline->sample100mCoarseAtTimestamp(
                                          latDeg, lonDeg, tsSec, elevM)
                                    : base10m;
                            const KrigingResult kr =
                                (tsSec > 0)
                                    ? speedModel->querySpatioTemporalAt(
                                          latDeg, lonDeg, elevM, tsSec, 16)
                                    : speedModel->query(latDeg, lonDeg, elevM,
                                                        16);
                            const WindDirQueryResult dr =
                                (tsSec > 0)
                                    ? dirModel.querySpatioTemporal(
                                          latDeg, lonDeg, tsSec, 16)
                                    : dirModel.query(latDeg, lonDeg, 16);
                            const WindVec2 baseUnit =
                                unitBaselineAt(latDeg, lonDeg, tsSec);
                            const WindVectorReconstruction rec =
                                WindVectorBaseline::reconstruct(
                                    kr.mean, kr.stdDev, base10m, base100m,
                                    hub100m, baseUnit, dr.duMean, dr.duStd,
                                    dr.dvMean, dr.dvStd);
                            const size_t idx =
                                (static_cast<size_t>(r) * kW + c) * 2u;
                            if (std::isfinite(rec.u) && std::isfinite(rec.v)) {
                                uvBuf[idx + 0] = static_cast<float>(rec.u);
                                uvBuf[idx + 1] = static_cast<float>(rec.v);
                            }
                        }
                    }
                });
            }
            for (auto &w : workers) w.join();
            std::lock_guard<std::mutex> lock(windFieldMutex);
            pendingWindFieldUV = std::move(uvBuf);
            windFieldDirty = true;
        };

    struct DatasetEntry {
        std::string displayName;
        std::string baselineInfo;
        std::string defaultBreakdown;
        BaselineMode baselineMode{BaselineMode::None};
        std::shared_ptr<IDataset> dataset;
        std::shared_ptr<MultiVarDataset> multiVar;
    };

    std::vector<DatasetEntry> datasetRegistry;
    {
        auto tempDs = std::make_shared<MultiVarDataset>(
            stationPool, WeatherVar::Temperature);
        datasetRegistry.push_back(
            {"Temperature (Ground + CHELSA)",
             "Baseline: CHELSA v2.1 (1 km) + Anomaly Kriging", "",
             BaselineMode::ChelsaTemp, tempDs, tempDs});

        auto solarDs = std::make_shared<MultiVarDataset>(
            stationPool, WeatherVar::SolarGhi);
        datasetRegistry.push_back(
            {"Solar Irradiance (Ground + DEM Shadow)",
             "Baseline: DEM Shadow Clear-Sky + 3-Layer Cloud + Kt Kriging", "",
             BaselineMode::SolarClearSky, solarDs, solarDs});

        auto windDs = std::make_shared<MultiVarDataset>(
            stationPool, WeatherVar::WindSpeed);
        datasetRegistry.push_back(
            {"Wind (Ground + Vector Streamlines)",
             "Baseline: 1 km Wind Log-Ratio + Hybrid Polar-Vector Streamlines",
             "", BaselineMode::WindLogRatio, windDs, windDs});

        auto pressDs = std::make_shared<MultiVarDataset>(
            stationPool, WeatherVar::Pressure);
        datasetRegistry.push_back(
            {"Atmospheric Pressure (MSLP)",
             "Baseline: WMO Hypsometric MSLP + Zonal/S2-Tide Anomaly Kriging",
             "", BaselineMode::PressureMslp, pressDs, pressDs});

        auto humDs = std::make_shared<MultiVarDataset>(
            stationPool, WeatherVar::Humidity);
        datasetRegistry.push_back(
            {"Relative Humidity (CHELSA + Td)",
             "Baseline: CHELSA hurs (1 km) + Dew-Point Td Kriging", "",
             BaselineMode::HumidityRh, humDs, humDs});

        auto precipDs = std::make_shared<MultiVarDataset>(
            stationPool, WeatherVar::Precip);
        datasetRegistry.push_back(
            {"Precipitation Rate (CHELSA + Orographic)",
             "Baseline: CHELSA pr (1 km) + Hurdle Log-Ratio Kriging", "",
             BaselineMode::Precipitation, precipDs, precipDs});

        auto cloudDs = std::make_shared<CloudDataset>(cloudBaseline);
        datasetRegistry.push_back(
            {"Cloud Cover (NWP 3-Layer)",
             "Baseline: Open-Meteo 3-Layer Cloud (Low / Mid / High)", "",
             BaselineMode::CloudCover, cloudDs, nullptr});

        if (!csvPath.empty()) {
            auto csv = std::make_shared<CsvDataset>(csvPath);
            datasetRegistry.push_back({"Custom CSV",
                                       "Baseline: None (Raw Kriging)", csvPath,
                                       BaselineMode::None, csv, nullptr});
        }
    }

    UiControlState controls{};
    for (const auto &entry : datasetRegistry) {
        controls.datasetNames.push_back(entry.displayName);
        if (entry.baselineMode == BaselineMode::ChelsaTemp) {
            controls.datasetShortLabels.push_back("Temperature");
        } else if (entry.baselineMode == BaselineMode::SolarClearSky) {
            controls.datasetShortLabels.push_back("Solar");
        } else if (entry.baselineMode == BaselineMode::WindLogRatio) {
            controls.datasetShortLabels.push_back("Wind");
        } else if (entry.baselineMode == BaselineMode::PressureMslp) {
            controls.datasetShortLabels.push_back("Pressure");
        } else if (entry.baselineMode == BaselineMode::HumidityRh) {
            controls.datasetShortLabels.push_back("Humidity");
        } else if (entry.baselineMode == BaselineMode::Precipitation) {
            controls.datasetShortLabels.push_back("Precip");
        } else if (entry.baselineMode == BaselineMode::CloudCover) {
            controls.datasetShortLabels.push_back("Clouds");
        } else {
            controls.datasetShortLabels.push_back("CSV");
        }
    }
    int activeDatasetIdx =
        !csvPath.empty() ? static_cast<int>(datasetRegistry.size() - 1) : 0;
    controls.activeDatasetIndex = activeDatasetIdx;
    {
        const DatasetEntry &e = datasetRegistry[activeDatasetIdx];
        const DatasetDisplayConfig &cfg = e.dataset->displayConfig();
        controls.datasetName = e.displayName;
        controls.datasetUnit = cfg.unit;
        controls.minVal = cfg.minVal;
        controls.maxVal = cfg.maxVal;
        controls.baselineInfo = e.baselineInfo;
        controls.isSolarDataset = (e.baselineMode == BaselineMode::SolarClearSky);
        controls.isWindDataset = (e.baselineMode == BaselineMode::WindLogRatio);
        controls.isCloudDataset = (e.baselineMode == BaselineMode::CloudCover);
        controls.datasetStatus = "Loading DEM & ground stations...";
    }

    InspectorState inspector{};
    ClosePromptState closePrompt{};
    {
        const std::time_t nowSec = std::time(nullptr);
        const std::time_t weekAgo = nowSec - 7 * 86400;
        std::tm tmNow{}, tmStart{};
        gmtime_r(&nowSec, &tmNow);
        gmtime_r(&weekAgo, &tmStart);
        std::snprintf(inspector.startDate, sizeof(inspector.startDate),
                      "%04d-%02d-%02d", tmStart.tm_year + 1900,
                      tmStart.tm_mon + 1, tmStart.tm_mday);
        std::snprintf(inspector.endDate, sizeof(inspector.endDate),
                      "%04d-%02d-%02d", tmNow.tm_year + 1900, tmNow.tm_mon + 1,
                      tmNow.tm_mday);
    }

    std::mutex modelMutex;
    std::shared_ptr<const LocalKriging> activeModel;
    std::shared_ptr<const PrecipHurdleKriging> activePrecipHurdle;
    std::shared_ptr<const std::vector<DataPoint>> activeRawPoints;
    std::shared_ptr<IDataset> activeDatasetPtr =
        datasetRegistry[activeDatasetIdx].dataset;
    BaselineMode activeBaselineMode =
        datasetRegistry[activeDatasetIdx].baselineMode;
    DatasetDisplayConfig activeCfg = activeDatasetPtr->displayConfig();
    int64_t activeSnapshotTimeSec = static_cast<int64_t>(std::time(nullptr));
    std::string pendingStatus;
    std::string pendingBreakdown;
    bool pendingModelReady = false;
    VariogramParams pendingFittedParams{};
    uint64_t modelVersion = 0;

    struct CachedDatasetModel {
        bool valid{false};
        std::shared_ptr<const LocalKriging> model;
        std::shared_ptr<const PrecipHurdleKriging> precipHurdle;
        std::shared_ptr<const std::vector<DataPoint>> rawPoints;
        std::shared_ptr<const std::vector<KrigingSample>> samples;
        VariogramParams fittedParams{};
        DatasetDisplayConfig cfg{};
        std::string breakdown;
        std::string status;
        int64_t snapshotTimeSec{0};
        uint64_t poolVersion{0};
        double solarCloudRho{1.0};
        double l1Rho{0.0};
        double tempTdCorr{0.65};
    };
    std::vector<CachedDatasetModel> datasetCache(datasetRegistry.size());

    std::atomic<double> activeSolarCloudRho{1.0};
    auto makeBaselineConfigLocked = [&](BaselineMode mode,
                                        int64_t tsSec) -> OverlayBaselineConfig {
        OverlayBaselineConfig cfg{};
        cfg.mode = mode;
        cfg.chelsa = chelsaBaseline;
        cfg.wind = windBaseline;
        cfg.cloud = cloudBaseline;
        cfg.pressure = pressureBaseline;
        cfg.humidity = humidityBaseline;
        cfg.precip = precipBaseline;
        cfg.precipHurdle = activePrecipHurdle;
        cfg.dynamical = dynamicalBaseline;
        if (!datasetCache.empty() && datasetCache[0].valid) {
            cfg.tempModel = datasetCache[0].model;
        }
        for (size_t di = 0; di < datasetRegistry.size(); ++di) {
            if (datasetRegistry[di].baselineMode == mode &&
                datasetCache[di].valid) {
                cfg.l1Rho = datasetCache[di].l1Rho;
                cfg.tempTdCorr = datasetCache[di].tempTdCorr;
                break;
            }
        }
        cfg.timestampSec = tsSec;
        cfg.solarTerrainTilted = controls.solarTerrainTilted;
        cfg.solarUseCloudBaseline = controls.solarUseCloudBaseline;
        cfg.solarCloudRho = activeSolarCloudRho.load(std::memory_order_acquire);
        cfg.cloudLayerMode = controls.cloudLayerMode;
        cfg.windHubHeight100m = controls.windHubHeight100m;
        cfg.useSensorData = controls.useSensorData;
        return cfg;
    };
    auto makeBaselineConfig = [&](BaselineMode mode,
                                  int64_t tsSec) -> OverlayBaselineConfig {
        std::lock_guard<std::mutex> lock(modelMutex);
        return makeBaselineConfigLocked(mode, tsSec);
    };

    std::mutex loaderCvMutex;
    std::condition_variable loaderCv;
    std::atomic<uint64_t> loadGen{0};
    std::atomic<uint64_t> loaderDoneGen{0};
    std::atomic<bool> loaderCancelFlag{false};
    std::atomic<bool> vpForceRefreshNext{false};
    std::atomic<int> inFlightSyncs{0};
    std::atomic<bool> vpQueued{false};
    std::atomic<bool> networkOffline{false};
    std::atomic<int64_t> lastLiveSyncTimeSec{0};
    std::atomic<bool> reconnectRefreshRequested{false};
    struct InFlightGuard {
        std::atomic<int> &c;
        explicit InFlightGuard(std::atomic<int> &x) : c(x) {
            c.fetch_add(1, std::memory_order_acq_rel);
        }
        ~InFlightGuard() { c.fetch_sub(1, std::memory_order_acq_rel); }
    };
    int queuedDatasetIdx = -1;
    bool queuedForceRefresh = false;
    uint64_t queuedGen = 0;
    bool loaderStop = false;

    std::thread loaderThread([&]() {
        while (true) {
            int targetIdx = -1;
            bool forceRefresh = false;
            uint64_t gen = 0;
            {
                std::unique_lock<std::mutex> lock(loaderCvMutex);
                loaderCv.wait(lock, [&]() {
                    return loaderStop || queuedDatasetIdx >= 0;
                });
                if (loaderStop) {
                    return;
                }
                targetIdx = queuedDatasetIdx;
                forceRefresh = queuedForceRefresh;
                gen = queuedGen;
                queuedDatasetIdx = -1;
                queuedForceRefresh = false;
            }

            if (targetIdx < 0 ||
                static_cast<size_t>(targetIdx) >= datasetRegistry.size()) {
                continue;
            }

            InFlightGuard syncGuard{inFlightSyncs};
            const auto httpBefore = http_utils::HttpMetrics::global().snapshot();

            if (!elevationService->isGlobalReady()) {
                elevationService->preloadGlobal();
            }
            if (loadGen.load(std::memory_order_acquire) != gen) {
                continue;
            }

            const DatasetEntry &entry = datasetRegistry[targetIdx];
            if (entry.multiVar) {
                std::atomic<bool> onProgressBusy{false};
                std::atomic<int64_t> lastProgressMs{0};
                auto onProgress = [&]() {
                    if (loadGen.load(std::memory_order_acquire) != gen) {
                        return;
                    }
                    if (onProgressBusy.exchange(true, std::memory_order_acq_rel)) {
                        return;
                    }
                    struct BusyResetGuard {
                        std::atomic<bool> &flag;
                        ~BusyResetGuard() {
                            flag.store(false, std::memory_order_release);
                        }
                    } busyGuard{onProgressBusy};

                    const int64_t nowMs =
                        std::chrono::duration_cast<std::chrono::milliseconds>(
                            std::chrono::steady_clock::now().time_since_epoch())
                            .count();
                    const int64_t prevMs =
                        lastProgressMs.load(std::memory_order_acquire);
                    if (prevMs != 0 && (nowMs - prevMs) < 1500) {
                        return;
                    }
                    lastProgressMs.store(nowMs, std::memory_order_release);
                    std::vector<DataPoint> progPts;
                    stationPool->extractVariable(entry.multiVar->variable(), progPts);
                    if (progPts.empty()) {
                        return;
                    }
                    const int64_t progTs = static_cast<int64_t>(std::time(nullptr));
                    BaselineRefs progRefs{chelsaBaseline,
                                          windBaseline,
                                          cloudBaseline,
                                          pressureBaseline,
                                          humidityBaseline,
                                          precipBaseline,
                                          elevationService,
                                          controls.solarUseCloudBaseline};
                    auto progSamples = buildDetrendedSamples(
                        progPts, entry.baselineMode, progRefs, progTs, true);
                    applySpatialMadQc(progSamples, entry.baselineMode);
                    if (progSamples.empty()) {
                        return;
                    }
                    const DatasetDisplayConfig progCfg = entry.dataset->displayConfig();
                    const ElevationPrior elevPrior =
                        elevationPriorForMode(entry.baselineMode, progCfg, true);
                    const auto progPriors =
                        hyperparamPriorsForMode(entry.baselineMode);
                    VariogramParams progVp{};
                    progVp.timeRangeHours = progPriors.timeRangeMeanHours;
                    auto progModel = std::make_shared<LocalKriging>();
                    progModel->build(progSamples, progVp, elevPrior);
                    auto rawCopy = std::make_shared<std::vector<DataPoint>>(progPts);
                    OverlayBaselineConfig progBaseCfg{};
                    bool triggerProgGlobal = false;
                    {
                        std::lock_guard<std::mutex> lock(modelMutex);
                        if (loadGen.load(std::memory_order_acquire) == gen) {
                            activeModel = progModel;
                            activeRawPoints = rawCopy;
                            activeDatasetPtr = entry.dataset;
                            activeBaselineMode = entry.baselineMode;
                            activeCfg = progCfg;
                            activeSnapshotTimeSec = progTs;
                            pendingBreakdown = entry.multiVar->sourceSummary();
                            pendingStatus = "Streaming stations (" +
                                            std::to_string(progPts.size()) + ")...";
                            pendingModelReady = true;
                            ++modelVersion;
                            if (!dataOverlay.hasGlobalData()) {
                                progBaseCfg = makeBaselineConfigLocked(
                                    entry.baselineMode, progTs);
                                triggerProgGlobal = true;
                            }
                        }
                    }
                    if (triggerProgGlobal) {
                        dataOverlay.triggerGlobalRebuild(
                            progModel, elevationService, progBaseCfg);
                    }
                };
                if (loadGen.load(std::memory_order_acquire) == gen) {
                    loaderCancelFlag.store(false, std::memory_order_release);
                }
                if (forceRefresh) {
                    http_utils::setBypassCache(true);
                    stationPool->fetchAllLatest(".cache/data", true, onProgress,
                                                &loaderCancelFlag);
                } else {
                    stationPool->fetchAllLatest(".cache/data", false,
                                                onProgress, &loaderCancelFlag);
                }
            }
            const bool ok = entry.dataset->fetchOrUpdate(".cache/data");
            if (forceRefresh) {
                http_utils::setBypassCache(false);
                vpForceRefreshNext.store(true, std::memory_order_release);
            }
            {
                const auto httpAfter =
                    http_utils::HttpMetrics::global().snapshot();
                const uint64_t liveDelta =
                    httpAfter.liveSuccesses - httpBefore.liveSuccesses;
                const uint64_t errDelta =
                    httpAfter.networkErrors - httpBefore.networkErrors;
                if (liveDelta > 0) {
                    networkOffline.store(false, std::memory_order_release);
                    lastLiveSyncTimeSec.store(
                        static_cast<int64_t>(std::time(nullptr)),
                        std::memory_order_release);
                } else if (errDelta > 0) {
                    networkOffline.store(true, std::memory_order_release);
                }
            }
            if (loadGen.load(std::memory_order_acquire) != gen) {
                continue;
            }

            const DatasetDisplayConfig cfg = entry.dataset->displayConfig();
            const std::vector<DataPoint> &pts = entry.dataset->points();
            const std::string breakdown =
                entry.multiVar ? entry.multiVar->sourceSummary()
                               : entry.defaultBreakdown;
            const int64_t nowTs = static_cast<int64_t>(std::time(nullptr));

            if (ok && !pts.empty()) {
                auto earlyRaw = std::make_shared<std::vector<DataPoint>>(pts);
                std::lock_guard<std::mutex> lock(modelMutex);
                if (loadGen.load(std::memory_order_acquire) == gen) {
                    activeRawPoints = earlyRaw;
                    activeDatasetPtr = entry.dataset;
                    activeBaselineMode = entry.baselineMode;
                    activeCfg = cfg;
                    pendingBreakdown = breakdown;
                    pendingModelReady = true;
                    ++modelVersion;
                }
            }

            if (!ok || pts.empty()) {
                std::lock_guard<std::mutex> lock(modelMutex);
                if (loadGen.load(std::memory_order_acquire) == gen) {
                    activeModel.reset();
                    activeRawPoints.reset();
                    activeDatasetPtr = entry.dataset;
                    activeBaselineMode = entry.baselineMode;
                    activeCfg = cfg;
                    activeSnapshotTimeSec = nowTs;
                    pendingBreakdown = breakdown;
                    pendingStatus = "No observations available";
                    pendingModelReady = true;
                    ++modelVersion;
                    loaderDoneGen.store(gen, std::memory_order_release);
                }
                continue;
            }

            double fittedRho = 1.0;
            std::vector<DataPoint> humidityTdPts;
            if (entry.baselineMode == BaselineMode::HumidityRh) {
                stationPool->extractHumidityTd(humidityTdPts);
            }
            const std::vector<DataPoint> &detrendInputPts =
                (entry.baselineMode == BaselineMode::HumidityRh &&
                 !humidityTdPts.empty())
                    ? humidityTdPts
                    : pts;
            BaselineRefs loadRefs{chelsaBaseline,
                                  windBaseline,
                                  cloudBaseline,
                                  pressureBaseline,
                                  humidityBaseline,
                                  precipBaseline,
                                  elevationService,
                                  controls.solarUseCloudBaseline};
            auto samples = buildDetrendedSamples(
                detrendInputPts, entry.baselineMode, loadRefs, nowTs, true,
                nullptr, &fittedRho);
            applySpatialMadQc(samples, entry.baselineMode);
            if (loadGen.load(std::memory_order_acquire) != gen) {
                continue;
            }

            if (samples.empty()) {
                OverlayBaselineConfig baseCfg{};
                bool buildNightSolar =
                    (entry.baselineMode == BaselineMode::SolarClearSky);
                {
                    std::lock_guard<std::mutex> lock(modelMutex);
                    if (loadGen.load(std::memory_order_acquire) == gen) {
                        activeModel.reset();
                        activeRawPoints =
                            std::make_shared<std::vector<DataPoint>>(pts);
                        activeDatasetPtr = entry.dataset;
                        activeBaselineMode = entry.baselineMode;
                        activeCfg = cfg;
                        activeSnapshotTimeSec = nowTs;
                        pendingBreakdown = breakdown;
                        pendingStatus =
                            buildNightSolar
                                ? "Ready (Night in Europe - 0 W/m2)"
                                : "No valid samples";
                        pendingModelReady = true;
                        ++modelVersion;
                        baseCfg = makeBaselineConfigLocked(entry.baselineMode,
                                                           nowTs);
                    }
                    loaderDoneGen.store(gen, std::memory_order_release);
                }
                if (buildNightSolar) {
                    dataOverlay.triggerGlobalRebuild(nullptr, elevationService,
                                                     baseCfg);
                }
                continue;
            }

            const ElevationPrior elevPrior =
                elevationPriorForMode(entry.baselineMode, cfg, true);
            const LocalKriging::HyperparamPriors priors =
                hyperparamPriorsForMode(entry.baselineMode);
            VariogramParams vp{};
            vp.timeRangeHours = priors.timeRangeMeanHours;
            auto model = std::make_shared<LocalKriging>();
            std::shared_ptr<PrecipHurdleKriging> hurdleModel;
            if (entry.baselineMode == BaselineMode::Precipitation) {
                hurdleModel = buildPrecipHurdleModel(
                    pts, precipBaseline, nowTs, true, true, 46.0, 11.0);
                *model = hurdleModel->wetRateModel();
                if (!model->isBuilt()) {
                    *model = hurdleModel->occurrenceModel();
                }
            } else {
                model->build(samples, vp, elevPrior);
                VariogramParams fitted =
                    model->fitVariogramLOOCV(46.0, 11.0, priors);
                if (fitted.timeRangeHours <= 0.0) {
                    fitted.timeRangeHours = priors.timeRangeMeanHours;
                    model->setVariogramParams(fitted);
                }
            }
            const VariogramParams fitted =
                model->isBuilt() ? model->variogramParams() : vp;

            if (loadGen.load(std::memory_order_acquire) != gen) {
                continue;
            }

            auto rawCopy = std::make_shared<std::vector<DataPoint>>(pts);
            OverlayBaselineConfig baseCfg{};
            {
                std::lock_guard<std::mutex> lock(modelMutex);
                if (loadGen.load(std::memory_order_acquire) != gen) {
                    continue;
                }
                activeModel = model;
                activePrecipHurdle = hurdleModel;
                activeRawPoints = rawCopy;
                activeDatasetPtr = entry.dataset;
                activeBaselineMode = entry.baselineMode;
                activeCfg = cfg;
                activeSnapshotTimeSec = nowTs;
                activeSolarCloudRho.store(fittedRho, std::memory_order_release);
                pendingFittedParams = fitted;
                pendingBreakdown = breakdown;
                pendingStatus = "Ready";
                pendingModelReady = true;
                ++modelVersion;
                baseCfg = makeBaselineConfigLocked(entry.baselineMode, nowTs);
                baseCfg.precipHurdle = hurdleModel;
                if (targetIdx >= 0 &&
                    static_cast<size_t>(targetIdx) < datasetCache.size()) {
                    auto &c = datasetCache[targetIdx];
                    c.valid = true;
                    c.model = activeModel;
                    c.precipHurdle = hurdleModel;
                    c.rawPoints = activeRawPoints;
                    c.samples =
                        std::make_shared<std::vector<KrigingSample>>(samples);
                    c.fittedParams = activeModel ? activeModel->variogramParams()
                                                 : VariogramParams{};
                    c.cfg = activeCfg;
                    c.breakdown = pendingBreakdown;
                    c.status = pendingStatus;
                    c.snapshotTimeSec = activeSnapshotTimeSec;
                    c.solarCloudRho = fittedRho;
                    if (entry.baselineMode == BaselineMode::HumidityRh &&
                        !datasetCache.empty() && datasetCache[0].valid &&
                        datasetCache[0].samples) {
                        c.tempTdCorr =
                            HumidityBaseline::estimateTempTdCorrelation(
                                *datasetCache[0].samples, *c.samples);
                    }
                    c.poolVersion =
                        entry.multiVar
                            ? stationPool->versionFor(
                                  entry.multiVar->variable())
                            : 0;
                    baseCfg.tempTdCorr = c.tempTdCorr;
                }
                loaderDoneGen.store(gen, std::memory_order_release);
            }

            dataOverlay.triggerGlobalRebuild(model, elevationService, baseCfg);
            if (entry.baselineMode == BaselineMode::WindLogRatio) {
                rebuildWindParticles(model, nowTs, baseCfg.windHubHeight100m);
            }
        }
    });

    auto requestDatasetLoad = [&](int idx, bool forceRefresh) {
        if (idx < 0 || static_cast<size_t>(idx) >= datasetRegistry.size()) {
            return;
        }
        activeDatasetIdx = idx;
        controls.activeDatasetIndex = idx;
        const DatasetEntry &e = datasetRegistry[idx];
        const DatasetDisplayConfig &cfg = e.dataset->displayConfig();
        controls.datasetName = e.displayName;
        controls.datasetUnit = cfg.unit;
        controls.minVal = cfg.minVal;
        controls.maxVal = cfg.maxVal;
        controls.baselineInfo = e.baselineInfo;
        controls.isSolarDataset = (e.baselineMode == BaselineMode::SolarClearSky);
        controls.isWindDataset = (e.baselineMode == BaselineMode::WindLogRatio);
        controls.isCloudDataset = (e.baselineMode == BaselineMode::CloudCover);

        const uint64_t nextGen =
            loadGen.fetch_add(1, std::memory_order_acq_rel) + 1;
        loaderCancelFlag.store(true, std::memory_order_release);

        if (forceRefresh) {
            std::lock_guard<std::mutex> lock(modelMutex);
            for (auto &c : datasetCache) {
                c.valid = false;
            }
        }

        if (!forceRefresh) {
            CachedDatasetModel cached;
            {
                std::lock_guard<std::mutex> lock(modelMutex);
                if (datasetCache[idx].valid) {
                    cached = datasetCache[idx];
                }
            }
            if (cached.valid) {
                {
                    std::lock_guard<std::mutex> lock(modelMutex);
                    activeModel = cached.model;
                    activePrecipHurdle = cached.precipHurdle;
                    activeRawPoints = cached.rawPoints;
                    activeDatasetPtr = e.dataset;
                    activeBaselineMode = e.baselineMode;
                    activeCfg = cached.cfg;
                    activeSnapshotTimeSec = cached.snapshotTimeSec;
                    activeSolarCloudRho.store(cached.solarCloudRho,
                                              std::memory_order_release);
                    pendingFittedParams = cached.fittedParams;
                    pendingBreakdown = cached.breakdown;
                    pendingStatus = cached.status;
                    pendingModelReady = true;
                    ++modelVersion;
                }
                loaderDoneGen.store(nextGen, std::memory_order_release);
                dataOverlay.triggerGlobalRebuild(
                    cached.model, elevationService,
                    makeBaselineConfig(e.baselineMode, cached.snapshotTimeSec));
                const uint64_t curVarVer =
                    e.multiVar
                        ? stationPool->versionFor(e.multiVar->variable())
                        : 0;
                if (e.multiVar && curVarVer != cached.poolVersion) {
                    // This variable's pool grew while on another tab: re-extract in background
                    std::lock_guard<std::mutex> lock(loaderCvMutex);
                    queuedDatasetIdx = idx;
                    queuedForceRefresh = false;
                    queuedGen = nextGen;
                    loaderCv.notify_one();
                }
                return;
            }
        }

        std::shared_ptr<const std::vector<DataPoint>> preloadedPts;
        if (!forceRefresh && e.multiVar) {
            std::vector<DataPoint> pts;
            stationPool->extractVariable(e.multiVar->variable(), pts);
            if (!pts.empty()) {
                preloadedPts =
                    std::make_shared<std::vector<DataPoint>>(std::move(pts));
            }
        }
        {
            std::lock_guard<std::mutex> lock(modelMutex);
            activeModel.reset();
            activePrecipHurdle.reset();
            activeRawPoints = preloadedPts;
            activeDatasetPtr = e.dataset;
            activeBaselineMode = e.baselineMode;
            activeCfg = cfg;
            ++modelVersion;
        }
        controls.sourceBreakdown.clear();
        controls.datasetStatus = "Loading " + e.displayName + "...";
        dataOverlay.triggerGlobalRebuild(
            nullptr, elevationService,
            makeBaselineConfig(e.baselineMode, static_cast<int64_t>(std::time(nullptr))));

        {
            std::lock_guard<std::mutex> lock(loaderCvMutex);
            queuedDatasetIdx = idx;
            queuedForceRefresh = forceRefresh;
            queuedGen = nextGen;
        }
        loaderCv.notify_one();
    };

    // Kick off initial async load immediately so globe opens at 120 fps
    requestDatasetLoad(activeDatasetIdx, false);

    // Persistent viewport-adaptive ground station refinement worker (zero main-thread .join())
    struct VpRequest {
        uint64_t seq{0};
        uint64_t gen{0};
        int datasetIdx{-1};
        std::shared_ptr<IDataset> ds;
        DatasetDisplayConfig cfg;
        OverlayBaselineConfig baseCfg;
        int64_t ts{0};
        VariogramParams baseVp;
        bool allowAutoRange{true};
        double viewportSpanKm{0.0};
        double minLat{0.0};
        double maxLat{0.0};
        double minLon{0.0};
        double maxLon{0.0};
        bool forceNetworkRefresh{false};
    };
    std::atomic<uint64_t> vpSeq{0};
    std::mutex vpCvMutex;
    std::mutex viewportFetchMutex;
    std::condition_variable vpCv;
    std::optional<VpRequest> vpPendingReq;
    bool vpStop = false;
    std::thread vpThread([&]() {
        while (true) {
            VpRequest req;
            {
                std::unique_lock<std::mutex> lock(vpCvMutex);
                vpCv.wait(lock, [&]() {
                    return vpStop || vpPendingReq.has_value();
                });
                if (vpStop) {
                    return;
                }
                req = std::move(*vpPendingReq);
                vpPendingReq.reset();
            }

            if (loadGen.load(std::memory_order_acquire) != req.gen ||
                vpSeq.load(std::memory_order_acquire) != req.seq) {
                vpQueued.store(false, std::memory_order_release);
                continue;
            }

            InFlightGuard syncGuard{inFlightSyncs};
            vpQueued.store(false, std::memory_order_release);
            const auto httpBefore = http_utils::HttpMetrics::global().snapshot();

            std::vector<DataPoint> vpPoints;
            bool vpOk = false;
            {
                std::lock_guard<std::mutex> fetchLock(viewportFetchMutex);
                if (req.forceNetworkRefresh) {
                    http_utils::setBypassCache(true);
                }
                vpOk = req.ds->fetchViewportGrid(
                    req.minLat, req.maxLat, req.minLon, req.maxLon,
                    ".cache/data", vpPoints);
                if (req.forceNetworkRefresh) {
                    http_utils::setBypassCache(false);
                }
            }
            {
                const auto httpAfter =
                    http_utils::HttpMetrics::global().snapshot();
                const uint64_t liveDelta =
                    httpAfter.liveSuccesses - httpBefore.liveSuccesses;
                const uint64_t errDelta =
                    httpAfter.networkErrors - httpBefore.networkErrors;
                if (liveDelta > 0) {
                    networkOffline.store(false, std::memory_order_release);
                    lastLiveSyncTimeSec.store(
                        static_cast<int64_t>(std::time(nullptr)),
                        std::memory_order_release);
                } else if (errDelta > 0) {
                    networkOffline.store(true, std::memory_order_release);
                }
            }
            if (!vpOk || vpPoints.empty()) {
                continue;
            }
            if (loadGen.load(std::memory_order_acquire) != req.gen ||
                vpSeq.load(std::memory_order_acquire) != req.seq) {
                continue;
            }

            std::vector<DataPoint> mergedRaw;
            if (std::dynamic_pointer_cast<MultiVarDataset>(req.ds)) {
                mergedRaw = std::move(vpPoints);
            } else {
                mergedRaw = req.ds->points();
                mergedRaw.insert(mergedRaw.end(), vpPoints.begin(),
                                 vpPoints.end());
            }

            // Publish station markers immediately without waiting for Kriging/LOOCV
            {
                auto earlyRaw =
                    std::make_shared<std::vector<DataPoint>>(mergedRaw);
                std::lock_guard<std::mutex> lock(modelMutex);
                if (loadGen.load(std::memory_order_acquire) == req.gen &&
                    vpSeq.load(std::memory_order_acquire) == req.seq) {
                    activeRawPoints = earlyRaw;
                    if (auto mvPtr =
                            std::dynamic_pointer_cast<MultiVarDataset>(req.ds)) {
                        pendingBreakdown = mvPtr->sourceSummary();
                    }
                    pendingModelReady = true;
                    ++modelVersion;
                }
            }

            const GeoBounds fineBounds =
                GeoBounds{req.minLat, req.maxLat, req.minLon, req.maxLon}
                    .paddedByKm(250.0);
            double vpRho = 1.0;
            std::vector<DataPoint> vpHumidityTdPts;
            if (req.baseCfg.mode == BaselineMode::HumidityRh) {
                stationPool->extractHumidityTd(vpHumidityTdPts);
            }
            const std::vector<DataPoint> &vpDetrendInput =
                (req.baseCfg.mode == BaselineMode::HumidityRh &&
                 !vpHumidityTdPts.empty())
                    ? vpHumidityTdPts
                    : mergedRaw;
            BaselineRefs vpRefs{chelsaBaseline,
                                windBaseline,
                                cloudBaseline,
                                pressureBaseline,
                                humidityBaseline,
                                precipBaseline,
                                elevationService,
                                req.baseCfg.solarUseCloudBaseline};
            auto mergedSamples = buildDetrendedSamples(
                vpDetrendInput, req.baseCfg.mode, vpRefs, req.ts, true,
                &fineBounds, &vpRho);
            applySpatialMadQc(mergedSamples, req.baseCfg.mode);
            if (mergedSamples.empty()) {
                auto rawCopy = std::make_shared<std::vector<DataPoint>>(
                    std::move(mergedRaw));
                std::lock_guard<std::mutex> lock(modelMutex);
                activeRawPoints = rawCopy;
                auto mvPtr =
                    std::dynamic_pointer_cast<MultiVarDataset>(req.ds);
                if (mvPtr) {
                    pendingBreakdown = mvPtr->sourceSummary();
                }
                pendingModelReady = true;
                ++modelVersion;
                continue;
            }

            const ElevationPrior elevPrior =
                elevationPriorForMode(req.baseCfg.mode, req.cfg, true);
            const LocalKriging::HyperparamPriors priors =
                hyperparamPriorsForMode(req.baseCfg.mode);
            VariogramParams vp = req.baseVp;
            if (vp.timeRangeHours <= 0.0) {
                vp.timeRangeHours = priors.timeRangeMeanHours;
            }
            if (req.allowAutoRange) {
                vp.rangeKm = std::min<double>(
                    vp.rangeKm, std::max(15.0, req.viewportSpanKm * 0.45));
            }

            auto refined = std::make_shared<LocalKriging>();
            std::shared_ptr<PrecipHurdleKriging> refinedHurdle;
            if (req.baseCfg.mode == BaselineMode::Precipitation) {
                refinedHurdle = buildPrecipHurdleModel(
                    mergedRaw, precipBaseline, req.ts, true, req.allowAutoRange,
                    0.5 * (req.minLat + req.maxLat),
                    0.5 * (req.minLon + req.maxLon));
                *refined = refinedHurdle->wetRateModel();
                if (!refined->isBuilt()) {
                    *refined = refinedHurdle->occurrenceModel();
                }
                if (refined->isBuilt()) {
                    vp = refined->variogramParams();
                }
            } else {
                refined->build(mergedSamples, vp, elevPrior);
                if (req.allowAutoRange) {
                    vp = refined->fitVariogramLOOCV(
                        0.5 * (req.minLat + req.maxLat),
                        0.5 * (req.minLon + req.maxLon), priors);
                    if (vp.timeRangeHours <= 0.0) {
                        vp.timeRangeHours = priors.timeRangeMeanHours;
                        refined->setVariogramParams(vp);
                    }
                }
            }

            auto rawCopy =
                std::make_shared<std::vector<DataPoint>>(std::move(mergedRaw));
            {
                std::lock_guard<std::mutex> lock(modelMutex);
                if (loadGen.load(std::memory_order_acquire) != req.gen ||
                    vpSeq.load(std::memory_order_acquire) != req.seq) {
                    continue;
                }
                activeModel = refined;
                activePrecipHurdle = refinedHurdle;
                activeRawPoints = rawCopy;
                pendingFittedParams = vp;
                auto mvPtr =
                    std::dynamic_pointer_cast<MultiVarDataset>(req.ds);
                if (mvPtr) {
                    pendingBreakdown = mvPtr->sourceSummary();
                } else {
                    pendingBreakdown =
                        "+" + std::to_string(vpPoints.size()) + " viewport";
                }
                pendingStatus = "Ready (viewport refined)";
                pendingModelReady = true;
                activeSolarCloudRho.store(vpRho, std::memory_order_release);
                ++modelVersion;
                if (req.datasetIdx >= 0 &&
                    static_cast<size_t>(req.datasetIdx) < datasetCache.size()) {
                    auto &c = datasetCache[req.datasetIdx];
                    c.valid = true;
                    c.model = refined;
                    c.precipHurdle = refinedHurdle;
                    c.rawPoints = rawCopy;
                    c.fittedParams = vp;
                    c.cfg = req.cfg;
                    c.breakdown = pendingBreakdown;
                    c.status = pendingStatus;
                    c.snapshotTimeSec = req.ts;
                    c.solarCloudRho = vpRho;
                    c.poolVersion =
                        mvPtr ? stationPool->versionFor(mvPtr->variable()) : 0;
                }
            }

            req.baseCfg.precipHurdle = refinedHurdle;
            dataOverlay.triggerGlobalRebuild(refined, elevationService,
                                             req.baseCfg);
            if (req.baseCfg.mode == BaselineMode::WindLogRatio) {
                rebuildWindParticles(refined, req.ts,
                                     req.baseCfg.windHubHeight100m);
            }
        }
    });

    std::mutex reconnectMutex;
    std::condition_variable reconnectCv;
    bool reconnectStop = false;
    std::thread reconnectThread([&]() {
        while (true) {
            {
                std::unique_lock<std::mutex> lock(reconnectMutex);
                if (reconnectCv.wait_for(lock, std::chrono::seconds(6),
                                         [&]() { return reconnectStop; })) {
                    return;
                }
            }
            if (networkOffline.load(std::memory_order_acquire) &&
                inFlightSyncs.load(std::memory_order_acquire) == 0) {
                if (http_utils::probeConnectivity()) {
                    networkOffline.store(false, std::memory_order_release);
                    reconnectRefreshRequested.store(true,
                                                    std::memory_order_release);
                }
            }
        }
    });
    double vpLastCamLat = 1e9;
    double vpLastCamLon = 1e9;
    double vpLastCamAlt = 1e9;
    double vpSteadySeconds = 0.0;
    std::string vpLastKey;
    uint64_t vpLastLoadGen = 0;

    // Persistent async right-click detailed elevation + DEM horizon + kriging worker
    struct InspectProgress {
        std::mutex mutex;
        bool dirty{false};
        uint64_t seq{0};
        float progress{0.0f};
        std::string status;
    } inspectProgress;
    struct InspectUpdate {
        std::mutex mutex;
        bool ready{false};
        uint64_t seq{0};
        double elevM{0.0};
        HorizonProfile horizon{};
        bool hasHorizon{false};
        KrigingResult res{};
        CloudSample cloudSample{};
        bool hasCloudSample{false};
        double cloudTransmittance{1.0};
    } inspectUpdate;
    struct InspectRequest {
        uint64_t seq{0};
        double hitLat{0.0};
        double hitLon{0.0};
        std::shared_ptr<IDataset> ds;
        DatasetDisplayConfig cfg{};
        VariogramParams baseVp{};
        bool allowAutoRange{true};
        std::shared_ptr<const std::vector<DataPoint>> rawPoints;
        OverlayBaselineConfig baseCfg{};
        int64_t ts{0};
    };
    std::atomic<uint64_t> inspectSeq{0};
    std::mutex inspectCvMutex;
    std::condition_variable inspectCv;
    std::optional<InspectRequest> inspectPendingReq;
    bool inspectStop = false;
    auto reportInspectProgress = [&](uint64_t seq, float prog,
                                     const std::string &msg) {
        std::lock_guard<std::mutex> lock(inspectProgress.mutex);
        inspectProgress.seq = seq;
        inspectProgress.progress = prog;
        inspectProgress.status = msg;
        inspectProgress.dirty = true;
    };
    std::thread inspectThread([&]() {
        struct CachedInspectModel {
            bool valid{false};
            double centerLat{0.0};
            double centerLon{0.0};
            int64_t ts{0};
            std::chrono::steady_clock::time_point builtAt{};
            std::shared_ptr<IDataset> ds;
            std::shared_ptr<const std::vector<DataPoint>> rawPoints;
            OverlayBaselineConfig baseCfg{};
            VariogramParams baseVp{};
            bool allowAutoRange{true};
            std::vector<DataPoint> mergedPts;
            std::unique_ptr<LocalKriging> localModel;
            std::shared_ptr<PrecipHurdleKriging> precipHurdle;
            double localRho{0.0};
            double localL1Rho{0.0};
        };
        CachedInspectModel inspectCache;

        while (true) {
            InspectRequest req;
            {
                std::unique_lock<std::mutex> lock(inspectCvMutex);
                inspectCv.wait(lock, [&]() {
                    return inspectStop || inspectPendingReq.has_value();
                });
                if (inspectStop) {
                    return;
                }
                req = std::move(*inspectPendingReq);
                inspectPendingReq.reset();
            }

            if (inspectSeq.load(std::memory_order_acquire) != req.seq) {
                continue;
            }

            // Stage 1: High-res elevation & 36-sector DEM horizon
            reportInspectProgress(req.seq, 0.15f,
                                  "Sampling high-res elevation...");
            const uint8_t inspectDemZoom =
                (req.baseCfg.mode == BaselineMode::SolarClearSky) ? 14 : 12;
            const double detElev = elevationService->sampleDetailed(
                req.hitLat, req.hitLon, inspectDemZoom);
            if (inspectSeq.load(std::memory_order_acquire) != req.seq) {
                continue;
            }
            HorizonProfile hp{};
            bool computedHp = false;
            if (req.baseCfg.mode == BaselineMode::SolarClearSky) {
                hp = computeHorizonProfile(req.hitLat, req.hitLon,
                                           *elevationService);
                computedHp = true;
            }
            if (inspectSeq.load(std::memory_order_acquire) != req.seq) {
                continue;
            }

            // Check if cached local stations & fitted Kriging model can be reused
            const double cacheDistKm =
                inspectCache.valid
                    ? kriging_math::chordalDistance(
                          kriging_math::latLonToUnitSphere(req.hitLat,
                                                           req.hitLon),
                          kriging_math::latLonToUnitSphere(
                              inspectCache.centerLat, inspectCache.centerLon)) *
                          6371.0
                    : 1e9;
            const double cacheAgeSec =
                inspectCache.valid
                    ? std::chrono::duration<double>(
                          std::chrono::steady_clock::now() -
                          inspectCache.builtAt)
                          .count()
                    : 1e9;
            const bool cacheHit =
                inspectCache.valid && cacheDistKm <= 25.0 &&
                cacheAgeSec < 300.0 && req.ds == inspectCache.ds &&
                req.rawPoints == inspectCache.rawPoints &&
                req.ts == inspectCache.ts &&
                req.allowAutoRange == inspectCache.allowAutoRange &&
                req.baseCfg.mode == inspectCache.baseCfg.mode &&
                req.baseCfg.useSensorData == inspectCache.baseCfg.useSensorData &&
                req.baseCfg.solarUseCloudBaseline ==
                    inspectCache.baseCfg.solarUseCloudBaseline &&
                req.baseCfg.solarTerrainTilted ==
                    inspectCache.baseCfg.solarTerrainTilted &&
                req.baseCfg.cloudLayerMode ==
                    inspectCache.baseCfg.cloudLayerMode &&
                req.baseCfg.windHubHeight100m ==
                    inspectCache.baseCfg.windHubHeight100m &&
                req.baseVp.kernel == inspectCache.baseVp.kernel &&
                req.baseVp.rangeKm == inspectCache.baseVp.rangeKm &&
                req.baseVp.sill == inspectCache.baseVp.sill &&
                req.baseVp.nugget == inspectCache.baseVp.nugget &&
                req.baseVp.timeRangeHours ==
                    inspectCache.baseVp.timeRangeHours;

            OverlayBaselineConfig localBaseCfg = req.baseCfg;
            KrigingResult detRaw{};
            const DemTerrainFeatures inspectSiteFeat =
                elevationService
                    ? elevationService->sampleTerrainFeatures(req.hitLat,
                                                              req.hitLon, 10)
                    : DemTerrainFeatures{};
            auto inspectQueryCov = [&](BaselineMode m, double &outCov) -> uint8_t {
                if (!inspectSiteFeat.valid) return 0;
                if (m == BaselineMode::ChelsaTemp ||
                    m == BaselineMode::HumidityRh) {
                    outCov = inspectSiteFeat.tpiKm;
                    return 1;
                }
                if (m == BaselineMode::WindLogRatio) {
                    outCov = directionalExposureRad(inspectSiteFeat,
                                                    localBaseCfg.windFromDeg);
                    return 1;
                }
                return 0;
            };

            if (cacheHit) {
                reportInspectProgress(req.seq, 0.85f,
                                      "Querying cached kriging model...");
                if (localBaseCfg.mode == BaselineMode::SolarClearSky) {
                    localBaseCfg.solarCloudRho = inspectCache.localRho;
                }
                localBaseCfg.l1Rho = inspectCache.localL1Rho;
                if (localBaseCfg.mode == BaselineMode::Precipitation) {
                    localBaseCfg.precipHurdle = inspectCache.precipHurdle;
                }
                if (localBaseCfg.mode == BaselineMode::Precipitation &&
                    localBaseCfg.useSensorData && inspectCache.precipHurdle &&
                    inspectCache.precipHurdle->isBuilt()) {
                    detRaw.valid = true;
                } else if (localBaseCfg.useSensorData && inspectCache.localModel) {
                    double qCov = 0.0;
                    const uint8_t nQCov =
                        inspectQueryCov(localBaseCfg.mode, qCov);
                    detRaw = (req.ts > 0)
                                 ? inspectCache.localModel->querySpatioTemporalAt(
                                       req.hitLat, req.hitLon, detElev, req.ts,
                                       24, nQCov > 0 ? &qCov : nullptr, nQCov)
                                 : inspectCache.localModel->query(
                                       req.hitLat, req.hitLon, detElev, 24,
                                       nQCov > 0 ? &qCov : nullptr, nQCov);
                } else {
                    detRaw = queryModelOrBaseline(nullptr, localBaseCfg,
                                                  req.hitLat, req.hitLon,
                                                  detElev);
                }
            } else {
                // Stage 2: Zoom-independent local station fetch + local cloud patch
                reportInspectProgress(req.seq, 0.35f,
                                      "Fetching local weather stations...");
                constexpr double kPi = 3.14159265358979323846;
                const double halfLat = 1.5;
                const double halfLon = std::clamp(
                    1.5 / std::max(0.2, std::cos(req.hitLat * kPi / 180.0)), 1.5,
                    10.0);
                const double localMinLat = std::max(-85.0, req.hitLat - halfLat);
                const double localMaxLat = std::min(85.0, req.hitLat + halfLat);
                const double localMinLon = std::max(-180.0, req.hitLon - halfLon);
                const double localMaxLon = std::min(180.0, req.hitLon + halfLon);

                std::vector<DataPoint> mergedPts;
                if (req.ds && req.baseCfg.useSensorData &&
                    req.baseCfg.mode != BaselineMode::CloudCover) {
                    std::vector<DataPoint> localPts;
                    {
                        std::lock_guard<std::mutex> fetchLock(
                            viewportFetchMutex);
                        req.ds->fetchViewportGrid(localMinLat, localMaxLat,
                                                  localMinLon, localMaxLon,
                                                  ".cache/data", localPts);
                    }
                    if (std::dynamic_pointer_cast<MultiVarDataset>(req.ds) &&
                        !localPts.empty()) {
                        mergedPts = std::move(localPts);
                    } else {
                        if (req.rawPoints) {
                            mergedPts = *req.rawPoints;
                        }
                        mergedPts.insert(mergedPts.end(), localPts.begin(),
                                         localPts.end());
                    }
                } else if (req.rawPoints) {
                    mergedPts = *req.rawPoints;
                }
                if (inspectSeq.load(std::memory_order_acquire) != req.seq) {
                    continue;
                }

                if ((req.baseCfg.mode == BaselineMode::SolarClearSky &&
                     req.baseCfg.solarUseCloudBaseline) ||
                    req.baseCfg.mode == BaselineMode::CloudCover) {
                    if (cloudBaseline) {
                        cloudBaseline->refreshLocalPatchSync(
                            localMinLat, localMaxLat, localMinLon, localMaxLon);
                    }
                }
                if (inspectSeq.load(std::memory_order_acquire) != req.seq) {
                    continue;
                }

                // Stage 3: Detrend & QC local stations at 1 km resolution
                reportInspectProgress(req.seq, 0.65f,
                                      "Detrending & QC local stations...");
                const GeoBounds localBounds{localMinLat, localMaxLat,
                                            localMinLon, localMaxLon};
                double localRho = req.baseCfg.solarCloudRho;
                double localL1Rho = 0.0;
                std::vector<KrigingSample> localSamples;
                if (req.baseCfg.useSensorData &&
                    req.baseCfg.mode != BaselineMode::CloudCover &&
                    !mergedPts.empty()) {
                    std::vector<DataPoint> humTdPts;
                    if (req.baseCfg.mode == BaselineMode::HumidityRh) {
                        stationPool->extractHumidityTd(humTdPts);
                    }
                    const std::vector<DataPoint> &rawDetrendSrc =
                        (req.baseCfg.mode == BaselineMode::HumidityRh &&
                         !humTdPts.empty())
                            ? humTdPts
                            : mergedPts;
                    // Prune to at most the 160 nearest stations to the inspected
                    // point (preferring stations inside localBounds) so
                    // buildDetrendedSamples never triggers global DEM/COG HTTP
                    // fetches for far-field stations unused by k=24 Kriging.
                    std::vector<DataPoint> prunedDetrendSrc;
                    {
                        const glm::dvec3 qUnit =
                            kriging_math::latLonToUnitSphere(req.hitLat,
                                                             req.hitLon);
                        std::vector<std::pair<double, size_t>> inBoundsIdx;
                        std::vector<std::pair<double, size_t>> allIdx;
                        inBoundsIdx.reserve(
                            std::min<size_t>(rawDetrendSrc.size(), 512));
                        allIdx.reserve(rawDetrendSrc.size());
                        for (size_t i = 0; i < rawDetrendSrc.size(); ++i) {
                            const auto &p = rawDetrendSrc[i];
                            const double d = kriging_math::chordalDistance(
                                qUnit, kriging_math::latLonToUnitSphere(
                                           p.latDeg, p.lonDeg));
                            allIdx.emplace_back(d, i);
                            if (p.latDeg >= localBounds.minLat &&
                                p.latDeg <= localBounds.maxLat &&
                                p.lonDeg >= localBounds.minLon &&
                                p.lonDeg <= localBounds.maxLon) {
                                inBoundsIdx.emplace_back(d, i);
                            }
                        }
                        auto &pool =
                            (inBoundsIdx.size() >= 24) ? inBoundsIdx : allIdx;
                        constexpr size_t kMaxLocalInspectStations = 64;
                        const size_t keepN =
                            std::min(pool.size(), kMaxLocalInspectStations);
                        if (pool.size() > keepN) {
                            std::nth_element(
                                pool.begin(),
                                pool.begin() + static_cast<ptrdiff_t>(keepN),
                                pool.end());
                            pool.resize(keepN);
                        }
                        prunedDetrendSrc.reserve(keepN);
                        for (size_t i = 0; i < keepN; ++i) {
                            prunedDetrendSrc.push_back(
                                rawDetrendSrc[pool[i].second]);
                        }
                    }
                    BaselineRefs inspectRefs{chelsaBaseline,
                                             windBaseline,
                                             cloudBaseline,
                                             pressureBaseline,
                                             humidityBaseline,
                                             precipBaseline,
                                             elevationService,
                                             req.baseCfg.solarUseCloudBaseline,
                                             localBaseCfg.windFromDeg};
                    L1OffsetCallback liveL1Cb;
                    if (dynamicalBaseline &&
                        (req.baseCfg.mode == BaselineMode::ChelsaTemp ||
                         req.baseCfg.mode == BaselineMode::HumidityRh ||
                         req.baseCfg.mode == BaselineMode::PressureMslp ||
                         req.baseCfg.mode == BaselineMode::WindLogRatio)) {
                        liveL1Cb = [&](double, double, int64_t ts,
                                       double &outL1) -> bool {
                            DynamicalVar dVar = DynamicalVar::Temperature;
                            if (req.baseCfg.mode == BaselineMode::HumidityRh) {
                                dVar = DynamicalVar::DewPoint;
                            } else if (req.baseCfg.mode ==
                                       BaselineMode::PressureMslp) {
                                dVar = DynamicalVar::PressureMslp;
                            } else if (req.baseCfg.mode ==
                                       BaselineMode::WindLogRatio) {
                                dVar = DynamicalVar::WindLogSpeed;
                            }
                            return dynamicalBaseline->sampleLiveAnomaly(
                                req.hitLat, req.hitLon, ts, dVar, outL1);
                        };
                    }
                    localSamples = buildDetrendedSamples(
                        prunedDetrendSrc, req.baseCfg.mode, inspectRefs, req.ts,
                        false, &localBounds, &localRho, liveL1Cb,
                        &localL1Rho);
                    applySpatialMadQc(localSamples, req.baseCfg.mode);
                    localBaseCfg.l1Rho = localL1Rho;
                    if (req.baseCfg.mode == BaselineMode::HumidityRh) {
                        std::shared_ptr<const std::vector<KrigingSample>>
                            tempSampsPtr;
                        {
                            std::lock_guard<std::mutex> lock(modelMutex);
                            if (!datasetCache.empty() &&
                                datasetCache[0].valid) {
                                tempSampsPtr = datasetCache[0].samples;
                            }
                        }
                        if (tempSampsPtr) {
                            localBaseCfg.tempTdCorr =
                                HumidityBaseline::estimateTempTdCorrelation(
                                    *tempSampsPtr, localSamples);
                        }
                    }
                }
                if (inspectSeq.load(std::memory_order_acquire) != req.seq) {
                    continue;
                }

                if (req.baseCfg.mode == BaselineMode::SolarClearSky) {
                    localBaseCfg.solarCloudRho = localRho;
                }

                // Stage 4: Fit dedicated local Kriging model & reconstruct
                reportInspectProgress(req.seq, 0.85f,
                                      "Fitting local kriging model...");
                std::unique_ptr<LocalKriging> localModel;
                std::shared_ptr<PrecipHurdleKriging> localHurdle;
                if (localBaseCfg.mode == BaselineMode::Precipitation &&
                    localBaseCfg.useSensorData && !mergedPts.empty()) {
                    localHurdle = buildPrecipHurdleModel(
                        mergedPts, precipBaseline, req.ts, false,
                        req.allowAutoRange, req.hitLat, req.hitLon);
                    localBaseCfg.precipHurdle = localHurdle;
                    detRaw.valid = localHurdle && localHurdle->isBuilt();
                } else if (localBaseCfg.useSensorData && !localSamples.empty()) {
                    localModel = std::make_unique<LocalKriging>();
                    const ElevationPrior ep =
                        elevationPriorForMode(localBaseCfg.mode, req.cfg);
                    const LocalKriging::HyperparamPriors priors =
                        hyperparamPriorsForMode(localBaseCfg.mode);
                    VariogramParams localVp = req.baseVp;
                    localVp.timeRangeHours = priors.timeRangeMeanHours;
                    localModel->build(localSamples, localVp, ep);
                    if (req.allowAutoRange && localSamples.size() >= 12) {
                        VariogramParams fittedLocal =
                            localModel->fitVariogramLOOCV(
                                req.hitLat, req.hitLon, priors);
                        if (fittedLocal.timeRangeHours <= 0.0) {
                            fittedLocal.timeRangeHours =
                                priors.timeRangeMeanHours;
                            localModel->setVariogramParams(fittedLocal);
                        }
                    }
                    double qCov = 0.0;
                    const uint8_t nQCov =
                        inspectQueryCov(localBaseCfg.mode, qCov);
                    detRaw = (req.ts > 0)
                                 ? localModel->querySpatioTemporalAt(
                                       req.hitLat, req.hitLon, detElev, req.ts,
                                       24, nQCov > 0 ? &qCov : nullptr, nQCov)
                                 : localModel->query(
                                       req.hitLat, req.hitLon, detElev, 24,
                                       nQCov > 0 ? &qCov : nullptr, nQCov);
                } else {
                    detRaw = queryModelOrBaseline(nullptr, localBaseCfg,
                                                  req.hitLat, req.hitLon,
                                                  detElev);
                }
                if (inspectSeq.load(std::memory_order_acquire) != req.seq) {
                    continue;
                }

                inspectCache.valid = true;
                inspectCache.centerLat = req.hitLat;
                inspectCache.centerLon = req.hitLon;
                inspectCache.ts = req.ts;
                inspectCache.builtAt = std::chrono::steady_clock::now();
                inspectCache.ds = req.ds;
                inspectCache.rawPoints = req.rawPoints;
                inspectCache.baseCfg = req.baseCfg;
                inspectCache.baseVp = req.baseVp;
                inspectCache.allowAutoRange = req.allowAutoRange;
                inspectCache.mergedPts = std::move(mergedPts);
                inspectCache.localModel = std::move(localModel);
                inspectCache.precipHurdle = std::move(localHurdle);
                inspectCache.localRho = localRho;
                inspectCache.localL1Rho = localL1Rho;
            }
            if (inspectSeq.load(std::memory_order_acquire) != req.seq) {
                continue;
            }

            KrigingResult detRec = reconstructKrigingResult(
                localBaseCfg, detRaw, req.hitLat, req.hitLon, detElev, req.ts,
                computedHp ? &hp : nullptr, false);
            if (localBaseCfg.mode == BaselineMode::SolarClearSky &&
                detRec.mean <= 0.0 && !inspectCache.mergedPts.empty()) {
                const glm::dvec3 qUnit =
                    kriging_math::latLonToUnitSphere(req.hitLat, req.hitLon);
                double minChord = 1e9;
                for (const auto &rp : inspectCache.mergedPts) {
                    const double d = kriging_math::chordalDistance(
                        qUnit,
                        kriging_math::latLonToUnitSphere(rp.latDeg, rp.lonDeg));
                    if (d < minChord) minChord = d;
                }
                if (minChord < 1e8) {
                    detRec.nearestKm = minChord * 6371.0;
                    detRec.stationsUsed = 0;
                }
            }

            CloudSample csCloud{};
            bool hasCloud = false;
            double cloudTrans = 1.0;
            if (cloudBaseline) {
                csCloud = cloudBaseline->sample(req.hitLat, req.hitLon, req.ts);
                if (csCloud.valid) {
                    hasCloud = true;
                    const SolarAngles sa =
                        computeSolarAngles(req.hitLat, req.hitLon, req.ts);
                    const double sinElev = std::sin(std::max(0.0, sa.elevRad));
                    const double albedo = estimateSurfaceAlbedo(
                        req.hitLat, detElev,
                        ChelsaBaseline::dayOfYearFromTimestamp(req.ts));
                    cloudTrans =
                        evaluateCloudTransmission(csCloud.low, csCloud.mid,
                                                  csCloud.high, sinElev, albedo)
                            .ktCloud;
                }
            }
            if (inspectSeq.load(std::memory_order_acquire) != req.seq) {
                continue;
            }

            // Stage 5: Publish high-precision result
            {
                std::lock_guard<std::mutex> lock(inspectUpdate.mutex);
                if (inspectSeq.load(std::memory_order_acquire) == req.seq) {
                    inspectUpdate.seq = req.seq;
                    inspectUpdate.elevM = detElev;
                    inspectUpdate.horizon = hp;
                    inspectUpdate.hasHorizon = computedHp;
                    inspectUpdate.res = detRec;
                    inspectUpdate.cloudSample = csCloud;
                    inspectUpdate.hasCloudSample = hasCloud;
                    inspectUpdate.cloudTransmittance = cloudTrans;
                    inspectUpdate.ready = true;
                }
            }
            reportInspectProgress(req.seq, 1.0f, "Done");
        }
    });

    // Async folder browse dialog state
    FolderDialogState folderDialog;
    FolderDialogState solarFolderDialog;

    // Async cloud baseline / toggle Kriging rebuild worker
    struct CloudRebuildRequest {
        uint64_t gen{0};
        std::shared_ptr<const LocalKriging> currentModel;
        std::shared_ptr<const std::vector<DataPoint>> rawPoints;
        DatasetDisplayConfig cfg;
        int64_t snapshotTs{0};
        bool solarUseCloud{true};
    };
    std::mutex cloudRebuildCvMutex;
    std::condition_variable cloudRebuildCv;
    std::optional<CloudRebuildRequest> cloudRebuildPendingReq;
    bool cloudRebuildStop = false;
    std::thread cloudRebuildThread([&]() {
        while (true) {
            CloudRebuildRequest req;
            {
                std::unique_lock<std::mutex> lock(cloudRebuildCvMutex);
                cloudRebuildCv.wait(lock, [&]() {
                    return cloudRebuildStop || cloudRebuildPendingReq.has_value();
                });
                if (cloudRebuildStop) {
                    return;
                }
                req = std::move(*cloudRebuildPendingReq);
                cloudRebuildPendingReq.reset();
            }
            if (loadGen.load(std::memory_order_acquire) != req.gen ||
                !req.rawPoints || req.rawPoints->empty()) {
                continue;
            }
            double reRho = 1.0;
            BaselineRefs reRefs{chelsaBaseline,
                                windBaseline,
                                cloudBaseline,
                                pressureBaseline,
                                humidityBaseline,
                                precipBaseline,
                                elevationService,
                                req.solarUseCloud};
            auto reSamples = buildDetrendedSamples(
                *req.rawPoints, BaselineMode::SolarClearSky, reRefs,
                req.snapshotTs, true, nullptr, &reRho);
            applySpatialMadQc(reSamples, BaselineMode::SolarClearSky);
            if (loadGen.load(std::memory_order_acquire) != req.gen ||
                reSamples.empty()) {
                continue;
            }
            const ElevationPrior ep = elevationPriorForMode(
                BaselineMode::SolarClearSky, req.cfg, true);
            auto reModel = std::make_shared<LocalKriging>();
            VariogramParams vp =
                (req.currentModel && req.currentModel->isBuilt())
                    ? req.currentModel->variogramParams()
                    : VariogramParams{};
            vp.timeRangeHours =
                hyperparamPriorsForMode(BaselineMode::SolarClearSky)
                    .timeRangeMeanHours;
            reModel->build(reSamples, vp, ep);
            OverlayBaselineConfig baseCfg{};
            {
                std::lock_guard<std::mutex> lock(modelMutex);
                if (loadGen.load(std::memory_order_acquire) != req.gen) {
                    continue;
                }
                activeModel = reModel;
                activeSolarCloudRho.store(reRho, std::memory_order_release);
                pendingStatus = "Ready";
                pendingModelReady = true;
                ++modelVersion;
                baseCfg = makeBaselineConfigLocked(BaselineMode::SolarClearSky,
                                                   req.snapshotTs);
            }
            dataOverlay.triggerGlobalRebuild(reModel, elevationService,
                                             baseCfg);
        }
    });

    // Async CSV spatio-temporal export state
    struct ExportSyncState {
        std::mutex mutex;
        std::atomic<bool> active{false};
        std::atomic<bool> cancelRequested{false};
        std::atomic<float> progress{0.0f};
        std::string status;
        std::vector<float> previewValues;
        std::string previewLabel;
        std::string lastOutputPath;
        bool autoOpenOnFinish{false};
        bool finished{false};
    } exportSync;
    std::thread exportThread;
    ExportWindowState exportWin;
    SolarAnalysisState solarState;
    std::thread solarThread;
    std::atomic<bool> solarCancelFlag{false};
    std::mutex solarSyncMutex;
    float solarSyncProgress{0.0f};
    std::string solarSyncStatus;
    std::string solarSyncPdfPath;
    bool solarSyncAutoOpen = false;
    bool solarSyncRunning{false};

    std::thread searchThread;
    std::mutex searchSyncMutex;
    bool searchSyncRunning{false};
    bool searchSyncReady{false};
    std::string searchSyncStatus;
    std::vector<UiControlState::SearchResult> searchSyncResults;

    auto applyPvConfigToUi = [](const pv::PvSystemConfig &cfg, SolarAnalysisState &s) {
        s.planes.clear();
        for (const auto &p : cfg.planes) {
            SolarAnalysisState::RoofSide rs;
            std::snprintf(rs.name, sizeof(rs.name), "%s", p.name.c_str());
            rs.tiltDeg = static_cast<float>(p.tilt_deg);
            rs.azimuthDeg = static_cast<float>(p.azimuth_deg);
            rs.ratedKwp = static_cast<float>(p.rated_kwp);
            s.planes.push_back(rs);
        }
        if (s.planes.empty()) {
            s.planes.push_back(SolarAnalysisState::RoofSide{});
        }
        if (cfg.mounting_type == "ventilated_roof") {
            s.mountingTypeIndex = 1;
        } else if (cfg.mounting_type == "flush_bipv") {
            s.mountingTypeIndex = 2;
        } else {
            s.mountingTypeIndex = 0;
        }
        s.noctOverrideEnabled = (cfg.noct_override_c > 0.0);
        s.noctOverrideC = static_cast<float>(
            cfg.noct_override_c > 0.0 ? cfg.noct_override_c : 45.0);
        s.tempCoeffPctPerC = static_cast<float>(cfg.temp_coeff_pct_per_c);
        s.iamB0 = static_cast<float>(cfg.iam_b0);
        s.systemLossPct = static_cast<float>(cfg.system_loss_pct);
        s.inverterEffPct = static_cast<float>(cfg.inverter_eff_pct);
        s.inverterAcMaxKw = static_cast<float>(cfg.inverter_ac_max_kw);
        s.annualDegradationPct = static_cast<float>(cfg.annual_degradation_pct);
        s.lifetimeYears = cfg.lifetime_years;
        s.mcSamples = cfg.mc_samples;
        s.co2KgPerKwh = static_cast<float>(cfg.co2_kg_per_kwh);
        s.moduleEffPct = static_cast<float>(cfg.module_eff_pct);
        s.vocTempCoeffPctPerC = static_cast<float>(cfg.voc_temp_coeff_pct_per_c);
        s.economicsEnabled = cfg.economics.enabled;
        s.installedCostEurPerKwp = static_cast<float>(cfg.economics.installed_cost_eur_per_kwp);
        s.electricityPriceEurPerKwh = static_cast<float>(cfg.economics.electricity_price_eur_per_kwh);
        s.selfConsumptionPct = static_cast<float>(cfg.economics.self_consumption_pct);
        s.feedInTariffEurPerKwh = static_cast<float>(cfg.economics.feed_in_tariff_eur_per_kwh);
        s.discountRatePct = static_cast<float>(cfg.economics.discount_rate_pct);
        s.omEurPerKwpYr = static_cast<float>(cfg.economics.om_eur_per_kwp_yr);
        s.inverterReplacementYear = cfg.economics.inverter_replacement_year;
        s.inverterReplacementEurPerKw = static_cast<float>(cfg.economics.inverter_replacement_eur_per_kw);
        s.tariffEscalationPct = static_cast<float>(cfg.economics.tariff_escalation_pct);
        s.subsidyPct = static_cast<float>(cfg.economics.subsidy_pct);
        s.taxCreditPct = static_cast<float>(cfg.economics.tax_credit_pct);
        s.taxCreditYears = cfg.economics.tax_credit_years;
        s.exportEnabled = cfg.economics.export_enabled;
        s.batteryKwh = static_cast<float>(cfg.economics.battery.capacity_kwh);
        s.batteryCostEurPerKwh = static_cast<float>(cfg.economics.battery.cost_eur_per_kwh);
        s.batteryRtEffPct = static_cast<float>(cfg.economics.battery.round_trip_eff_pct);
        s.batteryReplYear = cfg.economics.battery.replacement_year;
        s.loadProfileEnabled = cfg.economics.load.enabled;
        s.annualLoadKwh = static_cast<float>(cfg.economics.load.annual_kwh);
        for (int i = 0; i < 12; ++i) s.monthlyLoadKwh[i] = static_cast<float>(cfg.economics.load.monthly_kwh[i]);
        for (int i = 0; i < 24; ++i) s.hourlyLoadWeights[i] = static_cast<float>(cfg.economics.load.hourly_weights[i]);
        s.houseFrameEnabled = true;
        s.housePrimaryAzDeg = static_cast<float>(pv::normalizeHouseNorthAzimuth(cfg.house_frame.north_azimuth_deg));
        s.compassMapRadiusM = static_cast<float>(std::clamp(cfg.compass_map_radius_m, 10.0, 250.0));
        s.mcpEnabled = cfg.mcp.enabled;
        s.mcpGroundYears = std::clamp(cfg.mcp.ground_years, 0, 5);
        s.mcpEra5Years = std::clamp(cfg.mcp.era5_years, 0, 30);
        if (!cfg.planes.empty()) {
            s.baseTiltDeg = static_cast<float>(cfg.planes[0].tilt_deg);
            s.systemRatedKwp = static_cast<float>(cfg.planes[0].rated_kwp);
        } else {
            s.baseTiltDeg = 30.0f;
            s.systemRatedKwp = 6.0f;
        }
    };
    {
        pv::PvSystemConfig loadedCfg;
        if (pv::loadSolarDefaults(".cache/solar_defaults.cfg", loadedCfg)) {
            applyPvConfigToUi(loadedCfg, solarState);
        }
    }

    EarthCamera camera;
    UnitSystem units = UnitSystem::Metric;
    MapStyle style;
    uint64_t currentStyleVer = tileCache.setStyle(style);
    std::vector<const MapLabel *> candidateLabels;
    candidateLabels.reserve(512);

    const double perfFreq = static_cast<double>(SDL_GetPerformanceFrequency());
    Uint64 lastCounter = SDL_GetPerformanceCounter();
    bool running = true;

    uint64_t lastCloudVer = cloudBaseline->version();
    bool lastSolarUseCloud = controls.solarUseCloudBaseline;
    std::vector<ReadyTile> deferredTiles;

    struct InspectSignature {
        int datasetIdx{-1};
        BaselineMode mode{BaselineMode::None};
        bool solarUseCloud{true};
        bool useSensorData{true};
        bool solarTerrainTilted{true};
        int cloudLayerMode{0};
        bool windHub100m{false};
        bool operator==(const InspectSignature &o) const = default;
    };
    InspectSignature lastInspectSig{};

    auto enqueueInspect = [&](double lat, double lon,
                              const std::shared_ptr<IDataset> &ds,
                              const DatasetDisplayConfig &cfg,
                              const std::shared_ptr<const LocalKriging> &model,
                              const std::shared_ptr<const std::vector<DataPoint>> &rawPts,
                              const OverlayBaselineConfig &baseCfg,
                              int64_t tsSec) {
        const double quickElev = elevationService->sampleGlobal(lat, lon);
        if ((model && model->isBuilt()) ||
            baseCfg.mode == BaselineMode::SolarClearSky ||
            baseCfg.mode == BaselineMode::CloudCover) {
            KrigingResult quickRaw =
                queryModelOrBaseline(model, baseCfg, lat, lon, quickElev);
            const KrigingResult quickRec = reconstructKrigingResult(
                baseCfg, quickRaw, lat, lon, quickElev, tsSec, nullptr, true);
            applyKrigingResultToInspector(inspector, quickElev, quickRec);
            populateInspectorCloudInfo(inspector, cloudBaseline, lat, lon,
                                       quickElev, tsSec);
        } else {
            inspector.elevationM = quickElev;
            inspector.valid = false;
        }

        inspector.refining = true;
        inspector.refineProgress = 0.05f;
        inspector.refineStatus = "Starting high-precision query...";
        inspector.refinedHighPrecision = false;
        lastInspectSig = InspectSignature{activeDatasetIdx,
                                          baseCfg.mode,
                                          baseCfg.solarUseCloudBaseline,
                                          baseCfg.useSensorData,
                                          baseCfg.solarTerrainTilted,
                                          baseCfg.cloudLayerMode,
                                          baseCfg.windHubHeight100m};

        const uint64_t seq =
            inspectSeq.fetch_add(1, std::memory_order_acq_rel) + 1;
        const VariogramParams baseVp{};
        {
            std::lock_guard<std::mutex> lock(inspectCvMutex);
            inspectPendingReq = InspectRequest{
                seq, lat, lon, ds, cfg, baseVp, true, rawPts, baseCfg, tsSec};
        }
        inspectCv.notify_one();
    };

    while (running) {
        const Uint64 nowCounter = SDL_GetPerformanceCounter();
        const double dt = static_cast<double>(nowCounter - lastCounter) / perfFreq;
        lastCounter = nowCounter;

        // Pull any completed background data/model load
        std::shared_ptr<const LocalKriging> currentModel;
        std::shared_ptr<const std::vector<DataPoint>> currentRawPoints;
        std::shared_ptr<IDataset> currentDataset;
        BaselineMode currentBaselineMode = BaselineMode::None;
        DatasetDisplayConfig currentCfg{};
        int64_t currentSnapshotTs = 0;
        uint64_t currentModelVer = 0;
        bool modelJustUpdated = false;
        {
            std::lock_guard<std::mutex> lock(modelMutex);
            if (pendingModelReady) {
                pendingModelReady = false;
                modelJustUpdated = true;
                controls.datasetUnit = activeCfg.unit;
                controls.minVal = activeCfg.minVal;
                controls.maxVal = activeCfg.maxVal;
                controls.datasetStatus = pendingStatus;
                controls.sourceBreakdown = pendingBreakdown;
                if (activeModel && activeModel->isBuilt()) {
                    controls.stationCount =
                        static_cast<int>(activeRawPoints
                                             ? activeRawPoints->size()
                                             : activeModel->sampleCount());
                    controls.rangeKm =
                        static_cast<float>(pendingFittedParams.rangeKm);
                    controls.timeRangeHours =
                        static_cast<float>(pendingFittedParams.timeRangeHours);
                    controls.nugget =
                        static_cast<float>(pendingFittedParams.nugget);
                    controls.sill =
                        static_cast<float>(pendingFittedParams.sill);
                } else {
                    controls.stationCount =
                        static_cast<int>(activeRawPoints
                                             ? activeRawPoints->size()
                                             : 0);
                }
            }
            currentModel = activeModel;
            currentRawPoints = activeRawPoints;
            currentDataset = activeDatasetPtr;
            currentBaselineMode = activeBaselineMode;
            currentCfg = activeCfg;
            currentSnapshotTs = activeSnapshotTimeSec;
            currentModelVer = modelVersion;
        }

        controls.stationCount =
            currentRawPoints ? static_cast<int>(currentRawPoints->size()) : 0;
        const bool isSyncing =
            (inFlightSyncs.load(std::memory_order_acquire) > 0) ||
            vpQueued.load(std::memory_order_acquire) ||
            (loaderDoneGen.load(std::memory_order_acquire) !=
             loadGen.load(std::memory_order_acquire));
        controls.lastLiveSyncSec =
            lastLiveSyncTimeSec.load(std::memory_order_acquire);
        if (isSyncing) {
            controls.syncPhase = SyncPhase::Syncing;
        } else if (networkOffline.load(std::memory_order_acquire)) {
            controls.syncPhase = (controls.stationCount > 0)
                                     ? SyncPhase::OfflineCached
                                     : SyncPhase::OfflineEmpty;
        } else {
            controls.syncPhase = SyncPhase::Ready;
        }

        OverlayBaselineConfig currentBaseCfg =
            makeBaselineConfig(currentBaselineMode, currentSnapshotTs);

        // Re-query pinned inspector only when dataset/baseline signature changed (never clobber on zoom/pan)
        if (modelJustUpdated && inspector.open) {
            const InspectSignature curSig{activeDatasetIdx,
                                            currentBaseCfg.mode,
                                            currentBaseCfg.solarUseCloudBaseline,
                                            currentBaseCfg.useSensorData,
                                            currentBaseCfg.solarTerrainTilted,
                                            currentBaseCfg.cloudLayerMode,
                                            currentBaseCfg.windHubHeight100m};
            if (curSig != lastInspectSig ||
                (!inspector.refinedHighPrecision && !inspector.refining)) {
                enqueueInspect(inspector.latDeg, inspector.lonDeg, currentDataset,
                               currentCfg, currentModel, currentRawPoints,
                               currentBaseCfg, currentSnapshotTs);
            }
        }

        // Pull any completed folder browse selection
        {
            std::lock_guard<std::mutex> lock(folderDialog.mutex);
            if (folderDialog.hasSelection) {
                folderDialog.hasSelection = false;
                std::snprintf(exportWin.outputDir, sizeof(exportWin.outputDir),
                              "%s", folderDialog.selectedDir.c_str());
            }
        }
        {
            std::lock_guard<std::mutex> lock(solarFolderDialog.mutex);
            if (solarFolderDialog.hasSelection) {
                solarFolderDialog.hasSelection = false;
                std::snprintf(solarState.outputDir, sizeof(solarState.outputDir),
                              "%s", solarFolderDialog.selectedDir.c_str());
            }
        }

        // Pull async inspection progress & completed high-precision result
        {
            std::lock_guard<std::mutex> lock(inspectProgress.mutex);
            if (inspectProgress.dirty &&
                inspectProgress.seq ==
                    inspectSeq.load(std::memory_order_acquire)) {
                inspectProgress.dirty = false;
                inspector.refineProgress = inspectProgress.progress;
                inspector.refineStatus = inspectProgress.status;
                if (inspectProgress.progress < 1.0f) {
                    inspector.refining = true;
                }
            }
        }
        {
            std::lock_guard<std::mutex> lock(inspectUpdate.mutex);
            if (inspectUpdate.ready &&
                inspectUpdate.seq == inspectSeq.load(std::memory_order_acquire)) {
                inspectUpdate.ready = false;
                if (inspectUpdate.hasHorizon) {
                    (void)inspectUpdate.horizon;
                }
                applyKrigingResultToInspector(inspector, inspectUpdate.elevM,
                                              inspectUpdate.res);
                if (inspectUpdate.hasCloudSample) {
                    inspector.hasCloudInfo = true;
                    inspector.cloudTotalPct =
                        inspectUpdate.cloudSample.total * 100.0;
                    inspector.cloudLowPct =
                        inspectUpdate.cloudSample.low * 100.0;
                    inspector.cloudMidPct =
                        inspectUpdate.cloudSample.mid * 100.0;
                    inspector.cloudHighPct =
                        inspectUpdate.cloudSample.high * 100.0;
                    inspector.cloudTransmittance =
                        inspectUpdate.cloudTransmittance;
                } else {
                    inspector.hasCloudInfo = false;
                }
                inspector.refining = false;
                inspector.refineProgress = 1.0f;
                inspector.refineStatus = "Done";
                inspector.refinedHighPrecision = true;
            }
        }

        if (inspector.requestOpenExportWindow) {
            inspector.requestOpenExportWindow = false;
            exportWin.latDeg = inspector.latDeg;
            exportWin.lonDeg = inspector.lonDeg;
            exportWin.elevationM = inspector.elevationM;
            std::snprintf(exportWin.startDate, sizeof(exportWin.startDate), "%s",
                          inspector.startDate);
            std::snprintf(exportWin.endDate, sizeof(exportWin.endDate), "%s",
                          inspector.endDate);
            exportWin.stepIndex = inspector.stepIndex;
            exportWin.open = true;
        }

        if (exportWin.requestResetDefaults) {
            exportWin.requestResetDefaults = false;
            exportWin.timePresetIndex = 1;
            exportWin.stepIndex = 2;
            std::snprintf(exportWin.timezone, sizeof(exportWin.timezone), "%s",
                          "Local");
            exportWin.includeTemp = true;
            exportWin.includeSolar = true;
            exportWin.includeWind = true;
            exportWin.includePressure = true;
            exportWin.includeHumidity = true;
            exportWin.includePrecip = true;
            exportWin.includeClouds = false;
            exportWin.exportCsv = true;
            exportWin.exportXlsx = true;
            exportWin.exportPdf = true;
            exportWin.autoOpenOutput = true;
            exportWin.status = "Reset export options to defaults.";
        }

        if (exportWin.requestOpenLastOutput && !exportWin.lastOutputPath.empty()) {
            exportWin.requestOpenLastOutput = false;
            std::error_code ec;
            const auto absOut =
                std::filesystem::absolute(exportWin.lastOutputPath, ec);
            const std::string uri =
                "file://" +
                (ec ? exportWin.lastOutputPath : absOut.string());
            SDL_OpenURL(uri.c_str());
        }

        // Pull async CSV export progress & completion
        if (inspector.requestOpenSolarAnalysis) {
            inspector.requestOpenSolarAnalysis = false;
            solarState.latDeg = inspector.latDeg;
            solarState.lonDeg = inspector.lonDeg;
            solarState.elevationM = inspector.elevationM;
            std::snprintf(solarState.startDate, sizeof(solarState.startDate), "%s",
                          inspector.startDate);
            std::snprintf(solarState.endDate, sizeof(solarState.endDate), "%s",
                          inspector.endDate);
            solarState.stepIndex = inspector.stepIndex;
            solarState.houseCenterLatDeg = inspector.latDeg;
            solarState.houseCenterLonDeg = inspector.lonDeg;
            solarState.open = true;
        }

        if (solarState.requestResetDefaults) {
            solarState.requestResetDefaults = false;
            applyPvConfigToUi(pv::PvSystemConfig{}, solarState);
            solarState.status = "Reset to built-in defaults.";
        }

        if (solarState.requestBrowseOutputDir) {
            solarState.requestBrowseOutputDir = false;
            const char *defaultLoc =
                (solarState.outputDir[0] != '\0') ? solarState.outputDir
                                                  : nullptr;
            SDL_ShowOpenFolderDialog(onFolderDialogComplete, &solarFolderDialog,
                                     window, defaultLoc, false);
        }

        if (solarState.requestOpenPdf && !solarState.lastPdfPath.empty()) {
            solarState.requestOpenPdf = false;
            std::error_code ec;
            const auto absPdf = std::filesystem::absolute(solarState.lastPdfPath, ec);
            const std::string url =
                "file://" + (ec ? solarState.lastPdfPath : absPdf.string());
            SDL_OpenURL(url.c_str());
        }

        if (solarState.requestCancel) {
            solarState.requestCancel = false;
            solarCancelFlag.store(true, std::memory_order_release);
        }

        if (solarState.requestAnalyze && !solarState.running) {
            solarState.requestAnalyze = false;
            if (solarThread.joinable()) {
                solarThread.join();
            }
            solarCancelFlag.store(false, std::memory_order_release);
            {
                std::lock_guard<std::mutex> lock(solarSyncMutex);
                solarSyncRunning = true;
                solarSyncProgress = 0.05f;
                solarSyncStatus = "Stage 1/5: Preparing time window & fetching station history...";
                solarSyncPdfPath.clear();
            }
            solarState.running = true;
            solarState.progress = 0.05f;
            solarState.status = "Stage 1/5: Preparing time window & fetching station history...";
            solarState.lastPdfPath.clear();

            const SolarAnalysisState cfgSnap = solarState;
            solarThread = std::thread([&, cfgSnap]() {
                auto setStage = [&](float prog, const std::string &msg) {
                    std::lock_guard<std::mutex> lock(solarSyncMutex);
                    solarSyncProgress = prog;
                    solarSyncStatus = msg;
                };

                // Stage 1: Compute startUtc, endUtc, stepSec & fetch station history
                const int64_t stepSecs[] = {900, 1800, 3600, 21600, 86400};
                const int64_t stepSec = stepSecs[std::clamp(cfgSnap.stepIndex, 0, 4)];
                int64_t endUtc = static_cast<int64_t>(std::time(nullptr));
                int64_t startUtc = endUtc - 365 * 86400;
                std::string startStr = cfgSnap.startDate;
                std::string endStr = cfgSnap.endDate;
                if (cfgSnap.timePresetIndex != 6) {
                    const int daysBack[] = {30, 90, 180, 365, 730, 3652};
                    const int d = daysBack[std::clamp(cfgSnap.timePresetIndex, 0, 5)];
                    startUtc = endUtc - static_cast<int64_t>(d) * 86400;
                    char b1[16], b2[16];
                    std::tm tm1{}, tm2{};
                    std::time_t sT = static_cast<std::time_t>(startUtc);
                    std::time_t eT = static_cast<std::time_t>(endUtc);
                    gmtime_r(&sT, &tm1);
                    gmtime_r(&eT, &tm2);
                    std::strftime(b1, sizeof(b1), "%Y-%m-%d", &tm1);
                    std::strftime(b2, sizeof(b2), "%Y-%m-%d", &tm2);
                    startStr = b1;
                    endStr = b2;
                } else {
                    if (!parseUtcDateYmd(cfgSnap.startDate, false, startUtc) ||
                        !parseUtcDateYmd(cfgSnap.endDate, true, endUtc) ||
                        endUtc <= startUtc) {
                        std::lock_guard<std::mutex> lock(solarSyncMutex);
                        solarSyncRunning = false;
                        solarSyncProgress = 0.0f;
                        solarSyncStatus =
                            "Error: Invalid custom date range (expected YYYY-MM-DD with end > start).";
                        return;
                    }
                }

                // Pre-flight check for Python + matplotlib/numpy + pdflatex before Stage 1
                {
                    const std::string pyCheckBin =
                        std::filesystem::exists(".venv/bin/python3") ? ".venv/bin/python3" : "python3";
                    const auto mplCheck = earth::runProcess(
                        {pyCheckBin, "-c", "import matplotlib, numpy"}, &solarCancelFlag, 10);
                    const auto texCheck = earth::runProcess(
                        {"pdflatex", "--version"}, &solarCancelFlag, 10);
                    if (!mplCheck.launched || mplCheck.exitCode != 0 ||
                        !texCheck.launched || texCheck.exitCode != 0) {
                        std::lock_guard<std::mutex> lock(solarSyncMutex);
                        solarSyncRunning = false;
                        solarSyncProgress = 0.0f;
                        solarSyncStatus =
                            (!mplCheck.launched || mplCheck.exitCode != 0)
                                ? "Pre-flight failed: python3 with matplotlib & numpy required."
                                : "Pre-flight failed: pdflatex not found in PATH.";
                        return;
                    }
                }

                const int reqGroundYears = cfgSnap.mcpEnabled
                                             ? std::clamp(cfgSnap.mcpGroundYears, 0, 5)
                                             : (cfgSnap.useGroundSensors ? -1 : 0);
                const int reqEra5Years = cfgSnap.mcpEnabled
                                           ? std::clamp(cfgSnap.mcpEra5Years, 0, 30)
                                           : 0;
                const bool fetchGround = cfgSnap.mcpEnabled
                                             ? (reqGroundYears > 0)
                                             : cfgSnap.useGroundSensors;
                if (cfgSnap.mcpEnabled && reqGroundYears > 0 && cfgSnap.timePresetIndex != 6) {
                    startUtc = endUtc - static_cast<int64_t>(reqGroundYears) * 365 * 86400;
                    char b1[16], b2[16];
                    std::tm tm1{}, tm2{};
                    std::time_t sT = static_cast<std::time_t>(startUtc);
                    std::time_t eT = static_cast<std::time_t>(endUtc);
                    gmtime_r(&sT, &tm1);
                    gmtime_r(&eT, &tm2);
                    std::strftime(b1, sizeof(b1), "%Y-%m-%d", &tm1);
                    std::strftime(b2, sizeof(b2), "%Y-%m-%d", &tm2);
                    startStr = b1;
                    endStr = b2;
                }

                const uint64_t rateLimitBefore = http_utils::HttpMetrics::global().snapshot().http429Count;
                LocalKriging stSolarKriging, stTempKriging;
                VariogramParams stSolarVp, stTempVp;
                std::vector<KrigingSample> sSamples, tSamples;
                if (fetchGround && stationPool) {
                    setStage(0.05f, "Stage 1/5: Loading regional weather stations...");
                    const GeoBounds siteVp{std::max(-85.0, cfgSnap.latDeg - 1.5),
                                           std::min(85.0, cfgSnap.latDeg + 1.5),
                                           cfgSnap.lonDeg - 2.0,
                                           cfgSnap.lonDeg + 2.0};
                    stationPool->fetchRegionLatest(siteVp, ".cache/data", &solarCancelFlag);
                    if (solarCancelFlag.load(std::memory_order_acquire)) {
                        std::lock_guard<std::mutex> lock(solarSyncMutex);
                        solarSyncRunning = false;
                        solarSyncStatus = "Cancelled.";
                        return;
                    }
                    std::vector<DataPoint> tmpPts;
                    stationPool->fetchViewportFor(siteVp, ".cache/data", WeatherVar::SolarGhi, tmpPts, 350.0, true);
                    stationPool->fetchViewportFor(siteVp, ".cache/data", WeatherVar::Temperature, tmpPts, 350.0, true);

                    BaselineRefs solarExportRefs{chelsaBaseline,
                                                 windBaseline,
                                                 cloudBaseline,
                                                 pressureBaseline,
                                                 humidityBaseline,
                                                 precipBaseline,
                                                 elevationService,
                                                 false};
                    auto prepareVar = [&](WeatherVar var, BaselineMode bMode,
                                          SpatioTemporalModel &outStm,
                                          float progBase, float progSpan, const char *label) {
                        std::vector<DataPoint> varPts;
                        stationPool->extractHistoryCapableVariable(var, varPts);
                        if (varPts.empty()) {
                            stationPool->extractVariable(var, varPts);
                        }
                        std::vector<std::pair<double, std::string>> dists;
                        dists.reserve(varPts.size());
                        const glm::dvec3 sitePos = kriging_math::latLonToUnitSphere(cfgSnap.latDeg, cfgSnap.lonDeg);
                        for (const auto &pt : varPts) {
                            if (pt.stationId.empty()) continue;
                            double d = kriging_math::chordalDistance(
                                sitePos, kriging_math::latLonToUnitSphere(pt.latDeg, pt.lonDeg));
                            dists.emplace_back(d, pt.stationId);
                        }
                        std::sort(dists.begin(), dists.end(),
                                  [](const auto &a, const auto &b) { return a.first < b.first; });
                        const size_t k = std::min<size_t>(24, dists.size());
                        std::vector<std::string> stnIds;
                        stnIds.reserve(k);
                        for (size_t i = 0; i < k; ++i) {
                            stnIds.push_back(dists[i].second);
                        }
                        std::vector<DataPoint> histPts;
                        auto progressCb = [&](float frac) {
                            setStage(progBase + progSpan * 0.7f * std::clamp(frac, 0.0f, 1.0f),
                                     std::string("Stage 1/5: Fetching ") + label + " history...");
                        };
                        stationPool->fetchHistory(stnIds, var, startUtc, endUtc, ".cache/data",
                                                  histPts, progressCb, &solarCancelFlag);
                        if (solarCancelFlag.load(std::memory_order_acquire) || histPts.empty()) {
                            return;
                        }
                        setStage(progBase + progSpan * 0.85f,
                                 std::string("Stage 1/5: Fitting ") + label + " spatio-temporal LOOCV...");
                        outStm = fitSpatioTemporalVar(
                            histPts, var, bMode, solarExportRefs, startUtc,
                            &siteVp, &solarCancelFlag);
                    };

                    SpatioTemporalModel solarStm, tempStm;
                    prepareVar(WeatherVar::SolarGhi, BaselineMode::SolarClearSky,
                               solarStm, 0.12f, 0.18f, "Solar");
                    stSolarKriging = std::move(solarStm.model);
                    stSolarVp = solarStm.vp;
                    sSamples = std::move(solarStm.samples);
                    if (solarCancelFlag.load(std::memory_order_acquire)) {
                        std::lock_guard<std::mutex> lock(solarSyncMutex);
                        solarSyncRunning = false;
                        solarSyncStatus = "Cancelled.";
                        return;
                    }
                    prepareVar(WeatherVar::Temperature, BaselineMode::ChelsaTemp,
                               tempStm, 0.30f, 0.18f, "Temperature");
                    stTempKriging = std::move(tempStm.model);
                    stTempVp = tempStm.vp;
                    tSamples = std::move(tempStm.samples);
                }

                const uint64_t rateLimitAfter = http_utils::HttpMetrics::global().snapshot().http429Count;
                const bool wasRateLimited = (rateLimitAfter > rateLimitBefore);
                const bool groundFailed = fetchGround && sSamples.empty();

                // Stage 2: Compute 10m DEM elevation & 36-sector horizon + reconstruct time series
                setStage(0.48f, "Stage 2/5: Computing 10m DEM horizon & reconstructing time series...");
                if (solarCancelFlag.load(std::memory_order_acquire)) {
                    std::lock_guard<std::mutex> lock(solarSyncMutex);
                    solarSyncRunning = false;
                    solarSyncStatus = "Cancelled.";
                    return;
                }

                const double siteElevM = elevationService->sampleDetailed(cfgSnap.latDeg, cfgSnap.lonDeg, 14);
                const HorizonProfile horizon = computeHorizonProfile(cfgSnap.latDeg, cfgSnap.lonDeg, *elevationService);

                pv::SiteData siteData;
                siteData.meta.lat_deg = cfgSnap.latDeg;
                siteData.meta.lon_deg = cfgSnap.lonDeg;
                siteData.meta.elev_m = siteElevM;
                siteData.meta.svf = horizon.svf;
                for (int i = 0; i < 36; ++i) {
                    siteData.meta.horizon_deg_36[i] = horizon.horizonElevRad[i] * (180.0 / 3.14159265358979323846);
                }
                siteData.meta.timezone = cfgSnap.timezone;
                siteData.meta.use_ground_sensors = fetchGround;
                siteData.step_hours = static_cast<double>(stepSec) / 3600.0;
                if (fetchGround) {
                    siteData.meta.solar_kernel = "matern32";
                    siteData.meta.temp_kernel = "matern32";
                    siteData.meta.solar_range_km = stSolarVp.rangeKm;
                    siteData.meta.solar_time_range_h = stSolarVp.timeRangeHours;
                    siteData.meta.solar_nugget = stSolarVp.nugget;
                    siteData.meta.solar_sill = stSolarVp.sill;
                    siteData.meta.temp_range_km = stTempVp.rangeKm;
                    siteData.meta.temp_time_range_h = stTempVp.timeRangeHours;
                    siteData.meta.temp_nugget = stTempVp.nugget;
                    siteData.meta.temp_sill = stTempVp.sill;
                } else {
                    siteData.meta.solar_kernel = "baseline_only";
                    siteData.meta.temp_kernel = "baseline_only";
                }

                const int64_t solarWinSec = static_cast<int64_t>(std::max(1.0, stSolarVp.timeRangeHours) * 3600.0 * 3.0);
                const int64_t tempWinSec = static_cast<int64_t>(std::max(1.0, stTempVp.timeRangeHours) * 3600.0 * 3.0);
                const DemTerrainFeatures siteFeat =
                    elevationService
                        ? elevationService->sampleTerrainFeatures(cfgSnap.latDeg, cfgSnap.lonDeg, 10)
                        : DemTerrainFeatures{};

                if ((fetchGround || reqEra5Years == 0) && startUtc <= endUtc) {
                    const size_t nSteps = static_cast<size_t>((endUtc - startUtc) / stepSec + 1);
                    siteData.steps.resize(nSteps);
                    const unsigned hw = std::thread::hardware_concurrency();
                    const unsigned nThreads = std::clamp(hw == 0 ? 4u : hw, 2u, 8u);
                    std::atomic<size_t> nextStep{0};
                    auto cmpTs = [](const KrigingSample &s, int64_t ts) { return s.timestampSec < ts; };
                    auto cmpTsUpper = [](int64_t ts, const KrigingSample &s) { return ts < s.timestampSec; };

                    auto worker = [&]() {
                        std::vector<KrigingSample> winBuf;
                        winBuf.reserve(256);
                        while (true) {
                            if (solarCancelFlag.load(std::memory_order_acquire)) return;
                            const size_t chunkStart = nextStep.fetch_add(32, std::memory_order_relaxed);
                            if (chunkStart >= nSteps) return;
                            const size_t chunkEnd = std::min(nSteps, chunkStart + 32);
                            for (size_t idx = chunkStart; idx < chunkEnd; ++idx) {
                                const int64_t t = startUtc + static_cast<int64_t>(idx) * stepSec;
                                pv::SiteTimestep ts;
                                char isoBuf[32];
                                std::tm tmUtc{};
                                std::time_t tSec = static_cast<std::time_t>(t);
                                gmtime_r(&tSec, &tmUtc);
                                std::strftime(isoBuf, sizeof(isoBuf), "%Y-%m-%dT%H:%M:%SZ", &tmUtc);
                                ts.timestamp_utc = isoBuf;
                                ts.timestamp_sec = t;

                                double tempC = chelsaBaseline
                                    ? chelsaBaseline->sampleAtTimestamp(cfgSnap.latDeg, cfgSnap.lonDeg, t, siteElevM)
                                    : ChelsaBaseline::fallbackTempC(cfgSnap.latDeg, siteElevM);
                                double tempStd = 0.0;
                                int tempN = 0;
                                double tempNearest = 0.0;
                                if (fetchGround && stTempKriging.isBuilt() && !tSamples.empty()) {
                                    auto itLo = std::lower_bound(tSamples.begin(), tSamples.end(), t - tempWinSec, cmpTs);
                                    auto itHi = std::upper_bound(tSamples.begin(), tSamples.end(), t + tempWinSec, cmpTsUpper);
                                    winBuf.assign(itLo, itHi);
                                    if (!winBuf.empty()) {
                                        const auto rawT = stTempKriging.querySpatioTemporal(
                                            cfgSnap.latDeg, cfgSnap.lonDeg, siteElevM, t, winBuf,
                                            48, siteFeat.valid ? &siteFeat.tpiKm : nullptr,
                                            siteFeat.valid ? 1 : 0);
                                        if (rawT.valid) {
                                            tempC += rawT.mean;
                                            tempStd = rawT.stdDev;
                                            tempN = rawT.stationsUsed;
                                            tempNearest = rawT.nearestKm;
                                        }
                                    }
                                }

                                const SolarAngles eph = computeSolarAngles(cfgSnap.latDeg, cfgSnap.lonDeg, t);
                                double ktMean = fetchGround ? 0.65 : 1.0;
                                double ktStd = fetchGround ? std::sqrt(std::max(0.0, stSolarVp.sill + stSolarVp.nugget)) : 0.0;
                                int solarN = 0;
                                double solarNearest = -1.0;
                                if (eph.elevRad > 0.0 && fetchGround && stSolarKriging.isBuilt() && !sSamples.empty()) {
                                    auto itLo = std::lower_bound(sSamples.begin(), sSamples.end(), t - solarWinSec, cmpTs);
                                    auto itHi = std::upper_bound(sSamples.begin(), sSamples.end(), t + solarWinSec, cmpTsUpper);
                                    winBuf.assign(itLo, itHi);
                                    if (!winBuf.empty()) {
                                        const auto kr = stSolarKriging.querySpatioTemporal(cfgSnap.latDeg, cfgSnap.lonDeg, siteElevM, t, winBuf);
                                        if (kr.valid) {
                                            ktMean = std::clamp(kr.mean, 0.0, 1.35);
                                            ktStd = kr.stdDev;
                                            solarN = kr.stationsUsed;
                                            solarNearest = kr.nearestKm;
                                        }
                                    }
                                }

                                const ClearnessReconstruction irr = (eph.elevRad > 0.0)
                                    ? reconstructSolarIrradiance(
                                          cfgSnap.latDeg, cfgSnap.lonDeg, siteElevM, t, ktMean, ktStd, horizon, false, tempC)
                                    : ClearnessReconstruction{};
                                ts.ghi_wm2 = irr.ghiHoriz;
                                ts.dni_wm2 = irr.dni;
                                ts.dhi_wm2 = irr.dhi;
                                ts.clearness_kt = (irr.ghiHoriz > 0.0) ? ktMean : 0.0;
                                ts.kt_std = (irr.ghiHoriz > 0.0) ? ktStd : 0.0;
                                ts.solar_poa_std_wm2 = irr.stdDev;
                                ts.solar_elev_deg = eph.elevRad * (180.0 / 3.14159265358979323846);
                                ts.solar_az_deg = eph.azRad * (180.0 / 3.14159265358979323846);
                                ts.beam_vis = irr.beamVis;
                                ts.albedo = irr.albedo;
                                ts.solar_n_stations = solarN;
                                ts.solar_nearest_km = solarNearest;
                                ts.temp_c = tempC;
                                ts.temp_std_c = tempStd;
                                ts.temp_n_stations = tempN;
                                ts.temp_nearest_km = tempNearest;
                                siteData.steps[idx] = std::move(ts);
                            }
                        }
                    };

                    std::vector<std::thread> pool;
                    pool.reserve(nThreads);
                    for (unsigned ti = 0; ti < nThreads; ++ti) pool.emplace_back(worker);
                    for (auto &th : pool) th.join();

                    if (solarCancelFlag.load(std::memory_order_acquire)) {
                        std::lock_guard<std::mutex> lock(solarSyncMutex);
                        solarSyncRunning = false;
                        solarSyncStatus = "Cancelled.";
                        return;
                    }
                }

                // Stage 2b: ERA5 MCP Long-Term Extension / Rate-Limit Fallback / 0-yr Handling
                if (wasRateLimited || groundFailed) {
                    const int fbYears = (reqEra5Years > 0) ? reqEra5Years : 10;
                    setStage(0.52f, "Warning: Ground station API rate-limited/unavailable — switching to ERA5 archive...");
                    std::vector<pv::Era5HourlyStep> era5Steps;
                    std::string eraErr;
                    std::tm tmNow{};
                    std::time_t tNow = static_cast<std::time_t>(endUtc);
                    gmtime_r(&tNow, &tmNow);
                    if (pv::fetchEra5HourlyArchive(cfgSnap.latDeg, cfgSnap.lonDeg, fbYears,
                                                   tmNow.tm_year + 1900, ".cache/data", era5Steps, &eraErr)) {
                        pv::SiteData mcpSite;
                        pv::McpDiagnostics mcpDiag;
                        pv::SiteData emptyGround;
                        emptyGround.meta = siteData.meta;
                        if (pv::applyEra5Mcp(emptyGround, era5Steps, horizon, 0, fbYears, mcpSite, mcpDiag)) {
                            mcpDiag.rate_limited = wasRateLimited;
                            mcpDiag.warning = wasRateLimited
                                ? "Ground station API rate-limited (HTTP 429); automatically switched to ERA5 archive."
                                : "Ground station history unavailable; automatically switched to ERA5 archive.";
                            mcpSite.meta.mcp = mcpDiag;
                            siteData = std::move(mcpSite);
                        }
                    } else {
                        siteData.meta.mcp.mode = "baseline_only";
                        siteData.meta.mcp.rate_limited = wasRateLimited;
                        siteData.meta.mcp.warning = "Ground station API rate-limited and ERA5 unavailable; using baseline.";
                    }
                } else if (reqEra5Years > 0) {
                    setStage(0.52f, "Stage 2b/5: Fetching ERA5 archive & calibrating MCP...");
                    std::vector<pv::Era5HourlyStep> era5Steps;
                    std::string eraErr;
                    std::tm tmNow{};
                    std::time_t tNow = static_cast<std::time_t>(endUtc);
                    gmtime_r(&tNow, &tmNow);
                    if (pv::fetchEra5HourlyArchive(cfgSnap.latDeg, cfgSnap.lonDeg, reqEra5Years,
                                                   tmNow.tm_year + 1900, ".cache/data", era5Steps, &eraErr)) {
                        pv::SiteData mcpSite;
                        pv::McpDiagnostics mcpDiag;
                        const int gYrs = (reqGroundYears > 0) ? reqGroundYears : (fetchGround ? 1 : 0);
                        if (pv::applyEra5Mcp(siteData, era5Steps, horizon, gYrs, reqEra5Years, mcpSite, mcpDiag)) {
                            siteData = std::move(mcpSite);
                        }
                    } else if (fetchGround) {
                        siteData.meta.mcp.mode = "ground_only";
                        siteData.meta.mcp.warning = "ERA5 archive unavailable; fell back to local ground-station Kriging.";
                    }
                } else if (reqGroundYears == 0 && reqEra5Years == 0) {
                    siteData.meta.mcp.mode = "baseline_only";
                    siteData.meta.mcp.warning = "Both Ground Kriging and ERA5 set to 0 yr; using clear-sky/CHELSA baseline.";
                } else {
                    siteData.meta.mcp.mode = "ground_only";
                    siteData.meta.mcp.ground_years = (reqGroundYears > 0) ? reqGroundYears : 1;
                }

                if (!siteData.steps.empty()) {
                    startStr = siteData.steps.front().timestamp_utc.substr(0, 10);
                    endStr = siteData.steps.back().timestamp_utc.substr(0, 10);
                }

                // Stage 3: Build PvSystemConfig, run native C++ analysis, write JSON & defaults
                setStage(0.55f, "Stage 3/5: Running native C++ PV simulation & UQ...");
                pv::PvSystemConfig pvCfg;
                pvCfg.planes.clear();
                for (const auto &rs : cfgSnap.planes) {
                    pv::PlaneConfig pc;
                    pc.name = rs.name;
                    pc.tilt_deg = rs.tiltDeg;
                    pc.azimuth_deg = rs.azimuthDeg;
                    pc.rated_kwp = rs.ratedKwp;
                    pvCfg.planes.push_back(pc);
                }
                const char *kMountStrs[] = {"open_rack", "ventilated_roof", "flush_bipv"};
                pvCfg.mounting_type = kMountStrs[std::clamp(cfgSnap.mountingTypeIndex, 0, 2)];
                pvCfg.noct_override_c = cfgSnap.noctOverrideEnabled ? cfgSnap.noctOverrideC : 0.0;
                pvCfg.temp_coeff_pct_per_c = cfgSnap.tempCoeffPctPerC;
                pvCfg.iam_b0 = cfgSnap.iamB0;
                pvCfg.system_loss_pct = cfgSnap.systemLossPct;
                pvCfg.inverter_eff_pct = cfgSnap.inverterEffPct;
                pvCfg.inverter_ac_max_kw = cfgSnap.inverterAcMaxKw;
                pvCfg.annual_degradation_pct = cfgSnap.annualDegradationPct;
                pvCfg.lifetime_years = cfgSnap.lifetimeYears;
                pvCfg.mc_samples = cfgSnap.mcSamples;
                pvCfg.co2_kg_per_kwh = cfgSnap.co2KgPerKwh;
                pvCfg.module_eff_pct = cfgSnap.moduleEffPct;
                pvCfg.voc_temp_coeff_pct_per_c = cfgSnap.vocTempCoeffPctPerC;
                pvCfg.economics.enabled = cfgSnap.economicsEnabled;
                pvCfg.economics.installed_cost_eur_per_kwp = cfgSnap.installedCostEurPerKwp;
                pvCfg.economics.electricity_price_eur_per_kwh = cfgSnap.electricityPriceEurPerKwh;
                pvCfg.economics.self_consumption_pct = cfgSnap.selfConsumptionPct;
                pvCfg.economics.feed_in_tariff_eur_per_kwh = cfgSnap.feedInTariffEurPerKwh;
                pvCfg.economics.discount_rate_pct = cfgSnap.discountRatePct;
                pvCfg.economics.om_eur_per_kwp_yr = cfgSnap.omEurPerKwpYr;
                pvCfg.economics.inverter_replacement_year = cfgSnap.inverterReplacementYear;
                pvCfg.economics.inverter_replacement_eur_per_kw = cfgSnap.inverterReplacementEurPerKw;
                pvCfg.economics.tariff_escalation_pct = cfgSnap.tariffEscalationPct;
                pvCfg.economics.subsidy_pct = cfgSnap.subsidyPct;
                pvCfg.economics.tax_credit_pct = cfgSnap.taxCreditPct;
                pvCfg.economics.tax_credit_years = cfgSnap.taxCreditYears;
                pvCfg.economics.export_enabled = cfgSnap.exportEnabled;
                pvCfg.economics.battery.capacity_kwh = cfgSnap.batteryKwh;
                pvCfg.economics.battery.cost_eur_per_kwh = cfgSnap.batteryCostEurPerKwh;
                pvCfg.economics.battery.round_trip_eff_pct = cfgSnap.batteryRtEffPct;
                pvCfg.economics.battery.replacement_year = cfgSnap.batteryReplYear;
                pvCfg.economics.load.enabled = cfgSnap.loadProfileEnabled;
                pvCfg.economics.load.annual_kwh = cfgSnap.annualLoadKwh;
                for (int i = 0; i < 12; ++i) pvCfg.economics.load.monthly_kwh[i] = cfgSnap.monthlyLoadKwh[i];
                for (int i = 0; i < 24; ++i) pvCfg.economics.load.hourly_weights[i] = cfgSnap.hourlyLoadWeights[i];
                pvCfg.house_frame.enabled = true;
                pvCfg.house_frame.center_lat_deg = cfgSnap.houseCenterLatDeg;
                pvCfg.house_frame.center_lon_deg = cfgSnap.houseCenterLonDeg;
                const double hNorth = pv::normalizeHouseNorthAzimuth(cfgSnap.housePrimaryAzDeg);
                pvCfg.house_frame.north_azimuth_deg = hNorth;
                pvCfg.compass_map_radius_m =
                    std::clamp(static_cast<double>(cfgSnap.compassMapRadiusM), 10.0, 250.0);
                pvCfg.mcp.enabled = cfgSnap.mcpEnabled;
                pvCfg.mcp.ground_years = std::clamp(cfgSnap.mcpGroundYears, 0, 5);
                pvCfg.mcp.era5_years = std::clamp(cfgSnap.mcpEra5Years, 0, 30);

                auto wrap360d = [](double a) {
                    double r = std::fmod(a, 360.0);
                    return r < 0.0 ? r + 360.0 : r;
                };
                const double azS = wrap360d(hNorth + 180.0);
                const double azE = wrap360d(hNorth + 90.0);
                const double azW = wrap360d(hNorth + 270.0);
                const double azN = wrap360d(hNorth);
                if (pvCfg.planes.size() <= 1) {
                    pvCfg.planes.clear();
                    if (cfgSnap.selectedRefSide == 0) {
                        pvCfg.house_frame.auto_select_best_side = true;
                        pvCfg.planes.push_back(pv::PlaneConfig{
                            "Ref S (Auto)", cfgSnap.baseTiltDeg, azS, cfgSnap.systemRatedKwp});
                    } else {
                        pvCfg.house_frame.auto_select_best_side = false;
                        const char *labels[] = {"Ref S", "Ref E", "Ref W", "Ref N"};
                        const double azs[] = {azS, azE, azW, azN};
                        const int idx = std::clamp(cfgSnap.selectedRefSide - 1, 0, 3);
                        pvCfg.planes.push_back(pv::PlaneConfig{
                            labels[idx], cfgSnap.baseTiltDeg, azs[idx], cfgSnap.systemRatedKwp});
                    }
                } else {
                    pvCfg.house_frame.auto_select_best_side = false;
                }

                std::filesystem::create_directories(".cache/solar_report_build");
                pv::saveSolarDefaults(".cache/solar_defaults.cfg", pvCfg);

                pv::PvAnalysisResult res = pv::runPvAnalysis(siteData, pvCfg);
                const std::string jsonPath = ".cache/solar_report_build/analysis_results.json";
                std::string jsonErr;
                pv::writeSolarAnalysisJson(jsonPath, res, &jsonErr);

                if (solarCancelFlag.load(std::memory_order_acquire)) {
                    std::lock_guard<std::mutex> lock(solarSyncMutex);
                    solarSyncRunning = false;
                    solarSyncStatus = "Cancelled.";
                    return;
                }

                // Stage 4: Invoke Python report builder (no shell)
                setStage(0.80f, "Stage 4/5: Rendering vector PDFs & compiling LaTeX report...");
                std::filesystem::create_directories(cfgSnap.outputDir);
                const std::time_t nowRun = std::time(nullptr);
                std::tm runUtc{};
                gmtime_r(&nowRun, &runUtc);
                char tsSuffix[32];
                std::snprintf(tsSuffix, sizeof(tsSuffix), "%04d%02d%02d_%02d%02d%02d",
                              runUtc.tm_year + 1900, runUtc.tm_mon + 1, runUtc.tm_mday,
                              runUtc.tm_hour, runUtc.tm_min, runUtc.tm_sec);
                std::ostringstream pdfNameOss;
                pdfNameOss << std::fixed << std::setprecision(3)
                           << "solar_report_" << cfgSnap.latDeg << "_" << cfgSnap.lonDeg
                           << "_" << startStr << "_" << endStr << "_" << tsSuffix << ".pdf";
                const std::filesystem::path pdfPath =
                    std::filesystem::path(cfgSnap.outputDir) / pdfNameOss.str();
                std::filesystem::path pairedJsonPath = pdfPath;
                pairedJsonPath.replace_extension(".json");
                std::error_code copyEc;
                std::filesystem::copy_file(
                    jsonPath, pairedJsonPath,
                    std::filesystem::copy_options::overwrite_existing, copyEc);
                const std::string pyBin =
                    std::filesystem::exists(".venv/bin/python3") ? ".venv/bin/python3" : "python3";
                const std::string reportScript =
                    resolveResourcePath("scripts/build_solar_report.py");
                const earth::ProcessResult procRes = earth::runProcess(
                    {pyBin, reportScript, jsonPath, "-o", pdfPath.string()},
                    &solarCancelFlag, 300);

                std::lock_guard<std::mutex> lock(solarSyncMutex);
                solarSyncRunning = false;
                solarSyncProgress = 1.0f;
                if (procRes.cancelled) {
                    solarSyncStatus = "Cancelled.";
                } else if (procRes.launched && procRes.exitCode == 0 &&
                           std::filesystem::exists(pdfPath)) {
                    solarSyncPdfPath = pdfPath.string();
                    solarSyncStatus = "Stage 5/5: Report ready: " + pdfPath.string();
                    if (cfgSnap.autoOpenPdf) {
                        solarSyncAutoOpen = true;
                    }
                } else {
                    std::string tail;
                    if (!procRes.output.empty()) {
                        const size_t pos = procRes.output.rfind('\n', procRes.output.size() > 1 ? procRes.output.size() - 2 : 0);
                        tail = (pos != std::string::npos) ? procRes.output.substr(pos + 1) : procRes.output;
                        if (tail.size() > 200) tail = tail.substr(tail.size() - 200);
                    }
                    solarSyncStatus = "Report generation failed (exit " +
                                      std::to_string(procRes.exitCode) + ")" +
                                      (tail.empty() ? "." : (": " + tail));
                }
            });
        }

        {
            std::lock_guard<std::mutex> lock(solarSyncMutex);
            solarState.running = solarSyncRunning;
            solarState.progress = solarSyncProgress;
            if (!solarSyncStatus.empty()) {
                solarState.status = solarSyncStatus;
            }
            if (!solarSyncPdfPath.empty()) {
                solarState.lastPdfPath = solarSyncPdfPath;
            }
            if (solarSyncAutoOpen) {
                solarSyncAutoOpen = false;
                solarState.requestOpenPdf = true;
            }
        }

        if (exportWin.requestCancel || inspector.requestCancelExport) {
            exportWin.requestCancel = false;
            inspector.requestCancelExport = false;
            exportSync.cancelRequested.store(true, std::memory_order_release);
            std::lock_guard<std::mutex> lock(exportSync.mutex);
            exportSync.status = "Cancelling...";
        }
        if (exportSync.active.load(std::memory_order_acquire)) {
            exportWin.running = true;
            exportWin.progress =
                exportSync.progress.load(std::memory_order_acquire);
            inspector.exporting = true;
            inspector.exportProgress = exportWin.progress;
            std::lock_guard<std::mutex> lock(exportSync.mutex);
            exportWin.status = exportSync.status;
            inspector.exportStatus = exportSync.status;
        } else {
            bool shouldAutoOpen = false;
            {
                std::lock_guard<std::mutex> lock(exportSync.mutex);
                if (exportSync.finished) {
                    exportSync.finished = false;
                    exportWin.running = false;
                    exportWin.progress =
                        exportSync.progress.load(std::memory_order_acquire);
                    exportWin.status = exportSync.status;
                    exportWin.lastOutputPath = exportSync.lastOutputPath;
                    shouldAutoOpen = exportSync.autoOpenOnFinish &&
                                     !exportWin.lastOutputPath.empty();
                    exportSync.autoOpenOnFinish = false;
                    inspector.exporting = false;
                    inspector.exportProgress = exportWin.progress;
                    inspector.exportStatus = exportSync.status;
                    inspector.previewValues = exportSync.previewValues;
                    inspector.previewLabel = exportSync.previewLabel;
                }
            }
            if (shouldAutoOpen) {
                exportWin.requestOpenLastOutput = true;
            }
        }

        SDL_Event event;
        while (SDL_PollEvent(&event)) {
            ui.processEvent(event);

            if (event.type == SDL_EVENT_QUIT) {
                if (exportSync.active.load(std::memory_order_acquire) ||
                    solarState.running) {
                    closePrompt.open = true;
                } else {
                    running = false;
                }
            } else if (event.type == SDL_EVENT_KEY_DOWN &&
                       !ui.wantCaptureKeyboard()) {
                switch (event.key.key) {
                case SDLK_ESCAPE:
                    if (solarState.houseFrameAlignMode) {
                        solarState.houseFrameAlignMode = false;
                        solarState.houseDragMode = 0;
                    } else if (solarState.open && !solarState.running) {
                        solarState.open = false;
                    } else if (exportWin.open && !exportWin.running) {
                        exportWin.open = false;
                    } else if (inspector.open) {
                        inspector.open = false;
                    } else if (exportSync.active.load(
                                   std::memory_order_acquire) ||
                               solarState.running) {
                        closePrompt.open = true;
                    } else {
                        running = false;
                    }
                    break;
                case SDLK_R:
                    camera.reset();
                    break;
                case SDLK_S:
                    controls.showStations = !controls.showStations;
                    break;
                case SDLK_U:
                    units = (units == UnitSystem::Metric)
                                ? UnitSystem::Imperial
                                : UnitSystem::Metric;
                    break;
                case SDLK_V:
                    if (!datasetRegistry.empty()) {
                        controls.activeDatasetIndex =
                            (controls.activeDatasetIndex + 1) %
                            static_cast<int>(datasetRegistry.size());
                        controls.datasetChanged = true;
                    }
                    break;
                case SDLK_1:
                    style.nextTheme();
                    currentStyleVer = tileCache.setStyle(style);
                    break;
                case SDLK_2:
                    style.showBoundaries = !style.showBoundaries;
                    currentStyleVer = tileCache.setStyle(style);
                    break;
                case SDLK_3:
                    style.showRoads = !style.showRoads;
                    currentStyleVer = tileCache.setStyle(style);
                    break;
                case SDLK_4:
                case SDLK_G:
                    style.showGrid = !style.showGrid;
                    break;
                case SDLK_5:
                case SDLK_L:
                    style.showLabels = !style.showLabels;
                    break;
                default:
                    break;
                }
            } else if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN &&
                       event.button.button == SDL_BUTTON_LEFT &&
                       solarState.open && solarState.houseFrameAlignMode &&
                       !ui.wantCaptureMouse()) {
                const float mx = event.button.x;
                const float my = event.button.y;
                const float cx = solarState.houseCenterScreenX;
                const float cy = solarState.houseCenterScreenY;
                const float dx = mx - cx;
                const float dy = my - cy;
                const float dist = std::hypot(dx, dy);
                if (solarState.houseCenterVisible && dist <= 16.0f) {
                    solarState.houseDragMode = 2; // move center
                } else if (solarState.houseCenterVisible &&
                           std::fabs(dist - solarState.houseRadiusPx) <= 24.0f) {
                    solarState.houseDragMode = 1; // rotate
                    float az = std::atan2(dx, -dy) * (180.0f / 3.14159265f);
                    if (az < 0.0f) az += 360.0f;
                    solarState.housePrimaryAzDeg = az;
                    solarState.houseFrameEnabled = true;
                } else {
                    solarState.houseDragMode = 3; // free trace line
                    solarState.houseDrawStartX = mx;
                    solarState.houseDrawStartY = my;
                    solarState.houseDrawCurX = mx;
                    solarState.houseDrawCurY = my;
                }
            } else if (event.type == SDL_EVENT_MOUSE_BUTTON_UP &&
                       event.button.button == SDL_BUTTON_LEFT &&
                       solarState.houseDragMode != 0) {
                solarState.houseDragMode = 0;
            } else if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN &&
                       event.button.button == SDL_BUTTON_RIGHT &&
                       !ui.wantCaptureMouse()) {
                int winW = 0;
                int winH = 0;
                SDL_GetWindowSize(window, &winW, &winH);
                double hitLat = 0.0;
                double hitLon = 0.0;
                if (camera.screenToLatLon(event.button.x, event.button.y, winW,
                                          winH, hitLat, hitLon)) {
                    inspector.open = true;
                    inspector.latDeg = hitLat;
                    inspector.lonDeg = hitLon;
                    if (solarState.open) {
                        solarState.latDeg = hitLat;
                        solarState.lonDeg = hitLon;
                        solarState.houseCenterLatDeg = hitLat;
                        solarState.houseCenterLonDeg = hitLon;
                    }
                    if (exportWin.open) {
                        exportWin.latDeg = hitLat;
                        exportWin.lonDeg = hitLon;
                    }
                    inspector.valid = false;
                    inspector.selectedStationInfo.clear();
                    if (controls.showStations && currentRawPoints &&
                        !currentRawPoints->empty()) {
                        const double tolDeg = std::clamp(
                            camera.visibleVerticalDegrees() * 0.025, 0.01, 0.5);
                        double bestDist2 = tolDeg * tolDeg;
                        const DataPoint *bestPt = nullptr;
                        for (const auto &pt : *currentRawPoints) {
                            const double dLat = pt.latDeg - hitLat;
                            const double dLon =
                                std::remainder(pt.lonDeg - hitLon, 360.0);
                            const double d2 = dLat * dLat + dLon * dLon;
                            if (d2 < bestDist2) {
                                bestDist2 = d2;
                                bestPt = &pt;
                            }
                        }
                        if (bestPt) {
                            std::string ageSuffix;
                            if (bestPt->timestampSec > 0) {
                                const int64_t nowTs =
                                    static_cast<int64_t>(std::time(nullptr));
                                const int64_t ageSec = std::max<int64_t>(
                                    0, nowTs - bestPt->timestampSec);
                                const std::time_t obsTime =
                                    static_cast<std::time_t>(
                                        bestPt->timestampSec);
                                std::tm tmObs{};
                                gmtime_r(&obsTime, &tmObs);
                                char ageBuf[64];
                                const int64_t mins = ageSec / 60;
                                if (mins < 60) {
                                    std::snprintf(
                                        ageBuf, sizeof(ageBuf),
                                        " @ %02d:%02d UTC (%lldm ago)",
                                        tmObs.tm_hour, tmObs.tm_min,
                                        static_cast<long long>(mins));
                                } else {
                                    const int64_t hrs = mins / 60;
                                    const int64_t remMins = mins % 60;
                                    std::snprintf(
                                        ageBuf, sizeof(ageBuf),
                                        " @ %02d:%02d UTC (%lldh %lldm ago)",
                                        tmObs.tm_hour, tmObs.tm_min,
                                        static_cast<long long>(hrs),
                                        static_cast<long long>(remMins));
                                }
                                ageSuffix = ageBuf;
                            }
                            char buf[256];
                            std::snprintf(
                                buf, sizeof(buf),
                                "Station %s (%.3f, %.3f, %.0f m): %.2f %s%s",
                                bestPt->stationId.c_str(), bestPt->latDeg,
                                bestPt->lonDeg, bestPt->elevationM,
                                bestPt->value, controls.datasetUnit.c_str(),
                                ageSuffix.c_str());
                            inspector.selectedStationInfo = buf;
                        }
                    }
                    inspector.previewValues.clear();
                    inspector.previewLabel.clear();

                    enqueueInspect(hitLat, hitLon, currentDataset, currentCfg,
                                   currentModel, currentRawPoints,
                                   currentBaseCfg, currentSnapshotTs);
                }
            } else if (event.type == SDL_EVENT_MOUSE_MOTION &&
                       !ui.wantCaptureMouse()) {
                if (solarState.open && solarState.houseFrameAlignMode &&
                    solarState.houseDragMode != 0 &&
                    (event.motion.state & SDL_BUTTON_LMASK) != 0) {
                    int winW = 0;
                    int winH = 0;
                    SDL_GetWindowSize(window, &winW, &winH);
                    const float mx = event.motion.x;
                    const float my = event.motion.y;
                    if (solarState.houseDragMode == 1) {
                        const float dx = mx - solarState.houseCenterScreenX;
                        const float dy = my - solarState.houseCenterScreenY;
                        float az = std::atan2(dx, -dy) * (180.0f / 3.14159265f);
                        if ((SDL_GetModState() & SDL_KMOD_SHIFT) != 0) {
                            az = std::round(az / 5.0f) * 5.0f;
                        }
                        if (az < 0.0f) az += 360.0f;
                        if (az >= 360.0f) az -= 360.0f;
                        solarState.housePrimaryAzDeg = az;
                        solarState.houseFrameEnabled = true;
                    } else if (solarState.houseDragMode == 2) {
                        double lat = 0.0, lon = 0.0;
                        if (camera.screenToLatLon(mx, my, winW, winH, lat, lon)) {
                            solarState.houseCenterLatDeg = lat;
                            solarState.houseCenterLonDeg = lon;
                            solarState.latDeg = lat;
                            solarState.lonDeg = lon;
                            inspector.latDeg = lat;
                            inspector.lonDeg = lon;
                            solarState.houseFrameEnabled = true;
                        }
                    } else if (solarState.houseDragMode == 3) {
                        solarState.houseDrawCurX = mx;
                        solarState.houseDrawCurY = my;
                        const float vx = mx - solarState.houseDrawStartX;
                        const float vy = my - solarState.houseDrawStartY;
                        if (std::hypot(vx, vy) >= 8.0f) {
                            const float midX = 0.5f * (solarState.houseDrawStartX + mx);
                            const float midY = 0.5f * (solarState.houseDrawStartY + my);
                            double lat = 0.0, lon = 0.0;
                            if (camera.screenToLatLon(midX, midY, winW, winH, lat, lon)) {
                                solarState.houseCenterLatDeg = lat;
                                solarState.houseCenterLonDeg = lon;
                                solarState.latDeg = lat;
                                solarState.lonDeg = lon;
                                inspector.latDeg = lat;
                                inspector.lonDeg = lon;
                            }
                            float az = std::atan2(vx, -vy) * (180.0f / 3.14159265f);
                            if (az < 0.0f) az += 360.0f;
                            solarState.housePrimaryAzDeg = az;
                            solarState.houseFrameEnabled = true;
                        }
                    }
                } else if ((event.motion.state & SDL_BUTTON_LMASK) != 0) {
                    int winW = 0;
                    int winH = 0;
                    SDL_GetWindowSize(window, &winW, &winH);
                    camera.rotate(static_cast<double>(event.motion.xrel),
                                  static_cast<double>(event.motion.yrel),
                                  static_cast<double>(winH));
                }
            } else if (event.type == SDL_EVENT_MOUSE_WHEEL &&
                       !ui.wantCaptureMouse()) {
                camera.zoom(static_cast<double>(event.wheel.y));
            }
        }

        camera.update(dt);
        controls.camLatDeg = camera.latDeg();
        controls.camLonDeg = camera.lonDeg();
        controls.camAltM = camera.altitudeMeters();

        // Live solar position & daily solar arc for HUD compass
        {
            const double refLat = solarState.open ? solarState.latDeg : controls.camLatDeg;
            const double refLon = solarState.open ? solarState.lonDeg : controls.camLonDeg;
            const int64_t nowTs = currentSnapshotTs;
            const SolarAngles eph = computeSolarAngles(refLat, refLon, nowTs);
            constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;
            double azDeg = std::fmod(eph.azRad * kRadToDeg, 360.0);
            if (azDeg < 0.0) azDeg += 360.0;
            controls.sunAzDeg = azDeg;
            controls.sunElevDeg = eph.elevRad * kRadToDeg;

            static int64_t cachedSunDay = -1;
            static int cachedSunLat10 = 999999;
            static int cachedSunLon10 = 999999;
            const int64_t dayIdx = nowTs / 86400;
            const int lat10 = static_cast<int>(std::llround(refLat * 10.0));
            const int lon10 = static_cast<int>(std::llround(refLon * 10.0));
            if (dayIdx != cachedSunDay || lat10 != cachedSunLat10 || lon10 != cachedSunLon10) {
                cachedSunDay = dayIdx;
                cachedSunLat10 = lat10;
                cachedSunLon10 = lon10;
                const int64_t dayStart = dayIdx * 86400;
                bool found = false;
                double firstAz = 110.0, lastAz = 250.0;
                for (int s = 0; s < 96; ++s) {
                    const SolarAngles se = computeSolarAngles(refLat, refLon, dayStart + s * 900);
                    if (se.elevRad > 0.0) {
                        double saz = std::fmod(se.azRad * kRadToDeg, 360.0);
                        if (saz < 0.0) saz += 360.0;
                        if (!found) {
                            firstAz = saz;
                            found = true;
                        }
                        lastAz = saz;
                    }
                }
                controls.hasSunArc = found;
                if (found) {
                    controls.sunArcStartAzDeg = firstAz;
                    controls.sunArcEndAzDeg = lastAz;
                }
            }
        }

        if (!solarState.open) {
            solarState.houseFrameAlignMode = false;
            solarState.houseDragMode = 0;
        } else if (solarState.houseFrameEnabled || solarState.houseFrameAlignMode) {
            int winW = 0;
            int winH = 0;
            SDL_GetWindowSize(window, &winW, &winH);
            double sx = 0.0;
            double sy = 0.0;
            solarState.houseCenterVisible = camera.latLonToScreen(
                solarState.houseCenterLatDeg, solarState.houseCenterLonDeg,
                static_cast<double>(winW), static_cast<double>(winH), sx, sy);
            solarState.houseCenterScreenX = static_cast<float>(sx);
            solarState.houseCenterScreenY = static_cast<float>(sy);
        } else {
            solarState.houseCenterVisible = false;
        }

        // Build ImGui frame
        controls.isLightTheme = (style.theme == ThemePreset::CartoLight);
        controls.computingGlobal = dataOverlay.isComputingGlobal();
        controls.computingLocal = dataOverlay.isComputingLocal();
        if (closePrompt.open || closePrompt.waitingToClose) {
            const bool exportActive =
                exportSync.active.load(std::memory_order_acquire) ||
                solarState.running;
            if (exportSync.active.load(std::memory_order_acquire)) {
                closePrompt.progress = exportWin.progress;
                closePrompt.status = exportWin.status;
            } else if (solarState.running) {
                closePrompt.progress = solarState.progress;
                closePrompt.status = solarState.status;
            }
            if (closePrompt.confirmCloseNow) {
                running = false;
            } else if (closePrompt.cancelClose) {
                closePrompt.open = false;
                closePrompt.waitingToClose = false;
                closePrompt.cancelClose = false;
            } else if (closePrompt.waitingToClose && !exportActive) {
                running = false;
            } else if (closePrompt.open && !exportActive) {
                closePrompt.open = false;
            }
        }

        ui.buildFrame(controls, inspector, solarState, exportWin, &closePrompt);

        if (controls.requestResetCamera) {
            controls.requestResetCamera = false;
            camera.reset();
        }

        if (controls.search.requestSearch && !controls.search.searching) {
            controls.search.requestSearch = false;
            const std::string q = controls.search.query;
            if (!q.empty()) {
                if (searchThread.joinable()) {
                    searchThread.join();
                }
                {
                    std::lock_guard<std::mutex> lock(searchSyncMutex);
                    searchSyncRunning = true;
                    searchSyncReady = false;
                    searchSyncStatus = "Searching...";
                    searchSyncResults.clear();
                }
                controls.search.searching = true;
                controls.search.status = "Searching...";
                controls.search.results.clear();

                searchThread = std::thread([&, q]() {
                    std::vector<UiControlState::SearchResult> out;
                    std::string status;
                    double pLat = 0.0, pLon = 0.0;
                    if (std::sscanf(q.c_str(), " %lf , %lf", &pLat, &pLon) == 2 ||
                        std::sscanf(q.c_str(), " %lf %lf", &pLat, &pLon) == 2) {
                        UiControlState::SearchResult r;
                        char buf[64];
                        std::snprintf(buf, sizeof(buf), "%.4f, %.4f", pLat, pLon);
                        r.displayName = buf;
                        r.latDeg = pLat;
                        r.lonDeg = pLon;
                        out.push_back(r);
                    } else {
                        std::string encoded;
                        for (unsigned char c : q) {
                            if (std::isalnum(c) || c == '-' || c == '_' || c == '.' || c == '~') {
                                encoded += static_cast<char>(c);
                            } else if (c == ' ') {
                                encoded += '+';
                            } else {
                                char hex[4];
                                std::snprintf(hex, sizeof(hex), "%%%02X", c);
                                encoded += hex;
                            }
                        }
                        const size_t h = std::hash<std::string>{}(q);
                        const std::string cachePath =
                            ".cache/data/geocode/" + std::to_string(h) + ".json";
                        std::string body;
                        const std::string url =
                            "https://nominatim.openstreetmap.org/search?format=json&limit=5&q=" +
                            encoded;
                        if (http_utils::httpGetCached(url, cachePath, 86400, body, 10) &&
                            !body.empty()) {
                            size_t pos = 0;
                            while (out.size() < 5) {
                                size_t latPos = body.find("\"lat\":\"", pos);
                                size_t lonPos = body.find("\"lon\":\"", pos);
                                size_t namePos = body.find("\"display_name\":\"", pos);
                                if (latPos == std::string::npos || lonPos == std::string::npos ||
                                    namePos == std::string::npos) {
                                    break;
                                }
                                latPos += 7;
                                lonPos += 7;
                                namePos += 16;
                                size_t latEnd = body.find('"', latPos);
                                size_t lonEnd = body.find('"', lonPos);
                                size_t nameEnd = body.find('"', namePos);
                                if (latEnd == std::string::npos || lonEnd == std::string::npos ||
                                    nameEnd == std::string::npos) {
                                    break;
                                }
                                UiControlState::SearchResult r;
                                r.latDeg = std::stod(body.substr(latPos, latEnd - latPos));
                                r.lonDeg = std::stod(body.substr(lonPos, lonEnd - lonPos));
                                r.displayName = body.substr(namePos, nameEnd - namePos);
                                out.push_back(std::move(r));
                                pos = std::max({latEnd, lonEnd, nameEnd}) + 1;
                            }
                        }
                        if (out.empty()) {
                            status = "No results found.";
                        }
                    }
                    std::lock_guard<std::mutex> lock(searchSyncMutex);
                    searchSyncRunning = false;
                    searchSyncReady = true;
                    searchSyncStatus = status;
                    searchSyncResults = std::move(out);
                });
            }
        }

        {
            std::lock_guard<std::mutex> lock(searchSyncMutex);
            controls.search.searching = searchSyncRunning;
            if (searchSyncReady) {
                searchSyncReady = false;
                controls.search.status = searchSyncStatus;
                controls.search.results = std::move(searchSyncResults);
                if (controls.search.results.size() == 1) {
                    controls.search.selectedResultIndex = 0;
                }
            }
        }

        if (controls.search.selectedResultIndex >= 0 &&
            controls.search.selectedResultIndex <
                static_cast<int>(controls.search.results.size())) {
            const auto r = controls.search.results[controls.search.selectedResultIndex];
            controls.search.selectedResultIndex = -1;
            camera.flyTo(r.latDeg, r.lonDeg, 25000.0);
            inspector.latDeg = r.latDeg;
            inspector.lonDeg = r.lonDeg;
            inspector.open = true;
            inspector.valid = false;
            inspector.selectedStationInfo.clear();
            inspector.previewValues.clear();
            inspector.previewLabel.clear();

            enqueueInspect(r.latDeg, r.lonDeg, currentDataset, currentCfg,
                           currentModel, currentRawPoints, currentBaseCfg,
                           currentSnapshotTs);
        }

        // Handle UI actions
        if (controls.datasetChanged) {
            controls.datasetChanged = false;
            if (exportSync.active.load(std::memory_order_acquire)) {
                controls.activeDatasetIndex = activeDatasetIdx;
                inspector.exportStatus =
                    "Wait for export to finish before switching dataset";
            } else {
                inspector.previewValues.clear();
                inspector.previewLabel.clear();
                requestDatasetLoad(controls.activeDatasetIndex, false);
            }
        }

        if (controls.requestRefreshData ||
            reconnectRefreshRequested.exchange(false, std::memory_order_acq_rel)) {
            controls.requestRefreshData = false;
            if (!exportSync.active.load(std::memory_order_acquire)) {
                requestDatasetLoad(activeDatasetIdx, true);
            }
        }

        const uint64_t curCloudVer = cloudBaseline->version();
        const bool cloudUpdated = (curCloudVer != lastCloudVer);
        const bool solarCloudToggled =
            (controls.solarUseCloudBaseline != lastSolarUseCloud);
        if (cloudUpdated || solarCloudToggled) {
            lastCloudVer = curCloudVer;
            lastSolarUseCloud = controls.solarUseCloudBaseline;
            if (currentBaselineMode == BaselineMode::CloudCover) {
                controls.datasetStatus = cloudBaseline->statusSummary();
                controls.paramsChanged = true;
            } else if (currentBaselineMode == BaselineMode::SolarClearSky) {
                if (currentRawPoints && !currentRawPoints->empty() &&
                    controls.useSensorData) {
                    const uint64_t gen = loadGen.load(std::memory_order_acquire);
                    {
                        std::lock_guard<std::mutex> lock(cloudRebuildCvMutex);
                        cloudRebuildPendingReq = CloudRebuildRequest{
                            gen, currentModel, currentRawPoints, currentCfg,
                            currentSnapshotTs, controls.solarUseCloudBaseline};
                    }
                    cloudRebuildCv.notify_one();
                } else {
                    controls.paramsChanged = true;
                }
            }
        }

        if (controls.paramsChanged &&
            ((currentModel && currentModel->isBuilt()) ||
             currentBaselineMode == BaselineMode::SolarClearSky ||
             currentBaselineMode == BaselineMode::CloudCover)) {
            controls.paramsChanged = false;
            {
                std::lock_guard<std::mutex> lock(modelMutex);
                ++modelVersion;
                currentModelVer = modelVersion;
            }
            const OverlayBaselineConfig updatedBaseCfg =
                makeBaselineConfig(currentBaselineMode, currentSnapshotTs);
            currentBaseCfg = updatedBaseCfg;
            dataOverlay.triggerGlobalRebuild(currentModel, elevationService,
                                             updatedBaseCfg);
            if (currentBaselineMode == BaselineMode::WindLogRatio &&
                currentModel && currentModel->isBuilt()) {
                std::thread([&, currentModel, currentSnapshotTs,
                             hub100m = updatedBaseCfg.windHubHeight100m]() {
                    rebuildWindParticles(currentModel, currentSnapshotTs,
                                         hub100m);
                }).detach();
            }

            if (inspector.open) {
                enqueueInspect(inspector.latDeg, inspector.lonDeg, currentDataset,
                               currentCfg, currentModel, currentRawPoints,
                               updatedBaseCfg, currentSnapshotTs);
            }
        }

        if (exportWin.requestBrowseOutputDir || inspector.requestBrowseExportDir) {
            exportWin.requestBrowseOutputDir = false;
            inspector.requestBrowseExportDir = false;
            const char *defaultLoc =
                (exportWin.outputDir[0] != '\0') ? exportWin.outputDir : nullptr;
            SDL_ShowOpenFolderDialog(onFolderDialogComplete, &folderDialog,
                                     window, defaultLoc, false);
        }

        if ((exportWin.requestExport || inspector.requestExport) &&
            !exportSync.active.load(std::memory_order_acquire)) {
            const bool fromWin = exportWin.requestExport;
            exportWin.requestExport = false;
            inspector.requestExport = false;
            int64_t startUtc = 0;
            int64_t endUtc = 0;
            std::string startStr;
            std::string endStr;
            if (fromWin && exportWin.timePresetIndex != 3) {
                const int64_t nowTs = static_cast<int64_t>(std::time(nullptr));
                const int64_t spanSec =
                    (exportWin.timePresetIndex == 0)
                        ? 86400LL
                        : ((exportWin.timePresetIndex == 2) ? 30LL * 86400LL
                                                          : 7LL * 86400LL);
                startUtc = nowTs - spanSec;
                endUtc = nowTs;
                auto fmtDate = [](int64_t ts) {
                    std::time_t tt = static_cast<std::time_t>(ts);
                    std::tm tm{};
                    gmtime_r(&tt, &tm);
                    char buf[16];
                    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02d",
                                  tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday);
                    return std::string(buf);
                };
                startStr = fmtDate(startUtc);
                endStr = fmtDate(endUtc);
            } else {
                const char *sd = fromWin ? exportWin.startDate
                                         : inspector.startDate;
                const char *ed = fromWin ? exportWin.endDate
                                         : inspector.endDate;
                if (!parseUtcDateYmd(sd, false, startUtc) ||
                    !parseUtcDateYmd(ed, true, endUtc) || endUtc <= startUtc) {
                    exportWin.status = "Invalid date range (YYYY-MM-DD)";
                    inspector.exportStatus = exportWin.status;
                    startUtc = endUtc = 0;
                } else {
                    startStr = sd;
                    endStr = ed;
                }
            }

            if (endUtc > startUtc) {
                constexpr int64_t kStepsSec[5] = {900, 1800, 3600, 21600,
                                                  86400};
                const int stepIdx = std::clamp(
                    fromWin ? exportWin.stepIndex : inspector.stepIndex, 0, 4);
                const int64_t stepSec = kStepsSec[stepIdx];

                const double latDeg =
                    fromWin ? exportWin.latDeg : inspector.latDeg;
                const double lonDeg =
                    fromWin ? exportWin.lonDeg : inspector.lonDeg;
                const double elevM =
                    fromWin ? exportWin.elevationM : inspector.elevationM;
                const std::string exportDirStr(
                    (fromWin ? exportWin.outputDir : inspector.exportDir)[0] !=
                            '\0'
                        ? (fromWin ? exportWin.outputDir : inspector.exportDir)
                        : "exports");
                const std::string tzStr(
                    exportWin.timezone[0] != '\0' ? exportWin.timezone : "UTC");
                const OverlayBaselineConfig exportBaseCfg =
                    makeBaselineConfig(currentBaselineMode, currentSnapshotTs);
                const bool incSolar =
                    fromWin ? exportWin.includeSolar
                            : inspector.exportIncludeSolar;
                const bool incTemp =
                    fromWin ? exportWin.includeTemp
                            : inspector.exportIncludeTemp;
                const bool incWind = fromWin ? exportWin.includeWind : false;
                const bool incPressure =
                    fromWin ? exportWin.includePressure : false;
                const bool incHumidity =
                    fromWin ? exportWin.includeHumidity : false;
                const bool incPrecip =
                    fromWin ? exportWin.includePrecip : false;
                const bool incClouds =
                    fromWin ? exportWin.includeClouds : false;
                const bool wantCsv = fromWin ? exportWin.exportCsv : true;
                const bool wantXlsx = fromWin ? exportWin.exportXlsx : false;
                const bool wantPdf = fromWin ? exportWin.exportPdf : false;
                const bool autoOpenOut =
                    fromWin ? exportWin.autoOpenOutput : false;
                const bool isUnifiedWeather =
                    (incSolar || incTemp || incWind || incPressure ||
                     incHumidity || incPrecip || incClouds);

                if (exportThread.joinable()) {
                    exportThread.join();
                }
                exportSync.cancelRequested.store(false,
                                                 std::memory_order_release);
                exportSync.active.store(true, std::memory_order_release);
                exportSync.progress.store(0.02f, std::memory_order_release);
                {
                    std::lock_guard<std::mutex> lock(exportSync.mutex);
                    exportSync.status = isUnifiedWeather
                                            ? "Loading stations & history..."
                                            : (controls.useSensorData
                                                   ? "Fetching station history..."
                                                   : "Evaluating baseline model...");
                    exportSync.lastOutputPath.clear();
                    exportSync.autoOpenOnFinish = autoOpenOut;
                    exportSync.finished = false;
                }

                exportThread = std::thread(
                    [&, model = currentModel, rawPts = currentRawPoints,
                     exportDataset = currentDataset, cfg = currentCfg,
                     exportBaseCfg, latDeg, lonDeg, elevM, startUtc, endUtc,
                     stepSec, startStr, endStr, exportDirStr, tzStr, incSolar,
                     incTemp, incWind, incPressure, incHumidity, incPrecip,
                     incClouds, wantCsv, wantXlsx, wantPdf,
                     isUnifiedWeather]() {
                        if (isUnifiedWeather) {
                            const GeoBounds siteVp{
                                std::max(-85.0, latDeg - 1.5),
                                std::min(85.0, latDeg + 1.5),
                                lonDeg - 2.0,
                                lonDeg + 2.0};
                            if (stationPool) {
                                stationPool->fetchRegionLatest(
                                    siteVp, ".cache/data",
                                    &exportSync.cancelRequested);
                                std::vector<DataPoint> tmpVpPts;
                                if (incSolar) {
                                    stationPool->fetchViewportFor(
                                        siteVp, ".cache/data",
                                        WeatherVar::SolarGhi, tmpVpPts, 350.0,
                                        true);
                                }
                                if ((incTemp || incHumidity) &&
                                    !exportSync.cancelRequested.load(
                                        std::memory_order_acquire)) {
                                    stationPool->fetchViewportFor(
                                        siteVp, ".cache/data",
                                        WeatherVar::Temperature, tmpVpPts,
                                        350.0, true);
                                }
                                if (incWind &&
                                    !exportSync.cancelRequested.load(
                                        std::memory_order_acquire)) {
                                    stationPool->fetchViewportFor(
                                        siteVp, ".cache/data",
                                        WeatherVar::WindSpeed, tmpVpPts, 350.0,
                                        true);
                                }
                                if (incPressure &&
                                    !exportSync.cancelRequested.load(
                                        std::memory_order_acquire)) {
                                    stationPool->fetchViewportFor(
                                        siteVp, ".cache/data",
                                        WeatherVar::Pressure, tmpVpPts, 350.0,
                                        true);
                                }
                                if (incHumidity &&
                                    !exportSync.cancelRequested.load(
                                        std::memory_order_acquire)) {
                                    stationPool->fetchViewportFor(
                                        siteVp, ".cache/data",
                                        WeatherVar::Humidity, tmpVpPts, 350.0,
                                        true);
                                }
                                if (incPrecip &&
                                    !exportSync.cancelRequested.load(
                                        std::memory_order_acquire)) {
                                    stationPool->fetchViewportFor(
                                        siteVp, ".cache/data",
                                        WeatherVar::Precip, tmpVpPts, 350.0,
                                        true);
                                }
                            }

                            BaselineRefs exportRefs{chelsaBaseline,
                                                    windBaseline,
                                                    cloudBaseline,
                                                    pressureBaseline,
                                                    humidityBaseline,
                                                    precipBaseline,
                                                    elevationService,
                                                    false};
                            std::vector<DynamicalSample> dynHistSeries;
                            if ((incTemp || incWind || incPressure ||
                                 incHumidity) &&
                                dynamicalBaseline && startUtc <= endUtc &&
                                !exportSync.cancelRequested.load(
                                    std::memory_order_acquire)) {
                                dynamicalBaseline->fetchHistoricalSeries(
                                    latDeg, lonDeg, startUtc, endUtc,
                                    dynHistSeries);
                            }
                            const DynamicalSeriesMeans dynMeans =
                                DynamicalBaseline::computeSeriesMeans(
                                    dynHistSeries);
                            auto prepareVar = [&](WeatherVar var,
                                                  BaselineMode bMode,
                                                  SpatioTemporalModel &outStm,
                                                  const L1OffsetCallback &l1Override = {},
                                                  const AdvectionVelocity &adv = {}) {
                                if (!stationPool) return;
                                std::vector<DataPoint> varPts;
                                stationPool->extractHistoryCapableVariable(
                                    var, varPts);
                                if (varPts.empty()) {
                                    stationPool->extractVariable(var, varPts);
                                }
                                std::vector<std::string> stnIds;
                                const glm::dvec3 qUnit =
                                    kriging_math::latLonToUnitSphere(latDeg,
                                                                     lonDeg);
                                std::vector<std::pair<double, size_t>> dists;
                                dists.reserve(varPts.size());
                                for (size_t i = 0; i < varPts.size(); ++i) {
                                    if (varPts[i].stationId.empty()) continue;
                                    const double d =
                                        kriging_math::chordalDistance(
                                            qUnit,
                                            kriging_math::latLonToUnitSphere(
                                                varPts[i].latDeg,
                                                varPts[i].lonDeg));
                                    dists.emplace_back(d, i);
                                }
                                const size_t k =
                                    std::min<size_t>(24, dists.size());
                                std::partial_sort(
                                    dists.begin(),
                                    dists.begin() + static_cast<ptrdiff_t>(k),
                                    dists.end());
                                for (size_t i = 0; i < k; ++i) {
                                    stnIds.push_back(
                                        varPts[dists[i].second].stationId);
                                }
                                std::vector<DataPoint> histPts;
                                if (!stnIds.empty() &&
                                    !exportSync.cancelRequested.load(
                                        std::memory_order_acquire)) {
                                    stationPool->fetchHistory(
                                        stnIds, var, startUtc, endUtc,
                                        ".cache/data", histPts, nullptr,
                                        &exportSync.cancelRequested);
                                }
                                const L1OffsetCallback l1Cb =
                                    l1Override
                                        ? l1Override
                                        : makeDynamicalL1Callback(
                                              dynHistSeries, bMode);
                                outStm = fitSpatioTemporalVar(
                                    histPts, var, bMode, exportRefs, startUtc,
                                    &siteVp, &exportSync.cancelRequested,
                                    latDeg, lonDeg, l1Cb, adv);
                            };

                            SpatioTemporalModel solarStm, tempStm, windStm,
                                pressStm, humStm, precipStm;
                            if (incSolar) {
                                prepareVar(WeatherVar::SolarGhi,
                                           BaselineMode::SolarClearSky,
                                           solarStm);
                            }
                            if ((incTemp || incHumidity || incPressure) &&
                                !exportSync.cancelRequested.load(
                                    std::memory_order_acquire)) {
                                prepareVar(WeatherVar::Temperature,
                                           BaselineMode::ChelsaTemp, tempStm);
                            }
                            if ((incPressure || incWind || incPrecip) &&
                                !exportSync.cancelRequested.load(
                                    std::memory_order_acquire)) {
                                prepareVar(WeatherVar::Pressure,
                                           BaselineMode::PressureMslp,
                                           pressStm);
                            }
                            const GeostrophicWindResult geoWind =
                                pressStm.hasSensors()
                                    ? advection::evaluateGeostrophicWindFromKriging(
                                          pressStm, latDeg, lonDeg,
                                          startUtc + (endUtc - startUtc) / 2)
                                    : GeostrophicWindResult{};
                            if (geoWind.valid) {
                                exportRefs.windFromDeg = geoWind.dirFromDeg;
                            }
                            const WindVec2 geoUv =
                                geoWind.valid
                                    ? WindVec2{geoWind.uMs, geoWind.vMs, true}
                                    : WindVec2{};
                            const AdvectionVelocity windAdv =
                                advection::estimateAdvectionFromWindVec(
                                    geoUv, latDeg, lonDeg, 0.7);
                            const AdvectionVelocity precipAdv =
                                advection::estimateAdvectionFromWindVec(
                                    geoUv, latDeg, lonDeg, 1.0);
                            if (incWind && !exportSync.cancelRequested.load(
                                               std::memory_order_acquire)) {
                                L1OffsetCallback windL1 =
                                    makeDynamicalL1Callback(
                                        dynHistSeries,
                                        BaselineMode::WindLogRatio);
                                if (!windL1 && pressStm.hasSensors()) {
                                    windL1 =
                                        advection::makeGeostrophicWindL1Callback(
                                            pressStm, windBaseline,
                                            elevationService, elevM);
                                }
                                prepareVar(WeatherVar::WindSpeed,
                                           BaselineMode::WindLogRatio,
                                           windStm, windL1, windAdv);
                            }
                            if (incHumidity && !exportSync.cancelRequested.load(
                                                   std::memory_order_acquire)) {
                                prepareVar(WeatherVar::Humidity,
                                           BaselineMode::HumidityRh, humStm);
                            }
                            if (incPrecip && !exportSync.cancelRequested.load(
                                                 std::memory_order_acquire)) {
                                prepareVar(WeatherVar::Precip,
                                           BaselineMode::Precipitation,
                                           precipStm, {}, precipAdv);
                            }
                            const auto &solarModel = solarStm.model;
                            const auto &solarVp = solarStm.vp;
                            const auto &solarSamples = solarStm.samples;
                            const auto &tempModel = tempStm.model;
                            const auto &tempVp = tempStm.vp;
                            const auto &tempSamples = tempStm.samples;
                            const auto &windModel = windStm.model;
                            const auto &windVp = windStm.vp;
                            const auto &windSamples = windStm.samples;
                            const auto &pressModel = pressStm.model;
                            const auto &pressVp = pressStm.vp;
                            const auto &pressSamples = pressStm.samples;
                            const auto &humModel = humStm.model;
                            const auto &humVp = humStm.vp;
                            const auto &humSamples = humStm.samples;
                            const auto &precipVp = precipStm.vp;
                            if (exportSync.cancelRequested.load(
                                    std::memory_order_acquire)) {
                                std::lock_guard<std::mutex> lock(
                                    exportSync.mutex);
                                exportSync.status = "Export cancelled";
                                exportSync.finished = true;
                                exportSync.active.store(
                                    false, std::memory_order_release);
                                return;
                            }

                            double exportElevM = elevM;
                            HorizonProfile exportHp{};
                            std::vector<double> horizonDeg36;
                            const DemTerrainFeatures exportSiteFeat =
                                elevationService
                                    ? elevationService->sampleTerrainFeatures(
                                          latDeg, lonDeg, 10)
                                    : DemTerrainFeatures{};
                            const double exportTpiKm = exportSiteFeat.tpiKm;
                            const double exportWindExpRad =
                                directionalExposureRad(exportSiteFeat,
                                                       exportRefs.windFromDeg);
                            const uint8_t exportHasFeat =
                                exportSiteFeat.valid ? 1 : 0;
                            if (elevationService) {
                                exportElevM = elevationService->sampleDetailed(
                                    latDeg, lonDeg, 14);
                            }
                            if (incSolar && elevationService) {
                                exportHp = computeHorizonProfile(
                                    latDeg, lonDeg, *elevationService);
                                horizonDeg36.reserve(HorizonProfile::kNumSectors);
                                constexpr double kR2D =
                                    180.0 / 3.14159265358979323846;
                                for (double rad : exportHp.horizonElevRad) {
                                    horizonDeg36.push_back(rad * kR2D);
                                }
                            }

                            const int64_t totalSteps = std::max<int64_t>(
                                1, (endUtc - startUtc) / stepSec + 1);
                            std::vector<UnifiedExportRow> uRows(
                                static_cast<size_t>(totalSteps));

                            const int64_t solarWinSec = static_cast<int64_t>(
                                std::max(2.5 * solarVp.timeRangeHours * 3600.0,
                                         6.0 * 3600.0));
                            const int64_t tempWinSec = static_cast<int64_t>(
                                std::max(2.5 * tempVp.timeRangeHours * 3600.0,
                                         6.0 * 3600.0));

                            const bool hasSolarSensors =
                                !solarSamples.empty() && solarModel.isBuilt();
                            const bool hasTempSensors =
                                !tempSamples.empty() && tempModel.isBuilt();
                            const bool hasWindSensors =
                                !windSamples.empty() && windModel.isBuilt();
                            const bool hasPressSensors =
                                !pressSamples.empty() && pressModel.isBuilt();
                            const bool hasHumSensors =
                                !humSamples.empty() && humModel.isBuilt();
                            const bool hasPrecipSensors =
                                precipStm.hasSensors();

                            const int64_t nowSec =
                                static_cast<int64_t>(std::time(nullptr));
                            int64_t cloudHistStartUtc = 0;
                            std::vector<CloudSample> cloudHistHourly;
                            if ((incSolar || incClouds) && cloudBaseline &&
                                startUtc <= endUtc) {
                                cloudBaseline->fetchHistoricalSeries(
                                    latDeg, lonDeg, startUtc, endUtc,
                                    cloudHistStartUtc, cloudHistHourly);
                            }
                            auto sampleCloudAt = [&](int64_t t) -> CloudSample {
                                if (!cloudHistHourly.empty()) {
                                    const int64_t maxOff =
                                        static_cast<int64_t>(
                                            cloudHistHourly.size() - 1) *
                                        3600;
                                    if (t >= cloudHistStartUtc &&
                                        t <= cloudHistStartUtc + maxOff) {
                                        const double hF =
                                            static_cast<double>(
                                                t - cloudHistStartUtc) /
                                            3600.0;
                                        const double hC = std::clamp(
                                            hF, 0.0,
                                            static_cast<double>(
                                                cloudHistHourly.size() - 1));
                                        const size_t i0 =
                                            static_cast<size_t>(std::floor(hC));
                                        const size_t i1 = std::min(
                                            cloudHistHourly.size() - 1, i0 + 1);
                                        const double f =
                                            hC - static_cast<double>(i0);
                                        CloudSample cs;
                                        cs.total =
                                            cloudHistHourly[i0].total +
                                            f * (cloudHistHourly[i1].total -
                                                 cloudHistHourly[i0].total);
                                        cs.low =
                                            cloudHistHourly[i0].low +
                                            f * (cloudHistHourly[i1].low -
                                                 cloudHistHourly[i0].low);
                                        cs.mid =
                                            cloudHistHourly[i0].mid +
                                            f * (cloudHistHourly[i1].mid -
                                                 cloudHistHourly[i0].mid);
                                        cs.high =
                                            cloudHistHourly[i0].high +
                                            f * (cloudHistHourly[i1].high -
                                                 cloudHistHourly[i0].high);
                                        cs.valid = true;
                                        return cs;
                                    }
                                }
                                if (cloudBaseline &&
                                    t >= nowSec - 24 * 3600 &&
                                    t <= nowSec + 48 * 3600) {
                                    return cloudBaseline->sample(latDeg, lonDeg,
                                                                 t);
                                }
                                return CloudSample{};
                            };
                            const bool usedCloudBaseline =
                                !cloudHistHourly.empty() ||
                                (cloudBaseline &&
                                 cloudBaseline->hasGlobalData() &&
                                 endUtc >= nowSec - 24 * 3600);

                            const double tempTdCorr =
                                incHumidity
                                    ? HumidityBaseline::estimateTempTdCorrelation(
                                          tempSamples, humSamples)
                                    : 0.75;
                            std::atomic<size_t> nextExportIdx{0};
                            std::atomic<int64_t> exportDoneCount{0};
                            const size_t nExportSteps = uRows.size();
                            const unsigned hwExp =
                                std::thread::hardware_concurrency();
                            const unsigned nExportThreads =
                                std::clamp(hwExp == 0 ? 4u : hwExp, 2u, 8u);
                            auto exportWorker = [&]() {
                                std::vector<KrigingSample> winBuf;
                                winBuf.reserve(256);
                                while (true) {
                                    if (exportSync.cancelRequested.load(
                                            std::memory_order_acquire)) {
                                        return;
                                    }
                                    const size_t chunkStart =
                                        nextExportIdx.fetch_add(
                                            32, std::memory_order_relaxed);
                                    if (chunkStart >= nExportSteps) {
                                        return;
                                    }
                                    const size_t chunkEnd = std::min(
                                        nExportSteps, chunkStart + 32);
                                    for (size_t idx = chunkStart;
                                         idx < chunkEnd; ++idx) {
                                        const int64_t t =
                                            startUtc +
                                            static_cast<int64_t>(idx) * stepSec;
                                UnifiedExportRow ur{};
                                ur.timestampSec = t;

                                const double baseT =
                                    chelsaBaseline
                                        ? chelsaBaseline->sampleAtTimestamp(
                                              latDeg, lonDeg, t, exportElevM)
                                        : ChelsaBaseline::fallbackTempC(
                                              latDeg, exportElevM);

                                if (incSolar) {
                                    const SolarAngles sa =
                                        computeSolarAngles(latDeg, lonDeg, t);
                                    constexpr double kR2D =
                                        180.0 / 3.14159265358979323846;
                                    ur.solarElevDeg = sa.elevRad * kR2D;
                                    ur.solarAzDeg = sa.azRad * kR2D;

                                    if (sa.elevRad > 0.0) {
                                        const CloudSample csCloud =
                                            sampleCloudAt(t);
                                        double baseKt = 1.0;
                                        double baseDiffFloor = 0.0;
                                        if (csCloud.valid) {
                                            const double sinElev = std::sin(
                                                std::max(0.0, sa.elevRad));
                                            const double albedo =
                                                estimateSurfaceAlbedo(
                                                    latDeg, exportElevM,
                                                    ChelsaBaseline::
                                                        dayOfYearFromTimestamp(
                                                            t),
                                                    baseT);
                                            const CloudTransmission ct =
                                                evaluateCloudTransmission(
                                                    csCloud.low, csCloud.mid,
                                                    csCloud.high, sinElev,
                                                    albedo);
                                            baseKt = ct.ktCloud;
                                            baseDiffFloor = ct.diffuseFloor;
                                        }
                                        const ClearnessReconstruction baseRec =
                                            reconstructSolarIrradiance(
                                                latDeg, lonDeg, exportElevM, t,
                                                baseKt, 0.0, exportHp,
                                                exportBaseCfg.solarTerrainTilted,
                                                baseT, baseDiffFloor);
                                        ur.solarPoaBaselineWm2 = baseRec.mean;
                                        ur.ghiBaselineWm2 = baseRec.ghiHoriz;

                                        KrigingResult rawKt{};
                                        bool usingFallbackBaseline = false;
                                        if (!hasSolarSensors) {
                                            rawKt.valid = true;
                                            rawKt.mean = baseKt;
                                            usingFallbackBaseline = true;
                                        } else {
                                            auto itLo = std::lower_bound(
                                                solarSamples.begin(),
                                                solarSamples.end(),
                                                t - solarWinSec,
                                                [](const KrigingSample &s,
                                                   int64_t v) {
                                                    return s.timestampSec < v;
                                                });
                                            auto itHi = std::upper_bound(
                                                itLo, solarSamples.end(),
                                                t + solarWinSec,
                                                [](int64_t v,
                                                   const KrigingSample &s) {
                                                    return v < s.timestampSec;
                                                });
                                            winBuf.assign(itLo, itHi);
                                            if (!winBuf.empty()) {
                                                rawKt =
                                                    solarModel.querySpatioTemporal(
                                                        latDeg, lonDeg,
                                                        exportElevM, t, winBuf);
                                            } else {
                                                rawKt.valid = true;
                                                rawKt.mean = baseKt;
                                                rawKt.stdDev = std::sqrt(
                                                    std::max(solarVp.sill +
                                                                 solarVp.nugget,
                                                             1e-4));
                                                usingFallbackBaseline = true;
                                            }
                                        }
                                        const ClearnessReconstruction rec =
                                            reconstructSolarIrradiance(
                                                latDeg, lonDeg, exportElevM, t,
                                                rawKt.mean, rawKt.stdDev,
                                                exportHp,
                                                exportBaseCfg.solarTerrainTilted,
                                                baseT,
                                                usingFallbackBaseline
                                                    ? baseDiffFloor
                                                    : 0.0);
                                        ur.solarPoaWm2 = rec.mean;
                                        ur.solarPoaStdWm2 =
                                            hasSolarSensors ? rec.stdDev : 0.0;
                                        ur.solarPoaCi95Low =
                                            hasSolarSensors ? rec.ci95Low
                                                            : rec.mean;
                                        ur.solarPoaCi95High =
                                            hasSolarSensors ? rec.ci95High
                                                            : rec.mean;
                                        ur.ghiWm2 = rec.ghiHoriz;
                                        ur.dniWm2 = rec.dni;
                                        ur.dhiWm2 = rec.dhi;
                                        ur.clearnessKt =
                                            (rec.mean > 0.0)
                                                ? std::clamp(rawKt.mean, 0.0,
                                                             1.35)
                                                : 0.0;
                                        ur.ktStd =
                                            (rec.mean > 0.0 && hasSolarSensors)
                                                ? rawKt.stdDev
                                                : 0.0;
                                        ur.beamVis = rec.beamVis;
                                        ur.albedo = rec.albedo;
                                        ur.solarNStations =
                                            hasSolarSensors
                                                ? rawKt.stationsUsed
                                                : 0;
                                        ur.solarNearestKm =
                                            hasSolarSensors ? rawKt.nearestKm
                                                            : -1.0;
                                    } else {
                                        ur.solarNStations = 0;
                                        ur.solarNearestKm = -1.0;
                                    }
                                }

                                auto queryWindow =
                                    [&](const std::vector<KrigingSample> &samps,
                                        const LocalKriging &mdl,
                                        const VariogramParams &vpVar,
                                        int64_t winSec, bool hasSens,
                                        double defaultMean,
                                        const double *qCov = nullptr,
                                        uint8_t nQCov = 0) -> KrigingResult {
                                    KrigingResult res{};
                                    if (!hasSens) {
                                        res.valid = true;
                                        res.mean = defaultMean;
                                        return res;
                                    }
                                    auto itLo = std::lower_bound(
                                        samps.begin(), samps.end(), t - winSec,
                                        [](const KrigingSample &s, int64_t v) {
                                            return s.timestampSec < v;
                                        });
                                    auto itHi = std::upper_bound(
                                        itLo, samps.end(), t + winSec,
                                        [](int64_t v, const KrigingSample &s) {
                                            return v < s.timestampSec;
                                        });
                                    winBuf.assign(itLo, itHi);
                                    if (!winBuf.empty()) {
                                        res = mdl.querySpatioTemporal(
                                            latDeg, lonDeg, exportElevM, t,
                                            winBuf, 48, qCov, nQCov);
                                    } else {
                                        res.valid = true;
                                        res.mean = defaultMean;
                                        res.stdDev = std::sqrt(std::max(
                                            vpVar.sill + vpVar.nugget, 1e-4));
                                    }
                                    return res;
                                };

                                const DynamicalSample dynAtT =
                                    !dynHistSeries.empty()
                                        ? DynamicalBaseline::interpolateSeries(
                                              dynHistSeries, t)
                                        : DynamicalSample{};

                                double curTempC = baseT;
                                double curTempStdC = 0.0;
                                if (incTemp || incHumidity || incPressure) {
                                    const KrigingResult rawT = queryWindow(
                                        tempSamples, tempModel, tempVp,
                                        tempWinSec, hasTempSensors, 0.0,
                                        exportHasFeat ? &exportTpiKm : nullptr,
                                        exportHasFeat);
                                    double l1TempAnom = 0.0;
                                    const double l1TempShift =
                                        (tempStm.l1Rho > 0.0 &&
                                         DynamicalBaseline::
                                             extractSynopticAnomaly(
                                                 dynAtT, dynMeans,
                                                 DynamicalVar::Temperature,
                                                 l1TempAnom))
                                            ? tempStm.l1Rho * l1TempAnom
                                            : 0.0;
                                    curTempC = rawT.mean + baseT + l1TempShift;
                                    curTempStdC =
                                        hasTempSensors ? rawT.stdDev : 0.0;
                                    if (incTemp) {
                                        ur.tempBaselineC = baseT + l1TempShift;
                                        ur.tempC = curTempC;
                                        ur.tempStdC = curTempStdC;
                                        ur.tempCi95Low =
                                            ur.tempC - 1.96 * ur.tempStdC;
                                        ur.tempCi95High =
                                            ur.tempC + 1.96 * ur.tempStdC;
                                        ur.tempNStations = hasTempSensors
                                                               ? rawT.stationsUsed
                                                               : 0;
                                        ur.tempNearestKm = hasTempSensors
                                                               ? rawT.nearestKm
                                                               : -1.0;
                                    }
                                }

                                if (incWind) {
                                    const double base10m =
                                        windBaseline
                                            ? windBaseline->sample10mAtTimestamp(
                                                  latDeg, lonDeg, t, exportElevM)
                                            : WindBaseline::fallbackWind10m(
                                                  exportElevM);
                                    const KrigingResult rawW = queryWindow(
                                        windSamples, windModel, windVp,
                                        static_cast<int64_t>(std::max(
                                            2.5 * windVp.timeRangeHours * 3600.0,
                                            6.0 * 3600.0)),
                                        hasWindSensors, 0.0,
                                        exportHasFeat ? &exportWindExpRad
                                                      : nullptr,
                                        exportHasFeat);
                                    double l1WindAnom = 0.0;
                                    const double l1WindShift =
                                        (windStm.l1Rho > 0.0 &&
                                         DynamicalBaseline::
                                             extractSynopticAnomaly(
                                                 dynAtT, dynMeans,
                                                 DynamicalVar::WindLogSpeed,
                                                 l1WindAnom))
                                            ? windStm.l1Rho * l1WindAnom
                                            : 0.0;
                                    const WindReconstruction wRec =
                                        WindBaseline::fromLogRatio(
                                            rawW.mean + l1WindShift,
                                            rawW.stdDev, base10m, base10m,
                                            false);
                                    ur.windBaselineMs = base10m;
                                    ur.windMs = wRec.mean;
                                    ur.windStdMs =
                                        hasWindSensors ? wRec.stdDev : 0.0;
                                    ur.windCi95Low =
                                        hasWindSensors ? wRec.ci95Low : wRec.mean;
                                    ur.windCi95High = hasWindSensors
                                                          ? wRec.ci95High
                                                          : wRec.mean;
                                    ur.windNStations =
                                        hasWindSensors ? rawW.stationsUsed : 0;
                                    ur.windNearestKm =
                                        hasWindSensors ? rawW.nearestKm : -1.0;
                                }

                                if (incPressure) {
                                    const KrigingResult rawP = queryWindow(
                                        pressSamples, pressModel, pressVp,
                                        static_cast<int64_t>(std::max(
                                            2.5 * pressVp.timeRangeHours *
                                                3600.0,
                                            12.0 * 3600.0)),
                                        hasPressSensors, 0.0);
                                    double l1PressAnom = 0.0;
                                    const double l1PressShift =
                                        (pressStm.l1Rho > 0.0 &&
                                         DynamicalBaseline::
                                             extractSynopticAnomaly(
                                                 dynAtT, dynMeans,
                                                 DynamicalVar::PressureMslp,
                                                 l1PressAnom))
                                            ? pressStm.l1Rho * l1PressAnom
                                            : 0.0;
                                    const PressureReconstruction pRec =
                                        PressureBaseline::reconstruct(
                                            rawP.mean + l1PressShift,
                                            rawP.stdDev, latDeg, lonDeg,
                                            exportElevM, t, curTempC, 50.0);
                                    ur.pressureBaselineHpa =
                                        PressureBaseline::baselineMslpHpa(
                                            latDeg, lonDeg, t);
                                    ur.pressureMslpHpa = pRec.mslpHpa;
                                    ur.pressureStationHpa = pRec.stationHpa;
                                    ur.pressureStdHpa =
                                        hasPressSensors ? pRec.mslpStdHpa : 0.0;
                                    ur.pressureCi95Low = hasPressSensors
                                                             ? pRec.mslpCi95Low
                                                             : pRec.mslpHpa;
                                    ur.pressureCi95High = hasPressSensors
                                                              ? pRec.mslpCi95High
                                                              : pRec.mslpHpa;
                                    ur.pressureNStations =
                                        hasPressSensors ? rawP.stationsUsed : 0;
                                    ur.pressureNearestKm =
                                        hasPressSensors ? rawP.nearestKm : -1.0;
                                }

                                if (incHumidity) {
                                    const double baseRh =
                                        humidityBaseline
                                            ? humidityBaseline->sampleRhPct(
                                                  latDeg, lonDeg,
                                                  ChelsaBaseline::
                                                      dayOfYearFromTimestamp(t))
                                            : HumidityBaseline::fallbackRhPct(
                                                  latDeg);
                                    const double baseTd =
                                        humidityBaseline
                                            ? humidityBaseline
                                                  ->sampleDewPointCAtTimestamp(
                                                      latDeg, lonDeg, t,
                                                      exportElevM)
                                            : HumidityBaseline::fallbackDewPointC(
                                                  latDeg, exportElevM);
                                    const KrigingResult rawH = queryWindow(
                                        humSamples, humModel, humVp,
                                        static_cast<int64_t>(std::max(
                                            2.5 * humVp.timeRangeHours * 3600.0,
                                            8.0 * 3600.0)),
                                        hasHumSensors, 0.0,
                                        exportHasFeat ? &exportTpiKm : nullptr,
                                        exportHasFeat);
                                    double l1TdAnom = 0.0;
                                    const double l1TdShift =
                                        (humStm.l1Rho > 0.0 &&
                                         DynamicalBaseline::
                                             extractSynopticAnomaly(
                                                 dynAtT, dynMeans,
                                                 DynamicalVar::DewPoint,
                                                 l1TdAnom))
                                            ? humStm.l1Rho * l1TdAnom
                                            : 0.0;
                                    const HumidityReconstruction hRec =
                                        HumidityBaseline::reconstructCorrelated(
                                            curTempC, curTempStdC,
                                            baseTd + l1TdShift + rawH.mean,
                                            rawH.stdDev,
                                            tempTdCorr);
                                    ur.humidityBaselineRh = baseRh;
                                    ur.rhPct = hRec.rhPct;
                                    ur.rhStdPct =
                                        hasHumSensors ? hRec.rhStdPct : 0.0;
                                    ur.rhCi95Low = hasHumSensors
                                                       ? hRec.ci95RhLow
                                                       : hRec.rhPct;
                                    ur.rhCi95High = hasHumSensors
                                                        ? hRec.ci95RhHigh
                                                        : hRec.rhPct;
                                    ur.dewPointC = hRec.dewPointC;
                                    ur.vpdHpa = hRec.vpdHpa;
                                    ur.humidityNStations =
                                        hasHumSensors ? rawH.stationsUsed : 0;
                                    ur.humidityNearestKm =
                                        hasHumSensors ? rawH.nearestKm : -1.0;
                                }

                                if (incPrecip) {
                                    int precipNStn = 0;
                                    double precipNearKm = -1.0;
                                    const PrecipReconstruction rRec =
                                        precipStm.queryPrecipAt(
                                            latDeg, lonDeg, exportElevM, t,
                                            precipBaseline.get(), winBuf,
                                            &precipNStn, &precipNearKm);
                                    ur.precipBaselineMmH =
                                        rRec.basePop * rRec.baseRateMmH;
                                    ur.precipMmH = rRec.expectedMmH;
                                    ur.precipStdMmH =
                                        hasPrecipSensors ? rRec.stdDevMmH : 0.0;
                                    ur.precipCi95Low = hasPrecipSensors
                                                           ? rRec.ci95LowMmH
                                                           : rRec.expectedMmH;
                                    ur.precipCi95High = hasPrecipSensors
                                                            ? rRec.ci95HighMmH
                                                            : rRec.expectedMmH;
                                    ur.precipPop = rRec.pop;
                                    ur.precipNStations =
                                        hasPrecipSensors ? precipNStn : 0;
                                    ur.precipNearestKm =
                                        hasPrecipSensors ? precipNearKm : -1.0;
                                }

                                if (incClouds) {
                                    const CloudSample cs = sampleCloudAt(t);
                                    if (cs.valid) {
                                        ur.cloudTotalPct = cs.total * 100.0;
                                        ur.cloudLowPct = cs.low * 100.0;
                                        ur.cloudMidPct = cs.mid * 100.0;
                                        ur.cloudHighPct = cs.high * 100.0;
                                    }
                                }

                                uRows[idx] = std::move(ur);
                                    }
                                    const int64_t done =
                                        exportDoneCount.fetch_add(
                                            static_cast<int64_t>(
                                                chunkEnd - chunkStart),
                                            std::memory_order_relaxed) +
                                        static_cast<int64_t>(
                                            chunkEnd - chunkStart);
                                    exportSync.progress.store(
                                        0.50f +
                                            0.48f *
                                                (static_cast<float>(done) /
                                                 static_cast<float>(
                                                     totalSteps)),
                                        std::memory_order_release);
                                }
                            };
                            std::vector<std::thread> exportPool;
                            exportPool.reserve(nExportThreads);
                            for (unsigned ti = 0; ti < nExportThreads; ++ti) {
                                exportPool.emplace_back(exportWorker);
                            }
                            for (auto &th : exportPool) {
                                th.join();
                            }

                            if (exportSync.cancelRequested.load(
                                    std::memory_order_acquire)) {
                                std::lock_guard<std::mutex> lock(
                                    exportSync.mutex);
                                exportSync.status = "Export cancelled";
                                exportSync.finished = true;
                                exportSync.active.store(
                                    false, std::memory_order_release);
                                return;
                            }

                            char baseStem[256];
                            std::snprintf(baseStem, sizeof(baseStem),
                                          "site_%.3f_%.3f_%s_%s", latDeg,
                                          lonDeg, startStr.c_str(),
                                          endStr.c_str());
                            const std::filesystem::path csvOutPath =
                                std::filesystem::path(exportDirStr) /
                                (std::string(baseStem) + ".csv");
                            const std::filesystem::path xlsxOutPath =
                                std::filesystem::path(exportDirStr) /
                                (std::string(baseStem) + ".xlsx");
                            const std::filesystem::path pdfOutPath =
                                std::filesystem::path(exportDirStr) /
                                (std::string(baseStem) + "_report.pdf");

                            UnifiedExportExtra extra{};
                            extra.includeWind = incWind;
                            extra.includePressure = incPressure;
                            extra.includeHumidity = incHumidity;
                            extra.includePrecip = incPrecip;
                            extra.includeClouds = incClouds;
                            extra.timezone = tzStr;
                            extra.stepSec = static_cast<int>(stepSec);
                            extra.startDate = startStr;
                            extra.endDate = endStr;
                            {
                                const std::time_t nowT = std::time(nullptr);
                                std::tm tmG{};
                                gmtime_r(&nowT, &tmG);
                                char tbuf[32];
                                std::snprintf(tbuf, sizeof(tbuf),
                                              "%04d-%02d-%02dT%02d:%02d:%02dZ",
                                              tmG.tm_year + 1900,
                                              tmG.tm_mon + 1, tmG.tm_mday,
                                              tmG.tm_hour, tmG.tm_min,
                                              tmG.tm_sec);
                                extra.generatedUtc = tbuf;
                            }
                            if (hasWindSensors) {
                                extra.windKernel = kernelName(windVp.kernel);
                                extra.windRangeKm = windVp.rangeKm;
                                extra.windTimeRangeHours =
                                    windVp.timeRangeHours;
                                extra.windNugget = windVp.nugget;
                                extra.windSill = windVp.sill;
                            }
                            if (hasPressSensors) {
                                extra.pressureKernel =
                                    kernelName(pressVp.kernel);
                                extra.pressureRangeKm = pressVp.rangeKm;
                                extra.pressureTimeRangeHours =
                                    pressVp.timeRangeHours;
                                extra.pressureNugget = pressVp.nugget;
                                extra.pressureSill = pressVp.sill;
                            }
                            if (hasHumSensors) {
                                extra.humidityKernel = kernelName(humVp.kernel);
                                extra.humidityRangeKm = humVp.rangeKm;
                                extra.humidityTimeRangeHours =
                                    humVp.timeRangeHours;
                                extra.humidityNugget = humVp.nugget;
                                extra.humiditySill = humVp.sill;
                            }
                            if (hasPrecipSensors) {
                                extra.precipKernel =
                                    kernelName(precipVp.kernel);
                                extra.precipRangeKm = precipVp.rangeKm;
                                extra.precipTimeRangeHours =
                                    precipVp.timeRangeHours;
                                extra.precipNugget = precipVp.nugget;
                                extra.precipSill = precipVp.sill;
                            }

                            extra.solarLoocv = solarStm.loocv;
                            extra.tempLoocv = tempStm.loocv;
                            extra.windLoocv = windStm.loocv;
                            extra.pressureLoocv = pressStm.loocv;
                            extra.humidityLoocv = humStm.loocv;
                            extra.precipLoocv = precipStm.loocv;
                            extra.precipOccLoocv = precipStm.precipOccLoocv;

                            std::vector<StationProvenanceRecord> allStations;
                            std::vector<QcRejectionRecord> allRejections;
                            auto appendAudit =
                                [&](const SpatioTemporalModel &stm) {
                                    allStations.insert(allStations.end(),
                                                       stm.stationAudit.begin(),
                                                       stm.stationAudit.end());
                                    allRejections.insert(
                                        allRejections.end(),
                                        stm.qcRejections.begin(),
                                        stm.qcRejections.end());
                                };
                            if (incSolar) appendAudit(solarStm);
                            if (incTemp || incHumidity || incPressure) {
                                appendAudit(tempStm);
                            }
                            if (incWind) appendAudit(windStm);
                            if (incPressure) appendAudit(pressStm);
                            if (incHumidity) appendAudit(humStm);
                            if (incPrecip) appendAudit(precipStm);

                            extra.auditStationsTotal = allStations.size();
                            extra.auditQcRejectedTotal = allRejections.size();

                            const std::filesystem::path auditOutPath =
                                std::filesystem::path(exportDirStr) /
                                (std::string(baseStem) + "_audit.csv");

                            const bool wrote = exportUnifiedSiteCsv(
                                csvOutPath.string(), latDeg, lonDeg,
                                exportElevM, exportHp.svf, horizonDeg36,
                                incSolar, incTemp,
                                hasSolarSensors || hasTempSensors ||
                                    hasWindSensors || hasPressSensors ||
                                    hasHumSensors || hasPrecipSensors,
                                hasSolarSensors ? kernelName(solarVp.kernel)
                                                : "baseline_only",
                                hasSolarSensors ? solarVp.rangeKm : 0.0,
                                hasSolarSensors ? solarVp.timeRangeHours : 0.0,
                                hasSolarSensors ? solarVp.nugget : 0.0,
                                hasSolarSensors ? solarVp.sill : 0.0,
                                hasTempSensors ? kernelName(tempVp.kernel)
                                               : "baseline_only",
                                hasTempSensors ? tempVp.rangeKm : 0.0,
                                hasTempSensors ? tempVp.timeRangeHours : 0.0,
                                hasTempSensors ? tempVp.nugget : 0.0,
                                hasTempSensors ? tempVp.sill : 0.0, uRows,
                                usedCloudBaseline ? "cloud_nwp" : "clear_sky",
                                &extra);

                            if (wrote) {
                                earth::export_site::exportSiteAuditCsv(
                                    auditOutPath, allStations, allRejections);
                            }

                            bool pyOk = true;
                            std::string pyErr;
                            if (wrote && (wantXlsx || wantPdf)) {
                                {
                                    std::lock_guard<std::mutex> lock(
                                        exportSync.mutex);
                                    exportSync.status =
                                        "Generating Excel / PDF report...";
                                }
                                exportSync.progress.store(
                                    0.92f, std::memory_order_release);
                                const std::string pyBin =
                                    std::filesystem::exists(
                                        ".venv/bin/python3")
                                        ? ".venv/bin/python3"
                                        : "python3";
                                std::vector<std::string> pyArgs{
                                    pyBin,
                                    resolveResourcePath(
                                        "scripts/build_export_report.py"),
                                    csvOutPath.string(), "--tz", tzStr};
                                if (wantXlsx) {
                                    pyArgs.push_back("--xlsx");
                                    pyArgs.push_back(xlsxOutPath.string());
                                }
                                if (wantPdf) {
                                    pyArgs.push_back("--pdf");
                                    pyArgs.push_back(pdfOutPath.string());
                                }
                                const auto pyRes = earth::runProcess(
                                    pyArgs, &exportSync.cancelRequested, 300);
                                if (!pyRes.launched || pyRes.exitCode != 0) {
                                    pyOk = false;
                                    pyErr = pyRes.output;
                                }
                                if (!wantCsv) {
                                    std::error_code rmEc;
                                    std::filesystem::remove(csvOutPath, rmEc);
                                }
                            }

                            std::lock_guard<std::mutex> lock(exportSync.mutex);
                            if (wrote && pyOk) {
                                exportSync.progress.store(
                                    1.0f, std::memory_order_release);
                                std::string primaryOut =
                                    wantPdf
                                        ? pdfOutPath.string()
                                        : (wantXlsx ? xlsxOutPath.string()
                                                    : csvOutPath.string());
                                exportSync.lastOutputPath = primaryOut;
                                exportSync.status =
                                    "Exported " + std::to_string(uRows.size()) +
                                    " rows -> " + primaryOut;
                                exportSync.previewValues.clear();
                                exportSync.previewValues.reserve(uRows.size());
                                for (const auto &r : uRows) {
                                    exportSync.previewValues.push_back(
                                        static_cast<float>(
                                            incSolar ? r.solarPoaWm2
                                                     : (incTemp ? r.tempC
                                                                : r.windMs)));
                                }
                                exportSync.previewLabel =
                                    incSolar ? "Solar POA (W/m2)"
                                             : (incTemp ? "Temp (C)"
                                                        : "Wind (m/s)");
                            } else if (!wrote) {
                                exportSync.status =
                                    "Failed to write " + csvOutPath.string();
                            } else {
                                exportSync.lastOutputPath =
                                    wantCsv ? csvOutPath.string() : "";
                                exportSync.status =
                                    "CSV written, but report failed: " +
                                    pyErr.substr(0, 180);
                            }
                            exportSync.finished = true;
                            exportSync.active.store(false,
                                                    std::memory_order_release);
                            return;
                        }
                        const bool useSensors = exportBaseCfg.useSensorData;
                        std::vector<KrigingSample> spaceTimeSamples;
                        LocalKriging exportModel;
                        VariogramParams vp{};

                        if (useSensors) {
                            // Pick 24 nearest stations from raw points (works even at night for Solar!)
                            std::vector<std::string> stationIds;
                            const glm::dvec3 queryUnit =
                                kriging_math::latLonToUnitSphere(latDeg, lonDeg);
                            if (rawPts && !rawPts->empty()) {
                                std::vector<std::pair<double, size_t>> dists;
                                dists.reserve(rawPts->size());
                                for (size_t i = 0; i < rawPts->size(); ++i) {
                                    const auto &p = (*rawPts)[i];
                                    if (p.stationId.empty()) continue;
                                    const double d = kriging_math::chordalDistance(
                                        queryUnit,
                                        kriging_math::latLonToUnitSphere(p.latDeg,
                                                                         p.lonDeg));
                                    dists.emplace_back(d, i);
                                }
                                const size_t k = std::min<size_t>(24, dists.size());
                                std::partial_sort(
                                    dists.begin(),
                                    dists.begin() + static_cast<ptrdiff_t>(k),
                                    dists.end());
                                stationIds.reserve(k);
                                for (size_t i = 0; i < k; ++i) {
                                    stationIds.push_back(
                                        (*rawPts)[dists[i].second].stationId);
                                }
                            } else if (model && model->isBuilt()) {
                                const auto nearestIdx =
                                    model->nearestIndices(latDeg, lonDeg, 24);
                                stationIds.reserve(nearestIdx.size());
                                for (size_t idx : nearestIdx) {
                                    const auto &sid =
                                        model->samples()[idx].stationId;
                                    if (!sid.empty()) {
                                        stationIds.push_back(sid);
                                    }
                                }
                            }

                            std::vector<DataPoint> historyPts;
                            if (exportDataset && exportDataset->supportsHistory() &&
                                !stationIds.empty() &&
                                !exportSync.cancelRequested.load(
                                    std::memory_order_acquire)) {
                                auto progressCb = [&](float p) {
                                    exportSync.progress.store(
                                        0.05f + 0.40f * std::clamp(p, 0.0f, 1.0f),
                                        std::memory_order_release);
                                };
                                if (auto mv = std::dynamic_pointer_cast<
                                        MultiVarDataset>(exportDataset)) {
                                    stationPool->fetchHistory(
                                        stationIds, mv->variable(), startUtc,
                                        endUtc, ".cache/data", historyPts,
                                        progressCb,
                                        &exportSync.cancelRequested);
                                } else {
                                    exportDataset->fetchStationHistory(
                                        stationIds, startUtc, endUtc,
                                        ".cache/data", historyPts, progressCb);
                                }
                            }

                            if (exportSync.cancelRequested.load(
                                    std::memory_order_acquire)) {
                                std::lock_guard<std::mutex> lock(
                                    exportSync.mutex);
                                exportSync.status = "Export cancelled";
                                exportSync.finished = true;
                                exportSync.active.store(
                                    false, std::memory_order_release);
                                return;
                            }

                            if (!historyPts.empty()) {
                                BaselineRefs stExportRefs{
                                    chelsaBaseline,   windBaseline,
                                    cloudBaseline,    pressureBaseline,
                                    humidityBaseline, precipBaseline,
                                    elevationService,
                                    exportBaseCfg.solarUseCloudBaseline};
                                spaceTimeSamples = buildDetrendedSamples(
                                    historyPts, exportBaseCfg.mode,
                                    stExportRefs, startUtc, false);
                                applySpatialMadQc(spaceTimeSamples,
                                                  exportBaseCfg.mode);
                            }

                            // Sort historical samples by timestamp for O(log N) temporal windowing
                            std::sort(spaceTimeSamples.begin(),
                                      spaceTimeSamples.end(),
                                      [](const KrigingSample &a,
                                         const KrigingSample &b) {
                                          return a.timestampSec < b.timestampSec;
                                      });

                            // Build or copy export LocalKriging and optimize 4D spatio-temporal
                            // variogram (rangeKm, timeRangeHours, sill, nugget) via LOOCV
                            if (model && model->isBuilt()) {
                                exportModel = *model;
                                vp = exportModel.variogramParams();
                            } else {
                                ElevationPrior ep =
                                    elevationPriorForMode(exportBaseCfg.mode, cfg);
                                if (!spaceTimeSamples.empty()) {
                                    std::vector<KrigingSample> seed;
                                    const size_t stride = std::max<size_t>(
                                        1, spaceTimeSamples.size() / 512);
                                    for (size_t i = 0; i < spaceTimeSamples.size();
                                         i += stride) {
                                        seed.push_back(spaceTimeSamples[i]);
                                    }
                                    exportModel.build(seed, vp, ep);
                                } else {
                                    vp.sill = 0.08;
                                    vp.nugget = 0.015;
                                    vp.rangeKm = 120.0;
                                    vp.timeRangeHours = 4.0;
                                    exportModel.setVariogramParams(vp);
                                    exportModel.setElevationPrior(ep);
                                }
                            }

                            if (spaceTimeSamples.size() >= 16 &&
                                !exportSync.cancelRequested.load(
                                    std::memory_order_acquire)) {
                                {
                                    std::lock_guard<std::mutex> lock(
                                        exportSync.mutex);
                                    exportSync.status =
                                        "Optimizing spatio-temporal variogram "
                                        "(LOOCV)...";
                                }
                                const LocalKriging::HyperparamPriors stPriors =
                                    (exportBaseCfg.mode ==
                                     BaselineMode::SolarClearSky)
                                        ? LocalKriging::HyperparamPriors::
                                              forSolarKt()
                                    : (exportBaseCfg.mode ==
                                       BaselineMode::WindLogRatio)
                                        ? LocalKriging::HyperparamPriors::forWind()
                                        : LocalKriging::HyperparamPriors::
                                              forTemperature();
                                vp = exportModel.fitSpatioTemporalLOOCV(
                                    spaceTimeSamples, stPriors);
                            }

                            // Ensure Solar K_t variogram has a safe sill floor
                            if (exportBaseCfg.mode == BaselineMode::SolarClearSky) {
                                vp.sill = std::max(vp.sill, 1e-4);
                                exportModel.setVariogramParams(vp);
                            }
                        }

                        if (exportSync.cancelRequested.load(
                                std::memory_order_acquire)) {
                            std::lock_guard<std::mutex> lock(exportSync.mutex);
                            exportSync.status = "Export cancelled";
                            exportSync.finished = true;
                            exportSync.active.store(false,
                                                    std::memory_order_release);
                            return;
                        }

                        HorizonProfile exportHp{};
                        bool hasExportHp = false;
                        double exportElevM = elevM;
                        if (exportBaseCfg.mode == BaselineMode::SolarClearSky) {
                            {
                                std::lock_guard<std::mutex> lock(
                                    exportSync.mutex);
                                exportSync.status =
                                    "Computing 360-deg DEM horizon...";
                            }
                            if (elevationService) {
                                exportElevM = elevationService->sampleDetailed(
                                    latDeg, lonDeg, 14);
                                exportHp = computeHorizonProfile(
                                    latDeg, lonDeg, *elevationService);
                                hasExportHp = true;
                            }
                        }

                        {
                            std::lock_guard<std::mutex> lock(exportSync.mutex);
                            exportSync.status =
                                useSensors
                                    ? "Evaluating spatio-temporal kriging..."
                                    : "Evaluating baseline model...";
                        }

                        const int64_t totalSteps = std::max<int64_t>(
                            1, (endUtc - startUtc) / stepSec + 1);
                        std::vector<ExportRow> rows;
                        rows.reserve(static_cast<size_t>(totalSteps));

                        // Strict temporal window around each timestamp t (never include samples from months away)
                        const int64_t windowSec = static_cast<int64_t>(
                            std::max(2.5 * vp.timeRangeHours * 3600.0,
                                     6.0 * 3600.0));
                        const double priorStd =
                            std::sqrt(std::max(vp.sill + vp.nugget, 1e-4));

                        std::vector<KrigingSample> windowSamples;
                        windowSamples.reserve(256);

                        int64_t stepCount = 0;
                        for (int64_t t = startUtc; t <= endUtc; t += stepSec) {
                            const int64_t tLo = t - windowSec;
                            const int64_t tHi = t + windowSec;
                            auto itLo = std::lower_bound(
                                spaceTimeSamples.begin(),
                                spaceTimeSamples.end(), tLo,
                                [](const KrigingSample &s, int64_t val) {
                                    return s.timestampSec < val;
                                });
                            auto itHi = std::upper_bound(
                                itLo, spaceTimeSamples.end(), tHi,
                                [](int64_t val, const KrigingSample &s) {
                                    return val < s.timestampSec;
                                });

                            windowSamples.assign(itLo, itHi);

                            KrigingResult rec{};
                            double gapMin = 0.0;
                            double rawKt = 0.0;

                            if (!useSensors) {
                                KrigingResult baseRaw{};
                                baseRaw.valid = true;
                                baseRaw.mean =
                                    (exportBaseCfg.mode ==
                                     BaselineMode::SolarClearSky)
                                        ? 1.0
                                        : 0.0;
                                rawKt = baseRaw.mean;
                                baseRaw.stdDev = 0.0;
                                baseRaw.ci95Low = baseRaw.mean;
                                baseRaw.ci95High = baseRaw.mean;
                                baseRaw.stationsUsed = 0;
                                baseRaw.nearestKm = -1.0;
                                rec = reconstructKrigingResult(
                                    exportBaseCfg, baseRaw, latDeg, lonDeg,
                                    exportElevM, t,
                                    hasExportHp ? &exportHp : nullptr);
                                rec.stdDev = 0.0;
                                rec.ci95Low = rec.mean;
                                rec.ci95High = rec.mean;
                                rec.stationsUsed = 0;
                                rec.nearestKm = -1.0;
                                gapMin = 0.0;
                            } else if (!windowSamples.empty()) {
                                const KrigingResult rawRes =
                                    exportModel.querySpatioTemporal(
                                        latDeg, lonDeg, exportElevM, t,
                                        windowSamples);
                                rawKt = std::clamp(rawRes.mean, 0.0, 1.35);
                                rec = reconstructKrigingResult(
                                    exportBaseCfg, rawRes, latDeg, lonDeg,
                                    exportElevM, t,
                                    hasExportHp ? &exportHp : nullptr);

                                double minGapSec = 1e12;
                                for (const auto &s : windowSamples) {
                                    const double dtAbs = std::abs(
                                        static_cast<double>(s.timestampSec - t));
                                    if (dtAbs < minGapSec) {
                                        minGapSec = dtAbs;
                                    }
                                }
                                gapMin = minGapSec / 60.0;
                            } else {
                                // Honest prior fallback when 0 stations exist within temporal window
                                KrigingResult priorRaw{};
                                priorRaw.valid = true;
                                priorRaw.mean =
                                    (exportBaseCfg.mode ==
                                     BaselineMode::SolarClearSky)
                                        ? 0.65
                                        : 0.0;
                                rawKt = priorRaw.mean;
                                priorRaw.stdDev = priorStd;
                                priorRaw.ci95Low =
                                    priorRaw.mean - 1.96 * priorStd;
                                priorRaw.ci95High =
                                    priorRaw.mean + 1.96 * priorStd;
                                priorRaw.stationsUsed = 0;
                                priorRaw.nearestKm = -1.0;
                                rec = reconstructKrigingResult(
                                    exportBaseCfg, priorRaw, latDeg, lonDeg,
                                    exportElevM, t,
                                    hasExportHp ? &exportHp : nullptr);
                                rec.stationsUsed = 0;
                                gapMin = static_cast<double>(windowSec) / 60.0;
                            }

                            if (exportSync.cancelRequested.load(
                                    std::memory_order_acquire)) {
                                break;
                            }
                            ExportRow row{};
                            row.timestampSec = t;
                            row.estimate = rec.mean;
                            row.stdDev = rec.stdDev;
                            row.ci95Low = rec.ci95Low;
                            row.ci95High = rec.ci95High;
                            row.localLapsePerKm = rec.localLapsePerKm;
                            row.nStations = rec.stationsUsed;
                            row.nearestKm = rec.nearestKm;
                            row.maxTimeGapMin = gapMin;
                            if (exportBaseCfg.mode ==
                                BaselineMode::SolarClearSky) {
                                const SolarAngles sa =
                                    computeSolarAngles(latDeg, lonDeg, t);
                                row.clearnessIndex =
                                    (rec.mean > 0.0) ? rawKt : 0.0;
                                constexpr double kRadToDeg = 180.0 / 3.14159265358979323846;
                                row.solarElevDeg = sa.elevRad * kRadToDeg;
                                row.solarAzDeg = sa.azRad * kRadToDeg;
                                row.hasSolarMeta = true;
                            }
                            rows.push_back(row);

                            ++stepCount;
                            if ((stepCount & 15) == 0 ||
                                stepCount == totalSteps) {
                                const float frac =
                                    static_cast<float>(stepCount) /
                                    static_cast<float>(totalSteps);
                                exportSync.progress.store(
                                    0.50f + 0.48f * frac,
                                    std::memory_order_release);
                            }
                        }

                        char fname[256];
                        std::snprintf(fname, sizeof(fname),
                                      "%s_%.3f_%.3f_%s_%s.csv",
                                      cfg.id.empty() ? "series" : cfg.id.c_str(),
                                      latDeg, lonDeg, startStr.c_str(),
                                      endStr.c_str());
                        const std::filesystem::path outPath =
                            std::filesystem::path(exportDirStr) / fname;

                        const bool cancelled = exportSync.cancelRequested.load(
                            std::memory_order_acquire);
                        bool wrote = false;
                        if (!cancelled) {
                            wrote = exportTimeSeriesCsv(
                                outPath.string(), cfg, latDeg, lonDeg,
                                exportElevM,
                                useSensors ? kernelName(vp.kernel)
                                           : "baseline_only",
                                useSensors ? vp.rangeKm : 0.0,
                                useSensors ? vp.timeRangeHours : 0.0,
                                useSensors ? vp.nugget : 0.0,
                                useSensors ? vp.sill : 0.0, rows);
                        }

                        std::lock_guard<std::mutex> lock(exportSync.mutex);
                        exportSync.previewValues.clear();
                        if (!cancelled && wrote) {
                            exportSync.previewValues.reserve(rows.size());
                            for (const auto &r : rows) {
                                exportSync.previewValues.push_back(
                                    static_cast<float>(r.estimate));
                            }
                            exportSync.previewLabel =
                                cfg.name + " (" + cfg.unit + ")";
                            exportSync.progress.store(
                                1.0f, std::memory_order_release);
                            exportSync.status =
                                "Exported " + std::to_string(rows.size()) +
                                " rows -> " + outPath.string();
                        } else if (cancelled) {
                            exportSync.status = "Export cancelled.";
                        } else {
                            exportSync.status =
                                "Failed to write " + outPath.string();
                        }
                        exportSync.finished = true;
                        exportSync.active.store(false,
                                                std::memory_order_release);
                    });
            }
        }

        SDL_GPUCommandBuffer *cmd = SDL_AcquireGPUCommandBuffer(device);
        if (!cmd) {
            std::cerr << "SDL_AcquireGPUCommandBuffer failed: " << SDL_GetError()
                      << '\n';
            break;
        }

        SDL_GPUTexture *swapchainTex = nullptr;
        uint32_t swapW = 0;
        uint32_t swapH = 0;
        if (!SDL_WaitAndAcquireGPUSwapchainTexture(cmd, window, &swapchainTex,
                                                   &swapW, &swapH)) {
            std::cerr << "SDL_WaitAndAcquireGPUSwapchainTexture failed: "
                      << SDL_GetError() << '\n';
            SDL_CancelGPUCommandBuffer(cmd);
            break;
        }

        if (swapchainTex && swapW > 0 && swapH > 0) {
            int winW = 0;
            int winH = 0;
            SDL_GetWindowSize(window, &winW, &winH);
            const double logicalW = std::max(winW, 1);
            const double logicalH = std::max(winH, 1);
            const double aspect =
                static_cast<double>(swapW) / static_cast<double>(swapH);

            // 0. Update local Kriging viewport refinement & upload pending textures
            if (controls.showDataOverlay &&
                ((currentModel && currentModel->isBuilt()) ||
                 currentBaselineMode == BaselineMode::SolarClearSky ||
                 currentBaselineMode == BaselineMode::CloudCover)) {
                dataOverlay.updateLocalRefinement(dt, camera, aspect,
                                                  currentModel,
                                                  elevationService,
                                                  currentModelVer,
                                                  currentBaseCfg);
                if (camera.altitudeMeters() < 1'500'000.0 &&
                    (currentBaselineMode == BaselineMode::CloudCover ||
                     (currentBaselineMode == BaselineMode::SolarClearSky &&
                      controls.solarUseCloudBaseline))) {
                    const double halfLat = std::clamp(
                        camera.visibleVerticalDegrees() * 0.65, 0.25, 15.0);
                    const double cosLat = std::max(
                        std::cos(camera.latDeg() * 3.141592653589793 / 180.0),
                        0.18);
                    const double halfLon = std::clamp(
                        (halfLat * std::max(aspect, 1.0)) / cosLat, 0.25, 25.0);
                    cloudBaseline->refreshViewportAsync(
                        camera.latDeg() - halfLat, camera.latDeg() + halfLat,
                        camera.lonDeg() - halfLon, camera.lonDeg() + halfLon);
                } else if (camera.altitudeMeters() > 1'800'000.0) {
                    cloudBaseline->clearLocalPatch();
                }
            }
            dataOverlay.uploadPending(cmd);
            {
                std::vector<float> uploadUV;
                {
                    std::lock_guard<std::mutex> lock(windFieldMutex);
                    if (windFieldDirty &&
                        pendingWindFieldUV.size() == 256u * 128u * 2u) {
                        uploadUV.swap(pendingWindFieldUV);
                        windFieldDirty = false;
                    }
                }
                if (!uploadUV.empty()) {
                    windParticles.uploadWindField(cmd, 256, 128,
                                                  uploadUV.data());
                }
            }
            if (currentBaselineMode == BaselineMode::WindLogRatio &&
                windParticles.hasWindField()) {
                windParticles.update(
                    cmd, static_cast<float>(std::clamp(dt, 0.001, 0.05)));
            }

            // 0b. Viewport-adaptive ground-station refinement (GHCNh / BrightSky)
            if (currentDataset && currentDataset->supportsViewportRefinement() &&
                ((currentModel && currentModel->isBuilt()) ||
                 currentBaselineMode == BaselineMode::SolarClearSky) &&
                camera.altitudeMeters() < 4'000'000.0) {
                const double curLat = camera.latDeg();
                const double curLon = camera.lonDeg();
                const double curAlt = camera.altitudeMeters();
                const bool camMoved =
                    (std::abs(curLat - vpLastCamLat) > 1e-4) ||
                    (std::abs(curLon - vpLastCamLon) > 1e-4) ||
                    (std::abs(curAlt - vpLastCamAlt) >
                     std::max(100.0, curAlt * 1e-3));
                if (camMoved) {
                    vpLastCamLat = curLat;
                    vpLastCamLon = curLon;
                    vpLastCamAlt = curAlt;
                    vpSteadySeconds = 0.0;
                } else {
                    vpSteadySeconds += std::clamp(dt, 0.0, 0.1);
                }

                if (vpSteadySeconds >= 0.30) {
                    const double halfLat = std::clamp(
                        camera.visibleVerticalDegrees() * 0.65, 0.16, 25.0);
                    const double cosLat = std::max(
                        std::cos(curLat * 3.141592653589793 / 180.0), 0.18);
                    const double halfLon = std::clamp(
                        (halfLat * std::max(aspect, 1.0)) / cosLat, 0.16, 45.0);
                    const double minLat = std::max(-85.0, curLat - halfLat);
                    const double maxLat = std::min(85.0, curLat + halfLat);
                    const double minLon = curLon - halfLon;
                    const double maxLon = curLon + halfLon;

                    const double span =
                        std::max(maxLat - minLat, maxLon - minLon);
                    const double q = std::clamp(span * 0.10, 0.02, 0.5);
                    char keyBuf[128];
                    std::snprintf(
                        keyBuf, sizeof(keyBuf), "%d_%.2f_%.2f_%.2f_%.2f",
                        activeDatasetIdx, std::floor(minLat / q) * q,
                        std::ceil(maxLat / q) * q, std::floor(minLon / q) * q,
                        std::ceil(maxLon / q) * q);
                    const std::string vpKey(keyBuf);
                    const uint64_t curGen =
                        loadGen.load(std::memory_order_acquire);
                    const uint64_t doneGen =
                        loaderDoneGen.load(std::memory_order_acquire);

                    if (doneGen == curGen && doneGen > 0 &&
                        (vpKey != vpLastKey || vpLastLoadGen != curGen)) {
                        const bool forceNet =
                            (vpLastLoadGen != curGen) &&
                            vpForceRefreshNext.exchange(
                                false, std::memory_order_acq_rel);
                        vpLastKey = vpKey;
                        vpLastLoadGen = curGen;

                        const uint64_t myVpSeq =
                            vpSeq.fetch_add(1, std::memory_order_acq_rel) + 1;
                        const VariogramParams baseVp =
                            (currentModel && currentModel->isBuilt())
                                ? currentModel->variogramParams()
                                : VariogramParams{};
                        const bool allowAutoRange = true;
                        const double viewportSpanKm =
                            (maxLat - minLat) * 111.32;

                        {
                            std::lock_guard<std::mutex> lock(vpCvMutex);
                            vpQueued.store(true, std::memory_order_release);
                            vpPendingReq = VpRequest{myVpSeq,
                                                     curGen,
                                                     activeDatasetIdx,
                                                     currentDataset,
                                                     currentCfg,
                                                     currentBaseCfg,
                                                     currentSnapshotTs,
                                                     baseVp,
                                                     allowAutoRange,
                                                     viewportSpanKm,
                                                     minLat,
                                                     maxLat,
                                                     minLon,
                                                     maxLon,
                                                     forceNet};
                        }
                        vpCv.notify_one();
                    }
                }
            } else {
                vpSteadySeconds = 0.0;
            }

            // 0c. Auto-Contrast Colorbar
            if (controls.autoContrast) {
                double visMin = currentCfg.minVal;
                double visMax = currentCfg.maxVal;
                if (dataOverlay.computeVisibleRange(camera, visMin, visMax,
                                                    aspect)) {
                    if (currentCfg.minVal >= 0.0) {
                        visMin = std::max(0.0, visMin);
                    }
                    if (visMax - visMin < 1.0) {
                        visMax = visMin + 1.0;
                    }
                    controls.minVal = visMin;
                    controls.maxVal = visMax;
                }
            }

            // 1. Visible tile selection & async fetch/restyle requests
            uint8_t targetZoom = 1;
            const std::vector<TileId> visible =
                computeVisibleTiles(camera, logicalW, logicalH, targetZoom);
            tileAtlas.touchTiles(visible);

            std::vector<TileId> missing;
            for (uint32_t y = 0; y < 2; ++y) {
                for (uint32_t x = 0; x < 2; ++x) {
                    TileId anchor{1, x, y};
                    if (!tileAtlas.hasTileAtStyle(anchor, currentStyleVer)) {
                        missing.push_back(anchor);
                    }
                }
            }
            for (const TileId &id : visible) {
                if (!tileAtlas.hasTileAtStyle(id, currentStyleVer)) {
                    missing.push_back(id);
                }
            }
            if (!missing.empty()) {
                tileCache.requestTiles(missing);
            }

            // 2. Upload & rasterize up to 2 pre-triangulated tiles per frame (plus deferred)
            std::vector<ReadyTile> readyTiles = std::move(deferredTiles);
            deferredTiles.clear();
            {
                std::vector<ReadyTile> popped = tileCache.popReady(2);
                readyTiles.insert(readyTiles.end(),
                                  std::make_move_iterator(popped.begin()),
                                  std::make_move_iterator(popped.end()));
            }
            deferredTiles = tileAtlas.rasterizeReadyTiles(
                cmd, readyTiles, style, currentStyleVer);

            // 3. Prepare FreeType screen-space map labels
            tileAtlas.collectLabels(visible, candidateLabels);
            labelRenderer.prepareFrame(cmd, camera, candidateLabels, targetZoom,
                                       style, static_cast<float>(logicalW),
                                       static_cast<float>(logicalH));

            // 4. Build 16x16 O(1) lookup grid with ancestor fallback
            const double centerTx = lonToTileX(camera.lonDeg(), targetZoom);
            const double centerTy = latToTileY(camera.latDeg(), targetZoom);
            const TileLookupGrid lookupGrid =
                tileAtlas.buildLookupGrid(targetZoom, centerTx, centerTy);

            // 5. Build HUD + optional station markers and upload before render pass
            HudState hudState{};
            hudState.metersPerPixel = camera.metersPerPixel(logicalH);
            hudState.altitudeMeters = camera.altitudeMeters();
            hudState.latDeg = camera.latDeg();
            hudState.lonDeg = camera.lonDeg();
            hudState.units = units;
            hudState.themeName = style.themeName();
            hudState.showBoundaries = style.showBoundaries;
            hudState.showRoads = style.showRoads;
            hudState.showGrid = style.showGrid;
            hudState.showLabels = style.showLabels;
            hudState.viewportWidth = static_cast<float>(logicalW);
            hudState.viewportHeight = static_cast<float>(logicalH);

            const std::vector<HudVertex> hudOverlayVerts =
                buildHudGeometry(hudState);
            const size_t maxStationVerts =
                (kMaxHudVertices > hudOverlayVerts.size())
                    ? ((kMaxHudVertices - hudOverlayVerts.size()) / 12) * 12
                    : 0;
            std::vector<HudVertex> hudVerts;
            if (controls.showStations && controls.useSensorData &&
                currentRawPoints && !currentRawPoints->empty() &&
                maxStationVerts >= 12) {
                const int64_t refNowTs =
                    static_cast<int64_t>(std::time(nullptr));
                const double staleAgeSec =
                    (currentBaselineMode == BaselineMode::SolarClearSky)
                        ? 5400.0
                        : 10800.0;
                DataOverlay::appendStationMarkers(
                    hudVerts, camera, logicalW, logicalH, *currentRawPoints,
                    controls.minVal, controls.maxVal, refNowTs, staleAgeSec,
                    maxStationVerts / 12);
            }
            if (hudVerts.size() > maxStationVerts) {
                hudVerts.resize(maxStationVerts);
            }
            hudVerts.insert(hudVerts.end(), hudOverlayVerts.begin(),
                            hudOverlayVerts.end());
            const uint32_t hudVertCount = static_cast<uint32_t>(
                std::min<size_t>(hudVerts.size(), kMaxHudVertices));

            if (hudVertCount > 0) {
                const uint32_t uploadBytes = hudVertCount * sizeof(HudVertex);
                void *mapped = SDL_MapGPUTransferBuffer(device, hudTransfer, true);
                if (mapped) {
                    std::memcpy(mapped, hudVerts.data(), uploadBytes);
                    SDL_UnmapGPUTransferBuffer(device, hudTransfer);

                    SDL_GPUCopyPass *copyPass = SDL_BeginGPUCopyPass(cmd);
                    SDL_GPUTransferBufferLocation srcLoc{};
                    srcLoc.transfer_buffer = hudTransfer;
                    srcLoc.offset = 0;
                    SDL_GPUBufferRegion dstReg{};
                    dstReg.buffer = hudVertexBuffer;
                    dstReg.offset = 0;
                    dstReg.size = uploadBytes;
                    SDL_UploadToGPUBuffer(copyPass, &srcLoc, &dstReg, true);
                    SDL_EndGPUCopyPass(copyPass);
                }
            }

            // Prepare Dear ImGui GPU buffers BEFORE starting render pass
            ui.prepareDrawData(cmd);

            // 6. Push uniforms for sphere & HUD
            const double h = camera.altitudeRadiusUnits();
            const double c = h * (h + 2.0);
            const glm::dvec3 east = camera.localEast();
            const glm::dvec3 north = camera.localNorth();
            const glm::dvec3 normal = camera.surfaceNormal();
            const SolarAngles liveSun =
                computeSolarAngles(0.0, 0.0, static_cast<int64_t>(std::time(nullptr)));
            const glm::vec3 sunDir = glm::normalize(glm::vec3(
                static_cast<float>(liveSun.sunEnu.z),
                static_cast<float>(liveSun.sunEnu.y),
                static_cast<float>(-liveSun.sunEnu.x)));

            const GridSelection grid =
                selectGridSteps(camera.visibleVerticalDegrees());
            const double lat0Deg = camera.latDeg();
            const double lon0Deg = camera.lonDeg();
            const bool useLocalPatch = (h <= 0.01);

            const bool drawOverlay =
                controls.showDataOverlay && dataOverlay.hasGlobalData();

            SphereUniforms sphereU{};
            sphereU.camEast = glm::vec4(glm::vec3(east), static_cast<float>(h));
            sphereU.camNorth = glm::vec4(glm::vec3(north), static_cast<float>(c));
            sphereU.camNormal = glm::vec4(
                glm::vec3(normal),
                static_cast<float>(std::tan(camera.fovYRad() * 0.5)));
            sphereU.lightDir =
                glm::vec4(sunDir, static_cast<float>(aspect));
            sphereU.gridParams = glm::vec4(
                static_cast<float>(grid.majorDeg),
                static_cast<float>(grid.minorDeg), grid.minorFade,
                static_cast<float>(camera.latRad()));
            sphereU.phaseMajor = glm::vec4(
                static_cast<float>(std::fmod(lat0Deg, grid.majorDeg)),
                static_cast<float>(std::fmod(lon0Deg, grid.majorDeg)),
                static_cast<float>(lat0Deg), static_cast<float>(lon0Deg));
            sphereU.phaseMinor = glm::vec4(
                static_cast<float>(std::fmod(lat0Deg, grid.minorDeg)),
                static_cast<float>(std::fmod(lon0Deg, grid.minorDeg)),
                useLocalPatch ? 1.0f : 0.0f, style.showGrid ? 1.0f : 0.0f);
            sphereU.tileParams = glm::vec4(
                static_cast<float>(1u << lookupGrid.zoom),
                static_cast<float>(lookupGrid.originX),
                static_cast<float>(lookupGrid.originY),
                hasStarfield ? 1.0f : 0.0f);
            sphereU.tileCenter = glm::vec4(
                static_cast<float>(centerTx - lookupGrid.originX),
                static_cast<float>(centerTy - lookupGrid.originY), 0.0f, 0.0f);
            sphereU.oceanFallback = glm::vec4(style.oceanFallbackColor(), 0.0f);
            sphereU.polarNorth = glm::vec4(style.polarNorthColor(), 0.0f);
            sphereU.polarSouth = glm::vec4(style.polarSouthColor(), 0.0f);
            sphereU.dataParams = glm::vec4(
                drawOverlay ? 1.0f : 0.0f,
                controls.showUncertaintyFade ? 1.0f : 0.0f,
                static_cast<float>(controls.minVal),
                static_cast<float>(controls.maxVal));
            const bool showHouseCompass =
                solarState.open &&
                (solarState.houseFrameEnabled || solarState.houseFrameAlignMode);
            sphereU.dataExtra = glm::vec4(
                static_cast<float>(currentCfg.uncertaintyFadeScale),
                dataOverlay.hasLocalPatch() ? 1.0f : 0.0f,
                (inspector.open && !showHouseCompass) ? 1.0f : 0.0f,
                (currentBaselineMode == BaselineMode::CloudCover) ? 1.0f
                                                                  : 0.0f);
            sphereU.localBounds = dataOverlay.localBounds();
            sphereU.inspectorPin = glm::vec4(
                static_cast<float>(inspector.latDeg),
                static_cast<float>(inspector.lonDeg), 0.0f, 0.0f);

            SDL_PushGPUFragmentUniformData(cmd, 0, &sphereU, sizeof(sphereU));
            SDL_PushGPUFragmentUniformData(cmd, 1, lookupGrid.entries,
                                           sizeof(lookupGrid.entries));

            HudUniforms hudU{};
            hudU.viewportSize = glm::vec2(static_cast<float>(logicalW),
                                          static_cast<float>(logicalH));
            SDL_PushGPUVertexUniformData(cmd, 0, &hudU, sizeof(hudU));

            // 7. Main render pass: Sphere -> Map Labels -> HUD & Stations -> ImGui
            SDL_GPUColorTargetInfo colorTarget{};
            colorTarget.texture = swapchainTex;
            colorTarget.clear_color = SDL_FColor{0.010f, 0.018f, 0.038f, 1.0f};
            colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
            colorTarget.store_op = SDL_GPU_STOREOP_STORE;

            SDL_GPURenderPass *pass =
                SDL_BeginGPURenderPass(cmd, &colorTarget, 1, nullptr);

            SDL_BindGPUGraphicsPipeline(pass, spherePipeline);
            SDL_GPUTextureSamplerBinding fragSamplers[5]{};
            fragSamplers[0] = {tileAtlas.baseTexture(), tileAtlas.sampler()};
            fragSamplers[1] = {tileAtlas.overlayTexture(), tileAtlas.sampler()};
            fragSamplers[2] = {starfieldTex, starSampler};
            fragSamplers[3] = {dataOverlay.globalTexture(),
                               dataOverlay.sampler()};
            fragSamplers[4] = {dataOverlay.localTexture(),
                               dataOverlay.localSampler()};
            SDL_BindGPUFragmentSamplers(pass, 0, fragSamplers, 5);
            SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);

            if (currentBaselineMode == BaselineMode::WindLogRatio &&
                windParticles.hasWindField()) {
                windParticles.draw(pass, cmd, camera,
                                   static_cast<float>(aspect), 0.85f);
            }

            labelRenderer.draw(pass, cmd, static_cast<float>(logicalW),
                               static_cast<float>(logicalH));

            if (hudVertCount > 0) {
                SDL_BindGPUGraphicsPipeline(pass, hudPipeline);
                SDL_GPUBufferBinding vbBinding{};
                vbBinding.buffer = hudVertexBuffer;
                vbBinding.offset = 0;
                SDL_BindGPUVertexBuffers(pass, 0, &vbBinding, 1);
                SDL_DrawGPUPrimitives(pass, hudVertCount, 1, 0, 0);
            }

            ui.renderDrawData(cmd, pass);

            SDL_EndGPURenderPass(pass);
        }

        SDL_SubmitGPUCommandBuffer(cmd);
    }

    // Hide window immediately, abort in-flight HTTP requests, and join workers
    SDL_HideWindow(window);
    http_utils::requestGlobalShutdown();
    loadGen.fetch_add(1, std::memory_order_acq_rel);
    vpSeq.fetch_add(1, std::memory_order_acq_rel);
    inspectSeq.fetch_add(1, std::memory_order_acq_rel);
    {
        std::lock_guard<std::mutex> lock(loaderCvMutex);
        loaderStop = true;
    }
    loaderCv.notify_one();
    {
        std::lock_guard<std::mutex> lock(vpCvMutex);
        vpStop = true;
    }
    vpCv.notify_one();
    {
        std::lock_guard<std::mutex> lock(inspectCvMutex);
        inspectStop = true;
    }
    inspectCv.notify_one();
    {
        std::lock_guard<std::mutex> lock(cloudRebuildCvMutex);
        cloudRebuildStop = true;
    }
    cloudRebuildCv.notify_one();
    {
        std::lock_guard<std::mutex> lock(reconnectMutex);
        reconnectStop = true;
    }
    reconnectCv.notify_one();
    exportSync.cancelRequested.store(true, std::memory_order_release);
    solarCancelFlag.store(true, std::memory_order_release);
    if (reconnectThread.joinable()) reconnectThread.join();
    if (vpThread.joinable()) vpThread.join();
    if (exportThread.joinable()) exportThread.join();
    if (solarThread.joinable()) solarThread.join();
    if (searchThread.joinable()) searchThread.join();
    if (inspectThread.joinable()) inspectThread.join();
    if (cloudRebuildThread.joinable()) cloudRebuildThread.join();
    if (loaderThread.joinable()) loaderThread.join();

    SDL_WaitForGPUIdle(device);
    ui.destroy();
    windParticles.destroy();
    dataOverlay.destroy();
    SDL_ReleaseGPUTransferBuffer(device, hudTransfer);
    SDL_ReleaseGPUBuffer(device, hudVertexBuffer);
    SDL_ReleaseGPUSampler(device, starSampler);
    SDL_ReleaseGPUTexture(device, starfieldTex);
    labelRenderer.destroy();
    tileAtlas.destroy();
    SDL_ReleaseGPUGraphicsPipeline(device, hudPipeline);
    SDL_ReleaseGPUGraphicsPipeline(device, spherePipeline);
    SDL_ReleaseWindowFromGPUDevice(device, window);
    SDL_DestroyGPUDevice(device);
    SDL_DestroyWindow(window);
    SDL_Quit();
    return 0;
}
