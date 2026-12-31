#include "data_overlay.hpp"

#include <glm/glm.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <numbers>

namespace {

constexpr double kDegToRad = std::numbers::pi_v<double> / 180.0;
constexpr double kLocalRefinementMaxAltMeters = 1'500'000.0; // 1500 km
constexpr double kSteadyThresholdSeconds = 0.18;

// Turbo colormap approximation matching sphere.metal & UiOverlay legend
glm::vec3 turboColor(float t) {
    t = std::clamp(t, 0.0f, 1.0f);
    const glm::vec4 kRedVec4(0.13572138f, 4.61539260f, -42.66032258f,
                             132.13108234f);
    const glm::vec4 kGreenVec4(0.09140261f, 2.19418839f, 4.84296658f,
                               -14.18503333f);
    const glm::vec4 kBlueVec4(0.10667330f, 12.64194608f, -60.58204836f,
                              110.36276771f);
    const glm::vec2 kRedVec2(-152.94239396f, 59.28637943f);
    const glm::vec2 kGreenVec2(4.27729857f, 2.82956604f);
    const glm::vec2 kBlueVec2(-89.90310912f, 27.34824973f);

    const glm::vec4 v4(1.0f, t, t * t, t * t * t);
    const glm::vec2 v2(v4.z * v4.z, v4.w * v4.z);
    return glm::clamp(
        glm::vec3(glm::dot(v4, kRedVec4) + glm::dot(v2, kRedVec2),
                  glm::dot(v4, kGreenVec4) + glm::dot(v2, kGreenVec2),
                  glm::dot(v4, kBlueVec4) + glm::dot(v2, kBlueVec2)),
        0.0f, 1.0f);
}

void pushQuad(std::vector<HudVertex> &out, float x0, float y0, float x1,
              float y1, float r, float g, float b, float a) {
    out.push_back({x0, y0, r, g, b, a});
    out.push_back({x1, y0, r, g, b, a});
    out.push_back({x0, y1, r, g, b, a});
    out.push_back({x0, y1, r, g, b, a});
    out.push_back({x1, y0, r, g, b, a});
    out.push_back({x1, y1, r, g, b, a});
}

} // namespace

DataOverlay::~DataOverlay() { destroy(); }

uint16_t DataOverlay::floatToHalf(float value) {
    if (!std::isfinite(value)) {
        return 0x7E00u;
    }
    const uint32_t f = std::bit_cast<uint32_t>(value);
    const uint32_t sign = (f >> 16) & 0x8000u;
    const int32_t exp = static_cast<int32_t>((f >> 23) & 0xFFu) - 127 + 15;
    uint32_t mant = f & 0x007FFFFFu;

    if (exp <= 0) {
        if (exp < -10) {
            return static_cast<uint16_t>(sign);
        }
        mant = (mant | 0x00800000u) >> (1 - exp);
        return static_cast<uint16_t>(sign | ((mant + 0x00001000u) >> 13));
    }
    if (exp >= 31) {
        return static_cast<uint16_t>(sign | 0x7BFFu);
    }
    return static_cast<uint16_t>(
        sign | (static_cast<uint32_t>(exp) << 10) | ((mant + 0x00001000u) >> 13));
}

void DataOverlay::reconstructPixel(const OverlayBaselineConfig &baseline,
                                   const KrigingResult &rawRes, double latDeg,
                                   double lonDeg, double elevM, bool useCoarse,
                                   float &outMean, float &outStd,
                                   const HorizonProfile *hp, double l1Shift) {
    switch (baseline.mode) {
    case BaselineMode::ChelsaTemp: {
        const double baseT =
            baseline.chelsa
                ? (useCoarse
                       ? baseline.chelsa->sampleCoarseAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec, elevM)
                       : baseline.chelsa->sampleAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec, elevM))
                : ChelsaBaseline::fallbackTempC(latDeg, elevM);
        outMean = static_cast<float>(rawRes.mean + baseT + l1Shift);
        outStd = static_cast<float>(rawRes.stdDev);
        return;
    }
    case BaselineMode::SolarClearSky: {
        const double tempC =
            baseline.chelsa
                ? baseline.chelsa->sampleCoarseAtTimestamp(
                      latDeg, lonDeg, baseline.timestampSec, elevM)
                : std::numeric_limits<double>::quiet_NaN();
        double ktEff = rawRes.mean;
        double cloudDiffFloor = 0.0;
        if (baseline.solarUseCloudBaseline && baseline.cloud) {
            const CloudSample csCloud =
                baseline.cloud->sample(latDeg, lonDeg, baseline.timestampSec);
            if (csCloud.valid) {
                const SolarAngles sa =
                    computeSolarAngles(latDeg, lonDeg, baseline.timestampSec);
                const double sinElev = std::sin(std::max(0.0, sa.elevRad));
                const double albedo = estimateSurfaceAlbedo(
                    latDeg, elevM,
                    ChelsaBaseline::dayOfYearFromTimestamp(baseline.timestampSec),
                    tempC);
                const CloudTransmission ct = evaluateCloudTransmission(
                    csCloud.low, csCloud.mid, csCloud.high, sinElev, albedo);
                const double ktCloudEff =
                    1.0 + std::clamp(baseline.solarCloudRho, 0.0, 1.0) *
                              (ct.ktCloud - 1.0);
                ktEff = std::clamp(ktCloudEff + rawRes.mean, 0.0, 1.35);
                cloudDiffFloor =
                    std::clamp(baseline.solarCloudRho, 0.0, 1.0) *
                    ct.diffuseFloor;
            }
        }
        const ClearnessReconstruction rec = reconstructSolarIrradiance(
            latDeg, lonDeg, elevM, baseline.timestampSec, ktEff,
            rawRes.stdDev, hp ? *hp : HorizonProfile{},
            baseline.solarTerrainTilted, tempC, cloudDiffFloor);
        outMean = static_cast<float>(rec.mean);
        outStd = static_cast<float>(rec.stdDev);
        return;
    }
    case BaselineMode::CloudCover: {
        if (!baseline.cloud) {
            outMean = std::numeric_limits<float>::quiet_NaN();
            outStd = 0.0f;
            return;
        }
        const CloudSample csCloud =
            baseline.cloud->sample(latDeg, lonDeg, baseline.timestampSec);
        if (!csCloud.valid) {
            outMean = std::numeric_limits<float>::quiet_NaN();
            outStd = 0.0f;
            return;
        }
        double frac = csCloud.total;
        if (baseline.cloudLayerMode == 1) frac = csCloud.low;
        else if (baseline.cloudLayerMode == 2) frac = csCloud.mid;
        else if (baseline.cloudLayerMode == 3) frac = csCloud.high;
        outMean = static_cast<float>(std::clamp(frac * 100.0, 0.0, 100.0));
        outStd = 0.0f;
        return;
    }
    case BaselineMode::WindLogRatio: {
        const double base10m =
            baseline.wind
                ? (useCoarse
                       ? baseline.wind->sample10mCoarseAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec, elevM)
                       : baseline.wind->sample10mAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec, elevM))
                : WindBaseline::fallbackWind10m(elevM);
        const double base100m =
            baseline.windHubHeight100m
                ? (baseline.wind
                       ? (useCoarse
                              ? baseline.wind->sample100mCoarseAtTimestamp(
                                    latDeg, lonDeg, baseline.timestampSec,
                                    elevM)
                              : baseline.wind->sample100mAtTimestamp(
                                    latDeg, lonDeg, baseline.timestampSec,
                                    elevM))
                       : WindBaseline::shear10mTo100m(base10m, elevM))
                : base10m;
        const WindReconstruction rec = WindBaseline::fromLogRatio(
            rawRes.mean + l1Shift, rawRes.stdDev, base10m, base100m,
            baseline.windHubHeight100m);
        outMean = static_cast<float>(rec.mean);
        outStd = static_cast<float>(rec.stdDev);
        return;
    }
    case BaselineMode::PressureMslp: {
        const double tempC =
            baseline.chelsa
                ? (useCoarse
                       ? baseline.chelsa->sampleCoarseAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec, elevM)
                       : baseline.chelsa->sampleAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec, elevM))
                : ChelsaBaseline::fallbackTempC(latDeg, elevM);
        const PressureReconstruction rec = PressureBaseline::reconstruct(
            rawRes.mean + l1Shift, rawRes.stdDev, latDeg, lonDeg, elevM,
            baseline.timestampSec, tempC, 50.0);
        outMean = static_cast<float>(rec.mslpHpa);
        outStd = static_cast<float>(rec.mslpStdHpa);
        return;
    }
    case BaselineMode::HumidityRh: {
        double tempC =
            baseline.chelsa
                ? (useCoarse
                       ? baseline.chelsa->sampleCoarseAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec, elevM)
                       : baseline.chelsa->sampleAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec, elevM))
                : ChelsaBaseline::fallbackTempC(latDeg, elevM);
        double tempStdC = 0.0;
        if (baseline.useSensorData && baseline.tempModel &&
            baseline.tempModel->isBuilt()) {
            const KrigingResult tRes =
                (baseline.timestampSec > 0)
                    ? baseline.tempModel->querySpatioTemporalAt(
                          latDeg, lonDeg, elevM, baseline.timestampSec, 16)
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
                             latDeg, lonDeg, baseline.timestampSec, elevM)
                       : baseline.humidity->sampleDewPointCAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec, elevM))
                : HumidityBaseline::fallbackDewPointC(latDeg, elevM);
        const HumidityReconstruction rec = HumidityBaseline::reconstructCorrelated(
            tempC, tempStdC, baseTd + l1Shift + rawRes.mean, rawRes.stdDev,
            baseline.tempTdCorr);
        outMean = static_cast<float>(rec.rhPct);
        outStd = static_cast<float>(rec.rhStdPct);
        return;
    }
    case BaselineMode::Precipitation: {
        if (baseline.useSensorData && baseline.precipHurdle &&
            baseline.precipHurdle->isBuilt()) {
            const PrecipReconstruction rec = baseline.precipHurdle->query(
                latDeg, lonDeg, elevM, baseline.timestampSec,
                baseline.precip.get(), nullptr, 1.0, useCoarse, 24);
            outMean = static_cast<float>(std::max(0.0, rec.expectedMmH));
            outStd = static_cast<float>(rec.stdDevMmH);
            return;
        }
        const double climMmH =
            baseline.precip
                ? (useCoarse
                       ? baseline.precip->sampleCoarseClimatologyAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec)
                       : baseline.precip->sampleClimatologyAtTimestamp(
                             latDeg, lonDeg, baseline.timestampSec))
                : PrecipBaseline::fallbackClimatologyMmH(latDeg);
        const double pClim = PrecipBaseline::climatologicalPop(climMmH);
        const double wetBase = PrecipBaseline::climatologicalWetRateMmH(climMmH);
        const PrecipReconstruction rec = PrecipBaseline::reconstructHurdle(
            0.0, 0.0, pClim, rawRes.mean, rawRes.stdDev, wetBase);
        outMean = static_cast<float>(std::max(0.0, rec.expectedMmH));
        outStd = static_cast<float>(rec.stdDevMmH);
        return;
    }
    case BaselineMode::None:
    default:
        outMean = static_cast<float>(rawRes.mean);
        outStd = static_cast<float>(rawRes.stdDev);
        return;
    }
}

bool DataOverlay::init(SDL_GPUDevice *device) {
    destroy();
    device_ = device;
    if (!device_) {
        return false;
    }

    auto makeTex = [&](int w, int h) -> SDL_GPUTexture * {
        SDL_GPUTextureCreateInfo info{};
        info.type = SDL_GPU_TEXTURETYPE_2D;
        info.format = SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT;
        info.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
        info.width = static_cast<uint32_t>(w);
        info.height = static_cast<uint32_t>(h);
        info.layer_count_or_depth = 1;
        info.num_levels = 1;
        info.sample_count = SDL_GPU_SAMPLECOUNT_1;
        return SDL_CreateGPUTexture(device_, &info);
    };

    globalTex_ = makeTex(kGlobalWidth, kGlobalHeight);
    localTex_ = makeTex(kLocalWidth, kLocalHeight);

    SDL_GPUSamplerCreateInfo sampInfo{};
    sampInfo.min_filter = SDL_GPU_FILTER_LINEAR;
    sampInfo.mag_filter = SDL_GPU_FILTER_LINEAR;
    sampInfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    sampInfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampler_ = SDL_CreateGPUSampler(device_, &sampInfo);

    SDL_GPUSamplerCreateInfo localSampInfo{};
    localSampInfo.min_filter = SDL_GPU_FILTER_LINEAR;
    localSampInfo.mag_filter = SDL_GPU_FILTER_LINEAR;
    localSampInfo.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    localSampInfo.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    localSampler_ = SDL_CreateGPUSampler(device_, &localSampInfo);

    SDL_GPUTransferBufferCreateInfo txInfo{};
    txInfo.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    txInfo.size =
        static_cast<uint32_t>(kGlobalWidth * kGlobalHeight * 2 * sizeof(uint16_t));
    globalTransfer_ = SDL_CreateGPUTransferBuffer(device_, &txInfo);

    txInfo.size =
        static_cast<uint32_t>(kLocalWidth * kLocalHeight * 2 * sizeof(uint16_t));
    localTransfer_ = SDL_CreateGPUTransferBuffer(device_, &txInfo);

    if (!globalTex_ || !localTex_ || !sampler_ || !localSampler_ ||
        !globalTransfer_ || !localTransfer_) {
        destroy();
        return false;
    }
    return true;
}

void DataOverlay::destroy() {
    globalGen_.fetch_add(1, std::memory_order_acq_rel);
    localGen_.fetch_add(1, std::memory_order_acq_rel);

    {
        std::lock_guard<std::mutex> lock(globalReqMutex_);
        globalStop_ = true;
        globalPendingReq_.reset();
    }
    globalReqCv_.notify_all();
    if (globalWorker_.joinable()) {
        globalWorker_.join();
    }
    {
        std::lock_guard<std::mutex> lock(globalReqMutex_);
        globalStop_ = false;
    }

    {
        std::lock_guard<std::mutex> lock(localReqMutex_);
        localStop_ = true;
        localPendingReq_.reset();
    }
    localReqCv_.notify_all();
    if (localWorker_.joinable()) {
        localWorker_.join();
    }
    {
        std::lock_guard<std::mutex> lock(localReqMutex_);
        localStop_ = false;
    }

    if (device_) {
        if (localTransfer_) SDL_ReleaseGPUTransferBuffer(device_, localTransfer_);
        if (globalTransfer_) SDL_ReleaseGPUTransferBuffer(device_, globalTransfer_);
        if (localSampler_) SDL_ReleaseGPUSampler(device_, localSampler_);
        if (sampler_) SDL_ReleaseGPUSampler(device_, sampler_);
        if (localTex_) SDL_ReleaseGPUTexture(device_, localTex_);
        if (globalTex_) SDL_ReleaseGPUTexture(device_, globalTex_);
    }
    localTransfer_ = nullptr;
    globalTransfer_ = nullptr;
    localSampler_ = nullptr;
    sampler_ = nullptr;
    localTex_ = nullptr;
    globalTex_ = nullptr;
    device_ = nullptr;
    hasGlobalData_ = false;
    hasLocalPatch_ = false;
    globalBusy_.store(false, std::memory_order_release);
    localBusy_.store(false, std::memory_order_release);
}

void DataOverlay::ensureGlobalWorkerStarted() {
    if (!globalWorker_.joinable()) {
        globalStop_ = false;
        globalWorker_ = std::thread(&DataOverlay::globalWorkerLoop, this);
    }
}

void DataOverlay::ensureLocalWorkerStarted() {
    if (!localWorker_.joinable()) {
        localStop_ = false;
        localWorker_ = std::thread(&DataOverlay::localWorkerLoop, this);
    }
}

void DataOverlay::globalWorkerLoop() {
    const unsigned hw = std::thread::hardware_concurrency();
    const unsigned numThreads = std::clamp(hw == 0 ? 4u : hw, 2u, 8u);

    while (true) {
        GlobalRequest req;
        {
            std::unique_lock<std::mutex> lock(globalReqMutex_);
            globalReqCv_.wait(lock, [&]() {
                return globalStop_ || globalPendingReq_.has_value();
            });
            if (globalStop_) {
                return;
            }
            req = std::move(*globalPendingReq_);
            globalPendingReq_.reset();
        }

        if (globalGen_.load(std::memory_order_acquire) != req.gen) {
            continue;
        }

        std::vector<uint16_t> buf(
            static_cast<size_t>(kGlobalWidth) * kGlobalHeight * 2, 0);
        std::vector<float> meanBuf(
            static_cast<size_t>(kGlobalWidth) * kGlobalHeight, 0.0f);

        std::atomic<int> nextRow{0};
        auto worker = [&]() {
            while (true) {
                if (globalGen_.load(std::memory_order_acquire) != req.gen) {
                    return;
                }
                const int y = nextRow.fetch_add(1, std::memory_order_relaxed);
                if (y >= kGlobalHeight) {
                    return;
                }
                const double latDeg =
                    90.0 - (static_cast<double>(y) + 0.5) * 180.0 /
                               static_cast<double>(kGlobalHeight);
                const size_t rowBase =
                    static_cast<size_t>(y) * kGlobalWidth * 2;
                const size_t meanRowBase =
                    static_cast<size_t>(y) * kGlobalWidth;
                for (int x = 0; x < kGlobalWidth; ++x) {
                    if ((x & 31) == 0 &&
                        globalGen_.load(std::memory_order_acquire) != req.gen) {
                        return;
                    }
                    const double lonDeg =
                        -180.0 + (static_cast<double>(x) + 0.5) * 360.0 /
                                     static_cast<double>(kGlobalWidth);
                    const double elevM =
                        req.elevation
                            ? req.elevation->sampleGlobal(latDeg, lonDeg)
                            : 0.0;
                    KrigingResult res{};
                    if (req.baseline.useSensorData && req.model &&
                        req.model->isBuilt()) {
                        res = (req.baseline.timestampSec > 0)
                                  ? req.model->querySpatioTemporalAt(
                                        latDeg, lonDeg, elevM,
                                        req.baseline.timestampSec, 20)
                                  : req.model->query(latDeg, lonDeg, elevM, 20);
                    } else {
                        const bool solarWithCloud =
                            (req.baseline.mode == BaselineMode::SolarClearSky) &&
                            req.baseline.solarUseCloudBaseline &&
                            req.baseline.cloud &&
                            req.baseline.cloud->hasGlobalData();
                        res.mean = (req.baseline.mode ==
                                        BaselineMode::SolarClearSky &&
                                    !solarWithCloud)
                                       ? 1.0
                                       : 0.0;
                        res.stdDev = 0.0;
                        res.ci95Low = res.mean;
                        res.ci95High = res.mean;
                        res.valid = true;
                    }
                    float meanVal = 0.0f;
                    float stdVal = 0.0f;
                    reconstructPixel(req.baseline, res, latDeg, lonDeg, elevM,
                                     true, meanVal, stdVal);
                    const size_t idx = rowBase + static_cast<size_t>(x) * 2;
                    buf[idx] = floatToHalf(meanVal);
                    buf[idx + 1] = floatToHalf(stdVal);
                    meanBuf[meanRowBase + static_cast<size_t>(x)] = meanVal;
                }
            }
        };

        std::vector<std::thread> pool;
        pool.reserve(numThreads);
        for (unsigned t = 0; t < numThreads; ++t) {
            pool.emplace_back(worker);
        }
        for (auto &th : pool) {
            th.join();
        }

        if (globalGen_.load(std::memory_order_acquire) == req.gen) {
            {
                std::lock_guard<std::mutex> lock(pendingMutex_);
                pendingGlobal_ = std::move(buf);
                pendingGlobalMean_ = std::move(meanBuf);
                globalDirty_ = true;
            }
            globalBusy_.store(false, std::memory_order_release);
        }
    }
}

void DataOverlay::localWorkerLoop() {
    const unsigned hw = std::thread::hardware_concurrency();
    const unsigned numThreads = std::clamp(hw == 0 ? 4u : hw, 2u, 6u);

    while (true) {
        LocalRequest req;
        {
            std::unique_lock<std::mutex> lock(localReqMutex_);
            localReqCv_.wait(lock, [&]() {
                return localStop_ || localPendingReq_.has_value();
            });
            if (localStop_) {
                return;
            }
            req = std::move(*localPendingReq_);
            localPendingReq_.reset();
        }

        if (localGen_.load(std::memory_order_acquire) != req.gen) {
            std::lock_guard<std::mutex> lock(localReqMutex_);
            if (!localPendingReq_.has_value()) {
                localBusy_.store(false, std::memory_order_release);
            }
            continue;
        }

        std::vector<uint16_t> buf(
            static_cast<size_t>(kLocalWidth) * kLocalHeight * 2, 0);
        std::vector<float> meanBuf(
            static_cast<size_t>(kLocalWidth) * kLocalHeight, 0.0f);

        const double midLat = 0.5 * (req.minLat + req.maxLat);
        const double midLon = 0.5 * (req.minLon + req.maxLon);
        const double cosMidLat = std::max(0.15, std::cos(midLat * kDegToRad));
        const double metersPerPxLat =
            std::abs(req.maxLat - req.minLat) * 111320.0 /
            static_cast<double>(kLocalHeight);
        const double metersPerPxLon =
            std::abs(req.maxLon - req.minLon) * 111320.0 * cosMidLat /
            static_cast<double>(kLocalWidth);
        const double patchMetersPerPx =
            std::max(1.0, std::min(metersPerPxLat, metersPerPxLon));
        const uint8_t localDemZoom =
            (req.baseline.mode == BaselineMode::SolarClearSky)
                ? ElevationService::zoomForResolutionMeters(
                      patchMetersPerPx, midLat, 8, 12)
                : 8;
        const bool allowLocalDemCov =
            (std::abs(req.maxLat - req.minLat) <= 1.0);

        // Hoist non-blocking L1 synoptic anomaly lookup once per viewport patch
        // instead of locking cacheMutex_ 65,536 times inside reconstructPixel.
        double localL1Shift = 0.0;
        if (req.baseline.dynamical && req.baseline.l1Rho > 0.0) {
            double l1Anom = 0.0;
            if (req.baseline.mode == BaselineMode::ChelsaTemp &&
                req.baseline.dynamical->sampleLiveAnomaly(
                    midLat, midLon, req.baseline.timestampSec,
                    DynamicalVar::Temperature, l1Anom)) {
                localL1Shift = req.baseline.l1Rho * l1Anom;
            } else if (req.baseline.mode == BaselineMode::WindLogRatio &&
                       req.baseline.dynamical->sampleLiveAnomaly(
                           midLat, midLon, req.baseline.timestampSec,
                           DynamicalVar::WindLogSpeed, l1Anom)) {
                localL1Shift = req.baseline.l1Rho * l1Anom;
            } else if (req.baseline.mode == BaselineMode::PressureMslp &&
                       req.baseline.dynamical->sampleLiveAnomaly(
                           midLat, midLon, req.baseline.timestampSec,
                           DynamicalVar::PressureMslp, l1Anom)) {
                localL1Shift = req.baseline.l1Rho * l1Anom;
            } else if (req.baseline.mode == BaselineMode::HumidityRh &&
                       req.baseline.dynamical->sampleLiveAnomaly(
                           midLat, midLon, req.baseline.timestampSec,
                           DynamicalVar::DewPoint, l1Anom)) {
                localL1Shift = req.baseline.l1Rho * l1Anom;
            }
        }

        std::atomic<int> nextRow{0};
        auto worker = [&]() {
            while (true) {
                if (localGen_.load(std::memory_order_acquire) != req.gen) {
                    return;
                }
                const int y = nextRow.fetch_add(1, std::memory_order_relaxed);
                if (y >= kLocalHeight) {
                    return;
                }
                const double v = (static_cast<double>(y) + 0.5) /
                                 static_cast<double>(kLocalHeight);
                const double latDeg =
                    req.maxLat - v * (req.maxLat - req.minLat);
                const size_t rowBase =
                    static_cast<size_t>(y) * kLocalWidth * 2;
                const size_t meanRowBase =
                    static_cast<size_t>(y) * kLocalWidth;
                for (int x = 0; x < kLocalWidth; ++x) {
                    if ((x & 15) == 0 &&
                        localGen_.load(std::memory_order_acquire) != req.gen) {
                        return;
                    }
                    const double u = (static_cast<double>(x) + 0.5) /
                                     static_cast<double>(kLocalWidth);
                    double lonDeg =
                        req.minLon + u * (req.maxLon - req.minLon);
                    if (lonDeg < -180.0) lonDeg += 360.0;
                    if (lonDeg > 180.0) lonDeg -= 360.0;

                    const double elevM =
                        req.elevation
                            ? req.elevation->sampleDetailed(latDeg, lonDeg,
                                                            localDemZoom)
                            : 0.0;
                    KrigingResult res{};
                    if (req.baseline.useSensorData && req.model &&
                        req.model->isBuilt()) {
                        double qCov = 0.0;
                        uint8_t nQCov = 0;
                        if (allowLocalDemCov && req.elevation &&
                            req.model->elevationPrior().numCovariates > 0 &&
                            (req.baseline.mode == BaselineMode::ChelsaTemp ||
                             req.baseline.mode == BaselineMode::HumidityRh ||
                             req.baseline.mode == BaselineMode::WindLogRatio)) {
                            const DemTerrainFeatures feat =
                                req.elevation->sampleTerrainFeatures(latDeg,
                                                                     lonDeg,
                                                                     10);
                            if (feat.valid) {
                                qCov = (req.baseline.mode ==
                                        BaselineMode::WindLogRatio)
                                           ? directionalExposureRad(
                                                 feat, req.baseline.windFromDeg)
                                           : feat.tpiKm;
                                nQCov = 1;
                            }
                        }
                        res = (req.baseline.timestampSec > 0)
                                  ? req.model->querySpatioTemporalAt(
                                        latDeg, lonDeg, elevM,
                                        req.baseline.timestampSec, 24,
                                        nQCov > 0 ? &qCov : nullptr, nQCov)
                                  : req.model->query(
                                        latDeg, lonDeg, elevM, 24,
                                        nQCov > 0 ? &qCov : nullptr, nQCov);
                    } else {
                        const bool solarWithCloud =
                            (req.baseline.mode == BaselineMode::SolarClearSky) &&
                            req.baseline.solarUseCloudBaseline &&
                            req.baseline.cloud &&
                            req.baseline.cloud->hasGlobalData();
                        res.mean = (req.baseline.mode ==
                                        BaselineMode::SolarClearSky &&
                                    !solarWithCloud)
                                       ? 1.0
                                       : 0.0;
                        res.stdDev = 0.0;
                        res.ci95Low = res.mean;
                        res.ci95High = res.mean;
                        res.valid = true;
                    }
                    HorizonProfile localHp{};
                    const HorizonProfile *hpPtr = nullptr;
                    if (req.baseline.mode == BaselineMode::SolarClearSky &&
                        req.elevation) {
                        const double cosLat =
                            std::max(0.15, std::cos(latDeg * kDegToRad));
                        const double degPerMLat = 1.0 / 111320.0;
                        const double degPerMLon =
                            1.0 / (111320.0 * cosLat);
                        const double gradStepM = std::max(
                            10.0, ElevationService::metersPerPixelAtZoom(
                                      localDemZoom, latDeg));
                        if (req.baseline.solarTerrainTilted) {
                            const double stepLat = gradStepM * degPerMLat;
                            const double stepLon = gradStepM * degPerMLon;
                            const double dxM = 2.0 * gradStepM;
                            const double dyM = 2.0 * gradStepM;
                            const double eE = req.elevation->sampleDetailed(
                                latDeg, lonDeg + stepLon, localDemZoom);
                            const double eW = req.elevation->sampleDetailed(
                                latDeg, lonDeg - stepLon, localDemZoom);
                            const double eN = req.elevation->sampleDetailed(
                                latDeg + stepLat, lonDeg, localDemZoom);
                            const double eS = req.elevation->sampleDetailed(
                                latDeg - stepLat, lonDeg, localDemZoom);
                            const double dzdx = (eE - eW) / dxM;
                            const double dzdy = (eN - eS) / dyM;
                            const glm::dvec3 n =
                                glm::normalize(glm::dvec3(-dzdx, -dzdy, 1.0));
                            localHp.normal = n;
                            localHp.slopeRad =
                                std::acos(std::clamp(n.z, 0.0, 1.0));
                        }

                        // 8-azimuth Sky View Factor (SVF)
                        const uint8_t svfZoom =
                            std::min<uint8_t>(localDemZoom, 10);
                        double svfSum = 0.0;
                        for (int a = 0; a < 8; ++a) {
                            const double az =
                                static_cast<double>(a) *
                                (3.14159265358979323846 * 0.25);
                            const double sinA = std::sin(az);
                            const double cosA = std::cos(az);
                            double maxAng = 0.0;
                            for (int st = 0; st < 8; ++st) {
                                const double distM =
                                    150.0 *
                                    std::pow(12000.0 / 150.0,
                                             static_cast<double>(st) / 7.0);
                                const double sLat =
                                    latDeg + distM * cosA * degPerMLat;
                                const double sLon =
                                    lonDeg + distM * sinA * degPerMLon;
                                const double sElev =
                                    req.elevation->sampleDetailed(sLat, sLon,
                                                                  svfZoom);
                                const double curvDrop =
                                    (distM * distM) / (2.0 * 6371000.0);
                                const double ang = std::atan2(
                                    sElev - elevM - curvDrop, distM);
                                if (ang > maxAng) maxAng = ang;
                            }
                            const double c = std::cos(maxAng);
                            svfSum += c * c;
                        }
                        localHp.svf = std::clamp(svfSum / 8.0, 0.0, 1.0);

                        // Fast 1-ray DEM horizon shadow check along sun azimuth
                        const SolarAngles sun = computeSolarAngles(
                            latDeg, lonDeg, req.baseline.timestampSec);
                        double maxHorizRad = 0.0;
                        if (sun.elevRad > 0.0) {
                            const double sinAz = std::sin(sun.azRad);
                            const double cosAz = std::cos(sun.azRad);
                            const double rayMinM = gradStepM;
                            for (int s = 0; s < 24; ++s) {
                                const double distM =
                                    rayMinM *
                                    std::pow(18000.0 / rayMinM,
                                             static_cast<double>(s) / 23.0);
                                const uint8_t rayZoom =
                                    (distM <= 5000.0)
                                        ? std::min<uint8_t>(localDemZoom, 12)
                                        : std::min<uint8_t>(localDemZoom, 10);
                                const double rLat =
                                    latDeg + distM * cosAz * degPerMLat;
                                const double rLon =
                                    lonDeg + distM * sinAz * degPerMLon;
                                const double rElev =
                                    req.elevation->sampleDetailed(rLat, rLon,
                                                                  rayZoom);
                                const double curvDrop =
                                    (distM * distM) / (2.0 * 6371000.0);
                                const double ang = std::atan2(
                                    rElev - elevM - curvDrop, distM);
                                if (ang > maxHorizRad) maxHorizRad = ang;
                            }
                        }
                        localHp.horizonElevRad.fill(maxHorizRad);
                        hpPtr = &localHp;
                    }
                    float meanVal = 0.0f;
                    float stdVal = 0.0f;
                    reconstructPixel(req.baseline, res, latDeg, lonDeg, elevM,
                                     false, meanVal, stdVal, hpPtr,
                                     localL1Shift);
                    const size_t idx = rowBase + static_cast<size_t>(x) * 2;
                    buf[idx] = floatToHalf(meanVal);
                    buf[idx + 1] = floatToHalf(stdVal);
                    meanBuf[meanRowBase + static_cast<size_t>(x)] = meanVal;
                }
            }
        };

        std::vector<std::thread> pool;
        pool.reserve(numThreads);
        for (unsigned t = 0; t < numThreads; ++t) {
            pool.emplace_back(worker);
        }
        for (auto &th : pool) {
            th.join();
        }

        if (localGen_.load(std::memory_order_acquire) == req.gen) {
            std::lock_guard<std::mutex> lock(pendingMutex_);
            pendingLocal_ = std::move(buf);
            pendingLocalMean_ = std::move(meanBuf);
            pendingLocalBounds_ = glm::vec4(
                static_cast<float>(req.minLon),
                static_cast<float>(req.maxLon),
                static_cast<float>(req.minLat),
                static_cast<float>(req.maxLat));
            localDirty_ = true;
        }
        {
            std::lock_guard<std::mutex> lock(localReqMutex_);
            if (!localPendingReq_.has_value()) {
                localBusy_.store(false, std::memory_order_release);
            }
        }
    }
}

void DataOverlay::triggerGlobalRebuild(
    std::shared_ptr<const LocalKriging> model,
    std::shared_ptr<ElevationService> elevation,
    const OverlayBaselineConfig &baseline) {
    const bool allowNullModel = (baseline.mode != BaselineMode::None);
    if ((!model || !model->isBuilt()) && !allowNullModel) {
        return;
    }

    // Invalidate stale local patch when baseline mode or sensor usage changes.
    if (baseline.mode != lastGlobalMode_ ||
        baseline.useSensorData != lastGlobalUseSensor_) {
        hasLocalPatch_ = false;
        activeLocalMean_.clear();
        {
            std::lock_guard<std::mutex> lock(pendingMutex_);
            localDirty_ = false;
            pendingLocal_.clear();
            pendingLocalMean_.clear();
        }
        lastGlobalMode_ = baseline.mode;
        lastGlobalUseSensor_ = baseline.useSensorData;
    }

    // Cancel any in-flight local build and mark local patch for refresh on next
    // frame, WITHOUT clearing hasLocalPatch_ so the previous patch stays
    // visible smoothly until the replacement finishes rendering (zero flicker).
    localGen_.fetch_add(1, std::memory_order_acq_rel);
    {
        std::lock_guard<std::mutex> lock(localReqMutex_);
        localPendingReq_.reset();
        localBusy_.store(false, std::memory_order_release);
    }
    lastLocalModelVer_ = 0;

    const uint64_t gen = globalGen_.fetch_add(1, std::memory_order_acq_rel) + 1;
    globalBusy_.store(true, std::memory_order_release);
    {
        std::lock_guard<std::mutex> lock(globalReqMutex_);
        ensureGlobalWorkerStarted();
        globalPendingReq_ = GlobalRequest{
            gen, std::move(model), std::move(elevation), baseline};
    }
    globalReqCv_.notify_one();
}

void DataOverlay::updateLocalRefinement(
    double dtSeconds, const EarthCamera &camera, double aspect,
    std::shared_ptr<const LocalKriging> model,
    std::shared_ptr<ElevationService> elevation, uint64_t modelVersion,
    const OverlayBaselineConfig &baseline) {
    const bool allowNullModel = (baseline.mode != BaselineMode::None);
    if ((!model || !model->isBuilt()) && !allowNullModel) {
        return;
    }

    const double altM = camera.altitudeMeters();
    if (altM >= kLocalRefinementMaxAltMeters) {
        steadySeconds_ = 0.0;
        hasLocalPatch_ = false;
        localGen_.fetch_add(1, std::memory_order_acq_rel);
        {
            std::lock_guard<std::mutex> lock(localReqMutex_);
            localPendingReq_.reset();
            localBusy_.store(false, std::memory_order_release);
        }
        return;
    }

    const double lat = camera.latDeg();
    const double lon = camera.lonDeg();
    const bool moved =
        (std::abs(lat - lastCamLat_) > 1e-4) ||
        (std::abs(lon - lastCamLon_) > 1e-4) ||
        (std::abs(altM - lastCamAlt_) > std::max(50.0, altM * 1e-3));

    if (moved) {
        lastCamLat_ = lat;
        lastCamLon_ = lon;
        lastCamAlt_ = altM;
        steadySeconds_ = 0.0;
        return;
    }

    steadySeconds_ += std::clamp(dtSeconds, 0.0, 0.1);
    if (steadySeconds_ < kSteadyThresholdSeconds) {
        return;
    }

    const double visLatDeg =
        std::clamp(camera.visibleVerticalDegrees(), 0.05, 35.0);
    const bool alreadyCovered =
        (lastLocalModelVer_ == modelVersion) &&
        (std::abs(lat - lastLocalLat_) < visLatDeg * 0.12) &&
        (std::abs(lon - lastLocalLon_) < visLatDeg * 0.12) &&
        (std::abs(altM - lastLocalAlt_) < altM * 0.15);
    if (alreadyCovered) {
        return;
    }

    lastLocalLat_ = lat;
    lastLocalLon_ = lon;
    lastLocalAlt_ = altM;
    lastLocalModelVer_ = modelVersion;

    const double halfLat = std::clamp(visLatDeg * 0.72, 0.04, 22.0);
    const double cosLat = std::max(std::cos(lat * kDegToRad), 0.18);
    const double halfLon =
        std::clamp((halfLat * std::max(aspect, 1.0)) / cosLat, 0.04, 45.0);

    const double minLat = std::max(-85.0, lat - halfLat);
    const double maxLat = std::min(85.0, lat + halfLat);
    const double minLon = lon - halfLon;
    const double maxLon = lon + halfLon;

    const uint64_t gen = localGen_.fetch_add(1, std::memory_order_acq_rel) + 1;
    {
        std::lock_guard<std::mutex> lock(localReqMutex_);
        ensureLocalWorkerStarted();
        localBusy_.store(true, std::memory_order_release);
        localPendingReq_ = LocalRequest{gen,
                                        minLat,
                                        maxLat,
                                        minLon,
                                        maxLon,
                                        std::move(model),
                                        std::move(elevation),
                                        baseline};
    }
    localReqCv_.notify_one();
}

void DataOverlay::uploadTexture(SDL_GPUCommandBuffer *cmd, SDL_GPUTexture *tex,
                                SDL_GPUTransferBuffer *transfer, int width,
                                int height,
                                const std::vector<uint16_t> &rgHalf) {
    if (!device_ || !cmd || !tex || !transfer || rgHalf.empty()) {
        return;
    }
    const uint32_t bytes =
        static_cast<uint32_t>(rgHalf.size() * sizeof(uint16_t));
    void *mapped = SDL_MapGPUTransferBuffer(device_, transfer, true);
    if (!mapped) {
        return;
    }
    std::memcpy(mapped, rgHalf.data(), bytes);
    SDL_UnmapGPUTransferBuffer(device_, transfer);

    SDL_GPUCopyPass *cp = SDL_BeginGPUCopyPass(cmd);
    SDL_GPUTextureTransferInfo src{};
    src.transfer_buffer = transfer;
    src.offset = 0;
    src.pixels_per_row = static_cast<uint32_t>(width);
    src.rows_per_layer = static_cast<uint32_t>(height);

    SDL_GPUTextureRegion dst{};
    dst.texture = tex;
    dst.w = static_cast<uint32_t>(width);
    dst.h = static_cast<uint32_t>(height);
    dst.d = 1;

    SDL_UploadToGPUTexture(cp, &src, &dst, true);
    SDL_EndGPUCopyPass(cp);
}

void DataOverlay::uploadPending(SDL_GPUCommandBuffer *cmd) {
    std::vector<uint16_t> globalData;
    std::vector<uint16_t> localData;
    glm::vec4 newLocalBounds{0.0f};
    bool doGlobal = false;
    bool doLocal = false;

    {
        std::lock_guard<std::mutex> lock(pendingMutex_);
        if (globalDirty_) {
            globalData = std::move(pendingGlobal_);
            activeGlobalMean_ = std::move(pendingGlobalMean_);
            globalDirty_ = false;
            doGlobal = true;
        }
        if (localDirty_) {
            localData = std::move(pendingLocal_);
            activeLocalMean_ = std::move(pendingLocalMean_);
            newLocalBounds = pendingLocalBounds_;
            localDirty_ = false;
            doLocal = true;
        }
    }

    if (doGlobal) {
        uploadTexture(cmd, globalTex_, globalTransfer_, kGlobalWidth,
                      kGlobalHeight, globalData);
        hasGlobalData_ = true;
    }
    if (doLocal) {
        uploadTexture(cmd, localTex_, localTransfer_, kLocalWidth, kLocalHeight,
                      localData);
        localBounds_ = newLocalBounds;
        hasLocalPatch_ = true;
    }
}

bool DataOverlay::computeVisibleRange(const EarthCamera &camera,
                                      double &outMin, double &outMax,
                                      double aspect) const {
    thread_local std::vector<float> vals;
    vals.clear();

    if (hasLocalPatch_ &&
        activeLocalMean_.size() ==
            static_cast<size_t>(kLocalWidth) * kLocalHeight) {
        vals.reserve((kLocalWidth / 4) * (kLocalHeight / 4));
        for (int y = 0; y < kLocalHeight; y += 4) {
            const size_t row = static_cast<size_t>(y) * kLocalWidth;
            for (int x = 0; x < kLocalWidth; x += 4) {
                const float v = activeLocalMean_[row + static_cast<size_t>(x)];
                if (std::isfinite(v)) {
                    vals.push_back(v);
                }
            }
        }
    } else if (hasGlobalData_ &&
               activeGlobalMean_.size() ==
                   static_cast<size_t>(kGlobalWidth) * kGlobalHeight) {
        const double lat0 = camera.latDeg();
        const double lon0 = camera.lonDeg();
        const double halfLat =
            std::clamp(camera.visibleVerticalDegrees() * 0.55, 1.0, 90.0);
        const double cosLat = std::max(std::cos(lat0 * kDegToRad), 0.18);
        const double halfLon = std::clamp(
            (halfLat * std::max(aspect, 1.0)) / cosLat, 1.0, 180.0);

        const double minLat = std::max(-90.0, lat0 - halfLat);
        const double maxLat = std::min(90.0, lat0 + halfLat);

        const int yStart = std::clamp(
            static_cast<int>(std::floor((90.0 - maxLat) / 180.0 * kGlobalHeight)),
            0, kGlobalHeight - 1);
        const int yEnd = std::clamp(
            static_cast<int>(std::ceil((90.0 - minLat) / 180.0 * kGlobalHeight)),
            0, kGlobalHeight - 1);

        const int xSpan = std::clamp(
            static_cast<int>(std::ceil((2.0 * halfLon) / 360.0 * kGlobalWidth)),
            1, kGlobalWidth);
        const int xStart = static_cast<int>(
            std::floor((lon0 - halfLon + 180.0) / 360.0 * kGlobalWidth));

        const int yStep = (yEnd - yStart > 96) ? 2 : 1;
        const int xStep = (xSpan > 160) ? 2 : 1;
        vals.reserve(static_cast<size_t>(((yEnd - yStart) / yStep + 1) *
                                         (xSpan / xStep + 1)));

        for (int y = yStart; y <= yEnd; y += yStep) {
            const size_t row = static_cast<size_t>(y) * kGlobalWidth;
            for (int dx = 0; dx < xSpan; dx += xStep) {
                int x = (xStart + dx) % kGlobalWidth;
                if (x < 0) x += kGlobalWidth;
                const float v = activeGlobalMean_[row + static_cast<size_t>(x)];
                if (std::isfinite(v)) {
                    vals.push_back(v);
                }
            }
        }
    }

    if (vals.size() < 8) {
        return false;
    }

    const size_t loIdx = static_cast<size_t>(vals.size() * 0.02);
    const size_t hiIdx =
        std::min(vals.size() - 1, static_cast<size_t>(vals.size() * 0.98));

    std::nth_element(vals.begin(), vals.begin() + static_cast<ptrdiff_t>(loIdx),
                     vals.end());
    const double p02 = static_cast<double>(vals[loIdx]);

    std::nth_element(vals.begin(), vals.begin() + static_cast<ptrdiff_t>(hiIdx),
                     vals.end());
    const double p98 = static_cast<double>(vals[hiIdx]);

    outMin = p02;
    outMax = p98;
    return true;
}

void DataOverlay::appendStationMarkers(std::vector<HudVertex> &hudVerts,
                                       const EarthCamera &camera,
                                       double logicalW, double logicalH,
                                       const std::vector<DataPoint> &points,
                                       double minVal, double maxVal,
                                       int64_t refTimestampSec,
                                       double staleAgeSec,
                                       size_t maxMarkers) {
    if (points.empty() || logicalW <= 0.0 || logicalH <= 0.0) {
        return;
    }

    const glm::dvec3 east = camera.localEast();
    const glm::dvec3 north = camera.localNorth();
    const glm::dvec3 normal = camera.surfaceNormal();
    const double h = camera.altitudeRadiusUnits();
    const double maxHalfDistSq = (h / (1.0 + h)) * 0.985;
    const double aspect = logicalW / logicalH;
    const double tanHalfFov = std::tan(camera.fovYRad() * 0.5);
    const double invTanHalfFov = 1.0 / std::max(tanHalfFov, 1e-9);
    const double invAspectTanHalfFov = invTanHalfFov / std::max(aspect, 1e-9);
    const float invDenom =
        static_cast<float>(1.0 / std::max(maxVal - minVal, 1e-5));
    const float minValF = static_cast<float>(minVal);
    const double halfW = 0.5 * logicalW;
    const double halfH = 0.5 * logicalH;

    // Fast conservative lat/lon bounding-box early-cull (zero trig for
    // offscreen and back-hemisphere stations).
    const double camLat = camera.latDeg();
    const double camLon = camera.lonDeg();
    const double halfLatMargin =
        std::min(90.0, camera.visibleVerticalDegrees() * 0.70 + 3.0);
    const bool useLatCull = (halfLatMargin < 82.0);
    const double minVisLat = camLat - halfLatMargin;
    const double maxVisLat = camLat + halfLatMargin;
    bool useLonCull = false;
    double halfLonMargin = 180.0;
    if (useLatCull && (std::abs(camLat) + halfLatMargin < 82.0)) {
        const double maxAbsLat = std::abs(camLat) + halfLatMargin;
        const double minCosLat =
            std::max(std::cos(maxAbsLat * kDegToRad), 0.15);
        halfLonMargin =
            (halfLatMargin * std::max(static_cast<double>(aspect), 1.0)) /
                minCosLat +
            5.0;
        useLonCull = (halfLonMargin < 170.0);
    }

    struct ProjectedMarker {
        float sx;
        float sy;
        float value;
        int64_t timestampSec;
    };
    std::vector<ProjectedMarker> tiers[4];
    size_t totalVisible = 0;

    for (const auto &s : points) {
        if (useLatCull && (s.latDeg < minVisLat || s.latDeg > maxVisLat)) {
            continue;
        }
        if (useLonCull) {
            double dLon = s.lonDeg - camLon;
            if (dLon > 180.0) dLon -= 360.0;
            else if (dLon < -180.0) dLon += 360.0;
            if (std::abs(dLon) > halfLonMargin) {
                continue;
            }
        }

        const double latRad = s.latDeg * kDegToRad;
        const double lonRad = s.lonDeg * kDegToRad;
        const double cosLat = std::cos(latRad);
        const double sinLat = std::sin(latRad);
        const double cosLon = std::cos(lonRad);
        const double sinLon = std::sin(lonRad);

        const glm::dvec3 p(cosLat * cosLon, sinLat, -cosLat * sinLon);
        const glm::dvec3 diff = p - normal;
        const double halfDistSq = 0.5 * glm::dot(diff, diff);
        if (halfDistSq >= maxHalfDistSq) {
            continue;
        }
        const double vz = -halfDistSq - h;
        if (vz >= -1e-12) {
            continue;
        }

        const double invNegVz = -1.0 / vz;
        const double lx = glm::dot(diff, east);
        const double ndcX = lx * invNegVz * invAspectTanHalfFov;
        if (std::abs(ndcX) > 1.02) {
            continue;
        }
        const double ly = glm::dot(diff, north);
        const double ndcY = ly * invNegVz * invTanHalfFov;
        if (std::abs(ndcY) > 1.02) {
            continue;
        }

        const size_t tierIdx =
            std::min<size_t>(static_cast<size_t>(s.qualityTier), 3);
        tiers[tierIdx].push_back(
            {static_cast<float>((ndcX + 1.0) * halfW),
             static_cast<float>((1.0 - ndcY) * halfH),
             static_cast<float>(s.value), s.timestampSec});
        ++totalVisible;
    }

    if (totalVisible == 0) {
        return;
    }

    const size_t emitBudget =
        (maxMarkers > 0) ? std::min(totalVisible, maxMarkers) : totalVisible;
    hudVerts.reserve(hudVerts.size() + emitBudget * 12);

    auto emitMarker = [&](const ProjectedMarker &m) {
        const float t = (m.value - minValF) * invDenom;
        glm::vec3 col = turboColor(t);
        float coreAlpha = 0.95f;
        float outlineAlpha = 0.85f;
        if (refTimestampSec > 0 && m.timestampSec > 0 && staleAgeSec > 0.0) {
            const double ageSec = std::max(
                0.0, static_cast<double>(refTimestampSec - m.timestampSec));
            if (ageSec > 0.5 * staleAgeSec) {
                const float frac = static_cast<float>(std::clamp(
                    (ageSec - 0.5 * staleAgeSec) / (1.5 * staleAgeSec), 0.0,
                    1.0));
                col = glm::mix(col, glm::vec3(0.45f, 0.45f, 0.48f),
                               0.65f * frac);
                coreAlpha = 0.95f - (0.95f - 0.32f) * frac;
                outlineAlpha = 0.85f - (0.85f - 0.28f) * frac;
            }
        }

        // Dark outline + colored core
        pushQuad(hudVerts, m.sx - 3.2f, m.sy - 3.2f, m.sx + 3.2f, m.sy + 3.2f,
                 0.05f, 0.07f, 0.11f, outlineAlpha);
        pushQuad(hudVerts, m.sx - 2.0f, m.sy - 2.0f, m.sx + 2.0f, m.sy + 2.0f,
                 col.r, col.g, col.b, coreAlpha);
    };

    // Emit from highest QualityTier (ReferencePyranometer=3) down to
    // CitizenIoT=0. Within a tier that exceeds remaining budget, apply
    // deterministic uniform stride so tail providers (e.g. Europe) are
    // proportionally preserved instead of truncated.
    size_t remaining = emitBudget;
    for (int t = 3; t >= 0 && remaining > 0; --t) {
        const auto &bucket = tiers[t];
        if (bucket.empty()) continue;
        if (bucket.size() <= remaining) {
            for (const auto &m : bucket) {
                emitMarker(m);
            }
            remaining -= bucket.size();
        } else {
            const size_t n = bucket.size();
            for (size_t k = 0; k < remaining; ++k) {
                const size_t idx = (k * n) / remaining;
                emitMarker(bucket[idx]);
            }
            remaining = 0;
        }
    }
}
