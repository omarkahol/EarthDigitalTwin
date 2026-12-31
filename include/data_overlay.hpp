#pragma once

#include "camera.hpp"
#include "chelsa_baseline.hpp"
#include "cloud_baseline.hpp"
#include "dataset.hpp"
#include "dynamical_baseline.hpp"
#include "elevation.hpp"
#include "hud.hpp"
#include "humidity_baseline.hpp"
#include "kriging.hpp"
#include "kriging_pipeline.hpp"
#include "precip_baseline.hpp"
#include "pressure_baseline.hpp"
#include "solar_baseline.hpp"
#include "wind_baseline.hpp"

#include <SDL3/SDL.h>
#include <glm/vec4.hpp>

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>
#include <vector>

struct OverlayBaselineConfig {
    BaselineMode mode{BaselineMode::None};
    std::shared_ptr<const ChelsaBaseline> chelsa;
    std::shared_ptr<const WindBaseline> wind;
    std::shared_ptr<const CloudBaseline> cloud;
    std::shared_ptr<const PressureBaseline> pressure;
    std::shared_ptr<const HumidityBaseline> humidity;
    std::shared_ptr<const PrecipBaseline> precip;
    std::shared_ptr<const PrecipHurdleKriging> precipHurdle;
    std::shared_ptr<const LocalKriging> tempModel;
    std::shared_ptr<const DynamicalBaseline> dynamical;
    int64_t timestampSec{0};
    bool solarTerrainTilted{true};
    bool solarUseCloudBaseline{true};
    double solarCloudRho{1.0};
    double l1Rho{0.0};
    double tempTdCorr{0.65};
    int cloudLayerMode{0}; // 0=Total, 1=Low, 2=Mid, 3=High
    bool windHubHeight100m{false};
    bool useSensorData{true};
    double windFromDeg{std::numeric_limits<double>::quiet_NaN()};
};

// Asynchronous Kriging data overlay manager:
// - Evaluates a global 512x256 equirectangular R16G16F (mean, stdDev) texture
//   in parallel across worker threads using ElevationService::sampleGlobal()
//   and physics baseline reconstruction (CHELSA Temp, Clear-Sky Solar, Wind Log-Ratio).
// - Automatically computes a local 256x256 R16G16F viewport refinement patch
//   when altitude < 1500 km and camera has been steady for ~180 ms, using
//   sharp z=8 ElevationService::sampleDetailed().
// - Provides GPU-ready HUD marker quad projection for station locations.
class DataOverlay {
  public:
    static constexpr int kGlobalWidth = 512;
    static constexpr int kGlobalHeight = 256;
    static constexpr int kLocalWidth = 256;
    static constexpr int kLocalHeight = 256;

    DataOverlay() = default;
    ~DataOverlay();

    DataOverlay(const DataOverlay &) = delete;
    DataOverlay &operator=(const DataOverlay &) = delete;

    bool init(SDL_GPUDevice *device);
    void destroy();

    // Launches an async multi-threaded evaluation of the 512x256 global grid.
    void triggerGlobalRebuild(std::shared_ptr<const LocalKriging> model,
                              std::shared_ptr<ElevationService> elevation,
                              const OverlayBaselineConfig &baseline = {});

    // Tracks camera steadiness and triggers async 256x256 local viewport
    // refinement when zoomed in (altitude < 1500 km) and steady for ~180 ms.
    void updateLocalRefinement(double dtSeconds, const EarthCamera &camera,
                               double aspect,
                               std::shared_ptr<const LocalKriging> model,
                               std::shared_ptr<ElevationService> elevation,
                               uint64_t modelVersion,
                               const OverlayBaselineConfig &baseline = {});

    // Uploads any newly completed global/local half-float grids to GPU textures.
    // Call BEFORE starting the main render pass.
    void uploadPending(SDL_GPUCommandBuffer *cmd);

    // Computes 2nd-98th percentile range of valid Kriging estimates from the
    // active local patch (if valid) or the visible window of the global grid.
    bool computeVisibleRange(const EarthCamera &camera, double &outMin,
                             double &outMax, double aspect = 16.0 / 9.0) const;

    // Appends screen-space projected station marker quads into hudVerts.
    // When maxMarkers > 0 and visible stations exceed maxMarkers, prioritizes
    // higher-QualityTier stations and applies deterministic uniform stride
    // within the capped tier so tail providers (e.g. Europe) are never dropped.
    static void appendStationMarkers(std::vector<HudVertex> &hudVerts,
                                     const EarthCamera &camera,
                                     double logicalW, double logicalH,
                                     const std::vector<DataPoint> &points,
                                     double minVal, double maxVal,
                                     int64_t refTimestampSec = 0,
                                     double staleAgeSec = 5400.0,
                                     size_t maxMarkers = 0);

    SDL_GPUTexture *globalTexture() const { return globalTex_; }
    SDL_GPUTexture *localTexture() const { return localTex_; }
    SDL_GPUSampler *sampler() const { return sampler_; }
    SDL_GPUSampler *localSampler() const { return localSampler_; }

    bool hasGlobalData() const { return hasGlobalData_; }
    bool hasLocalPatch() const { return hasLocalPatch_; }
    // (minLonDeg, maxLonDeg, minLatDeg, maxLatDeg)
    glm::vec4 localBounds() const { return localBounds_; }
    bool isComputingGlobal() const {
        return globalBusy_.load(std::memory_order_acquire);
    }
    bool isComputingLocal() const {
        return localBusy_.load(std::memory_order_acquire);
    }

  private:
    static uint16_t floatToHalf(float value);
    static void reconstructPixel(const OverlayBaselineConfig &baseline,
                                 const KrigingResult &rawRes, double latDeg,
                                 double lonDeg, double elevM, bool useCoarse,
                                 float &outMean, float &outStd,
                                 const HorizonProfile *hp = nullptr,
                                 double l1Shift = 0.0);

    void uploadTexture(SDL_GPUCommandBuffer *cmd, SDL_GPUTexture *tex,
                       SDL_GPUTransferBuffer *transfer, int width, int height,
                       const std::vector<uint16_t> &rgHalf);

    void ensureGlobalWorkerStarted();
    void ensureLocalWorkerStarted();
    void globalWorkerLoop();
    void localWorkerLoop();

    struct GlobalRequest {
        uint64_t gen{0};
        std::shared_ptr<const LocalKriging> model;
        std::shared_ptr<ElevationService> elevation;
        OverlayBaselineConfig baseline;
    };

    struct LocalRequest {
        uint64_t gen{0};
        double minLat{0.0};
        double maxLat{0.0};
        double minLon{0.0};
        double maxLon{0.0};
        std::shared_ptr<const LocalKriging> model;
        std::shared_ptr<ElevationService> elevation;
        OverlayBaselineConfig baseline;
    };

    SDL_GPUDevice *device_{nullptr};
    SDL_GPUTexture *globalTex_{nullptr};
    SDL_GPUTexture *localTex_{nullptr};
    SDL_GPUSampler *sampler_{nullptr};
    SDL_GPUSampler *localSampler_{nullptr};
    SDL_GPUTransferBuffer *globalTransfer_{nullptr};
    SDL_GPUTransferBuffer *localTransfer_{nullptr};

    bool hasGlobalData_{false};
    bool hasLocalPatch_{false};
    BaselineMode lastGlobalMode_{BaselineMode::None};
    bool lastGlobalUseSensor_{true};
    glm::vec4 localBounds_{0.0f, 0.0f, 0.0f, 0.0f};

    std::atomic<uint64_t> globalGen_{0};
    std::atomic<uint64_t> localGen_{0};
    std::atomic<bool> globalBusy_{false};
    std::atomic<bool> localBusy_{false};

    mutable std::mutex pendingMutex_;
    std::vector<uint16_t> pendingGlobal_;
    std::vector<float> pendingGlobalMean_;
    bool globalDirty_{false};

    std::vector<uint16_t> pendingLocal_;
    std::vector<float> pendingLocalMean_;
    glm::vec4 pendingLocalBounds_{0.0f, 0.0f, 0.0f, 0.0f};
    bool localDirty_{false};

    // CPU-side copies of the currently uploaded mean fields for auto-contrast
    std::vector<float> activeGlobalMean_;
    std::vector<float> activeLocalMean_;

    // Persistent background workers with latest-request slots (zero main-thread .join())
    std::mutex globalReqMutex_;
    std::condition_variable globalReqCv_;
    std::optional<GlobalRequest> globalPendingReq_;
    bool globalStop_{false};
    std::thread globalWorker_;

    std::mutex localReqMutex_;
    std::condition_variable localReqCv_;
    std::optional<LocalRequest> localPendingReq_;
    bool localStop_{false};
    std::thread localWorker_;

    // Camera steadiness tracking for local viewport refinement
    double lastCamLat_{1e9};
    double lastCamLon_{1e9};
    double lastCamAlt_{1e9};
    double steadySeconds_{0.0};
    double lastLocalLat_{1e9};
    double lastLocalLon_{1e9};
    double lastLocalAlt_{1e9};
    uint64_t lastLocalModelVer_{0};
};
