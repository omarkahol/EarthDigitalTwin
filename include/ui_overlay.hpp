#pragma once

#include <SDL3/SDL.h>
#include <cstdint>
#include <string>
#include <vector>

enum class SyncPhase : int {
    Syncing = 0,
    Ready = 1,
    OfflineCached = 2,
    OfflineEmpty = 3,
};

struct UiControlState {
    bool showDataOverlay{true};
    bool useSensorData{true};
    bool showUncertaintyFade{true};
    bool showStations{true};
    bool autoContrast{false};
    bool isSolarDataset{false};
    bool solarTerrainTilted{true};
    bool solarUseCloudBaseline{true};
    bool isWindDataset{false};
    bool windHubHeight100m{false};  // Toggle 10m Surface vs 100m Turbine Hub Height (GWA)
    bool isCloudDataset{false};
    bool isLightTheme{false};
    bool computingGlobal{false};
    bool computingLocal{false};
    int cloudLayerMode{0};          // 0=Total, 1=Low, 2=Mid, 3=High
    std::string baselineInfo;       // e.g. "Baseline: CHELSA v2.1 (1 km)"
    float rangeKm{350.0f};
    float timeRangeHours{4.0f};
    float nugget{0.25f};
    float sill{4.0f};
    bool requestRefreshData{false};
    bool paramsChanged{false};
    std::vector<std::string> datasetNames;
    std::vector<std::string> datasetShortLabels;
    int activeDatasetIndex{0};
    bool datasetChanged{false};
    std::string sourceBreakdown;
    std::string datasetName{"METAR Temperature"};
    std::string datasetUnit{"C"};
    std::string datasetStatus{"Loading..."};
    SyncPhase syncPhase{SyncPhase::Syncing};
    int64_t lastLiveSyncSec{0};
    double minVal{-25.0};
    double maxVal{40.0};
    int stationCount{0};

    struct SearchResult {
        std::string displayName;
        double latDeg{0.0};
        double lonDeg{0.0};
    };
    struct SearchState {
        char query[256]{};
        bool requestSearch{false};
        bool searching{false};
        std::string status;
        std::vector<SearchResult> results;
        int selectedResultIndex{-1};
    } search;

    double camLatDeg{0.0};
    double camLonDeg{0.0};
    double camAltM{0.0};
    bool requestResetCamera{false};

    double sunAzDeg{180.0};
    double sunElevDeg{0.0};
    double sunArcStartAzDeg{110.0};
    double sunArcEndAzDeg{250.0};
    bool hasSunArc{false};
};

struct InspectorState {
    bool open{false};
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    bool valid{false};
    double mean{0.0};
    double stdDev{0.0};
    double ci95Low{0.0};
    double ci95High{0.0};
    double localLapsePerKm{0.0};
    double nearestKm{0.0};
    int stationsUsed{0};
    char startDate[16]{"2026-12-19"};
    char endDate[16]{"2026-12-26"};
    int stepIndex{2}; // 0=15m, 1=30m, 2=1h, 3=6h, 4=1d
    bool exportIncludeSolar{true};
    bool exportIncludeTemp{true};
    char exportDir[256]{"exports"};
    bool requestBrowseExportDir{false};
    bool requestExport{false};
    bool requestCancelExport{false};
    bool exporting{false};
    float exportProgress{0.0f};
    std::string exportStatus;
    std::vector<float> previewValues;
    std::string previewLabel;
    std::string selectedStationInfo;
    bool hasCloudInfo{false};
    double cloudTotalPct{0.0};
    double cloudLowPct{0.0};
    double cloudMidPct{0.0};
    double cloudHighPct{0.0};
    double cloudTransmittance{1.0};
    bool refining{false};
    float refineProgress{0.0f};
    std::string refineStatus;
    bool refinedHighPrecision{false};
    bool requestOpenSolarAnalysis{false};
    bool requestOpenExportWindow{false};
};

struct SolarAnalysisState {
    struct RoofSide {
        char name[32]{"South"};
        float tiltDeg{32.0f};
        float azimuthDeg{180.0f};
        float ratedKwp{4.5f};
    };

    bool open{false};
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};

    int timePresetIndex{3}; // 0=1M, 1=3M, 2=6M, 3=1Y, 4=2Y, 5=10Y, 6=Custom
    char startDate[16]{"2025-12-27"};
    char endDate[16]{"2026-12-27"};
    int stepIndex{2}; // 0=15m, 1=30m, 2=1h, 3=6h, 4=1d
    char timezone[64]{"UTC"};
    bool useGroundSensors{true};
    bool mcpEnabled{true};
    int mcpGroundYears{1}; // 0..5
    int mcpEra5Years{10};  // 0..30

    std::vector<RoofSide> planes{RoofSide{}};

    int mountingTypeIndex{0}; // 0=open_rack, 1=ventilated_roof, 2=flush_bipv
    bool noctOverrideEnabled{false};
    float noctOverrideC{45.0f};
    float tempCoeffPctPerC{-0.38f};
    float iamB0{0.05f};
    float systemLossPct{14.0f};
    float inverterEffPct{96.0f};
    float inverterAcMaxKw{6.0f};
    float annualDegradationPct{0.5f};
    int lifetimeYears{25};
    int mcSamples{200};
    float co2KgPerKwh{0.285f};
    float moduleEffPct{21.5f};
    float vocTempCoeffPctPerC{-0.27f};

    bool economicsEnabled{false};
    float installedCostEurPerKwp{1400.0f};
    float electricityPriceEurPerKwh{0.28f};
    float selfConsumptionPct{65.0f};
    float feedInTariffEurPerKwh{0.08f};
    float discountRatePct{4.0f};
    float omEurPerKwpYr{20.0f};
    int inverterReplacementYear{12};
    float inverterReplacementEurPerKw{180.0f};
    float tariffEscalationPct{2.0f};
    float subsidyPct{0.0f};
    float taxCreditPct{50.0f};
    int taxCreditYears{10};
    bool exportEnabled{true};
    float batteryKwh{0.0f};
    float batteryCostEurPerKwh{350.0f};
    float batteryRtEffPct{90.0f};
    int batteryReplYear{15};
    bool loadProfileEnabled{false};
    float annualLoadKwh{4500.0f};
    float monthlyLoadKwh[12]{460, 400, 380, 330, 320, 340, 380, 370, 340, 360, 400, 420};
    float hourlyLoadWeights[24]{
        0.020f, 0.018f, 0.016f, 0.016f, 0.018f, 0.022f,
        0.035f, 0.055f, 0.050f, 0.035f, 0.030f, 0.030f,
        0.035f, 0.035f, 0.030f, 0.030f, 0.035f, 0.050f,
        0.075f, 0.090f, 0.095f, 0.085f, 0.060f, 0.035f};

    char outputDir[256]{"exports"};
    bool autoOpenPdf{true};

    bool requestBrowseOutputDir{false};
    bool requestResetDefaults{false};
    bool requestAnalyze{false};
    bool requestCancel{false};
    bool requestOpenPdf{false};

    bool running{false};
    float progress{0.0f};
    std::string status;
    std::string lastPdfPath;

    // Site Reference System & Array
    bool tiltInputAsPercent{false};
    float baseTiltDeg{30.0f};
    float systemRatedKwp{6.0f};
    int selectedRefSide{0}; // 0=Auto (Best of 4), 1=Ref S, 2=Ref E, 3=Ref W, 4=Ref N
    bool houseFrameEnabled{true};
    bool houseFrameAlignMode{false};
    double houseCenterLatDeg{0.0};
    double houseCenterLonDeg{0.0};
    float housePrimaryAzDeg{0.0f};
    float compassMapRadiusM{15.0f};
    float houseCenterScreenX{0.0f};
    float houseCenterScreenY{0.0f};
    bool houseCenterVisible{false};
    float houseRadiusPx{95.0f};
    int houseDragMode{0}; // 0=none, 1=rotate ring/handle, 2=move center, 3=trace line
    float houseDrawStartX{0.0f};
    float houseDrawStartY{0.0f};
    float houseDrawCurX{0.0f};
    float houseDrawCurY{0.0f};
};

struct ExportWindowState {
    bool open{false};
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};

    int timePresetIndex{1}; // 0=Last 24h, 1=Last 7d, 2=Last 30d, 3=Custom
    char startDate[16]{"2026-12-22"};
    char endDate[16]{"2026-12-29"};
    int stepIndex{2}; // 0=15m, 1=30m, 2=1h, 3=6h, 4=1d
    char timezone[64]{"Local"};

    bool includeTemp{true};
    bool includeSolar{true};
    bool includeWind{true};
    bool includePressure{true};
    bool includeHumidity{true};
    bool includePrecip{true};
    bool includeClouds{false};

    bool exportCsv{true};
    bool exportXlsx{true};
    bool exportPdf{true};
    char outputDir[256]{"exports"};
    bool autoOpenOutput{true};

    bool requestBrowseOutputDir{false};
    bool requestResetDefaults{false};
    bool requestExport{false};
    bool requestCancel{false};
    bool requestOpenLastOutput{false};

    bool running{false};
    float progress{0.0f};
    std::string status;
    std::string lastOutputPath;
};

struct ClosePromptState {
    bool open{false};
    bool waitingToClose{false};
    bool confirmCloseNow{false};
    bool cancelClose{false};
    float progress{0.0f};
    std::string status;
};

class UiOverlay {
  public:
    UiOverlay() = default;
    ~UiOverlay();

    UiOverlay(const UiOverlay &) = delete;
    UiOverlay &operator=(const UiOverlay &) = delete;

    bool init(SDL_GPUDevice *device, SDL_Window *window);
    void destroy();

    void processEvent(const SDL_Event &event);
    bool wantCaptureMouse() const;
    bool wantCaptureKeyboard() const;

    void buildFrame(UiControlState &controls, InspectorState &inspector,
                    SolarAnalysisState &solar, ExportWindowState &exportWin,
                    ClosePromptState *closePrompt = nullptr);
    void prepareDrawData(SDL_GPUCommandBuffer *cmd);
    void renderDrawData(SDL_GPUCommandBuffer *cmd, SDL_GPURenderPass *pass);

  private:
    SDL_GPUDevice *device_{nullptr};
    bool initialized_{false};
    bool frameBuilt_{false};
    bool drawDataReady_{false};
};
