#pragma once

#include "solar_pv_analysis.hpp"
#include "vws.hpp"

#include <string>
#include <utility>
#include <vector>

namespace earth::energy {

struct WindTurbineConfig {
    bool enabled{false};
    std::string modelName{"IEC-Class-II-3.6MW"};
    double ratedKw{0.0};
    int numTurbines{1};
    double hubHeightM{100.0};
    double cutInMs{3.0};
    double ratedWindMs{11.5};
    double cutOutMs{25.0};
    double wakeLossPct{5.0};
    double availLossPct{2.5};
    double elecLossPct{2.0};
    double capexEurPerKw{1350.0};
    double omEurPerKwYr{35.0};
    std::vector<std::pair<double, double>> customPowerCurve;
};

struct HybridSystemConfig {
    pv::PvSystemConfig pvConfig;
    WindTurbineConfig wind;
    double gridConnectionKw{0.0}; // <= 0 means unlimited export
    bool enableBessCurtailmentCapture{true};
};

struct HybridAnalysisResult {
    pv::PvAnalysisResult pvResult;

    // Wind summary
    double windRatedKw{0.0};
    double windMeanHubMs{0.0};
    double windWeibullK{0.0};
    double windWeibullC{0.0};
    double windGrossKwh{0.0};
    double windNetKwh{0.0};
    double windCapacityFactorPct{0.0};
    double windSpecificYield{0.0};

    // Joint PV + Wind + BESS + Grid-Cap dispatch (exact energy conservation)
    double pvNetKwh{0.0};
    double totalGenKwh{0.0};
    double totalLoadKwh{0.0};
    double directLoadServedKwh{0.0};
    double battChargeKwh{0.0};
    double battDischargeKwh{0.0};
    double battLossesKwh{0.0};
    double gridExportKwh{0.0};
    double gridImportKwh{0.0};
    double curtailedKwh{0.0};
    double curtailmentPct{0.0};
    double pvWindHourlyCorrelation{0.0};
    double hybridCapacityFactorPct{0.0};
    double autarkyPct{0.0};
    double selfConsumptionPct{0.0};

    // Economics (0% default tax credit)
    double totalCapexEur{0.0};
    double annualOmEur{0.0};
    double annualSavingsEur{0.0};
    double lcoeEurPerKwh{0.0};
    double npvEur{0.0};
    double simplePaybackYears{0.0};

    vws::VwsProvenance provenance;
};

double airDensityKgM3(double tempC, double pressureHpa);

double extrapolateWindToHub(double wind10mMs, double wind100mMs,
                            double hubHeightM);

double evaluateTurbinePowerKw(const WindTurbineConfig &cfg, double hubWindMs,
                              double rhoKgM3);

HybridAnalysisResult runHybridAnalysis(const vws::VwsSeries &series,
                                       const HybridSystemConfig &cfg);

bool writeHybridJson(const std::string &path, const HybridAnalysisResult &res,
                     std::string *err = nullptr);

} // namespace earth::energy
