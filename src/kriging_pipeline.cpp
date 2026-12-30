#include "kriging_pipeline.hpp"

#include "multifidelity.hpp"
#include "wind_vector_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <thread>
#include <unordered_map>

const char *kernelName(KernelType k) {
    switch (k) {
    case KernelType::Matern32:
        return "Matern32";
    case KernelType::Exponential:
        return "Exponential";
    case KernelType::Spherical:
        return "Spherical";
    }
    return "Matern32";
}

ElevationPrior elevationPriorForMode(BaselineMode mode,
                                     const DatasetDisplayConfig &cfg,
                                     bool useCoarseGlobal) {
    ElevationPrior ep{};
    switch (mode) {
    case BaselineMode::ChelsaTemp:
        if (useCoarseGlobal) {
            ep.enabled = true;
            ep.priorSlopePerKm = cfg.priorLapsePerKm;
            ep.priorStdPerKm = cfg.priorLapseStdPerKm;
            ep.useLatitudeBaseline = false;
        } else {
            ep.enabled = false;
            ep.priorSlopePerKm = 0.0;
            ep.priorStdPerKm = 0.0;
            ep.useLatitudeBaseline = false;
        }
        break;
    case BaselineMode::SolarClearSky:
    case BaselineMode::WindLogRatio:
    case BaselineMode::CloudCover:
    case BaselineMode::PressureMslp:
    case BaselineMode::Precipitation:
        ep.enabled = false;
        ep.useLatitudeBaseline = false;
        break;
    case BaselineMode::HumidityRh:
        ep = HumidityBaseline::elevationPrior(useCoarseGlobal);
        break;
    case BaselineMode::None:
    default:
        ep.enabled = cfg.useElevationPrior;
        ep.priorSlopePerKm = cfg.priorLapsePerKm;
        ep.priorStdPerKm = cfg.priorLapseStdPerKm;
        ep.useLatitudeBaseline = cfg.useLatitudeBaseline;
        break;
    }
    return ep;
}

LocalKriging::HyperparamPriors hyperparamPriorsForMode(BaselineMode mode) {
    switch (mode) {
    case BaselineMode::SolarClearSky:
        return LocalKriging::HyperparamPriors::forSolarKt();
    case BaselineMode::WindLogRatio:
        return LocalKriging::HyperparamPriors::forWind();
    case BaselineMode::PressureMslp:
        return PressureBaseline::krigingPriors();
    case BaselineMode::HumidityRh:
        return HumidityBaseline::forHumidityTd();
    case BaselineMode::Precipitation:
        return PrecipBaseline::forPrecipLogRate();
    default:
        return LocalKriging::HyperparamPriors::forTemperature();
    }
}

namespace {

const char *varLabelForMode(BaselineMode mode) {
    switch (mode) {
    case BaselineMode::SolarClearSky:
        return "solar";
    case BaselineMode::ChelsaTemp:
        return "temp";
    case BaselineMode::WindLogRatio:
        return "wind";
    case BaselineMode::PressureMslp:
        return "pressure";
    case BaselineMode::HumidityRh:
        return "humidity";
    case BaselineMode::Precipitation:
        return "precip";
    default:
        return "var";
    }
}

std::string stationAuditKey(const std::string &stationId, double latDeg,
                            double lonDeg) {
    if (!stationId.empty()) {
        return stationId;
    }
    char buf[48];
    std::snprintf(buf, sizeof(buf), "%.4f_%.4f", latDeg, lonDeg);
    return buf;
}

void populateStationAudit(
    const std::vector<DataPoint> &histPts,
    const std::vector<KrigingSample> &keptSamples,
    const std::vector<QcRejectionRecord> &qcRejections,
    const std::string &varLabel, double queryLatDeg, double queryLonDeg,
    std::vector<StationProvenanceRecord> &outAudit) {
    outAudit.clear();
    if (histPts.empty()) {
        return;
    }

    const bool hasQuery =
        std::isfinite(queryLatDeg) && std::isfinite(queryLonDeg);
    const glm::dvec3 qUnit =
        hasQuery ? kriging_math::latLonToUnitSphere(queryLatDeg, queryLonDeg)
                 : glm::dvec3(0.0);

    std::unordered_map<std::string, size_t> indexMap;
    indexMap.reserve(64);
    for (const auto &p : histPts) {
        const std::string key =
            stationAuditKey(p.stationId, p.latDeg, p.lonDeg);
        auto [it, inserted] = indexMap.emplace(key, outAudit.size());
        if (inserted) {
            StationProvenanceRecord rec{};
            rec.variable = varLabel;
            rec.stationId = p.stationId.empty() ? key : p.stationId;
            rec.latDeg = p.latDeg;
            rec.lonDeg = p.lonDeg;
            rec.elevationM = p.elevationM;
            rec.qualityTier = static_cast<int>(p.qualityTier);
            if (hasQuery && std::isfinite(p.latDeg) &&
                std::isfinite(p.lonDeg)) {
                rec.distanceKm = kriging_math::greatCircleDistanceKm(
                    qUnit, kriging_math::latLonToUnitSphere(p.latDeg,
                                                            p.lonDeg));
            }
            outAudit.push_back(std::move(rec));
        }
        auto &rec = outAudit[it->second];
        ++rec.rawCount;
        rec.qualityTier =
            std::max(rec.qualityTier, static_cast<int>(p.qualityTier));
    }

    for (const auto &s : keptSamples) {
        const std::string key =
            stationAuditKey(s.stationId, s.latDeg, s.lonDeg);
        auto it = indexMap.find(key);
        if (it != indexMap.end()) {
            ++outAudit[it->second].keptCount;
        }
    }

    for (const auto &r : qcRejections) {
        const std::string key =
            stationAuditKey(r.stationId, r.latDeg, r.lonDeg);
        auto it = indexMap.find(key);
        if (it != indexMap.end()) {
            ++outAudit[it->second].qcRejectedCount;
        }
    }

    std::sort(outAudit.begin(), outAudit.end(),
              [](const StationProvenanceRecord &a,
                 const StationProvenanceRecord &b) {
                  if (a.distanceKm >= 0.0 && b.distanceKm >= 0.0 &&
                      a.distanceKm != b.distanceKm) {
                      return a.distanceKm < b.distanceKm;
                  }
                  return a.stationId < b.stationId;
              });
}

} // namespace

size_t applySpatialMadQc(std::vector<KrigingSample> &samples, BaselineMode mode,
                         std::vector<QcRejectionRecord> *outRejections,
                         const std::string &varLabel) {
    std::vector<SpatialMadRejection> madRejected;
    std::vector<SpatialMadRejection> *madPtr =
        outRejections ? &madRejected : nullptr;
    size_t count = 0;

    if (mode == BaselineMode::ChelsaTemp) {
        // Preserve sharp valley cold-air pools / UHI peaks while catching
        // gross sensor faults (> 11 C off).
        count = filterOutliersSpatialMAD(samples, 2.0, 5.5, 3.0, 150.0, madPtr);
    } else if (mode == BaselineMode::SolarClearSky) {
        count = filterOutliersSpatialMAD(samples, 0.15, 4.0, 2.8, 250.0, madPtr);
    } else if (mode == BaselineMode::WindLogRatio) {
        // Preserve extreme Bora / jet gusts against sheltered valley stations
        // while Huber-downweighting isolated spikes.
        count = filterOutliersSpatialMAD(samples, 0.50, 6.0, 3.0, 250.0, madPtr);
    } else if (mode == BaselineMode::PressureMslp) {
        // Already QC'd by PressureBaseline::prepareKrigingSamples
        return 0;
    } else if (mode == BaselineMode::HumidityRh) {
        if (madPtr) {
            count =
                filterOutliersSpatialMAD(samples, 1.5, 4.0, 2.8, 250.0, madPtr);
        } else {
            count = HumidityBaseline::filterHumidityOutliers(samples);
        }
    } else if (mode == BaselineMode::Precipitation) {
        count = filterOutliersSpatialMAD(samples, 0.6, 4.5, 2.8, 150.0, madPtr);
    }

    if (outRejections && !madRejected.empty()) {
        const std::string label =
            varLabel.empty() ? varLabelForMode(mode) : varLabel;
        outRejections->reserve(outRejections->size() + madRejected.size());
        for (const auto &r : madRejected) {
            outRejections->push_back({label, r.sample.stationId,
                                      r.sample.timestampSec, r.sample.latDeg,
                                      r.sample.lonDeg, r.sample.elevationM,
                                      r.sample.value, r.reason});
        }
    }
    return count;
}

std::vector<KrigingSample> buildDetrendedSamples(
    const std::vector<DataPoint> &pts, BaselineMode mode,
    const BaselineRefs &refs, int64_t fallbackTimestamp,
    bool useCoarseGlobal, const GeoBounds *fineBounds, double *outCloudRho,
    const L1OffsetCallback &l1Offset, double *outL1Rho) {
    auto applyL1Hook = [&](std::vector<KrigingSample> &samples) {
        double rhoL1 = 0.0;
        if (l1Offset && !samples.empty()) {
            std::vector<double> l2Anom;
            std::vector<double> l1Anom;
            std::vector<double> l1W;
            std::vector<double> perSampleL1(samples.size(), 0.0);
            std::vector<uint8_t> hasL1(samples.size(), 0);
            l2Anom.reserve(samples.size());
            l1Anom.reserve(samples.size());
            l1W.reserve(samples.size());

            for (size_t i = 0; i < samples.size(); ++i) {
                double l1Val = 0.0;
                if (l1Offset(samples[i].latDeg, samples[i].lonDeg,
                             samples[i].timestampSec, l1Val) &&
                    std::isfinite(l1Val)) {
                    hasL1[i] = 1;
                    perSampleL1[i] = l1Val;
                    l2Anom.push_back(samples[i].value);
                    l1Anom.push_back(l1Val);
                    l1W.push_back(1.0);
                }
            }
            if (l2Anom.size() >= 8) {
                rhoL1 = std::clamp(MultiFidelityEstimator::fitEmpiricalRho(
                                       l2Anom, l1Anom, l1W),
                                   0.0, 1.0);
                if (rhoL1 > 0.0) {
                    for (size_t i = 0; i < samples.size(); ++i) {
                        if (hasL1[i]) {
                            samples[i].value -= rhoL1 * perSampleL1[i];
                        }
                    }
                }
            }
        }
        if (outL1Rho) {
            *outL1Rho = rhoL1;
        }
    };

    std::vector<KrigingSample> out;
    if (pts.empty()) {
        if (outL1Rho) *outL1Rho = 0.0;
        return out;
    }

    if (mode == BaselineMode::None) {
        out.reserve(pts.size());
        for (const auto &p : pts) {
            out.push_back({p.latDeg, p.lonDeg, p.elevationM, p.value,
                           p.timestampSec, p.stationId, p.noiseVar});
        }
        applyL1Hook(out);
        return out;
    }

    if (mode == BaselineMode::SolarClearSky) {
        out.reserve(pts.size());
        constexpr double kDegToRad = 3.14159265358979323846 / 180.0;
        struct SolarPre {
            double lat;
            double lon;
            double elev;
            int64_t ts;
            double ktObs;
            double ktCloud;
            bool hasCloud;
            double noiseVar;
            uint8_t qTier;
            std::string stationId;
        };
        struct OfficialRef {
            double lat;
            double lon;
            double ktObs;
        };
        std::vector<SolarPre> pre;
        pre.reserve(pts.size());
        std::vector<OfficialRef> officialRefs;
        std::unordered_map<std::string, HorizonProfile> stationHorizons;
        std::unordered_map<std::string, double> stationElevs;

        for (const auto &p : pts) {
            const int64_t ts =
                (p.timestampSec > 0) ? p.timestampSec : fallbackTimestamp;
            const SolarAngles sun =
                computeSolarAngles(p.latDeg, p.lonDeg, ts);
            if (sun.elevRad < 5.0 * kDegToRad) {
                continue;
            }
            double stElev = p.elevationM;
            if (refs.elevation && std::abs(stElev) < 0.5) {
                if (!p.stationId.empty()) {
                    auto [it, ins] = stationElevs.emplace(p.stationId, 0.0);
                    if (ins) {
                        it->second = std::max(
                            0.0,
                            refs.elevation->sampleGlobal(p.latDeg, p.lonDeg));
                    }
                    stElev = it->second;
                } else {
                    stElev = std::max(
                        0.0, refs.elevation->sampleGlobal(p.latDeg, p.lonDeg));
                }
            }
            HorizonProfile stHp{};
            if (refs.elevation && fineBounds &&
                p.latDeg >= fineBounds->minLat &&
                p.latDeg <= fineBounds->maxLat &&
                p.lonDeg >= fineBounds->minLon &&
                p.lonDeg <= fineBounds->maxLon) {
                if (!p.stationId.empty()) {
                    auto it = stationHorizons.find(p.stationId);
                    if (it == stationHorizons.end()) {
                        it = stationHorizons
                                 .emplace(p.stationId,
                                          computeHorizonProfile(
                                              p.latDeg, p.lonDeg,
                                              *refs.elevation))
                                 .first;
                    }
                    stHp = it->second;
                } else {
                    stHp = computeHorizonProfile(p.latDeg, p.lonDeg,
                                                 *refs.elevation);
                }
            }
            const ClearSkyResult cs =
                evaluateClearSky(p.latDeg, p.lonDeg, stElev, ts, stHp, false);
            if (cs.inShadow && cs.ghi < 30.0) {
                continue;
            }
            if (cs.ghi < 25.0) {
                continue;
            }
            const double ktObs = toClearnessIndex(p.value, cs.ghi);
            double ktCloud = 1.0;
            bool hasCloud = false;
            if (refs.solarUseCloud && refs.cloud) {
                const CloudSample csCloud =
                    refs.cloud->sample(p.latDeg, p.lonDeg, ts);
                if (csCloud.valid) {
                    const SolarAngles sa =
                        computeSolarAngles(p.latDeg, p.lonDeg, ts);
                    const double sinElev =
                        std::sin(std::max(0.0, sa.elevRad));
                    const double albedo = estimateSurfaceAlbedo(
                        p.latDeg, stElev,
                        ChelsaBaseline::dayOfYearFromTimestamp(ts));
                    ktCloud = evaluateCloudTransmission(
                                  csCloud.low, csCloud.mid, csCloud.high,
                                  sinElev, albedo)
                                  .ktCloud;
                    hasCloud = true;
                }
            }
            double ktNoiseVar =
                std::clamp(p.noiseVar / (cs.ghi * cs.ghi), 0.001, 0.05);
            if (p.qualityTier == 0) {
                ktNoiseVar = std::max(ktNoiseVar, 0.015);
            } else if (p.qualityTier >= 2) {
                officialRefs.push_back({p.latDeg, p.lonDeg, ktObs});
            }
            pre.push_back({p.latDeg, p.lonDeg, stElev, ts, ktObs, ktCloud,
                           hasCloud, ktNoiseVar, p.qualityTier, p.stationId});
        }

        std::vector<SolarPre> filtered;
        filtered.reserve(pre.size());
        for (const auto &sp : pre) {
            if (sp.qTier == 0 && !officialRefs.empty()) {
                std::vector<double> nearKt;
                const double cosLat =
                    std::max(0.15, std::cos(sp.lat * kDegToRad));
                for (const auto &ref : officialRefs) {
                    const double dLatKm = (ref.lat - sp.lat) * 111.32;
                    if (std::abs(dLatKm) > 40.0) continue;
                    const double dLonKm =
                        std::remainder(ref.lon - sp.lon, 360.0) * 111.32 *
                        cosLat;
                    if (dLatKm * dLatKm + dLonKm * dLonKm <= 40.0 * 40.0) {
                        nearKt.push_back(ref.ktObs);
                    }
                }
                if (!nearKt.empty()) {
                    std::sort(nearKt.begin(), nearKt.end());
                    const double ktRef = nearKt[nearKt.size() / 2];
                    if (sp.ktObs < ktRef - 0.35 || sp.ktObs > ktRef + 0.35) {
                        continue;
                    }
                }
            }
            filtered.push_back(sp);
        }

        double rho = 1.0;
        if (refs.solarUseCloud && refs.cloud) {
            std::vector<double> l2Anom, l1Anom, l1W;
            for (const auto &sp : filtered) {
                if (!sp.hasCloud) continue;
                l2Anom.push_back(sp.ktObs - 1.0);
                l1Anom.push_back(sp.ktCloud - 1.0);
                l1W.push_back(1.0);
            }
            if (l2Anom.size() >= 8) {
                rho = std::clamp(
                    MultiFidelityEstimator::fitEmpiricalRho(l2Anom, l1Anom, l1W),
                    0.0, 1.0);
            }
        }
        if (outCloudRho) {
            *outCloudRho = rho;
        }

        for (const auto &sp : filtered) {
            double kt = sp.ktObs;
            if (sp.hasCloud) {
                const double ktCloudEff = 1.0 + rho * (sp.ktCloud - 1.0);
                kt -= ktCloudEff;
            }
            out.push_back({sp.lat, sp.lon, sp.elev, kt, sp.ts, sp.stationId,
                           sp.noiseVar});
        }
        applyL1Hook(out);
        return out;
    }

    if (mode == BaselineMode::PressureMslp) {
        std::vector<PressureObsInput> pInputs;
        pInputs.reserve(pts.size());
        for (const auto &p : pts) {
            PressureObsInput pi{};
            pi.latDeg = p.latDeg;
            pi.lonDeg = p.lonDeg;
            pi.elevationM = p.elevationM;
            pi.rawPressureHpa = p.value;
            pi.ref = PressureRef::Mslp;
            pi.tempC =
                refs.chelsa
                    ? refs.chelsa->sampleCoarseAtTimestamp(
                          p.latDeg, p.lonDeg,
                          (p.timestampSec > 0) ? p.timestampSec
                                               : fallbackTimestamp,
                          p.elevationM)
                    : ChelsaBaseline::fallbackTempC(p.latDeg, p.elevationM);
            pi.timestampSec = p.timestampSec;
            pi.stationId = p.stationId;
            pi.qualityTier = p.qualityTier;
            pi.noiseVar = p.noiseVar;
            pInputs.push_back(std::move(pi));
        }
        out = PressureBaseline::prepareKrigingSamples(pInputs,
                                                      fallbackTimestamp);
        applyL1Hook(out);
        return out;
    }

    out.resize(pts.size());
    const unsigned hw = std::thread::hardware_concurrency();
    const unsigned numThreads = std::clamp(hw == 0 ? 4u : hw, 2u, 8u);
    std::atomic<size_t> nextIdx{0};

    auto worker = [&]() {
        while (true) {
            const size_t start =
                nextIdx.fetch_add(64, std::memory_order_relaxed);
            if (start >= pts.size()) return;
            const size_t end = std::min(start + 64, pts.size());
            for (size_t i = start; i < end; ++i) {
                const auto &p = pts[i];
                const int64_t ts =
                    (p.timestampSec > 0) ? p.timestampSec : fallbackTimestamp;
                double transformed = p.value;
                double sampleNoiseVar = p.noiseVar;
                const bool useFine =
                    !useCoarseGlobal ||
                    (fineBounds && p.latDeg >= fineBounds->minLat &&
                     p.latDeg <= fineBounds->maxLat &&
                     p.lonDeg >= fineBounds->minLon &&
                     p.lonDeg <= fineBounds->maxLon);

                if (mode == BaselineMode::ChelsaTemp) {
                    const double baseT =
                        refs.chelsa
                            ? (useFine
                                   ? refs.chelsa->sampleAtTimestamp(
                                         p.latDeg, p.lonDeg, ts, p.elevationM)
                                   : refs.chelsa->sampleCoarseAtTimestamp(
                                         p.latDeg, p.lonDeg, ts, p.elevationM))
                            : ChelsaBaseline::fallbackTempC(p.latDeg,
                                                            p.elevationM);
                    transformed = p.value - baseT;
                    sampleNoiseVar = std::max(0.05, p.noiseVar);
                } else if (mode == BaselineMode::WindLogRatio) {
                    const double base10 =
                        refs.wind
                            ? (useFine
                                   ? refs.wind->sample10mAtTimestamp(
                                         p.latDeg, p.lonDeg, ts, p.elevationM)
                                   : refs.wind->sample10mCoarseAtTimestamp(
                                         p.latDeg, p.lonDeg, ts, p.elevationM))
                            : WindBaseline::fallbackWind10m(p.elevationM);
                    transformed = WindBaseline::toLogRatio(p.value, base10);
                    sampleNoiseVar = std::max(
                        0.02, WindVectorBaseline::speedLogRatioNoiseVar(
                                  p.value, p.noiseVar));
                } else if (mode == BaselineMode::HumidityRh) {
                    const double baseTd =
                        refs.humidity
                            ? (useFine
                                   ? refs.humidity->sampleDewPointCAtTimestamp(
                                         p.latDeg, p.lonDeg, ts, p.elevationM)
                                   : refs.humidity
                                         ->sampleDewPointCCoarseAtTimestamp(
                                             p.latDeg, p.lonDeg, ts,
                                             p.elevationM))
                            : HumidityBaseline::fallbackDewPointC(p.latDeg,
                                                                  p.elevationM);
                    transformed = p.value - baseTd;
                    sampleNoiseVar = std::pow(
                        HumidityBaseline::defaultTdNoiseStd(
                            static_cast<QualityTier>(p.qualityTier)),
                        2);
                } else if (mode == BaselineMode::Precipitation) {
                    const double clim =
                        refs.precip
                            ? (useFine
                                   ? refs.precip->sampleClimatologyAtTimestamp(
                                         p.latDeg, p.lonDeg, ts)
                                   : refs.precip
                                         ->sampleCoarseClimatologyAtTimestamp(
                                             p.latDeg, p.lonDeg, ts))
                            : PrecipBaseline::fallbackClimatologyMmH(p.latDeg);
                    const double wetBase =
                        PrecipBaseline::climatologicalWetRateMmH(clim);
                    transformed = PrecipBaseline::toLogRatio(p.value, wetBase);
                    sampleNoiseVar = std::max(0.05, p.noiseVar);
                }
                out[i] = {p.latDeg, p.lonDeg, p.elevationM, transformed, ts,
                          p.stationId, sampleNoiseVar};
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
    applyL1Hook(out);
    return out;
}

std::shared_ptr<PrecipHurdleKriging> buildPrecipHurdleModel(
    const std::vector<DataPoint> &pts,
    const std::shared_ptr<const PrecipBaseline> &precip, int64_t tsSec,
    bool useCoarseL0, bool fitLoocv, double focusLatDeg, double focusLonDeg) {
    std::vector<PrecipObservation> pObs;
    pObs.reserve(pts.size());
    for (const auto &p : pts) {
        if (!std::isfinite(p.value) || p.value < 0.0 ||
            p.value > PrecipBaseline::kMaxPhysicalRateMmH) {
            continue;
        }
        PrecipObservation po{};
        po.latDeg = p.latDeg;
        po.lonDeg = p.lonDeg;
        po.elevationM = p.elevationM;
        po.rateMmH = p.value;
        po.timestampSec = (p.timestampSec > 0) ? p.timestampSec : tsSec;
        po.stationId = p.stationId;
        po.noiseVar = std::max(0.05, p.noiseVar);
        po.isOfficial = (p.qualityTier >= 1);
        pObs.push_back(std::move(po));
    }
    auto hurdle = std::make_shared<PrecipHurdleKriging>();
    if (!pObs.empty()) {
        hurdle->build(pObs, precip.get(), nullptr, tsSec, useCoarseL0, true,
                      fitLoocv, focusLatDeg, focusLonDeg);
    }
    return hurdle;
}

KrigingResult SpatioTemporalModel::queryAt(double latDeg, double lonDeg,
                                          double elevM, int64_t tSec,
                                          int64_t minWinSec,
                                          std::vector<KrigingSample> &winBuf,
                                          double defaultMean) const {
    KrigingResult res{};
    if (samples.empty() || !model.isBuilt()) {
        res.valid = true;
        res.mean = defaultMean;
        return res;
    }
    const int64_t winSec = std::max(
        static_cast<int64_t>(2.5 * vp.timeRangeHours * 3600.0), minWinSec);
    auto itLo = std::lower_bound(
        samples.begin(), samples.end(), tSec - winSec,
        [](const KrigingSample &s, int64_t v) { return s.timestampSec < v; });
    auto itHi = std::upper_bound(
        itLo, samples.end(), tSec + winSec,
        [](int64_t v, const KrigingSample &s) { return v < s.timestampSec; });
    winBuf.assign(itLo, itHi);
    if (!winBuf.empty()) {
        res = model.querySpatioTemporal(latDeg, lonDeg, elevM, tSec, winBuf);
    } else {
        res.valid = true;
        res.mean = defaultMean;
        res.stdDev = std::sqrt(std::max(vp.sill + vp.nugget, 1e-4));
    }
    return res;
}

PrecipReconstruction SpatioTemporalModel::queryPrecipAt(
    double latDeg, double lonDeg, double elevM, int64_t tSec,
    const PrecipBaseline *precipBaseline, std::vector<KrigingSample> &winBuf,
    int *outStationsUsed, double *outNearestKm) const {
    const double clim =
        precipBaseline
            ? precipBaseline->sampleClimatologyAtTimestamp(latDeg, lonDeg, tSec)
            : PrecipBaseline::fallbackClimatologyMmH(latDeg);
    const double pClim = PrecipBaseline::climatologicalPop(clim);
    const double wetBase = PrecipBaseline::climatologicalWetRateMmH(clim);

    if (!hasSensors()) {
        PrecipReconstruction out{};
        out.basePop = pClim;
        out.baseRateMmH = wetBase;
        out.pop = pClim;
        out.conditionalWetMmH = wetBase;
        out.expectedMmH = std::clamp(pClim * wetBase, 0.0,
                                     PrecipBaseline::kMaxPhysicalRateMmH);
        out.stdDevMmH = 0.0;
        out.ci95LowMmH = out.expectedMmH;
        out.ci95HighMmH = out.expectedMmH;
        out.valid = true;
        if (outStationsUsed) *outStationsUsed = 0;
        if (outNearestKm) *outNearestKm = -1.0;
        return out;
    }

    // Stage A: Occurrence model queried strictly on precipOccSamples
    KrigingResult rawOcc{};
    {
        const int64_t occWinSec = std::max<int64_t>(
            static_cast<int64_t>(2.5 * precipOccVp.timeRangeHours * 3600.0),
            6 * 3600);
        auto itLo = std::lower_bound(
            precipOccSamples.begin(), precipOccSamples.end(), tSec - occWinSec,
            [](const KrigingSample &s, int64_t v) {
                return s.timestampSec < v;
            });
        auto itHi = std::upper_bound(
            itLo, precipOccSamples.end(), tSec + occWinSec,
            [](int64_t v, const KrigingSample &s) {
                return v < s.timestampSec;
            });
        winBuf.assign(itLo, itHi);
        if (!winBuf.empty()) {
            rawOcc = precipOccModel.querySpatioTemporal(latDeg, lonDeg, elevM,
                                                        tSec, winBuf);
        } else {
            rawOcc.valid = true;
            rawOcc.mean = 0.0;
            rawOcc.stdDev = std::sqrt(
                std::max(precipOccVp.sill + precipOccVp.nugget, 1e-4));
        }
    }

    // Stage B: Conditional wet intensity model queried strictly on wet-only
    // `samples` (or prior log-rate uncertainty when wet `samples` is empty).
    KrigingResult rawR{};
    double logRateMean = 0.0;
    double logRateStd = std::sqrt(std::max(0.05, vp.sill));
    if (!samples.empty() && model.isBuilt()) {
        rawR = queryAt(latDeg, lonDeg, elevM, tSec, 4 * 3600, winBuf, 0.0);
        if (rawR.valid) {
            logRateMean = rawR.mean;
            logRateStd = rawR.stdDev;
        }
    }

    if (outStationsUsed) {
        *outStationsUsed =
            (rawOcc.stationsUsed > 0) ? rawOcc.stationsUsed : rawR.stationsUsed;
    }
    if (outNearestKm) {
        *outNearestKm =
            (rawOcc.stationsUsed > 0) ? rawOcc.nearestKm : rawR.nearestKm;
    }

    return PrecipBaseline::reconstructHurdle(
        rawOcc.valid ? rawOcc.mean : 0.0,
        rawOcc.valid ? rawOcc.stdDev : 0.25, pClim, logRateMean, logRateStd,
        wetBase);
}

SpatioTemporalModel fitSpatioTemporalVar(
    const std::vector<DataPoint> &histPts, WeatherVar var, BaselineMode mode,
    const BaselineRefs &refs, int64_t fallbackTimestamp,
    const GeoBounds *fineBounds, const std::atomic<bool> *cancelFlag,
    double queryLatDeg, double queryLonDeg, const L1OffsetCallback &l1Offset) {
    SpatioTemporalModel stm{};
    stm.mode = mode;
    const std::string varLabel = varLabelForMode(mode);

    auto isCancelled = [&]() {
        return cancelFlag && cancelFlag->load(std::memory_order_acquire);
    };

    const DatasetDisplayConfig dCfg = MultiVarDataset::configForVariable(var);
    const ElevationPrior ep = elevationPriorForMode(mode, dCfg, false);

    if (mode == BaselineMode::Precipitation) {
        stm.precipOccVp.kernel = KernelType::Exponential;
        stm.precipOccVp.nugget = 0.03;
        stm.precipOccVp.sill = 0.20;
        stm.precipOccVp.rangeKm = 55.0;
        stm.precipOccVp.timeRangeHours = 1.5;

        stm.vp.kernel = KernelType::Exponential;
        stm.vp.nugget = 0.15;
        stm.vp.sill = 0.70;
        stm.vp.rangeKm = 35.0;
        stm.vp.timeRangeHours = 1.0;

        if (histPts.empty() || isCancelled()) {
            stm.precipOccModel.setVariogramParams(stm.precipOccVp);
            stm.precipOccModel.setElevationPrior(ep);
            stm.model.setVariogramParams(stm.vp);
            stm.model.setElevationPrior(ep);
            return stm;
        }

        std::vector<DataPoint> validPts;
        validPts.reserve(histPts.size());
        for (const auto &p : histPts) {
            if (!std::isfinite(p.value) || p.value < 0.0 ||
                p.value > PrecipBaseline::kMaxPhysicalRateMmH) {
                continue;
            }
            validPts.push_back(p);
        }

        stm.precipOccSamples.reserve(validPts.size());
        std::vector<DataPoint> wetPts;
        wetPts.reserve(validPts.size() / 4 + 1);

        for (const auto &p : validPts) {
            const int64_t ts =
                (p.timestampSec > 0) ? p.timestampSec : fallbackTimestamp;
            const double clim =
                refs.precip
                    ? refs.precip->sampleClimatologyAtTimestamp(p.latDeg,
                                                                p.lonDeg, ts)
                    : PrecipBaseline::fallbackClimatologyMmH(p.latDeg);
            const double pClim = PrecipBaseline::climatologicalPop(clim);
            const bool isWet = p.value > PrecipBaseline::kWetThresholdMmH;
            const double ind = isWet ? 1.0 : 0.0;
            stm.precipOccSamples.push_back(
                {p.latDeg, p.lonDeg, p.elevationM, ind - pClim, ts, p.stationId,
                 (p.qualityTier >= 1) ? 0.025 : 0.06});
            if (isWet) {
                wetPts.push_back(p);
            }
        }

        std::sort(stm.precipOccSamples.begin(), stm.precipOccSamples.end(),
                  [](const KrigingSample &a, const KrigingSample &b) {
                      return a.timestampSec < b.timestampSec;
                  });

        if (!stm.precipOccSamples.empty()) {
            std::vector<KrigingSample> occSeed;
            const size_t stride =
                std::max<size_t>(1, stm.precipOccSamples.size() / 512);
            for (size_t i = 0; i < stm.precipOccSamples.size(); i += stride) {
                occSeed.push_back(stm.precipOccSamples[i]);
            }
            stm.precipOccModel.build(occSeed, stm.precipOccVp, ep);
            if (stm.precipOccSamples.size() >= 16 && !isCancelled()) {
                stm.precipOccVp = stm.precipOccModel.fitSpatioTemporalLOOCV(
                    stm.precipOccSamples,
                    PrecipBaseline::forPrecipOccurrence());
                stm.precipOccModel.setVariogramParams(stm.precipOccVp);
            }
            if (!isCancelled()) {
                stm.precipOccLoocv =
                    stm.precipOccModel.evaluateSpatioTemporalLOOCV(
                        stm.precipOccSamples);
            }
        } else {
            stm.precipOccModel.setVariogramParams(stm.precipOccVp);
            stm.precipOccModel.setElevationPrior(ep);
        }

        if (!wetPts.empty() && !isCancelled()) {
            stm.samples = buildDetrendedSamples(
                wetPts, BaselineMode::Precipitation, refs, fallbackTimestamp,
                false, fineBounds, nullptr, l1Offset, &stm.l1Rho);
            applySpatialMadQc(stm.samples, BaselineMode::Precipitation,
                              &stm.qcRejections, varLabel);
            std::sort(stm.samples.begin(), stm.samples.end(),
                      [](const KrigingSample &a, const KrigingSample &b) {
                          return a.timestampSec < b.timestampSec;
                      });
            if (!stm.samples.empty()) {
                std::vector<KrigingSample> wetSeed;
                const size_t stride =
                    std::max<size_t>(1, stm.samples.size() / 512);
                for (size_t i = 0; i < stm.samples.size(); i += stride) {
                    wetSeed.push_back(stm.samples[i]);
                }
                stm.model.build(wetSeed, stm.vp, ep);
                if (stm.samples.size() >= 16 && !isCancelled()) {
                    stm.vp = stm.model.fitSpatioTemporalLOOCV(
                        stm.samples, PrecipBaseline::forPrecipLogRate());
                    stm.model.setVariogramParams(stm.vp);
                }
                if (!isCancelled()) {
                    stm.loocv =
                        stm.model.evaluateSpatioTemporalLOOCV(stm.samples);
                }
            }
        } else {
            stm.model.setVariogramParams(stm.vp);
            stm.model.setElevationPrior(ep);
        }

        // For precipitation, keptCount is all valid occSamples minus any
        // wet-sample QC rejections for that station.
        populateStationAudit(histPts, stm.precipOccSamples, stm.qcRejections,
                             varLabel, queryLatDeg, queryLonDeg,
                             stm.stationAudit);
        for (auto &rec : stm.stationAudit) {
            rec.keptCount = std::max(0, rec.keptCount - rec.qcRejectedCount);
        }
        return stm;
    }

    auto fitSingleVarBranch = [&](const L1OffsetCallback &curL1) {
        SpatioTemporalModel cur{};
        cur.mode = mode;
        if (!histPts.empty() && !isCancelled()) {
            cur.samples = buildDetrendedSamples(
                histPts, mode, refs, fallbackTimestamp, false, fineBounds,
                &cur.cloudRho, curL1, &cur.l1Rho);
            applySpatialMadQc(cur.samples, mode, &cur.qcRejections, varLabel);
            std::sort(cur.samples.begin(), cur.samples.end(),
                      [](const KrigingSample &a, const KrigingSample &b) {
                          return a.timestampSec < b.timestampSec;
                      });
        }

        const auto priors = hyperparamPriorsForMode(mode);
        if (!cur.samples.empty()) {
            cur.vp.timeRangeHours = priors.timeRangeMeanHours;
            std::vector<KrigingSample> seed;
            const size_t stride =
                std::max<size_t>(1, cur.samples.size() / 512);
            for (size_t i = 0; i < cur.samples.size(); i += stride) {
                seed.push_back(cur.samples[i]);
            }
            cur.model.build(seed, cur.vp, ep);
            if (cur.samples.size() >= 16 && !isCancelled()) {
                cur.vp = cur.model.fitSpatioTemporalLOOCV(cur.samples, priors);
                cur.model.setVariogramParams(cur.vp);
            }
        } else {
            cur.vp.sill = 0.08;
            cur.vp.nugget = 0.015;
            cur.vp.rangeKm = 120.0;
            cur.vp.timeRangeHours = 4.0;
            cur.model.setVariogramParams(cur.vp);
            cur.model.setElevationPrior(ep);
        }

        if (mode == BaselineMode::SolarClearSky) {
            cur.vp.sill = std::max(cur.vp.sill, 1e-4);
            cur.model.setVariogramParams(cur.vp);
        }

        if (!cur.samples.empty() && !isCancelled()) {
            cur.loocv = cur.model.evaluateSpatioTemporalLOOCV(cur.samples);
        }
        populateStationAudit(histPts, cur.samples, cur.qcRejections, varLabel,
                             queryLatDeg, queryLonDeg, cur.stationAudit);
        return cur;
    };

    stm = fitSingleVarBranch(l1Offset);
    // Gate dynamical L1 by LOOCV RMSE: only retain L1 if it strictly improves
    // cross-validated RMSE by >= 2% over the L0-only fit (prevents distant
    // cross-Alpine NWP/station priors from degrading local Kriging).
    if (l1Offset && stm.l1Rho > 0.05 && stm.loocv.valid && !isCancelled()) {
        SpatioTemporalModel stmL0 = fitSingleVarBranch(L1OffsetCallback{});
        if (stmL0.loocv.valid && stm.loocv.rmse >= stmL0.loocv.rmse * 0.98) {
            return stmL0;
        }
    }
    return stm;
}
