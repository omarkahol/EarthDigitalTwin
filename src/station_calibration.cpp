#include "station_calibration.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>

namespace {

int clampTier(int tier) { return std::clamp(tier, 0, 3); }

double computeMedian(std::vector<double> vals) {
    if (vals.empty()) return 0.0;
    const size_t mid = vals.size() / 2;
    std::nth_element(vals.begin(), vals.begin() + static_cast<ptrdiff_t>(mid),
                     vals.end());
    const double hi = vals[mid];
    if ((vals.size() & 1U) == 1U) {
        return hi;
    }
    const double lo = *std::max_element(
        vals.begin(), vals.begin() + static_cast<ptrdiff_t>(mid));
    return 0.5 * (lo + hi);
}

double computeMad(const std::vector<double> &vals, double med) {
    if (vals.empty()) return 0.0;
    std::vector<double> absDevs;
    absDevs.reserve(vals.size());
    for (double v : vals) {
        absDevs.push_back(std::abs(v - med));
    }
    return 1.4826 * computeMedian(std::move(absDevs));
}

} // namespace

StationCalibrationConfig StationCalibrationConfig::forTemperature() {
    StationCalibrationConfig c{};
    c.spatialRangeKm = 120.0;
    c.timeRangeHours = 8.0;
    c.priorSill = 4.0;
    c.maxNeighborRadiusKm = 240.0;
    c.maxTimeWindowHours = 4.0;
    c.tierBiasPriorStd[0] = 2.0;
    c.tierBiasPriorStd[1] = 0.8;
    c.tierBiasPriorStd[2] = 0.5;
    c.tierBiasPriorStd[3] = 0.25;
    c.tierNoisePriorStd[0] = 2.5;
    c.tierNoisePriorStd[1] = 0.8;
    c.tierNoisePriorStd[2] = 0.5;
    c.tierNoisePriorStd[3] = 0.3;
    return c;
}

StationCalibrationConfig StationCalibrationConfig::forSolarKt() {
    StationCalibrationConfig c{};
    c.spatialRangeKm = 100.0;
    c.timeRangeHours = 2.0;
    c.priorSill = 0.06;
    c.maxNeighborRadiusKm = 200.0;
    c.maxTimeWindowHours = 2.0;
    c.tierBiasPriorStd[0] = 0.12;
    c.tierBiasPriorStd[1] = 0.05;
    c.tierBiasPriorStd[2] = 0.03;
    c.tierBiasPriorStd[3] = 0.015;
    c.tierNoisePriorStd[0] = 0.12;
    c.tierNoisePriorStd[1] = 0.06;
    c.tierNoisePriorStd[2] = 0.04;
    c.tierNoisePriorStd[3] = 0.02;
    return c;
}

StationCalibrationConfig StationCalibrationConfig::forWindLogRatio() {
    StationCalibrationConfig c{};
    c.spatialRangeKm = 100.0;
    c.timeRangeHours = 4.0;
    c.priorSill = 0.25;
    c.maxNeighborRadiusKm = 200.0;
    c.maxTimeWindowHours = 2.5;
    c.tierBiasPriorStd[0] = 0.45;
    c.tierBiasPriorStd[1] = 0.25;
    c.tierBiasPriorStd[2] = 0.18;
    c.tierBiasPriorStd[3] = 0.10;
    c.tierNoisePriorStd[0] = 0.45;
    c.tierNoisePriorStd[1] = 0.25;
    c.tierNoisePriorStd[2] = 0.18;
    c.tierNoisePriorStd[3] = 0.12;
    return c;
}

StationCalibrationConfig StationCalibrationConfig::forPressureMslp() {
    StationCalibrationConfig c{};
    c.spatialRangeKm = 400.0;
    c.timeRangeHours = 12.0;
    c.priorSill = 25.0;
    c.maxNeighborRadiusKm = 500.0;
    c.maxTimeWindowHours = 6.0;
    c.tierBiasPriorStd[0] = 2.5;
    c.tierBiasPriorStd[1] = 0.5;
    c.tierBiasPriorStd[2] = 0.35;
    c.tierBiasPriorStd[3] = 0.2;
    c.tierNoisePriorStd[0] = 2.5;
    c.tierNoisePriorStd[1] = 0.5;
    c.tierNoisePriorStd[2] = 0.3;
    c.tierNoisePriorStd[3] = 0.3;
    return c;
}

StationCalibrationConfig StationCalibrationConfig::forHumidityTd() {
    StationCalibrationConfig c{};
    c.spatialRangeKm = 180.0;
    c.timeRangeHours = 8.0;
    c.priorSill = 6.0;
    c.maxNeighborRadiusKm = 250.0;
    c.maxTimeWindowHours = 4.0;
    c.tierBiasPriorStd[0] = 2.0;
    c.tierBiasPriorStd[1] = 0.8;
    c.tierBiasPriorStd[2] = 0.45;
    c.tierBiasPriorStd[3] = 0.25;
    c.tierNoisePriorStd[0] = 2.0;
    c.tierNoisePriorStd[1] = 1.0;
    c.tierNoisePriorStd[2] = 0.6;
    c.tierNoisePriorStd[3] = 0.4;
    return c;
}

StationCalibrationConfig StationCalibrationConfig::forPrecipLogRate() {
    StationCalibrationConfig c{};
    c.spatialRangeKm = 35.0;
    c.timeRangeHours = 1.5;
    c.priorSill = 0.70;
    c.maxNeighborRadiusKm = 120.0;
    c.maxTimeWindowHours = 2.0;
    c.tierBiasPriorStd[0] = 0.45;
    c.tierBiasPriorStd[1] = 0.25;
    c.tierBiasPriorStd[2] = 0.18;
    c.tierBiasPriorStd[3] = 0.12;
    c.tierNoisePriorStd[0] = 0.60;
    c.tierNoisePriorStd[1] = 0.35;
    c.tierNoisePriorStd[2] = 0.25;
    c.tierNoisePriorStd[3] = 0.20;
    return c;
}

std::string stationCalibrationKey(const std::string &stationId, double latDeg,
                                  double lonDeg) {
    if (!stationId.empty()) {
        return stationId;
    }
    char buf[48];
    std::snprintf(buf, sizeof(buf), "%.4f_%.4f", latDeg, lonDeg);
    return buf;
}

void computeEffectiveWeights(StationCalibrationSummary &summary,
                             double fittedNugget) {
    if (summary.byStation.empty()) {
        return;
    }
    const double safeNugget = std::max(0.0, fittedNugget);
    double maxPrec = 0.0;
    for (const auto &[k, st] : summary.byStation) {
        const double var =
            std::max(1e-9, safeNugget + st.empiricalNoiseStd * st.empiricalNoiseStd);
        maxPrec = std::max(maxPrec, 1.0 / var);
    }
    if (maxPrec <= 0.0) {
        for (auto &[k, st] : summary.byStation) {
            st.effectiveWeight = 1.0;
        }
        return;
    }
    for (auto &[k, st] : summary.byStation) {
        const double var =
            std::max(1e-9, safeNugget + st.empiricalNoiseStd * st.empiricalNoiseStd);
        st.effectiveWeight = std::clamp((1.0 / var) / maxPrec, 0.0, 1.0);
    }
}

StationCalibrationSummary applyStationBiasAndReliability(
    std::vector<KrigingSample> &samples,
    const std::unordered_map<std::string, uint8_t> &stationQualityTiers,
    const StationCalibrationConfig &cfg, double globalNuggetForWeight) {
    StationCalibrationSummary summary{};
    const size_t n = samples.size();
    if (n == 0) {
        return summary;
    }

    // 1. Assign compact integer station IDs and collect per-station metadata.
    struct StationMeta {
        std::string key;
        glm::dvec3 unitPos{0.0};
        int qualityTier{2};
        double priorNoiseVar{0.25};
        std::vector<size_t> sampleIndices;
    };

    std::unordered_map<std::string, size_t> keyToStnIdx;
    keyToStnIdx.reserve(64);
    std::vector<StationMeta> stations;
    stations.reserve(64);
    std::vector<size_t> sampleStnIdx(n, 0);

    for (size_t i = 0; i < n; ++i) {
        const auto &s = samples[i];
        const std::string key =
            stationCalibrationKey(s.stationId, s.latDeg, s.lonDeg);
        auto [it, inserted] = keyToStnIdx.emplace(key, stations.size());
        if (inserted) {
            StationMeta meta{};
            meta.key = key;
            meta.unitPos = kriging_math::latLonToUnitSphere(s.latDeg, s.lonDeg);
            auto qtIt = stationQualityTiers.find(key);
            meta.qualityTier =
                clampTier(qtIt != stationQualityTiers.end()
                              ? static_cast<int>(qtIt->second)
                              : 2);
            const double priorStd = cfg.tierNoisePriorStd[meta.qualityTier];
            meta.priorNoiseVar = std::max(1e-6, priorStd * priorStd);
            stations.push_back(std::move(meta));
        }
        const size_t sIdx = it->second;
        sampleStnIdx[i] = sIdx;
        stations[sIdx].sampleIndices.push_back(i);
    }

    const size_t numStations = stations.size();
    // Initialize default stats for all stations so audit always has entries.
    for (size_t s = 0; s < numStations; ++s) {
        StationCalibrationStats st{};
        st.stationKey = stations[s].key;
        st.qualityTier = stations[s].qualityTier;
        st.totalSamples = static_cast<int>(stations[s].sampleIndices.size());
        st.priorNoiseStd = std::sqrt(stations[s].priorNoiseVar);
        st.empiricalNoiseStd = st.priorNoiseStd;
        st.effectiveWeight = 1.0;
        summary.byStation.emplace(stations[s].key, std::move(st));
    }

    if (numStations < static_cast<size_t>(std::max(2, cfg.minOtherStations + 1))) {
        computeEffectiveWeights(summary, globalNuggetForWeight);
        return summary;
    }

    // 2. Precompute spatial neighbor lists for each station (excluding self).
    const double maxRadKm = std::max(1.0, cfg.maxNeighborRadiusKm);
    const double rangeKm = std::max(1.0, cfg.spatialRangeKm);
    std::vector<std::vector<std::pair<size_t, double>>> spatialNeighbors(
        numStations);
    for (size_t a = 0; a < numStations; ++a) {
        for (size_t b = a + 1; b < numStations; ++b) {
            const double dKm = kriging_math::chordalDistanceKm(
                stations[a].unitPos, stations[b].unitPos);
            if (dKm <= maxRadKm) {
                const double ks = kriging_math::evaluateKernel(
                    KernelType::Matern32, dKm / rangeKm);
                if (ks > 1e-6) {
                    spatialNeighbors[a].emplace_back(b, ks);
                    spatialNeighbors[b].emplace_back(a, ks);
                }
            }
        }
    }

    // Build fast O(1) spatial kernel lookup for each station's neighbors:
    // flat matrix when numStations <= 512 (zero hash overhead), map fallback
    // for very large station sets.
    const bool useFlatKernMatrix = (numStations <= 512);
    std::vector<double> spatialKernMatrix;
    std::vector<std::unordered_map<size_t, double>> spatialKernMap;
    if (useFlatKernMatrix) {
        spatialKernMatrix.assign(numStations * numStations, 0.0);
        for (size_t s = 0; s < numStations; ++s) {
            for (const auto &[nb, ks] : spatialNeighbors[s]) {
                spatialKernMatrix[s * numStations + nb] = ks;
            }
        }
    } else {
        spatialKernMap.resize(numStations);
        for (size_t s = 0; s < numStations; ++s) {
            spatialKernMap[s].reserve(spatialNeighbors[s].size() * 2 + 1);
            for (const auto &[nb, ks] : spatialNeighbors[s]) {
                spatialKernMap[s].emplace(nb, ks);
            }
        }
    }

    // 3. Build timestamp-sorted index for fast temporal window queries.
    std::vector<size_t> timeOrder(n);
    std::iota(timeOrder.begin(), timeOrder.end(), 0);
    std::sort(timeOrder.begin(), timeOrder.end(), [&](size_t a, size_t b) {
        return samples[a].timestampSec < samples[b].timestampSec;
    });
    std::vector<int64_t> sortedTs(n);
    for (size_t i = 0; i < n; ++i) {
        sortedTs[i] = samples[timeOrder[i]].timestampSec;
    }

    const int64_t maxDtSec = static_cast<int64_t>(
        std::max(600.0, cfg.maxTimeWindowHours * 3600.0));
    const double timeRangeSec =
        std::max(600.0, cfg.timeRangeHours * 3600.0);
    const double noiseFloorVar =
        std::max(1e-6, 0.25 * cfg.tierNoisePriorStd[3] * cfg.tierNoisePriorStd[3]);

    // 4. For each station, compute Leave-One-Station-Out (LOSO) cross-station
    //    residuals using at most 1 best-weighted sample per distinct other
    //    station (up to maxRefNeighbors other stations).
    struct LosoPoint {
        int64_t ts{0};
        double residual{0.0};
        double interpVar{0.0};
    };

    std::vector<LosoPoint> losoPts;
    std::vector<double> bestKernPerStn(numStations, 0.0);
    std::vector<double> bestWeightPerStn(numStations, 0.0);
    std::vector<double> bestValPerStn(numStations, 0.0);
    std::vector<size_t> touchedStations;
    touchedStations.reserve(64);

    struct RefCand {
        double weight;
        double kern;
        double val;
    };
    std::vector<RefCand> refCands;
    refCands.reserve(64);

    // Store per-station updates to apply in a second pass so LOSO estimation is
    // strictly permutation-invariant (independent of station iteration order).
    struct PendingUpdate {
        double learnedBias{0.0};
        double shrunkNoiseVar{0.0};
        double priorNoiseVar{0.0};
        bool applyBias{false};
        bool applyNoise{false};
    };
    std::vector<PendingUpdate> pendingUpdates(numStations);

    for (size_t s = 0; s < numStations; ++s) {
        if (spatialNeighbors[s].size() <
            static_cast<size_t>(cfg.minOtherStations)) {
            continue;
        }
        const auto &sIndices = stations[s].sampleIndices;
        constexpr size_t kMaxLosoPerStation = 2000;
        const size_t losoStride =
            std::max<size_t>(1, sIndices.size() / kMaxLosoPerStation);
        losoPts.clear();
        losoPts.reserve(std::min(sIndices.size(), kMaxLosoPerStation + 1));

        const double *skRow =
            useFlatKernMatrix ? &spatialKernMatrix[s * numStations] : nullptr;

        for (size_t posIdx = 0; posIdx < sIndices.size(); posIdx += losoStride) {
            const size_t idx = sIndices[posIdx];
            const auto &samp = samples[idx];
            if (!std::isfinite(samp.value)) continue;

            const int64_t tLo = samp.timestampSec - maxDtSec;
            const int64_t tHi = samp.timestampSec + maxDtSec;
            auto itLo =
                std::lower_bound(sortedTs.begin(), sortedTs.end(), tLo);
            auto itHi =
                std::upper_bound(itLo, sortedTs.end(), tHi);

            const size_t posLo =
                static_cast<size_t>(itLo - sortedTs.begin());
            const size_t posHi =
                static_cast<size_t>(itHi - sortedTs.begin());

            touchedStations.clear();

            for (size_t p = posLo; p < posHi; ++p) {
                const size_t j = timeOrder[p];
                const size_t nbStn = sampleStnIdx[j];
                if (nbStn == s) continue;

                double ks = 0.0;
                if (skRow) {
                    ks = skRow[nbStn];
                    if (ks <= 0.0) continue;
                } else {
                    auto skIt = spatialKernMap[s].find(nbStn);
                    if (skIt == spatialKernMap[s].end()) continue;
                    ks = skIt->second;
                }
                const double nbVal = samples[j].value;
                if (!std::isfinite(nbVal)) continue;

                const double dtSec = std::abs(static_cast<double>(
                    samples[j].timestampSec - samp.timestampSec));
                const double kt = kriging_math::evaluateKernel(
                    KernelType::Matern32, dtSec / timeRangeSec);
                const double kst = ks * kt;
                if (kst <= 1e-6) continue;

                const double nbNoiseVar = std::max(
                    stations[nbStn].priorNoiseVar,
                    std::isfinite(samples[j].noiseVar) ? samples[j].noiseVar
                                                       : 0.0);
                const double w = kst / (nbNoiseVar + noiseFloorVar);

                if (bestWeightPerStn[nbStn] <= 0.0) {
                    touchedStations.push_back(nbStn);
                }
                if (w > bestWeightPerStn[nbStn]) {
                    bestWeightPerStn[nbStn] = w;
                    bestKernPerStn[nbStn] = kst;
                    bestValPerStn[nbStn] = nbVal;
                }
            }

            if (touchedStations.size() >=
                static_cast<size_t>(cfg.minOtherStations)) {
                refCands.clear();
                for (size_t nbStn : touchedStations) {
                    refCands.push_back({bestWeightPerStn[nbStn],
                                        bestKernPerStn[nbStn],
                                        bestValPerStn[nbStn]});
                }
                const size_t kKeep = std::min<size_t>(
                    refCands.size(),
                    static_cast<size_t>(std::max(1, cfg.maxRefNeighbors)));
                if (refCands.size() > kKeep) {
                    std::partial_sort(
                        refCands.begin(),
                        refCands.begin() + static_cast<ptrdiff_t>(kKeep),
                        refCands.end(),
                        [](const RefCand &a, const RefCand &b) {
                            return a.weight > b.weight;
                        });
                    refCands.resize(kKeep);
                }

                double sumW = 0.0;
                double sumWY = 0.0;
                double sumWK = 0.0;
                for (const auto &rc : refCands) {
                    sumW += rc.weight;
                    sumWY += rc.weight * rc.val;
                    sumWK += rc.weight * rc.kern;
                }
                if (sumW > 1e-12) {
                    double yRef = sumWY / sumW;
                    // Use weighted median when >= 3 other stations contribute
                    // so a single biased neighbor cannot leak bias into clean
                    // stations.
                    if (refCands.size() >= 3) {
                        std::sort(refCands.begin(), refCands.end(),
                                  [](const RefCand &a, const RefCand &b) {
                                      return a.val < b.val;
                                  });
                        const double halfW = 0.5 * sumW;
                        double accW = 0.0;
                        for (const auto &rc : refCands) {
                            accW += rc.weight;
                            if (accW >= halfW) {
                                yRef = rc.val;
                                break;
                            }
                        }
                    }
                    const double avgK = std::clamp(sumWK / sumW, 0.0, 1.0);
                    const double interpVar =
                        std::max(0.0, cfg.priorSill * (1.0 - avgK * avgK));
                    losoPts.push_back(
                        {samp.timestampSec, samp.value - yRef, interpVar});
                }
            }

            for (size_t nbStn : touchedStations) {
                bestWeightPerStn[nbStn] = 0.0;
                bestKernPerStn[nbStn] = 0.0;
                bestValPerStn[nbStn] = 0.0;
            }
        }

        auto &st = summary.byStation[stations[s].key];
        const size_t m = losoPts.size();
        st.losoSampleCount = static_cast<int>(m);
        summary.totalLosoSamples += static_cast<int>(m);
        if (m == 0) {
            continue;
        }

        std::sort(losoPts.begin(), losoPts.end(),
                  [](const LosoPoint &a, const LosoPoint &b) {
                      return a.ts < b.ts;
                  });

        // Compute effective independent sample count n_eff.
        double nEff = 1.0;
        for (size_t k = 1; k < m; ++k) {
            const double dtSec =
                std::max(0.0, static_cast<double>(losoPts[k].ts - losoPts[k - 1].ts));
            nEff += 1.0 - std::exp(-dtSec / timeRangeSec);
        }
        st.effectiveN = nEff;

        const double spanHours =
            static_cast<double>(losoPts.back().ts - losoPts.front().ts) / 3600.0;

        std::vector<double> residVals;
        residVals.reserve(m);
        for (const auto &lp : losoPts) {
            residVals.push_back(lp.residual);
        }

        // Robust median location estimator (immune to single extreme events).
        const double rawBias = computeMedian(residVals);
        const double mad = computeMad(residVals, rawBias);
        st.rawBias = rawBias;

        const int tier = stations[s].qualityTier;
        const double priorNoiseVar = stations[s].priorNoiseVar;
        const double priorNoiseStd = std::sqrt(priorNoiseVar);
        const double robustScale = std::max(mad, priorNoiseStd);

        // Huber-clipped centered residual variance minus expected interpolation
        // variance so rare extreme spikes do not blow up station noiseVar.
        const double huberCap = cfg.huberClipZ * robustScale;
        double sumAdjSq = 0.0;
        for (const auto &lp : losoPts) {
            const double e = lp.residual - rawBias;
            const double eClip = std::clamp(e, -huberCap, huberCap);
            sumAdjSq += std::max(0.0, eClip * eClip - lp.interpVar);
        }
        const double empNoiseVar = std::max(
            0.25 * priorNoiseVar, sumAdjSq / static_cast<double>(m));

        // Normal-Inverse-Gamma empirical Bayes shrinkage of noise variance
        // toward QualityTier prior.
        const double nu0 = std::max(1.0, cfg.tierPriorNu0[tier]);
        const double shrunkNoiseVar = std::clamp(
            (nu0 * priorNoiseVar + nEff * empNoiseVar) / (nu0 + nEff),
            0.25 * priorNoiseVar, 16.0 * priorNoiseVar);
        st.empiricalNoiseStd = std::sqrt(shrunkNoiseVar);

        // Empirical Bayes / James-Stein shrinkage of persistent bias toward 0.
        // Strictly gated on multi-observation & multi-hour support so single-
        // timestamp or short-window extremes are never mistaken for bias.
        double learnedBias = 0.0;
        double lambdaB = 0.0;
        if (cfg.subtractBias &&
            static_cast<int>(m) >= cfg.minSamplesForBias &&
            spanHours >= cfg.minSpanHoursForBias) {
            const double tauB = std::max(1e-6, cfg.tierBiasPriorStd[tier]);
            const double tauB2 = tauB * tauB;
            const double effNoiseVar =
                std::max(1e-6, shrunkNoiseVar);
            lambdaB = (nEff * tauB2) / (nEff * tauB2 + effNoiseVar);
            const double maxAbsBias = cfg.maxBiasPriorMult * tauB;
            learnedBias =
                std::clamp(lambdaB * rawBias, -maxAbsBias, maxAbsBias);
            st.biasApplied = (std::abs(learnedBias) > 1e-9);
        }
        st.biasShrinkage = lambdaB;
        st.learnedBias = learnedBias;

        pendingUpdates[s] = {learnedBias, shrunkNoiseVar, priorNoiseVar,
                             cfg.subtractBias && st.biasApplied,
                             cfg.updateNoiseVar};

        if (st.biasApplied || m >= 2) {
            ++summary.calibratedStationCount;
            summary.anyCalibrated = true;
        }
    }

    // Second pass: apply bias subtraction and empirical noiseVar updates.
    for (size_t s = 0; s < numStations; ++s) {
        const auto &upd = pendingUpdates[s];
        if (!upd.applyBias && !upd.applyNoise) {
            continue;
        }
        for (size_t idx : stations[s].sampleIndices) {
            if (upd.applyBias && std::isfinite(samples[idx].value)) {
                samples[idx].value -= upd.learnedBias;
            }
            if (upd.applyNoise) {
                const double curNoiseVar =
                    std::isfinite(samples[idx].noiseVar) ? samples[idx].noiseVar
                                                         : 0.0;
                // Preserve Spatial-MAD Huber inflation on individual spikes.
                if (curNoiseVar > 1.5 * upd.priorNoiseVar) {
                    samples[idx].noiseVar =
                        std::max(curNoiseVar, upd.shrunkNoiseVar);
                } else {
                    samples[idx].noiseVar = upd.shrunkNoiseVar;
                }
            }
        }
    }

    computeEffectiveWeights(summary, globalNuggetForWeight);
    return summary;
}

LocalKriging::HyperparamPriors tightenNuggetPriorForHeteroscedasticNoise(
    const LocalKriging::HyperparamPriors &basePriors,
    const StationCalibrationSummary &calSummary) {
    if (!calSummary.anyCalibrated || calSummary.totalLosoSamples < 16) {
        return basePriors;
    }
    LocalKriging::HyperparamPriors tightened = basePriors;
    tightened.minNugget = std::max(1e-5, basePriors.minNugget * 0.25);
    tightened.nuggetMean =
        std::max(tightened.minNugget, basePriors.nuggetMean * 0.40);
    return tightened;
}
