#include "site_export.hpp"

#include "dataset.hpp"
#include "kriging.hpp"
#include "process_runner.hpp"
#include "solar_baseline.hpp"
#include "wind_vector_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <unordered_map>

namespace earth::export_site {

namespace {

const char *kernelNameStr(KernelType k) {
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

std::string csvEscapeAudit(const std::string &s) {
    if (s.find_first_of(",\"\n\r") == std::string::npos) {
        return s;
    }
    std::string out = "\"";
    for (char c : s) {
        if (c == '"') out += "\"\"";
        else out += c;
    }
    out += "\"";
    return out;
}

std::string formatAuditUtcIso(int64_t tsSec) {
    if (tsSec <= 0) return "";
    const std::time_t t = static_cast<std::time_t>(tsSec);
    std::tm tmG{};
    gmtime_r(&t, &tmG);
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02dZ",
                  tmG.tm_year + 1900, tmG.tm_mon + 1, tmG.tm_mday,
                  tmG.tm_hour, tmG.tm_min, tmG.tm_sec);
    return std::string(buf);
}

bool isCancelled(const SiteExportProgress *progress) {
    return progress && progress->cancelRequested &&
           progress->cancelRequested->load(std::memory_order_acquire);
}

void reportProgress(const SiteExportProgress *progress, float frac,
                    const std::string &status) {
    if (progress && progress->onProgress) {
        progress->onProgress(frac, status);
    }
}

} // namespace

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

bool exportSiteAuditCsv(const std::filesystem::path &path,
                        const std::vector<StationProvenanceRecord> &stations,
                        const std::vector<QcRejectionRecord> &rejections) {
    if (path.empty()) return false;
    if (path.has_parent_path()) {
        std::error_code ec;
        std::filesystem::create_directories(path.parent_path(), ec);
    }
    std::ofstream out(path, std::ios::out | std::ios::trunc);
    if (!out) return false;

    out << std::fixed << std::setprecision(4);
    out << "record_type,variable,station_id,timestamp_utc,lat_deg,lon_deg,"
           "elev_m,distance_km,quality_tier,raw_count,kept_count,"
           "qc_rejected_count,residual_value,reason\n";

    for (const auto &s : stations) {
        out << "station," << csvEscapeAudit(s.variable) << ','
            << csvEscapeAudit(s.stationId) << ",," << s.latDeg << ','
            << s.lonDeg << ',' << s.elevationM << ',';
        if (s.distanceKm >= 0.0) {
            out << s.distanceKm;
        }
        out << ',' << s.qualityTier << ',' << s.rawCount << ',' << s.keptCount
            << ',' << s.qcRejectedCount << ",,\n";
    }

    for (const auto &r : rejections) {
        out << "qc_rejection," << csvEscapeAudit(r.variable) << ','
            << csvEscapeAudit(r.stationId) << ','
            << formatAuditUtcIso(r.timestampSec) << ',' << r.latDeg << ','
            << r.lonDeg << ',' << r.elevationM << ",,,,,," << r.residualValue
            << ',' << csvEscapeAudit(r.reason) << '\n';
    }

    out.flush();
    return static_cast<bool>(out);
}

bool runUnifiedSiteExport(const SiteExportRequest &req,
                          const SiteExportServices &services,
                          SiteExportResult &outResult,
                          const SiteExportProgress *progress) {
    outResult = SiteExportResult{};
    if (req.endUtc <= req.startUtc || req.stepSec <= 0) {
        outResult.statusMessage = "Invalid time range or step";
        return false;
    }

    const GeoBounds siteVp{std::max(-85.0, req.latDeg - 1.5),
                           std::min(85.0, req.latDeg + 1.5), req.lonDeg - 2.0,
                           req.lonDeg + 2.0};
    const std::string cacheDir =
        req.cacheDir.empty() ? ".cache/data" : req.cacheDir;

    if (req.useGroundSensors && services.stationPool) {
        reportProgress(progress, 0.05f, "Loading stations & history...");
        services.stationPool->fetchAllLatest(
            cacheDir, false, nullptr,
            progress ? progress->cancelRequested : nullptr);
        std::vector<DataPoint> tmpVpPts;
        if (req.includeSolar && !isCancelled(progress)) {
            services.stationPool->fetchViewportFor(
                siteVp, cacheDir, WeatherVar::SolarGhi, tmpVpPts);
        }
        if ((req.includeTemp || req.includeHumidity || req.includePressure) &&
            !isCancelled(progress)) {
            services.stationPool->fetchViewportFor(
                siteVp, cacheDir, WeatherVar::Temperature, tmpVpPts);
        }
        if (req.includeWind && !isCancelled(progress)) {
            services.stationPool->fetchViewportFor(
                siteVp, cacheDir, WeatherVar::WindSpeed, tmpVpPts);
        }
        if (req.includePressure && !isCancelled(progress)) {
            services.stationPool->fetchViewportFor(
                siteVp, cacheDir, WeatherVar::Pressure, tmpVpPts);
        }
        if (req.includeHumidity && !isCancelled(progress)) {
            services.stationPool->fetchViewportFor(
                siteVp, cacheDir, WeatherVar::Humidity, tmpVpPts);
        }
        if (req.includePrecip && !isCancelled(progress)) {
            services.stationPool->fetchViewportFor(
                siteVp, cacheDir, WeatherVar::Precip, tmpVpPts);
        }
    }

    std::vector<DynamicalSample> dynHistSeries;
    if ((req.includeTemp || req.includeWind || req.includePressure ||
         req.includeHumidity) &&
        services.dynamical && req.startUtc <= req.endUtc &&
        !isCancelled(progress)) {
        services.dynamical->fetchHistoricalSeries(
            req.latDeg, req.lonDeg, req.startUtc, req.endUtc, dynHistSeries);
    }

    auto makeDynL1Callback = [&](BaselineMode bMode) -> L1OffsetCallback {
        if (dynHistSeries.empty()) return {};
        if (bMode != BaselineMode::ChelsaTemp &&
            bMode != BaselineMode::HumidityRh &&
            bMode != BaselineMode::PressureMslp &&
            bMode != BaselineMode::WindLogRatio) {
            return {};
        }
        return [&dynHistSeries, &services, bMode, fallbackElev = req.elevM](
                   double lat, double lon, int64_t ts,
                   double &outL1) -> bool {
            const DynamicalSample ds =
                DynamicalBaseline::interpolateSeries(dynHistSeries, ts);
            if (!ds.valid) return false;
            const double elev =
                services.elevation
                    ? services.elevation->sampleGlobal(lat, lon)
                    : fallbackElev;
            switch (bMode) {
            case BaselineMode::ChelsaTemp: {
                if (!ds.hasTemp) return false;
                const double baseT =
                    services.chelsa
                        ? services.chelsa->sampleAtTimestamp(lat, lon, ts, elev)
                        : ChelsaBaseline::fallbackTempC(lat, elev);
                outL1 = ds.tempC - baseT;
                return std::isfinite(outL1);
            }
            case BaselineMode::HumidityRh: {
                if (!ds.hasDewPoint) return false;
                const double baseTd =
                    services.humidity
                        ? services.humidity->sampleDewPointCAtTimestamp(
                              lat, lon, ts, elev)
                        : HumidityBaseline::fallbackDewPointC(lat, elev);
                outL1 = ds.dewPointC - baseTd;
                return std::isfinite(outL1);
            }
            case BaselineMode::PressureMslp: {
                if (!ds.hasPressure) return false;
                const double baseP =
                    PressureBaseline::baselineMslpHpa(lat, lon, ts);
                outL1 = ds.pressureMslpHpa - baseP;
                return std::isfinite(outL1);
            }
            case BaselineMode::WindLogRatio: {
                if (!ds.hasWind) return false;
                const double base10m =
                    services.wind
                        ? services.wind->sample10mAtTimestamp(lat, lon, ts,
                                                               elev)
                        : WindBaseline::fallbackWind10m(elev);
                outL1 = std::log((ds.windMs + WindBaseline::kLogRatioEpsMs) /
                                 (base10m + WindBaseline::kLogRatioEpsMs));
                return std::isfinite(outL1);
            }
            default:
                return false;
            }
        };
    };

    auto prepareVar = [&](WeatherVar var, BaselineMode bMode,
                          SpatioTemporalModel &outStm) {
        const L1OffsetCallback l1Cb = makeDynL1Callback(bMode);
        if (!req.useGroundSensors || !services.stationPool) {
            outStm = fitSpatioTemporalVar(
                {}, var, bMode,
                BaselineRefs{services.chelsa, services.wind, services.cloud,
                             services.pressure, services.humidity,
                             services.precip, services.elevation, false},
                req.startUtc, &siteVp,
                progress ? progress->cancelRequested : nullptr, req.latDeg,
                req.lonDeg, l1Cb);
            return;
        }
        std::vector<DataPoint> varPts;
        services.stationPool->extractHistoryCapableVariable(var, varPts);
        if (varPts.empty()) {
            services.stationPool->extractVariable(var, varPts);
        }
        std::vector<std::string> stnIds;
        const glm::dvec3 qUnit =
            kriging_math::latLonToUnitSphere(req.latDeg, req.lonDeg);
        std::vector<std::pair<double, size_t>> dists;
        dists.reserve(varPts.size());
        for (size_t i = 0; i < varPts.size(); ++i) {
            if (varPts[i].stationId.empty()) continue;
            const double d = kriging_math::chordalDistance(
                qUnit, kriging_math::latLonToUnitSphere(varPts[i].latDeg,
                                                        varPts[i].lonDeg));
            dists.emplace_back(d, i);
        }
        const size_t k = std::min<size_t>(24, dists.size());
        std::partial_sort(dists.begin(),
                          dists.begin() + static_cast<ptrdiff_t>(k),
                          dists.end());
        for (size_t i = 0; i < k; ++i) {
            stnIds.push_back(varPts[dists[i].second].stationId);
        }
        std::vector<DataPoint> histPts;
        if (!stnIds.empty() && !isCancelled(progress)) {
            services.stationPool->fetchHistory(
                stnIds, var, req.startUtc, req.endUtc, cacheDir, histPts,
                nullptr, progress ? progress->cancelRequested : nullptr);
        }
        BaselineRefs refs{services.chelsa,   services.wind,
                          services.cloud,    services.pressure,
                          services.humidity, services.precip,
                          services.elevation, false};
        outStm = fitSpatioTemporalVar(
            histPts, var, bMode, refs, req.startUtc, &siteVp,
            progress ? progress->cancelRequested : nullptr, req.latDeg,
            req.lonDeg, l1Cb);
    };

    SpatioTemporalModel solarStm, tempStm, windStm, pressStm, humStm,
        precipStm;

    if (req.includeSolar && !isCancelled(progress)) {
        prepareVar(WeatherVar::SolarGhi, BaselineMode::SolarClearSky,
                   solarStm);
    }
    if ((req.includeTemp || req.includeHumidity || req.includePressure) &&
        !isCancelled(progress)) {
        prepareVar(WeatherVar::Temperature, BaselineMode::ChelsaTemp,
                   tempStm);
    }
    if (req.includeWind && !isCancelled(progress)) {
        prepareVar(WeatherVar::WindSpeed, BaselineMode::WindLogRatio,
                   windStm);
    }
    if (req.includePressure && !isCancelled(progress)) {
        prepareVar(WeatherVar::Pressure, BaselineMode::PressureMslp,
                   pressStm);
    }
    if (req.includeHumidity && !isCancelled(progress)) {
        prepareVar(WeatherVar::Humidity, BaselineMode::HumidityRh, humStm);
    }
    if (req.includePrecip && !isCancelled(progress)) {
        prepareVar(WeatherVar::Precip, BaselineMode::Precipitation,
                   precipStm);
    }

    const double tempTdCorr =
        (req.includeHumidity)
            ? HumidityBaseline::estimateTempTdCorrelation(tempStm.samples,
                                                          humStm.samples)
            : 0.65;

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
    const auto &precipOccModel = precipStm.precipOccModel;
    const auto &occVp = precipStm.precipOccVp;
    const auto &occSamples = precipStm.precipOccSamples;
    const auto &precipRateModel = precipStm.model;
    const auto &precipVp = precipStm.vp;
    const auto &precipWetSamples = precipStm.samples;

    if (isCancelled(progress)) {
        outResult.cancelled = true;
        outResult.statusMessage = "Export cancelled";
        return false;
    }

    double exportElevM = req.elevM;
    HorizonProfile exportHp{};
    std::vector<double> horizonDeg36;
    if (services.elevation) {
        exportElevM =
            services.elevation->sampleDetailed(req.latDeg, req.lonDeg, 14);
    }
    if (req.includeSolar && services.elevation) {
        exportHp = computeHorizonProfile(req.latDeg, req.lonDeg,
                                         *services.elevation);
        horizonDeg36.reserve(HorizonProfile::kNumSectors);
        constexpr double kR2D = 180.0 / 3.14159265358979323846;
        for (double rad : exportHp.horizonElevRad) {
            horizonDeg36.push_back(rad * kR2D);
        }
    }

    const int64_t totalSteps =
        std::max<int64_t>(1, (req.endUtc - req.startUtc) / req.stepSec + 1);
    std::vector<UnifiedExportRow> uRows;
    uRows.reserve(static_cast<size_t>(totalSteps));

    const int64_t solarWinSec = static_cast<int64_t>(
        std::max(2.5 * solarVp.timeRangeHours * 3600.0, 6.0 * 3600.0));
    const int64_t tempWinSec = static_cast<int64_t>(
        std::max(2.5 * tempVp.timeRangeHours * 3600.0, 6.0 * 3600.0));
    std::vector<KrigingSample> winBuf;
    winBuf.reserve(256);

    const bool hasSolarSensors = !solarSamples.empty() && solarModel.isBuilt();
    const bool hasTempSensors = !tempSamples.empty() && tempModel.isBuilt();
    const bool hasWindSensors = !windSamples.empty() && windModel.isBuilt();
    const bool hasPressSensors = !pressSamples.empty() && pressModel.isBuilt();
    const bool hasHumSensors = !humSamples.empty() && humModel.isBuilt();
    const bool hasPrecipSensors = precipStm.hasSensors();
    const bool hasWetPrecipSensors =
        !precipWetSamples.empty() && precipRateModel.isBuilt();

    const int64_t nowSec = static_cast<int64_t>(std::time(nullptr));
    int64_t cloudHistStartUtc = 0;
    std::vector<CloudSample> cloudHistHourly;
    if ((req.includeSolar || req.includeClouds) && services.cloud &&
        req.startUtc <= req.endUtc) {
        services.cloud->fetchHistoricalSeries(req.latDeg, req.lonDeg,
                                              req.startUtc, req.endUtc,
                                              cloudHistStartUtc, cloudHistHourly);
    }
    auto sampleCloudAt = [&](int64_t t) -> CloudSample {
        if (!cloudHistHourly.empty()) {
            const int64_t maxOff =
                static_cast<int64_t>(cloudHistHourly.size() - 1) * 3600;
            if (t >= cloudHistStartUtc && t <= cloudHistStartUtc + maxOff) {
                const double hF =
                    static_cast<double>(t - cloudHistStartUtc) / 3600.0;
                const double hC = std::clamp(
                    hF, 0.0, static_cast<double>(cloudHistHourly.size() - 1));
                const size_t i0 = static_cast<size_t>(std::floor(hC));
                const size_t i1 = std::min(cloudHistHourly.size() - 1, i0 + 1);
                const double f = hC - static_cast<double>(i0);
                CloudSample cs;
                cs.total = cloudHistHourly[i0].total +
                           f * (cloudHistHourly[i1].total -
                                cloudHistHourly[i0].total);
                cs.low = cloudHistHourly[i0].low +
                         f * (cloudHistHourly[i1].low -
                              cloudHistHourly[i0].low);
                cs.mid = cloudHistHourly[i0].mid +
                         f * (cloudHistHourly[i1].mid -
                              cloudHistHourly[i0].mid);
                cs.high = cloudHistHourly[i0].high +
                          f * (cloudHistHourly[i1].high -
                               cloudHistHourly[i0].high);
                cs.valid = true;
                return cs;
            }
        }
        if (services.cloud && t >= nowSec - 24 * 3600 &&
            t <= nowSec + 48 * 3600) {
            return services.cloud->sample(req.latDeg, req.lonDeg, t);
        }
        return CloudSample{};
    };
    const bool usedCloudBaseline =
        !cloudHistHourly.empty() ||
        (services.cloud && services.cloud->hasGlobalData() &&
         req.endUtc >= nowSec - 24 * 3600);

    int64_t stepCount = 0;
    for (int64_t t = req.startUtc; t <= req.endUtc; t += req.stepSec) {
        if (isCancelled(progress)) break;
        UnifiedExportRow ur{};
        ur.timestampSec = t;

        const double baseT =
            services.chelsa
                ? services.chelsa->sampleAtTimestamp(req.latDeg, req.lonDeg, t,
                                                     exportElevM)
                : ChelsaBaseline::fallbackTempC(req.latDeg, exportElevM);

        if (req.includeSolar) {
            const SolarAngles sa = computeSolarAngles(req.latDeg, req.lonDeg, t);
            constexpr double kR2D = 180.0 / 3.14159265358979323846;
            ur.solarElevDeg = sa.elevRad * kR2D;
            ur.solarAzDeg = sa.azRad * kR2D;

            if (sa.elevRad > 0.0) {
                const CloudSample csCloud = sampleCloudAt(t);
                double baseKt = 1.0;
                double baseDiffFloor = 0.0;
                if (csCloud.valid) {
                    const double sinElev = std::sin(std::max(0.0, sa.elevRad));
                    const double albedo = estimateSurfaceAlbedo(
                        req.latDeg, exportElevM,
                        ChelsaBaseline::dayOfYearFromTimestamp(t), baseT);
                    const CloudTransmission ct = evaluateCloudTransmission(
                        csCloud.low, csCloud.mid, csCloud.high, sinElev,
                        albedo);
                    baseKt = ct.ktCloud;
                    baseDiffFloor = ct.diffuseFloor;
                }
                const ClearnessReconstruction baseRec =
                    reconstructSolarIrradiance(
                        req.latDeg, req.lonDeg, exportElevM, t, baseKt, 0.0,
                        exportHp, req.solarTerrainTilted, baseT, baseDiffFloor);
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
                        solarSamples.begin(), solarSamples.end(),
                        t - solarWinSec,
                        [](const KrigingSample &s, int64_t v) {
                            return s.timestampSec < v;
                        });
                    auto itHi = std::upper_bound(
                        itLo, solarSamples.end(), t + solarWinSec,
                        [](int64_t v, const KrigingSample &s) {
                            return v < s.timestampSec;
                        });
                    winBuf.assign(itLo, itHi);
                    if (!winBuf.empty()) {
                        rawKt = solarModel.querySpatioTemporal(
                            req.latDeg, req.lonDeg, exportElevM, t, winBuf);
                    } else {
                        rawKt.valid = true;
                        rawKt.mean = baseKt;
                        rawKt.stdDev = std::sqrt(
                            std::max(solarVp.sill + solarVp.nugget, 1e-4));
                        usingFallbackBaseline = true;
                    }
                }
                const ClearnessReconstruction rec = reconstructSolarIrradiance(
                    req.latDeg, req.lonDeg, exportElevM, t, rawKt.mean,
                    rawKt.stdDev, exportHp, req.solarTerrainTilted, baseT,
                    usingFallbackBaseline ? baseDiffFloor : 0.0);
                ur.solarPoaWm2 = rec.mean;
                ur.solarPoaStdWm2 = hasSolarSensors ? rec.stdDev : 0.0;
                ur.solarPoaCi95Low = hasSolarSensors ? rec.ci95Low : rec.mean;
                ur.solarPoaCi95High = hasSolarSensors ? rec.ci95High : rec.mean;
                ur.ghiWm2 = rec.ghiHoriz;
                ur.dniWm2 = rec.dni;
                ur.dhiWm2 = rec.dhi;
                ur.clearnessKt =
                    (rec.mean > 0.0) ? std::clamp(rawKt.mean, 0.0, 1.35) : 0.0;
                ur.ktStd =
                    (rec.mean > 0.0 && hasSolarSensors) ? rawKt.stdDev : 0.0;
                ur.beamVis = rec.beamVis;
                ur.albedo = rec.albedo;
                ur.solarNStations = hasSolarSensors ? rawKt.stationsUsed : 0;
                ur.solarNearestKm = hasSolarSensors ? rawKt.nearestKm : -1.0;
            } else {
                ur.solarNStations = 0;
                ur.solarNearestKm = -1.0;
            }
        }

        auto queryWindow = [&](const std::vector<KrigingSample> &samps,
                               const LocalKriging &mdl,
                               const VariogramParams &vpVar, int64_t winSec,
                               bool hasSens, double defaultMean) -> KrigingResult {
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
                res = mdl.querySpatioTemporal(req.latDeg, req.lonDeg,
                                              exportElevM, t, winBuf);
            } else {
                res.valid = true;
                res.mean = defaultMean;
                res.stdDev =
                    std::sqrt(std::max(vpVar.sill + vpVar.nugget, 1e-4));
            }
            return res;
        };

        const DynamicalSample dynAtT =
            !dynHistSeries.empty()
                ? DynamicalBaseline::interpolateSeries(dynHistSeries, t)
                : DynamicalSample{};

        double curTempC = baseT;
        double curTempStdC = 0.0;
        if (req.includeTemp || req.includeHumidity || req.includePressure) {
            const KrigingResult rawT = queryWindow(
                tempSamples, tempModel, tempVp, tempWinSec, hasTempSensors, 0.0);
            const double l1TempShift =
                (tempStm.l1Rho > 0.0 && dynAtT.valid && dynAtT.hasTemp)
                    ? tempStm.l1Rho * (dynAtT.tempC - baseT)
                    : 0.0;
            curTempC = rawT.mean + baseT + l1TempShift;
            curTempStdC = hasTempSensors ? rawT.stdDev : 0.0;
            if (req.includeTemp) {
                ur.tempBaselineC = baseT + l1TempShift;
                ur.tempC = curTempC;
                ur.tempStdC = curTempStdC;
                ur.tempCi95Low = ur.tempC - 1.96 * ur.tempStdC;
                ur.tempCi95High = ur.tempC + 1.96 * ur.tempStdC;
                ur.tempNStations = hasTempSensors ? rawT.stationsUsed : 0;
                ur.tempNearestKm = hasTempSensors ? rawT.nearestKm : -1.0;
            }
        }

        if (req.includeWind) {
            const double base10m =
                services.wind
                    ? services.wind->sample10mAtTimestamp(req.latDeg, req.lonDeg,
                                                          t, exportElevM)
                    : WindBaseline::fallbackWind10m(exportElevM);
            const KrigingResult rawW = queryWindow(
                windSamples, windModel, windVp,
                static_cast<int64_t>(
                    std::max(2.5 * windVp.timeRangeHours * 3600.0, 6.0 * 3600.0)),
                hasWindSensors, 0.0);
            const double l1WindShift =
                (windStm.l1Rho > 0.0 && dynAtT.valid && dynAtT.hasWind)
                    ? windStm.l1Rho *
                          std::log((dynAtT.windMs + WindBaseline::kLogRatioEpsMs) /
                                   (base10m + WindBaseline::kLogRatioEpsMs))
                    : 0.0;
            const WindReconstruction wRec = WindBaseline::fromLogRatio(
                rawW.mean + l1WindShift, rawW.stdDev, base10m, base10m, false);
            ur.windBaselineMs = base10m;
            ur.windMs = wRec.mean;
            ur.windStdMs = hasWindSensors ? wRec.stdDev : 0.0;
            ur.windCi95Low = hasWindSensors ? wRec.ci95Low : wRec.mean;
            ur.windCi95High = hasWindSensors ? wRec.ci95High : wRec.mean;
            ur.windNStations = hasWindSensors ? rawW.stationsUsed : 0;
            ur.windNearestKm = hasWindSensors ? rawW.nearestKm : -1.0;
        }

        if (req.includePressure) {
            const KrigingResult rawP = queryWindow(
                pressSamples, pressModel, pressVp,
                static_cast<int64_t>(std::max(
                    2.5 * pressVp.timeRangeHours * 3600.0, 12.0 * 3600.0)),
                hasPressSensors, 0.0);
            const double baseP =
                PressureBaseline::baselineMslpHpa(req.latDeg, req.lonDeg, t);
            const double l1PressShift =
                (pressStm.l1Rho > 0.0 && dynAtT.valid && dynAtT.hasPressure)
                    ? pressStm.l1Rho * (dynAtT.pressureMslpHpa - baseP)
                    : 0.0;
            const PressureReconstruction pRec = PressureBaseline::reconstruct(
                rawP.mean + l1PressShift, rawP.stdDev, req.latDeg, req.lonDeg,
                exportElevM, t, curTempC, 50.0);
            ur.pressureBaselineHpa = baseP + l1PressShift;
            ur.pressureMslpHpa = pRec.mslpHpa;
            ur.pressureStationHpa = pRec.stationHpa;
            ur.pressureStdHpa = hasPressSensors ? pRec.mslpStdHpa : 0.0;
            ur.pressureCi95Low =
                hasPressSensors ? pRec.mslpCi95Low : pRec.mslpHpa;
            ur.pressureCi95High =
                hasPressSensors ? pRec.mslpCi95High : pRec.mslpHpa;
            ur.pressureNStations = hasPressSensors ? rawP.stationsUsed : 0;
            ur.pressureNearestKm = hasPressSensors ? rawP.nearestKm : -1.0;
        }

        if (req.includeHumidity) {
            const double baseRh =
                services.humidity
                    ? services.humidity->sampleRhPct(
                          req.latDeg, req.lonDeg,
                          ChelsaBaseline::dayOfYearFromTimestamp(t))
                    : HumidityBaseline::fallbackRhPct(req.latDeg);
            const double baseTd =
                services.humidity
                    ? services.humidity->sampleDewPointCAtTimestamp(
                          req.latDeg, req.lonDeg, t, exportElevM)
                    : HumidityBaseline::fallbackDewPointC(req.latDeg,
                                                          exportElevM);
            const KrigingResult rawH = queryWindow(
                humSamples, humModel, humVp,
                static_cast<int64_t>(
                    std::max(2.5 * humVp.timeRangeHours * 3600.0, 8.0 * 3600.0)),
                hasHumSensors, 0.0);
            const double l1TdShift =
                (humStm.l1Rho > 0.0 && dynAtT.valid && dynAtT.hasDewPoint)
                    ? humStm.l1Rho * (dynAtT.dewPointC - baseTd)
                    : 0.0;
            const HumidityReconstruction hRec =
                HumidityBaseline::reconstructCorrelated(
                    curTempC, curTempStdC, baseTd + l1TdShift + rawH.mean,
                    rawH.stdDev, tempTdCorr);
            ur.humidityBaselineRh = baseRh;
            ur.rhPct = hRec.rhPct;
            ur.rhStdPct = hasHumSensors ? hRec.rhStdPct : 0.0;
            ur.rhCi95Low = hasHumSensors ? hRec.ci95RhLow : hRec.rhPct;
            ur.rhCi95High = hasHumSensors ? hRec.ci95RhHigh : hRec.rhPct;
            ur.dewPointC = hRec.dewPointC;
            ur.vpdHpa = hRec.vpdHpa;
            ur.humidityNStations = hasHumSensors ? rawH.stationsUsed : 0;
            ur.humidityNearestKm = hasHumSensors ? rawH.nearestKm : -1.0;
        }

        if (req.includePrecip) {
            const double clim =
                services.precip
                    ? services.precip->sampleClimatologyAtTimestamp(
                          req.latDeg, req.lonDeg, t)
                    : PrecipBaseline::fallbackClimatologyMmH(req.latDeg);
            const double pClim = PrecipBaseline::climatologicalPop(clim);
            const double wetBase =
                PrecipBaseline::climatologicalWetRateMmH(clim);
            const KrigingResult rawOcc = queryWindow(
                occSamples, precipOccModel, occVp,
                static_cast<int64_t>(
                    std::max(2.5 * occVp.timeRangeHours * 3600.0, 6.0 * 3600.0)),
                hasPrecipSensors, 0.0);
            const KrigingResult rawR = queryWindow(
                precipWetSamples, precipRateModel, precipVp,
                static_cast<int64_t>(std::max(
                    2.5 * precipVp.timeRangeHours * 3600.0, 4.0 * 3600.0)),
                hasWetPrecipSensors, 0.0);
            const PrecipReconstruction rRec = PrecipBaseline::reconstructHurdle(
                rawOcc.mean, rawOcc.stdDev, pClim, rawR.mean, rawR.stdDev,
                wetBase);
            ur.precipBaselineMmH = clim;
            ur.precipMmH = rRec.expectedMmH;
            ur.precipStdMmH = hasPrecipSensors ? rRec.stdDevMmH : 0.0;
            ur.precipCi95Low =
                hasPrecipSensors ? rRec.ci95LowMmH : rRec.expectedMmH;
            ur.precipCi95High =
                hasPrecipSensors ? rRec.ci95HighMmH : rRec.expectedMmH;
            ur.precipPop = rRec.pop;
            ur.precipNStations = hasPrecipSensors ? rawOcc.stationsUsed : 0;
            ur.precipNearestKm = hasPrecipSensors ? rawOcc.nearestKm : -1.0;
        }

        if (req.includeClouds) {
            const CloudSample cs = sampleCloudAt(t);
            if (cs.valid) {
                ur.cloudTotalPct = cs.total * 100.0;
                ur.cloudLowPct = cs.low * 100.0;
                ur.cloudMidPct = cs.mid * 100.0;
                ur.cloudHighPct = cs.high * 100.0;
            } else {
                const double kNan = std::numeric_limits<double>::quiet_NaN();
                ur.cloudTotalPct = kNan;
                ur.cloudLowPct = kNan;
                ur.cloudMidPct = kNan;
                ur.cloudHighPct = kNan;
            }
        }

        uRows.push_back(ur);
        ++stepCount;
        if ((stepCount & 15) == 0 || stepCount == totalSteps) {
            reportProgress(progress,
                           0.50f + 0.48f * (static_cast<float>(stepCount) /
                                            static_cast<float>(totalSteps)),
                           "Evaluating site time series...");
        }
    }

    if (isCancelled(progress)) {
        outResult.cancelled = true;
        outResult.statusMessage = "Export cancelled";
        return false;
    }

    char baseStem[256];
    std::snprintf(baseStem, sizeof(baseStem), "site_%.3f_%.3f_%s_%s",
                  req.latDeg, req.lonDeg, req.startDate.c_str(),
                  req.endDate.c_str());
    const std::filesystem::path outDir(req.outDir.empty() ? "exports"
                                                          : req.outDir);
    const std::filesystem::path csvOutPath =
        outDir / (std::string(baseStem) + ".csv");
    const std::filesystem::path xlsxOutPath =
        outDir / (std::string(baseStem) + ".xlsx");
    const std::filesystem::path pdfOutPath =
        outDir / (std::string(baseStem) + "_report.pdf");

    UnifiedExportExtra extra{};
    extra.includeWind = req.includeWind;
    extra.includePressure = req.includePressure;
    extra.includeHumidity = req.includeHumidity;
    extra.includePrecip = req.includePrecip;
    extra.includeClouds = req.includeClouds;
    extra.timezone = req.timezone.empty() ? "UTC" : req.timezone;
    extra.stepSec = static_cast<int>(req.stepSec);
    extra.startDate = req.startDate;
    extra.endDate = req.endDate;
    {
        const std::time_t nowT = std::time(nullptr);
        std::tm tmG{};
        gmtime_r(&nowT, &tmG);
        char tbuf[32];
        std::snprintf(tbuf, sizeof(tbuf), "%04d-%02d-%02dT%02d:%02d:%02dZ",
                      tmG.tm_year + 1900, tmG.tm_mon + 1, tmG.tm_mday,
                      tmG.tm_hour, tmG.tm_min, tmG.tm_sec);
        extra.generatedUtc = tbuf;
    }
    if (hasWindSensors) {
        extra.windKernel = kernelNameStr(windVp.kernel);
        extra.windRangeKm = windVp.rangeKm;
        extra.windTimeRangeHours = windVp.timeRangeHours;
        extra.windNugget = windVp.nugget;
        extra.windSill = windVp.sill;
    }
    if (hasPressSensors) {
        extra.pressureKernel = kernelNameStr(pressVp.kernel);
        extra.pressureRangeKm = pressVp.rangeKm;
        extra.pressureTimeRangeHours = pressVp.timeRangeHours;
        extra.pressureNugget = pressVp.nugget;
        extra.pressureSill = pressVp.sill;
    }
    if (hasHumSensors) {
        extra.humidityKernel = kernelNameStr(humVp.kernel);
        extra.humidityRangeKm = humVp.rangeKm;
        extra.humidityTimeRangeHours = humVp.timeRangeHours;
        extra.humidityNugget = humVp.nugget;
        extra.humiditySill = humVp.sill;
    }
    if (hasPrecipSensors) {
        extra.precipKernel = kernelNameStr(precipVp.kernel);
        extra.precipRangeKm = precipVp.rangeKm;
        extra.precipTimeRangeHours = precipVp.timeRangeHours;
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
    auto appendAudit = [&](const SpatioTemporalModel &stm) {
        allStations.insert(allStations.end(), stm.stationAudit.begin(),
                           stm.stationAudit.end());
        allRejections.insert(allRejections.end(), stm.qcRejections.begin(),
                             stm.qcRejections.end());
    };
    if (req.includeSolar) appendAudit(solarStm);
    if (req.includeTemp || req.includeHumidity || req.includePressure) {
        appendAudit(tempStm);
    }
    if (req.includeWind) appendAudit(windStm);
    if (req.includePressure) appendAudit(pressStm);
    if (req.includeHumidity) appendAudit(humStm);
    if (req.includePrecip) appendAudit(precipStm);

    extra.auditStationsTotal = allStations.size();
    extra.auditQcRejectedTotal = allRejections.size();

    const std::filesystem::path auditOutPath =
        outDir / (std::string(baseStem) + "_audit.csv");

    const bool wrote = exportUnifiedSiteCsv(
        csvOutPath.string(), req.latDeg, req.lonDeg, exportElevM, exportHp.svf,
        horizonDeg36, req.includeSolar, req.includeTemp,
        hasSolarSensors || hasTempSensors || hasWindSensors ||
            hasPressSensors || hasHumSensors || hasPrecipSensors,
        hasSolarSensors ? kernelNameStr(solarVp.kernel) : "baseline_only",
        hasSolarSensors ? solarVp.rangeKm : 0.0,
        hasSolarSensors ? solarVp.timeRangeHours : 0.0,
        hasSolarSensors ? solarVp.nugget : 0.0,
        hasSolarSensors ? solarVp.sill : 0.0,
        hasTempSensors ? kernelNameStr(tempVp.kernel) : "baseline_only",
        hasTempSensors ? tempVp.rangeKm : 0.0,
        hasTempSensors ? tempVp.timeRangeHours : 0.0,
        hasTempSensors ? tempVp.nugget : 0.0,
        hasTempSensors ? tempVp.sill : 0.0, uRows,
        usedCloudBaseline ? "cloud_nwp" : "clear_sky", &extra);

    if (wrote) {
        exportSiteAuditCsv(auditOutPath, allStations, allRejections);
    }

    outResult.csvWritten = wrote;
    outResult.rowCount = uRows.size();
    outResult.csvPath = csvOutPath.string();
    outResult.xlsxPath = xlsxOutPath.string();
    outResult.pdfPath = pdfOutPath.string();

    bool pyOk = true;
    std::string pyErr;
    if (wrote && (req.exportXlsx || req.exportPdf)) {
        reportProgress(progress, 0.92f, "Generating Excel / PDF report...");
        const std::string pyBin =
            std::filesystem::exists(".venv/bin/python3") ? ".venv/bin/python3"
                                                         : "python3";
        std::vector<std::string> pyArgs{
            pyBin,
            req.reportScriptPath.empty() ? "scripts/build_export_report.py"
                                         : req.reportScriptPath,
            csvOutPath.string(),
            "--tz",
            extra.timezone,
        };
        if (req.exportXlsx) {
            pyArgs.push_back("--xlsx");
            pyArgs.push_back(xlsxOutPath.string());
        }
        if (req.exportPdf) {
            pyArgs.push_back("--pdf");
            pyArgs.push_back(pdfOutPath.string());
        }
        const auto pyRes = earth::runProcess(
            pyArgs, progress ? progress->cancelRequested : nullptr, 300);
        if (!pyRes.launched || pyRes.exitCode != 0) {
            pyOk = false;
            pyErr = pyRes.output;
        }
        if (!req.exportCsv) {
            std::error_code rmEc;
            std::filesystem::remove(csvOutPath, rmEc);
            outResult.csvPath.clear();
        }
    }

    outResult.reportOk = pyOk;
    if (wrote && pyOk) {
        outResult.ok = true;
        outResult.primaryOutputPath =
            req.exportPdf ? pdfOutPath.string()
                          : (req.exportXlsx ? xlsxOutPath.string()
                                            : csvOutPath.string());
        outResult.statusMessage = "Exported " + std::to_string(uRows.size()) +
                                  " rows -> " + outResult.primaryOutputPath;
        outResult.previewValues.reserve(uRows.size());
        for (const auto &r : uRows) {
            outResult.previewValues.push_back(static_cast<float>(
                req.includeSolar ? r.solarPoaWm2
                                 : (req.includeTemp ? r.tempC : r.windMs)));
        }
        outResult.previewLabel =
            req.includeSolar ? "Solar POA (W/m2)"
                             : (req.includeTemp ? "Temp (C)" : "Wind (m/s)");
        reportProgress(progress, 1.0f, outResult.statusMessage);
        return true;
    }

    if (!wrote) {
        outResult.statusMessage = "Failed to write " + csvOutPath.string();
    } else {
        outResult.primaryOutputPath = req.exportCsv ? csvOutPath.string() : "";
        outResult.statusMessage =
            "CSV written, but report failed: " + pyErr.substr(0, 180);
    }
    return false;
}

} // namespace earth::export_site
