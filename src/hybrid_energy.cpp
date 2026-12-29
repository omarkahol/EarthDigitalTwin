#include "hybrid_energy.hpp"

#include "solar_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <numbers>
#include <numeric>

namespace fs = std::filesystem;

namespace earth::energy {

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kDegToRad = kPi / 180.0;

std::string jsonEscape(const std::string &s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (char c : s) {
        switch (c) {
        case '"': out += "\\\""; break;
        case '\\': out += "\\\\"; break;
        case '\n': out += "\\n"; break;
        case '\r': out += "\\r"; break;
        case '\t': out += "\\t"; break;
        default: out += c; break;
        }
    }
    return out;
}

double computeStepPvAcKw(const vws::VwsTimestep &st, double latDeg,
                         double lonDeg, double svf,
                         const pv::PvSystemConfig &pvCfg, double sysFactor) {
    if (pvCfg.planes.empty()) return 0.0;
    const SolarAngles sa = computeSolarAngles(latDeg, lonDeg, st.timestampSec);
    const double elevDeg = sa.elevRad * (180.0 / kPi);
    if (elevDeg <= 0.0 || st.ghiWm2 <= 0.0) return 0.0;

    const double sinE = std::max(0.0871557, std::sin(sa.elevRad));
    const double azDeg = sa.azRad * (180.0 / kPi);
    const double noct = pvCfg.effectiveNoctC();
    const double uNoct = 800.0 / std::max(5.0, noct - 20.0);
    const double uEff = uNoct * (0.85 + 0.15 * std::max(0.0, st.wind10mMs));
    const double gamma = pvCfg.temp_coeff_pct_per_c / 100.0;

    double dcSumKw = 0.0;
    for (const auto &pl : pvCfg.planes) {
        const double tiltRad = pl.tilt_deg * kDegToRad;
        const double dAzRad = (azDeg - pl.azimuth_deg) * kDegToRad;
        const double cosI = std::max(
            0.0, std::sin(sa.elevRad) * std::cos(tiltRad) +
                     std::cos(sa.elevRad) * std::sin(tiltRad) * std::cos(dAzRad));
        const double beam = st.dniWm2 * cosI * st.beamVis;
        const double ai = std::clamp(st.dniWm2 / 1361.0, 0.0, 1.0);
        const double circum = st.dhiWm2 * ai * (cosI / sinE) * st.beamVis;
        const double iso =
            st.dhiWm2 * (1.0 - ai) * 0.5 * (1.0 + std::cos(tiltRad)) * svf;
        const double gnd =
            st.ghiWm2 * st.albedo * 0.5 * (1.0 - std::cos(tiltRad));
        const double iam =
            (cosI > 0.0)
                ? std::clamp(
                      1.0 - pvCfg.iam_b0 * (1.0 / std::max(cosI, 0.05) - 1.0),
                      0.0, 1.0)
                : 0.0;
        const double poaIam =
            std::max(0.0, (beam + circum) * iam + (iso + gnd) * 0.955);
        const double tCell = st.tempC + poaIam / uEff;
        const double tFact = std::max(0.1, 1.0 + gamma * (tCell - 25.0));
        const double lowLight =
            (poaIam < 200.0) ? (0.94 + 0.06 * (poaIam / 200.0)) : 1.0;
        dcSumKw +=
            pl.rated_kwp * (poaIam / 1000.0) * tFact * lowLight;
    }
    const double dcAfterSys = dcSumKw * sysFactor;
    const double invEff = std::max(0.0, pvCfg.inverter_eff_pct / 100.0);
    double acKw = dcAfterSys * invEff;
    if (pvCfg.inverter_ac_max_kw > 0.0 && acKw > pvCfg.inverter_ac_max_kw) {
        acKw = pvCfg.inverter_ac_max_kw;
    }
    return acKw;
}

} // namespace

double airDensityKgM3(double tempC, double pressureHpa) {
    const double tK = std::max(180.0, tempC + 273.15);
    const double pPa = std::max(10000.0, pressureHpa * 100.0);
    return pPa / (287.058 * tK);
}

double extrapolateWindToHub(double wind10mMs, double wind100mMs,
                            double hubHeightM) {
    const double u10 = std::max(0.0, wind10mMs);
    const double u100 = std::max(0.0, wind100mMs);
    const double h = std::max(2.0, hubHeightM);
    if (std::abs(h - 10.0) < 0.5) return u10;
    if (std::abs(h - 100.0) < 0.5) return u100;
    double alpha = 0.143;
    if (u10 > 0.2 && u100 > 0.2) {
        alpha = std::clamp(std::log(u100 / u10) / std::log(10.0), 0.05, 0.35);
    }
    return u10 * std::pow(h / 10.0, alpha);
}

double evaluateTurbinePowerKw(const WindTurbineConfig &cfg, double hubWindMs,
                              double rhoKgM3) {
    if (!cfg.enabled || cfg.ratedKw <= 0.0 || cfg.numTurbines <= 0) {
        return 0.0;
    }
    const double vEff =
        std::max(0.0, hubWindMs) * std::cbrt(std::max(0.2, rhoKgM3) / 1.225);
    if (vEff < cfg.cutInMs || vEff > cfg.cutOutMs) return 0.0;

    double kwPerTurbine = 0.0;
    if (!cfg.customPowerCurve.empty()) {
        const auto &pc = cfg.customPowerCurve;
        if (vEff <= pc.front().first) {
            kwPerTurbine = pc.front().second;
        } else if (vEff >= pc.back().first) {
            kwPerTurbine = pc.back().second;
        } else {
            for (size_t i = 1; i < pc.size(); ++i) {
                if (vEff <= pc[i].first) {
                    const double span =
                        std::max(1e-6, pc[i].first - pc[i - 1].first);
                    const double f = (vEff - pc[i - 1].first) / span;
                    kwPerTurbine =
                        pc[i - 1].second + f * (pc[i].second - pc[i - 1].second);
                    break;
                }
            }
        }
    } else {
        if (vEff >= cfg.ratedWindMs) {
            kwPerTurbine = cfg.ratedKw;
        } else {
            const double v3 = vEff * vEff * vEff;
            const double vi3 = cfg.cutInMs * cfg.cutInMs * cfg.cutInMs;
            const double vr3 =
                cfg.ratedWindMs * cfg.ratedWindMs * cfg.ratedWindMs;
            const double frac =
                std::clamp((v3 - vi3) / std::max(1e-6, vr3 - vi3), 0.0, 1.0);
            kwPerTurbine = cfg.ratedKw * frac;
        }
    }
    return std::max(0.0, kwPerTurbine) * static_cast<double>(cfg.numTurbines);
}

HybridAnalysisResult runHybridAnalysis(const vws::VwsSeries &series,
                                       const HybridSystemConfig &cfg) {
    HybridAnalysisResult res;
    res.provenance = series.provenance;

    const size_t N = series.steps.size();
    if (N == 0) return res;
    const double dt = std::max(0.05, series.stepHours);
    const double spanHours = static_cast<double>(N) * dt;

    // 1. Solar PV simulation
    std::vector<double> pvKw(N, 0.0);
    const double pvRatedKwp = cfg.pvConfig.totalRatedKwp();
    if (pvRatedKwp > 0.0 && !cfg.pvConfig.planes.empty()) {
        const pv::SiteData site = vws::toSiteData(series);
        pv::PvSystemConfig pvCfg = cfg.pvConfig;
        if (pvCfg.mc_samples < 1) pvCfg.mc_samples = 1;
        res.pvResult = pv::runPvAnalysis(site, pvCfg);
        res.pvNetKwh = res.pvResult.net_ac_kwh;

        const double sysFactor =
            std::clamp(1.0 - res.pvResult.config.system_loss_pct / 100.0, 0.0, 1.0);
        double rawSumKwh = 0.0;
        for (size_t i = 0; i < N; ++i) {
            pvKw[i] = computeStepPvAcKw(series.steps[i], series.latDeg,
                                        series.lonDeg, series.svf, pvCfg,
                                        sysFactor);
            rawSumKwh += pvKw[i] * dt;
        }
        // Normalize hourly shape to exact runPvAnalysis net_ac_kwh
        if (rawSumKwh > 1e-6 && res.pvNetKwh > 0.0) {
            const double scale = res.pvNetKwh / rawSumKwh;
            for (double &v : pvKw) v *= scale;
        } else {
            std::fill(pvKw.begin(), pvKw.end(), 0.0);
        }
    }

    // 2. Wind simulation
    std::vector<double> windKw(N, 0.0);
    const double windLossFactor =
        std::clamp(1.0 - cfg.wind.wakeLossPct / 100.0, 0.0, 1.0) *
        std::clamp(1.0 - cfg.wind.availLossPct / 100.0, 0.0, 1.0) *
        std::clamp(1.0 - cfg.wind.elecLossPct / 100.0, 0.0, 1.0);
    if (cfg.wind.enabled && cfg.wind.ratedKw > 0.0 && cfg.wind.numTurbines > 0) {
        res.windRatedKw =
            cfg.wind.ratedKw * static_cast<double>(cfg.wind.numTurbines);
        std::vector<double> hubWinds;
        hubWinds.reserve(N);
        for (size_t i = 0; i < N; ++i) {
            const auto &st = series.steps[i];
            const double uHub = extrapolateWindToHub(
                st.wind10mMs, st.wind100mMs, cfg.wind.hubHeightM);
            hubWinds.push_back(uHub);
            const double rho = airDensityKgM3(st.tempC, st.pressureHpa);
            const double grossKw = evaluateTurbinePowerKw(cfg.wind, uHub, rho);
            const double netKw = grossKw * windLossFactor;
            windKw[i] = netKw;
            res.windGrossKwh += grossKw * dt;
            res.windNetKwh += netKw * dt;
        }
        const double meanW =
            std::accumulate(hubWinds.begin(), hubWinds.end(), 0.0) /
            static_cast<double>(N);
        res.windMeanHubMs = meanW;
        double ssW = 0.0;
        for (double w : hubWinds) ssW += (w - meanW) * (w - meanW);
        const double stdW =
            (N > 1) ? std::sqrt(ssW / static_cast<double>(N - 1)) : 0.0;
        if (meanW > 0.1 && stdW > 1e-4) {
            res.windWeibullK =
                std::clamp(std::pow(stdW / meanW, -1.086), 0.5, 10.0);
            res.windWeibullC =
                meanW / std::tgamma(1.0 + 1.0 / res.windWeibullK);
        }
        res.windSpecificYield =
            (res.windRatedKw > 0.0) ? (res.windNetKwh / res.windRatedKw) : 0.0;
        res.windCapacityFactorPct =
            (res.windRatedKw > 0.0 && spanHours > 0.0)
                ? (100.0 * res.windNetKwh / (res.windRatedKw * spanHours))
                : 0.0;
    }

    // 3. Hourly PV + Wind correlation
    if (pvRatedKwp > 0.0 && res.windRatedKw > 0.0 && N > 2) {
        const double meanPv =
            std::accumulate(pvKw.begin(), pvKw.end(), 0.0) / static_cast<double>(N);
        const double meanWn =
            std::accumulate(windKw.begin(), windKw.end(), 0.0) / static_cast<double>(N);
        double num = 0.0, dp2 = 0.0, dw2 = 0.0;
        for (size_t i = 0; i < N; ++i) {
            const double dp = pvKw[i] - meanPv;
            const double dw = windKw[i] - meanWn;
            num += dp * dw;
            dp2 += dp * dp;
            dw2 += dw * dw;
        }
        const double den = std::sqrt(dp2 * dw2);
        res.pvWindHourlyCorrelation = (den > 1e-12) ? (num / den) : 0.0;
    }

    // 4. Joint PV + Wind + BESS + Grid-Connection Cap dispatch
    const auto &ec = cfg.pvConfig.economics;
    const auto &bat = ec.battery;
    const double capKwh = std::max(0.0, bat.capacity_kwh);
    const double dodFrac = std::clamp(bat.dod_pct / 100.0, 0.1, 1.0);
    const double maxSocKwh = capKwh;
    const double minSocKwh = capKwh * (1.0 - dodFrac);
    const double etaOneWay =
        std::sqrt(std::clamp(bat.round_trip_eff_pct / 100.0, 0.1, 1.0));
    const double maxBattKw =
        (capKwh > 0.0)
            ? ((bat.max_power_kw > 0.0) ? bat.max_power_kw : (0.5 * capKwh))
            : 0.0;
    double socKwh = minSocKwh;

    // Load profile (kW per step)
    std::vector<double> loadKw(N, 0.0);
    if (ec.load.enabled && ec.load.annual_kwh > 0.0) {
        const double totalWeights = std::accumulate(
            ec.load.hourly_weights.begin(), ec.load.hourly_weights.end(), 0.0);
        const double normW = (totalWeights > 0.0) ? totalWeights : 1.0;
        const double dailyAvgKwh = ec.load.annual_kwh / 365.25;
        for (size_t i = 0; i < N; ++i) {
            std::time_t tt = static_cast<std::time_t>(series.steps[i].timestampSec);
            std::tm utc{};
#if defined(_WIN32)
            gmtime_s(&utc, &tt);
#else
            gmtime_r(&tt, &utc);
#endif
            const int hr = std::clamp(utc.tm_hour, 0, 23);
            const double stepKwh =
                dailyAvgKwh * (ec.load.hourly_weights[static_cast<size_t>(hr)] / normW) * dt;
            loadKw[i] = stepKwh / dt;
        }
    }

    const double gridCapKw = cfg.gridConnectionKw;
    for (size_t i = 0; i < N; ++i) {
        const double genKw = pvKw[i] + windKw[i];
        const double ldKw = loadKw[i];
        res.totalGenKwh += genKw * dt;
        res.totalLoadKwh += ldKw * dt;

        const double directKw = std::min(genKw, ldKw);
        res.directLoadServedKwh += directKw * dt;
        const double surplusKw = genKw - directKw;
        const double deficitKw = ldKw - directKw;

        if (surplusKw > 0.0) {
            double remSurplusKwh = surplusKw * dt;
            double chgGridKwh = 0.0;

            // Prioritize capturing surplus above grid cap if enabled
            if (gridCapKw > 0.0 && cfg.enableBessCurtailmentCapture &&
                capKwh > 0.0) {
                const double excessAboveCapKwh =
                    std::max(0.0, remSurplusKwh - gridCapKw * dt);
                if (excessAboveCapKwh > 0.0) {
                    const double headRoomKwh =
                        std::max(0.0, maxSocKwh - socKwh);
                    const double maxAcceptKwh = std::min(
                        maxBattKw * dt, headRoomKwh / etaOneWay);
                    const double c1 = std::min(excessAboveCapKwh, maxAcceptKwh);
                    socKwh += c1 * etaOneWay;
                    chgGridKwh += c1;
                    res.battLossesKwh += c1 * (1.0 - etaOneWay);
                    remSurplusKwh -= c1;
                }
            }

            // Charge remaining surplus for load-shifting if load > 0
            if (capKwh > 0.0 && ec.load.enabled && remSurplusKwh > 0.0) {
                const double headRoomKwh = std::max(0.0, maxSocKwh - socKwh);
                const double maxAcceptKwh = std::min(
                    std::max(0.0, maxBattKw * dt - chgGridKwh),
                    headRoomKwh / etaOneWay);
                const double c2 = std::min(remSurplusKwh, maxAcceptKwh);
                socKwh += c2 * etaOneWay;
                chgGridKwh += c2;
                res.battLossesKwh += c2 * (1.0 - etaOneWay);
                remSurplusKwh -= c2;
            }
            res.battChargeKwh += chgGridKwh;

            if (gridCapKw > 0.0) {
                const double expKwh = std::min(remSurplusKwh, gridCapKw * dt);
                res.gridExportKwh += expKwh;
                res.curtailedKwh += (remSurplusKwh - expKwh);
            } else {
                res.gridExportKwh += remSurplusKwh;
            }
        } else if (deficitKw > 0.0) {
            double remDeficitKwh = deficitKw * dt;
            if (capKwh > 0.0) {
                const double availSocKwh = std::max(0.0, socKwh - minSocKwh);
                const double maxDeliverKwh =
                    std::min(maxBattKw * dt, availSocKwh * etaOneWay);
                const double d = std::min(remDeficitKwh, maxDeliverKwh);
                const double socDrawn = d / etaOneWay;
                socKwh -= socDrawn;
                res.battDischargeKwh += d;
                res.battLossesKwh += (socDrawn - d);
                remDeficitKwh -= d;
            }
            res.gridImportKwh += remDeficitKwh;
        }
    }

    if (res.totalGenKwh > 0.0) {
        res.curtailmentPct = 100.0 * res.curtailedKwh / res.totalGenKwh;
        res.selfConsumptionPct =
            100.0 * (res.directLoadServedKwh + res.battChargeKwh) /
            res.totalGenKwh;
    }
    if (res.totalLoadKwh > 0.0) {
        res.autarkyPct =
            100.0 * (res.directLoadServedKwh + res.battDischargeKwh) /
            res.totalLoadKwh;
    }
    const double totalRatedKw = pvRatedKwp + res.windRatedKw;
    if (totalRatedKw > 0.0 && spanHours > 0.0) {
        const double deliveredKwh = res.totalGenKwh - res.curtailedKwh;
        res.hybridCapacityFactorPct =
            100.0 * deliveredKwh / (totalRatedKw * spanHours);
    }

    // 5. Hybrid Economics (0% default tax credit)
    const double pvCapex = pvRatedKwp * ec.installed_cost_eur_per_kwp;
    const double windCapex = res.windRatedKw * cfg.wind.capexEurPerKw;
    const double battCapex = capKwh * bat.cost_eur_per_kwh;
    const double grossCapex = pvCapex + windCapex + battCapex;
    res.totalCapexEur =
        grossCapex * std::max(0.0, 1.0 - ec.subsidy_pct / 100.0);
    res.annualOmEur = pvRatedKwp * ec.om_eur_per_kwp_yr +
                      res.windRatedKw * cfg.wind.omEurPerKwYr;

    const double yearsSpanned = std::max(1.0 / 365.25, spanHours / (24.0 * 365.25));
    const double annFactor = 1.0 / yearsSpanned;
    const double annLoadServed =
        (res.directLoadServedKwh + res.battDischargeKwh) * annFactor;
    const double annExport = res.gridExportKwh * annFactor;
    const double annDelivered =
        (res.totalGenKwh - res.curtailedKwh) * annFactor;

    res.annualSavingsEur =
        annLoadServed * ec.electricity_price_eur_per_kwh +
        (ec.export_enabled ? annExport * ec.feed_in_tariff_eur_per_kwh : 0.0) -
        res.annualOmEur;

    const double r = std::max(0.001, ec.discount_rate_pct / 100.0);
    const int lifeYrs = std::max(1, cfg.pvConfig.lifetime_years);
    double pvAnnuity = 0.0;
    for (int y = 1; y <= lifeYrs; ++y) {
        pvAnnuity += 1.0 / std::pow(1.0 + r, y);
    }
    res.npvEur = -res.totalCapexEur + res.annualSavingsEur * pvAnnuity;
    res.simplePaybackYears = (res.annualSavingsEur > 1.0)
                                 ? (res.totalCapexEur / res.annualSavingsEur)
                                 : 0.0;
    const double totalLifeKwh = annDelivered * pvAnnuity;
    const double totalLifeCost = res.totalCapexEur + res.annualOmEur * pvAnnuity;
    res.lcoeEurPerKwh =
        (totalLifeKwh > 1.0) ? (totalLifeCost / totalLifeKwh) : 0.0;

    return res;
}

bool writeHybridJson(const std::string &path, const HybridAnalysisResult &res,
                     std::string *err) {
    std::error_code ec;
    const fs::path p(path);
    if (p.has_parent_path()) {
        fs::create_directories(p.parent_path(), ec);
    }
    std::ofstream os(path);
    if (!os) {
        if (err) *err = "Cannot open hybrid JSON path: " + path;
        return false;
    }
    os << "{\n";
    os << "  \"schema_version\": 2,\n";
    os << "  \"provenance\": {\n";
    os << "    \"archive_source\": \"" << jsonEscape(res.provenance.archiveSource) << "\",\n";
    os << "    \"archive_start_year\": " << res.provenance.archiveStartYear << ",\n";
    os << "    \"archive_end_year\": " << res.provenance.archiveEndYear << ",\n";
    os << "    \"missing_ghi_hours\": " << res.provenance.missingGhiHours << ",\n";
    os << "    \"dem_source\": \"" << jsonEscape(res.provenance.demSource) << "\",\n";
    os << "    \"climatology_source\": \"" << jsonEscape(res.provenance.climatologySource) << "\",\n";
    os << "    \"attributions\": [";
    for (size_t i = 0; i < res.provenance.attributions.size(); ++i) {
        if (i > 0) os << ", ";
        os << "\"" << jsonEscape(res.provenance.attributions[i]) << "\"";
    }
    os << "]\n  },\n";
    os << "  \"pv\": {\n";
    os << "    \"rated_kwp\": " << res.pvResult.config.totalRatedKwp() << ",\n";
    os << "    \"net_ac_kwh\": " << res.pvNetKwh << ",\n";
    os << "    \"specific_yield_p50\": " << res.pvResult.specific_yield_p50 << ",\n";
    os << "    \"kwh_p50\": " << res.pvResult.kwh_p50 << ",\n";
    os << "    \"kwh_p90\": " << res.pvResult.kwh_p90 << "\n";
    os << "  },\n";
    os << "  \"wind\": {\n";
    os << "    \"rated_kw\": " << res.windRatedKw << ",\n";
    os << "    \"mean_hub_ms\": " << res.windMeanHubMs << ",\n";
    os << "    \"weibull_k\": " << res.windWeibullK << ",\n";
    os << "    \"weibull_c\": " << res.windWeibullC << ",\n";
    os << "    \"gross_kwh\": " << res.windGrossKwh << ",\n";
    os << "    \"net_kwh\": " << res.windNetKwh << ",\n";
    os << "    \"capacity_factor_pct\": " << res.windCapacityFactorPct << ",\n";
    os << "    \"specific_yield\": " << res.windSpecificYield << "\n";
    os << "  },\n";
    os << "  \"hybrid_dispatch\": {\n";
    os << "    \"total_gen_kwh\": " << res.totalGenKwh << ",\n";
    os << "    \"total_load_kwh\": " << res.totalLoadKwh << ",\n";
    os << "    \"direct_load_served_kwh\": " << res.directLoadServedKwh << ",\n";
    os << "    \"batt_charge_kwh\": " << res.battChargeKwh << ",\n";
    os << "    \"batt_discharge_kwh\": " << res.battDischargeKwh << ",\n";
    os << "    \"batt_losses_kwh\": " << res.battLossesKwh << ",\n";
    os << "    \"grid_export_kwh\": " << res.gridExportKwh << ",\n";
    os << "    \"grid_import_kwh\": " << res.gridImportKwh << ",\n";
    os << "    \"curtailed_kwh\": " << res.curtailedKwh << ",\n";
    os << "    \"curtailment_pct\": " << res.curtailmentPct << ",\n";
    os << "    \"pv_wind_hourly_correlation\": " << res.pvWindHourlyCorrelation << ",\n";
    os << "    \"hybrid_capacity_factor_pct\": " << res.hybridCapacityFactorPct << ",\n";
    os << "    \"autarky_pct\": " << res.autarkyPct << ",\n";
    os << "    \"self_consumption_pct\": " << res.selfConsumptionPct << "\n";
    os << "  },\n";
    os << "  \"economics\": {\n";
    os << "    \"total_capex_eur\": " << res.totalCapexEur << ",\n";
    os << "    \"annual_om_eur\": " << res.annualOmEur << ",\n";
    os << "    \"annual_savings_eur\": " << res.annualSavingsEur << ",\n";
    os << "    \"lcoe_eur_per_kwh\": " << res.lcoeEurPerKwh << ",\n";
    os << "    \"npv_eur\": " << res.npvEur << ",\n";
    os << "    \"simple_payback_years\": " << res.simplePaybackYears << "\n";
    os << "  }\n";
    os << "}\n";
    return static_cast<bool>(os);
}

} // namespace earth::energy
