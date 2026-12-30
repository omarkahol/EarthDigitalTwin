#include "precip_baseline.hpp"

#include "chelsa_baseline.hpp"
#include "http_utils.hpp"
#include "mini_json.hpp"
#include "multifidelity.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <sstream>

namespace fs = std::filesystem;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDegToRad = kPi / 180.0;

// Mid-month day-of-year centers for Jan..Dec (1-indexed DOY).
constexpr double kMonthCenterDoy[12] = {
    15.5,  45.0,  74.5,  105.0, 135.5, 166.0,
    196.5, 227.5, 258.0, 288.5, 319.0, 349.5,
};

// Climatological average days per month (Feb = 28.25 for leap years).
constexpr double kDaysInMonth[12] = {
    31.0, 28.25, 31.0, 30.0, 31.0, 30.0,
    31.0, 31.0,  30.0, 31.0, 30.0, 31.0,
};

constexpr int kMetNoCacheTtlSec = 3600;
constexpr int64_t kMetNoMaxStaleSec = 12 * 3600;

int64_t parseIsoHourUtc(const std::string &iso) {
    if (iso.size() < 13) return 0;
    std::tm tm{};
    int y = 0, m = 0, d = 0, h = 0;
    if (std::sscanf(iso.c_str(), "%d-%d-%dT%d", &y, &m, &d, &h) != 4) {
        return 0;
    }
    tm.tm_year = y - 1900;
    tm.tm_mon = m - 1;
    tm.tm_mday = d;
    tm.tm_hour = h;
    tm.tm_min = 0;
    tm.tm_sec = 0;
    return static_cast<int64_t>(timegm(&tm));
}

bool parseMetNoPoint(const std::string &body, int64_t &outStartHour,
                     int &outNumHours, std::vector<float> &outRate,
                     std::vector<float> &outPop) {
    mini_json::JsonValue root;
    if (!mini_json::parseJson(body, root) || !root.isObject()) return false;
    const auto *props = root.field("properties");
    if (!props || !props->isObject()) return false;
    const auto *tsVal = props->field("timeseries");
    if (!tsVal || !tsVal->isArray()) return false;
    const auto *tsArr = tsVal->asArray();
    if (!tsArr || tsArr->empty()) return false;

    std::vector<std::pair<int64_t, std::pair<float, float>>> entries;
    entries.reserve(std::min<size_t>(tsArr->size(), 48));

    for (const auto &item : *tsArr) {
        if (!item.isObject()) continue;
        const auto *timeField = item.field("time");
        const auto *dataField = item.field("data");
        if (!timeField || !dataField || !dataField->isObject()) continue;

        const int64_t hourTs = parseIsoHourUtc(timeField->asString());
        if (hourTs <= 0) continue;

        const auto *next1h = dataField->field("next_1_hours");
        if (!next1h || !next1h->isObject()) continue;
        const auto *details = next1h->field("details");
        if (!details || !details->isObject()) continue;

        const auto *amtNode = details->field("precipitation_amount");
        if (!amtNode || amtNode->isNull()) continue;
        const double amt = std::clamp(
            amtNode->asDouble(0.0), 0.0, PrecipBaseline::kMaxPhysicalRateMmH);

        double pop = 0.0;
        if (const auto *popNode =
                details->field("probability_of_precipitation");
            popNode && !popNode->isNull()) {
            pop = std::clamp(popNode->asDouble(0.0) * 0.01, 0.0, 1.0);
        } else {
            // Smooth fallback when PoP is omitted: saturating curve in rate
            pop = std::clamp(1.0 - std::exp(-amt / 0.35), 0.0, 1.0);
        }

        entries.push_back(
            {hourTs, {static_cast<float>(amt), static_cast<float>(pop)}});
        if (entries.size() >= 48) break;
    }

    if (entries.empty()) return false;
    outStartHour = entries.front().first;
    outNumHours = static_cast<int>(entries.size());
    outRate.resize(entries.size());
    outPop.resize(entries.size());
    for (size_t i = 0; i < entries.size(); ++i) {
        outRate[i] = entries[i].second.first;
        outPop[i] = entries[i].second.second;
    }
    return true;
}

} // namespace

// ============================================================================
// MetNoPrecipSource
// ============================================================================

MetNoPrecipSource::MetNoPrecipSource(std::string cacheDir,
                                     std::string userAgent)
    : cacheDir_(std::move(cacheDir)), userAgent_(std::move(userAgent)) {}

void MetNoPrecipSource::clearPatch() {
    std::lock_guard<std::mutex> lock(mutex_);
    patch_.reset();
    status_ = "MET Norway L1 precip: cleared";
}

void MetNoPrecipSource::setSyntheticPatch(
    double minLat, double maxLat, double minLon, double maxLon, int nx, int ny,
    int64_t startHourUtc, int numHours, std::vector<float> rateMmH,
    std::vector<float> pop) {
    if (nx < 2 || ny < 2 || numHours <= 0) return;
    const size_t expected =
        static_cast<size_t>(numHours) * static_cast<size_t>(ny) *
        static_cast<size_t>(nx);
    if (rateMmH.size() != expected || pop.size() != expected) return;

    auto p = std::make_shared<LocalPatch>();
    p->minLat = std::min(minLat, maxLat);
    p->maxLat = std::max(minLat, maxLat);
    p->minLon = std::min(minLon, maxLon);
    p->maxLon = std::max(minLon, maxLon);
    p->nx = nx;
    p->ny = ny;
    p->startHourUtc = startHourUtc;
    p->fetchedAtSec = static_cast<int64_t>(std::time(nullptr));
    p->numHours = numHours;
    p->rateMmH = std::move(rateMmH);
    p->pop = std::move(pop);
    p->valid = true;

    std::lock_guard<std::mutex> lock(mutex_);
    patch_ = std::move(p);
    status_ = "MET Norway L1 precip: synthetic patch active";
}

bool MetNoPrecipSource::refreshLocalPatchSync(double minLat, double maxLat,
                                              double minLon, double maxLon) {
    const double loLat = std::clamp(std::min(minLat, maxLat), -85.0, 85.0);
    const double hiLat = std::clamp(std::max(minLat, maxLat), -85.0, 85.0);
    const double loLon = std::clamp(std::min(minLon, maxLon), -180.0, 180.0);
    const double hiLon = std::clamp(std::max(minLon, maxLon), -180.0, 180.0);
    if (hiLat - loLat < 1e-4 || hiLon - loLon < 1e-4) return false;

    const int64_t nowSec = static_cast<int64_t>(std::time(nullptr));
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (patch_ && patch_->valid &&
            (nowSec - patch_->fetchedAtSec) < kMetNoCacheTtlSec &&
            loLat >= patch_->minLat - 1e-6 && hiLat <= patch_->maxLat + 1e-6 &&
            loLon >= patch_->minLon - 1e-6 && hiLon <= patch_->maxLon + 1e-6) {
            return true;
        }
    }

    std::error_code ec;
    fs::create_directories(cacheDir_, ec);

    constexpr int nx = kPatchDim;
    constexpr int ny = kPatchDim;
    int64_t commonStartHour = 0;
    int commonNumHours = 0;
    std::vector<float> gridRate;
    std::vector<float> gridPop;
    int validPts = 0;

    for (int iy = 0; iy < ny; ++iy) {
        const double ty = static_cast<double>(iy) / static_cast<double>(ny - 1);
        const double lat = loLat + ty * (hiLat - loLat);
        for (int ix = 0; ix < nx; ++ix) {
            if (http_utils::isShuttingDown()) return false;
            const double tx =
                static_cast<double>(ix) / static_cast<double>(nx - 1);
            const double lon = loLon + tx * (hiLon - loLon);

            // Round to 0.05 deg for clean disk-cache reuse (~5 km)
            char urlBuf[256];
            std::snprintf(
                urlBuf, sizeof(urlBuf),
                "https://api.met.no/weatherapi/locationforecast/2.0/"
                "complete?lat=%.2f&lon=%.2f",
                lat, lon);
            char keyBuf[96];
            std::snprintf(keyBuf, sizeof(keyBuf), "metno_%.2f_%.2f.json", lat,
                          lon);
            const std::string cpath = (fs::path(cacheDir_) / keyBuf).string();

            std::string body;
            if (!http_utils::httpGetCached(urlBuf, cpath, kMetNoCacheTtlSec,
                                           body, 12L)) {
                continue;
            }

            int64_t ptStart = 0;
            int ptHours = 0;
            std::vector<float> ptRate;
            std::vector<float> ptPop;
            if (!parseMetNoPoint(body, ptStart, ptHours, ptRate, ptPop)) {
                continue;
            }

            if (commonNumHours == 0) {
                commonStartHour = ptStart;
                commonNumHours = ptHours;
                const size_t total = static_cast<size_t>(commonNumHours) *
                                     static_cast<size_t>(ny) *
                                     static_cast<size_t>(nx);
                gridRate.assign(total, 0.0f);
                gridPop.assign(total, 0.0f);
            }

            const size_t stride = static_cast<size_t>(ny * nx);
            const size_t cellIdx = static_cast<size_t>(iy * nx + ix);
            for (int h = 0; h < commonNumHours; ++h) {
                const int64_t targetTs =
                    commonStartHour + static_cast<int64_t>(h) * 3600;
                const int64_t offsetH = (targetTs - ptStart) / 3600;
                const int srcH = static_cast<int>(
                    std::clamp<int64_t>(offsetH, 0, ptHours - 1));
                gridRate[static_cast<size_t>(h) * stride + cellIdx] =
                    ptRate[static_cast<size_t>(srcH)];
                gridPop[static_cast<size_t>(h) * stride + cellIdx] =
                    ptPop[static_cast<size_t>(srcH)];
            }
            ++validPts;
        }
    }

    if (validPts < (nx * ny) / 2 || commonNumHours <= 0) {
        std::lock_guard<std::mutex> lock(mutex_);
        status_ = "MET Norway L1 precip: offline/incomplete";
        return false;
    }

    auto p = std::make_shared<LocalPatch>();
    p->minLat = loLat;
    p->maxLat = hiLat;
    p->minLon = loLon;
    p->maxLon = hiLon;
    p->nx = nx;
    p->ny = ny;
    p->startHourUtc = commonStartHour;
    p->fetchedAtSec = nowSec;
    p->numHours = commonNumHours;
    p->rateMmH = std::move(gridRate);
    p->pop = std::move(gridPop);
    p->valid = true;

    std::lock_guard<std::mutex> lock(mutex_);
    patch_ = std::move(p);
    status_ = "MET Norway L1 precip (CC BY 4.0, " + std::to_string(validPts) +
              "/" + std::to_string(nx * ny) + " pts)";
    return true;
}

PrecipL1Sample MetNoPrecipSource::sample(double latDeg, double lonDeg,
                                         int64_t timestampSec) const {
    PrecipL1Sample out{};
    std::shared_ptr<const LocalPatch> p;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        p = patch_;
    }
    if (!p || !p->valid || p->nx < 2 || p->ny < 2 || p->numHours <= 0) {
        return out;
    }

    if (latDeg < p->minLat || latDeg > p->maxLat || lonDeg < p->minLon ||
        lonDeg > p->maxLon) {
        return out;
    }

    const int64_t endHourUtc =
        p->startHourUtc + static_cast<int64_t>(p->numHours - 1) * 3600;
    int64_t outsideSec = 0;
    if (timestampSec < p->startHourUtc) {
        outsideSec = p->startHourUtc - timestampSec;
    } else if (timestampSec > endHourUtc) {
        outsideSec = timestampSec - endHourUtc;
    }
    if (outsideSec > kMetNoMaxStaleSec) {
        return out;
    }

    const double latSpan = std::max(1e-9, p->maxLat - p->minLat);
    const double lonSpan = std::max(1e-9, p->maxLon - p->minLon);
    const double u = std::clamp((lonDeg - p->minLon) / lonSpan, 0.0, 1.0);
    const double v = std::clamp((latDeg - p->minLat) / latSpan, 0.0, 1.0);

    const double fx = u * static_cast<double>(p->nx - 1);
    const double fy = v * static_cast<double>(p->ny - 1);
    const int x0 = std::clamp(static_cast<int>(std::floor(fx)), 0, p->nx - 1);
    const int x1 = std::min(p->nx - 1, x0 + 1);
    const int y0 = std::clamp(static_cast<int>(std::floor(fy)), 0, p->ny - 1);
    const int y1 = std::min(p->ny - 1, y0 + 1);
    const double tx = fx - static_cast<double>(x0);
    const double ty = fy - static_cast<double>(y0);

    const double hourF =
        static_cast<double>(timestampSec - p->startHourUtc) / 3600.0;
    const double hClamped =
        std::clamp(hourF, 0.0, static_cast<double>(p->numHours - 1));
    const int h0 = static_cast<int>(std::floor(hClamped));
    const int h1 = std::min(p->numHours - 1, h0 + 1);
    const double th = hClamped - static_cast<double>(h0);

    const size_t stride = static_cast<size_t>(p->ny * p->nx);
    auto sampleBilinear = [&](const std::vector<float> &buf, int hr) -> double {
        const size_t base = static_cast<size_t>(hr) * stride;
        const size_t r0 = base + static_cast<size_t>(y0 * p->nx);
        const size_t r1 = base + static_cast<size_t>(y1 * p->nx);
        const double v00 = buf[r0 + static_cast<size_t>(x0)];
        const double v10 = buf[r0 + static_cast<size_t>(x1)];
        const double v01 = buf[r1 + static_cast<size_t>(x0)];
        const double v11 = buf[r1 + static_cast<size_t>(x1)];
        const double top = v00 + tx * (v10 - v00);
        const double bot = v01 + tx * (v11 - v01);
        return top + ty * (bot - top);
    };

    const double r0 = sampleBilinear(p->rateMmH, h0);
    const double r1 = (h1 == h0) ? r0 : sampleBilinear(p->rateMmH, h1);
    const double p0 = sampleBilinear(p->pop, h0);
    const double p1 = (h1 == h0) ? p0 : sampleBilinear(p->pop, h1);

    // Smooth exponential staleness decay when outside forecast window
    constexpr double kDecayTauSec = 4.0 * 3600.0;
    const double staleExcess = std::max(0.0, static_cast<double>(outsideSec) - 3600.0);
    const double weight = std::exp(-staleExcess / kDecayTauSec);

    out.rateMmH = std::clamp(r0 + th * (r1 - r0), 0.0,
                             PrecipBaseline::kMaxPhysicalRateMmH);
    out.pop = std::clamp(p0 + th * (p1 - p0), 0.0, 1.0);
    out.weight = std::clamp(weight, 0.0, 1.0);
    out.timestampSec = timestampSec;
    out.valid = true;
    return out;
}

bool MetNoPrecipSource::hasValidPatch() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return patch_ && patch_->valid;
}

std::string MetNoPrecipSource::statusSummary() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return status_;
}

// ============================================================================
// PrecipBaseline
// ============================================================================

PrecipBaseline::PrecipBaseline(std::string cacheDir)
    : cacheDir_(std::move(cacheDir)) {
    for (auto &st : initState_) {
        st.store(0, std::memory_order_relaxed);
    }
}

std::string PrecipBaseline::monthUrl(int month1to12) {
    const int m = std::clamp(month1to12, 1, 12);
    std::ostringstream oss;
    oss << "https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/"
           "1981-2010/pr/CHELSA_pr_"
        << std::setw(2) << std::setfill('0') << m << "_1981-2010_V.2.1.tif";
    return oss.str();
}

double PrecipBaseline::fallbackClimatologyMmH(double latDeg) {
    // Zonal-mean climatological precipitation (mm/h):
    //  - Equatorial ITCZ peak (~0.24 mm/h ≈ 2100 mm/yr)
    //  - Subtropical dry belt around |lat| ~ 25° (~0.04 mm/h ≈ 350 mm/yr)
    //  - Midlatitude storm track around |lat| ~ 52° (~0.11 mm/h ≈ 960 mm/yr)
    //  - Polar dry cap (~0.025 mm/h ≈ 220 mm/yr)
    const double absLat = std::clamp(std::abs(latDeg), 0.0, 90.0);
    const double itcz = 0.215 * std::exp(-std::pow(absLat / 13.0, 2.0));
    const double storm = 0.085 * std::exp(-std::pow((absLat - 52.0) / 14.0, 2.0));
    const double base = 0.025;
    return std::clamp(base + itcz + storm, 0.01, 0.50);
}

double PrecipBaseline::climatologicalPop(double climMmH) {
    const double r = std::max(0.0, climMmH);
    return std::clamp(0.05 + 0.35 * (1.0 - std::exp(-r / 0.15)), 0.02, 0.55);
}

double PrecipBaseline::climatologicalWetRateMmH(double climMmH) {
    const double r = std::max(0.0, climMmH);
    const double p = climatologicalPop(r);
    return std::clamp(r / p, 0.15, 10.0);
}

double PrecipBaseline::orographicFactor(double windUMs, double windVMs,
                                        double dzDx, double dzDy,
                                        double subgridChelsaRatio) {
    if (!std::isfinite(windUMs) || !std::isfinite(windVMs) ||
        !std::isfinite(dzDx) || !std::isfinite(dzDy)) {
        return 1.0;
    }
    // Upslope vertical velocity w_oro = v . grad(z) (m/s).
    const double wOro = windUMs * dzDx + windVMs * dzDy;
    constexpr double kAlphaUp = 0.65;   // Windward condensation enhancement
    constexpr double kAlphaDown = 0.35; // Leeward foehn / rain-shadow drying
    const double logMod =
        std::clamp(kAlphaUp * std::max(0.0, wOro) -
                       kAlphaDown * std::max(0.0, -wOro),
                   -0.50, 0.90);
    const double chelsaMod =
        (std::isfinite(subgridChelsaRatio) && subgridChelsaRatio > 0.0)
            ? std::clamp(subgridChelsaRatio, 0.5, 2.0)
            : 1.0;
    return std::exp(logMod) * chelsaMod;
}

double PrecipBaseline::orographicFactorFromDem(
    double latDeg, double lonDeg, double windUMs, double windVMs,
    ElevationService &elevation, double stepMeters, uint8_t zoom,
    double subgridChelsaRatio) {
    const double clampedStep = std::clamp(stepMeters, 30.0, 5000.0);
    const double cosLat =
        std::max(0.15, std::cos(std::clamp(latDeg, -85.0, 85.0) * kDegToRad));
    const double dLat = clampedStep / 111320.0;
    const double dLon = clampedStep / (111320.0 * cosLat);

    const double zE = elevation.sampleDetailed(latDeg, lonDeg + dLon, zoom);
    const double zW = elevation.sampleDetailed(latDeg, lonDeg - dLon, zoom);
    const double zN = elevation.sampleDetailed(latDeg + dLat, lonDeg, zoom);
    const double zS = elevation.sampleDetailed(latDeg - dLat, lonDeg, zoom);

    const double dzDx = (zE - zW) / (2.0 * clampedStep);
    const double dzDy = (zN - zS) / (2.0 * clampedStep);
    return orographicFactor(windUMs, windVMs, dzDx, dzDy, subgridChelsaRatio);
}

double PrecipBaseline::toLogRatio(double rateMmH, double baseRateMmH,
                                  double eps) {
    const double safeEps = std::max(1e-4, eps);
    const double safeRate = std::max(0.0, rateMmH);
    const double safeBase = std::max(0.0, baseRateMmH);
    return std::log((safeRate + safeEps) / (safeBase + safeEps));
}

double PrecipBaseline::normalInvCdf(double p) {
    // Acklam's rational approximation for Phi^{-1}(p), max relative error < 1.15e-9.
    const double pc = std::clamp(p, 1e-12, 1.0 - 1e-12);
    static constexpr double a[6] = {
        -3.969683028665376e+01,  2.209460984245205e+02,
        -2.759285104469687e+02,  1.383577518672690e+02,
        -3.066479806614716e+01,  2.506628277459239e+00,
    };
    static constexpr double b[5] = {
        -5.447609879822406e+01,  1.615858368580409e+02,
        -1.556989798598866e+02,  6.680131188771972e+01,
        -1.328068155288572e+01,
    };
    static constexpr double c[6] = {
        -7.784894002430293e-03, -3.223964580411365e-01,
        -2.400758277161838e+00, -2.549732539343734e+00,
         4.374664141464968e+00,  2.938163982698783e+00,
    };
    static constexpr double d[4] = {
         7.784695709041462e-03,  3.224671290700398e-01,
         2.445134137142996e+00,  3.754408661907416e+00,
    };

    constexpr double pLow = 0.02425;
    constexpr double pHigh = 1.0 - pLow;

    if (pc < pLow) {
        const double q = std::sqrt(-2.0 * std::log(pc));
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q +
                c[5]) /
               ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    }
    if (pc <= pHigh) {
        const double q = pc - 0.5;
        const double r = q * q;
        return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r +
                a[5]) *
               q /
               (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r +
                1.0);
    }
    const double q = std::sqrt(-2.0 * std::log(1.0 - pc));
    return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q +
             c[5]) /
           ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
}

PrecipReconstruction PrecipBaseline::reconstructHurdle(
    double occResidualMean, double occResidualStd, double basePop,
    double logRateMean, double logRateStd, double baseRateMmH, double eps) {
    PrecipReconstruction out{};
    const double safeEps = std::max(1e-4, eps);
    const double safeBaseRate =
        std::clamp(std::isfinite(baseRateMmH) ? baseRateMmH : 0.5, 0.0,
                   kMaxPhysicalRateMmH);
    const double safeBasePop =
        std::clamp(std::isfinite(basePop) ? basePop : 0.1, 0.0, 1.0);
    const double pop = std::clamp(
        safeBasePop + (std::isfinite(occResidualMean) ? occResidualMean : 0.0),
        0.0, 1.0);
    const double safeOccStd =
        std::clamp(std::isfinite(occResidualStd) ? occResidualStd : 0.0, 0.0, 0.5);

    const double muY =
        std::clamp(std::isfinite(logRateMean) ? logRateMean : 0.0, -6.0, 6.0);
    const double sigY =
        std::clamp(std::isfinite(logRateStd) ? logRateStd : 0.75, 0.0, 1.5);
    const double sigY2 = sigY * sigY;

    const double scale = safeBaseRate + safeEps;
    const double expMeanFactor = std::exp(muY + 0.5 * sigY2);
    const double rawWetMean = scale * expMeanFactor - safeEps;
    const double wetMean =
        std::clamp(rawWetMean, 0.0, kMaxPhysicalRateMmH);

    // Conditional log-normal variance anchored to clamped wetMean so extreme
    // tail variances never explode beyond physical bounds.
    const double wetScale = wetMean + safeEps;
    const double rawCondVar = wetScale * wetScale * std::expm1(sigY2);
    const double maxCondVar = kMaxPhysicalRateMmH * kMaxPhysicalRateMmH;
    const double condVar = std::clamp(rawCondVar, 0.0, maxCondVar);

    // Law of Total Variance for the zero-inflated hurdle mixture, plus
    // propagated Stage A occurrence uncertainty Var(P_wet) <= p*(1-p).
    const double pVar = std::min(pop * (1.0 - pop),
                                 pop * (1.0 - pop) + safeOccStd * safeOccStd);
    const double totalVar = std::clamp(
        pop * condVar + pVar * wetMean * wetMean, 0.0, maxCondVar);

    // Exact hurdle mixture quantiles:
    //   F(r) = (1 - p) + p * F_wet(r)  for r >= 0
    auto hurdleQuantile = [&](double alpha) -> double {
        const double pDry = 1.0 - pop;
        if (pDry >= alpha || pop <= 1e-12) {
            return 0.0;
        }
        const double u = std::clamp((alpha - pDry) / pop, 1e-9, 1.0 - 1e-9);
        const double z = normalInvCdf(u);
        const double q = scale * std::exp(muY + z * sigY) - safeEps;
        return std::clamp(q, 0.0, kMaxPhysicalRateMmH);
    };

    const double ciLow = hurdleQuantile(0.025);
    const double ciHigh = std::max(ciLow, hurdleQuantile(0.975));

    out.basePop = safeBasePop;
    out.baseRateMmH = safeBaseRate;
    out.pop = pop;
    out.conditionalWetMmH = wetMean;
    out.expectedMmH = std::clamp(pop * wetMean, 0.0, kMaxPhysicalRateMmH);
    out.stdDevMmH = std::sqrt(std::max(0.0, totalVar));
    out.ci95LowMmH = ciLow;
    out.ci95HighMmH = ciHigh;
    out.valid = true;
    return out;
}

LocalKriging::HyperparamPriors PrecipBaseline::forPrecipOccurrence() {
    LocalKriging::HyperparamPriors p;
    p.rangeMeanKm = 55.0;
    p.rangeLogStd = 0.8;
    p.minRangeKm = 10.0;
    p.maxRangeKm = 250.0;

    p.nuggetMean = 0.03;
    p.nuggetLogStd = 0.9;
    p.minNugget = 0.005;
    p.maxNugget = 0.12;

    p.sillLogStd = 0.7;
    p.maxSill = 0.25;

    p.timeRangeMeanHours = 1.5;
    p.timeRangeLogStd = 0.8;
    p.minTimeRangeHours = 0.25;
    p.maxTimeRangeHours = 6.0;
    return p;
}

LocalKriging::HyperparamPriors PrecipBaseline::forPrecipLogRate() {
    LocalKriging::HyperparamPriors p;
    p.rangeMeanKm = 35.0;
    p.rangeLogStd = 0.8;
    p.minRangeKm = 8.0;
    p.maxRangeKm = 180.0;

    p.nuggetMean = 0.15;
    p.nuggetLogStd = 0.9;
    p.minNugget = 0.03;
    p.maxNugget = 0.60;

    p.sillLogStd = 0.8;
    p.maxSill = 2.0;

    p.timeRangeMeanHours = 1.0;
    p.timeRangeLogStd = 0.8;
    p.minTimeRangeHours = 0.25;
    p.maxTimeRangeHours = 4.0;
    return p;
}

bool PrecipBaseline::ensureMonthOpen(int idx) const {
    int st = initState_[idx].load(std::memory_order_acquire);
    if (st == 0) {
        std::lock_guard<std::mutex> lock(initMutexes_[idx]);
        st = initState_[idx].load(std::memory_order_relaxed);
        if (st == 0) {
            readers_[idx].setExtraNoData(65535.0);
            const bool ok = readers_[idx].open(monthUrl(idx + 1), cacheDir_);
            st = ok ? 1 : -1;
            initState_[idx].store(st, std::memory_order_release);
        }
    }
    return st == 1;
}

bool PrecipBaseline::sampleMonthMmH(int monthIndex0to11, double latDeg,
                                    double lonDeg, bool coarseOnly,
                                    double &outMmH) const {
    const int idx = std::clamp(monthIndex0to11, 0, 11);
    if (!ensureMonthOpen(idx)) {
        return false;
    }

    double raw = 0.0;
    bool ok = coarseOnly ? readers_[idx].sampleRawCoarse(latDeg, lonDeg, raw)
                         : readers_[idx].sampleRaw(latDeg, lonDeg, raw);
    if (!ok && !coarseOnly) {
        ok = readers_[idx].sampleRawCoarse(latDeg, lonDeg, raw);
    }
    if (!ok || raw < 0.0 || raw >= 65534.5) {
        return false;
    }
    // Verified GDAL_METADATA: SCALE = 0.1, OFFSET = 0, units = mm/month.
    const double mmMonth = raw * 0.1;
    const double mmH = mmMonth / (24.0 * kDaysInMonth[idx]);
    if (!std::isfinite(mmH) || mmH < 0.0 || mmH > 20.0) {
        return false;
    }
    outMmH = mmH;
    return true;
}

double PrecipBaseline::sampleInternal(double latDeg, double lonDeg,
                                      int dayOfYear, bool coarseOnly) const {
    double doy = static_cast<double>(std::clamp(dayOfYear, 1, 366));
    if (doy > 365.0) doy = 365.0;

    int m0 = 11;
    int m1 = 0;
    double w = 0.0;

    if (doy < kMonthCenterDoy[0]) {
        m0 = 11;
        m1 = 0;
        const double span = (365.0 - kMonthCenterDoy[11]) + kMonthCenterDoy[0];
        w = (doy + (365.0 - kMonthCenterDoy[11])) / span;
    } else if (doy >= kMonthCenterDoy[11]) {
        m0 = 11;
        m1 = 0;
        const double span = (365.0 - kMonthCenterDoy[11]) + kMonthCenterDoy[0];
        w = (doy - kMonthCenterDoy[11]) / span;
    } else {
        for (int i = 0; i < 11; ++i) {
            if (doy >= kMonthCenterDoy[i] && doy < kMonthCenterDoy[i + 1]) {
                m0 = i;
                m1 = i + 1;
                w = (doy - kMonthCenterDoy[i]) /
                    (kMonthCenterDoy[i + 1] - kMonthCenterDoy[i]);
                break;
            }
        }
    }
    w = std::clamp(w, 0.0, 1.0);

    double r0 = 0.0;
    double r1 = 0.0;
    const bool ok0 = sampleMonthMmH(m0, latDeg, lonDeg, coarseOnly, r0);
    const bool ok1 = sampleMonthMmH(m1, latDeg, lonDeg, coarseOnly, r1);
    if (ok0 && ok1) return (1.0 - w) * r0 + w * r1;
    if (ok0) return r0;
    if (ok1) return r1;
    return fallbackClimatologyMmH(latDeg);
}

double PrecipBaseline::sampleClimatologyMmH(double latDeg, double lonDeg,
                                            int dayOfYear) const {
    return sampleInternal(latDeg, lonDeg, dayOfYear, false);
}

double PrecipBaseline::sampleClimatologyAtTimestamp(
    double latDeg, double lonDeg, int64_t timestampSec) const {
    return sampleClimatologyMmH(
        latDeg, lonDeg, ChelsaBaseline::dayOfYearFromTimestamp(timestampSec));
}

double PrecipBaseline::sampleCoarseClimatologyMmH(double latDeg, double lonDeg,
                                                  int dayOfYear) const {
    return sampleInternal(latDeg, lonDeg, dayOfYear, true);
}

double PrecipBaseline::sampleCoarseClimatologyAtTimestamp(
    double latDeg, double lonDeg, int64_t timestampSec) const {
    return sampleCoarseClimatologyMmH(
        latDeg, lonDeg, ChelsaBaseline::dayOfYearFromTimestamp(timestampSec));
}

// ============================================================================
// 3-Stage Precipitation Anti-Outlier QC
// ============================================================================

PrecipQcStats filterPrecipOutliers(std::vector<PrecipObservation> &obs,
                                   double baseRateRefMmH) {
    PrecipQcStats stats{};
    if (obs.empty()) return stats;

    // Stage 0: Physical bounds & finite check + baseline noise floor by tier
    std::vector<PrecipObservation> bounded;
    bounded.reserve(obs.size());
    for (auto o : obs) {
        if (!std::isfinite(o.latDeg) || !std::isfinite(o.lonDeg) ||
            !std::isfinite(o.rateMmH) || o.rateMmH < 0.0 ||
            o.rateMmH > PrecipBaseline::kMaxPhysicalRateMmH) {
            ++stats.boundsRejected;
            continue;
        }
        if (!o.isOfficial) {
            o.noiseVar = std::max(o.noiseVar, 0.35);
        }
        if (o.isSubHourlyScaled) {
            o.noiseVar = std::max(o.noiseVar, 0.25);
        }
        bounded.push_back(std::move(o));
    }

    if (bounded.size() < 5) {
        obs = std::move(bounded);
        return stats;
    }

    std::vector<glm::dvec3> unitPts(bounded.size());
    for (size_t i = 0; i < bounded.size(); ++i) {
        unitPts[i] =
            kriging_math::latLonToUnitSphere(bounded[i].latDeg, bounded[i].lonDeg);
    }
    SphereKDTree tree;
    tree.build(unitPts);

    const double chord30Km =
        2.0 * std::sin((30.0 / kriging_math::kEarthRadiusKm) * 0.5);
    const double chordSq30 = chord30Km * chord30Km;
    const double chord25Km =
        2.0 * std::sin((25.0 / kriging_math::kEarthRadiusKm) * 0.5);
    const double chordSq25 = chord25Km * chord25Km;

    std::vector<bool> keep(bounded.size(), true);
    size_t nbrIdx[32];

    // Stage 1 (stuck wet gauge) & Stage 2 (clogged dry gauge)
    for (size_t i = 0; i < bounded.size(); ++i) {
        const auto &o = bounded[i];

        if (o.rateMmH > 2.0) {
            const size_t n =
                tree.knnQueryIndicesRadius(unitPts[i], 16, chordSq30, nbrIdx);
            int dryNbrs = 0;
            int totalNbrs = 0;
            for (size_t k = 0; k < n; ++k) {
                const size_t j = nbrIdx[k];
                if (j == i) continue;
                ++totalNbrs;
                if (bounded[j].rateMmH < PrecipBaseline::kWetThresholdMmH) {
                    ++dryNbrs;
                }
            }
            if (totalNbrs >= 4 && dryNbrs == totalNbrs) {
                // If L1 radar/NWP confirms rain here, or if this is an official
                // gauge in a plausible convective range (<= 120 mm/h) with no
                // L1 data available, preserve with Huber noise inflation.
                if (o.l1SupportMmH >= 0.2 ||
                    (o.isOfficial && o.l1SupportMmH < 0.0 &&
                     o.rateMmH <= 120.0)) {
                    bounded[i].noiseVar = std::max(bounded[i].noiseVar * 2.5, 0.5);
                    ++stats.huberInflated;
                } else {
                    keep[i] = false;
                    ++stats.stuckWetRejected;
                }
            }
        } else if (o.rateMmH < PrecipBaseline::kWetThresholdMmH) {
            const size_t n =
                tree.knnQueryIndicesRadius(unitPts[i], 16, chordSq25, nbrIdx);
            std::vector<double> officialWet;
            officialWet.reserve(16);
            int officialCount = 0;
            int officialAllAbove1 = 0;
            for (size_t k = 0; k < n; ++k) {
                const size_t j = nbrIdx[k];
                if (j == i || !bounded[j].isOfficial) continue;
                ++officialCount;
                if (bounded[j].rateMmH > 1.0) {
                    ++officialAllAbove1;
                    officialWet.push_back(bounded[j].rateMmH);
                }
            }
            if (officialCount >= 4 && officialAllAbove1 == officialCount) {
                std::sort(officialWet.begin(), officialWet.end());
                const double med = officialWet[officialWet.size() / 2];
                if (med > 3.0) {
                    keep[i] = false;
                    ++stats.cloggedDryRejected;
                }
            }
        }
    }

    // Stage 3: Wet-only Spatial MAD in log-ratio space
    std::vector<size_t> wetOrigIndices;
    std::vector<KrigingSample> wetSamples;
    const double safeBaseRef = std::max(0.1, baseRateRefMmH);
    for (size_t i = 0; i < bounded.size(); ++i) {
        if (!keep[i]) continue;
        if (bounded[i].rateMmH > PrecipBaseline::kWetThresholdMmH) {
            wetOrigIndices.push_back(i);
            KrigingSample ks{};
            ks.latDeg = bounded[i].latDeg;
            ks.lonDeg = bounded[i].lonDeg;
            ks.elevationM = bounded[i].elevationM;
            ks.value = PrecipBaseline::toLogRatio(bounded[i].rateMmH, safeBaseRef);
            ks.timestampSec = bounded[i].timestampSec;
            // Encode original index in stationId for exact post-MAD mapping
            ks.stationId = std::to_string(i);
            ks.noiseVar = bounded[i].noiseVar;
            wetSamples.push_back(std::move(ks));
        }
    }

    if (wetSamples.size() >= 4) {
        std::vector<bool> wetSurvived(bounded.size(), false);
        const size_t rejectedWet = filterOutliersSpatialMAD(
            wetSamples, /*minScale=*/0.6, /*rejectZ=*/4.0, /*huberZ=*/2.8,
            /*maxRadiusKm=*/150.0);
        stats.wetMadRejected = rejectedWet;

        for (const auto &ws : wetSamples) {
            const size_t origIdx = static_cast<size_t>(std::stoull(ws.stationId));
            wetSurvived[origIdx] = true;
            if (ws.noiseVar > bounded[origIdx].noiseVar + 1e-9) {
                bounded[origIdx].noiseVar = ws.noiseVar;
                ++stats.huberInflated;
            }
        }
        for (size_t origIdx : wetOrigIndices) {
            if (!wetSurvived[origIdx]) {
                keep[origIdx] = false;
            }
        }
    }

    obs.clear();
    obs.reserve(bounded.size());
    for (size_t i = 0; i < bounded.size(); ++i) {
        if (keep[i]) {
            obs.push_back(std::move(bounded[i]));
        }
    }
    return stats;
}

// ============================================================================
// PrecipHurdleKriging
// ============================================================================

void PrecipHurdleKriging::computePriorAt(
    double latDeg, double lonDeg, int64_t timestampSec,
    const PrecipBaseline *baseline, const MetNoPrecipSource *l1Source,
    double oroFactor, bool useCoarseL0, double &outBasePop,
    double &outBaseRateMmH) const {
    const double climMmH =
        baseline ? (useCoarseL0
                        ? baseline->sampleCoarseClimatologyAtTimestamp(
                              latDeg, lonDeg, timestampSec)
                        : baseline->sampleClimatologyAtTimestamp(
                              latDeg, lonDeg, timestampSec))
                 : PrecipBaseline::fallbackClimatologyMmH(latDeg);

    const double pClim = PrecipBaseline::climatologicalPop(climMmH);
    const double rWetClim = PrecipBaseline::climatologicalWetRateMmH(climMmH);

    double basePop = pClim;
    double baseRate = rWetClim;

    if (l1Source) {
        const PrecipL1Sample l1 = l1Source->sample(latDeg, lonDeg, timestampSec);
        if (l1.valid && l1.weight > 0.0) {
            const double w = std::clamp(l1.weight, 0.0, 1.0);
            basePop = std::clamp(pClim + rhoOcc_ * w * (l1.pop - pClim), 0.0, 1.0);
            const double l1Wet = std::max(l1.rateMmH, rWetClim);
            baseRate = rWetClim + w * (l1Wet - rWetClim);
        }
    }

    const double safeOro =
        (std::isfinite(oroFactor) && oroFactor > 0.0) ? oroFactor : 1.0;
    outBasePop = std::clamp(basePop, 0.0, 1.0);
    outBaseRateMmH = std::clamp(baseRate * safeOro, 0.05,
                                PrecipBaseline::kMaxPhysicalRateMmH);
}

void PrecipHurdleKriging::build(const std::vector<PrecipObservation> &rawObs,
                                const PrecipBaseline *baseline,
                                const MetNoPrecipSource *l1Source,
                                int64_t refTimestampSec, bool useCoarseL0,
                                bool applyQc, bool fitLoocv, double focusLatDeg,
                                double focusLonDeg) {
    built_ = false;
    totalStations_ = 0;
    wetStations_ = 0;
    rhoOcc_ = 1.0;
    qcStats_ = {};

    std::vector<PrecipObservation> obs = rawObs;
    if (l1Source) {
        for (auto &o : obs) {
            if (o.l1SupportMmH < 0.0) {
                const int64_t ts =
                    (o.timestampSec > 0) ? o.timestampSec : refTimestampSec;
                const PrecipL1Sample l1 =
                    l1Source->sample(o.latDeg, o.lonDeg, ts);
                if (l1.valid && l1.weight > 0.1) {
                    o.l1SupportMmH = l1.rateMmH;
                }
            }
        }
    }

    if (applyQc) {
        qcStats_ = filterPrecipOutliers(obs, 1.0);
    }

    if (obs.empty()) return;

    // Fit empirical L1 occurrence trust weight rhoOcc_ when >= 8 colocated pts
    if (l1Source) {
        std::vector<double> l2Anom, l1Anom, l1W;
        for (const auto &o : obs) {
            const int64_t ts =
                (o.timestampSec > 0) ? o.timestampSec : refTimestampSec;
            const PrecipL1Sample l1 = l1Source->sample(o.latDeg, o.lonDeg, ts);
            if (!l1.valid || l1.weight <= 0.05) continue;
            const double climMmH =
                baseline ? (useCoarseL0
                                ? baseline->sampleCoarseClimatologyAtTimestamp(
                                      o.latDeg, o.lonDeg, ts)
                                : baseline->sampleClimatologyAtTimestamp(
                                      o.latDeg, o.lonDeg, ts))
                         : PrecipBaseline::fallbackClimatologyMmH(o.latDeg);
            const double pClim = PrecipBaseline::climatologicalPop(climMmH);
            const double ind =
                (o.rateMmH > PrecipBaseline::kWetThresholdMmH) ? 1.0 : 0.0;
            l2Anom.push_back(ind - pClim);
            l1Anom.push_back(l1.pop - pClim);
            l1W.push_back(l1.weight);
        }
        if (l2Anom.size() >= 8) {
            rhoOcc_ = std::clamp(
                MultiFidelityEstimator::fitEmpiricalRho(l2Anom, l1Anom, l1W),
                0.0, 1.0);
        }
    }

    std::vector<KrigingSample> occSamples;
    std::vector<KrigingSample> wetSamples;
    occSamples.reserve(obs.size());
    wetSamples.reserve(obs.size() / 4 + 1);

    for (const auto &o : obs) {
        const int64_t ts =
            (o.timestampSec > 0) ? o.timestampSec : refTimestampSec;
        double basePop = 0.1;
        double baseRate = 0.5;
        computePriorAt(o.latDeg, o.lonDeg, ts, baseline, l1Source, 1.0,
                       useCoarseL0, basePop, baseRate);

        const bool isWet = o.rateMmH > PrecipBaseline::kWetThresholdMmH;
        const double ind = isWet ? 1.0 : 0.0;

        // Stage A: detrended binary occurrence indicator
        KrigingSample occKs{};
        occKs.latDeg = o.latDeg;
        occKs.lonDeg = o.lonDeg;
        occKs.elevationM = o.elevationM;
        occKs.value = ind - basePop;
        occKs.timestampSec = ts;
        occKs.stationId = o.stationId;
        occKs.noiseVar = o.isOfficial ? 0.025 : 0.06;
        occSamples.push_back(occKs);

        // Stage B: conditional log-ratio on wet stations only
        if (isWet) {
            KrigingSample rateKs{};
            rateKs.latDeg = o.latDeg;
            rateKs.lonDeg = o.lonDeg;
            rateKs.elevationM = o.elevationM;
            rateKs.value = PrecipBaseline::toLogRatio(o.rateMmH, baseRate);
            rateKs.timestampSec = ts;
            rateKs.stationId = o.stationId;
            rateKs.noiseVar = std::clamp(o.noiseVar, 0.03, 1.5);
            wetSamples.push_back(rateKs);
        }
    }

    ElevationPrior noElev{};
    noElev.enabled = false;
    noElev.useLatitudeBaseline = false;

    VariogramParams occVp{};
    occVp.kernel = KernelType::Exponential;
    occVp.nugget = 0.03;
    occVp.sill = 0.20;
    occVp.rangeKm = 55.0;
    occVp.timeRangeHours = 1.5;

    occModel_.build(occSamples, occVp, noElev);
    if (fitLoocv && occSamples.size() >= 12) {
        occModel_.fitVariogramLOOCV(focusLatDeg, focusLonDeg,
                                    PrecipBaseline::forPrecipOccurrence());
    }

    totalStations_ = occSamples.size();
    wetStations_ = wetSamples.size();

    if (!wetSamples.empty()) {
        VariogramParams rateVp{};
        rateVp.kernel = KernelType::Exponential;
        rateVp.nugget = 0.15;
        rateVp.sill = 0.70;
        rateVp.rangeKm = 35.0;
        rateVp.timeRangeHours = 1.0;

        rateModel_.build(wetSamples, rateVp, noElev);
        if (fitLoocv && wetSamples.size() >= 12) {
            rateModel_.fitVariogramLOOCV(focusLatDeg, focusLonDeg,
                                         PrecipBaseline::forPrecipLogRate());
        }
        priorLogRateStd_ =
            std::sqrt(std::max(0.05, rateModel_.variogramParams().sill));
    } else {
        priorLogRateStd_ = 0.75;
    }

    built_ = true;
}

PrecipReconstruction PrecipHurdleKriging::query(
    double latDeg, double lonDeg, double elevM, int64_t timestampSec,
    const PrecipBaseline *baseline, const MetNoPrecipSource *l1Source,
    double oroFactor, bool useCoarseL0, int kNeighbors) const {
    double basePop = 0.1;
    double baseRate = 0.5;
    computePriorAt(latDeg, lonDeg, timestampSec, baseline, l1Source, oroFactor,
                   useCoarseL0, basePop, baseRate);

    if (!built_ || !occModel_.isBuilt()) {
        return PrecipBaseline::reconstructHurdle(
            0.0, 0.25, basePop, 0.0, priorLogRateStd_, baseRate);
    }

    const KrigingResult occRes =
        (timestampSec > 0)
            ? occModel_.querySpatioTemporalAt(latDeg, lonDeg, elevM,
                                              timestampSec, kNeighbors)
            : occModel_.query(latDeg, lonDeg, elevM, kNeighbors);
    const double occMean = occRes.valid ? occRes.mean : 0.0;
    const double occStd = occRes.valid ? occRes.stdDev : 0.25;

    double logMean = 0.0;
    double logStd = priorLogRateStd_;
    if (wetStations_ > 0 && rateModel_.isBuilt()) {
        const KrigingResult rateRes =
            (timestampSec > 0)
                ? rateModel_.querySpatioTemporalAt(latDeg, lonDeg, elevM,
                                                   timestampSec, kNeighbors)
                : rateModel_.query(latDeg, lonDeg, elevM, kNeighbors);
        if (rateRes.valid) {
            logMean = rateRes.mean;
            logStd = rateRes.stdDev;
        }
    }

    return PrecipBaseline::reconstructHurdle(occMean, occStd, basePop, logMean,
                                             logStd, baseRate);
}
