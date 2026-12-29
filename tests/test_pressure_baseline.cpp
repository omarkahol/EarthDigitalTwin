#include "pressure_baseline.hpp"

#include "kriging.hpp"
#include "station_provider.hpp"

#include <cmath>
#include <cstdlib>
#include <ctime>
#include <iostream>
#include <limits>
#include <vector>

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": "      \
                      << #cond << "\n";                                        \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

int main() {
    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

    // 1. Exact hypsometric round-trip across altitudes and temperatures
    {
        const double elevs[] = {-400.0, 0.0, 500.0, 1500.0, 3500.0, 5500.0};
        const double temps[] = {-35.0, -10.0, 0.0, 15.0, 35.0};
        const double lats[] = {-60.0, 0.0, 45.0, 75.0};
        for (double z : elevs) {
            for (double t : temps) {
                for (double lat : lats) {
                    const double pStn =
                        PressureBaseline::stdStationPressureHpa(z);
                    // Dry round-trip
                    const double mslpDry =
                        PressureBaseline::stationToMslp(pStn, z, t, lat, kNaN);
                    const double backDry =
                        PressureBaseline::mslpToStation(mslpDry, z, t, lat, kNaN);
                    CHECK(std::abs(backDry - pStn) < 1e-9);

                    // Moist round-trip (RH = 80%)
                    const double mslpMoist =
                        PressureBaseline::stationToMslp(pStn, z, t, lat, 80.0);
                    const double backMoist =
                        PressureBaseline::mslpToStation(mslpMoist, z, t, lat, 80.0);
                    CHECK(std::abs(backMoist - pStn) < 1e-9);
                }
            }
        }
    }

    // 2. WMO / ICAO benchmark checks & QNH vs QFF divergence at altitude
    {
        CHECK(std::abs(PressureBaseline::stdStationPressureHpa(0.0) - 1013.25) <
              1e-6);
        CHECK(std::abs(PressureBaseline::stdStationPressureHpa(1000.0) -
                       898.75) < 0.05);
        CHECK(std::abs(PressureBaseline::stdStationPressureHpa(5500.0) -
                       505.07) < 0.25);

        // Gravity increases from equator to pole
        CHECK(PressureBaseline::gravityMs2(0.0) <
              PressureBaseline::gravityMs2(45.0));
        CHECK(PressureBaseline::gravityMs2(45.0) <
              PressureBaseline::gravityMs2(90.0));

        // ICAO QNH at 2000 m in cold air (-15 C): QFF/WMO MSLP must be higher
        // than ICAO QNH because cold air is denser than ISA (+2 C at 2000 m)
        const double pStnCold = PressureBaseline::qnhToStation(1013.25, 2000.0);
        CHECK(std::abs(pStnCold -
                       PressureBaseline::stdStationPressureHpa(2000.0)) < 1e-4);
        const double mslpCold =
            PressureBaseline::qnhToMslp(1013.25, 2000.0, -15.0, 46.0);
        CHECK(mslpCold > 1020.0 && mslpCold < 1035.0);

        // Plateau cold-bias clamp: -40 C and -18.15 C (255 K) must give same
        // reduced MSLP so valley inversions don't create fake anticyclones
        const double mslpExtremeCold =
            PressureBaseline::stationToMslp(800.0, 2000.0, -40.0, 46.0);
        const double mslpClampEdge =
            PressureBaseline::stationToMslp(800.0, 2000.0, -18.15, 46.0);
        CHECK(std::abs(mslpExtremeCold - mslpClampEdge) < 1e-6);
    }

    // 3. Provider reference-frame disambiguation & normalization
    {
        // High-altitude station (1500 m, P_std ~ 845.6 hPa) with Unknown ref
        CHECK(PressureBaseline::inferPressureRef(845.0, 1500.0,
                                                 PressureRef::Unknown) ==
              PressureRef::Station);
        CHECK(PressureBaseline::inferPressureRef(1015.0, 1500.0,
                                                 PressureRef::Unknown) ==
              PressureRef::Mslp);

        // Misconfigured CitizenIoT at 1500 m claiming Mslp/Qnh but sending raw 845 hPa
        CHECK(PressureBaseline::inferPressureRef(845.0, 1500.0,
                                                 PressureRef::AltimeterQnh,
                                                 true) == PressureRef::Station);
        // Official station with explicit hint is NOT overridden
        CHECK(PressureBaseline::inferPressureRef(845.0, 1500.0,
                                                 PressureRef::AltimeterQnh,
                                                 false) ==
              PressureRef::AltimeterQnh);

        double mslp = 0.0;
        CHECK(PressureBaseline::normalizeToMslp(
            845.6, PressureRef::Station, 1500.0, 5.25, 45.0, mslp));
        CHECK(std::abs(mslp - 1013.25) < 1.5);

        // Out-of-bounds rejection
        CHECK(!PressureBaseline::normalizeToMslp(
            1250.0, PressureRef::Mslp, 100.0, 15.0, 45.0, mslp));
        CHECK(!PressureBaseline::normalizeToMslp(
            300.0, PressureRef::Station, 100.0, 15.0, 45.0, mslp));
    }

    // 4. Zonal climatology & S2/S1 atmospheric tide
    {
        const double pEq = PressureBaseline::climatologyMslpHpa(0.0, 105);
        const double pSubtrop = PressureBaseline::climatologyMslpHpa(30.0, 105);
        const double pSoLow = PressureBaseline::climatologyMslpHpa(-64.0, 105);
        CHECK(pSubtrop > pEq + 5.0);
        CHECK(pSoLow < 995.0 && pSoLow > 980.0);

        // S2 tide at equator (lon=0 => LST == UTC): peaks ~10:00, troughs ~16:00
        const int64_t baseDay = 1700006400; // 2023-11-15T00:00:00Z
        const double tide10 =
            PressureBaseline::atmosphericTideHpa(0.0, 0.0, baseDay + 10 * 3600);
        const double tide16 =
            PressureBaseline::atmosphericTideHpa(0.0, 0.0, baseDay + 16 * 3600);
        const double tide22 =
            PressureBaseline::atmosphericTideHpa(0.0, 0.0, baseDay + 22 * 3600);
        const double tidePole =
            PressureBaseline::atmosphericTideHpa(89.5, 0.0, baseDay + 10 * 3600);
        CHECK(tide10 > 1.0);
        CHECK(tide16 < -1.0);
        CHECK(tide22 > 0.5);
        CHECK(std::abs(tidePole) < 0.01);
    }

    // 5. Moist air density & air mass factor
    {
        const double rhoDry =
            PressureBaseline::moistAirDensityKgM3(1013.25, 15.0, kNaN);
        CHECK(std::abs(rhoDry - 1.2250) < 0.001);

        // Humid tropical air is less dense than dry air at same P and T
        const double rhoDryHot =
            PressureBaseline::moistAirDensityKgM3(1013.25, 30.0, kNaN);
        const double rhoHumidHot =
            PressureBaseline::moistAirDensityKgM3(1013.25, 30.0, 90.0);
        CHECK(rhoHumidHot < rhoDryHot * 0.99);

        CHECK(std::abs(PressureBaseline::airMassPressureFactor(1013.25) - 1.0) <
              1e-9);
        CHECK(PressureBaseline::airMassPressureFactor(800.0) < 0.80);
    }

    // 6. QC pipeline (CitizenIoT cross-check + Spatial-MAD) & synthetic cyclone Kriging
    {
        const int64_t ts = 1700042400; // 2023-11-15T10:00:00Z
        // Synthetic synoptic cyclone centered at (46N, 11E): P_msl = 990 + 25*(1 - exp(-r^2/600^2))
        auto trueMslp = [](double lat, double lon) {
            const double dLatKm = (lat - 46.0) * 111.32;
            const double dLonKm = (lon - 11.0) * 111.32 * std::cos(46.0 * 3.14159265 / 180.0);
            const double r2 = dLatKm * dLatKm + dLonKm * dLonKm;
            return 990.0 + 25.0 * (1.0 - std::exp(-r2 / (600.0 * 600.0)));
        };

        std::vector<PressureObsInput> inputs;
        int id = 0;
        for (int iy = -2; iy <= 2; ++iy) {
            for (int ix = -2; ix <= 2; ++ix) {
                const double lat = 46.0 + iy * 1.5;
                const double lon = 11.0 + ix * 2.0;
                const double z = (ix == 0 && iy == 0) ? 1400.0 : 350.0;
                const double tempC = 12.0 - 0.0065 * z;
                const double mslp = trueMslp(lat, lon);

                PressureObsInput ob;
                ob.stationId = "SYN_" + std::to_string(id++);
                ob.latDeg = lat;
                ob.lonDeg = lon;
                ob.elevationM = z;
                ob.tempC = tempC;
                ob.timestampSec = ts;
                ob.qualityTier = 2;
                // Mix Station and Mslp reporting across the grid
                if (id % 3 == 0) {
                    ob.ref = PressureRef::Station;
                    ob.rawPressureHpa =
                        PressureBaseline::mslpToStation(mslp, z, tempC, lat);
                } else {
                    ob.ref = PressureRef::Mslp;
                    ob.rawPressureHpa = mslp;
                }
                inputs.push_back(ob);
            }
        }

        // Inject two bad stations:
        // (a) Uncalibrated CitizenIoT (+15 hPa offset) near center
        {
            PressureObsInput badIot;
            badIot.stationId = "BAD_IOT";
            badIot.latDeg = 46.1;
            badIot.lonDeg = 11.1;
            badIot.elevationM = 400.0;
            badIot.tempC = 10.0;
            badIot.timestampSec = ts;
            badIot.qualityTier = 0;
            badIot.ref = PressureRef::Mslp;
            badIot.rawPressureHpa = trueMslp(46.1, 11.1) + 15.0;
            inputs.push_back(badIot);
        }
        // (b) Official station with gross +35 hPa sensor fault
        {
            PressureObsInput badOff;
            badOff.stationId = "BAD_OFFICIAL";
            badOff.latDeg = 46.2;
            badOff.lonDeg = 11.2;
            badOff.elevationM = 500.0;
            badOff.tempC = 9.0;
            badOff.timestampSec = ts;
            badOff.qualityTier = 2;
            badOff.ref = PressureRef::Mslp;
            badOff.rawPressureHpa = trueMslp(46.2, 11.2) + 35.0;
            inputs.push_back(badOff);
        }

        size_t rejected = 0;
        const auto samples =
            PressureBaseline::prepareKrigingSamples(inputs, ts, &rejected);
        CHECK(rejected >= 2);
        for (const auto &s : samples) {
            CHECK(s.stationId != "BAD_IOT");
            CHECK(s.stationId != "BAD_OFFICIAL");
        }

        // Krige MSLP residual and reconstruct on a 2500 m alpine peak at (46.5N, 11.5E)
        LocalKriging model;
        VariogramParams vp;
        vp.kernel = KernelType::Matern32;
        vp.rangeKm = 650.0;
        vp.sill = 80.0;
        vp.nugget = 0.25;
        model.build(samples, vp, PressureBaseline::elevationPrior());

        const double qLat = 46.5;
        const double qLon = 11.5;
        const double qElev = 2500.0;
        const double qTemp = 12.0 - 0.0065 * qElev;
        const KrigingResult kr = model.query(qLat, qLon, qElev, 24);
        CHECK(kr.valid);

        const PressureReconstruction rec = PressureBaseline::reconstruct(
            kr.mean, kr.stdDev, qLat, qLon, qElev, ts, qTemp);
        const double expectedMslp = trueMslp(qLat, qLon);
        const double expectedStn =
            PressureBaseline::mslpToStation(expectedMslp, qElev, qTemp, qLat);

        CHECK(std::abs(rec.mslpHpa - expectedMslp) < 1.0);
        CHECK(std::abs(rec.stationHpa - expectedStn) < 1.0);
        CHECK(rec.stationHpa < rec.mslpHpa - 200.0);
        CHECK(rec.mslpCi95Low <= rec.mslpHpa && rec.mslpHpa <= rec.mslpCi95High);
        CHECK(rec.stationCi95Low <= rec.stationHpa &&
              rec.stationHpa <= rec.stationCi95High);
        CHECK(rec.airDensityKgM3 > 0.85 && rec.airDensityKgM3 < 1.05);
    }

    // 7. Regression PR1: Station-pressure sensor at unknown elevation (z=0)
    // must be rejected (never injected as a fake 910 hPa MSLP cyclone).
    {
        StationProviderPool pool(2.0);
        class FakeMeteoHubB10004Provider final : public IStationProvider {
          public:
            std::string name() const override { return "FakeB10004"; }
            bool isGlobal() const override { return true; }
            GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
            VarMask supportedVars() const override { return VarMask::Pressure; }
            bool fetchLatest(const std::string &,
                             std::vector<StationObs> &out) override {
                const int64_t nowTs = static_cast<int64_t>(std::time(nullptr));
                StationObs badNoElev;
                badNoElev.stationId = "MH_NOELEV";
                badNoElev.latDeg = 46.5;
                badNoElev.lonDeg = 11.5;
                badNoElev.elevationM = 0.0;
                badNoElev.hasElevation = false;
                badNoElev.timestampSec = nowTs;
                badNoElev.tempC = 10.0;
                badNoElev.pressureHpa = 910.0;
                badNoElev.pressureRef =
                    static_cast<uint8_t>(PressureRef::Station);

                StationObs badUnknownLow;
                badUnknownLow.stationId = "UNK_NOELEV_LOW";
                badUnknownLow.latDeg = 46.6;
                badUnknownLow.lonDeg = 11.6;
                badUnknownLow.elevationM = 0.0;
                badUnknownLow.hasElevation = false;
                badUnknownLow.timestampSec = nowTs;
                badUnknownLow.tempC = 10.0;
                badUnknownLow.pressureHpa = 915.0;
                badUnknownLow.pressureRef =
                    static_cast<uint8_t>(PressureRef::Unknown);

                StationObs goodWithElev;
                goodWithElev.stationId = "MH_WITHELEV";
                goodWithElev.latDeg = 46.7;
                goodWithElev.lonDeg = 11.7;
                goodWithElev.elevationM = 850.0;
                goodWithElev.hasElevation = true;
                goodWithElev.timestampSec = nowTs;
                goodWithElev.tempC = 10.0;
                goodWithElev.pressureHpa = 915.0;
                goodWithElev.pressureRef =
                    static_cast<uint8_t>(PressureRef::Station);

                out = {badNoElev, badUnknownLow, goodWithElev};
                return true;
            }
        };
        pool.addProvider(std::make_shared<FakeMeteoHubB10004Provider>());
        CHECK(pool.fetchAllLatest("", true));
        std::vector<DataPoint> pts;
        pool.extractVariable(WeatherVar::Pressure, pts);
        CHECK(pts.size() == 1);
        CHECK(pts[0].stationId == "MH_WITHELEV");
        CHECK(pts[0].value > 1005.0 && pts[0].value < 1025.0);
    }

    std::cout << "[PASS] test_pressure_baseline\n";
    return 0;
}
