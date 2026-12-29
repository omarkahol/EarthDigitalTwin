#include "cloud_baseline.hpp"
#include "solar_baseline.hpp"
#include "station_provider.hpp"

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <thread>

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": "      \
                      << #cond << "\n";                                        \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

namespace {

class DummyProvider final : public IStationProvider {
  public:
    DummyProvider(std::string id, VarMask vars, std::vector<StationObs> obs)
        : id_(std::move(id)), vars_(vars), obs_(std::move(obs)) {}

    std::string name() const override { return id_; }
    ProviderTier providerTier() const override {
        return ProviderTier::StartupBackbone;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }
    VarMask supportedVars() const override { return vars_; }
    GeoBounds bounds() const override { return {-90.0, 90.0, -180.0, 180.0}; }
    bool fetchLatest(const std::string &,
                     std::vector<StationObs> &out) override {
        out = obs_;
        return true;
    }

  private:
    std::string id_;
    VarMask vars_;
    std::vector<StationObs> obs_;
};

} // namespace

int main() {
    // 1. Clear sky -> ktCloud == 1.0, diffuseFloor == 0.0
    {
        const CloudTransmission ct =
            evaluateCloudTransmission(0.0, 0.0, 0.0, 0.8, 0.20);
        CHECK(std::abs(ct.ktCloud - 1.0) < 1e-9);
        CHECK(std::abs(ct.diffuseFloor - 0.0) < 1e-9);
    }

    // 2. Layer ordering: low overcast < mid overcast < high cirrus
    {
        const CloudTransmission low =
            evaluateCloudTransmission(1.0, 0.0, 0.0, 0.7, 0.20);
        const CloudTransmission mid =
            evaluateCloudTransmission(0.0, 1.0, 0.0, 0.7, 0.20);
        const CloudTransmission high =
            evaluateCloudTransmission(0.0, 0.0, 1.0, 0.7, 0.20);
        CHECK(low.ktCloud >= 0.08 && low.ktCloud < mid.ktCloud);
        CHECK(mid.ktCloud < high.ktCloud && high.ktCloud < 1.0);
        CHECK(low.diffuseFloor > mid.diffuseFloor);
        CHECK(mid.diffuseFloor > high.diffuseFloor);
    }

    // 3. Snow albedo multiple-scattering boost under overcast
    {
        const CloudTransmission bare =
            evaluateCloudTransmission(1.0, 0.0, 0.0, 0.5, 0.20);
        const CloudTransmission snow =
            evaluateCloudTransmission(1.0, 0.0, 0.0, 0.5, 0.60);
        CHECK(snow.ktCloud > bare.ktCloud);
    }

    // 4. reconstructSolarIrradiance with cloudDiffuseFloor respects night = 0
    {
        const ClearnessReconstruction night = reconstructSolarIrradiance(
            46.0, 12.0, 200.0, 1700006400, 0.3, 0.05, HorizonProfile{}, false,
            10.0, 0.8);
        CHECK(night.mean == 0.0);
    }

    // 5. Per-variable versioning & binary snapshot round-trip
    {
        const std::string snapPath = ".cache/test_tmp/test_pool_snap.bin";
        std::filesystem::remove(snapPath);

        StationProviderPool pool(2.0);
        CHECK(pool.versionFor(WeatherVar::Temperature) == 0);
        CHECK(pool.versionFor(WeatherVar::SolarGhi) == 0);

        StationObs s1;
        s1.stationId = "SOLAR_1";
        s1.timestampSec = static_cast<int64_t>(std::time(nullptr));
        const double hourUtc =
            static_cast<double>(s1.timestampSec % 86400) / 3600.0;
        double noonLon = (12.0 - hourUtc) * 15.0;
        while (noonLon > 180.0) noonLon -= 360.0;
        while (noonLon < -180.0) noonLon += 360.0;
        s1.latDeg = 0.0;
        s1.lonDeg = noonLon;
        s1.elevationM = 120.0;
        s1.solarWm2 = 420.0;
        pool.addProvider(std::make_shared<DummyProvider>(
            "sol", VarMask::SolarGhi, std::vector<StationObs>{s1}));
        CHECK(pool.fetchAllLatest(".cache/test_tmp", false));

        // Merging Solar must bump SolarGhi version, NOT Temperature version
        CHECK(pool.versionFor(WeatherVar::SolarGhi) > 0);
        CHECK(pool.versionFor(WeatherVar::Temperature) == 0);

        CHECK(pool.saveSnapshot(snapPath));
        StationProviderPool pool2(2.0);
        CHECK(pool2.loadSnapshot(snapPath, 1800));
        std::vector<DataPoint> pts;
        pool2.extractVariable(WeatherVar::SolarGhi, pts);
        CHECK(pts.size() == 1);
        CHECK(std::abs(pts[0].value - 420.0) < 1e-6);
    }

    // 6. Live CloudBaseline 36x18 fetch + binary cache reload + clearLocalPatch
    {
        const std::string cloudDir = ".cache/baselines/clouds";
        CloudBaseline cb(cloudDir);
        cb.refreshGlobalAsync(false);
        const auto deadline =
            std::chrono::steady_clock::now() + std::chrono::seconds(30);
        while (!cb.hasGlobalData() &&
               std::chrono::steady_clock::now() < deadline) {
            std::this_thread::sleep_for(std::chrono::milliseconds(100));
        }
        CHECK(cb.hasGlobalData());
        const CloudSample cs = cb.sample(45.5, 12.5, std::time(nullptr));
        CHECK(cs.valid);
        CHECK(cs.total >= 0.0 && cs.total <= 1.0);

        cb.clearLocalPatch();
        const CloudSample csAfterClear =
            cb.sample(45.5, 12.5, std::time(nullptr));
        CHECK(csAfterClear.valid);

        // Verify instant binary cache reload
        CloudBaseline cbReload(cloudDir);
        CHECK(cbReload.hasGlobalData());
        const CloudSample cs2 =
            cbReload.sample(45.5, 12.5, std::time(nullptr));
        CHECK(cs2.valid);
        std::cout << "[PASS] Live CloudBaseline 36x18 ("
                  << cb.statusSummary()
                  << ") & binary cache reload\n";

        // Verify recent historical cloud series via forecast API (last 7 days)
        const int64_t nowTs = static_cast<int64_t>(std::time(nullptr));
        int64_t histStart = 0;
        std::vector<CloudSample> histHourly;
        CHECK(cb.fetchHistoricalSeries(46.044, 12.531, nowTs - 7 * 86400,
                                       nowTs - 6 * 86400, histStart,
                                       histHourly));
        CHECK(histHourly.size() >= 24);
        CHECK(histHourly[0].valid);
        std::cout << "[PASS] Recent cloud history series ("
                  << histHourly.size() << " hourly samples)\n";
    }

    std::cout << "[PASS] Cloud transmission physics & pool snapshot/versioning\n";
    return 0;
}
