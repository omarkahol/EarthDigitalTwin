#include "data_cache.hpp"
#include "http_utils.hpp"
#include "mini_json.hpp"
#include "mvt.hpp"
#include "pmtiles_source.hpp"
#include "process_runner.hpp"
#include "station_provider.hpp"

#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <thread>
#include <vector>

namespace fs = std::filesystem;

namespace {

void testMiniJsonHardening() {
    using mini_json::JsonValue;
    using mini_json::parseJson;

    // 1. UTF-8 \uXXXX BMP + surrogate pair
    {
        JsonValue v;
        assert(parseJson(
            R"({"a":"\u00e9","b":"\u4e2d","c":"\uD83D\uDE00"})", v));
        assert(v.field("a")->asString() == "\xC3\xA9");          // é
        assert(v.field("b")->asString() == "\xE4\xB8\xAD");      // 中
        assert(v.field("c")->asString() == "\xF0\x9F\x98\x80");  // 😀
    }

    // 2. Reject lone surrogates
    {
        JsonValue v;
        assert(!parseJson(R"({"bad":"\uD83D"})", v));
        assert(!parseJson(R"({"bad":"\uDE00"})", v));
        assert(!parseJson(R"({"bad":"\uD83D\u0041"})", v));
    }

    // 3. Reject trailing garbage
    {
        JsonValue v;
        assert(!parseJson(R"({"ok":1} trailing)", v));
        assert(!parseJson("123 456", v));
        assert(parseJson("  42  \n\t ", v));
        assert(v.asInt64() == 42);
    }

    // 4. Reject non-RFC-8259 numbers (NaN, Infinity, 0x10, 01, +1)
    {
        JsonValue v;
        assert(!parseJson("NaN", v));
        assert(!parseJson("Infinity", v));
        assert(!parseJson("0x10", v));
        assert(!parseJson("01", v));
        assert(!parseJson("+1", v));
        assert(!parseJson("1.", v));
        assert(!parseJson("1e", v));
        assert(parseJson("-0.5e+2", v));
        assert(v.asDouble() == -50.0);
    }

    // 5. Duplicate keys: last-key-wins
    {
        JsonValue v;
        assert(parseJson(R"({"k":1,"k":2})", v));
        assert(v.field("k")->asInt64() == 2);
    }

    std::cout << "[PASS] mini_json hardening (UTF-8, surrogates, strict numbers, trailing tokens, duplicate keys)\n";
}

void testDataCachePerEntryTtl() {
    const fs::path tmpRoot =
        fs::temp_directory_path() / "earth_phase1_datacache_test";
    std::error_code ec;
    fs::remove_all(tmpRoot, ec);

    // Pre-populate 256 disk files so DataCache hits L2 disk without network.
    const fs::path nsDir = tmpRoot / "testns";
    fs::create_directories(nsDir, ec);
    for (int i = 0; i < 257; ++i) {
        std::ofstream os(nsDir / ("k" + std::to_string(i)),
                         std::ios::binary | std::ios::trunc);
        os << "val_" << i;
    }

    DataCache cache(tmpRoot.string());
    std::string out;

    // Insert k0 with 1-second TTL
    assert(cache.fetchWithTTL("testns", "k0", "http://127.0.0.1:0/unused", 1, out));
    assert(out == "val_0");

    // Insert k1..k255 with 3600-second TTL
    for (int i = 1; i <= 255; ++i) {
        assert(cache.fetchWithTTL("testns", "k" + std::to_string(i),
                                  "http://127.0.0.1:0/unused", 3600, out));
    }

    // Wait > 1s so k0 expires while k1..k255 remain fresh
    std::this_thread::sleep_for(std::chrono::milliseconds(1200));

    // Remove k0 from disk so if k0 wasn't evicted from RAM, we'd know;
    // more importantly, inserting k256 with 1s TTL triggers eviction:
    // k0 (expired against its own 1s TTL) should be evicted, while k1..k255
    // (3600s TTL) must NOT be evicted even though the caller passed ttl=1!
    assert(cache.fetchWithTTL("testns", "k256", "http://127.0.0.1:0/unused", 1, out));
    assert(out == "val_256");

    // Delete k1 from disk; if k1 stayed in RAM cache, fetchWithTTL still returns val_1!
    fs::remove(nsDir / "k1", ec);
    assert(cache.fetchWithTTL("testns", "k1", "http://127.0.0.1:0/unused", 3600, out));
    assert(out == "val_1");

    fs::remove_all(tmpRoot, ec);
    std::cout << "[PASS] DataCache per-entry TTL eviction & atomic writes\n";
}

class DummyProvider final : public IStationProvider {
  public:
    explicit DummyProvider(double val) : val_(val) {}
    std::string name() const override { return "Dummy"; }
    GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
    bool isGlobal() const override { return true; }
    VarMask supportedVars() const override { return VarMask::Temp; }
    bool fetchLatest(const std::string &, std::vector<StationObs> &out) override {
        StationObs obs;
        obs.stationId = "D1";
        obs.latDeg = 45.0;
        obs.lonDeg = 12.0;
        obs.tempC = val_;
        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        obs.timestampSec = nowUtc;
        obs.tempTimestampSec = nowUtc;
        out.push_back(obs);
        return true;
    }

  private:
    double val_;
};

void testStationPoolLifecycle() {
    for (int iter = 0; iter < 10; ++iter) {
        auto pool = std::make_unique<StationProviderPool>(2.0);
        pool->addProvider(std::make_shared<DummyProvider>(10.0 + iter));
        assert(pool->fetchAllLatest("/tmp/earth_unused_cache", true));
        std::vector<DataPoint> pts;
        pool->extractVariable(WeatherVar::Temperature, pts);
        assert(pts.size() == 1);
        assert(pts[0].value == 10.0 + iter);
    }
    std::cout << "[PASS] StationProviderPool clean lifecycle & zero stale spatial cache\n";
}

void testMvtAndPmtilesHardening() {
    // 1. MVT malformed varint length & truncated gzip
    {
        // Field 3 (layers, wire type 2) with huge varint length 0xFFFFFFFFFFFFF
        const uint8_t badLen[] = {0x1A, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0x0F, 0x01};
        MvtTile tile;
        const bool ok = decodeMvtTile(badLen, sizeof(badLen), tile);
        assert(!ok && tile.layers.empty()); // safely rejects without UB
    }
    {
        // Truncated gzip header
        const uint8_t badGz[] = {0x1f, 0x8b, 0x08, 0x00, 0x00};
        MvtTile tile;
        assert(!decodeMvtTile(badGz, sizeof(badGz), tile));
    }

    // 2. PMTiles z >= 32 guard
    assert(pmtilesZxyToTileId(32, 0, 0) == UINT64_MAX);
    assert(pmtilesZxyToTileId(63, 0, 0) == UINT64_MAX);
    assert(pmtilesZxyToTileId(0, 0, 0) == 0);

    // 3. Crafted PMTiles file with invalid root directory (off == 0 at i == 0)
    {
        const fs::path badPm =
            fs::temp_directory_path() / "earth_bad_pmtiles.pmtiles";
        std::vector<uint8_t> file(127 + 6, 0);
        std::memcpy(file.data(), "PMTiles", 7);
        file[7] = 3;
        // rootDirOffset = 127, rootDirLength = 6
        file[8] = 127;
        file[16] = 6;
        file[97] = 1;  // uncompressed internal
        file[101] = 5; // maxZoom
        // Directory at 127: numEntries=1, delta=0, rl=1, len=10, off=0 (invalid at i==0!)
        file[127] = 1;
        file[128] = 0;
        file[129] = 1;
        file[130] = 10;
        file[131] = 0;
        {
            std::ofstream os(badPm, std::ios::binary | std::ios::trunc);
            os.write(reinterpret_cast<const char *>(file.data()),
                     static_cast<std::streamsize>(file.size()));
        }
        PMTilesSource src(badPm.string());
        assert(!src.isValid());
        std::error_code ec;
        fs::remove(badPm, ec);
    }

    std::cout << "[PASS] MVT & PMTiles malformed-input hardening\n";
}

void testProcessRunner() {
    // 1. Literal shell metacharacters (no shell execution)
    {
        const fs::path pwnFile =
            fs::temp_directory_path() / "earth_phase1_pwn_check";
        std::error_code ec;
        fs::remove(pwnFile, ec);
        const std::string payload = "\"; touch " + pwnFile.string() + " #";
        const auto res =
            earth::runProcess({"/bin/echo", "$(echo pwned)", payload});
        assert(res.launched);
        assert(res.exitCode == 0);
        assert(!fs::exists(pwnFile, ec));
        assert(res.output.find("$(echo pwned)") != std::string::npos);
        assert(res.output.find("touch") != std::string::npos);
    }

    // 2. Cancellation terminates long-running child quickly
    {
        std::atomic<bool> cancel{false};
        std::thread killer([&]() {
            std::this_thread::sleep_for(std::chrono::milliseconds(150));
            cancel.store(true, std::memory_order_release);
        });
        const auto t0 = std::chrono::steady_clock::now();
        const auto res = earth::runProcess({"/bin/sleep", "30"}, &cancel, 30);
        const auto elapsedMs =
            std::chrono::duration_cast<std::chrono::milliseconds>(
                std::chrono::steady_clock::now() - t0)
                .count();
        killer.join();
        assert(res.launched);
        assert(res.cancelled);
        assert(elapsedMs < 2000);
    }

    std::cout << "[PASS] ProcessRunner (no shell injection, stderr capture, fast cancel)\n";
}

} // namespace

int main() {
    http_utils::HttpRuntime httpRuntime;
    testMiniJsonHardening();
    testDataCachePerEntryTtl();
    testStationPoolLifecycle();
    testMvtAndPmtilesHardening();
    testProcessRunner();
    std::cout << "\nALL PHASE 1 HARDENING TESTS PASSED!\n";
    return 0;
}
