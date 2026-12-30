#include "config_providers.hpp"
#include "eu_extra_providers.hpp"
#include "station_provider.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace fs = std::filesystem;

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": "      \
                      << #cond << '\n';                                        \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

namespace {

void writeFile(const fs::path &p, const std::string &content) {
    std::error_code ec;
    fs::create_directories(p.parent_path(), ec);
    std::ofstream out(p, std::ios::binary | std::ios::trunc);
    CHECK(static_cast<bool>(out));
    out << content;
}

void testCatalunyaXemaPressureRefAndKeepGuard() {
    const std::string metaJson = R"([
        {"codi_estacio":"YN","latitud":"42.1","longitud":"1.8","altitud":"10000"},
        {"codi_estacio":"SL","latitud":"41.3","longitud":"2.1","altitud":"0"}
    ])";
    const std::string obsJson = R"([
        {"codi_estacio":"YN","codi_variable":"34","valor_lectura":"904.2","data_lectura":"2026-12-29T23:00:00.000"},
        {"codi_estacio":"SL","codi_variable":"33","valor_lectura":"82.0","data_lectura":"2026-12-29T23:00:00.000"}
    ])";

    std::vector<StationObs> out;
    CHECK(parseCatalunyaXemaJson(metaJson, obsJson, out));
    CHECK(out.size() == 2);

    bool foundYN = false;
    bool foundSL = false;
    for (const auto &obs : out) {
        if (obs.stationId == "XEMA_YN") {
            foundYN = true;
            CHECK(obs.hasElevation);
            CHECK(std::abs(obs.elevationM - 1000.0) < 1e-6);
            CHECK(obs.pressureHpa.has_value());
            CHECK(std::abs(*obs.pressureHpa - 904.2) < 1e-6);
            CHECK(obs.pressureRef == 2); // PressureRef::Station
        } else if (obs.stationId == "XEMA_SL") {
            foundSL = true;
            CHECK(obs.hasElevation);
            CHECK(std::abs(obs.elevationM - 0.0) < 1e-6);
            CHECK(obs.humidityPct.has_value());
            CHECK(std::abs(*obs.humidityPct - 82.0) < 1e-6);
        }
    }
    CHECK(foundYN && foundSL);
}

void testMeteoFrancePressureRefAndKeepGuard() {
    const std::string odsJson = R"({
        "results": [
            {"numer_sta":"07005","coordonnees":{"lat":50.1,"lon":1.8},"altitude":70,"date":"2026-12-29T23:00:00Z","pmer":101500,"u":88},
            {"numer_sta":"07481","coordonnees":{"lat":45.7,"lon":5.0},"altitude":240,"date":"2026-12-29T23:00:00Z","pres":98500},
            {"numer_sta":"07510","coordonnees":{"lat":44.8,"lon":-0.7},"altitude":0,"date":"2026-12-29T23:00:00Z","u":91}
        ]
    })";
    std::vector<StationObs> out;
    CHECK(parseMeteoFranceOdsSynopJson(odsJson, out));
    CHECK(out.size() == 3);

    for (const auto &obs : out) {
        CHECK(obs.hasElevation);
        if (obs.stationId == "MF_07005") {
            CHECK(obs.pressureHpa.has_value());
            CHECK(std::abs(*obs.pressureHpa - 1015.0) < 1e-6);
            CHECK(obs.pressureRef == 1); // Mslp
        } else if (obs.stationId == "MF_07481") {
            CHECK(obs.pressureHpa.has_value());
            CHECK(std::abs(*obs.pressureHpa - 985.0) < 1e-6);
            CHECK(obs.pressureRef == 2); // Station
        } else if (obs.stationId == "MF_07510") {
            CHECK(obs.humidityPct.has_value());
            CHECK(std::abs(*obs.humidityPct - 91.0) < 1e-6);
        }
    }
}

void testGenericJsonWindUnitsAndVarMask() {
    const fs::path tmpDir = fs::temp_directory_path() / "test_global_providers";
    std::error_code ec;
    fs::remove_all(tmpDir, ec);

    // 1. Test parseVarMask with precip and snow
    const fs::path cfgPath = tmpDir / "providers.json";
    writeFile(cfgPath, R"({
        "providers": [{
            "id": "unit_kmh_test",
            "name": "Unit Kmh Test",
            "adapter": "generic_json",
            "url": "https://invalid.example.test/none.json",
            "vars": ["temp", "wind", "precip", "snow", "pressure", "humidity"],
            "wind_unit": "kmh",
            "fields": {
                "items": "items",
                "id": "id",
                "lat": "lat",
                "lon": "lon",
                "elev": "elev",
                "temp": "t",
                "wind": "w"
            }
        }]
    })");

    StationProviderPool pool;
    CHECK(loadConfiguredProviders(cfgPath.string(), pool) == 1);

    // Write fresh cached payload for GenericJsonOrOgcAdapter
    writeFile(tmpDir / "providers" / "unit_kmh_test.json", R"({
        "items": [
            {"id": "S1", "lat": 45.0, "lon": 12.0, "elev": 0.0, "t": 15.0, "w": 36.0}
        ]
    })");

    // Also test direct makeConfiguredProvider with mph
    ConfiguredProviderSpec spec;
    spec.id = "unit_mph_test";
    spec.name = "Unit Mph Test";
    spec.adapter = "generic_json";
    spec.url = "https://invalid.example.test/none.json";
    spec.vars = VarMask::Temp | VarMask::Wind | VarMask::Precip | VarMask::Snow;
    spec.windUnit = "mph";
    spec.itemsPath = "items";
    spec.idField = "id";
    spec.latField = "lat";
    spec.lonField = "lon";
    spec.elevField = "elev";
    spec.tempField = "t";
    spec.windField = "w";

    writeFile(tmpDir / "providers" / "unit_mph_test.json", R"({
        "items": [
            {"id": "S2", "lat": 40.0, "lon": -105.0, "elev": 0.0, "t": 10.0, "w": 10.0}
        ]
    })");

    auto pMph = makeConfiguredProvider(spec);
    CHECK(hasVar(pMph->supportedVars(), WeatherVar::Precip));
    std::vector<StationObs> out;
    CHECK(pMph->fetchLatest(tmpDir.string(), out));
    CHECK(out.size() == 1);
    CHECK(out[0].hasElevation);
    CHECK(out[0].windSpeedMs.has_value());
    CHECK(std::abs(*out[0].windSpeedMs - 10.0 * 0.44704) < 1e-4);

    // Test kmh via another spec
    spec.id = "unit_kmh_test";
    spec.windUnit = "kmh";
    auto pKmh = makeConfiguredProvider(spec);
    out.clear();
    CHECK(pKmh->fetchLatest(tmpDir.string(), out));
    CHECK(out.size() == 1);
    CHECK(out[0].hasElevation);
    CHECK(std::abs(*out[0].windSpeedMs - 10.0) < 1e-4);

    fs::remove_all(tmpDir, ec);
}

void testSensorCommunityAndIpmaFromCache() {
    const fs::path tmpDir = fs::temp_directory_path() / "test_sc_ipma";
    std::error_code ec;
    fs::remove_all(tmpDir, ec);

    // Sensor.Community Bbox: pressure-only sensor at altitude 0
    writeFile(tmpDir / "providers" / "sc_44_46_10_12.json", R"([
        {
            "location": {"id": 999, "latitude": "45.1", "longitude": "11.2", "altitude": "0", "indoor": 0},
            "timestamp": "2026-12-29 23:00:00",
            "sensordatavalues": [
                {"value_type": "pressure", "value": "101325.0"}
            ]
        }
    ])");

    auto sc = makeSensorCommunityProvider();
    std::vector<StationObs> out;
    CHECK(sc->fetchViewport(GeoBounds{44.5, 45.5, 10.5, 11.5}, tmpDir.string(),
                            out));
    CHECK(out.size() == 1);
    CHECK(out[0].hasElevation);
    CHECK(out[0].pressureHpa.has_value());
    CHECK(std::abs(*out[0].pressureHpa - 1013.25) < 1e-3);
    CHECK(out[0].pressureRef == 2); // Station

    // IPMA: humidity/pressure/precip-only station + m/s wind
    writeFile(tmpDir / "providers" / "ipma_stns.json", R"([
        {"geometry": {"coordinates": [-9.1, 38.7]}, "properties": {"idEstacao": 1210881}},
        {"geometry": {"coordinates": [-8.6, 41.1]}, "properties": {"idEstacao": 1200545}}
    ])");
    writeFile(tmpDir / "providers" / "ipma_obs.json", R"({
        "2026-12-29T23:00": {
            "1210881": {"temperatura": 12.3, "intensidadeVento": 1.5, "humidade": 91.0, "pressao": 1025.2, "precAcumulada": 2.4},
            "1200545": {"temperatura": -99.0, "intensidadeVento": -99.0, "humidade": 88.0, "pressao": 1021.0, "precAcumulada": 0.5}
        }
    })");

    auto ipma = makeIpmaProvider();
    CHECK(hasVar(ipma->supportedVars(), WeatherVar::Humidity));
    CHECK(hasVar(ipma->supportedVars(), WeatherVar::Pressure));
    CHECK(hasVar(ipma->supportedVars(), WeatherVar::Precip));
    out.clear();
    CHECK(ipma->fetchLatest(tmpDir.string(), out));
    CHECK(out.size() == 2);
    for (const auto &obs : out) {
        if (obs.stationId == "IPMA_1210881") {
            CHECK(obs.windSpeedMs.has_value());
            CHECK(std::abs(*obs.windSpeedMs - 1.5) < 1e-6);
            CHECK(obs.pressureRef == 1);
            CHECK(obs.precipMmH.has_value());
            CHECK(std::abs(*obs.precipMmH - 2.4) < 1e-6);
        } else if (obs.stationId == "IPMA_1200545") {
            CHECK(!obs.tempC.has_value());
            CHECK(obs.humidityPct.has_value());
            CHECK(obs.pressureHpa.has_value());
            CHECK(obs.precipMmH.has_value());
        }
    }

    fs::remove_all(tmpDir, ec);
}

} // namespace

int main() {
    testCatalunyaXemaPressureRefAndKeepGuard();
    testMeteoFrancePressureRefAndKeepGuard();
    testGenericJsonWindUnitsAndVarMask();
    testSensorCommunityAndIpmaFromCache();
    std::cout << "[PASS] All global provider tests passed!\n";
    return 0;
}
