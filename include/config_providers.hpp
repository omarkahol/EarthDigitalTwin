#pragma once

#include "station_provider.hpp"

#include <memory>
#include <string>
#include <vector>

struct ConfiguredProviderSpec {
    std::string id;
    std::string name;
    std::string adapter; // "ogc_features", "ogc_edr", "erddap_table", "generic_json", "generic_csv"
    std::string url;
    GeoBounds bounds;
    VarMask vars{VarMask::Temp};
    ProviderTier providerTier{ProviderTier::RegionalLazy};
    QualityTier qualityTier{QualityTier::OfficialNMHS};
    double maxViewportSpanDeg{180.0};
    SolarUnit solarUnit{SolarUnit::Wm2};
    int solarIntervalSec{3600};
    std::string tempUnit{"c"};  // "c" or "f"
    std::string windUnit{"ms"}; // "ms" or "kt"

    // Field/column mappings
    std::string itemsPath;
    std::string idField;
    std::string latField;
    std::string lonField;
    std::string elevField;
    std::string tempField;
    std::string solarField;
    std::string windField;
    std::string timeField;
    std::string indoorField; // optional filter (e.g. Sensor.Community indoor==0)
    char csvDelimiter{','};
};

// Creates a single adapter instance from a ConfiguredProviderSpec.
std::shared_ptr<IStationProvider> makeConfiguredProvider(
    const ConfiguredProviderSpec &spec);

// Parses `assets/providers.json` and registers all enabled zero-auth providers
// into `pool`. Returns the number of providers added.
size_t loadConfiguredProviders(const std::string &jsonPath,
                               StationProviderPool &pool);

// Dedicated zero-auth regional/viewport providers:
std::shared_ptr<IStationProvider> makeSensorCommunityProvider();
std::shared_ptr<IStationProvider> makeSmhiProvider();
std::shared_ptr<IStationProvider> makeIpmaProvider();
