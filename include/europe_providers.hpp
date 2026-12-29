#pragma once

#include "station_provider.hpp"

#include <memory>

// Global backbone providers (100% free, zero API key):
// - MetarProvider: global Aviation Weather Center METAR (Temp + Wind) + IEM history
// - NoaaNdbcProvider: global marine/coastal NDBC buoys (Temp + Wind)
// - NoaaGhcnhProvider: 38,868-station NOAA NCEI GHCNh (viewport-gated Temp + history)
std::shared_ptr<IStationProvider> makeMetarProvider();
std::shared_ptr<IStationProvider> makeNoaaNdbcProvider();
std::shared_ptr<IStationProvider> makeNoaaGhcnhProvider();

// Europe Tier-1 national/regional ground-station providers (100% free, zero API key):
// - GeoSphereTawesProvider: Austria / Alps (Temp, Wind, Solar GHI + 10-min history)
// - MeteoSwissProvider: Switzerland / Alps VQHA80 (Temp, Wind, Solar GHI)
// - FvgProtezioneCivileProvider: Italy Friuli-Venezia Giulia (Temp, Wind, Solar GHI + history)
// - ArsoSloveniaProvider: Slovenia / Eastern Alps (Temp, Wind, Solar GHI)
// - ItaliaMeteoNetworkProvider: Italy nationwide verified stations (Temp, Wind, Solar GHI)
// - BrightSkyDwdProvider: Germany DWD via BrightSky (viewport-gated Temp, Wind, Solar + history)
std::shared_ptr<IStationProvider> makeGeoSphereTawesProvider();
std::shared_ptr<IStationProvider> makeMeteoSwissProvider();
std::shared_ptr<IStationProvider> makeFvgProtezioneCivileProvider();
std::shared_ptr<IStationProvider> makeArsoSloveniaProvider();
std::shared_ptr<IStationProvider> makeItaliaMeteoNetworkProvider();
std::shared_ptr<IStationProvider> makeBrightSkyDwdProvider();

// Creates the default shared StationProviderPool combining the global backbone
// and all Europe Tier-1 providers.
std::shared_ptr<StationProviderPool> createDefaultStationPool();
