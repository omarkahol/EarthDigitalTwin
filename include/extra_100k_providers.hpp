#pragma once

#include "station_provider.hpp"

// Registers additional zero-auth global and regional official weather/solar
// providers:
//   - ItaliaMeteo MeteoHub (all Italian ARPA/DPCN/SIR/MeteoNetwork stations:
//     ~3,300 Temp, ~1,680 Wind, ~400 Solar GHI)
//   - Additional NOAA MADIS Public1 NetCDF-3 surface feeds:
//     LDAD/rwis (~720T, ~700W), LDAD/hfmetar (~1,000T, ~1,010W), LDAD/nepp
//   - DWD Germany Synoptic GeoJSON bulk snapshot (~770T, ~580W, ~150 Solar GHI)
//   - Untapped IEM Global & US ASOS/COOP/DCP networks (~4,000+ Temp/Wind)
void registerExtra100kProviders(StationProviderPool &pool);
