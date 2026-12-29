#pragma once

#include "station_provider.hpp"

// Registers NOAA MADIS Public1 zero-auth NetCDF-3 ground-station providers into
// `pool`:
//  - MADIS LDAD/crn      (USCRN reference pyranometers, ReferencePyranometer, StartupBackbone)
//  - MADIS point/maritime (Global buoys & ships, OfficialNMHS, StartupBackbone)
//  - MADIS point/metar    (Global ICAO METARs, OfficialAviation, StartupBackbone)
//  - MADIS LDAD/mesonet   (CWOP/RAWS/state mesonets w/ solarRadiation, OfficialAviation / CitizenIoT for APRSWXNET, RegionalLazy)
//  - MADIS LDAD/hydro     (LDAD hydrologic precip gauges, OfficialNMHS, RegionalLazy)
//  - MADIS LDAD/snow      (LDAD snow depth stations, OfficialNMHS, RegionalLazy)
void registerMadisProviders(StationProviderPool &pool);
