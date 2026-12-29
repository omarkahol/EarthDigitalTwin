#pragma once

#include "station_provider.hpp"

// Registers additional 100% zero-auth Global / North America / APAC / LATAM
// official meteorological & solar ground-station providers into `pool`:
//  - NOAA GML SURFRAD + SOLRAD (1-min BSRN-grade ReferencePyranometer, StartupBackbone)
//  - US IEM Regional DOT RWIS clusters (8 RegionalLazy clusters, 30 states + ISUSM solar)
//  - IEM Mexico ASOS (MX__ASOS, RegionalLazy)
//  - Texas TexMesonet (Temp + Solar GHI + Wind, RegionalLazy)
//  - Japan JMA AMeDAS (Temp + Wind, RegionalLazy)
//  - Colombia IDEAM (Temp + Wind, RegionalLazy)
//  - Australia BOM FTP (7 state XML feeds, RegionalLazy)
//  - Hong Kong HKO (Temp + Wind + Solar GHI, RegionalLazy)
//  - Singapore NEA (Temp + Wind, RegionalLazy)
void registerExtraGlobalProviders(StationProviderPool &pool);
