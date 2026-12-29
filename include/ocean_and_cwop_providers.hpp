#pragma once

#include "station_provider.hpp"

// Registers zero-auth Ocean/Maritime & CWOP/APRS-IS weather + solar providers:
//   1. NOAA OSMC ERDDAP Oceans (global ships, moored/drifting buoys, CO-OPS coastal met)
//   2. Irish Marine Institute Weather Buoy Network (IWBNetwork ERDDAP)
//   3. CWOP / APRS-IS Anonymous Weather + Solar Stream (FireNet / CWOP / APRS2)
void registerOceanAndCwopProviders(StationProviderPool &pool);
