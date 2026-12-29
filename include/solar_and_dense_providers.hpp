#pragma once

#include "station_provider.hpp"

#include <memory>

// Registers all zero-auth solar irradiance networks (NLR MIDC, NOAA GML ERDDAP,
// DWD 10-min Solar), dense official regional networks (DWD 10-min Air Temp,
// California CDEC, OMIRL Liguria), and global CrowdQC-filtered citizen IoT
// bulk networks (Sensor.Community Global Bulk v2, OpenSenseMap Global).
void registerSolarAndDenseProviders(StationProviderPool &pool);

std::shared_ptr<IStationProvider> makeOpenSenseMapProvider();
