#pragma once

#include "gp_kriging.hpp"

#include <string>
#include <vector>

// Curated Global & European GDP per Capita (PPP USD) dataset (~110 real World
// Bank / Eurostat regional & major city anchor points).
std::vector<GeoObservation> makeGdpPerCapitaDataset();

// Air Quality (PM2.5 in ug/m^3) across ~42 major global & European cities.
std::vector<GeoObservation>
fetchAirQualityDataset(const std::string &cacheDir = ".cache/data");
