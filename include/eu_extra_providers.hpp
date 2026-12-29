#pragma once

#include "station_provider.hpp"

#include <string>
#include <vector>

// Registers zero-auth & optional-API-key official European NMHS / regional
// meteorological & solar ground-station providers (Poland IMGW, Hungary
// HungaroMet, Romania ANM, Spain MeteoGalicia, Spain Catalunya XEMA, Spain
// AEMET OpenData [optional AEMET_API_KEY], France Météo-France SYNOP +
// optional portail-api [METEOFRANCE_API_KEY], Croatia DHMZ, Iceland IMO,
// Ireland Met Eireann, Finland FMI, Belgium RMI/KMI, Italy Alto Adige SIAG,
// Italy ARPA Lombardia, Italy MeteoTrentino).
void registerExtraEuProviders(StationProviderPool &pool);

// Pure JSON parser helpers exposed for deterministic unit testing with fixtures.
bool parseMeteoFranceOdsSynopJson(const std::string &jsonBody,
                                  std::vector<StationObs> &out);
bool parseMeteoFrancePortailJson(const std::string &jsonBody,
                                 std::vector<StationObs> &out);
bool parseAemetConventionalJson(const std::string &jsonBody,
                                std::vector<StationObs> &out);
bool parseCatalunyaXemaJson(const std::string &metaJson,
                            const std::string &obsJson,
                            std::vector<StationObs> &out);
