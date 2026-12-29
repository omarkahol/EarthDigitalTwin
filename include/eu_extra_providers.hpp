#pragma once

#include "station_provider.hpp"

// Registers 12 zero-auth official European NMHS / regional meteorological &
// solar ground-station providers (Poland IMGW, Hungary HungaroMet, Romania ANM,
// Spain MeteoGalicia, Croatia DHMZ, Iceland IMO, Ireland Met Eireann,
// Finland FMI, Belgium RMI/KMI, Italy Alto Adige SIAG, Italy ARPA Lombardia,
// Italy MeteoTrentino).
void registerExtraEuProviders(StationProviderPool &pool);
