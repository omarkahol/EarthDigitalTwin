#pragma once

#include "station_provider.hpp"

// Registers zero-auth IEM (Iowa Environmental Mesonet) mega-providers and
// multi-page ECCC Canada SWOB provider:
//   - IEM WMO_BUFR_SRF global WMO surface SYNOP backbone (~6,000 stations)
//   - IEM USCRN (ReferencePyranometer) + SCAN/OT/VTWAC solar-bearing mesonets
//   - IEM DCP / HADS regional lazy clusters (US, Canada, Mexico, Caribbean:
//     ~5,800+ Temp, ~3,100+ Wind, ~1,650+ Solar GHI)
//   - Remaining US RWIS states (AR, DE, etc., disjoint from global_extra_providers)
//   - US COOP regional lazy clusters
//   - Canada CA_*_ASOS & international gap-filling ASOS regional clusters
//   - Full ECCC Canada SWOB-realtime multi-page provider (~1,180+ Canadian stations)
void registerIemMegaProviders(StationProviderPool &pool);
