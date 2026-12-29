#include "gp_datasets.hpp"

#include <curl/curl.h>

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>

namespace {

struct AirQualityCity {
    double latDeg;
    double lonDeg;
    double fallbackPm25; // Realistic annual-average / typical PM2.5 (ug/m^3)
    const char *label;
};

// 42 major global & European cities for live Curated Air Quality PM2.5.
constexpr AirQualityCity kAirQualityCities[] = {
    // Europe (18)
    {47.3769, 8.5417, 8.5, "Zurich"},
    {49.6117, 6.1319, 9.2, "Luxembourg"},
    {45.4642, 9.1900, 19.5, "Milan"},
    {48.1351, 11.5820, 10.4, "Munich"},
    {48.8566, 2.3522, 11.8, "Paris"},
    {51.5074, -0.1278, 9.6, "London"},
    {40.4168, -3.7038, 10.2, "Madrid"},
    {52.2297, 21.0122, 17.8, "Warsaw"},
    {37.9838, 23.7275, 16.4, "Athens"},
    {52.5200, 13.4050, 11.2, "Berlin"},
    {52.3676, 4.9041, 10.1, "Amsterdam"},
    {48.2082, 16.3738, 11.5, "Vienna"},
    {50.0755, 14.4378, 13.4, "Prague"},
    {59.3293, 18.0686, 5.4, "Stockholm"},
    {59.9139, 10.7522, 6.1, "Oslo"},
    {41.9028, 12.4964, 14.2, "Rome"},
    {41.0082, 28.9784, 19.8, "Istanbul"},
    {44.4268, 26.1025, 16.9, "Bucharest"},

    // North America (6)
    {40.7128, -74.0060, 8.8, "New York"},
    {34.0522, -118.2437, 12.4, "Los Angeles"},
    {41.8781, -87.6298, 9.5, "Chicago"},
    {43.6532, -79.3832, 7.6, "Toronto"},
    {19.4326, -99.1332, 21.5, "Mexico City"},
    {49.2827, -123.1207, 6.2, "Vancouver"},

    // South America (4)
    {-23.5505, -46.6333, 14.8, "Sao Paulo"},
    {-34.6037, -58.3816, 11.9, "Buenos Aires"},
    {-33.4489, -70.6693, 22.3, "Santiago"},
    {4.7110, -74.0721, 15.6, "Bogota"},

    // Asia & Middle East (9)
    {28.6139, 77.2090, 78.5, "New Delhi"},
    {19.0760, 72.8777, 42.0, "Mumbai"},
    {39.9042, 116.4074, 34.5, "Beijing"},
    {31.2304, 121.4737, 29.2, "Shanghai"},
    {35.6762, 139.6503, 10.6, "Tokyo"},
    {37.5665, 126.9780, 18.4, "Seoul"},
    {13.7563, 100.5018, 24.8, "Bangkok"},
    {1.3521, 103.8198, 13.5, "Singapore"},
    {25.2048, 55.2708, 38.0, "Dubai"},

    // Africa (3)
    {30.0444, 31.2357, 46.5, "Cairo"},
    {6.5244, 3.3792, 39.0, "Lagos"},
    {-26.2041, 28.0473, 21.2, "Johannesburg"},

    // Oceania (2)
    {-33.8688, 151.2093, 6.8, "Sydney"},
    {-36.8485, 174.7633, 5.9, "Auckland"},
};

constexpr size_t kNumAirQualityCities =
    sizeof(kAirQualityCities) / sizeof(kAirQualityCities[0]);

} // namespace

std::vector<GeoObservation> makeGdpPerCapitaDataset() {
    // Curated World Bank / Eurostat regional (NUTS-2 / metro) GDP per capita
    // in PPP USD (circa 2023-2024). Dense European coverage plus global
    // metropolitan & national anchors for smooth spherical kriging.
    return {
        // --- Western & Central Europe (Eurostat NUTS-2 / Metro anchors) ---
        {49.6117, 6.1319, 143000.0, "Luxembourg"},
        {47.3769, 8.5417, 128000.0, "Zurich"},
        {46.2044, 6.1432, 122000.0, "Geneva"},
        {47.5596, 7.5886, 118000.0, "Basel"},
        {53.3498, -6.2603, 133000.0, "Dublin"},
        {51.8985, -8.4756, 105000.0, "Cork"},
        {51.5074, -0.1278, 96000.0, "London"},
        {55.9533, -3.1883, 66000.0, "Edinburgh"},
        {53.4808, -2.2426, 54000.0, "Manchester"},
        {52.4862, -1.8904, 49000.0, "Birmingham"},
        {48.8566, 2.3522, 89000.0, "Paris (Ile-de-France)"},
        {45.7640, 4.8357, 63000.0, "Lyon"},
        {43.6047, 1.4442, 59000.0, "Toulouse"},
        {43.2965, 5.3698, 52000.0, "Marseille"},
        {50.6292, 3.0573, 48000.0, "Lille"},
        {50.8503, 4.3517, 91000.0, "Brussels"},
        {51.2194, 4.4025, 76000.0, "Antwerp"},
        {52.3676, 4.9041, 89000.0, "Amsterdam (North Holland)"},
        {51.9244, 4.4777, 75000.0, "Rotterdam"},
        {48.1351, 11.5820, 92000.0, "Munich (Upper Bavaria)"},
        {53.5511, 9.9937, 88000.0, "Hamburg"},
        {50.1109, 8.6821, 85000.0, "Frankfurt (Hesse)"},
        {48.7758, 9.1829, 80000.0, "Stuttgart"},
        {51.2277, 6.7735, 73000.0, "Dusseldorf"},
        {52.5200, 13.4050, 64000.0, "Berlin"},
        {51.3397, 12.3731, 51000.0, "Leipzig"},
        {48.2082, 16.3738, 78000.0, "Vienna"},
        {47.8095, 13.0550, 74000.0, "Salzburg"},

        // --- Northern Europe ---
        {59.9139, 10.7522, 104000.0, "Oslo"},
        {58.9700, 5.7331, 98000.0, "Stavanger"},
        {55.6761, 12.5683, 82000.0, "Copenhagen"},
        {59.3293, 18.0686, 79000.0, "Stockholm"},
        {57.7089, 11.9746, 66000.0, "Gothenburg"},
        {60.1699, 24.9384, 68000.0, "Helsinki"},
        {64.1466, -21.9426, 74000.0, "Reykjavik"},

        // --- Southern Europe (Italy, Iberia, Greece) ---
        {45.4642, 9.1900, 74000.0, "Milan (Lombardy)"},
        {46.4983, 11.3548, 78000.0, "Bolzano (South Tyrol)"},
        {44.4949, 11.3426, 68000.0, "Bologna (Emilia-Romagna)"},
        {41.9028, 12.4964, 64000.0, "Rome (Lazio)"},
        {45.0703, 7.6869, 58000.0, "Turin (Piedmont)"},
        {40.8518, 14.2681, 36000.0, "Naples (Campania)"},
        {38.1157, 13.3615, 34000.0, "Palermo (Sicily)"},
        {40.4168, -3.7038, 64000.0, "Madrid"},
        {41.3874, 2.1686, 60000.0, "Barcelona (Catalonia)"},
        {43.2630, -2.9350, 62000.0, "Bilbao (Basque Country)"},
        {37.3891, -5.9845, 39000.0, "Seville (Andalusia)"},
        {38.7223, -9.1393, 52000.0, "Lisbon"},
        {41.1579, -8.6291, 42000.0, "Porto"},
        {37.9838, 23.7275, 46000.0, "Athens (Attica)"},
        {40.6401, 22.9444, 34000.0, "Thessaloniki"},

        // --- Central-Eastern & Southeastern Europe ---
        {50.0755, 14.4378, 79000.0, "Prague"},
        {52.2297, 21.0122, 74000.0, "Warsaw (Masovia)"},
        {50.0647, 19.9450, 49000.0, "Krakow"},
        {48.1486, 17.1077, 68000.0, "Bratislava"},
        {47.4979, 19.0402, 64000.0, "Budapest"},
        {46.0569, 14.5058, 57000.0, "Ljubljana"},
        {45.8150, 15.9819, 54000.0, "Zagreb"},
        {44.4268, 26.1025, 66000.0, "Bucharest"},
        {42.6977, 23.3219, 52000.0, "Sofia"},
        {59.4370, 24.7536, 53000.0, "Tallinn"},
        {56.9496, 24.1052, 46000.0, "Riga"},
        {54.6872, 25.2797, 56000.0, "Vilnius"},
        {44.7866, 20.4489, 32000.0, "Belgrade"},
        {50.4501, 30.5234, 18000.0, "Kyiv"},
        {41.0082, 28.9784, 48000.0, "Istanbul"},
        {39.9334, 32.8597, 42000.0, "Ankara"},

        // --- North America ---
        {37.7749, -122.4194, 135000.0, "San Francisco Bay Area"},
        {40.7128, -74.0060, 112000.0, "New York"},
        {47.6062, -122.3321, 110000.0, "Seattle"},
        {42.3601, -71.0589, 106000.0, "Boston"},
        {38.9072, -77.0369, 104000.0, "Washington DC"},
        {30.2672, -97.7431, 95000.0, "Austin"},
        {41.8781, -87.6298, 88000.0, "Chicago"},
        {34.0522, -118.2437, 87000.0, "Los Angeles"},
        {39.7392, -104.9903, 86000.0, "Denver"},
        {33.7490, -84.3880, 79000.0, "Atlanta"},
        {25.7617, -80.1918, 76000.0, "Miami"},
        {43.6532, -79.3832, 72000.0, "Toronto"},
        {51.0447, -114.0719, 82000.0, "Calgary"},
        {49.2827, -123.1207, 66000.0, "Vancouver"},
        {45.5017, -73.5673, 61000.0, "Montreal"},
        {19.4326, -99.1332, 36000.0, "Mexico City"},
        {25.6866, -100.3161, 42000.0, "Monterrey"},

        // --- Latin America ---
        {8.9824, -79.5199, 40000.0, "Panama City"},
        {-33.4489, -70.6693, 34000.0, "Santiago"},
        {-34.9011, -56.1645, 34000.0, "Montevideo"},
        {-34.6037, -58.3816, 32000.0, "Buenos Aires"},
        {-23.5505, -46.6333, 29000.0, "Sao Paulo"},
        {-22.9068, -43.1729, 25000.0, "Rio de Janeiro"},
        {4.7110, -74.0721, 24000.0, "Bogota"},
        {-12.0464, -77.0428, 19000.0, "Lima"},
        {-16.4897, -68.1193, 11000.0, "La Paz"},

        // --- Middle East & Asia ---
        {1.3521, 103.8198, 141000.0, "Singapore"},
        {25.2854, 51.5310, 121000.0, "Doha"},
        {24.4539, 54.3773, 102000.0, "Abu Dhabi"},
        {25.2048, 55.2708, 92000.0, "Dubai"},
        {24.7136, 46.6753, 68000.0, "Riyadh"},
        {32.0853, 34.7818, 62000.0, "Tel Aviv"},
        {25.0330, 121.5654, 76000.0, "Taipei"},
        {22.3193, 114.1694, 75000.0, "Hong Kong"},
        {35.6762, 139.6503, 62000.0, "Tokyo"},
        {34.6937, 135.5023, 52000.0, "Osaka"},
        {37.5665, 126.9780, 60000.0, "Seoul"},
        {22.5431, 114.0579, 51000.0, "Shenzhen"},
        {31.2304, 121.4737, 49000.0, "Shanghai"},
        {39.9042, 116.4074, 48000.0, "Beijing"},
        {30.5728, 104.0668, 26000.0, "Chengdu"},
        {3.1390, 101.6869, 44000.0, "Kuala Lumpur"},
        {13.7563, 100.5018, 28000.0, "Bangkok"},
        {-6.2088, 106.8456, 24000.0, "Jakarta"},
        {10.8231, 106.6297, 18000.0, "Ho Chi Minh City"},
        {14.5995, 120.9842, 16000.0, "Manila"},
        {12.9716, 77.5946, 19000.0, "Bengaluru"},
        {19.0760, 72.8777, 18000.0, "Mumbai"},
        {28.6139, 77.2090, 17000.0, "New Delhi"},
        {23.8103, 90.4125, 9500.0, "Dhaka"},
        {24.8607, 67.0011, 7200.0, "Karachi"},
        {43.2220, 76.8512, 42000.0, "Almaty"},

        // --- Africa ---
        {-26.2041, 28.0473, 24000.0, "Johannesburg"},
        {-33.9249, 18.4241, 22000.0, "Cape Town"},
        {30.0444, 31.2357, 19000.0, "Cairo"},
        {36.7538, 3.0588, 17000.0, "Algiers"},
        {36.8065, 10.1815, 15000.0, "Tunis"},
        {33.5731, -7.5898, 13000.0, "Casablanca"},
        {6.5244, 3.3792, 9800.0, "Lagos"},
        {5.6037, -0.1870, 8200.0, "Accra"},
        {-1.2921, 36.8219, 7500.0, "Nairobi"},
        {9.0320, 38.7469, 4200.0, "Addis Ababa"},
        {-4.4419, 15.2663, 2100.0, "Kinshasa"},

        // --- Oceania ---
        {-31.9505, 115.8605, 82000.0, "Perth"},
        {-33.8688, 151.2093, 76000.0, "Sydney"},
        {-37.8136, 144.9631, 71000.0, "Melbourne"},
        {-36.8485, 174.7633, 56000.0, "Auckland"},
    };
}

std::vector<GeoObservation>
fetchAirQualityDataset(const std::string &cacheDir) {
    (void)cacheDir;
    std::vector<GeoObservation> result;
    result.reserve(kNumAirQualityCities);
    for (size_t i = 0; i < kNumAirQualityCities; ++i) {
        const auto &c = kAirQualityCities[i];
        result.push_back(GeoObservation{c.latDeg, c.lonDeg, c.fallbackPm25,
                                        c.label});
    }
    return result;
}
