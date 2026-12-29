#include "composite_dataset.hpp"
#include "kriging_suite.hpp"
#include "map_style.hpp"
#include "mvt.hpp"
#include "pmtiles_source.hpp"
#include "tile_geometry.hpp"
#include "tile_id.hpp"
#include "tile_source.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": "      \
                      << #cond << '\n';                                        \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

namespace {

void testMercatorRoundTrip() {
    const double testCoords[][2] = {
        {0.0, 0.0},
        {45.4642, 9.1900},    // Milan
        {35.6762, 139.6503},  // Tokyo
        {-33.8688, 151.2093}, // Sydney
        {40.7128, -74.0060},  // New York
        {80.0, -179.5},       // Near pole + antimeridian
    };

    for (uint8_t z : {uint8_t{1}, uint8_t{5}, uint8_t{12}, uint8_t{14}}) {
        for (const auto &c : testCoords) {
            const double tx = lonToTileX(c[1], z);
            const double ty = latToTileY(c[0], z);
            const double lonBack = tileXToLon(tx, z);
            const double latBack = tileYToLat(ty, z);
            CHECK(std::abs(lonBack - c[1]) < 1e-6);
            CHECK(std::abs(latBack - c[0]) < 1e-6);
        }
    }
    std::cout << "[PASS] Web Mercator round-trip\n";
}

void testPMTilesHilbertSpec() {
    // Official PMTiles v3 Hilbert-curve spec vectors
    CHECK(pmtilesZxyToTileId(0, 0, 0) == 0);
    CHECK(pmtilesZxyToTileId(1, 0, 0) == 1);
    CHECK(pmtilesZxyToTileId(1, 0, 1) == 2);
    CHECK(pmtilesZxyToTileId(1, 1, 1) == 3);
    CHECK(pmtilesZxyToTileId(1, 1, 0) == 4);
    CHECK(pmtilesZxyToTileId(2, 0, 0) == 5);
    CHECK(pmtilesZxyToTileId(2, 1, 0) == 6);
    CHECK(pmtilesZxyToTileId(2, 1, 1) == 7);
    CHECK(pmtilesZxyToTileId(2, 0, 1) == 8);
    std::cout << "[PASS] PMTiles v3 Hilbert curve spec vectors\n";
}

void testOpenFreeMapLiveDecode() {
    OpenFreeMapSource src(".cache/tiles");
    std::vector<uint8_t> raw;
    const bool fetched = src.fetchTile({1, 1, 0}, raw);
    CHECK(fetched && !raw.empty());

    MvtTile tile;
    const bool decoded = decodeMvtTile(raw.data(), raw.size(), tile);
    CHECK(decoded);
    CHECK(tile.layers.count("water") > 0);
    CHECK(tile.layers.count("boundary") > 0);

    MapStyle style;
    BuiltTileGeometry geom = buildTileGeometry({1, 1, 0}, tile, style);
    CHECK(!geom.baseVerts.empty());
    CHECK(!geom.overlayVerts.empty());

    const auto labels = extractTileLabels({1, 1, 0}, tile);
    CHECK(!labels.empty());

    std::cout << "[PASS] OpenFreeMap MVT decode, triangulation & labels: "
              << tile.layers.size() << " layers, " << geom.baseVerts.size()
              << " base verts, " << geom.overlayVerts.size()
              << " overlay verts, " << labels.size() << " labels\n";
}

class MockHistoryDataset : public IDataset {
  public:
    MockHistoryDataset(std::string id, std::vector<DataPoint> pts)
        : pts_(std::move(pts)) {
        cfg_.id = std::move(id);
        cfg_.name = cfg_.id;
        cfg_.unit = "C";
    }

    const DatasetDisplayConfig &displayConfig() const override { return cfg_; }
    bool fetchOrUpdate(const std::string &) override { return true; }
    const std::vector<DataPoint> &points() const override { return pts_; }
    bool supportsHistory() const override { return true; }

    bool fetchStationHistory(const std::vector<std::string> &stationIds,
                             int64_t startUtc, int64_t endUtc,
                             const std::string &,
                             std::vector<DataPoint> &outHistory,
                             std::function<void(float)> progressCb) override {
        routedIds_.insert(routedIds_.end(), stationIds.begin(),
                          stationIds.end());
        for (const auto &sid : stationIds) {
            for (const auto &p : pts_) {
                if (p.stationId == sid) {
                    DataPoint h = p;
                    h.timestampSec = (startUtc + endUtc) / 2;
                    outHistory.push_back(h);
                }
            }
        }
        if (progressCb) progressCb(1.0f);
        return !outHistory.empty();
    }

    const std::vector<std::string> &routedIds() const { return routedIds_; }

  private:
    DatasetDisplayConfig cfg_;
    std::vector<DataPoint> pts_;
    std::vector<std::string> routedIds_;
};

void testCompositeDatasetFusion() {
    auto child0 = std::make_unique<MockHistoryDataset>(
        "metar", std::vector<DataPoint>{
                     {"METAR_A", 46.000, 13.000, 100.0, 10.0, 2000},
                     {"METAR_B", 47.000, 14.000, 800.0, 5.0, 2000},
                 });
    auto child1 = std::make_unique<MockHistoryDataset>(
        "synop", std::vector<DataPoint>{
                     // Within ~0.68 km of METAR_A -> should be deduplicated
                     {"SYNOP_DUP", 46.005, 13.005, 105.0, 9.5, 1900},
                     // Distinct mountain station -> should be kept
                     {"SYNOP_C", 46.500, 13.500, 1800.0, 2.0, 2000},
                 });

    MockHistoryDataset *child0Ptr = child0.get();
    MockHistoryDataset *child1Ptr = child1.get();

    DatasetDisplayConfig cfg{};
    cfg.id = "temp_fused";
    cfg.name = "Temperature (METAR + SYNOP)";
    cfg.unit = "C";

    std::vector<std::unique_ptr<IDataset>> children;
    children.push_back(std::move(child0));
    children.push_back(std::move(child1));

    CompositeDataset comp(cfg, std::move(children), {"METAR", "SYNOP"}, 2.0);
    CHECK(comp.fetchOrUpdate(".cache/data"));
    CHECK(comp.points().size() == 3);
    CHECK(comp.sourceSummary() == "2 METAR + 1 SYNOP");
    CHECK(comp.supportsHistory());

    std::vector<DataPoint> hist;
    CHECK(comp.fetchStationHistory({"METAR_A", "SYNOP_C"}, 1000, 3000,
                                   ".cache/data", hist));
    CHECK(hist.size() == 2);
    CHECK(child0Ptr->routedIds().size() == 1 &&
          child0Ptr->routedIds()[0] == "METAR_A");
    CHECK(child1Ptr->routedIds().size() == 1 &&
          child1Ptr->routedIds()[0] == "SYNOP_C");

    std::cout << "[PASS] CompositeDataset merge, 2km dedup, sourceSummary & "
                 "history routing ("
              << comp.sourceSummary() << ")\n";
}

void testQuerySpatioTemporalAt() {
    const int64_t tQuery = 1781524800LL;
    std::vector<KrigingSample> samples = {
        {46.00, 12.00, 100.0, 10.0, tQuery - 3 * 3600, "LAGGED"},
        {46.02, 12.02, 100.0, 20.0, tQuery, "FRESH"},
    };

    VariogramParams vp;
    vp.kernel = KernelType::Matern32;
    vp.nugget = 0.01;
    vp.sill = 16.0;
    vp.rangeKm = 200.0;
    vp.timeRangeHours = 2.0;

    ElevationPrior ep{};
    ep.enabled = false;

    LocalKriging krig;
    krig.build(samples, vp, ep);

    // At tQuery, FRESH should dominate 3h-old LAGGED even at LAGGED's coordinates
    const KrigingResult rNow =
        krig.querySpatioTemporalAt(46.00, 12.00, 100.0, tQuery, 8);
    CHECK(rNow.valid);
    CHECK(rNow.stationsUsed == 2);
    CHECK(rNow.mean > 15.0);

    // Beyond 3.5 * timeRangeHours (7h), revert to prior-only baseline with elevated stdDev
    const KrigingResult rFar =
        krig.querySpatioTemporalAt(46.00, 12.00, 100.0, tQuery + 10 * 3600, 8);
    CHECK(rFar.valid);
    CHECK(rFar.stationsUsed == 0);
    CHECK(std::abs(rFar.stdDev - std::sqrt(vp.sill + vp.nugget)) < 1e-4);

    std::cout << "[PASS] LocalKriging::querySpatioTemporalAt temporal decay & cutoff\n";
}

} // namespace

int main() {
    testMercatorRoundTrip();
    testPMTilesHilbertSpec();
    testOpenFreeMapLiveDecode();
    testCompositeDatasetFusion();
    testQuerySpatioTemporalAt();
    runKrigingTests();
    return 0;
}
