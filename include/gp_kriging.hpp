#pragma once

#include <glm/vec3.hpp>

#include <cstddef>
#include <string>
#include <vector>

struct GeoObservation {
    double latDeg{0.0};
    double lonDeg{0.0};
    double value{0.0};
    std::string label;
};

struct GPPrediction {
    double mean{0.0};
    double stdDev{0.0};
};

struct GPHyperparams {
    double lengthScaleKm{1200.0};
    double signalStd{1.0};
    double noiseStd{0.25};
    bool matern52{false};
};

// Spherical Gaussian Process (Simple Kriging around the sample mean priorMean_)
// on S^2 using 3D unit-sphere chordal distance r = ||p_i - p_j||_2 with
// Matérn-3/2 or Matérn-5/2 kernels, which are guaranteed strictly
// positive-definite on S^2.
class SphericalGP {
  public:
    static constexpr double kEarthRadiusKm = 6371.0;

    SphericalGP() = default;

    // Fit GP to observations using mean-centered residuals and Cholesky
    // factorization of (K + noise^2 * I) with automatic jitter fallback.
    void fit(const std::vector<GeoObservation> &obs, const GPHyperparams &hp);

    // Posterior mean and standard deviation at (latDeg, lonDeg).
    GPPrediction predict(double latDeg, double lonDeg) const;

    // Evaluates posterior mean and normalized uncertainty on an equirectangular
    // grid. Fills width * height * 2 floats:
    //   R = posterior mean
    //   G = stdDev / signalStd clamped to [0, 1]
    // Row 0 = +90 deg N, row height-1 = -90 deg S.
    // Col 0 = -180 deg W, col width-1 = +180 deg E.
    // outMin / outMax receive the min and max posterior mean across the grid.
    void evaluateEquirectangularGrid(int width, int height,
                                     std::vector<float> &outRG, float &outMin,
                                     float &outMax) const;

    // Returns up to k nearest observations to (latDeg, lonDeg), sorted by
    // increasing distance on the sphere.
    std::vector<GeoObservation> nearestObservations(double latDeg,
                                                    double lonDeg,
                                                    size_t k) const;

    bool isFitted() const { return fitted_; }
    size_t observationCount() const { return obs_.size(); }
    const std::vector<GeoObservation> &observations() const { return obs_; }
    const GPHyperparams &hyperparams() const { return hp_; }
    double priorMean() const { return priorMean_; }

    static glm::dvec3 latLonToUnitSphere(double latDeg, double lonDeg);
    static double chordalDistance(const glm::dvec3 &a, const glm::dvec3 &b);

  private:
    double kernel(double chordalDist) const;
    bool choleskyFactorize(const std::vector<double> &mat, size_t n,
                           std::vector<double> &outL) const;

    std::vector<GeoObservation> obs_;
    std::vector<glm::dvec3> points_;
    GPHyperparams hp_;
    double priorMean_{0.0};
    double lengthScaleChord_{1200.0 / kEarthRadiusKm};
    double signalVar_{1.0};
    std::vector<double> cholL_; // n x n lower triangular, row-major
    std::vector<double> alpha_; // (K + noise^2 I)^-1 (y - priorMean)
    bool fitted_{false};
};
