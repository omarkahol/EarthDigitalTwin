#pragma once

#include <glm/vec3.hpp>

class EarthCamera {
  public:
    static constexpr double kEarthRadiusMeters = 6'371'000.0;
    static constexpr double kEarthDiameterMeters = 2.0 * kEarthRadiusMeters;
    static constexpr double kMinAltitudeMeters = 25.0;
    static constexpr double kMaxAltitudeMeters = 25'000'000.0;

    EarthCamera();

    // Drag in logical pixels; scales angular speed with current zoom level
    void rotate(double deltaX, double deltaY, double viewportHeight);

    // Exponential zoom toward/away from the surface (never enters interior)
    void zoom(double scrollDelta);

    // Smoothly damps camera state toward targets
    void update(double dtSeconds);

    void reset();

    double latRad() const { return lat_; }
    double lonRad() const { return lon_; }
    double latDeg() const;
    double lonDeg() const;
    double altitudeMeters() const { return altitudeMeters_; }
    double altitudeRadiusUnits() const {
        return altitudeMeters_ / kEarthRadiusMeters;
    }
    double fovYRad() const { return fovY_; }

    // Right-handed orthonormal basis at sub-camera point (lat_, lon_)
    glm::dvec3 surfaceNormal() const;
    glm::dvec3 localEast() const;
    glm::dvec3 localNorth() const;

    // Ground-plane scale at screen center (meters per logical pixel)
    double metersPerPixel(double viewportHeight) const;

    // Approximate angular span visible vertically on the globe (degrees)
    double visibleVerticalDegrees() const;

    // Exact analytical ray-sphere intersection from logical screen coordinates
    bool screenToLatLon(double screenX, double screenY, double viewportW,
                        double viewportH, double &outLatDeg,
                        double &outLonDeg) const;

    // Exact inverse of screenToLatLon: projects (latDeg, lonDeg) to logical screen coordinates
    bool latLonToScreen(double latDeg, double lonDeg, double viewportW,
                        double viewportH, double &outScreenX,
                        double &outScreenY) const;

    void flyTo(double latDeg, double lonDeg, double altitudeMeters);

  private:
    double lat_{0.0};
    double lon_{0.0};
    double altitudeMeters_{0.0};

    double targetLat_{0.0};
    double targetLon_{0.0};
    double targetLogAlt_{0.0};

    double fovY_{0.7853981633974483}; // 45 degrees
};
