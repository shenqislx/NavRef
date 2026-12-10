#pragma once

#include "navref/core/gnss_time.hpp"
#include "navref/math/atlas.hpp"

#include <Eigen/Core>

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace navref::gnss {

struct GridAxis {
    double first_deg;
    double step_deg;
    std::size_t count;
};

struct TecMap {
    GnssTime time;
    int map_number;
    std::vector<std::optional<double>> tec;
    std::vector<std::optional<double>> rms;
};

struct IonexData {
    std::string source_id;
    std::string mapping_function;
    double base_radius_m;
    double shell_height_m;
    GridAxis latitude;
    GridAxis longitude;
    int gps_minus_utc_s;
    std::vector<TecMap> maps;
};

struct LookAngles {
    double azimuth_rad;
    double elevation_rad;
};

[[nodiscard]] LookAngles look_angles(const atlas::GeodeticPosition& receiver,
                                    const Eigen::Vector3d& line_of_sight_ecef);

enum class GimInterpolation { EarthFixed, SunFixed };
struct GimPolicy {
    double max_gap_s{7200.0};
    GimInterpolation interpolation{GimInterpolation::SunFixed};
};

enum class GimStatus { Success, OutsideTimeCoverage, Gap, OutsideGrid, MissingCell, InvalidInput };

struct GimEstimate {
    double delay_l1_m;
    std::optional<double> rms_l1_m;
    double vtec_tecu;
    double mapping_factor;
    double ipp_latitude_rad;
    double ipp_longitude_rad;
    GnssTime first_epoch;
    GnssTime second_epoch;
    std::string first_source;
    std::string second_source;
};

struct GimResult {
    GimStatus status;
    std::optional<GimEstimate> estimate;
};

class GimProvider {
public:
    explicit GimProvider(std::vector<IonexData> products);

    [[nodiscard]] GimResult evaluate(GnssTime time,
        const atlas::GeodeticPosition& receiver, LookAngles angles,
        const GimPolicy& policy = {}) const;

private:
    std::vector<IonexData> products_;
    std::map<GnssTime, std::pair<std::size_t, std::size_t>> epochs_;
};

struct SurfaceWeather {
    double pressure_hpa;
    double temperature_k;
    double relative_humidity;
};

[[nodiscard]] std::optional<double> saastamoinen_delay_m(
    const atlas::GeodeticPosition& receiver, double elevation_rad,
    const SurfaceWeather& weather);

}
