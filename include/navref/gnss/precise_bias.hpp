#pragma once

#include "navref/gnss/precise_products.hpp"

#include <cstddef>
#include <cstdint>
#include <map>
#include <utility>
#include <optional>
#include <string>
#include <vector>

namespace navref::gnss {

enum class BiasMode { Absolute, Relative };
enum class BiasKind { Osb, Dsb, Isb };
enum class BiasUnit { Nanoseconds, Cycles };

struct BiasRecord {
    BiasKind kind;
    SatelliteId satellite;
    std::string svn;
    std::string obs1;
    std::string obs2;
    GnssTime valid_from;
    GnssTime valid_until;
    BiasUnit unit;
    double estimate;
    double sigma;
    std::optional<double> slope;
    std::optional<double> slope_sigma;
    std::uint64_t source_line;
};

struct BiasSinexData {
    std::string source_id;
    std::string agency;
    BiasMode mode;
    std::string time_system;
    std::optional<std::pair<std::string,std::string>> gps_clock_reference;
    std::vector<BiasRecord> records;
    std::vector<std::string> description;
    std::size_t skipped_records{0};
};

/* Explicit caller attestation of a compatible product datum, not a proof
 * derived from the analysis-center name. Clock source IDs must identify the
 * actual selected CLK sources. The reference is a GPS code IF pair. */
struct ClockBiasBinding {
    std::string datum_id;
    std::vector<std::string> clock_source_ids;
    std::string reference1;
    std::string reference2;
    double consistency_tolerance_ns{0.2};
};

enum class PreciseBiasStatus {
    Success, UnsupportedSignal, IncompatibleClock, MissingBias,
    MissingReference, ConflictingBias, NumericalFailure
};

struct PreciseCodeBias {
    double predicted_range_bias_m;
    double rate_mps;
    GnssTime valid_from;
    GnssTime valid_until;
    std::string svn;
    std::string observation_code;
    std::string source_id;
    std::string datum_id;
    BiasMode mode;
    std::vector<std::uint64_t> source_lines;
};

struct PreciseBiasResult {
    PreciseBiasStatus status;
    std::optional<PreciseCodeBias> bias;
};

class PreciseBiasStore {
public:
    PreciseBiasStore(BiasSinexData product, ClockBiasBinding binding);

    [[nodiscard]] PreciseBiasResult code_bias(
        SatelliteId satellite, SignalId signal, GnssTime time,
        const PreciseClock& clock) const;

private:
    BiasSinexData product_;
    ClockBiasBinding binding_;
    std::map<SatelliteId,std::vector<std::size_t>> index_;
};

}
