#pragma once

#include "navref/gnss/precise_products.hpp"

#include <istream>

namespace navref::io {

[[nodiscard]] gnss::Sp3Data read_sp3(std::istream& stream, const std::string& source_id);
[[nodiscard]] gnss::ClockData read_clk(std::istream& stream, const std::string& source_id,
                                     bool assume_gps_if_unspecified = false);

}
