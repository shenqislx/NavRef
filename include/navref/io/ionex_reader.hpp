#pragma once

#include "navref/gnss/gim.hpp"

#include <istream>
#include <string>

namespace navref::io {

[[nodiscard]] gnss::IonexData read_ionex(std::istream& stream,
    const std::string& source_id, int gps_minus_utc_s);

}
