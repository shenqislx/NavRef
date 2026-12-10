#pragma once

#include "navref/gnss/precise_bias.hpp"
#include <istream>

namespace navref::io {

[[nodiscard]] gnss::BiasSinexData read_bias_sinex(
    std::istream& stream,const std::string& source_id);

}
