#pragma once

#include "navref/core/observations.hpp"
#include <cstdint>
#include <string>

namespace navref::io {

/** Message association class when priority navigation is enabled; not a physical clock. */
enum class NavigationGroup { Unknown, PrimaryPriority, PrimaryNonPriority, Secondary };

/** @brief Preserve receiver navigation iTOW without inferring GPS week or synchronization.
 * @param itow Native milliseconds of week. @param receiver Receiver identity.
 * @return Unresolved time in the receiver's navigation iTOW domain; invalid ticks omitted.
 * @note Same domain/tick is not evidence of the same solution, particularly across
 * navigation groups, resets, week rollovers or priority-mode changes. */
[[nodiscard]] inline MeasurementTime navigation_itow(std::uint32_t itow,const std::string& receiver) {
    MeasurementTime t;
    t.clock_domain=receiver+":navigation_itow_ms";
    if(itow<604800000u) t.native_tick=itow;
    return t;
}

}
