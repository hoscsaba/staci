#pragma once
#include <string>
namespace epanet_input {
// STACI import convention: an undefined "0" denotes no pattern. An actual
// pattern named "0" takes precedence and must retain its multipliers.
inline bool no_pattern(const std::string &id, bool defined) {
    return id.empty() || (id == "0" && !defined);
}
}
