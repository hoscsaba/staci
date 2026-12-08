#pragma once
#include <cstddef>
#include <string>
#include <vector>
// Reuse EPS token parsing only; this never constructs a simulation.
namespace epanet_input {
long long time_seconds(const std::vector<std::string> &fields,
                       std::size_t value_index, bool clock = false);
}

namespace epanet_input {
// Parses the existing EPS/quality input configuration only. No
// run/solve/output.
std::vector<std::string> inspect_configuration(const std::string &filename);
} // namespace epanet_input
