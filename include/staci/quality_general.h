#pragma once
#include <functional>
#include <nlohmann/json.hpp>
#include <string>
namespace quality_general {
// Both entry points compile precisely the same control and reaction model.
nlohmann::json validate(const std::string &filename);
int run(const std::string &filename);
} // namespace quality_general
// Shared STACI EPS hydraulic scheduler. Temporary hydraulic files are removed.
void quality_hydraulic_schedule(
    const std::string &inp, bool eps, long long duration, long long report,
    const std::function<void(const nlohmann::json &, const nlohmann::json &)>
        &consume,
    const std::function<void(const nlohmann::json &)> &inspect = {},
    const std::function<void()> &ready = {},
    nlohmann::json *timings = nullptr);
