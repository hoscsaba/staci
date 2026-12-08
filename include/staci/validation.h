#pragma once
#include <nlohmann/json.hpp>
#include <string>
namespace staci_validation {
// No model loading, initialization, hydraulic or quality calculation.
nlohmann::json inspect(const std::string &filename,
                       const nlohmann::json &config,
                       const std::string &target = "all");
} // namespace staci_validation
