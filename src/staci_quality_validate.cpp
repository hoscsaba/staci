#include "quality_general.h"
#include <iostream>
int main(int argc, char **argv) {
  if (argc == 2 && std::string(argv[1]) == "--help") {
    std::cout << "Usage: staci_quality_validate control.json [--json]\nStatic "
                 "schema-4 audit. No hydraulic or quality integration. Exit 0 "
                 "valid, 2 invalid.\n";
    return 0;
  }
  if (argc < 2 || argc > 3 || (argc == 3 && std::string(argv[2]) != "--json")) {
    std::cerr << "Usage: staci_quality_validate control.json [--json]\n";
    return 2;
  }
  const auto result = quality_general::validate(argv[1]);
  std::cout << result.dump(2) << '\n';
  return result.at("valid").get<bool>() ? 0 : 2;
}
