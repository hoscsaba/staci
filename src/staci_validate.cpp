#include "diagnostics.h"
#include "input_config.h"
#include "validation.h"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
namespace fs = std::filesystem;
using nlohmann::json;
static int application(int argc, char **argv) {
  if (argc == 2 && std::string(argv[1]) == "--help") {
    std::cout << "Usage: staci_validate FILE.inp [--target "
                 "all|hydraulics|partition|flushing|eps|quality]\n"
                 "  [--config ranges.json] [--output DIRECTORY]\nRead-only "
                 "validation and statistics. No hydraulic/quality simulation.\n"
                 "Outputs report.json, eligibility.json and summary.txt. Without --output, "
                 "prints JSON to stdout.\n"
                 "Exit 0: no blocking findings (warnings may exist); 2: "
                 "blocking hydraulic input or incomplete EPS data; 1: I/O/internal error.\n";
    return 0;
  }
  if (argc < 2)
    throw diagnostics::Error("VALIDATE.CLI", "An INP filename is required.");
  std::string filename = argv[1], target = "all", output;
  json config = json::object();
  std::set<std::string> seen;
  for (int i = 2; i < argc; ++i) {
    std::string key = argv[i];
    if (!seen.insert(key).second || i + 1 == argc)
      throw diagnostics::Error("VALIDATE.CLI",
                               "Missing/repeated option: " + key);
    std::string val = argv[++i];
    if (key == "--target")
      target = val;
    else if (key == "--config")
      config = input_config::read_json(val);
    else if (key == "--output")
      output = val;
    else
      throw diagnostics::Error("VALIDATE.CLI", "Unknown option: " + key);
  }
  auto report = staci_validation::inspect(filename, config, target);
  std::ostringstream summary;
  summary << "STACI VALIDATE — static input audit (no simulation)\n"
          << "Input: " << filename
          << "\nNodes: " << report["statistics"]["node_count"]
          << ", links: " << report["statistics"]["link_count"]
          << "\nErrors: " << report["summary"]["errors"]
          << ", warnings: " << report["summary"]["warnings"] << "\n";
  summary << "Pipe length [m]: "
          << report["statistics"]["metrics"]["pipe_length_m"]["sum"]
          << "; pipe volume [m3]: "
          << report["statistics"]["metrics"]["pipe_volume_m3"]["sum"]
          << "\nPositive base demand [m3/s]: "
          << report["statistics"]["demands"]["positive_base_m3s"]
          << "; negative base inflow [m3/s]: "
          << report["statistics"]["demands"]["negative_base_inflow_m3s"]
          << "\nPhysical components: "
          << report["topology"]["physical_components"].size()
          << "; initial-open components: "
          << report["topology"]["initial_open_components"].size()
          << "; statistics partial: " << report["statistics"]["partial"]
          << "\n";
  for (auto it = report["profiles"].begin(); it != report["profiles"].end();
       ++it)
    summary << it.key() << ": " << it.value()["status"].get<std::string>()
            << "\n";
  for (const std::string mode : {"steady_state", "eps"})
    summary << mode << ": " << report["eligibility"]["calculation_modes"][mode]["status"].get<std::string>() << "\n";
  summary << "Eligibility checks input data only; solver support and convergence are not guaranteed.\n";
  for (const auto &f : report["findings"])
    summary << f["severity"].get<std::string>() << " ["
            << f["code"].get<std::string>() << "] "
            << f["element_id"].get<std::string>() << " line " << f["line"]
            << ": " << f["message"].get<std::string>() << "\n";
  if (output.empty())
    std::cout << report.dump(2) << '\n';
  else {
    fs::path dir(output);
    fs::create_directories(dir);
    for (const auto &name : {"report.json", "summary.txt", "eligibility.json"}) {
      auto path = dir / name;
      if (fs::exists(path) && fs::equivalent(path, filename))
        throw diagnostics::Error("VALIDATE.OUTPUT",
                                 "Output would overwrite input.");
      std::ofstream file(path);
      if (!file)
        throw std::runtime_error("Cannot write " + path.string());
      if (std::string(name) == "report.json")
        file << report.dump(2) << '\n';
      else if (std::string(name) == "eligibility.json")
        file << report["eligibility"].dump(2) << '\n';
      else
        file << summary.str();
      file.close();
      if (!file)
        throw std::runtime_error("Failed writing " + path.string());
    }
    std::cout << summary.str() << "Reports: " << fs::absolute(dir).string()
              << '\n';
  }
  return report["summary"]["exit_code"].get<int>();
}
int main(int argc, char **argv) {
  return diagnostics::run("staci_validate", argc, argv, application);
}
