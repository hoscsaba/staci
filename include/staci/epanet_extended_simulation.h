#ifndef STACI_EPANET_EXTENDED_SIMULATION_H
#define STACI_EPANET_EXTENDED_SIMULATION_H

#include <string>

class Staci;
int run_quality_control(const std::string &filename);

bool solve_epanet_initial_hydraulics(Staci &system, const std::string &input_filename);

class EpanetExtendedSimulation {
public:
    EpanetExtendedSimulation(const std::string &input_filename,
                             const std::string &output_prefix,
                             const std::string &quality_mode = "");
    void run(Staci &system);

private:
    std::string input_filename_;
    std::string output_prefix_;
    std::string quality_mode_;
};

class EpanetSteadyQualitySimulation {
public:
    EpanetSteadyQualitySimulation(const std::string &input_filename,
                                  const std::string &output_prefix,
                                  const std::string &quality_mode,
                                  bool compute_sensitivity);
    void run(Staci &system);

private:
    std::string input_filename_;
    std::string output_prefix_;
    std::string quality_mode_;
    bool compute_sensitivity_;
};

#endif
