// Adapted from hoscsaba/PSToolbox, commit
// cfdadb9435580bfc165de97d5f435cae1394e103. Local reaction parser and SDIRK2
// only; STACI owns network transport.
#pragma once
#include <Eigen/Dense>
#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

/** @brief One runtime-defined species and its storage/transport choices.
 * Bulk values are per water volume; film values are per biofilm volume.
 * Source expressions return concentration change per second, using the same
 * local state for every species. Units are user-defined and must be consistent.
 * @see QualityReactionModel, @ref doc/quality_general.md
 */
struct QualityReactionSpecies {
  std::string name, unit;
  enum class Basis { Bulk, Film };
  Basis basis = Basis::Bulk;
  bool advected = true;
  bool junction_coupled = true;
  double diffusion = 0; // m2/s, axial diffusion/dispersion
  double initial = 0;
  std::vector<std::string> reaction_terms;
};

struct QualityReactionNumerics {
  double relative_tolerance = 1e-6;
  double absolute_tolerance = 1e-10;
  int max_substeps = 100000;
  std::vector<double> species_absolute_tolerances;
  double Absolute(size_t i) const {
    return species_absolute_tolerances.empty() ? absolute_tolerance : species_absolute_tolerances.at(i);
  }
  void Validate() const;
};

/** @brief Immutable reaction expressions for a runtime number of species.
 * Parses the supported C++-style expression subset once, without compiling or
 * executing user code. All sources see the same local species vector. Rates
 * may reference other rates; dependencies are ordered and cycles are rejected.
 * @see @ref doc/quality_general.md for syntax, units and supported functions.
 */
class QualityReactionModel {
public:
  QualityReactionModel(std::vector<QualityReactionSpecies> species,
                       std::map<std::string, double> parameters = {},
                       std::map<std::string, std::string> rates = {});
  const std::vector<QualityReactionSpecies> &Species() const;
  const std::map<std::string, double> &Parameters() const;
  size_t Index(const std::string &name) const;
  Eigen::VectorXd Initial() const;
  std::string Signature() const;
  bool ScalarAffine(double &a, double &b) const;
  // Dimensions: length, time, substrate mass, biomass dry mass.
  void ValidateDimensions(
      const std::map<std::string, std::array<double, 4>> &units) const;
  Eigen::VectorXd
  Source(const Eigen::VectorXd &state, double time, double x, double diameter,
         double length, double velocity,
         const std::map<std::string, double> &overrides = {}) const;
  /// Integrate local reactions over duration [s] with adaptive implicit SDIRK2.
  /// Step doubling controls error; concentrations must stay non-negative.
  /// On failure the input is untouched; errors identify local time/species.
  Eigen::VectorXd
  React(const Eigen::VectorXd &state, double time, double duration, double x,
        double diameter, double length, double velocity,
        const QualityReactionNumerics &numerics = {},
        const std::map<std::string, double> &overrides = {}) const;

private:
  struct Impl;
  std::shared_ptr<const Impl> impl;
};
