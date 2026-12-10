#include "quality_flux_ledger.h"
#include "quality_general.h"
#include "steady_quality_linear_system.h"
#include <regex>
#include "diagnostics.h"
#include "epanet_reader.h"
#include "quality_reaction_model.h"
#include "validation.h"
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include <algorithm>
#include <cmath>
#include <cctype>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <set>
#include <stdexcept>

namespace quality_general {
using json = nlohmann::json;
using Vec = Eigen::VectorXd;
namespace fs = std::filesystem;
namespace {
// Literal diagnostics must not allocate a temporary string on successful checks.
void require(bool ok, const char *message) {
  if(!ok)throw std::invalid_argument(message);
}
void require(bool ok, const std::string &message) {
  if (!ok)
    throw std::invalid_argument(message);
}
void keys(const json &j, std::initializer_list<const char *> names,
          const std::string &path) {
  require(j.is_object(), path + ": expected object");
  std::set<std::string> allowed;
  for (auto n : names)
    allowed.insert(n);
  for (auto it = j.begin(); it != j.end(); ++it)
    require(allowed.count(it.key()), path + ": unknown field " + it.key());
}
double number(const json &j, const std::string &path, double lo = 0,
              bool strict = false) {
  require(j.is_number(), path + ": expected number");
  double v = j.get<double>();
  require(std::isfinite(v) && (strict ? v > lo : v >= lo),
          path + ": out-of-range/nonfinite number");
  return v;
}
std::string str(const json &j, const std::string &path) {
  require(j.is_string() && !j.get<std::string>().empty(),
          path + ": expected nonempty string");
  return j.get<std::string>();
}
bool boolean(const json &j, const std::string &path) {
  require(j.is_boolean(), path + ": expected boolean");
  return j.get<bool>();
}
json read(const std::string &filename) {
  std::ifstream in(filename);
  require(bool(in), "Cannot open control: " + filename);
  std::vector<std::set<std::string>> stack;
  return json::parse(in, [&](int, json::parse_event_t event, json &value) {
    if (event == json::parse_event_t::object_start)
      stack.emplace_back();
    if (event == json::parse_event_t::object_end)
      stack.pop_back();
    if (event == json::parse_event_t::key)
      require(stack.back().insert(value.get<std::string>()).second,
              "Duplicate JSON key: " + value.get<std::string>());
    return true;
  });
}
struct Node {
  std::string id, kind;
  Vec c, integral;
  double stamp = 0, volume = 0, demand = 0;
};
struct Pipe {
  std::string id;
  size_t a = 0, b = 0;
  double length = 0, diameter = 0, area = 0, volume = 0, q = 0, hydraulic_q = 0;
  std::vector<Vec> cells;
  std::vector<double> scalar_scratch;
  std::map<std::string, double> parameters;
  double hydraulic_sign = 1;
  double start = 0, end = 0, dt = 0;
  Vec inlet_start, outlet;
  size_t steps = 0;
  int spatial_quiet = 0;
};
struct Link {
  std::string id;
  size_t a, b;
  double q = 0, hydraulic_q = 0;
};
struct Boundary {
  size_t node, species;
  double value;
  std::vector<std::pair<double, double>> history;
  double at(double t) const {
    double v = value;
    for (auto p : history) {
      if (p.first > t)
        break;
      v = p.second;
    }
    return v;
  }
};
// Opt-in wall-clock instrumentation. No clocks are read when disabled.
using ProfileClock=std::chrono::steady_clock;
struct ProfileTimer {
  double *target; ProfileClock::time_point start;
  explicit ProfileTimer(double *p):target(p){if(target)start=ProfileClock::now();}
  ~ProfileTimer(){if(target)*target+=std::chrono::duration<double>(ProfileClock::now()-start).count();}
};
struct TransportProfile {
  enum Phase {Other, Coarse, Fine, Spatial};
  Phase phase=Other;
  size_t mixing_calls=0,prescribed_mixing_calls=0,mixing_nodes=0,sparse_solves=0,sparse_factorizations=0,weighted_mixing_solves=0;
  struct PipeCost {
    double singleton_component_s=0, kernel_s=0, spatial_s=0, min_dt=std::numeric_limits<double>::infinity();
    double min_tau=std::numeric_limits<double>::infinity(), max_velocity=0;
    size_t prepare_calls=0, coarse_calls=0, fine_calls=0, spatial_calls=0;
    size_t min_cells=std::numeric_limits<size_t>::max(),max_cells=0,max_component_pipes=0;
  };
  struct ComponentCost {double solve_s=0;size_t calls=0;};
  std::map<std::vector<size_t>,ComponentCost> coupled;
  std::vector<PipeCost> pipes;
  double schedule_s=0,callback_s=0,transport_s=0,components_s=0,child_s=0;
  double controlled_s=0,coarse_s=0,fine_s=0,algebraic_s=0,nodes_s=0,dynamic_nodes_s=0,mixing_s=0,spatial_s=0,output_s=0;
  struct PhaseGuard {
    TransportProfile *p;Phase old;
    PhaseGuard(TransportProfile *v,Phase next):p(v),old(v?v->phase:Other){if(p)p->phase=next;}
    ~PhaseGuard(){if(p)p->phase=old;}
  };
};
struct Config {
  std::shared_ptr<TransportProfile> profile;
  bool reuse_components = true;
  bool direct_prescribed_mixing = true;
  bool affine_transport_allowed = true;
  json raw, audit;
  fs::path inp, output;
  bool eps = true, advection = true, dispersion = false;
  bool equilibrium = false;
  bool local_coupling = true;
  bool temporal_error_control = false;
  bool pipe_time_control = true;
  bool spatial_adaptation = true;
  bool automatic_accuracy = false;
  std::vector<double> spatial_atols;
  int spatial_min = 1, spatial_max = 128;
  double spatial_interval = 60, spatial_rtol = .01, spatial_atol = 1e-6;
  long long horizon = 0, report = 0;
  double maxstep = 60, cfl = .8;
  int ncells = 10;
  std::vector<QualityReactionSpecies> species;
  std::vector<std::string> storage;
  std::vector<Node> nodes;
  std::vector<Pipe> pipes;
  std::vector<Link> links;
  std::map<std::string, size_t> ni, pi, si;
  std::vector<Boundary> boundaries;
  std::shared_ptr<QualityReactionModel> model, tankmodel;
  QualityReactionNumerics numerics;
  bool reactive = false;
  // Accepted upstream histories, already in the common transport coordinates.
  std::map<size_t, std::function<Vec(double,double)>> prescribed_history;
  std::vector<double> history_knots;
};
// Concentration values retain the declared species unit. Time and geometry are
// seconds/metres; rate parameters with day units are converted at this
// boundary.
double parameter(const json &p, const std::string &path) {
  keys(p, {"value", "unit"}, path);
  double v = number(p.at("value"), path + ".value",
                    -std::numeric_limits<double>::max());
  auto u = str(p.at("unit"), path + ".unit");
  const std::set<std::string> units = {
      "1",     "s",     "day",  "m",     "m2/s",    "m/s",     "m/day", "1/s",
      "1/day", "mg/m3", "mg/L", "kg/m3", "mgDW/m3", "mgDW/mg", "mg/m2"};
  require(units.count(u), path + ": unsupported unit " + u);
  if (u == "1/day" || u == "m/day")
    v /= 86400;
  if (u == "day")
    v *= 86400;
  return v;
}
Config compile(const std::string &filename) {
  Config c;
  c.raw = read(filename);
  auto &j = c.raw;
  keys(j,
       {"schema_version", "inp_name", "case_type", "mode", "tmax_s", "dt_s",
        "output_folder", "model", "transport", "solver", "boundary_conditions",
        "pipe_overrides", "node_initial_conditions", "equilibrium"},
       "control");
  require(j.at("schema_version").is_number_integer() &&
              j.at("schema_version") == 4,
          "schema_version must be 4");
  auto mode = str(j.at("mode"), "mode");
  require(mode == "eps" || mode == "steady" || mode == "equilibrium", "mode must be eps, steady or equilibrium");
  c.equilibrium = mode == "equilibrium";
  c.eps = mode == "eps";
  auto resolve = [&](const std::string &s) {
    fs::path p(s);
    return p.is_absolute() ? p : fs::absolute(filename).parent_path() / p;
  };
  c.inp = resolve(str(j.at("inp_name"), "inp_name"));
  c.output = resolve(str(j.at("output_folder"), "output_folder"));
  if(c.equilibrium) {
    if(!j.contains("tmax_s")) j["tmax_s"]=0;
    if(!j.contains("dt_s")) j["dt_s"]=1;
    require(j["tmax_s"]==0, "Equilibrium requires tmax_s=0 (no physical-time march)");
  }
  for (auto key : {"tmax_s", "dt_s"})
    require(j.at(key).is_number_integer() &&
                number(j.at(key), key, 0, key == std::string("dt_s")) <=
                    2147483647.,
            std::string(key) + ": whole seconds required");
  c.horizon = j.at("tmax_s");
  c.report = j.at("dt_s");
  if (j.contains("transport")) {
    const auto &t = j.at("transport");
    keys(t, {"advection", "dispersion"}, "transport");
    if (t.contains("advection"))
      c.advection = boolean(t["advection"], "transport.advection");
    if (t.contains("dispersion"))
      c.dispersion = boolean(t["dispersion"], "transport.dispersion");
  }
  if (j.contains("solver")) {
    const auto &s = j.at("solver");
    keys(s,
         {"max_step_s", "cfl", "cells_per_pipe", "relative_tolerance",
          "absolute_tolerance", "max_reaction_substeps", "node_coupling", "temporal_error_control", "temporal_controller", "spatial_adaptation", "spatial_min_cells", "spatial_max_cells", "spatial_interval_s", "spatial_relative_tolerance", "spatial_absolute_tolerance"},
         "solver");
    if(s.contains("spatial_adaptation")) {
      require(s["spatial_adaptation"].is_boolean(), "spatial_adaptation must be boolean");
      c.spatial_adaptation=s["spatial_adaptation"].get<bool>();
    }
    for(auto entry : {std::make_pair("spatial_min_cells", &c.spatial_min), std::make_pair("spatial_max_cells", &c.spatial_max)})
      if(s.contains(entry.first)) {
        require(s[entry.first].is_number_integer(), "Spatial cell limits must be integers");
        *entry.second=s[entry.first].get<int>();
      }
    require(c.spatial_min>=1 && c.spatial_max>=c.spatial_min && c.spatial_max<=10000, "Invalid spatial cell limits");
    if(s.contains("spatial_interval_s")) c.spatial_interval=number(s["spatial_interval_s"],"spatial_interval_s",0,true);
    if(s.contains("spatial_relative_tolerance")) c.spatial_rtol=number(s["spatial_relative_tolerance"],"spatial_relative_tolerance",0);
    if(s.contains("spatial_absolute_tolerance")) c.spatial_atol=number(s["spatial_absolute_tolerance"],"spatial_absolute_tolerance",0,true);
    if(s.contains("temporal_controller")) {
      auto controller=str(s["temporal_controller"],"temporal_controller");
      require(controller=="pipe_local" || controller=="network_reference","Unknown temporal controller");
      c.pipe_time_control=controller=="pipe_local";
    }
    if (s.contains("temporal_error_control")) {
      require(s["temporal_error_control"].is_boolean(), "temporal_error_control must be boolean");
      c.temporal_error_control = s["temporal_error_control"].get<bool>();
    }
    if (s.contains("node_coupling")) {
      auto mode = str(s["node_coupling"], "solver.node_coupling");
      require(mode == "local" || mode == "global_reference",
              "node_coupling must be local or global_reference");
      c.local_coupling = mode == "local";
    }
    if (s.contains("max_step_s"))
      c.maxstep = number(s["max_step_s"], "max_step_s", 0, true);
    if (s.contains("cfl"))
      c.cfl = number(s["cfl"], "cfl", 0, true);
    require(
        c.cfl < 1,
        "cfl must be strictly less than 1 (no cell/pipe crossing in one step)");
    if (s.contains("cells_per_pipe")) {
      require(s["cells_per_pipe"].is_number_integer() &&
                  s["cells_per_pipe"] >= 1 && s["cells_per_pipe"] <= 10000,
              "cells_per_pipe must be integer");
      c.ncells = s["cells_per_pipe"];
    }
    require(c.ncells >= 1 && c.ncells <= 10000,
            "cells_per_pipe must be 1..10000");
    if (s.contains("relative_tolerance"))
      c.numerics.relative_tolerance =
          number(s["relative_tolerance"], "relative_tolerance", 0);
    if (s.contains("absolute_tolerance"))
      c.numerics.absolute_tolerance =
          number(s["absolute_tolerance"], "absolute_tolerance", 0, true);
    if (s.contains("max_reaction_substeps")) {
      require(s["max_reaction_substeps"].is_number_integer() &&
                  s["max_reaction_substeps"] >= 1 &&
                  s["max_reaction_substeps"] <= 2147483647,
              "max_reaction_substeps must be integer");
      c.numerics.max_substeps = s["max_reaction_substeps"];
    }
  }
  c.numerics.Validate();
  const auto &m = j.at("model");
  keys(m,
       {"species", "parameters", "rates", "reactions", "exchanges",
        "tank_reactions"},
       "model");
  require(m.at("species").is_array() && !m.at("species").empty(),
          "model.species must be nonempty array");
  std::map<std::string, double> params;
  std::map<std::string, std::string> rates;
  if (m.contains("parameters")) {
    require(m["parameters"].is_object(), "parameters must be object");
    for (auto it = m["parameters"].begin(); it != m["parameters"].end(); ++it)
      params[it.key()] = parameter(it.value(), "parameters." + it.key());
  }
  if (m.contains("rates")) {
    require(m["rates"].is_object(), "rates must be object");
    for (auto it = m["rates"].begin(); it != m["rates"].end(); ++it)
      rates[it.key()] = str(it.value(), "rates." + it.key());
  }
  require(m.at("reactions").is_object(),
          "reactions must be an object with one RHS per species");
  for (const auto &s : m.at("species")) {
    keys(s,
         {"name", "unit", "storage", "initial", "advection", "dispersion_m2_s", "absolute_tolerance"},
         "species");
    QualityReactionSpecies sp;
    sp.name = str(s.at("name"), "species.name");
    sp.unit = str(s.at("unit"), "species.unit");
    auto basis = str(s.at("storage"), "species.storage");
    require(basis == "water_volume" || basis == "biofilm_volume",
            "storage must be water_volume or biofilm_volume");
    const std::set<std::string> units = {"mg/m3", "mgDW/m3", "mg/L", "kg/m3",
                                         "s",     "1",       "%"};
    require(units.count(sp.unit), "Unsupported species unit: " + sp.unit);
    sp.basis = basis == "water_volume" ? QualityReactionSpecies::Basis::Bulk
                                       : QualityReactionSpecies::Basis::Film;
    sp.initial = number(s.at("initial"), "species.initial");
    sp.advected = s.contains("advection")
                      ? boolean(s["advection"], "species.advection")
                      : basis == "water_volume";
    require(basis == "water_volume" || !sp.advected,
            "Biofilm species cannot be advected");
    sp.advected &= c.advection;
    sp.junction_coupled = basis == "water_volume";
    if (s.contains("dispersion_m2_s"))
      sp.diffusion = number(s["dispersion_m2_s"], "dispersion_m2_s");
    if (!c.dispersion)
      sp.diffusion = 0;
    require(basis == "water_volume" || sp.diffusion == 0,
            "Axial film dispersion is not defined; use immobile film species");
    require(c.si.emplace(sp.name, c.species.size()).second,
            "Duplicate species: " + sp.name);
    require(m["reactions"].contains(sp.name),
            "Missing reaction RHS for " + sp.name);
    auto rhs = str(m["reactions"][sp.name], "reactions." + sp.name);
    sp.reaction_terms = {rhs};
    c.reactive |= rhs != "0";
    c.species.push_back(sp);
    c.storage.push_back(basis);
  }
  const json solver=j.value("solver",json::object());
  bool species_accuracy=false;
  for(const auto &sp:m["species"]) species_accuracy |= sp.contains("absolute_tolerance");
  // Supplying unrelated solver options must not turn off automatic accuracy.
  c.automatic_accuracy=species_accuracy || solver.empty() || !solver.contains("spatial_adaptation");
  if(c.automatic_accuracy) {
    if(!solver.contains("temporal_error_control")) c.temporal_error_control=true;
    if(!solver.contains("spatial_adaptation")) c.spatial_adaptation=true;
    if(!solver.contains("relative_tolerance")) c.numerics.relative_tolerance=0;
    if(!solver.contains("spatial_relative_tolerance")) c.spatial_rtol=0;
    for(size_t k=0;k<c.species.size();++k) {
      const auto &sp=m["species"][k];const auto &unit=c.species[k].unit;
      double fallback=unit=="s"?60.:unit=="%"?.1:unit=="mg/m3"||unit=="mgDW/m3"?1.:unit=="kg/m3"?1e-6:.001;
      double value=sp.contains("absolute_tolerance") ? number(sp["absolute_tolerance"],"species.absolute_tolerance",0,true) : solver.value("absolute_tolerance",fallback);
      c.numerics.species_absolute_tolerances.push_back(value);
      c.spatial_atols.push_back(solver.value("spatial_absolute_tolerance",value));
    }
  }
  // Adaptive defaults use the dyadic ladder 1,2,4,8,... . Preserve explicitly
  // requested starting grids (including legacy odd sizes) and fixed-grid defaults.
  if(c.spatial_adaptation && !solver.contains("cells_per_pipe"))c.ncells=c.equilibrium?1:8;
  if(c.spatial_adaptation) {
    size_t first=1;while(first<size_t(c.spatial_min))first*=2;
    require(first<=size_t(c.spatial_max),"Spatial limits must contain a power-of-two cell count");
  }
  require(m["reactions"].size() == c.species.size(),
          "Reaction count must equal species count (auxiliary rates are not "
          "species)");
  auto tankspecies = c.species;
  if (m.contains("tank_reactions")) {
    require(m["tank_reactions"].is_object(), "tank_reactions must be object");
    for (auto it = m["tank_reactions"].begin(); it != m["tank_reactions"].end();
         ++it)
      require(c.si.count(it.key()) &&
                  c.storage[c.si[it.key()]] == "water_volume",
              "Unknown/nonbulk tank reaction: " + it.key());
  }
  for (auto &s : tankspecies) {
    if (s.basis == QualityReactionSpecies::Basis::Film) {
      s.initial = 0;
      s.reaction_terms = {"0"};
    } else if (m.contains("tank_reactions") &&
               m["tank_reactions"].contains(s.name))
      s.reaction_terms = {
          str(m["tank_reactions"][s.name], "tank_reactions." + s.name)};
  }
  if (m.contains("exchanges")) {
    require(m["exchanges"].is_array(), "exchanges must be array");
    for (const auto &e : m["exchanges"]) {
      keys(e, {"bulk", "film", "flux", "thickness_parameter"}, "exchange");
      auto b = str(e.at("bulk"), "exchange.bulk"),
           f = str(e.at("film"), "exchange.film"),
           th =
               str(e.at("thickness_parameter"), "exchange.thickness_parameter");
      require(c.si.count(b) && c.si.count(f), "Unknown exchange species");
      require(c.storage[c.si[b]] == "water_volume" &&
                  c.storage[c.si[f]] == "biofilm_volume",
              "Exchange must pair water and biofilm volumes");
      require(c.species[c.si[b]].unit == c.species[c.si[f]].unit,
              "Exchange concentrations must use the same unit");
      require(params.count(th) && params[th] > 0 &&
                  m["parameters"][th]["unit"] == "m",
              "Film thickness must be a positive metre parameter");
      const auto flux = str(e.at("flux"), "exchange.flux");
      c.species[c.si[b]].reaction_terms.push_back("-(4/diameter)*(" + flux +
                                                  ")");
      c.species[c.si[f]].reaction_terms.push_back("(" + flux + ")/" + th);
      c.reactive = true;
    }
  }
  std::map<std::string, std::array<double, 4>> dimensions;
  const std::map<std::string, std::array<double, 4>> unit_dimensions = {
      {"1", {0, 0, 0, 0}},        {"%", {0, 0, 0, 0}},
      {"s", {0, 1, 0, 0}},        {"day", {0, 1, 0, 0}},
      {"m", {1, 0, 0, 0}},        {"m2/s", {2, -1, 0, 0}},
      {"m/s", {1, -1, 0, 0}},     {"m/day", {1, -1, 0, 0}},
      {"1/s", {0, -1, 0, 0}},     {"1/day", {0, -1, 0, 0}},
      {"mg/m3", {-3, 0, 1, 0}},   {"mg/L", {-3, 0, 1, 0}},
      {"kg/m3", {-3, 0, 1, 0}},   {"mgDW/m3", {-3, 0, 0, 1}},
      {"mgDW/mg", {0, 0, -1, 1}}, {"mg/m2", {-2, 0, 1, 0}}};
  double concentration_scale = 0;
  auto dimension = [&](const std::string &name, const std::string &unit) {
    dimensions[name] = unit_dimensions.at(unit);
    double scale = unit == "mg/m3" || unit == "mgDW/m3" ? 1
                   : unit == "mg/L"                     ? 1000
                   : unit == "kg/m3"                    ? 1e6
                                                        : 0;
    if (scale > 0) {
      require(concentration_scale == 0 || scale == concentration_scale,
              "Use consistent concentration scales (mg/m3, mg/L or kg/m3) "
              "across species and parameters");
      concentration_scale = scale;
    }
  };
  for (const auto &s : c.species)
    dimension(s.name, s.unit);
  if (m.contains("parameters"))
    for (auto it = m["parameters"].begin(); it != m["parameters"].end(); ++it)
      dimension(it.key(), it.value().at("unit"));
  c.model = std::make_shared<QualityReactionModel>(c.species, params, rates);
  c.tankmodel =
      std::make_shared<QualityReactionModel>(tankspecies, params, rates);
  c.model->ValidateDimensions(dimensions);
  c.tankmodel->ValidateDimensions(dimensions);
  c.audit = staci_validation::inspect(c.inp.string(), json::object(),
                                      c.eps ? "eps" : "hydraulics");
  const auto modekey = c.eps ? "eps" : "steady_state";
  const auto &eligibility =
      c.audit.at("eligibility").at("calculation_modes").at(modekey);
  require(eligibility.at("status") == "allowed",
          std::string("Hydraulic input not eligible for ") + modekey + ": " +
              eligibility.dump());
  EpanetReader reader(c.inp.string(), c.eps);
  const auto &sections = reader.sections();
  for (const auto &section : {"JUNCTIONS", "RESERVOIRS", "TANKS"}) {
    auto it = sections.find(section);
    if (it == sections.end())
      continue;
    for (const auto &r : it->second) {
      if (r.fields.empty())
        continue;
      Node n;
      n.id = r.fields[0];
      n.kind = section == std::string("TANKS")        ? "tank"
               : section == std::string("RESERVOIRS") ? "reservoir"
                                                      : "junction";
      n.c = c.model->Initial();
      n.integral = Vec::Zero(n.c.size());
      for (size_t s = 0; s < c.species.size(); ++s)
        if (c.storage[s] == "biofilm_volume")
          n.c[s] = 0;
      require(c.ni.emplace(n.id, c.nodes.size()).second,
              "Duplicate INP node " + n.id);
      c.nodes.push_back(n);
    }
  }
  for (const auto &section : {"PIPES", "PUMPS", "VALVES"}) {
    auto it = sections.find(section);
    if (it == sections.end())
      continue;
    for (const auto &r : it->second) {
      require(r.fields.size() >= 3, "Malformed INP link");
      auto a = c.ni.at(r.fields[1]), b = c.ni.at(r.fields[2]);
      if (section == std::string("PIPES") && std::stod(r.fields.at(3)) > 0) {
        Pipe p;
        p.id = r.fields[0];
        p.a = a;
        p.b = b;
        p.length = reader.length_si(std::stod(r.fields[3]));
        p.diameter = reader.diameter_si(std::stod(r.fields.at(4)));
        require(p.diameter > 0, "Nonpositive pipe diameter");
        p.area = std::acos(-1.) * p.diameter * p.diameter / 4;
        p.volume = p.area * p.length;
        p.cells.assign(c.ncells, c.model->Initial());
        p.outlet = c.model->Initial();
        p.inlet_start = Vec::Zero(c.species.size());
        c.pi[p.id] = c.pipes.size();
        c.pipes.push_back(p);
      } else
        c.links.push_back({r.fields[0], a, b, 0});
    }
  }
  auto values = [&](const json &o, Vec &v, const std::string &where,
                    bool bulk) {
    require(o.is_object(), where + ": expected species/value object");
    for (auto it = o.begin(); it != o.end(); ++it) {
      require(c.si.count(it.key()), where + ": unknown species " + it.key());
      auto s = c.si.at(it.key());
      require(!bulk || c.storage[s] == "water_volume",
              where + ": film has no node state");
      v[s] = number(it.value(), where + "." + it.key());
    }
  };
  if (j.contains("pipe_overrides")) {
    require(j["pipe_overrides"].is_object(), "pipe_overrides must be object");
    for (auto it = j["pipe_overrides"].begin(); it != j["pipe_overrides"].end();
         ++it) {
      require(c.pi.count(it.key()), "Unknown finite-volume pipe: " + it.key());
      auto &p = c.pipes[c.pi.at(it.key())];
      const auto &o = it.value();
      keys(o, {"parameters", "initial"}, "pipe_overrides." + it.key());
      if (o.contains("parameters")) {
        require(o["parameters"].is_object(),
                "parameter overrides must be object");
        for (auto par = o["parameters"].begin(); par != o["parameters"].end();
             ++par) {
          require(params.count(par.key()),
                  "Unknown override parameter: " + par.key());
          require(par.value().at("unit") == m["parameters"][par.key()]["unit"],
                  "Override unit must match original parameter");
          p.parameters[par.key()] =
              parameter(par.value(), "override." + par.key());
        }
      }
      if (o.contains("initial")) {
        auto v = p.cells.front();
        values(o["initial"], v, "pipe initial", false);
        for (auto &cell : p.cells)
          cell = v;
      }
      if (m.contains("exchanges"))
        for (const auto &e : m["exchanges"]) {
          auto th = e.at("thickness_parameter").get<std::string>();
          require(!p.parameters.count(th) || p.parameters.at(th) > 0,
                  "Overridden film thickness must be positive");
        }
    }
  }
  if (j.contains("node_initial_conditions")) {
    require(j["node_initial_conditions"].is_object(),
            "node_initial_conditions must be object");
    for (auto it = j["node_initial_conditions"].begin();
         it != j["node_initial_conditions"].end(); ++it) {
      require(c.ni.count(it.key()), "Unknown initial node: " + it.key());
      values(it.value(), c.nodes[c.ni.at(it.key())].c, "node initial", true);
    }
  }
  std::set<std::pair<size_t, size_t>> seen;
  if (j.contains("boundary_conditions")) {
    require(j["boundary_conditions"].is_array(),
            "boundary_conditions must be array");
    for (const auto &b : j["boundary_conditions"]) {
      keys(b, {"node_id", "species", "value", "history"}, "boundary");
      auto n = str(b.at("node_id"), "boundary.node_id"),
           s = str(b.at("species"), "boundary.species");
      require(c.ni.count(n) && c.si.count(s),
              "Unknown boundary node/species: " + n + "/" + s);
      Boundary bc{
          c.ni.at(n), c.si.at(s), number(b.at("value"), "boundary.value"), {}};
      require(c.storage[bc.species] == "water_volume",
              "Film cannot be a node boundary");
      require(seen.insert({bc.node, bc.species}).second,
              "Duplicate node/species boundary");
      if (b.contains("history")) {
        require(b["history"].is_array(), "history must be array");
        double prev = -1;
        for (const auto &h : b["history"]) {
          require(h.is_array() && h.size() == 2,
                  "history entries must be [seconds,value]");
          double t = number(h[0], "history.time");
          require(t > prev, "history times must increase strictly");
          prev = t;
          bc.history.emplace_back(t, number(h[1], "history.value"));
        }
      }
      c.boundaries.push_back(bc);
    }
  }
  if (auto it = sections.find("MIXING"); it != sections.end())
    for (const auto &r : it->second)
      require(r.fields.size() < 2 || r.fields[1] == "MIXED",
              "General quality currently requires MIXED tanks: " + r.fields[0]);
  if(c.equilibrium) {
    const auto eq=j.value("equilibrium",json::object());
    keys(eq,{"max_iterations","residual_tolerance","initial_guess","tank_mode","max_refinement_rounds","initial_state"},"equilibrium");
    if(eq.contains("max_iterations")) require(eq["max_iterations"].is_number_integer() && number(eq["max_iterations"],"max_iterations",0,true)<=10000,"Invalid equilibrium iteration limit");
    if(eq.contains("max_refinement_rounds")) require(eq["max_refinement_rounds"].is_number_integer() && number(eq["max_refinement_rounds"],"max_refinement_rounds",0)<=30,"Invalid equilibrium refinement limit");
    if(eq.contains("residual_tolerance")) number(eq["residual_tolerance"],"residual_tolerance",0,true);
    auto tank=eq.value("tank_mode",std::string("fixed_initial_boundary"));
    require(tank=="fixed_initial_boundary" || tank=="mixed_storage","Unknown equilibrium tank_mode");
    if(eq.contains("initial_guess")) {auto initial=c.model->Initial();values(eq["initial_guess"],initial,"equilibrium.initial_guess",false);}
    if(eq.contains("initial_state")) {
      require(!eq.contains("initial_guess"),"Use either equilibrium.initial_state or initial_guess");
      fs::path path=str(eq["initial_state"],"equilibrium.initial_state");if(path.is_relative())path=fs::absolute(filename).parent_path()/path;
      require(fs::weakly_canonical(path).parent_path()!=fs::weakly_canonical(c.output),"initial_state requires a separate output folder to preserve the seed checkpoint");
      std::ifstream input(path);require(bool(input),"Cannot open equilibrium initial_state");json metadata,state;input>>metadata>>state;
      require(metadata.value("quality_mode",std::string())=="equilibrium" && state.value("state_kind",std::string())=="equilibrium","initial_state must be an equilibrium result JSONL");
      require(metadata.at("species").size()==c.species.size(),"initial_state species count mismatch");
      for(size_t k=0;k<c.species.size();++k)require(metadata["species"][k].at("name")==c.species[k].name && metadata["species"][k].at("unit")==c.species[k].unit && metadata["species"][k].at("storage")==c.storage[k],"initial_state species order/unit/storage mismatch");
      require(state.at("nodes").size()==c.nodes.size() && state.at("links").size()==c.pipes.size()+c.links.size(),"initial_state network size mismatch");
      for(auto &p:c.pipes){
        const auto &geometry=metadata.at("hydraulics").at("links").at(p.id);
        require(std::abs(geometry.at("length_m").get<double>()-p.length)<=1e-9*std::max(1.,p.length) && std::abs(geometry.at("diameter_m").get<double>()-p.diameter)<=1e-9*std::max(1.,p.diameter),"initial_state pipe geometry mismatch: "+p.id);
        require(geometry.at("from")==c.nodes[p.a].id && geometry.at("to")==c.nodes[p.b].id,"initial_state pipe endpoints mismatch: "+p.id);
        const auto &cells=state.at("links").at(p.id).at("cells");require(cells.is_array() && !cells.empty() && cells.size()<=10000,"Invalid initial_state cell count");
        require(!c.spatial_adaptation || (cells.size()>=size_t(c.spatial_min) && cells.size()<=size_t(c.spatial_max)),"initial_state grid outside spatial limits");
        p.cells.clear();for(const auto &cell:cells){require(cell.is_array() && cell.size()==c.species.size(),"initial_state cell species count mismatch");Vec v(c.species.size());for(size_t k=0;k<c.species.size();++k)v[k]=number(cell[k],"initial_state concentration",0);p.cells.push_back(v);}
      }
      for(size_t n=0;n<c.nodes.size();++n)for(size_t k=0;k<c.species.size();++k)if(c.storage[k]=="water_volume"){
        double value=number(state.at("nodes").at(c.nodes[n].id).at(c.species[k].name),"initial_state node concentration",0);
        bool prescribed=c.nodes[n].kind=="reservoir" || (c.nodes[n].kind=="tank" && tank=="fixed_initial_boundary");
        for(const auto &b:c.boundaries)if(b.node==n && b.species==k)prescribed=true;
        if(!prescribed)c.nodes[n].c[k]=value;
      }
    }
    for(const auto &b:c.boundaries)require(b.history.empty(),"Equilibrium requires constant boundary conditions (no history)");
    std::regex clock_symbol("\\bt\\b");
    std::function<void(const json&)> check_clock=[&](const json &o){
      if(o.is_string())require(!std::regex_search(o.get<std::string>(),clock_symbol),"Equilibrium requires autonomous reaction expressions (no t)");
      else if(o.is_structured())for(const auto &v:o)check_clock(v);
    };
    for(auto key:{"rates","reactions","tank_reactions","exchanges"})if(m.contains(key))check_clock(m[key]);
  } else require(!j.contains("equilibrium"),"equilibrium options require mode=equilibrium");
  // Evaluation only: catches undefined symbols/domains without advancing time.
  for (const auto &p : c.pipes)
    for (const auto &cell : p.cells)
      c.model->Source(cell, 0, 0, p.diameter, p.length, 0, p.parameters);
  for (const auto &n : c.nodes)
    if (n.kind == "tank")
      c.tankmodel->Source(n.c, 0, 0, 1, 1, 0);

  auto kind = str(j.at("case_type"), "case_type");
  require(kind == "multispecies" || kind == "tracer" || kind == "water_age" ||
              kind == "chlorine",
          "Unknown case_type");
  if (kind != "multispecies")
    require(c.species.size() == 1,
            "Single-species case_type requires exactly one species");
  require(!c.spatial_adaptation || (c.ncells>=c.spatial_min && c.ncells<=c.spatial_max), "Initial cells outside spatial limits");
  return c;
}
struct AcceptedInterval { double start, end; Vec outlet; };
using History = std::vector<AcceptedInterval>;
struct Engine {
  Config &c;
  std::vector<size_t> profile_pipe_indices;
  size_t ns;
  bool all_nodes_prescribed = false;
  QualityFluxLedger flux_ledger;
  bool flux_trial=false;
  bool suppress_flux=false;
  bool capture_history = false;
  std::vector<History> pipe_history, node_history;
  size_t component_windows=0, component_count=0, largest_component_pipes=0;
  double time = 0;
  mutable std::vector<Vec> mixing_result_workspace;
  mutable std::vector<Eigen::SparseMatrix<double>> mixing_matrices;
  std::vector<double> mixing_weight_signature;
  std::vector<std::vector<double>> conductance;
  std::vector<double> netflow;
  std::vector<size_t> tankids;
  mutable std::vector<
      std::unique_ptr<Eigen::SparseLU<Eigen::SparseMatrix<double>>>>
      mixing_solvers;
  size_t events = 0, reaction_calls = 0, tanksteps = 0;
  size_t spatial_refinements=0, spatial_coarsenings=0, spatial_probes=0, spatial_limited=0;
  double remap_mass_error=0;
  size_t pipe_local_windows=0, network_fallback_windows=0;
  std::string fallback_reason;
  size_t temporal_accepted = 0, temporal_rejected = 0;
  double temporal_step = 0, temporal_max_error = 0;
  bool scalar_affine = false, affine_transport = false;
  std::vector<Vec> reservoir_initial;
  double affine_a = 0, affine_b = 0;
  enum class GhostKind { ConstantNode, NodeHistory, PipeHistory, Reservoir };
  struct GhostBinding {GhostKind kind;size_t source,local;};
  struct LinkBinding {bool pipe;size_t source,node;};
  struct ComponentWorkspace {
    Config config;
    std::unique_ptr<Engine> engine;
    std::vector<size_t> real_nodes,real_pipes;
    std::vector<GhostBinding> ghosts;
    std::vector<LinkBinding> links;
    std::vector<const History*> input_histories;
  };
  struct SchedulerWorkspace {
    std::vector<int> signature;
    std::vector<size_t> component;
    std::vector<std::vector<size_t>> members,incident_p,incident_l,boundary_ids;
    std::vector<History> nodes_history,pipes_history;
    std::vector<Vec> node_final,pipe_final;
    std::vector<std::unique_ptr<ComponentWorkspace>> slots;
  };
  std::unique_ptr<SchedulerWorkspace> scheduler_workspace;
  size_t component_cache_builds=0,component_cache_hits=0,component_engines_created=0;
  struct TrialWorkspace {
    std::vector<Node> nodes,coarse_nodes;
    std::vector<Pipe> pipes,coarse_pipes;
    std::vector<size_t> ph_sizes,nh_sizes;
    std::vector<double> ph_ends,nh_ends;
    std::vector<bool> exchanging;
  } trial_workspace;
  struct AdvanceWorkspace {
    std::vector<std::pair<double,size_t>> queue;
    std::vector<size_t> due,touched;
  } advance_workspace;
  std::vector<bool> active_workspace;
  // Copy evolving state into existing allocations; geometry and endpoint maps
  // are structural and are refreshed by rebuilding the cache when necessary.
  static void copy_pipe_state(Pipe &to,const Pipe &from) {
    to.q=from.q;to.hydraulic_q=from.hydraulic_q;
    to.cells=from.cells;to.scalar_scratch=from.scalar_scratch;
    to.start=from.start;to.end=from.end;to.dt=from.dt;
    to.inlet_start=from.inlet_start;to.outlet=from.outlet;
    to.steps=from.steps;to.spatial_quiet=from.spatial_quiet;
  }
  struct LocalGroup {
    Config config;
    std::unique_ptr<Engine> engine;
    std::vector<size_t> nodes, pipes;
    size_t real_nodes = 0, epoch = 0;
    double clock = 0;
    std::vector<size_t> boundaries;
  };
  std::vector<std::unique_ptr<LocalGroup>> groups;
  std::vector<size_t> node_group;
  size_t hydraulic_epoch = 0;
  double state_value(double physical, double t, double end = -1) const {
    if (!affine_transport)
      return physical;
    if (affine_a == 0)
      return physical - affine_b * (end > t ? .5 * (t + end) : t);
    double inv = std::exp(-affine_a * t);
    if (end > t)
      inv *= -std::expm1(-affine_a * (end - t)) / (affine_a * (end - t));
    return (physical + affine_b / affine_a) * inv - affine_b / affine_a;
  }
  double physical_value(double state, double t) const {
    if (!affine_transport)
      return state;
    return affine_a == 0 ? state + affine_b * t
                         : std::exp(affine_a * t) * state +
                               affine_b * std::expm1(affine_a * t) / affine_a;
  }
  bool positive_state(const Vec &state, double t) const {
    return state.allFinite() &&
           (affine_transport ? physical_value(state[0], t) >= -1e-9
                             : state.minCoeff() >= 0);
  }
  void build_groups() {
    const size_t nn = c.nodes.size();
    std::vector<size_t> parent(nn);
    std::iota(parent.begin(), parent.end(), 0);
    std::function<size_t(size_t)> find = [&](size_t n) {
      return parent[n] == n ? n : parent[n] = find(parent[n]);
    };
    for (const auto &l : c.links)
      parent[find(l.a)] = find(l.b);
    std::map<size_t, size_t> roots;
    node_group.resize(nn);
    for (size_t n = 0; n < nn; ++n) {
      size_t root = find(n);
      if (!roots.count(root)) {
        roots[root] = groups.size();
        groups.push_back(std::make_unique<LocalGroup>());
      }
      size_t g = roots[root];
      node_group[n] = g;
      groups[g]->nodes.push_back(n);
    }
    std::vector<std::vector<size_t>> links(groups.size()),
        boundaries(groups.size());
    for (size_t e = 0; e < c.pipes.size(); ++e) {
      auto &p = c.pipes[e];
      groups[node_group[p.a]]->pipes.push_back(e);
      if (node_group[p.a] != node_group[p.b])
        groups[node_group[p.b]]->pipes.push_back(e);
    }
    for (size_t e = 0; e < c.links.size(); ++e)
      links[node_group[c.links[e].a]].push_back(e);
    for (size_t b = 0; b < c.boundaries.size(); ++b)
      boundaries[node_group[c.boundaries[b].node]].push_back(b);
    for (size_t g = 0; g < groups.size(); ++g) {
      auto &group = *groups[g];
      group.real_nodes = group.nodes.size();
      group.clock = time;
      group.boundaries = boundaries[g];
      if (group.real_nodes == 1 && c.nodes[group.nodes[0]].kind != "tank")
        continue;
      auto &sub = group.config;
      sub.reuse_components = c.reuse_components;
      sub.direct_prescribed_mixing = c.direct_prescribed_mixing;
      sub.affine_transport_allowed = affine_transport;
      sub.horizon = c.horizon;
      sub.species = c.species;
      sub.storage = c.storage;
      sub.model = c.model;
      sub.tankmodel = c.tankmodel;
      sub.numerics = c.numerics;
      sub.ncells = c.ncells;
      sub.reactive = c.reactive;
      sub.advection = c.advection;
      sub.dispersion = c.dispersion;
      group.real_nodes = group.nodes.size();
      std::map<size_t, size_t> local;
      for (auto n : group.nodes) {
        local[n] = sub.nodes.size();
        sub.nodes.push_back(c.nodes[n]);
      }
      auto endpoint = [&](size_t n) {
        if (!local.count(n)) {
          local[n] = sub.nodes.size();
          group.nodes.push_back(n);
          Node ghost = c.nodes[n];
          ghost.kind = "reservoir";
          ghost.demand = 0;
          sub.nodes.push_back(std::move(ghost));
        }
        return local[n];
      };
      for (auto e : group.pipes) {
        const auto &original = c.pipes[e];
        Pipe p;
        p.id = original.id;
        p.a = endpoint(original.a);
        p.b = endpoint(original.b);
        p.length = original.length;
        p.diameter = original.diameter;
        p.area = original.area;
        p.volume = original.volume;
        p.q = original.q;
        p.hydraulic_q = original.hydraulic_q;
        p.cells = {original.cells.front(), original.cells.back()};
        p.outlet = original.outlet;
        sub.pipes.push_back(std::move(p));
      }
      for (auto e : links[g]) {
        auto l = c.links[e];
        l.a = local.at(l.a);
        l.b = local.at(l.b);
        sub.links.push_back(l);
      }
      for (auto b : boundaries[g]) {
        auto boundary = c.boundaries[b];
        boundary.node = local.at(boundary.node);
        sub.boundaries.push_back(boundary);
      }
      group.engine = std::make_unique<Engine>(sub);
      group.engine->time = time;
    }
  }
  void advance_group(size_t index, double stop) {
    auto &g = *groups[index];
    if (!g.engine) {
      const size_t node = g.nodes[0];
      auto &n = c.nodes[node];
      double h = stop - g.clock;
      Vec reacted;
      bool active = n.demand != 0;
      for (auto e : g.pipes) {
        active |= std::abs(c.pipes[e].q) > 1e-20;
        for (double value : conductance[e])
          active |= value > 0;
      }
      if (!affine_transport && !active && h > 0 && c.reactive &&
          n.kind == "junction")
        reacted = c.tankmodel->React(n.c, g.clock, h, 0, 1, 1, 0, c.numerics);
      for (size_t s = 0; s < ns; ++s) {
        if (c.storage[s] != "water_volume")
          continue;
        double rhs = 0, diag = 0;
        for (auto e : g.pipes) {
          const auto &p = c.pipes[e];
          double diffusion = conductance[e][s];
          if (p.a == node) {
            rhs += diffusion * p.cells.front()[s];
            diag += diffusion;
          }
          if (p.b == node) {
            rhs += diffusion * p.cells.back()[s];
            diag += diffusion;
          }
          if (c.species[s].advected) {
            size_t u = p.q >= 0 ? p.a : p.b, v = p.q >= 0 ? p.b : p.a;
            double q = std::abs(p.q);
            if (v == node)
              rhs += q * p.outlet[s];
            if (u == node)
              diag += q;
          }
        }
        if (c.species[s].advected) {
          diag += std::max(0., n.demand);
          rhs += std::max(0., -n.demand) *
                 state_value(c.species[s].initial, g.clock, stop);
        }
        double value = n.c[s];
        bool fixed = n.kind == "reservoir";
        if (fixed)
          value = state_value(reservoir_initial[node][s], g.clock, stop);
        for (auto b : g.boundaries)
          if (c.boundaries[b].species == s) {
            fixed = true;
            value = state_value(c.boundaries[b].at(g.clock), g.clock, stop);
          }
        if (!fixed && diag > 1e-30)
          value = rhs / diag;
        else if (!fixed && reacted.size())
          value = reacted[s];
        if (!(std::isfinite(value) && (affine_transport || value >= -1e-10)))
          require(false, "Invalid local mixing at " + n.id);
        if (!affine_transport)
          value = std::max(0., value);
        n.integral[s] += h * value;
        n.c[s] = value;
      }
      g.clock = stop;
      return;
    }
    auto &sub = g.config;
    auto &engine = *g.engine;
    for (size_t k = 0; k < g.real_nodes; ++k)
      sub.nodes[k] = c.nodes[g.nodes[k]];
    const bool reset = g.epoch != hydraulic_epoch;
    if (reset) {
      for (auto &solver : engine.mixing_solvers)
        solver.reset();
      std::fill(engine.netflow.begin(), engine.netflow.end(), 0);
    }
    for (size_t k = 0; k < g.pipes.size(); ++k) {
      const auto &p = c.pipes[g.pipes[k]];
      auto &local = sub.pipes[k];
      local.cells.front() = p.cells.front();
      local.cells.back() = p.cells.back();
      local.outlet = p.outlet;
      if (reset) {
        local.q = p.q;
        local.hydraulic_q = p.hydraulic_q;
        engine.conductance[k] = conductance[g.pipes[k]];
        engine.netflow[local.a] -= p.q;
        engine.netflow[local.b] += p.q;
      }
    }
    if (reset) {
      for (auto &l : sub.links) { // Link IDs are unique; resolve once per
                                  // hydraulic epoch.
        const auto it = link_index.find(l.id);
        const auto &global = c.links.at(it->second);
        l.q = global.q;
        l.hydraulic_q = global.hydraulic_q;
        engine.netflow[l.a] -= l.q;
        engine.netflow[l.b] += l.q;
      }
      g.epoch = hydraulic_epoch;
    }
    const auto oldsteps = engine.tanksteps;
    engine.integrate_nodes(stop);
    tanksteps += engine.tanksteps - oldsteps;
    engine.time = stop;
    for (size_t k = 0; k < g.real_nodes; ++k) {
      auto &n = c.nodes[g.nodes[k]];
      n.c = sub.nodes[k].c;
      n.integral = sub.nodes[k].integral;
      n.volume = sub.nodes[k].volume;
    }
  }
  std::map<std::string, size_t> link_index;

  explicit Engine(Config &config) : c(config), ns(c.species.size()), flux_ledger(c.pipes.size(),ns) {
    if(c.profile){profile_pipe_indices.resize(c.pipes.size());std::iota(profile_pipe_indices.begin(),profile_pipe_indices.end(),0);}
    for (size_t k = 0; k < c.links.size(); ++k)
      link_index[c.links[k].id] = k;
    scalar_affine = c.model->ScalarAffine(affine_a, affine_b);
    double ta = 0, tb = 0;
    affine_transport = c.affine_transport_allowed && scalar_affine &&
                       c.tankmodel->ScalarAffine(ta, tb) && ta == affine_a &&
                       tb == affine_b && std::abs(affine_a) * c.horizon <= 20;
    for (const auto &p : c.pipes)
      if (!p.parameters.empty())
        affine_transport = false;
    for (const auto &n : c.nodes)
      reservoir_initial.push_back(n.c);
    for (auto &p : c.pipes)
      if (ns == 1)
        p.scalar_scratch.resize(p.cells.size());
    // Node kinds are structural and remain unchanged during trials/hydraulics.
    all_nodes_prescribed=c.direct_prescribed_mixing &&
      std::all_of(c.nodes.begin(),c.nodes.end(),[](const Node &n){
        return n.kind=="reservoir" || n.kind=="tank";
      });
    mixing_solvers.resize(ns);
    mixing_matrices.resize(ns);
    conductance.resize(c.pipes.size(), std::vector<double>(ns));
    netflow.resize(c.nodes.size());
    for (size_t n = 0; n < c.nodes.size(); ++n)
      if (c.nodes[n].kind == "tank")
        tankids.push_back(n);
    for (size_t e = 0; e < c.pipes.size(); ++e)
      for (size_t s = 0; s < ns; ++s)
        conductance[e][s] = 2 * c.pipes[e].area * c.species[s].diffusion /
                            (c.pipes[e].length / c.pipes[e].cells.size());
  }
  void hydraulics(const json &state) {
    ++hydraulic_epoch;
    for (auto &solver : mixing_solvers)
      solver.reset();
    require(state.at("converged").get<bool>(),
            "Hydraulic state did not converge; quality stopped");
    std::fill(netflow.begin(), netflow.end(), 0);
    for (auto &p : c.pipes) {
      const auto &h = state.at("links").at(p.id);
      for (size_t si = 0; si < ns; ++si)
        conductance[&p - c.pipes.data()][si] =
            h.at("enabled").get<bool>()
                ? 2 * p.area * c.species[si].diffusion / (p.length / p.cells.size())
                : 0;
      p.hydraulic_q =
          h.at("enabled").get<bool>()
              ? h.value("transport_flow_m3s", h.at("flow_m3s").get<double>())
              : 0;
      p.hydraulic_q *= p.hydraulic_sign;
      p.q = c.advection ? p.hydraulic_q : 0;
      netflow[p.a] -= p.q;
      netflow[p.b] += p.q;
    }
    for (auto &l : c.links) {
      const auto &h = state.at("links").at(l.id);
      l.hydraulic_q =
          h.at("enabled").get<bool>()
              ? h.value("transport_flow_m3s", h.at("flow_m3s").get<double>())
              : 0;
      l.q = c.advection ? l.hydraulic_q : 0;
      netflow[l.a] -= l.q;
      netflow[l.b] += l.q;
    }
    for (auto &n : c.nodes) {
      const auto &h = state.at("nodes").at(n.id);
      n.demand = c.advection && n.kind == "junction"
                     ? h.at("demand_m3s").get<double>()
                     : 0;
      if (n.kind == "tank" && (time == 0 || c.advection))
        n.volume = h.at("volume_m3").get<double>();
      require(n.kind != "tank" || n.volume > 0,
              "Tank has no positive mixing volume: " + n.id);
    }
  }
  // Algebraic mixing includes paired diffusive end fluxes and zero-storage
  // valves/pumps. Closed links have no advective exchange. Pipe diffusion
  // remains internal; a closed pipe has reflecting end conditions.
  const std::vector<Vec>& mixing(double t, const std::vector<Vec> &tankc,
                          double end = -1) const {
    ProfileTimer profile_mixing(c.profile?&c.profile->mixing_s:nullptr);
    if(c.profile){++c.profile->mixing_calls;c.profile->mixing_nodes+=c.nodes.size();if(all_nodes_prescribed)++c.profile->prescribed_mixing_calls;}
    const size_t nn = c.nodes.size();
    auto &result=mixing_result_workspace;
    if(result.size()!=nn)result.assign(nn,Vec::Zero(ns));
    else for(auto &value:result)value.setZero();
    if(all_nodes_prescribed) {
      // Every mixing equation is x[n] = prescribed[n]: the old sparse
      // matrix is exactly the identity. Tank mass/volume evolution remains
      // in integrate_nodes; here tankc contains the current RK-stage values.
      size_t tank=0;
      for(size_t n=0;n<nn;++n) {
        if(c.nodes[n].kind=="tank") {
          const auto &value=tankc.at(tank++);
          for(size_t s=0;s<ns;++s)if(c.storage[s]=="water_volume")result[n][s]=value[s];
        } else {
          auto history=c.prescribed_history.find(n);
          if(history!=c.prescribed_history.end()) {
            Vec value=history->second(t,end);
            for(size_t s=0;s<ns;++s)if(c.storage[s]=="water_volume")result[n][s]=value[s];
          } else {
            for(size_t s=0;s<ns;++s)if(c.storage[s]=="water_volume")
              result[n][s]=state_value(reservoir_initial[n][s],t,end);
          }
        }
      }
      // Explicit species boundary conditions override reservoir/tank values,
      // exactly as on the general mixing path. Non-water storage is untouched.
      for(const auto &b:c.boundaries)if(c.storage[b.species]=="water_volume")
        result[b.node][b.species]=state_value(b.at(t),t,end);
      for(size_t n=0;n<nn;++n)for(size_t s=0;s<ns;++s)if(c.storage[s]=="water_volume") {
        double &value=result[n][s];
        require(std::isfinite(value),"Quality junction solve failed");
        if(!affine_transport) {
          if(value < -1e-10)require(false,"Negative mixed concentration at "+c.nodes[n].id);
          value=std::max(0.,value);
        }
      }
      return result;
    }
    std::map<size_t, size_t> ti;
    for (size_t k = 0; k < tankids.size(); ++k)
      ti[tankids[k]] = k;
    for (size_t s = 0; s < ns; ++s) {
      if (c.storage[s] != "water_volume")
        continue;
      std::vector<double> diag(nn, 0), rhs(nn, 0);
      std::vector<Eigen::Triplet<double>> entries;
      for (size_t e = 0; e < c.pipes.size(); ++e) {
        const auto &p = c.pipes[e];
        const double g = conductance[e][s];
        rhs[p.a] += g * p.cells.front()[s];
        rhs[p.b] += g * p.cells.back()[s];
        diag[p.a] += g;
        diag[p.b] += g;
        if (c.species[s].advected) {
          size_t u = p.q >= 0 ? p.a : p.b, v = p.q >= 0 ? p.b : p.a;
          rhs[v] += std::abs(p.q) * p.outlet[s];
          diag[u] += std::abs(p.q);
        }
      }
      for (const auto &l : c.links)
        if (c.species[s].advected && l.q != 0) {
          size_t u = l.q >= 0 ? l.a : l.b, v = l.q >= 0 ? l.b : l.a;
          double q = std::abs(l.q);
          diag[u] += q;
          entries.emplace_back(v, u, -q);
        }
      std::vector<bool> fixed(nn, false);
      for (size_t n = 0; n < nn; ++n) {
        if (c.species[s].advected) {
          diag[n] += std::max(0., c.nodes[n].demand);
          rhs[n] += std::max(0., -c.nodes[n].demand) *
                    state_value(c.species[s].initial, t, end);
        }
        if (c.nodes[n].kind == "reservoir" || ti.count(n)) {
          fixed[n] = true;
          rhs[n] = ti.count(n) ? tankc.at(ti.at(n))[s]
                               : (c.prescribed_history.count(n) ? c.prescribed_history.at(n)(t,end)[s] : state_value(reservoir_initial[n][s], t, end));
        }
      }
      for (const auto &b : c.boundaries)
        if (b.species == s) {
          fixed[b.node] = true;
          rhs[b.node] = state_value(b.at(t), t, end);
        }
      for (size_t n = 0; n < nn; ++n)
        if (diag[n] <= 1e-30 && !fixed[n]) {
          fixed[n] = true;
          rhs[n] = c.nodes[n].c[s];
        }
      entries.erase(
          std::remove_if(entries.begin(), entries.end(),
                         [&](const auto &x) { return fixed[x.row()]; }),
          entries.end());
      // Independent junction balances: every zero-volume inflow comes from
      // a prescribed node. Unknown-to-unknown coupling retains the sparse solve.
      if(c.direct_prescribed_mixing && std::all_of(entries.begin(),entries.end(),
          [&](const auto &entry){return fixed[entry.col()];})) {
        std::vector<double> mixed=rhs;
        for(const auto &entry:entries)
          mixed[entry.row()]-=entry.value()*rhs[entry.col()];
        double residual2=0, rhs2=0;
        for(size_t n=0;n<nn;++n) {
          double value=fixed[n]?rhs[n]:mixed[n]/diag[n];
          require(std::isfinite(value),"Quality junction solve failed");
          double residual=(fixed[n]?value:diag[n]*value)-mixed[n];
          residual2+=residual*residual;rhs2+=rhs[n]*rhs[n];
          if(!(affine_transport || value>=-1e-10))
            require(false,"Negative mixed concentration at "+c.nodes[n].id);
          result[n][s]=affine_transport?value:std::max(0.,value);
        }
        require(std::sqrt(residual2)<=1e-8*(1+std::sqrt(rhs2)),
                "Quality junction residual too large");
        if(c.profile)++c.profile->weighted_mixing_solves;
        continue;
      }
      for (size_t n = 0; n < nn; ++n)
        entries.emplace_back(n, n, fixed[n] ? 1 : diag[n]);
      auto &a=mixing_matrices[s];
      if (!mixing_solvers[s]) {
        a.resize(nn,nn);a.setFromTriplets(entries.begin(), entries.end());
        mixing_solvers[s] =
            std::make_unique<Eigen::SparseLU<Eigen::SparseMatrix<double>>>();
        mixing_solvers[s]->compute(a);
        if(c.profile)++c.profile->sparse_factorizations;
      }
      auto &lu = *mixing_solvers[s];
      require(lu.info() == Eigen::Success,
              "Singular zero-storage quality mixing component (check directed "
              "pump/valve loops)");
      Vec b(nn);
      for (size_t n = 0; n < nn; ++n)
        b[n] = rhs[n];
      Vec x = lu.solve(b);
      if(c.profile)++c.profile->sparse_solves;
      require(lu.info() == Eigen::Success && x.allFinite(),
              "Quality junction solve failed");
      require((a * x - b).norm() <= 1e-8 * (1 + b.norm()),
              "Quality junction residual too large");
      for (size_t n = 0; n < nn; ++n) {
        if(!(affine_transport || x[n] >= -1e-10))
          require(false,"Negative mixed concentration at " + c.nodes[n].id);
        result[n][s] = affine_transport ? x[n] : std::max(0., x[n]);
      }
    }
    return result;
  }
  std::vector<Vec> tankc() const {
    std::vector<Vec> v;
    for (auto n : tankids)
      v.push_back(c.nodes[n].c);
    return v;
  }
  std::vector<Vec> mass_rates(double t, const std::vector<Vec> &mass,
                              const std::vector<double> &vol,
                              std::vector<Vec> &mixed) {
    std::vector<Vec> concentrations;
    for (size_t k = 0; k < mass.size(); ++k) {
      require(vol[k] > 0, "Tank emptied during quality step");
      concentrations.push_back(mass[k] / vol[k]);
    }
    mixed = mixing(t, concentrations);
    std::vector<Vec> rate(tankids.size(), Vec::Zero(ns));
    std::map<size_t, size_t> ti;
    for (size_t k = 0; k < tankids.size(); ++k)
      ti[tankids[k]] = k;
    for (size_t e = 0; e < c.pipes.size(); ++e) {
      const auto &p = c.pipes[e];
      for (size_t s = 0; s < ns; ++s) {
        double g = conductance[e][s];
        if (ti.count(p.a))
          rate[ti[p.a]][s] += g * (p.cells.front()[s] - mixed[p.a][s]);
        if (ti.count(p.b))
          rate[ti[p.b]][s] += g * (p.cells.back()[s] - mixed[p.b][s]);
        if (c.species[s].advected) {
          size_t u = p.q >= 0 ? p.a : p.b, v = p.q >= 0 ? p.b : p.a;
          double q = std::abs(p.q);
          if (ti.count(u))
            rate[ti[u]][s] -= q * mixed[u][s];
          if (ti.count(v))
            rate[ti[v]][s] += q * p.outlet[s];
        }
      }
    }
    for (const auto &l : c.links) {
      size_t u = l.q >= 0 ? l.a : l.b, v = l.q >= 0 ? l.b : l.a;
      for (size_t s = 0; s < ns; ++s)
        if (c.species[s].advected) {
          double f = std::abs(l.q) * mixed[u][s];
          if (ti.count(u))
            rate[ti[u]][s] -= f;
          if (ti.count(v))
            rate[ti[v]][s] += f;
        }
    }
    for (size_t k = 0; k < tankids.size(); ++k) {
      auto n = tankids[k];
      for (size_t s = 0; s < ns; ++s)
        if (c.species[s].advected)
          rate[k][s] += std::max(0., -c.nodes[n].demand) *
                            state_value(c.species[s].initial, t) -
                        std::max(0., c.nodes[n].demand) * mixed[n][s];
      if (!affine_transport)
        rate[k] +=
            vol[k] * c.tankmodel->Source(concentrations[k], t, 0, 1, 1, 0);
    }
    for (const auto &b : c.boundaries)
      if (ti.count(b.node))
        rate[ti[b.node]][b.species] =
            (netflow[b.node] - c.nodes[b.node].demand) *
                state_value(b.at(t), t) +
            (affine_transport
                 ? -vol[ti[b.node]] * (affine_a * b.at(t) + affine_b) *
                       std::exp(-affine_a * t)
                 : 0);
    return rate;
  }
  // Integrate tank mass AND the node concentration ledger with the same RK
  // stages. This preserves transfer accounting with unequal pipe time steps.
  void integrate_nodes(double stop) {
    ProfileTimer profile_nodes(c.profile?&c.profile->nodes_s:nullptr);
    ProfileTimer profile_dynamic_nodes(c.profile && (c.profile->phase==TransportProfile::Coarse || c.profile->phase==TransportProfile::Fine)?&c.profile->dynamic_nodes_s:nullptr);
    // A disconnected junction has no mixing equation. Its resident water
    // still reacts/ages; no fictitious mass enters any connected pipe.
    std::vector<bool> temporary_active;
    auto &active=c.reuse_components?active_workspace:temporary_active;active.assign(c.nodes.size(),false);
    for (size_t e = 0; e < c.pipes.size(); ++e) {
      const auto &p = c.pipes[e];
      bool exchange = std::abs(p.q) > 1e-20;
      for (double g : conductance[e])
        exchange |= g > 0;
      if (exchange)
        active[p.a] = active[p.b] = true;
    }
    for (const auto &l : c.links)
      if (std::abs(l.q) > 1e-20)
        active[l.a] = active[l.b] = true;
    for (size_t n = 0; n < c.nodes.size(); ++n)
      if (c.nodes[n].kind == "junction" && !active[n] &&
          c.nodes[n].demand == 0 && c.reactive && !affine_transport)
        c.nodes[n].c = c.tankmodel->React(c.nodes[n].c, time, stop - time, 0, 1,
                                          1, 0, c.numerics);
    for (const auto &b : c.boundaries)
      if (c.nodes[b.node].kind == "tank")
        c.nodes[b.node].c[b.species] = state_value(b.at(time), time);
    double t = time, h = stop - time;
    if (tankids.empty()) {
      // Resolve upstream discontinuities in exported node histories without
      // forcing the pipe clocks to synchronize at these algebraic events.
      auto knot=std::upper_bound(c.history_knots.begin(),c.history_knots.end(),t);
      while(t<stop) {
        double end=knot!=c.history_knots.end()?std::min(stop,*knot):stop;
        const auto &mixed=mixing(t,{},end);
        for(size_t n=0;n<c.nodes.size();++n) {
          if(capture_history)append_history(node_history[n],t,end,mixed[n]);
          c.nodes[n].integral+=(end-t)*mixed[n];c.nodes[n].c=mixed[n];
        }
        t=end;if(knot!=c.history_knots.end() && *knot<=t)++knot;
      }
      return;
    }
    std::vector<Vec> mass;
    std::vector<double> vol;
    for (auto n : tankids) {
      vol.push_back(c.nodes[n].volume);
      mass.push_back(c.nodes[n].volume * c.nodes[n].c);
    }
    int trials = 0;
    while (t < stop - 1e-12) {
      require(++trials <= 1000000, "Tank quality substep limit");
      h = std::min(h, stop - t);
      std::vector<Vec> mix0, mix1;
      auto f0 = mass_rates(t, mass, vol, mix0);
      auto predicted = mass;
      auto endvol = vol;
      bool positive = true;
      for (size_t k = 0; k < mass.size(); ++k) {
        predicted[k] += h * f0[k];
        endvol[k] += h * (netflow[tankids[k]] - c.nodes[tankids[k]].demand);
        positive &=
            endvol[k] > 0 && positive_state(predicted[k] / endvol[k], t + h);
      }
      if (!positive) {
        h *= .5;
        require(h > 1e-10, "Tank reaction/volume cannot remain positive");
        continue;
      }
      auto f1 = mass_rates(std::nextafter(t + h, t), predicted, endvol, mix1);
      auto corrected = mass;
      double err = 0;
      for (size_t k = 0; k < mass.size(); ++k) {
        corrected[k] += .5 * h * (f0[k] + f1[k]);
        positive &= positive_state(corrected[k] / endvol[k], t + h);
        Vec a = corrected[k] / endvol[k], b = predicted[k] / endvol[k];
        if (affine_transport) {
          a[0] = physical_value(a[0], t + h);
          b[0] = physical_value(b[0], t + h);
        }
        for(Eigen::Index k=0;k<a.size();++k)
          err=std::max(err,std::abs(a[k]-b[k])/(c.numerics.Absolute(k)+c.numerics.relative_tolerance*std::abs(a[k])));
      }
      if (!positive || err > 1) {
        h *= .5;
        require(h > 1e-10, "Tank accuracy cannot be achieved");
        continue;
      }
      for (size_t n = 0; n < c.nodes.size(); ++n) {
        if(capture_history) append_history(node_history[n],t,t+h,(.5*(mix0[n]+mix1[n])).eval());
        c.nodes[n].integral += .5 * h * (mix0[n] + mix1[n]);
      }
      mass = std::move(corrected);
      vol = std::move(endvol);
      t += h;
      ++tanksteps;
      h *= err < .1 ? 2 : 1;
    }
    for (size_t k = 0; k < mass.size(); ++k) {
      auto &n = c.nodes[tankids[k]];
      n.volume = vol[k];
      n.c = mass[k] / vol[k];
    }
    for (const auto &b : c.boundaries)
      if (c.nodes[b.node].kind == "tank")
        c.nodes[b.node].c[b.species] = state_value(b.at(stop), stop);
    const auto &mixed = mixing(stop, tankc());
    for (size_t n = 0; n < c.nodes.size(); ++n)
      if (c.nodes[n].kind != "tank")
        c.nodes[n].c = mixed[n];
  }
  void react(Pipe &p, double t, double h) {
    if (affine_transport || !c.reactive || h == 0)
      return;
    if (scalar_affine && p.parameters.empty()) {
      double scale = std::exp(affine_a * h),
             offset = affine_a == 0
                          ? affine_b * h
                          : affine_b * std::expm1(affine_a * h) / affine_a;
      for (auto &cell : p.cells) {
        double value = cell[0] * scale + offset;
        require(std::isfinite(value) && value >= 0,
                "Nonfinite/negative affine pipe reaction: " + p.id);
        cell[0] = value;
      }
      reaction_calls += p.cells.size();
      return;
    }
    for (size_t k = 0; k < p.cells.size(); ++k) {
      p.cells[k] = c.model->React(
          p.cells[k], t, h, (k + .5) * p.length / p.cells.size(), p.diameter,
          p.length, p.hydraulic_q / p.area, c.numerics, p.parameters);
      ++reaction_calls;
    }
  }
  // Outlet predictors are held only for this pipe's interval. A strict CFL
  // bound on each finite volume prevents new inlet water reaching its outlet.
  void prepare(Pipe &p, double t, double stop) {
    auto *cost=c.profile?&c.profile->pipes[profile_pipe_indices[&p-c.pipes.data()]]:nullptr;
    bool spatial=c.profile && c.profile->phase==TransportProfile::Spatial;
    ProfileTimer profile_prepare(cost && !spatial?&cost->kernel_s:nullptr);
    double h = std::min(c.maxstep, stop - t), v = p.volume / p.cells.size(),
           dx = p.length / p.cells.size();
    for (size_t s = 0; s < ns; ++s) {
      double loss = (c.species[s].advected ? std::abs(p.q) : 0) +
                    (p.cells.size()==1?4:3) * p.area * c.species[s].diffusion / dx;
      if (loss > 0)
        h = std::min(h, c.cfl * v / loss);
    }
    if (!(h > 0 && t + h > t))
      require(false, "Pipe local timestep underflow: " + p.id);
    if(cost && !spatial) {
      ++cost->prepare_calls;
      if(c.profile->phase==TransportProfile::Coarse)++cost->coarse_calls;
      if(c.profile->phase==TransportProfile::Fine)++cost->fine_calls;
      cost->min_dt=std::min(cost->min_dt,h);
      cost->min_cells=std::min(cost->min_cells,p.cells.size());cost->max_cells=std::max(cost->max_cells,p.cells.size());
      cost->max_velocity=std::max(cost->max_velocity,std::abs(p.q)/p.area);
      if(p.q!=0)cost->min_tau=std::min(cost->min_tau,p.volume/std::abs(p.q));
    }
    p.start = t;
    p.dt = h;
    p.end = t + h;
    react(p, t, h / 2);
    p.outlet = p.q >= 0 ? p.cells.back() : p.cells.front();
    // Both endpoint histories, flattened into one vector.
    p.inlet_start.resize(2 * ns);
    p.inlet_start.head(ns) = c.nodes[p.a].integral;
    p.inlet_start.tail(ns) = c.nodes[p.b].integral;
  }
  void finish(Pipe &p, size_t e) {
    auto *cost=c.profile?&c.profile->pipes[profile_pipe_indices[e]]:nullptr;
    ProfileTimer profile_finish(cost && c.profile->phase!=TransportProfile::Spatial?&cost->kernel_s:nullptr);
    if(capture_history && !suppress_flux) append_history(pipe_history[e],p.start,p.end,p.outlet);
    if(flux_ledger.Active() && !suppress_flux) {
      Vec a=Vec::Zero(ns), b=Vec::Zero(ns);
      Vec ia=c.nodes[p.a].integral-p.inlet_start.head(ns);
      Vec ib=c.nodes[p.b].integral-p.inlet_start.tail(ns);
      for(size_t k=0;k<ns;++k) {
        double q=c.species[k].advected?std::abs(p.q):0;
        a[k]=(p.q>=0?q*ia[k]:-q*p.dt*p.outlet[k])+conductance[e][k]*(ia[k]-p.dt*p.cells.front()[k]);
        b[k]=(p.q>=0?-q*p.dt*p.outlet[k]:q*ib[k])+conductance[e][k]*(ib[k]-p.dt*p.cells.back()[k]);
      }
      flux_ledger.Stage(e,a,b);
    }
    if (ns == 1) {
      const double h = p.dt, v = p.volume / p.cells.size(), dx = p.length / p.cells.size();
      const double ia = c.nodes[p.a].integral[0] - p.inlet_start[0],
                   ib = c.nodes[p.b].integral[0] - p.inlet_start[1];
      const double q = c.species[0].advected ? std::abs(p.q) : 0,
                   g = p.area * c.species[0].diffusion / dx,
                   ge = conductance[e][0];
      for (int k = 0; k < int(p.cells.size()); ++k) {
        const double old = p.cells[k][0];
        double value = old;
        if (q > 0) {
          double in = p.q >= 0
                          ? (k == 0 ? ia : h * p.cells[k - 1][0])
                          : (k == int(p.cells.size()) - 1 ? ib : h * p.cells[k + 1][0]);
          value += q / v * (in - h * old);
        }
        if (k > 0)
          value += h * g / v * (p.cells[k - 1][0] - old);
        if (k < int(p.cells.size()) - 1)
          value += h * g / v * (p.cells[k + 1][0] - old);
        if (k == 0)
          value += ge / v * (ia - h * old);
        if (k == int(p.cells.size()) - 1)
          value += ge / v * (ib - h * old);
        if (!(std::isfinite(value) && (affine_transport || value >= -1e-9)))
          require(false, "Invalid scalar transport: " + p.id);
        p.scalar_scratch[k] = affine_transport ? value : std::max(0., value);
      }
      for (int k = 0; k < int(p.cells.size()); ++k)
        p.cells[k][0] = p.scalar_scratch[k];
      react(p, p.start + h / 2, h / 2);
      ++p.steps;
      return;
    }

    const double h = p.dt, v = p.volume / p.cells.size(), dx = p.length / p.cells.size();
    auto next = p.cells;
    Vec ia = c.nodes[p.a].integral - p.inlet_start.head(ns),
        ib = c.nodes[p.b].integral - p.inlet_start.tail(ns);
    for (size_t s = 0; s < ns; ++s) {
      double q = c.species[s].advected ? std::abs(p.q) : 0;
      if (q > 0) {
        bool forward = p.q >= 0;
        for (int k = 0; k < int(p.cells.size()); ++k) {
          double incoming;
          if (forward)
            incoming = k == 0 ? ia[s] : h * p.cells[k - 1][s];
          else
            incoming = k == int(p.cells.size()) - 1 ? ib[s] : h * p.cells[k + 1][s];
          next[k][s] += q / v * (incoming - h * p.cells[k][s]);
        }
      }
      double g = p.area * c.species[s].diffusion / dx;
      for (int k = 0; k < int(p.cells.size()) - 1; ++k) {
        double amount = h * g * (p.cells[k][s] - p.cells[k + 1][s]);
        next[k][s] -= amount / v;
        next[k + 1][s] += amount / v;
      }
      const double ge = conductance[e][s];
      next.front()[s] += ge / v * (ia[s] - h * p.cells.front()[s]);
      next.back()[s] += ge / v * (ib[s] - h * p.cells.back()[s]);
    }
    for (auto &cell : next) {
      require(cell.allFinite() && cell.minCoeff() >= -1e-9,
              "Nonpositive/nonfinite pipe transport: " + p.id);
      cell = cell.cwiseMax(0.);
    }
    p.cells = std::move(next);
    react(p, p.start + h / 2, h / 2);
    ++p.steps;
  }
  void finish_unpublished(Pipe &p,size_t e) {
    struct Guard { bool &v; bool old; ~Guard(){v=old;} } guard{suppress_flux,suppress_flux};
    suppress_flux=true;finish(p,e);
  }
  void advance(double stop) {
    if(!flux_trial) flux_ledger.Begin(time);
    if (c.local_coupling && groups.empty())
      build_groups();
    using Event = std::pair<double, size_t>;
    AdvanceWorkspace temporary_advance;
    auto &work=c.reuse_components?advance_workspace:temporary_advance;
    auto &queue=work.queue;queue.clear();
    auto &due=work.due;auto &touched=work.touched;
    auto push=[&](Event e){queue.push_back(e);std::push_heap(queue.begin(),queue.end(),std::greater<Event>());};
    for (size_t e = 0; e < c.pipes.size(); ++e) {
      prepare(c.pipes[e], time, stop);
      push({c.pipes[e].end, e});
    }
    while (time < stop - 1e-10) {
      double next = queue.empty() ? stop : queue.front().first;
      next = std::min(next, stop);
      if (!c.local_coupling)
        integrate_nodes(next);
      time = next;
      ++events;
      due.clear();
      while (!queue.empty() && queue.front().first <= time + 1e-10) {
        due.push_back(queue.front().second);
        std::pop_heap(queue.begin(),queue.end(),std::greater<Event>());queue.pop_back();
      }
      if (c.local_coupling) {
        touched.clear();
        for (auto e : due) {
          touched.push_back(node_group[c.pipes[e].a]);
          touched.push_back(node_group[c.pipes[e].b]);
        }
        std::sort(touched.begin(), touched.end());
        touched.erase(std::unique(touched.begin(), touched.end()),
                      touched.end());
        for (auto g : touched)
          advance_group(g, time);
      }
      // Commit all simultaneous outlets before constructing new predictors.
      for (auto e : due)
        finish(c.pipes[e], e);
      if (time < stop - 1e-10)
        for (auto e : due) {
          prepare(c.pipes[e], time, stop);
          push({c.pipes[e].end, e});
        }
    }
    for (auto &p : c.pipes)
      p.outlet = p.q >= 0 ? p.cells.back() : p.cells.front();
    if (c.local_coupling) {
      for (size_t g = 0; g < groups.size(); ++g)
        advance_group(g, time);
      if(!flux_trial) flux_ledger.Commit(time);
      return;
    }
    const auto &mixed = mixing(time, tankc());
    for (size_t n = 0; n < c.nodes.size(); ++n)
      if (c.nodes[n].kind != "tank")
        c.nodes[n].c = mixed[n];
    if(!flux_trial) flux_ledger.Commit(time);
  }
  static void append_history(History &history, double a, double b, const Vec &value) {
    if(b<=a) return;
    if(!history.empty() && history.back().end==a &&
       (history.back().outlet-value).cwiseAbs().maxCoeff()==0) history.back().end=b;
    else history.push_back({a,b,value});
  }
  static Vec history_value(const History &history, double a, double b, const Vec &final) {
    if(b<=a) {
      auto it=std::upper_bound(history.begin(),history.end(),a,
        [](double t,const AcceptedInterval &v){return t<v.end;});
      return it==history.end()?final:it->outlet;
    }
    require(!history.empty() && a>=history.front().start-1e-8 && b<=history.back().end+1e-8,
            "Attempt to consume uncommitted component history");
    Vec integral=Vec::Zero(final.size());
    auto it=std::lower_bound(history.begin(),history.end(),a,
       [](const AcceptedInterval &v,double t){return v.end<=t;});
    for(;it!=history.end() && it->start<b;++it)
      integral+=std::max(0.,std::min(b,it->end)-std::max(a,it->start))*it->outlet;
    return integral/(b-a);
  }

  bool advance_pipe_local(double stop) {
    // Acyclic advective dependencies can be finalized upstream first. Strongly
    // coupled storage/diffusion/cycles retain the transactional reference path.
    if(!c.links.empty()) {fallback_reason="zero-storage links require coupled scheduling";return false;}
    for(const auto &n:c.nodes) if(n.kind=="tank") {fallback_reason="tank coupling";return false;}
    for(const auto &sp:c.species) if(sp.diffusion>0) {fallback_reason="dispersive coupling";return false;}
    std::vector<std::vector<size_t>> incoming(c.nodes.size()), outgoing(c.nodes.size());
    std::vector<size_t> indegree(c.nodes.size(),0), order;
    for(size_t e=0;e<c.pipes.size();++e) {
      const auto &p=c.pipes[e];if(p.q==0)continue;
      size_t u=p.q>0?p.a:p.b,v=p.q>0?p.b:p.a;
      incoming[v].push_back(e);outgoing[u].push_back(e);
      if(c.nodes[v].kind!="reservoir") ++indegree[v];
    }
    std::queue<size_t> ready;
    for(size_t n=0;n<c.nodes.size();++n)if(indegree[n]==0)ready.push(n);
    while(!ready.empty()) {
      size_t n=ready.front();ready.pop();order.push_back(n);
      for(auto e:outgoing[n]) {
        const auto &p=c.pipes[e];size_t v=p.q>0?p.b:p.a;
        if(c.nodes[v].kind!="reservoir" && --indegree[v]==0)ready.push(v);
      }
    }
    if(order.size()!=c.nodes.size()) {fallback_reason="directed advective cycle";return false;}
    const auto requested=c.numerics;
    struct RestoreReactionTolerance { Config &c; QualityReactionNumerics n; ~RestoreReactionTolerance(){c.numerics=n;} } restore_tolerance{c,requested};
    c.numerics.absolute_tolerance*=.1;c.numerics.relative_tolerance*=.1;
    for(auto &v:c.numerics.species_absolute_tolerances)v*=.1;
    const double start=time;
    std::vector<std::vector<AcceptedInterval>> history(c.pipes.size());
    std::vector<double> covered(c.pipes.size(),start);
    const auto nodes_start=c.nodes;
    auto integral=[&](size_t node,double a,double b) {
      Vec value=Vec::Zero(ns);const auto &n=c.nodes[node];
      for(size_t k=0;k<ns;++k) {
        if(c.storage[k]!="water_volume")continue;
        bool fixed=n.kind=="reservoir";
        double prescribed=reservoir_initial[node][k];
        for(const auto &bc:c.boundaries)if(bc.node==node && bc.species==k){fixed=true;prescribed=bc.at(a);}
        if(fixed) {value[k]=(b-a)*state_value(prescribed,a,b);continue;}
        double denom=std::max(0.,n.demand),amount=0;
        for(auto e:outgoing[node])if(c.species[k].advected)denom+=std::abs(c.pipes[e].q);
        for(auto e:incoming[node])if(c.species[k].advected) {
          require(covered[e]>=b-1e-10,"Attempt to consume uncommitted pipe history");
          const auto &segments=history[e];
          auto first=std::lower_bound(segments.begin(),segments.end(),a,[](const AcceptedInterval &segment,double t){return segment.end<=t;});
          for(auto it=first;it!=segments.end();++it) {
            const auto &segment=*it;if(segment.start>=b)break;
            amount+=std::abs(c.pipes[e].q)*std::max(0.,std::min(b,segment.end)-std::max(a,segment.start))*segment.outlet[k];
          }
        }
        if(c.species[k].advected)amount+=std::max(0.,-n.demand)*(b-a)*state_value(c.species[k].initial,a,b);
        value[k]=denom>1e-30?amount/denom:(b-a)*n.c[k];
      }
      return value;
    };
    flux_ledger.Begin(start); // Output accounting publishes after the window;
    // dependency histories below publish each accepted pipe interval immediately.
    auto process=[&](size_t e) {
      auto &p=c.pipes[e];double t=start,proposal=c.maxstep;size_t trials=0;
      while(t<stop-1e-10) {
        require(++trials<=1000000,"Pipe-local trial limit: "+p.id);
        const Pipe original=p;
        const Vec na=c.nodes[p.a].integral,nb=c.nodes[p.b].integral;
        double h=std::min({proposal,c.maxstep,stop-t});
        for(size_t k=0;k<ns;++k)if(c.species[k].advected && std::abs(p.q)>0)
          h=std::min(h,c.cfl*p.volume/p.cells.size()/std::abs(p.q));
        double error=std::numeric_limits<double>::infinity();std::string reason;
        std::vector<AcceptedInterval> accepted_segments;
        Vec transfer_a=Vec::Zero(ns),transfer_b=Vec::Zero(ns);
        auto trial=[&](int count) {
          p=original;std::vector<AcceptedInterval> segments;
          Vec ta=Vec::Zero(ns),tb=Vec::Zero(ns);
          for(int part=0;part<count;++part) {
            double a=t+part*h/count,b=t+(part+1)*h/count;
            c.nodes[p.a].integral.setZero();c.nodes[p.b].integral.setZero();
            prepare(p,a,b);
            require(std::abs(p.end-b)<1e-8,"Pipe trial crossed CFL horizon");
            Vec ia=Vec::Zero(ns),ib=Vec::Zero(ns);
            if(p.q>0)ia=integral(p.a,a,b);
            if(p.q<0)ib=integral(p.b,a,b);
            c.nodes[p.a].integral=ia;c.nodes[p.b].integral=ib;
            segments.push_back({a,b,p.outlet});
            for(size_t k=0;k<ns;++k) {
              double q=c.species[k].advected?std::abs(p.q):0;
              ta[k]+=p.q>=0?q*ia[k]:-q*(b-a)*p.outlet[k];
              tb[k]+=p.q>=0?-q*(b-a)*p.outlet[k]:q*ib[k];
            }
            // Scratch evolution must not publish into the accounting ledger.
            finish_unpublished(p,e);
          }
          accepted_segments=std::move(segments);transfer_a=ta;transfer_b=tb;
        };
        try {
          trial(1);const auto coarse=p.cells;const Vec ca=transfer_a,cb=transfer_b;
          trial(2);error=0;
          for(size_t i=0;i<p.cells.size();++i)for(size_t k=0;k<ns;++k) {
            double av=physical_value(p.cells[i][k],t+h),bv=physical_value(coarse[i][k],t+h);
            error=std::max(error,std::abs(av-bv)/(requested.Absolute(k)+requested.relative_tolerance*std::max(std::abs(av),std::abs(bv))));
          }
          // Outgoing histories are part of the accepted local error budget.
          double volume=std::abs(p.q)*h;
          if(volume>0)for(size_t k=0;k<ns;++k) {
            double av=(p.q>=0?transfer_b[k]:transfer_a[k])/volume,bv=(p.q>=0?cb[k]:ca[k])/volume;
            error=std::max(error,std::abs(av-bv)/(requested.Absolute(k)+requested.relative_tolerance*std::max(std::abs(av),std::abs(bv))));
          }
        } catch(const std::exception &ex){reason=ex.what();}
        c.nodes[p.a].integral=na;c.nodes[p.b].integral=nb;
        if(std::isfinite(error) && error<=1 && reason.empty()) {
          for(auto &segment:accepted_segments) {
            auto &list=history[e];
            if(!list.empty() && list.back().end==segment.start && (list.back().outlet.array()==segment.outlet.array()).all())list.back().end=segment.end;
            else list.push_back(std::move(segment));
          }
          flux_ledger.Stage(e,transfer_a,transfer_b);t+=h;covered[e]=t;
          ++temporal_accepted;temporal_max_error=std::max(temporal_max_error,error);
          proposal=h*(error>0?std::clamp(.85/std::sqrt(error),.5,2.):2.);
        } else {
          p=original;++temporal_rejected;
          proposal=h*(std::isfinite(error)&&error>0?std::clamp(.8/std::sqrt(error),.1,.5):.5);
          require(proposal>1e-10 && t+proposal>t,"Pipe-local step failed: "+p.id+": "+reason);
        }
      }
    };
    for(auto n:order)for(auto e:outgoing[n])process(e);
    for(size_t e=0;e<c.pipes.size();++e)if(c.pipes[e].q==0)process(e);
    for(size_t n=0;n<c.nodes.size();++n)c.nodes[n].integral=nodes_start[n].integral+integral(n,start,stop);
    for(size_t n=0;n<c.nodes.size();++n)
      if(incoming[n].empty() && outgoing[n].empty() && c.nodes[n].kind=="junction" && c.reactive && !affine_transport)
        c.nodes[n].c=c.tankmodel->React(c.nodes[n].c,start,stop-start,0,1,1,0,c.numerics);
    time=stop;
    for(auto &p:c.pipes)p.outlet=p.q>=0?p.cells.back():p.cells.front();
    const auto &mixed=mixing(time,{});
    for(size_t n=0;n<c.nodes.size();++n)c.nodes[n].c=mixed[n];
    groups.clear();node_group.clear();flux_ledger.Commit(stop);++pipe_local_windows;
    return true;
  }
  // Finalize strongly connected dependency components upstream first. A pipe
  // is a vertex as well as a node: ordinary advective pipes are singleton
  // components; only actual feedback requires a shared error transaction.
  void advance_components(double stop) {
    ProfileTimer profile_components(c.profile?&c.profile->components_s:nullptr);
    const double start=time;
    const size_t nn=c.nodes.size(), np=c.pipes.size(), nv=nn+np;
    std::vector<int> signature;signature.reserve(np+c.links.size());
    for(size_t e=0;e<np;++e) {
      double q=c.pipes[e].q;
      bool diff=std::any_of(conductance[e].begin(),conductance[e].end(),[](double g){return g>0;});
      signature.push_back((q>0?1:q<0?-1:0)+(diff?4:0));
    }
    for(const auto &l:c.links)signature.push_back(l.q>0?1:l.q<0?-1:0);
    if(!c.reuse_components || !scheduler_workspace || scheduler_workspace->signature!=signature) {
      scheduler_workspace=std::make_unique<SchedulerWorkspace>();
      auto &cache=*scheduler_workspace;cache.signature=std::move(signature);
      std::vector<std::vector<size_t>> graph(nv), reverse(nv), incident_p(nn), incident_l(nn), boundary_ids(nn);
      auto edge=[&](size_t u,size_t v){graph[u].push_back(v);reverse[v].push_back(u);};
      for(size_t e=0;e<np;++e) {
        const auto &p=c.pipes[e]; incident_p[p.a].push_back(e);incident_p[p.b].push_back(e);
        if(p.q!=0) {size_t u=p.q>0?p.a:p.b,v=p.q>0?p.b:p.a;
          edge(u,nn+e);if(c.nodes[v].kind!="reservoir")edge(nn+e,v);}
        if(std::any_of(conductance[e].begin(),conductance[e].end(),[](double g){return g>0;}))
          for(auto n:{p.a,p.b}) {edge(n,nn+e);if(c.nodes[n].kind!="reservoir")edge(nn+e,n);}
      }
      for(size_t e=0;e<c.links.size();++e) {
        const auto &l=c.links[e];incident_l[l.a].push_back(e);incident_l[l.b].push_back(e);
        if(l.q!=0) {size_t u=l.q>0?l.a:l.b,v=l.q>0?l.b:l.a;if(c.nodes[v].kind!="reservoir")edge(u,v);}
      }
      for(size_t b=0;b<c.boundaries.size();++b)boundary_ids[c.boundaries[b].node].push_back(b);
      // Iterative Kosaraju avoids stack overflow on large distribution networks.
      std::vector<bool> seen(nv,false);std::vector<size_t> finish_order;
      for(size_t root=0;root<nv;++root)if(!seen[root]) {
        std::vector<std::pair<size_t,size_t>> stack{{root,0}};seen[root]=true;
        while(!stack.empty()) {
          auto &top=stack.back();
          if(top.second<graph[top.first].size()) {
            auto v=graph[top.first][top.second++];if(!seen[v]){seen[v]=true;stack.emplace_back(v,0);}
          } else {finish_order.push_back(top.first);stack.pop_back();}
        }
      }
      std::vector<size_t> component(nv,nv);std::vector<std::vector<size_t>> members;
      for(auto it=finish_order.rbegin();it!=finish_order.rend();++it)if(component[*it]==nv) {
        size_t id=members.size();members.emplace_back();std::vector<size_t> stack{*it};component[*it]=id;
        while(!stack.empty()) {auto u=stack.back();stack.pop_back();members.back().push_back(u);
          for(auto v:reverse[u])if(component[v]==nv){component[v]=id;stack.push_back(v);}}
      }
      cache.component=std::move(component);cache.members=std::move(members);
      cache.incident_p=std::move(incident_p);cache.incident_l=std::move(incident_l);cache.boundary_ids=std::move(boundary_ids);
      cache.nodes_history.resize(nn);cache.pipes_history.resize(np);
      cache.node_final.resize(nn);cache.pipe_final.resize(np);cache.slots.resize(cache.members.size());
      ++component_cache_builds;
    } else ++component_cache_hits;
    auto &cache=*scheduler_workspace;
    auto &component=cache.component;auto &members=cache.members;
    auto &incident_p=cache.incident_p;auto &incident_l=cache.incident_l;auto &boundary_ids=cache.boundary_ids;
    auto &nodes_history=cache.nodes_history;auto &pipes_history=cache.pipes_history;
    auto &node_final=cache.node_final;auto &pipe_final=cache.pipe_final;
    for(auto &h:nodes_history)h.clear();for(auto &h:pipes_history)h.clear();
    flux_ledger.Begin(start);
    for(size_t id=0;id<members.size();++id) {
      auto &slot=cache.slots[id];const bool fresh=!slot;
      if(fresh)slot=std::make_unique<ComponentWorkspace>();
      auto &sub=slot->config;auto &real_nodes=slot->real_nodes;auto &real_pipes=slot->real_pipes;
      auto &input_histories=slot->input_histories;
      if(fresh) {
        sub.profile=c.profile;
        sub.reuse_components=c.reuse_components;
        sub.direct_prescribed_mixing=c.direct_prescribed_mixing;
        sub.affine_transport_allowed=affine_transport;
        sub.horizon=c.horizon;sub.species=c.species;sub.storage=c.storage;
        sub.model=c.model;sub.tankmodel=c.tankmodel;sub.numerics=c.numerics;
        sub.reactive=c.reactive;sub.advection=c.advection;sub.dispersion=c.dispersion;
        sub.maxstep=c.maxstep;sub.cfl=c.cfl;sub.ncells=c.ncells;
        sub.temporal_error_control=true;sub.pipe_time_control=false;sub.local_coupling=false;
        std::map<size_t,size_t> local;
        for(auto v:members[id])if(v<nn){local[v]=sub.nodes.size();real_nodes.push_back(v);sub.nodes.push_back(c.nodes[v]);}
        const size_t nr=real_nodes.size();
        auto ghost=[&](GhostKind kind,size_t source) {
          const History *history=kind==GhostKind::NodeHistory?&nodes_history[source]:
            kind==GhostKind::PipeHistory?&pipes_history[source]:nullptr;
          const Vec &last=kind==GhostKind::NodeHistory?node_final[source]:
            kind==GhostKind::PipeHistory?pipe_final[source]:c.nodes[source].c;
          Node n;n.id="interface_"+std::to_string(sub.nodes.size());n.kind="reservoir";
          n.c=last.size()?last:Vec::Zero(ns);n.integral=Vec::Zero(ns);
          size_t k=sub.nodes.size();sub.nodes.push_back(std::move(n));slot->ghosts.push_back({kind,source,k});
          if(history) {
            require(!history->empty(),"Missing upstream accepted history");input_histories.push_back(history);
            sub.prescribed_history[k]=[this,kind,source](double a,double b) {
              const auto &w=*scheduler_workspace;
              return kind==GhostKind::NodeHistory?history_value(w.nodes_history[source],a,b,w.node_final[source]):
                history_value(w.pipes_history[source],a,b,w.pipe_final[source]);
            };
          } else if(kind==GhostKind::Reservoir) {
            sub.prescribed_history[k]=[this,source](double a,double b) {
              Vec value=reservoir_initial[source];
              for(auto bi:scheduler_workspace->boundary_ids[source])value[c.boundaries[bi].species]=c.boundaries[bi].at(a);
              for(size_t s=0;s<ns;++s)value[s]=state_value(value[s],a,b);
              return value;
            };
          }
          return k;
        };
        auto nodeghost=[&](size_t n) {
          return ghost(c.nodes[n].kind=="reservoir"?GhostKind::Reservoir:GhostKind::NodeHistory,n);
        };
        auto add_link=[&](Link link,bool pipe,size_t source,size_t node=0) {
          sub.links.push_back(std::move(link));slot->links.push_back({pipe,source,node});
        };
        auto endpoint=[&](size_t n,bool needed) {
          auto it=local.find(n);if(it!=local.end())return it->second;
          if(needed)require(component[n]<id,"Noncausal component endpoint");
          return needed?nodeghost(n):ghost(GhostKind::ConstantNode,n);
        };
        for(auto v:members[id])if(v>=nn) {
          auto e=v-nn;real_pipes.push_back(e);auto p=c.pipes[e];
          bool diff=std::any_of(conductance[e].begin(),conductance[e].end(),[](double g){return g>0;});
          p.a=endpoint(p.a,diff || p.q>0);p.b=endpoint(p.b,diff || p.q<0);
          sub.pipes.push_back(std::move(p));
        }
        std::set<size_t> used_links;
        for(size_t k=0;k<nr;++k) {
          size_t n=real_nodes[k];
          for(auto b:boundary_ids[n]){auto bc=c.boundaries[b];bc.node=k;sub.boundaries.push_back(bc);}
          for(auto e:incident_p[n])if(component[nn+e]!=id) {
            const auto &p=c.pipes[e];double q=n==p.a?-p.q:p.q; // into node
            if(q==0 || (q>0 && c.nodes[n].kind=="reservoir"))continue;
            bool incoming=q>0;
            if(incoming)require(component[nn+e]<id,"Noncausal pipe interface");
            size_t g=ghost(incoming?GhostKind::PipeHistory:GhostKind::ConstantNode,incoming?e:n);
            add_link({"pipe_interface_"+std::to_string(e)+"_"+std::to_string(n),g,k,q,q},true,e,n);
          }
          for(auto e:incident_l[n])if(used_links.insert(e).second) {
            const auto &l=c.links[e];if(l.q==0)continue;
            size_t u=l.q>0?l.a:l.b,v=l.q>0?l.b:l.a;
            if(component[u]==id && component[v]==id)add_link({l.id,local.at(u),local.at(v),std::abs(l.q),std::abs(l.hydraulic_q)},false,e);
            else if(component[v]==id && c.nodes[v].kind!="reservoir") {
              require(component[u]<id,"Noncausal link interface");
              size_t g=nodeghost(u);
              add_link({l.id,g,local.at(v),std::abs(l.q),std::abs(l.hydraulic_q)},false,e);
            } else if(component[u]==id) {
              size_t g=ghost(GhostKind::ConstantNode,v);
              add_link({l.id,local.at(u),g,std::abs(l.q),std::abs(l.hydraulic_q)},false,e);
            }
          }
        }
      } else {
        // Refresh evolving data even when connectivity is unchanged. In
        // particular a flow-magnitude or cell-size change invalidates weights.
        for(size_t k=0;k<real_nodes.size();++k)sub.nodes[k]=c.nodes[real_nodes[k]];
        for(size_t k=0;k<real_pipes.size();++k)copy_pipe_state(sub.pipes[k],c.pipes[real_pipes[k]]);
        for(const auto &g:slot->ghosts) {
          auto &n=sub.nodes[g.local];
          n.c=g.kind==GhostKind::NodeHistory?node_final[g.source]:
            g.kind==GhostKind::PipeHistory?pipe_final[g.source]:c.nodes[g.source].c;
          n.integral.setZero();n.stamp=0;n.volume=0;n.demand=0;
        }
        for(size_t k=0;k<slot->links.size();++k) {
          const auto &b=slot->links[k];auto &l=sub.links[k];
          if(b.pipe) {const auto &p=c.pipes[b.source];l.q=b.node==p.a?-p.q:p.q;l.hydraulic_q=l.q;}
          else {l.q=std::abs(c.links[b.source].q);l.hydraulic_q=std::abs(c.links[b.source].hydraulic_q);}
        }
      }
      const size_t nr=real_nodes.size();
      sub.numerics=c.numerics;sub.maxstep=c.maxstep;sub.history_knots.clear();
      for(auto h:input_histories)for(const auto &seg:*h)if(seg.end>start && seg.end<stop)sub.history_knots.push_back(seg.end);
      std::sort(sub.history_knots.begin(),sub.history_knots.end());
      sub.history_knots.erase(std::unique(sub.history_knots.begin(),sub.history_knots.end()),sub.history_knots.end());
      if(!slot->engine){slot->engine=std::make_unique<Engine>(sub);++component_engines_created;}
      auto &engine=*slot->engine;engine.time=start;engine.capture_history=true;
      engine.flux_ledger.Reset();engine.flux_trial=false;engine.suppress_flux=false;
      engine.temporal_step=0;engine.temporal_max_error=0;
      engine.events=engine.reaction_calls=engine.tanksteps=engine.temporal_accepted=engine.temporal_rejected=0;
      engine.pipe_history.resize(sub.pipes.size());engine.node_history.resize(sub.nodes.size());
      for(auto &h:engine.pipe_history)h.clear();for(auto &h:engine.node_history)h.clear();
      // Node kinds, endpoint maps, species and boundary identities are fixed for
      // a cached component. A structural change creates a new Engine. Values
      // below cover the remaining matrix coefficients; history concentrations
      // and tank volumes affect only the RHS. Keep the LU and its residual-check
      // matrix together, invalidating both on the next solve when weights change.
      std::vector<double> weights;
      for(const auto &n:sub.nodes)weights.push_back(n.demand);
      for(const auto &p:sub.pipes)weights.push_back(p.q);
      for(const auto &l:sub.links)weights.push_back(l.q);
      for(auto e:real_pipes)for(auto g:conductance[e])weights.push_back(g);
      if(weights!=engine.mixing_weight_signature) {
        for(auto &solver:engine.mixing_solvers)solver.reset();
        engine.mixing_weight_signature=std::move(weights);
      }
      std::fill(engine.netflow.begin(),engine.netflow.end(),0);
      for(size_t k=0;k<sub.nodes.size();++k)engine.reservoir_initial[k]=sub.nodes[k].c;
      engine.affine_transport=affine_transport;
      if(c.profile)for(size_t k=0;k<real_pipes.size();++k) {
        engine.profile_pipe_indices[k]=profile_pipe_indices[real_pipes[k]];
        auto &cost=c.profile->pipes[engine.profile_pipe_indices[k]];
        cost.max_component_pipes=std::max(cost.max_component_pipes,real_pipes.size());
      }
      for(size_t k=0;k<nr;++k){engine.reservoir_initial[k]=reservoir_initial[real_nodes[k]];engine.netflow[k]=netflow[real_nodes[k]];}
      for(size_t e=0;e<real_pipes.size();++e)engine.conductance[e]=conductance[real_pipes[e]];
      // Tank stages sample point values: never straddle an upstream history
      // discontinuity. Pipe-only components integrate interface histories exactly.
      double child_elapsed=0;
      {
      ProfileTimer profile_child(c.profile?&child_elapsed:nullptr);
      if(!engine.tankids.empty()) {
        for(auto t:sub.history_knots)if(t>engine.time+1e-10)engine.advance_controlled(t);
        engine.advance_controlled(stop);
      } else if(real_pipes.empty()) {
        // Pure algebraic components have no integration error to estimate.
        // Their piecewise histories are solved exactly at upstream breakpoints.
        ProfileTimer profile_algebraic(c.profile?&c.profile->algebraic_s:nullptr);
        engine.advance(stop);
      } else engine.advance_controlled(stop);
      }
      if(c.profile) {
        c.profile->child_s+=child_elapsed;
        if(real_pipes.size()==1)c.profile->pipes[profile_pipe_indices[real_pipes[0]]].singleton_component_s+=child_elapsed;
        else if(real_pipes.size()>1) {
          std::vector<size_t> key;for(auto e:real_pipes)key.push_back(profile_pipe_indices[e]);std::sort(key.begin(),key.end());
          auto &cost=c.profile->coupled[key];cost.solve_s+=child_elapsed;++cost.calls;
        }
      }
      for(size_t k=0;k<nr;++k) {size_t n=real_nodes[k];c.nodes[n]=sub.nodes[k];node_final[n]=sub.nodes[k].c;nodes_history[n].swap(engine.node_history[k]);}
      for(size_t k=0;k<real_pipes.size();++k) {
        size_t e=real_pipes[k];auto a=c.pipes[e].a,b=c.pipes[e].b;
        copy_pipe_state(c.pipes[e],sub.pipes[k]);c.pipes[e].a=a;c.pipes[e].b=b;
        pipes_history[e].swap(engine.pipe_history[k]);pipe_final[e]=c.pipes[e].outlet;
        const auto &transfer=engine.flux_ledger.Accepted(k);flux_ledger.Stage(e,transfer.a,transfer.b);
      }
      events+=engine.events;reaction_calls+=engine.reaction_calls;tanksteps+=engine.tanksteps;
      temporal_accepted+=engine.temporal_accepted;temporal_rejected+=engine.temporal_rejected;
      temporal_max_error=std::max(temporal_max_error,engine.temporal_max_error);
      largest_component_pipes=std::max(largest_component_pipes,real_pipes.size());++component_count;
      if(!c.reuse_components)slot.reset();
    }
    time=stop;groups.clear();node_group.clear();flux_ledger.Commit(stop);
    ++component_windows;++pipe_local_windows;fallback_reason.clear();
  }

  // Transactional network-wide step doubling. Local CFL clocks remain active
  // inside each trial; all dependent node flux histories roll back together.
  void advance_controlled(double stop) {
    if (!c.temporal_error_control) { advance(stop); return; }
    if(c.pipe_time_control) {
      if(advance_pipe_local(stop)) return;
      advance_components(stop); return;
    }
    ProfileTimer profile_controlled(c.profile?&c.profile->controlled_s:nullptr);
    const double limit = c.maxstep;
    const auto requested = c.numerics;
    struct RestoreOptions {
      Config &c; double step; QualityReactionNumerics n;
      ~RestoreOptions() { c.maxstep = step; c.numerics = n; }
    } options{c, limit, requested};
    // Keep inner reaction/tank error below the outer coupled-error budget.
    c.numerics.relative_tolerance *= .1;
    c.numerics.absolute_tolerance *= .1;
    for(auto &value:c.numerics.species_absolute_tolerances) value*=.1;
    TrialWorkspace temporary_trial;
    auto &work=c.reuse_components?trial_workspace:temporary_trial;
    size_t trials = 0;
    while (time < stop - 1e-10) {
      if(!c.reuse_components)work=TrialWorkspace{};
      if(++trials>100000)require(false,"Coupled temporal trial limit reached at t="+std::to_string(time)+", next step="+std::to_string(temporal_step));
      double h = std::min({limit, stop-time,
                          temporal_step > 0 ? temporal_step : limit});
      const double start = time;
      work.nodes=c.nodes;work.pipes=c.pipes;
      const auto &nodes=work.nodes;const auto &pipes=work.pipes;
      auto &ph_sizes=work.ph_sizes;auto &nh_sizes=work.nh_sizes;
      auto &ph_ends=work.ph_ends;auto &nh_ends=work.nh_ends;
      ph_sizes.clear();nh_sizes.clear();ph_ends.clear();nh_ends.clear();
      if(capture_history) {
        for(const auto &h:pipe_history){ph_sizes.push_back(h.size());ph_ends.push_back(h.empty()?0:h.back().end);}
        for(const auto &h:node_history){nh_sizes.push_back(h.size());nh_ends.push_back(h.empty()?0:h.back().end);}
      }
      auto restore = [&]() {
        if(flux_ledger.Active()) flux_ledger.Reject();
        flux_ledger.Begin(start);flux_trial=true;
        c.nodes = nodes; c.pipes = pipes; time = start;
        if(capture_history) {
          for(size_t i=0;i<pipe_history.size();++i){pipe_history[i].resize(ph_sizes[i]);if(ph_sizes[i])pipe_history[i].back().end=ph_ends[i];}
          for(size_t i=0;i<node_history.size();++i){node_history[i].resize(nh_sizes[i]);if(nh_sizes[i])node_history[i].back().end=nh_ends[i];}
        }
        groups.clear(); node_group.clear();
        for (auto &solver : mixing_solvers) solver.reset();
      };
      double error = std::numeric_limits<double>::infinity();
      std::string reason;
      try {
        // Recreate caches on both paths for an identical starting state.
        restore(); c.maxstep = h;
        {ProfileTimer timer(c.profile?&c.profile->coarse_s:nullptr);
         TransportProfile::PhaseGuard phase(c.profile.get(),TransportProfile::Coarse);advance(start+h);}
        work.coarse_nodes=c.nodes;work.coarse_pipes=c.pipes;
        const auto &coarse_nodes=work.coarse_nodes;const auto &coarse_pipes=work.coarse_pipes;
        restore(); c.maxstep = h/2;
        {ProfileTimer timer(c.profile?&c.profile->fine_s:nullptr);
         TransportProfile::PhaseGuard phase(c.profile.get(),TransportProfile::Fine);
         advance(start+h/2); advance(start+h);}
        error = 0;
        auto compare = [&](const Vec &a, const Vec &b) {
          for (Eigen::Index k=0; k<a.size(); ++k) {
            double av=a[k], bv=b[k];
            if (affine_transport) { av=physical_value(av,time); bv=physical_value(bv,time); }
            const double e=std::abs(av-bv)/(requested.Absolute(k)+
                requested.relative_tolerance*std::max(std::abs(av),std::abs(bv)));
            require(std::isfinite(e), "Nonfinite coupled temporal error");
            error=std::max(error,e);
          }
        };
        auto &exchanging=work.exchanging;exchanging.assign(c.nodes.size(),false);
        for(size_t p=0;p<c.pipes.size();++p) {
          bool active=std::abs(c.pipes[p].q)>0;
          for(double g:conductance[p]) active |= g>0;
          if(active) exchanging[c.pipes[p].a]=exchanging[c.pipes[p].b]=true;
        }
        for(const auto &l:c.links)
          if(std::abs(l.q)>0) exchanging[l.a]=exchanging[l.b]=true;
        for(size_t n=0;n<c.nodes.size();++n) {
          compare(c.nodes[n].c, coarse_nodes[n].c);
          // Average integrated boundary concentrations also control exchange
          // histories, even when endpoint concentrations happen to agree.
          if(exchanging[n]) compare(((c.nodes[n].integral-nodes[n].integral)/h).eval(),
                  ((coarse_nodes[n].integral-nodes[n].integral)/h).eval());
        }
        for(size_t p=0;p<c.pipes.size();++p)
          for(size_t k=0;k<c.pipes[p].cells.size();++k)
            compare(c.pipes[p].cells[k],coarse_pipes[p].cells[k]);
      } catch(const std::exception &e) { reason=e.what(); }
      if(error <= 1 && reason.empty()) {
        flux_ledger.Commit(time);flux_trial=false;
        ++temporal_accepted;
        temporal_max_error=std::max(temporal_max_error,error);
        // Overall explicit transport is first order, not second-order Strang.
        temporal_step=h*(error>0 ? std::clamp(.85/std::sqrt(error),.5,2.) : 2.);
      } else {
        restore();flux_ledger.Reject();flux_trial=false; ++temporal_rejected;
        temporal_step=h*(std::isfinite(error) && error>0 ?
                         std::clamp(.8/std::sqrt(error),.1,.5) : .5);
        require(temporal_step>1e-10 && start+temporal_step>start,
                "Coupled temporal step failed at t="+std::to_string(start)+": "+reason);
      }
    }
  }
  static size_t finer_grid(size_t n) {
    size_t count=1;while(count<=n)count*=2;return count;
  }
  static size_t coarser_grid(size_t n) {return n<=1?0:finer_grid(n-1)/2;}
  // Uniform regridding by cell-volume overlap also conserves mass for odd
  // starting grids. Accepted adaptive targets lie on the power-of-two ladder.
  static std::vector<Vec> regrid(const std::vector<Vec>& cells, size_t count) {
    std::vector<Vec> result(count, Vec::Zero(cells.front().size()));
    for(size_t j=0;j<count;++j) {
      size_t first=j*cells.size()/count;
      size_t last=std::min(cells.size()-1,((j+1)*cells.size()-1)/count);
      for(size_t i=first;i<=last;++i) {
        double overlap=std::max(0.,std::min(double(j+1)/count,double(i+1)/cells.size())-
                                      std::max(double(j)/count,double(i)/cells.size()));
        result[j]+=overlap*count*cells[i];
      }
    }
    return result;
  }
  void adapt_space() {
    if(!c.spatial_adaptation || time>=c.horizon) return;
    ProfileTimer profile_spatial(c.profile?&c.profile->spatial_s:nullptr);
    TransportProfile::PhaseGuard spatial_phase(c.profile.get(),TransportProfile::Spatial);
    bool changed=false;
    for(size_t e=0;e<c.pipes.size();++e) {
      auto *cost=c.profile?&c.profile->pipes[profile_pipe_indices[e]]:nullptr;
      ProfileTimer profile_pipe_spatial(cost?&cost->spatial_s:nullptr);
      if(cost)++cost->spatial_calls;
      auto &p=c.pipes[e]; const size_t n=p.cells.size();
      const size_t finer=finer_grid(n),coarser=coarser_grid(n);
      // Probe on identical physical time intervals, with frozen endpoint
      // concentrations. This is a local defect indicator, not a global bound.
      double h=std::min(c.maxstep,c.spatial_interval);
      for(size_t k=0;k<ns;++k) {
        double dx=p.length/finer, loss=(c.species[k].advected?std::abs(p.q):0)+3*p.area*c.species[k].diffusion/dx;
        if(loss>0) h=std::min(h,c.cfl*p.volume/finer/loss);
      }
      if(!(h>0 && time+h>time)) continue;
      const Vec ia=c.nodes[p.a].integral, ib=c.nodes[p.b].integral;
      const auto original=p; const auto oldconductance=conductance[e];
      auto probe=[&](size_t count) {
        p=original; p.cells=regrid(original.cells,count);p.scalar_scratch.resize(count);
        for(size_t k=0;k<ns;++k) conductance[e][k]=oldconductance[k]*double(count)/n;
        c.nodes[p.a].integral=ia;c.nodes[p.b].integral=ib;
        prepare(p,time,time+h);
        c.nodes[p.a].integral=ia+h*c.nodes[p.a].c;
        c.nodes[p.b].integral=ib+h*c.nodes[p.b].c;
        finish(p,e);++spatial_probes;return p.cells;
      };
      std::vector<Vec> coarse,fine,merged;
      try { coarse=probe(n); fine=probe(finer); if(coarser>=size_t(c.spatial_min)) merged=probe(coarser); }
      catch(...) {p=original;conductance[e]=oldconductance;c.nodes[p.a].integral=ia;c.nodes[p.b].integral=ib;throw;}
      p=original;conductance[e]=oldconductance;c.nodes[p.a].integral=ia;c.nodes[p.b].integral=ib;
      auto error=[&](const std::vector<Vec>&a,const std::vector<Vec>&b) {
        auto projected=regrid(b,a.size()); double err=0;
        for(size_t i=0;i<a.size();++i) for(size_t k=0;k<ns;++k) {
          double av=physical_value(a[i][k],time+h),bv=physical_value(projected[i][k],time+h);
          err=std::max(err,std::abs(av-bv)/((c.spatial_atols.empty()?c.spatial_atol:c.spatial_atols[k])+c.spatial_rtol*std::max(std::abs(av),std::abs(bv))));
        }
        return err;
      };
      double defect=error(fine,coarse);size_t target=n;
      if(defect>1) {
        p.spatial_quiet=0;
        if(finer<=size_t(c.spatial_max)) {target=finer;++spatial_refinements;}
        else ++spatial_limited;
      } else if(!merged.empty() && error(coarse,merged)<.1 && error(original.cells,regrid(original.cells,coarser))<.1) {
        if(++p.spatial_quiet>=2) {target=coarser;++spatial_coarsenings;p.spatial_quiet=0;}
      } else p.spatial_quiet=0;
      if(target==n) continue;
      Vec before=Vec::Zero(ns);for(const auto &v:p.cells) before+=v/double(n);
      p.cells=regrid(p.cells,target);p.scalar_scratch.resize(target);
      Vec after=Vec::Zero(ns);for(const auto &v:p.cells) after+=v/double(target);
      double defect_mass=(before-after).cwiseAbs().maxCoeff()*p.volume;
      remap_mass_error=std::max(remap_mass_error,defect_mass);
      require((before-after).norm()<=1e-12*(1+before.norm()),"Spatial remap conservation failure");
      p.outlet=p.q>=0?p.cells.back():p.cells.front();
      for(size_t k=0;k<ns;++k) conductance[e][k]=oldconductance[k]*double(target)/n;
      changed=true;
    }
    if(changed) {groups.clear();node_group.clear();for(auto &solver:mixing_solvers)solver.reset();}
  }
  json frame() const {
    json f = {
        {"time_s", time}, {"nodes", json::object()}, {"links", json::object()}};
    for (const auto &n : c.nodes) {
      auto &v = f["nodes"][n.id];
      v = json::object();
      for (size_t s = 0; s < ns; ++s)
        if (c.storage[s] == "water_volume")
          v[c.species[s].name] = physical_value(n.c[s], time);
      if (n.kind == "tank")
        v["volume_m3"] = n.volume;
    }
    for (const auto &p : c.pipes) {
      Vec mean = Vec::Zero(ns);
      json cells = json::array();
      for (const auto &cell : p.cells) {
        mean += cell;
        std::vector<double> values(cell.data(), cell.data() + ns);
        if (affine_transport)
          values[0] = physical_value(values[0], time);
        cells.push_back(values);
      }
      mean /= p.cells.size();
      json values = json::object();
      for (size_t s = 0; s < ns; ++s)
        values[c.species[s].name] = physical_value(mean[s], time);
      f["links"][p.id] = {{"mean", values},
                          {"cells", cells},
                          {"cell_length_m", p.length/p.cells.size()},
                          {"flow_m3s", p.hydraulic_q},
                          {"transport_flow_m3s", p.q},
                          {"local_steps", p.steps}};
    }
    for (const auto &l : c.links) {
      auto n = l.q >= 0 ? l.a : l.b;
      json v = json::object();
      for (size_t s = 0; s < ns; ++s)
        if (c.storage[s] == "water_volume")
          v[c.species[s].name] = physical_value(c.nodes[n].c[s], time);
      f["links"][l.id] = {{"mean", v},
                          {"flow_m3s", l.hydraulic_q},
                          {"transport_flow_m3s", l.q}};
    }
    return f;
  }
};
#include "quality_chain_contraction.inc"
#include "quality_equilibrium.inc"
} // namespace
json validate(const std::string &filename) {
  try {
    const auto c = compile(filename);
    json species = json::array();
    for (size_t s = 0; s < c.species.size(); ++s)
      species.push_back({{"name", c.species[s].name},
                         {"unit", c.species[s].unit},
                         {"storage", c.storage[s]},
                         {"absolute_tolerance",c.numerics.Absolute(s)},
                         {"spatial_absolute_tolerance",c.spatial_atols.empty()?c.spatial_atol:c.spatial_atols[s]}});
    return {{"valid", true},
            {"schema_version", 4},
            {"simulation_performed", false},
            {"species_count", c.species.size()},
            {"quality_mode",c.equilibrium?"equilibrium":"transient"},
            {"temporal_error_control",!c.equilibrium && c.temporal_error_control},
            {"spatial_adaptation",c.spatial_adaptation},
            {"spatial_grid",{{"initial_cells",c.ncells},{"minimum_cells",c.spatial_adaptation?c.spatial_min:c.ncells},{"maximum_cells",c.spatial_adaptation?c.spatial_max:c.ncells},{"adaptive_targets",c.spatial_adaptation?"powers_of_two":"none_fixed_grid"}}},
            {"species", species},
            {"reaction_equation_count", c.species.size()},
            {"nodes", c.nodes.size()},
            {"finite_volume_pipes", c.pipes.size()},
            {"algebraic_links", c.links.size()},
            {"input_findings", c.audit.at("findings")},
            {"warnings",
             {"Expression dimensions are checked; concentration scales must be "
              "consistent across the model.",
              "Static validation cannot guarantee future positivity, hydraulic "
              "convergence or reaction existence."}},
            {"errors", json::array()}};
  } catch (const std::exception &e) {
    return {{"valid", false},
            {"simulation_performed", false},
            {"errors", json::array({{{"code", "QUALITY.CONTROL"},
                                     {"message", e.what()}}})}};
  }
}
int run(const std::string &filename) {
  auto profile_started=ProfileClock::now();
  Config c = compile(filename);
  if(c.equilibrium) return run_equilibrium(c,filename);
  const double compile_seconds=std::chrono::duration<double>(ProfileClock::now()-profile_started).count();
  json schedule_profile=json::object();
  if(const char *flag=std::getenv("STACI_REFERENCE_COMPONENTS");flag && std::string(flag)=="1")c.reuse_components=false;
  // Diagnostic A/B switch; deliberately not part of user accuracy controls.
  if(const char *flag=std::getenv("STACI_REFERENCE_MIXING");flag && std::string(flag)=="1")
    c.direct_prescribed_mixing=false;
  if(const char *flag=std::getenv("STACI_PROFILE_TRANSPORT");flag && std::string(flag)=="1") {
    c.profile=std::make_shared<TransportProfile>();c.profile->pipes.resize(c.pipes.size());
  }
  fs::create_directories(c.output);
  for (auto name : {"run.json", "result-quality.jsonl", "transport-profile.json"}) {
    auto path = c.output / name;
    require(!fs::exists(path) || (!fs::equivalent(path, filename) &&
                                  !fs::equivalent(path, c.inp)),
            "Output would overwrite input");
  }
  json record = {
      {"schema_version", 4},
      {"status", "started"},
      {"control", c.raw},
      {"hydraulic_mode", c.eps ? "eps" : "frozen_initial_state"},
      {"transport_method",
       "pipe-local finite volume with integrated node flux histories"}};
  auto save = [&]() {
    ProfileTimer profile_output(c.profile?&c.profile->output_s:nullptr);
    std::ofstream f(c.output / "run.json");
    require(bool(f), "Cannot write run.json");
    f << record.dump(2) << '\n';
    f.close();
    require(bool(f), "Failed writing run.json");
  };
  save();
  try {
    auto candidates_start=ProfileClock::now();
    TransportChains contraction(c);
    const double candidates_seconds=std::chrono::duration<double>(ProfileClock::now()-candidates_start).count();
    std::unique_ptr<Engine> engine_owner;
    std::ofstream out(c.output / "result-quality.jsonl");
    require(bool(out), "Cannot create quality output");
    bool initialized = false;
    long long nextreport = c.report;
    double nextadapt = c.spatial_interval;
    {
    ProfileTimer profile_schedule(c.profile?&c.profile->schedule_s:nullptr);
    quality_hydraulic_schedule(
        c.inp.string(), c.eps, c.horizon, c.report,
        [&](const json &hydraulics, const json &state) {
          auto &engine=*engine_owner;
          ProfileTimer profile_callback(c.profile?&c.profile->callback_s:nullptr);
          if (initialized && engine.time >= c.horizon)
            return;
          contraction.update(state);
          engine.hydraulics(state);
          // Quality at an interval endpoint is exported with the flows that
          // transported it there, before the next hydraulic event is applied.
          auto quality_frame = [&]() {
            auto frame = contraction.frame(engine);
            frame["hydraulic_state_time_s"] = state.at("activation_time_s");
            frame["hydraulic_state_end_time_s"] = state.at("end_time_s");
            return frame;
          };
          if (!initialized) {
            json meta = {{"quality_schema_version", 2},
                         {"species", c.raw["model"]["species"]},
                         {"cell_order", "INP from-node to-node"},
                         {"hydraulics", hydraulics}};
            out << meta.dump() << '\n';
            for (auto &p : c.pipes)
              p.outlet = p.q >= 0 ? p.cells.back() : p.cells.front();
            for (const auto &b : c.boundaries)
              if (c.nodes[b.node].kind == "tank")
                c.nodes[b.node].c[b.species] = b.at(0);
            auto initial = engine.mixing(0, engine.tankc());
            for (size_t n = 0; n < c.nodes.size(); ++n)
              if (c.nodes[n].kind != "tank")
                c.nodes[n].c = initial[n];
            {ProfileTimer timer(c.profile?&c.profile->output_s:nullptr);out << quality_frame().dump() << '\n';}
            engine.adapt_space();
            initialized = true;
          }
          double end =
              std::min(double(c.horizon), state.at("end_time_s").get<double>());
          while (engine.time < end - 1e-10) {
            double stop = std::min(end, double(nextreport));
            for (const auto &b : c.boundaries)
              for (const auto &point : b.history)
                if (point.first > engine.time + 1e-10)
                  stop = std::min(stop, point.first);
            if(c.spatial_adaptation) stop=std::min(stop,nextadapt);
            {ProfileTimer timer(c.profile?&c.profile->transport_s:nullptr);engine.advance_controlled(stop);}
            if(c.spatial_adaptation && engine.time>=nextadapt-1e-10) {
              engine.adapt_space();nextadapt+=c.spatial_interval;
            }
            if (engine.time >= nextreport - 1e-10 ||
                engine.time >= c.horizon - 1e-10) {
              {ProfileTimer timer(c.profile?&c.profile->output_s:nullptr);out << quality_frame().dump() << '\n';}
              out.flush();
              record["last_report_time_s"] = engine.time;
              save();
              nextreport += c.report;
            }
          }
        },
        contraction.needs_inspection()?std::function<void(const json&)>([&](const json &state){contraction.inspect(state);}):std::function<void(const json&)>{},
        [&](){contraction.build();if(c.profile)c.profile->pipes.resize(c.pipes.size());engine_owner=std::make_unique<Engine>(c);},c.profile?&schedule_profile:nullptr);
    }
    auto &engine=*engine_owner;
    require(std::abs(engine.time - c.horizon) < 1e-8,
            "Hydraulic schedule did not cover requested horizon");
    out.close();
    require(bool(out), "Failed writing quality frames");
    record["status"] = "complete";
    require(!engine.flux_ledger.Active(),"Uncommitted material transfer at end of run");
    record["material_transfer_committed_time_s"]=engine.flux_ledger.CommittedTime();
    record["material_transfer"]=json::object();
    for(size_t p=0;p<c.pipes.size();++p) {
      const auto &entry=engine.flux_ledger.Accepted(p);
      record["material_transfer"][c.pipes[p].id]={{"into_pipe_at_from",std::vector<double>(entry.a.data(),entry.a.data()+entry.a.size())},{"into_pipe_at_to",std::vector<double>(entry.b.data(),entry.b.data()+entry.b.size())}};
    }
    record["resolved_accuracy"]=json::object();
    for(size_t k=0;k<c.species.size();++k)
      record["resolved_accuracy"][c.species[k].name]={{"absolute_tolerance",c.numerics.Absolute(k)},{"unit",c.species[k].unit},{"spatial_absolute_tolerance",c.spatial_atols.empty()?c.spatial_atol:c.spatial_atols[k]}};
    record["spatial_grid"]={{"initial_cells",c.ncells},{"minimum_cells",c.spatial_min},{"maximum_cells",c.spatial_max},{"adaptive_targets","powers_of_two"}};
    record["spatial_refinements"]=engine.spatial_refinements;
    record["spatial_coarsenings"]=engine.spatial_coarsenings;
    record["spatial_probes"]=engine.spatial_probes;
    record["spatial_limit_hits"]=engine.spatial_limited;
    record["spatial_max_remap_defect"]=engine.remap_mass_error;
    record["component_cache_builds"]=engine.component_cache_builds;
    record["component_cache_hits"]=engine.component_cache_hits;
    record["component_engines_created"]=engine.component_engines_created;
    record["component_windows"]=engine.component_windows;
    record["component_count"]=engine.component_count;
    record["largest_component_pipes"]=engine.largest_component_pipes;
    record["pipe_local_windows"]=engine.pipe_local_windows;
    record["network_fallback_windows"]=engine.network_fallback_windows;
    record["network_fallback_reason"]=engine.fallback_reason;
    record["temporal_error_control"] = c.temporal_error_control;
    record["temporal_accepted_steps"] = engine.temporal_accepted;
    record["temporal_rejected_steps"] = engine.temporal_rejected;
    record["temporal_max_accepted_scaled_error"] = engine.temporal_max_error;
    record["events"] = engine.events;
    record["affine_integrating_factor"] = engine.affine_transport;
    record["reaction_cell_calls"] = engine.reaction_calls;
    record["tank_substeps"] = engine.tanksteps;
    record["pipe_steps"] = json::object();
    for (const auto &p : c.pipes)
      record["pipe_steps"][p.id] = p.steps;
    contraction.restore_record(record,engine);
    save();
    if(c.profile) {
      const auto &v=*c.profile;
      json report={{"schema_version",1},{"clock","steady_clock wall seconds"},
        {"scope","general component controller; nested timers must not be added to parents"},
        {"total_before_profile_write_s",std::chrono::duration<double>(ProfileClock::now()-profile_started).count()},
        {"hydraulic_schedule_excluding_callbacks_s",v.schedule_s-v.callback_s},
        {"compile_and_validation_s",compile_seconds},{"contraction_candidate_screen_s",candidates_seconds},
        {"hydraulic_schedule_breakdown",schedule_profile},
        {"mixing_counts",{{"calls",v.mixing_calls},{"prescribed_calls",v.prescribed_mixing_calls},{"nodes",v.mixing_nodes},{"sparse_solves",v.sparse_solves},{"sparse_factorizations",v.sparse_factorizations},{"weighted_solves",v.weighted_mixing_solves}}},
        {"transport_s",v.transport_s},{"component_setup_s",v.components_s-v.child_s},
        {"coarse_error_estimate_s",v.coarse_s},{"fine_candidate_s",v.fine_s},
        {"temporal_transaction_compare_s",v.controlled_s-v.coarse_s-v.fine_s},
        {"algebraic_components_s",v.algebraic_s},{"node_integration_nested_s",v.nodes_s},{"dynamic_node_integration_nested_s",v.dynamic_nodes_s},{"mixing_nested_s",v.mixing_s},
        {"spatial_error_estimate_s",v.spatial_s},{"output_s",v.output_s},
        {"pipes",json::object()}};
      for(size_t e=0;e<c.pipes.size();++e) {
        const auto &p=c.pipes[e];const auto &x=v.pipes[e];
        report["pipes"][p.id]={{"length_m",p.length},{"diameter_m",p.diameter},
          {"kernel_s",x.kernel_s},{"spatial_s",x.spatial_s},{"singleton_component_s",x.singleton_component_s},
          {"prepare_calls",x.prepare_calls},{"coarse_calls",x.coarse_calls},{"fine_calls",x.fine_calls},
          {"spatial_checks",x.spatial_calls},{"accepted_steps",p.steps},
          {"min_dt_s",std::isfinite(x.min_dt)?json(x.min_dt):json(nullptr)},
          {"min_advective_residence_s",std::isfinite(x.min_tau)?json(x.min_tau):json(nullptr)},
          {"max_velocity_m_s",x.max_velocity},{"min_cells",x.min_cells},{"max_cells",x.max_cells},
          {"max_component_pipes",x.max_component_pipes}};
      }
      report["coupled_components"]=json::array();
      for(const auto &[indices,cost]:v.coupled) {
        std::vector<std::string> ids;for(auto e:indices)ids.push_back(c.pipes[e].id);
        report["coupled_components"].push_back({{"pipes",ids},{"solve_s",cost.solve_s},{"calls",cost.calls}});
      }
      std::ofstream profile_out(c.output/"transport-profile.json");profile_out<<report.dump(2)<<'\n';
      require(bool(profile_out),"Failed writing transport profile");
    }
    std::cout << "General quality complete: " << c.species.size()
              << " species, " << engine.time
              << " s. Output: " << c.output.string() << '\n';
    return 0;
  } catch (const std::exception &e) {
    record["status"] = "failed";
    record["message"] = e.what();
    save();
    throw diagnostics::Error("QUALITY.GENERAL", e.what(),
                             diagnostics::calculation_error);
  }
}
} // namespace quality_general
