#include "epanet_pattern.h"
#include "validation.h"
#include "epanet_input_time.h"
#include "epanet_reader.h"
#include "flushing.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <map>
#include <queue>

#include <set>
#include <sstream>
#include <stdexcept>

namespace staci_validation {
using json = nlohmann::json;
using Record = EpanetReader::Record;
static std::string upper(std::string s) {
  for (char &c : s)
    c = std::toupper((unsigned char)c);
  return s;
}
static bool number(const std::string &s, double &v) {
  char *end = nullptr;
  v = std::strtod(s.c_str(), &end);
  return end != s.c_str() && !*end && std::isfinite(v);
}
static json distribution(std::vector<double> v) {
  if (v.empty())
    return {{"count", 0},     {"mean", nullptr},   {"min", nullptr},
            {"p05", nullptr}, {"median", nullptr}, {"p95", nullptr},
            {"max", nullptr}, {"sum", nullptr}};
  std::sort(v.begin(), v.end());
  double sum = 0;
  for (double x : v)
    sum += x;
  auto p = [&](double f) {
    double x = f * (v.size() - 1);
    auto i = (size_t)x;
    return v[i] + (v[std::min(i + 1, v.size() - 1)] - v[i]) * (x - i);
  };
  return {{"count", v.size()}, {"mean", sum / v.size()},
          {"min", v.front()},  {"p05", p(.05)},
          {"median", p(.5)},   {"p95", p(.95)},
          {"max", v.back()},   {"sum", sum}};
}
struct Node {
  std::string type;
  size_t line;
  double demand = 0, positive = 0, inflow = 0;
};
struct Link {
  std::string type, a, b, status;
  size_t line;
  double length = 0, volume = 0, diameter = 0;
};
json inspect(const std::string &filename, const json &settings,
             const std::string &target) {
  json config = {{"diameter_m", {0.01, 3.0}}, {"length_m", {0.1, 10000.0}}};
  if (!settings.is_object())
    throw std::invalid_argument("Config must be an object.");
  for (auto it = settings.begin(); it != settings.end(); ++it)
    config[it.key()] = it.value();
  const std::set<std::string> targets = {"all",      "hydraulics", "partition",
                                         "flushing", "eps",        "quality"};
  if (!targets.count(target))
    throw std::invalid_argument("Unknown validation target: " + target);
  if (!config.is_object())
    throw std::invalid_argument("Config must be an object.");
  const std::set<std::string> ranges = {"diameter_m",   "length_m",
                                        "elevation_m",  "demand_m3s",
                                        "hw_roughness", "dw_roughness_m"};
  for (auto it = config.begin(); it != config.end(); ++it) {
    if (!ranges.count(it.key()) || !it->is_array() || it->size() != 2 ||
        !(*it)[0].is_number() || !(*it)[1].is_number())
      throw std::invalid_argument(
          "Config accepts only [min,max] numeric ranges: " + it.key());
    double a = (*it)[0], b = (*it)[1];
    if (!std::isfinite(a) || !std::isfinite(b) || a > b)
      throw std::invalid_argument("Invalid range: " + it.key());
  }
  EpanetReader reader(filename);
  auto sections = reader.sections();
  json findings = json::array(), stats = json::object(),
       profiles = json::object();
  auto issue = [&](std::string code, std::string severity, std::string section,
                   std::string id, size_t line, std::string message,
                   json value = nullptr, std::string scope = "model") {
    findings.push_back({{"code", code},
                        {"severity", severity},
                        {"section", section},
                        {"element_id", id},
                        {"line", line ? json(line) : json(nullptr)},
                        {"message", message},
                        {"value", value},
                        {"scope", scope},
                        {"suggestion", "Review the indicated input record; the "
                                       "validator never changes the model."}});
  };
  auto numeric = [&](const std::string &sec, const Record &r, size_t i,
                     bool optional = false) -> double {
    double v;
    if (i < r.fields.size() && number(r.fields[i], v))
      return v;
    if (optional && i >= r.fields.size())
      return 0;
    issue("INPUT.NUMBER", "error", sec, r.fields.empty() ? "" : r.fields[0],
          r.line_number,
          "Missing or non-finite numeric field " + std::to_string(i + 1),
          i < r.fields.size() ? json(r.fields[i]) : json(nullptr));
    return std::numeric_limits<double>::quiet_NaN();
  };
  auto range = [&](std::string name, double v, const std::string &sec,
                   const Record &r) {
    if (!std::isfinite(v) || !config.contains(name))
      return;
    if (v < config[name][0].get<double>() || v > config[name][1].get<double>())
      issue("DATA.RANGE", "warning", sec, r.fields[0], r.line_number,
            "Value outside configured " + name + " range",
            {{"normalized", v}, {"range", config[name]}, {"record", r.text}});
  };
  for (const auto &w : reader.warnings())
    issue("INPUT.READER_WARNING", "warning", w.section, w.element,
          w.line_number, w.message);
  // Reuse the solver's complete compatibility checks, without constructing
  // Staci.
  auto shared = reader.compatibility_problems(false);
  for (const auto &msg : shared) {
    std::string sec, id;
    size_t line = 0;
    auto close = msg.find(']');
    if (!msg.empty() && msg[0] == '[' && close != std::string::npos)
      sec = msg.substr(1, close - 1);
    auto element = msg.find(" element '");
    if (element != std::string::npos) {
      auto begin = element + 10;
      auto end = msg.find('\'', begin);
      if (end != std::string::npos)
        id = msg.substr(begin, end - begin);
    }
    auto pos = msg.find(" line ");
    if (pos != std::string::npos)
      line = std::stoul(msg.substr(pos + 6));
    bool unsupported = msg.find("not implemented") != std::string::npos ||
                       msg.find("Unknown EPANET section") != std::string::npos ||
                       msg.find("not supported") != std::string::npos ||
                       msg.find("Unsupported") != std::string::npos;
    issue(unsupported ? "SUPPORT.FEATURE" : "INPUT.COMPATIBILITY",
          unsupported ? "warning" : "error", sec, id, line, msg, nullptr,
          unsupported ? "hydraulics,partition" : "model");
  }
  std::map<std::string, Node> nodes;
  std::map<std::string, Link> links;
  std::map<std::string, std::vector<double>> patterns;
  std::map<std::string, std::vector<std::pair<double, double>>> curves;
  std::map<std::string, std::string> statuses;
  std::map<std::string, std::vector<double>> samples;
  for (const auto &key : {"pipe_length_m", "pipe_volume_m3", "pipe_diameter_m",
                          "valve_diameter_m", "elevation_m", "reservoir_head_m",
                          "node_base_demand_m3s"})
    samples[key];
  json section_counts = json::object(), type_counts = json::object(),
       state_counts = json::object();
  for (const auto &sec : sections)
    section_counts[sec.first] = sec.second.size();
  bool units_ok = true;
  const std::set<std::string> units = {"CFS", "GPM", "MGD", "IMGD",
                                       "AFD", "LPS", "LPM", "MLD",
                                       "CMH", "CMD", "SI"};
  for (const auto &r : sections["OPTIONS"])
    if (r.fields.size() > 1 && upper(r.fields[0]) == "UNITS" &&
        !units.count(upper(r.fields[1])))
      units_ok = false;
  for (const auto &r : sections["PATTERNS"]) {
    if (r.fields.size() < 2)
      issue("INPUT.RECORD", "error", "PATTERNS", r.fields[0], r.line_number,
            "Pattern has no multipliers.");
    for (size_t i = 1; i < r.fields.size(); ++i) {
      double v = numeric("PATTERNS", r, i);
      if (std::isfinite(v)) {
        patterns[r.fields[0]].push_back(v);
        if (v < 0)
          issue("DATA.PATTERN_NEGATIVE", "warning", "PATTERNS", r.fields[0],
                r.line_number,
                "Negative multiplier can reverse demands or source values.", v);
      }
    }
  }
  for (const auto &r : sections["CURVES"]) {
    double x = numeric("CURVES", r, 1), y = numeric("CURVES", r, 2);
    if (!std::isfinite(x) || !std::isfinite(y))
      continue;
    auto &points = curves[r.fields[0]];
    if (!points.empty() && x <= points.back().first)
      issue("INPUT.CURVE_ORDER", "error", "CURVES", r.fields[0], r.line_number,
            "Curve X values must strictly increase.");
    points.emplace_back(x, y);
  }
  bool quality_configured = false;
  for (const auto &r : sections["OPTIONS"])
    if (r.fields.size() > 1 && upper(r.fields[0]) == "QUALITY")
      quality_configured = upper(r.fields[1]) != "NONE";
  json times = json::object();
  for (const auto &r : sections["TIMES"]) {
    auto key = upper(r.fields[0]);
    size_t index = 1;
    if (key == "STATISTIC") {
      if (r.fields.size() < 2 ||
          !std::set<std::string>{"NONE", "AVERAGE", "MINIMUM", "MAXIMUM",
                                 "RANGE"}
               .count(upper(r.fields[1])))
        issue("INPUT.TIME_STATISTIC", "error", "TIMES", r.fields[0],
              r.line_number, "Invalid report statistic.", nullptr, "eps,quality");
      continue;
    }
    if (key != "DURATION") {
      if (r.fields.size() < 2) {
        issue("INPUT.TIME", "error", "TIMES", r.fields[0], r.line_number,
              "Incomplete time option.", nullptr, "eps,quality");
        continue;
      }
      key += " " + upper(r.fields[1]);
      index = 2;
    }
    const std::set<std::string> keys = {
        "DURATION",        "HYDRAULIC TIMESTEP", "QUALITY TIMESTEP",
        "RULE TIMESTEP",   "PATTERN TIMESTEP",   "PATTERN START",
        "REPORT TIMESTEP", "REPORT START",       "START CLOCKTIME"};
    if (!keys.count(key)) {
      issue("INPUT.TIME_OPTION", "error", "TIMES", r.fields[0], r.line_number,
            "Unknown time option: " + key, nullptr, "eps,quality");
      continue;
    }
    try {
      auto seconds =
          epanet_input::time_seconds(r.fields, index, key == "START CLOCKTIME");
      if (key == "QUALITY TIMESTEP" && seconds == 0 && !quality_configured) {
        times[key] = seconds;
        issue("DATA.INACTIVE_QUALITY_TIMESTEP", "info", "TIMES", r.fields[0],
              r.line_number,
              "Zero quality timestep is inactive because no quality mode is "
              "selected. Supply a positive timestep when enabling quality.",
              seconds, "quality");
      } else if (seconds < 0 ||
          (key.find("TIMESTEP") != std::string::npos && seconds == 0))
        issue("INPUT.TIME_RANGE", "error", "TIMES", r.fields[0], r.line_number,
              "Duration/start must be nonnegative and time steps positive.",
              seconds, key == "QUALITY TIMESTEP" && !quality_configured
                           ? "quality" : "eps,quality");
      else
        times[key] = seconds;
    } catch (const std::exception &e) {
      issue("INPUT.TIME", "error", "TIMES", r.fields[0], r.line_number,
            e.what(), nullptr, "eps,quality");
    }
  }
  for (const auto &r : sections["OPTIONS"]) {
    auto key = upper(r.fields[0]);
    size_t idx = 1;
    if ((key == "DEMAND" || key == "SPECIFIC") && r.fields.size() > 1) {
      key += " " + upper(r.fields[1]);
      idx = 2;
    }
    if (std::set<std::string>{"SPECIFIC GRAVITY", "VISCOSITY", "DIFFUSIVITY",
                              "ACCURACY", "TRIALS", "DEMAND MULTIPLIER"}
            .count(key)) {
      double v = numeric("OPTIONS", r, idx);
      if (v < 0 || (key != "DEMAND MULTIPLIER" && key != "DIFFUSIVITY" && v == 0) ||
          (key == "TRIALS" && v != std::floor(v)))
        issue("INPUT.OPTION_RANGE", "error", "OPTIONS", r.fields[0],
              r.line_number, "Invalid numeric option: " + key, v);
    }
  }
  std::set<std::string> used_patterns, used_curves;
  auto pattern_ref = [&](const Record &r, const std::string &sec,
                         const std::string &id) {
    if (epanet_input::no_pattern(id, patterns.count(id)))
      return;
    used_patterns.insert(id);
    if (!patterns.count(id))
      issue("INPUT.PATTERN_REFERENCE", "error", sec, r.fields[0], r.line_number,
            "Undefined pattern: " + id, nullptr, "hydraulics,flushing,eps,quality");
  };
  auto curve_ref = [&](const Record &r, const std::string &sec,
                       const std::string &id) {
    used_curves.insert(id);
    if (!curves.count(id))
      issue("INPUT.CURVE_REFERENCE", "error", sec, r.fields[0], r.line_number,
            "Undefined curve: " + id);
  };
  for (const std::string sec : {"JUNCTIONS", "RESERVOIRS", "TANKS"})
    for (const auto &r : sections[sec]) {
      if (r.fields.empty())
        continue;
      nodes.emplace(r.fields[0], Node{sec, r.line_number});
      double elevation = numeric(sec, r, 1);
      if (std::isfinite(elevation) && units_ok) {
        elevation = reader.length_si(elevation);
        samples[sec == "RESERVOIRS" ? "reservoir_head_m" : "elevation_m"]
            .push_back(elevation);
        range("elevation_m", elevation, sec, r);
      }
      if (sec == "RESERVOIRS" && r.fields.size() > 2)
        pattern_ref(r, sec, r.fields[2]);
      if (sec == "TANKS") {
        double initial = numeric(sec, r, 2), minimum = numeric(sec, r, 3),
               maximum = numeric(sec, r, 4), diameter = numeric(sec, r, 5);
        if (!(minimum <= initial && initial <= maximum) || minimum < 0 ||
            minimum == maximum)
          issue("INPUT.TANK_LEVELS", "error", sec, r.fields[0], r.line_number,
                "Require 0 <= minimum <= initial <= maximum, with minimum < "
                "maximum.");
        if (diameter <= 0)
          issue("INPUT.TANK_DIAMETER", "error", sec, r.fields[0], r.line_number,
                "Tank diameter must be positive.");
        if (r.fields.size() > 6 && numeric(sec, r, 6) < 0)
          issue("INPUT.TANK_VOLUME", "error", sec, r.fields[0], r.line_number,
                "Minimum volume must be nonnegative.");
        if (r.fields.size() > 7 && r.fields[7] != "*") {
          curve_ref(r, sec, r.fields[7]);
          auto &c = curves[r.fields[7]];
          for (size_t i = 0; i < c.size(); ++i)
            if (c[i].second < 0 || (i && c[i].second <= c[i - 1].second))
              issue("INPUT.VOLUME_CURVE", "error", sec, r.fields[0],
                    r.line_number,
                    "Tank volume must be nonnegative and strictly increase "
                    "with level.");
          if (!c.empty() &&
              (c.front().first > minimum || c.back().first < maximum))
            issue("INPUT.CURVE_COVERAGE", "error", sec, r.fields[0],
                  r.line_number, "Volume curve does not cover tank levels.");
        }
      }
    }
  std::set<std::string> overrides;
  for (const auto &r : sections["DEMANDS"])
    if (!r.fields.empty())
      overrides.insert(r.fields[0]);
  double positive = 0, inflow = 0, first_total = 0;
  size_t demand_categories = 0;
  auto demand = [&](const Record &r, const std::string &sec, size_t amount,
                    size_t pat) {
    double raw = numeric(sec, r, amount, sec == "JUNCTIONS");
    std::string pattern =
        r.fields.size() > pat ? r.fields[pat] : reader.default_pattern();
    // A missing default pattern means a constant multiplier of one (EPANET).
    if (r.fields.size() <= pat && !patterns.count(pattern)) pattern.clear();
    pattern_ref(r, sec, pattern);
    if (!nodes.count(r.fields[0]) || nodes[r.fields[0]].type != "JUNCTIONS") {
      issue("INPUT.DEMAND_REFERENCE", "error", sec, r.fields[0], r.line_number,
            "Demand must reference a junction.");
      return;
    }
    if (!std::isfinite(raw) || !units_ok)
      return;
    double value = reader.flow_si(raw) * reader.demand_multiplier();
    range("demand_m3s", value, sec, r);
    auto &n = nodes[r.fields[0]];
    n.demand += value;
    n.positive += std::max(0., value);
    n.inflow += std::max(0., -value);
    positive += std::max(0., value);
    inflow += std::max(0., -value);
    ++demand_categories;
    const bool absent = epanet_input::no_pattern(pattern, patterns.count(pattern));
    first_total += value * (absent || !patterns.count(pattern) || patterns[pattern].empty()
                               ? 1 : patterns[pattern].front());
  };
  for (const auto &r : sections["JUNCTIONS"])
    if (!overrides.count(r.fields[0]))
      demand(r, "JUNCTIONS", 2, 3);
  for (const auto &r : sections["DEMANDS"])
    demand(r, "DEMANDS", 1, 2);
  for (const auto &r : sections["STATUS"]) {
    if (r.fields.size() < 2) {
      issue("INPUT.RECORD", "error", "STATUS", r.fields[0], r.line_number,
            "Status value missing.");
      continue;
    }
    if (statuses.count(r.fields[0]))
      issue("DATA.REPEATED_STATUS", "warning", "STATUS", r.fields[0],
            r.line_number, "Repeated status assignment; last record wins.");
    statuses[r.fields[0]] = upper(r.fields[1]);
  }
  bool topology_complete = true;
  std::map<std::pair<std::string, std::string>, std::vector<std::string>>
      parallels;
  for (const std::string sec : {"PIPES", "PUMPS", "VALVES"})
    for (const auto &r : sections[sec]) {
      if (r.fields.size() < 3) {
        topology_complete = false;
        continue;
      }
      std::string id = r.fields[0], a = r.fields[1], b = r.fields[2],
                  type = sec == "PIPES"        ? "PIPE"
                         : sec == "PUMPS"      ? "PUMP"
                         : r.fields.size() > 4 ? upper(r.fields[4])
                                               : "UNKNOWN_VALVE";
      if (!nodes.count(a) || !nodes.count(b) || links.count(id)) {
        topology_complete = false;
        continue;
      }
      if (a == b)
        issue("INPUT.SELF_LOOP", "error", sec, id, r.line_number,
              "Link endpoints are the same node.");
      std::string state = sec == "VALVES" && type != "GPV" ? "ACTIVE" : "OPEN";
      if (sec == "PIPES" && r.fields.size() > 7)
        state = upper(r.fields[7]);
      if (statuses.count(id))
        state = statuses[id];
      double setting;
      if (number(state, setting)) {
        if (sec == "VALVES")
          state = "ACTIVE";
        else if (sec == "PUMPS")
          state = setting == 0 ? "CLOSED" : "OPEN";
        else
          issue("INPUT.STATUS", "error", sec, id, r.line_number,
                "Numeric pipe status is invalid.");
      }
      if (state != "OPEN" && state != "CLOSED" &&
          !(sec == "VALVES" && type != "GPV" && state == "ACTIVE") &&
          !(sec == "PIPES" && state == "CV"))
        issue("INPUT.STATUS", "error", sec, id, r.line_number,
              "Unknown or inappropriate status: " + state);
      Link link{type, a, b, state, r.line_number};
      if (sec != "PUMPS") {
        double diameter = numeric(sec, r, sec == "PIPES" ? 4 : 3);
        if (diameter <= 0)
          issue("INPUT.DIAMETER", "error", sec, id, r.line_number,
                "Diameter must be positive.", diameter);
        if (std::isfinite(diameter) && diameter > 0 && units_ok) {
          diameter = reader.diameter_si(diameter);
          link.diameter = diameter;
          samples[sec == "PIPES" ? "pipe_diameter_m" : "valve_diameter_m"]
              .push_back(diameter);
          range("diameter_m", diameter, sec, r);
        }
        if (sec == "PIPES") {
          double length = numeric(sec, r, 3), rough = numeric(sec, r, 5);
          if (length == 0)
            issue("DATA.ZERO_LENGTH", "warning", sec, id, r.line_number,
                  "Zero-length pipe: review whether this is an intentional "
                  "connector.",
                  0);
          if (std::isfinite(length) && length >= 0 && units_ok) {
            link.length = reader.length_si(length);
            samples["pipe_length_m"].push_back(link.length);
            range("length_m", link.length, sec, r);
            if (std::isfinite(diameter) && diameter > 0) {
              link.volume = 3.14159265358979323846 * diameter * diameter / 4 *
                            link.length;
              samples["pipe_volume_m3"].push_back(link.volume);
            }
          }
          if (std::isfinite(rough) && units_ok) {
            std::string key =
                reader.headloss() == "H-W" ? "hw_roughness" : "dw_roughness_m";
            double value =
                key == "hw_roughness" ? rough : reader.length_si(rough / 1000);
            samples[key].push_back(value);
            range(key, value, sec, r);
          }
        } else if (type == "GPV" && r.fields.size() > 5)
          curve_ref(r, sec, r.fields[5]);
      } else {
        bool spec = false;
        for (size_t i = 3; i + 1 < r.fields.size(); i += 2) {
          auto key = upper(r.fields[i]);
          if (key == "HEAD") {
            spec = true;
            curve_ref(r, sec, r.fields[i + 1]);
            auto &c = curves[r.fields[i + 1]];
            for (size_t j = 0; j < c.size(); ++j)
              if (c[j].first < 0 || c[j].second < 0 ||
                  (j && c[j].second >= c[j - 1].second))
                issue("INPUT.PUMP_CURVE", "error", sec, id, r.line_number,
                      "Pump head must decrease with increasing nonnegative "
                      "flow.");
          } else if (key == "POWER" || key == "SPEED") {
            double v = numeric(sec, r, i + 1);
            if (v < 0 || (key == "POWER" && v == 0))
              issue("INPUT.PUMP_SETTING", "error", sec, id, r.line_number,
                    "Invalid pump power/speed.");
            if (key == "POWER")
              spec = true;
            if (key == "SPEED" && v == 0 && !statuses.count(id))
              link.status = "CLOSED";
          } else if (key == "PATTERN")
            pattern_ref(r, sec, r.fields[i + 1]);
        }
        if (!spec)
          issue("INPUT.PUMP_SPEC", "error", sec, id, r.line_number,
                "Pump needs a HEAD curve or POWER.");
      }
      links.emplace(id, link);
      parallels[std::minmax(a, b)].push_back(id);
    }
  for (const auto &p : parallels)
    if (p.second.size() > 1)
      issue("DATA.PARALLEL_LINKS", "info", "", p.second[0], 0,
            "Parallel links: may be intentional; review duplicate imports.",
            p.second);
  auto node_ref = [&](const Record &r, const std::string &sec) {
    if (!nodes.count(r.fields[0]))
      issue("INPUT.NODE_REFERENCE", "error", sec, r.fields[0], r.line_number,
            "Undefined node.");
  };
  for (const std::string sec :
       {"COORDINATES", "QUALITY", "EMITTERS", "SOURCES", "MIXING"})
    for (const auto &r : sections[sec]) {
      node_ref(r, sec);
      if (sec == "COORDINATES") {
        numeric(sec, r, 1);
        numeric(sec, r, 2);
      } else if (sec == "QUALITY" || sec == "EMITTERS") {
        if (numeric(sec, r, 1) < 0)
          issue("INPUT.NEGATIVE_VALUE", "error", sec, r.fields[0],
                r.line_number, "Value must be nonnegative.");
      } else if (sec == "SOURCES") {
        numeric(sec, r, 2);
        if (r.fields.size() > 3)
          pattern_ref(r, sec, r.fields[3]);
      }
    }
  for (const std::string sec : {"STATUS", "VERTICES"})
    for (const auto &r : sections[sec])
      if (!links.count(r.fields[0]))
        issue("INPUT.LINK_REFERENCE", "error", sec, r.fields[0], r.line_number,
              "Undefined link.");
  for (const std::string sec : {"CONTROLS", "RULES"})
    for (const auto &r : sections[sec])
      for (size_t i = 0; i + 1 < r.fields.size(); ++i) {
        auto word = upper(r.fields[i]);
        if (word == "LINK" || word == "PIPE" || word == "PUMP" ||
            word == "VALVE") {
          if (!links.count(r.fields[i + 1]))
            issue("INPUT.CONTROL_REFERENCE", "error", sec, r.fields[i + 1],
                  r.line_number, "Undefined controlled/observed link.");
        } else if (word == "NODE" || word == "JUNCTION" || word == "TANK" ||
                   word == "RESERVOIR") {
          if (!nodes.count(r.fields[i + 1]))
            issue("INPUT.CONTROL_REFERENCE", "error", sec, r.fields[i + 1],
                  r.line_number, "Undefined observed node.");
        }
      }
  for (const auto &r : sections["OPTIONS"]) {
    if (r.fields.size() > 1 && upper(r.fields[0]) == "PATTERN" && patterns.count(r.fields[1]))
      pattern_ref(r, "OPTIONS", r.fields[1]);
    if (r.fields.size() > 2 && upper(r.fields[0]) == "QUALITY" &&
        upper(r.fields[1]) == "TRACE" && !nodes.count(r.fields[2]))
      issue("INPUT.TRACE_REFERENCE", "error", "OPTIONS", r.fields[2],
            r.line_number, "Undefined trace node.");
  }
  // Energy-only curves do not constrain hydraulic feasibility. Track them
  // separately so their defects remain visible without blocking hydraulics.
  for (auto &finding : findings) {
    if (finding["code"] == "INPUT.CURVE_ORDER" &&
        !used_curves.count(finding["element_id"].get<std::string>())) {
      finding["severity"] = "warning";
      finding["message"] = "Curve X values are not strictly increasing, but this curve has no hydraulic reference.";
    }
  }
  for (const auto &p : patterns)
    if (!used_patterns.count(p.first))
      issue("DATA.UNUSED_PATTERN", "info", "PATTERNS", p.first, 0,
            "No checked reference to this pattern.");
  for (const auto &p : curves)
    if (!used_curves.count(p.first))
      issue("DATA.UNUSED_CURVE", "info", "CURVES", p.first, 0,
            "No checked hydraulic reference to this curve (energy references "
            "are not audited).");
  // Independent physical and initially open graph views. Keep isolated nodes.
  json topology;
  for (bool open : {false, true}) {
    std::map<std::string, std::vector<std::string>> adjacency;
    for (const auto &n : nodes)
      adjacency[n.first];
    for (const auto &e : links)
      if (!open || e.second.status != "CLOSED") {
        adjacency[e.second.a].push_back(e.second.b);
        adjacency[e.second.b].push_back(e.second.a);
      }
    std::set<std::string> seen;
    json components = json::array();
    for (const auto &n : nodes)
      if (!seen.count(n.first)) {
        std::vector<std::string> members{n.first};
        seen.insert(n.first);
        bool source = false;
        double pos = 0, neg = 0;
        for (size_t i = 0; i < members.size(); ++i) {
          auto &node = nodes[members[i]];
          source |= node.type != "JUNCTIONS";
          pos += node.positive;
          neg += node.inflow;
          for (const auto &other : adjacency[members[i]])
            if (seen.insert(other).second)
              members.push_back(other);
        }
        std::set<std::string> group(members.begin(), members.end());
        std::vector<std::string> internal, boundary;
        double length = 0, volume = 0;
        for (const auto &e : links) {
          bool a = group.count(e.second.a), b = group.count(e.second.b);
          if (a && b) {
            internal.push_back(e.first);
            length += e.second.length;
            volume += e.second.volume;
          } else if (a != b && e.second.status == "CLOSED")
            boundary.push_back(e.first);
        }
        components.push_back(
            {{"nodes", members},
             {"links", internal},
             {"closed_boundary_links", boundary},
             {"has_head_reference", source},
             {"positive_base_demand_m3s", units_ok ? json(pos) : json(nullptr)},
             {"negative_base_inflow_m3s", units_ok ? json(neg) : json(nullptr)},
             {"pipe_length_m", units_ok ? json(length) : json(nullptr)},
             {"pipe_volume_m3", units_ok ? json(volume) : json(nullptr)}});
        if (!source)
          issue(open ? "TOPOLOGY.ISOLATED_COMPONENT"
                     : "TOPOLOGY.NO_HEAD_REFERENCE",
                open ? "warning" : "warning", "TOPOLOGY", n.first, 0,
                open ? "No initially open path to a reservoir/tank; topology "
                       "does not determine pressure or service."
                     : "Physical component has no reservoir/tank head "
                       "reference, even including closed links.",
                {{"nodes", members},
                 {"closed_boundary_links", boundary},
                 {"positive_base_demand_m3s", pos}},
                "hydraulics,flushing,eps,quality");
      }
    topology[open ? "initial_open_components" : "physical_components"] =
        components;
    if (!open) {
      size_t ends = 0;
      for (const auto &n : adjacency) {
        if (n.second.empty())
          issue("TOPOLOGY.ORPHAN", "warning", "TOPOLOGY", n.first,
                nodes[n.first].line, "Node has no incident links.");
        if (n.second.size() == 1)
          ++ends;
      }
      topology["degree_one_nodes"] = ends;
    }
  }
  topology["cycle_rank"] =
      static_cast<long long>(links.size()) -
      static_cast<long long>(nodes.size()) +
      static_cast<long long>(topology["physical_components"].size());
  topology["complete"] = topology_complete;
  topology["directional_supply_check"] =
      "not_checked: pump/check-valve direction and regulating states require a "
      "separate analysis; open connectivity is undirected";
  for (const auto &n : nodes) {
    samples["node_base_demand_m3s"].push_back(n.second.demand);
    auto key = n.second.type;
    type_counts[key] = type_counts.value(key, 0) + 1;
  }
  for (const auto &e : links) {
    auto key = e.second.type;
    type_counts[key] = type_counts.value(key, 0) + 1;
    state_counts[e.second.status] = state_counts.value(e.second.status, 0) + 1;
  }
  json inventory = json::object();
  for (const auto &e : links)
    if (e.second.type == "PIPE" && e.second.diameter > 0) {
      std::ostringstream key;
      key << std::setprecision(15) << e.second.diameter;
      auto &bin = inventory[key.str()];
      if (bin.is_null())
        bin = {{"diameter_m", e.second.diameter},
               {"count", 0},
               {"length_m", 0.0},
               {"volume_m3", 0.0}};
      bin["count"] = bin["count"].get<size_t>() + 1;
      bin["length_m"] = bin["length_m"].get<double>() + e.second.length;
      bin["volume_m3"] = bin["volume_m3"].get<double>() + e.second.volume;
    }
  json pattern_stats = json::object();
  for (const auto &p : patterns)
    pattern_stats[p.first] = distribution(p.second);
  json metrics;
  for (const auto &s : samples)
    metrics[s.first] = units_ok ? distribution(s.second) : json(nullptr);
  // Contract all non-valve links for a static valves-only component count.
  std::map<std::string, std::vector<std::string>> fixed;
  for (const auto &n : nodes)
    fixed[n.first];
  for (const auto &e : links)
    if (e.second.type == "PIPE" || e.second.type == "PUMP") {
      fixed[e.second.a].push_back(e.second.b);
      fixed[e.second.b].push_back(e.second.a);
    }
  std::set<std::string> visited;
  size_t blocks = 0;
  for (const auto &n : fixed)
    if (visited.insert(n.first).second) {
      ++blocks;
      std::vector<std::string> queue{n.first};
      for (size_t i = 0; i < queue.size(); ++i)
        for (const auto &next : fixed[queue[i]])
          if (visited.insert(next).second)
            queue.push_back(next);
    }
  topology["non_valve_components"] = blocks;
  auto hydro = reader.compatibility_problems(true);
  profiles["hydraulics"] = {
      {"status", hydro.empty() ? "static_checks_passed" : "blocked"},
      {"reasons", hydro}};
  profiles["partition"] = {
      {"status", shared.empty() ? "static_checks_passed" : "blocked"},
      {"reasons", shared},
      {"mode",
       "topology-only; DMA components need not have independent supplies"}};
  try {
    auto warnings = flushing::inspect_input(filename);
    profiles["flushing"] = {{"status", "static_checks_passed"},
                            {"warnings", warnings},
                            {"outlet_selection", "not_checked"}};
  } catch (const std::exception &e) {
    profiles["flushing"] = {{"status", "blocked"},
                            {"reasons", json::array({e.what()})}};
  }
  // Construct only the shared parsed configuration. Never call
  // run/solve_initial.
  try {
    auto parser_warnings = epanet_input::inspect_configuration(filename);
    const bool blocked_input = !hydro.empty() || !parser_warnings.empty();
    profiles["eps"] = {
        {"status", blocked_input ? "blocked" : "static_checks_passed"},
        {"reasons", hydro},
        {"parser_warnings", parser_warnings},
        {"runtime_binding_and_feasibility", "not_checked"}};
    profiles["quality"] = profiles["eps"];
    bool configured = false;
    for (const auto &r : sections["OPTIONS"])
      if (r.fields.size() > 1 && upper(r.fields[0]) == "QUALITY")
        configured = upper(r.fields[1]) != "NONE";
    if (!configured)
      profiles["quality"] = {
          {"status", "not_configured"},
          {"reason", "No water-quality calculation is selected in the INP. No "
                     "mode is assumed."}};
    for (const auto &warning : parser_warnings) {
      std::string section, element;
      size_t line = 0;
      auto begin = warning.find("[EPS][");
      if (begin != std::string::npos) {
        begin += 6;
        auto end = warning.find(']', begin);
        if (end != std::string::npos) {
          section = warning.substr(begin, end - begin);
          if (end + 1 < warning.size() && warning[end + 1] == '[') {
            begin = end + 2;
            end = warning.find(']', begin);
            if (end != std::string::npos)
              element = warning.substr(begin, end - begin);
          }
        }
      }
      auto pos = warning.find(" line ");
      if (pos != std::string::npos)
        line = std::stoul(warning.substr(pos + 6));
      issue("SUPPORT.EPS_CONFIGURATION", "warning", section, element, line,
            warning, nullptr, "eps,quality");
    }
  } catch (const std::exception &e) {
    profiles["eps"] = {{"status", "blocked"},
                       {"reasons", json::array({e.what()})}};
    profiles["quality"] = profiles["eps"];
  }
  // Static eligibility is about required hydraulic data, not implementation
  // coverage. A parser/support limitation must remain visible as an advisory.
  for (const auto &text : hydro)
    if (text.find("No reference head/water supply") != std::string::npos ||
        text.find("No hydraulic nodes") != std::string::npos)
      issue("INPUT.HYDRAULIC_BOUNDARY", "error", "TOPOLOGY", "", 0,
            text, nullptr, "model");
  for (auto it = profiles.begin(); it != profiles.end(); ++it) {
    for (const auto &message : it.value().value("reasons", json::array())) {
      const std::string text = message.get<std::string>();
      const bool already = std::any_of(findings.begin(), findings.end(),
          [&](const json &f) { return f["message"] == text; });
      if (already) continue;
      if (it.key() == "hydraulics" &&
          (text.find("No reference head/water supply") != std::string::npos ||
           text.find("No hydraulic nodes") != std::string::npos))
        issue("INPUT.HYDRAULIC_BOUNDARY", "error", "TOPOLOGY", "", 0,
              text, nullptr, "model");
      else
        issue("SUPPORT.PROFILE_RESTRICTION", "warning", "", "", 0,
              text, nullptr, it.key());
    }
  }
  for (auto &finding : findings) {
    const auto section = finding["section"].get<std::string>();
    const auto code = finding["code"].get<std::string>();
    if (section == "COORDINATES" || section == "VERTICES" ||
        section == "QUALITY" || section == "SOURCES" || section == "MIXING" ||
        section == "ENERGY" || section == "REPORT" ||
        code == "INPUT.TRACE_REFERENCE" || code == "INPUT.TIME_STATISTIC" ||
        code == "INPUT.TIME_OPTION" ||
        (section == "TIMES" && upper(finding["element_id"].get<std::string>()) == "QUALITY")) {
      if (finding["severity"] == "error") finding["severity"] = "warning";
    } else if (code == "INPUT.PATTERN_REFERENCE" || section == "PATTERNS" ||
               section == "CONTROLS" || section == "RULES" || section == "TIMES") {
      // Missing explicit patterns / malformed time data prevent faithful EPS.
      // Steady demand import intentionally falls back to constant base demand.
      finding["scope"] = "eps";
    }
  }
  auto affects = [](const json &finding, const std::string &profile) {
    const auto scope = finding["scope"].get<std::string>();
    return scope == "model" ||
           ("," + scope + ",").find("," + profile + ",") != std::string::npos;
  };
  auto input_errors_for = [&](const std::string &profile) {
    return std::any_of(findings.begin(), findings.end(), [&](const json &f) {
      return f["severity"] == "error" && affects(f, profile);
    });
  };
  size_t errors = 0, warnings = 0;
  for (const auto &f : findings) {
    errors += f["severity"] == "error";
    warnings += f["severity"] == "warning";
  }
  bool blocked = false;
  for (auto it = profiles.begin(); it != profiles.end(); ++it)
    if (target == "all" || target == it.key())
      blocked |= it.value()["status"] == "blocked";
  if (errors)
    for (auto it = profiles.begin(); it != profiles.end(); ++it)
      if (it.value()["status"] == "static_checks_passed" && input_errors_for(it.key()))
        it.value()["status"] = "blocked_by_input_errors";
  uint64_t hash = 14695981039346656037ULL;
  for (unsigned char c : reader.document().raw_text()) {
    hash ^= c;
    hash *= 1099511628211ULL;
  }
  std::ostringstream digest;
  digest << std::hex << std::setw(16) << std::setfill('0') << hash;
  stats = {
      {"pipes_by_diameter_m", inventory},
      {"pattern_multipliers", pattern_stats},
      {"section_records", section_counts},
      {"elements", type_counts},
      {"initial_link_states", state_counts},
      {"metrics", metrics},
      {"node_count", nodes.size()},
      {"link_count", links.size()},
      {"demands",
       {{"semantics", "DEMANDS replaces primary JUNCTIONS demand; categories "
                      "summed; global multiplier applied"},
        {"categories", demand_categories},
        {"positive_base_m3s", units_ok ? json(positive) : json(nullptr)},
        {"negative_base_inflow_m3s", units_ok ? json(inflow) : json(nullptr)},
        {"net_base_m3s", units_ok ? json(positive - inflow) : json(nullptr)},
        {"first_pattern_net_m3s", units_ok ? json(first_total) : json(nullptr)},
        {"time_series", "not_computed"}}},
      {"times_seconds", times},
      {"distinct_patterns", patterns.size()},
      {"distinct_curves", curves.size()},
      {"coordinate_records", sections["COORDINATES"].size()},
      {"partial", errors > 0 || !units_ok || !topology_complete}};
  json report = {
      {"schema_version", 1},
      {"program", "staci_validate"},
      {"version", "1.0"},
      {"input",
       {{"path", filename},
        {"bytes", reader.document().raw_text().size()},
        {"fingerprint_algorithm", "fnv1a64"},
        {"fingerprint", digest.str()}}},
      {"target", target},
      {"hydraulic_simulation_performed", false},
      {"units",
       {{"flow_input", reader.flow_units()},
        {"normalized", "SI: m, m3, m3/s"},
        {"valid", units_ok}}},
      {"config", config},
      {"statistics", stats},
      {"topology", topology},
      {"profiles", profiles},
      {"findings", findings},
      {"summary",
       {{"errors", errors},
        {"warnings", warnings},
        {"selected_target_blocked", blocked},
        {"exit_code", errors || blocked ? 2 : 0}}},
      {"coverage",
       {{"performed",
         {"shared INP parsing", "shared compatibility validation",
          "numeric and reference checks", "physical and initial-open topology",
          "basic statistics", "configured engineering ranges",
          "shared flushing input inspection",
          "shared EPS/quality configuration parsing"}},
        {"not_performed",
         {"hydraulic or quality simulation", "geometric proximity/CRS checks",
          "statistical outlier inference", "runtime control/quality binding",
          "directional supply feasibility", "time-series demand envelopes",
          "calibration validation"}}}}};
  // Finite input values may still overflow during SI conversion or aggregation.
  // Never publish such a total as a successful complete statistic.
  bool overflow = false;
  auto sanitize = [&](auto &&self, json &value) -> void {
    if (value.is_number_float() && !std::isfinite(value.get<double>())) {
      value = nullptr;
      overflow = true;
    } else if (value.is_structured()) {
      for (auto &child : value)
        self(self, child);
    }
  };
  sanitize(sanitize, report["statistics"]);
  sanitize(sanitize, report["topology"]);
  if (overflow) {
    issue("DATA.NUMERIC_OVERFLOW", "error", "", "", 0,
          "SI conversion or aggregate overflow; affected statistics are null "
          "and incomplete.");
    report["findings"] = findings;
    report["statistics"]["partial"] = true;
    report["summary"]["errors"] = errors + 1;
    report["summary"]["exit_code"] = 2;
    for (auto &profile : report["profiles"])
      if (profile["status"] == "static_checks_passed")
        profile["status"] = "blocked_by_input_errors";
  }
  // The two mode decisions are the single source of truth for every solver.
  // No warning or implementation-support profile may become a hard blocker.
  auto mode_decision = [&](const std::string &name) {
    json reasons = json::array(), advisories = json::array();
    for (size_t i = 0; i < report["findings"].size(); ++i) {
      auto finding = report["findings"][i];
      finding["finding_index"] = i;
      const bool relevant = affects(finding, "hydraulics") ||
                            (name == "eps" && affects(finding, "eps"));
      if (finding["severity"] == "error" && relevant) reasons.push_back(finding);
      else if (finding["severity"] != "info") advisories.push_back(finding);
    }
    const bool allowed = reasons.empty();
    return json{{"allowed", allowed}, {"status", allowed ? "allowed" : "blocked"},
                {"blocking_reasons", reasons}, {"warnings", advisories},
                {"profile", name == "steady_state" ? "hydraulics" : "eps"},
                {"configuration_required_before_execution", true}};
  };
  json modes = {{"steady_state", mode_decision("steady_state")},
                {"eps", mode_decision("eps")}};
  modes["steady_state"]["assessment"] = "no_known_blocking_hydraulic_input_defect";
  modes["steady_state"]["snapshot_semantics"] = {
      {"demands", "base demand times first pattern multiplier; missing pattern uses 1"},
      {"pattern_start_applied", false}, {"time_controls_applied", false},
      {"boundaries", "initial reservoir/tank heads and initial link statuses"}};
  modes["eps"]["assessment"] = "hydraulic_input_and_time_data_completeness";
  json solvers = json::object();
  for (const std::string name : {"hydraulics", "partition", "flushing", "calibration", "eps", "quality", "tracer", "water_age", "chlorine"}) {
    const bool transport = name == "quality" || name == "tracer" ||
                           name == "water_age" || name == "chlorine";
    solvers[name] = modes[name == "eps" ? "eps" : "steady_state"];
    auto &entry = solvers[name];
    entry["required_mode"] = name == "eps" ? "eps" : transport ? "selected_in_configuration" : "steady_state";
    if (transport) entry["calculation_modes"] = modes;
    entry["configuration_required_before_execution"] = true;
    entry["implementation_support_guaranteed"] = false;
    entry["pending_configuration_checks"] = json::array();
  }
  solvers["calibration"]["pending_configuration_checks"] = {
      "measurement references and values", "calibration parameter selection", "parameter bounds and operating snapshots"};
  for (const std::string name : {"quality", "tracer", "water_age", "chlorine"})
    solvers[name]["pending_configuration_checks"] = {
      "steady/EPS selection; check the selected calculation_modes decision",
      "quality mode and positive transport timestep when required",
      "sources, reactions, initial concentrations and boundaries"};
  solvers["flushing"]["pending_configuration_checks"] = {"hydrant selection and outlet parameters"};
  solvers["partition"]["pending_configuration_checks"] = {"partition count, constraints and optimization settings"};
  // Preserve implementation inspections as evidence, but do not present them
  // as launch permissions or discard their warnings.
  report["support_inspections"] = report["profiles"];
  for (auto &inspection : report["support_inspections"]) {
    if (inspection["status"] == "blocked") inspection["status"] = "restriction_reported";
    if (inspection["status"] == "blocked_by_input_errors") inspection["status"] = "input_issue_reported";
  }
  for (auto it = report["profiles"].begin(); it != report["profiles"].end(); ++it) {
    it.value()["status"] = solvers[it.key()]["allowed"].get<bool>() ? "static_checks_passed" : "blocked_by_input_errors";
    it.value()["reasons"] = solvers[it.key()]["blocking_reasons"];
  }
  report["eligibility"] = {
      {"schema_version", 1}, {"policy", "hydraulic_input_and_eps_data_only"},
      {"basis", "static_input_checks_only"},
      {"assumption", "suitable_configuration_will_be_supplied"},
      {"configuration_checked", false}, {"runtime_feasibility_checked", false},
      {"implementation_support_guaranteed", false},
      {"input", report["input"]}, {"calculation_modes", modes}, {"solvers", solvers}};
  bool selected_blocked = false;
  if (target == "all")
    selected_blocked = !modes["steady_state"]["allowed"].get<bool>() || !modes["eps"]["allowed"].get<bool>();
  else
    selected_blocked = !solvers[target]["allowed"].get<bool>();
  report["summary"]["selected_target_blocked"] = selected_blocked;
  report["summary"]["exit_code"] = selected_blocked ? 2 : 0;
  return report;
}
} // namespace staci_validation
