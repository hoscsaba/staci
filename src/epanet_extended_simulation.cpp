#include "quality_general.h"
#include "epanet_pattern.h"
#include "EpanetEmitter.h"
#include "diagnostics.h"
#include "epanet_extended_simulation.h"
#include "epanet_input_time.h"

#include "Agelem.h"
#include "Cso.h"
#include "Csomopont.h"
#include "EpanetPump.h"
#include "JelleggorbesFojtas.h"
#include "Staci.h"
#include "epanet_water_age.h"
#include "quality_model.h"
#include "quality_reactions.h"
#include <chrono>
#include "epanet_steady_quality.h"
#include "eps_result_writer.h"

#include <algorithm>
#include <nlohmann/json.hpp>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <limits>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace {

struct Record {
    std::size_t line_number;
    std::vector<std::string> fields;
};

struct DemandComponent {
    double base_m3_per_hour;
    std::string pattern_id;
};

struct ChemicalSourceDefinition {
    EpanetChemicalSourceType type = EpanetChemicalSourceType::None;
    double strength_si = 0.0;
    std::string pattern_id;
};

struct TankState {
    std::string id;
    double level_m;
    double min_level_m;
    double max_level_m;
    double area_m2;
    double min_volume_m3;
    std::vector<std::pair<double, double> > volume_curve;
    Agelem *boundary;
};

struct ReservoirState {
    std::string id;
    double base_head_m;
    std::string pattern_id;
    Agelem *boundary;
};

enum class ControlAction {
    Open,
    Closed,
    Active,
    Setting
};

enum class ControlTrigger {
    NodeAbove,
    NodeBelow,
    ElapsedTime,
    ClockTime
};

struct SimpleControl {
    std::string link_id;
    ControlAction action;
    double setting;
    ControlTrigger trigger;
    std::string node_id;
    double threshold_si;
    long long event_time_s;
    std::size_t line_number;
};

enum class RuleLogic { And, Or };
enum class RuleRelation { Equal, NotEqual, Less, LessEqual, Greater, GreaterEqual };
enum class RuleVariable {
    Demand, Head, Pressure, Level, FillTime, DrainTime,
    Flow, Status, Setting, Time, ClockTime
};
enum class RuleStatus { Open, Closed, Active };

struct RulePremise {
    RuleLogic logic;
    std::string object;
    std::string id;
    RuleVariable variable;
    RuleRelation relation;
    double value;
    double tolerance;
    RuleStatus status;
    bool status_value;
    std::size_t line_number;
};

struct RuleAction {
    std::string link_id;
    ControlAction action;
    double setting;
    std::size_t line_number;
};

struct EpanetRule {
    std::string id;
    std::vector<RulePremise> premises;
    std::vector<RuleAction> then_actions;
    std::vector<RuleAction> else_actions;
    double priority = 0.0;
};

class EpanetRuleEngine {
public:
    using NumericLookup = std::function<bool(const RulePremise &, double &)>;
    using StatusLookup = std::function<bool(const RulePremise &, RuleStatus &)>;

    void add(EpanetRule rule) { rules_.push_back(std::move(rule)); }
    bool empty() const { return rules_.empty(); }
    std::size_t size() const { return rules_.size(); }

    std::vector<RuleAction> select_actions(const NumericLookup &numeric_lookup,
                                           const StatusLookup &status_lookup,
                                           long long interval_start_s,
                                           long long time_s,
                                           long long start_clock_s) const {
        struct Selected { RuleAction action; double priority; };
        std::map<std::string, Selected> selected;
        for (const EpanetRule &rule : rules_) {
            const bool condition = evaluate_rule(
                rule, numeric_lookup, status_lookup,
                interval_start_s, time_s, start_clock_s);
            const std::vector<RuleAction> &actions = condition
                ? rule.then_actions : rule.else_actions;
            for (const RuleAction &action : actions) {
                const auto existing = selected.find(action.link_id);
                if (existing == selected.end())
                    selected.emplace(action.link_id, Selected{action, rule.priority});
                else if (rule.priority > existing->second.priority)
                    existing->second = Selected{action, rule.priority};
            }
        }
        std::vector<RuleAction> result;
        for (const auto &entry : selected)
            result.push_back(entry.second.action);
        return result;
    }

private:
    std::vector<EpanetRule> rules_;

    // Match EPANET 2.2 checkvalue(): its relational operators use a
    // tolerance band in input units (already converted by the parser).
    static bool compare_numeric(double actual, RuleRelation relation, double expected,
                                double tolerance) {
        switch (relation) {
        case RuleRelation::Equal: return std::abs(actual - expected) <= tolerance;
        case RuleRelation::NotEqual: return std::abs(actual - expected) >= tolerance;
        case RuleRelation::Less: return actual <= expected + tolerance;
        case RuleRelation::LessEqual: return actual <= expected - tolerance;
        case RuleRelation::Greater: return actual >= expected - tolerance;
        case RuleRelation::GreaterEqual: return actual >= expected + tolerance;
        }
        return false;
    }

    static bool time_compare(const RulePremise &premise,
                             long long interval_start_s, long long time_s,
                             long long start_clock_s) {
        long long first = interval_start_s;
        long long last = time_s;
        const long long expected = static_cast<long long>(std::llround(premise.value));
        if (premise.variable == RuleVariable::ClockTime) {
            const long long day = 24 * 3600;
            first = (first + start_clock_s) % day;
            last = (last + start_clock_s) % day;
        }
        if (premise.relation == RuleRelation::Equal ||
            premise.relation == RuleRelation::NotEqual) {
            const bool crossed = last < first
                ? expected >= first || expected <= last
                : expected >= first && expected <= last;
            return premise.relation == RuleRelation::Equal ? crossed : !crossed;
        }
        // Time predicates retain exact temporal ordering, without the
        // numerical tolerance band used for hydraulic quantities.
        switch (premise.relation) {
        case RuleRelation::Less: return last < expected;
        case RuleRelation::LessEqual: return last <= expected;
        case RuleRelation::Greater: return last > expected;
        case RuleRelation::GreaterEqual: return last >= expected;
        default: return false;
        }
    }

    static bool evaluate_premise(const RulePremise &premise,
                                 const NumericLookup &numeric_lookup,
                                 const StatusLookup &status_lookup,
                                 long long interval_start_s, long long time_s,
                                 long long start_clock_s) {
        if (premise.variable == RuleVariable::Time ||
            premise.variable == RuleVariable::ClockTime)
            return time_compare(premise, interval_start_s, time_s, start_clock_s);
        if (premise.status_value) {
            RuleStatus actual = RuleStatus::Closed;
            if (!status_lookup(premise, actual))
                return false;
            const bool equal = actual == premise.status;
            return premise.relation == RuleRelation::NotEqual ? !equal : equal;
        }
        double actual = 0.0;
        return numeric_lookup(premise, actual) &&
               compare_numeric(actual, premise.relation, premise.value, premise.tolerance);
    }

    static bool evaluate_rule(const EpanetRule &rule,
                              const NumericLookup &numeric_lookup,
                              const StatusLookup &status_lookup,
                              long long interval_start_s, long long time_s,
                              long long start_clock_s) {
        bool result = true;
        for (const RulePremise &premise : rule.premises) {
            if (premise.logic == RuleLogic::Or) {
                if (!result)
                    result = evaluate_premise(premise, numeric_lookup, status_lookup,
                                              interval_start_s, time_s, start_clock_s);
            } else {
                if (!result)
                    return false;
                result = evaluate_premise(premise, numeric_lookup, status_lookup,
                                          interval_start_s, time_s, start_clock_s);
            }
        }
        return result;
    }
};

std::string trim(const std::string &value) {
    const std::string whitespace = " \t\r\n";
    const std::size_t begin = value.find_first_not_of(whitespace);
    if (begin == std::string::npos)
        return "";
    const std::size_t end = value.find_last_not_of(whitespace);
    return value.substr(begin, end - begin + 1);
}

std::string upper(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return value;
}

std::vector<std::string> split_fields(const std::string &line) {
    std::istringstream input(line);
    std::vector<std::string> result;
    std::string field;
    while (input >> field)
        result.push_back(field);
    return result;
}

double parse_number(const std::string &value, const std::string &context) {
    char *end = nullptr;
    const double result = std::strtod(value.c_str(), &end);
    if (end == value.c_str() || *end != '\0')
        throw std::runtime_error("Invalid number '" + value + "' in " + context + ".");
    return result;
}

long long parse_time_seconds(const std::string &value) {
    if (value.find(':') == std::string::npos)
        return static_cast<long long>(std::llround(parse_number(value, "[TIMES]") * 3600.0));

    std::vector<std::string> components;
    std::size_t begin = 0;
    while (begin <= value.size()) {
        const std::size_t separator = value.find(':', begin);
        components.push_back(value.substr(
            begin, separator == std::string::npos ? std::string::npos : separator - begin));
        if (separator == std::string::npos)
            break;
        begin = separator + 1;
    }
    if (components.size() == 4 && components[3] == "00") {
        diagnostics::warning("INPUT.LEGACY_TIME", "Time value '" + value +
            "': redundant trailing zero field ignored, matching EPANET's first three time fields.");
        components.resize(3);
    }
    if (components.size() < 2 || components.size() > 3 ||
        components[0].empty() || components[1].empty() ||
        (components.size() == 3 && components[2].empty()))
        throw std::runtime_error("Invalid time value '" + value + "' in [TIMES].");

    const double hours = parse_number(components[0], "[TIMES]");
    const double minutes = parse_number(components[1], "[TIMES]");
    const double seconds = components.size() == 3
        ? parse_number(components[2], "[TIMES]") : 0.0;
    if (hours < 0.0 || minutes < 0.0 || minutes >= 60.0 ||
        seconds < 0.0 || seconds >= 60.0)
        throw std::runtime_error("Invalid time value '" + value + "' in [TIMES].");
    return static_cast<long long>(std::llround(
        hours * 3600.0 + minutes * 60.0 + seconds));
}

long long parse_duration_seconds(const std::vector<std::string> &fields,
                                 std::size_t value_index,
                                 const std::string &context) {
    if (value_index >= fields.size())
        throw std::runtime_error("Missing time value in " + context + ".");
    if (fields[value_index].find(':') != std::string::npos)
        return parse_time_seconds(fields[value_index]);
    double multiplier = 3600.0;
    if (value_index + 1 < fields.size()) {
        const std::string unit = upper(fields[value_index + 1]);
        if (unit == "SEC" || unit == "SECOND" || unit == "SECONDS") multiplier = 1.0;
        else if (unit == "MIN" || unit == "MINUTE" || unit == "MINUTES") multiplier = 60.0;
        else if (unit == "HOUR" || unit == "HOURS") multiplier = 3600.0;
        else if (unit == "DAY" || unit == "DAYS") multiplier = 86400.0;
    }
    return static_cast<long long>(std::llround(
        parse_number(fields[value_index], context) * multiplier));
}

long long parse_clock_seconds(const std::vector<std::string> &fields,
                              std::size_t value_index,
                              const std::string &context) {
    if (value_index >= fields.size())
        throw std::runtime_error("Missing clock time in " + context + ".");
    long long seconds = parse_time_seconds(fields[value_index]);
    if (value_index + 1 < fields.size()) {
        const std::string suffix = upper(fields[value_index + 1]);
        if (suffix == "AM" || suffix == "PM") {
            const long long minutes_and_seconds = seconds % 3600;
            long long hour = seconds / 3600;
            // WNTR writes midnight as 00:00:00 AM. Although the canonical
            // 12-hour spelling is 12:00 AM, accepting zero-hour AM makes the
            // reader interoperable without changing the represented time.
            if (hour == 0 && suffix == "AM")
                return minutes_and_seconds;
            if (hour < 1 || hour > 12)
                throw std::runtime_error("Invalid 12-hour clock value in " + context + ".");
            if (hour == 12)
                hour = 0;
            if (suffix == "PM")
                hour += 12;
            seconds = hour * 3600 + minutes_and_seconds;
        }
    }
    if (seconds < 0 || seconds >= 24 * 3600)
        throw std::runtime_error("Clock time must be within one day in " + context + ".");
    return seconds;
}

bool us_units(const std::string &flow_units) {
    const std::string unit = upper(flow_units);
    return unit == "CFS" || unit == "GPM" || unit == "MGD" ||
           unit == "IMGD" || unit == "AFD";
}

double flow_to_m3_per_hour(double value, const std::string &unit) {
    const std::string normalized = upper(unit);
    if (normalized == "CFS") return value * 101.9406477312;
    if (normalized == "GPM") return value * 0.22712470704;
    if (normalized == "MGD") return value * 157.725491;
    if (normalized == "IMGD") return value * 189.420142;
    if (normalized == "AFD") return value * 51.3950766;
    if (normalized == "LPS") return value * 3.6;
    if (normalized == "LPM") return value * 0.06;
    if (normalized == "MLD") return value * 41.6666666667;
    if (normalized == "CMH") return value;
    if (normalized == "CMD") return value / 24.0;
    return value * 3.6;
}

double length_to_metres(double value, bool is_us) {
    return is_us ? value * 0.3048 : value;
}

double diameter_to_metres(double value, bool is_us) {
    return is_us ? value * 0.3048 : value;
}

double volume_to_m3(double value, bool is_us) {
    return is_us ? value * 0.028316846592 : value;
}

double interpolate_curve(const std::vector<std::pair<double, double> > &points,
                         double x) {
    if (points.size() < 2)
        throw std::runtime_error("A tank volume curve requires at least two points.");
    auto upper_point = std::upper_bound(
        points.begin(), points.end(), x,
        [](double value, const std::pair<double, double> &point) {
            return value < point.first;
        });
    if (upper_point == points.begin())
        upper_point = points.begin() + 1;
    else if (upper_point == points.end())
        upper_point = points.end() - 1;
    const auto lower_point = upper_point - 1;
    const double fraction = (x - lower_point->first) /
        (upper_point->first - lower_point->first);
    return lower_point->second + fraction *
        (upper_point->second - lower_point->second);
}

double tank_volume_at_level(const TankState &tank, double level_m) {
    if (!tank.volume_curve.empty())
        return interpolate_curve(tank.volume_curve, level_m);
    const double minimum = tank.min_volume_m3 > 0.0 ? tank.min_volume_m3 : tank.area_m2 * tank.min_level_m;
    return minimum + tank.area_m2 * (level_m - tank.min_level_m);
}

double tank_level_at_volume(const TankState &tank, double volume_m3) {
    if (tank.volume_curve.empty())
        return tank.min_level_m +
            (volume_m3 - (tank.min_volume_m3 > 0.0 ? tank.min_volume_m3 : tank.area_m2 * tank.min_level_m)) / tank.area_m2;
    auto upper_point = std::upper_bound(
        tank.volume_curve.begin(), tank.volume_curve.end(), volume_m3,
        [](double value, const std::pair<double, double> &point) {
            return value < point.second;
        });
    if (upper_point == tank.volume_curve.begin())
        upper_point = tank.volume_curve.begin() + 1;
    else if (upper_point == tank.volume_curve.end())
        upper_point = tank.volume_curve.end() - 1;
    const auto lower_point = upper_point - 1;
    const double fraction = (volume_m3 - lower_point->second) /
        (upper_point->second - lower_point->second);
    return lower_point->first + fraction *
        (upper_point->first - lower_point->first);
}

double projected_tank_level(const TankState &tank, double elapsed_s) {
    const double q = tank.boundary->Get_Q();
    double volume = tank_volume_at_level(tank, tank.level_m) + q * elapsed_s;
    const double minimum = tank_volume_at_level(tank, tank.min_level_m);
    const double maximum = tank_volume_at_level(tank, tank.max_level_m);
    // EPANET tanklevels(): allow one second of flow at a rounded event.
    if (volume + q >= maximum) volume = maximum;
    else if (volume - q <= minimum) volume = minimum;
    return tank_level_at_volume(tank, volume);
}

std::string csv(const std::string &value) {
    if (value.find_first_of(",\"\r\n") == std::string::npos)
        return value;
    std::string escaped = "\"";
    for (char character : value) {
        escaped += character;
        if (character == '"')
            escaped += '"';
    }
    escaped += '"';
    return escaped;
}

class SimulationModel {
public:
    explicit SimulationModel(const std::string &filename, const std::string &requested = "", const nlohmann::json &control = nlohmann::json::object())
        : filename_(filename), flow_units_("LPS"), demand_multiplier_(1.0),
          pressure_units_(""), specific_gravity_(1.0), start_clock_s_(0),
          duration_s_(0), hydraulic_step_s_(3600), pattern_step_s_(3600),
          pattern_start_s_(0), report_step_s_(3600), report_start_s_(0),
          rule_step_s_(0), quality_timestep_s_(300), quality_age_(false),
          quality_chemical_(false), chemical_units_("mg/L"),
          bulk_order_(1.0), wall_order_(1.0),
          global_bulk_per_s_(0.0), global_wall_mps_(0.0) {
        parse_file();
        parse_options();
        control_ = control;
        if (control_.value("case_type", "") == "tracer") trace_node_ = control_.at("source_node").get<std::string>();
        if (!requested.empty()) {
            const auto mode = upper(requested);
            if (mode != "HYDRAULICS" && mode != "TRACER" && mode != "TRACE" && mode != "AGE" && mode != "CHEMICAL" && mode != "CHLORINE" && mode != "BOTH")
                throw diagnostics::Error("QUALITY.MODE", "Unknown quality mode: " + requested, diagnostics::input_error);
            quality_age_ = mode == "AGE" || mode == "BOTH";
            quality_chemical_ = mode != "AGE" && mode != "HYDRAULICS";
            tracer_ = mode == "TRACER" || mode == "TRACE";
            if (mode != "TRACE") trace_node_.clear();
            if (mode == "TRACE" && trace_node_.empty())
                throw diagnostics::Error("QUALITY.TRACE_NODE", "TRACE requires [OPTIONS] QUALITY TRACE <node>.", diagnostics::input_error);
        }
        if (tracer_) quality_definition_ = quality::Definition::tracer(!trace_node_.empty());
        else if (quality_age_ && !quality_chemical_) quality_definition_ = quality::Definition::water_age();
        parse_times();
        input_duration_s_ = duration_s_;
        if (!control_.empty() && control_.at("mode") == "eps") {
            duration_s_ = control_.at("tmax_s").get<long long>();
            quality_timestep_s_ = report_step_s_ = control_.at("dt_s").get<long long>();
            report_start_s_ = 0;
        }
        parse_patterns();
        if (default_pattern_.empty() && patterns_.count("1")) default_pattern_ = "1";
        parse_demands();
        parse_quality();
        parse_boundaries();
        parse_controls();
        parse_rules();
        parse_status();
        if (tracer_) {
            global_bulk_per_s_ = global_wall_mps_ = 0.0;
            pipe_bulk_per_s_.clear(); pipe_wall_mps_.clear(); tank_bulk_per_s_.clear();
            bulk_order_ = wall_order_ = 1.0;
            if (!trace_node_.empty()) {
                initial_quality_kgm3_.clear(); chemical_sources_.clear();
                initial_quality_kgm3_[trace_node_] = 1.0;
            }
        }
        if (!control_.empty()) {
            if (quality_age_) initial_age_s_.clear(); // schema 3 starts with fresh water
            if (tracer_) {
                quality_definition_.id = "tracer";
                quality_definition_.quantities = {{"source_percentage", "%"}};
            }
            if (control_.at("case_type") == "chlorine") {
                quality_definition_.id = "chlorine_first_order";
                chemical_name_ = "Chlorine";
                chemical_units_ = "mg/L"; // imported values are already converted to SI
                global_bulk_per_s_ = control_.at("bulk_decay_per_day").get<double>() / 86400.0;
                global_wall_mps_ = control_.at("wall_decay_m_per_day").get<double>() / 86400.0;
                pipe_bulk_per_s_.clear(); pipe_wall_mps_.clear(); tank_bulk_per_s_.clear();
                bulk_order_ = wall_order_ = 1.0;
                if (control_.contains("initial_concentration_mg_l")) {
                    const double initial = control_.at("initial_concentration_mg_l").get<double>() * 0.001;
                    initial_quality_kgm3_.clear();
                    for (const auto &section : {"JUNCTIONS", "RESERVOIRS", "TANKS"})
                        for (const auto &record : records(section)) if (!record.fields.empty()) initial_quality_kgm3_[record.fields[0]] = initial;
                }
                if (control_.contains("sources")) {
                    chemical_sources_.clear();
                    for (const auto &source : control_.at("sources")) {
                        ChemicalSourceDefinition definition;
                        const auto type = source.at("type").get<std::string>();
                        definition.type = type == "CONCEN" ? EpanetChemicalSourceType::Concentration :
                            type == "MASS" ? EpanetChemicalSourceType::Mass :
                            type == "FLOWPACED" ? EpanetChemicalSourceType::FlowPaced : EpanetChemicalSourceType::Setpoint;
                        definition.strength_si = source.at("strength").get<double>() * (type == "MASS" ? 1e-6 / 60.0 : 0.001);
                        definition.pattern_id = source.value("pattern_id", "");
                        chemical_sources_[source.at("node_id").get<std::string>()] = definition;
                    }
                }
            }
        }
    }

    const std::vector<std::string> &input_warnings() const { return warnings_; }

    bool solve_initial(Staci &system) {
        std::map<std::string, Csomopont *> nodes;
        std::map<std::string, Agelem *> links;
        for (auto *node : system.cspok) nodes[node->Get_nev()] = node;
        for (auto *link : system.agelemek) links[link->Get_nev()] = link;
        std::vector<ReservoirState> reservoirs;
        for (auto reservoir : reservoir_definitions_) {
            const auto found = links.find("EPANET_RESERVOIR_" + reservoir.id);
            if (found != links.end()) { reservoir.boundary = found->second; reservoirs.push_back(reservoir); }
        }
        std::vector<TankState> tanks;
        for (auto tank : tank_definitions_) {
            const auto found = links.find("EPANET_TANK_" + tank.id);
            if (found != links.end()) {
                tank.boundary = found->second;
                if (tank.boundary) tanks.push_back(tank);
            }
        }
        apply_demands(nodes, 0); apply_reservoir_heads(reservoirs, 0);
        apply_pump_speeds(links, 0); apply_time_controls(links, 0);
        // A conservative connectivity audit: undirected reachability ignores
        // one-way restrictions, so a missing path proves unavailable supply.
        // A tank at minimum level can transmit supplied water but cannot be
        // counted as an independent source of usable stored water.
        std::map<std::string, std::vector<std::string>> adjacency;
        for (const auto &item : links) {
            auto *link = item.second;
            if (link->Get_Csp_db() != 2 || !link->Is_enabled()) continue;
            auto *pump = dynamic_cast<EpanetPumpConfigurable *>(link);
            if (pump && pump->GetOperatingSpeed() <= 0.0) continue;
            adjacency[link->Get_Cspe_Nev()].push_back(link->Get_Cspv_Nev());
            adjacency[link->Get_Cspv_Nev()].push_back(link->Get_Cspe_Nev());
        }
        std::vector<std::string> reachable;
        std::set<std::string> visited;
        for (const auto &reservoir : reservoirs)
            if (reservoir.boundary->Is_enabled() && visited.insert(reservoir.id).second)
                reachable.push_back(reservoir.id);
        for (const auto &tank : tanks)
            if (tank.boundary->Is_enabled() && tank.level_m > tank.min_level_m + 1e-10
                && visited.insert(tank.id).second) reachable.push_back(tank.id);
        // Negative prescribed demands are external water injections.
        for (const auto &item : nodes)
            if (item.second->Get_fogy() < 0.0 && visited.insert(item.first).second)
                reachable.push_back(item.first);
        for (std::size_t i = 0; i < reachable.size(); ++i)
            for (const auto &next : adjacency[reachable[i]])
                if (visited.insert(next).second) reachable.push_back(next);
        double unserved_mass_demand = 0.0;
        std::size_t unserved_nodes = 0;
        std::string first_unserved;
        for (const auto &item : nodes)
            if (item.second->Get_fogy() > 0.0 && !visited.count(item.first)) {
                unserved_mass_demand += item.second->Get_fogy();
                if (++unserved_nodes == 1) first_unserved = item.first;
            }
        if (unserved_nodes) {
            std::ostringstream message;
            message << "Network '" << filename_ << "' at t=0: " << unserved_nodes
                    << " nodes with positive demand (" << unserved_mass_demand
                    << " kg/s total; first node '" << first_unserved
                    << "') have no path to a reservoir, a tank with usable stored water or a prescribed inflow. "
                    << "Closed links and zero-speed pumps are excluded; tanks at their minimum level cannot supply water. "
                    << "Check pump speed patterns, initial tank levels and source connectivity. "
                    << "Initial guesses or relaxation cannot replace the missing supply.";
            diagnostics::warning("EPANET.NO_AVAILABLE_SUPPLY", message.str());
        }
        system.ini();
        bool converged = system.solve_system();
        for (std::size_t i = 0; i <= controls_.size(); ++i) {
            if (!apply_node_controls(links, nodes, tanks)) break;
            converged = system.solve_system();
        }
        bool constrained = false;
        for (auto &tank : tanks) {
            const double flow = tank.boundary->Get_Q();
            if ((tank.level_m <= tank.min_level_m + 1e-10 && flow < 0) ||
                (tank.level_m >= tank.max_level_m - 1e-10 && flow > 0)) {
                // Keep tank head fixed; close only links that would drain/fill
                // beyond its limit. Disabling the boundary lets its node float.
                for (const auto &item : links) {
                    auto *link = item.second;
                    if (link->Get_Csp_db() != 2) continue;
                    const double signed_outflow = link->Get_Cspe_Nev() == tank.id ? link->Get_Q() :
                        (link->Get_Cspv_Nev() == tank.id ? -link->Get_Q() : 0.0);
                    if ((tank.level_m <= tank.min_level_m + 1e-10 && signed_outflow > 0) ||
                        (tank.level_m >= tank.max_level_m - 1e-10 && signed_outflow < 0)) {
                        link->Set_enabled(false); constrained = true;
                    }
                }
            }
        }
        if (constrained) converged = system.solve_system();
        return converged;
    }

    void run(Staci &system, const std::string &prefix) {
        if (duration_s_ < 0 || hydraulic_step_s_ <= 0 || pattern_step_s_ <= 0 ||
            report_step_s_ <= 0)
            throw std::runtime_error("EPANET duration and time steps must be positive.");

        std::map<std::string, Csomopont *> nodes;
        for (Csomopont *node : system.cspok)
            nodes[node->Get_nev()] = node;
        validate_tracer(nodes);
        std::map<std::string, Agelem *> links;
        for (Agelem *link : system.agelemek)
            links[link->Get_nev()] = link;

        std::vector<TankState> tanks;
        for (TankState tank : tank_definitions_) {
            const std::string boundary_id = "EPANET_TANK_" + tank.id;
            const auto boundary = links.find(boundary_id);
            if (boundary == links.end()) {
                warn("TANKS", tank.id, 0, "Imported STACI tank boundary was not found.");
                continue;
            }
            tank.boundary = boundary->second;
            tanks.push_back(tank);
        }

        std::vector<ReservoirState> reservoirs;
        for (ReservoirState reservoir : reservoir_definitions_) {
            const std::string boundary_id = "EPANET_RESERVOIR_" + reservoir.id;
            const auto boundary = links.find(boundary_id);
            if (boundary == links.end()) {
                warn("RESERVOIRS", reservoir.id, 0,
                     "Imported STACI reservoir boundary was not found.");
                continue;
            }
            reservoir.boundary = boundary->second;
            reservoirs.push_back(reservoir);
        }

        for (const auto &status : initial_status_) {
            const auto link = links.find(status.first);
            if (link == links.end())
                continue;
            auto *valve = dynamic_cast<JelleggorbesFojtas *>(link->second);
            if (valve != nullptr) {
                if (status.second == RuleStatus::Active)
                    valve->SetEpanetTcvStatus(EpanetTcvStatus::Active);
                else if (status.second == RuleStatus::Open)
                    valve->SetEpanetTcvStatus(EpanetTcvStatus::Open);
                else
                    valve->SetEpanetTcvStatus(EpanetTcvStatus::Closed);
            } else {
                link->second->Set_enabled(status.second != RuleStatus::Closed);
            }
        }
        for (const auto &setting : initial_settings_) {
            const auto link = links.find(setting.first);
            if (link == links.end())
                continue;
            auto *pump = dynamic_cast<EpanetPumpConfigurable *>(link->second);
            auto *valve = dynamic_cast<JelleggorbesFojtas *>(link->second);
            if (pump != nullptr) {
                pump->SetOperatingSpeed(setting.second);
                // parse_status preserves the last pump action in input order.
                const auto status = initial_status_.find(setting.first);
                link->second->Set_enabled(status == initial_status_.end()
                    ? setting.second > 0.0 : status->second != RuleStatus::Closed);
            } else if (valve != nullptr)
                valve->SetEpanetTcvSetting(setting.second);
        }

        std::vector<EpsNodeInfo> result_nodes;
        std::map<std::string, std::uint32_t> node_indices;
        std::map<std::string, std::string> node_types;
        std::map<std::string, double> node_elevations;
        std::map<std::string, std::pair<double, double> > coordinates;
        for (const Record &record : sections_["JUNCTIONS"])
            if (record.fields.size() >= 2) {
                node_types[record.fields[0]] = "JUNCTION";
                node_elevations[record.fields[0]] = length_to_metres(
                    parse_number(record.fields[1], "[JUNCTIONS] elevation"), us_units(flow_units_));
            }
        for (const Record &record : sections_["RESERVOIRS"])
            if (!record.fields.empty()) {
                node_types[record.fields[0]] = "RESERVOIR";
                node_elevations[record.fields[0]] = 0.0;
            }
        for (const Record &record : sections_["TANKS"])
            if (record.fields.size() >= 2) {
                node_types[record.fields[0]] = "TANK";
                node_elevations[record.fields[0]] = length_to_metres(
                    parse_number(record.fields[1], "[TANKS] elevation"), us_units(flow_units_));
            }
        for (const Record &record : sections_["COORDINATES"])
            if (record.fields.size() >= 3)
                coordinates[record.fields[0]] = std::make_pair(
                    length_to_metres(parse_number(record.fields[1], "[COORDINATES] x"),
                                     us_units(flow_units_)),
                    length_to_metres(parse_number(record.fields[2], "[COORDINATES] y"),
                                     us_units(flow_units_)));
        const double missing = std::numeric_limits<double>::quiet_NaN();
        for (std::size_t index = 0; index < system.cspok.size(); ++index) {
            Csomopont *node = system.cspok[index];
            const std::string id = node->Get_nev();
            node_indices[id] = static_cast<std::uint32_t>(index);
            const auto type = node_types.find(id);
            const auto elevation = node_elevations.find(id);
            const auto coordinate = coordinates.find(id);
            result_nodes.push_back(EpsNodeInfo{
                id,
                type == node_types.end() ? "JUNCTION" : type->second,
                elevation == node_elevations.end() ? node->Get_h() : elevation->second,
                coordinate == coordinates.end() ? missing : coordinate->second.first,
                coordinate == coordinates.end() ? missing : coordinate->second.second});
        }

        std::vector<Agelem *> result_link_objects;
        std::vector<EpsLinkInfo> result_links;
        for (Agelem *link : system.agelemek) {
            if (link->Get_nev().rfind("EPANET_TANK_", 0) == 0 ||
                link->Get_nev().rfind("EPANET_RESERVOIR_", 0) == 0)
                continue;
            const auto from = node_indices.find(link->Get_Cspe_Nev());
            const auto to = node_indices.find(link->Get_Cspv_Nev());
            if (from == node_indices.end() || to == node_indices.end())
                continue;
            const bool pipe = link->GetType() == "Cso";
            const bool tcv = dynamic_cast<JelleggorbesFojtas*>(link) != nullptr;
            std::string output_type = upper(std::string(link->GetType()));
            if (pipe)
                output_type = "PIPE";
            else if (is_pump(link))
                output_type = "PUMP";
            else if (tcv)
                output_type = "VALVE";
            result_link_objects.push_back(link);
            result_links.push_back(EpsLinkInfo{
                link->Get_nev(), output_type, from->second, to->second,
                pipe ? link->Get_dprop("length") : missing,
                pipe ? link->Get_dprop("diameter")
                     : (tcv ? std::sqrt(4.0 * link->Get_Aref() /
                                       3.14159265358979323846) : missing)});
        }

        std::vector<EpsTankInfo> result_tanks;
        for (const TankState &tank : tanks) {
            const auto node = node_indices.find(tank.id);
            if (node != node_indices.end())
                result_tanks.push_back(EpsTankInfo{
                    tank.id, node->second, tank.min_level_m, tank.max_level_m,
                    std::sqrt(4.0 * tank.area_m2 / 3.14159265358979323846)});
        }

        std::unique_ptr<quality::Transport> water_age;
        if (quality_age_) {
            for (const auto &record : records("MIXING"))
                if (record.fields.size() > 1 && upper(record.fields[1]) != "MIXED")
                    throw diagnostics::Error("QUALITY.AGE_MIXING", "Water age supports MIXED tank storage only.", diagnostics::input_error);
            std::vector<EpanetChemicalNode> age_nodes;
            for (const auto &node : result_nodes) {
                const auto initial = initial_age_s_.find(node.id);
                age_nodes.push_back({initial == initial_age_s_.end() ? 0.0 : initial->second,
                                     node.type == "RESERVOIR"});
            }
            for (const auto &tank : tanks)
                age_nodes.at(node_indices.at(tank.id)).tank_volume_m3 = tank_volume_at_level(tank, tank.level_m);
            std::vector<EpanetChemicalLink> age_links;
            for (const auto &link : result_links) {
                const double volume = link.type == "PIPE" ?
                    3.14159265358979323846 * link.diameter_m * link.diameter_m * link.length_m / 4.0 : 0.0;
                age_links.push_back({link.from_node, link.to_node, volume, 0.0,
                                    age_nodes.at(link.to_node).initial_concentration_kgm3});
            }
            water_age = std::make_unique<quality::Transport>(quality::Definition::water_age(),
                std::move(age_nodes), std::move(age_links), static_cast<double>(quality_timestep_s_), 1e-9);
        }

        std::unique_ptr<quality::Transport> chemical;
        if (quality_chemical_) {
        for (const auto &record : records("MIXING"))
            if (quality_chemical_ && record.fields.size() > 1 && upper(record.fields[1]) != "MIXED")
                throw diagnostics::Error("EPANET.QUALITY_MIXING", "Tank '" + record.fields[0] +
                    "': chemical EPS currently supports MIXED storage; requested " + record.fields[1] +
                    " requires a different tank mixing model.", diagnostics::input_error);
            for (const auto &record : records("REACTIONS")) {
                if (tracer_ || !control_.empty()) continue;
                if (record.fields.size() < 3) continue;
                const auto option = upper(record.fields[0]);
                const double value = parse_number(record.fields[2], "reaction option");
                if ((option == "ORDER" && value != 1.0) ||
                    ((option == "LIMITING" || option == "ROUGHNESS") && value != 0.0))
                    throw diagnostics::Error("EPANET.QUALITY_REACTION", "Chemical EPS supports first-order reactions without limiting potential or roughness correlation. Unsupported [REACTIONS] option at line " + std::to_string(record.line_number) + ".");
            }
            std::vector<EpanetChemicalNode> chemical_nodes;
            chemical_nodes.reserve(result_nodes.size());
            for (const EpsNodeInfo &node : result_nodes) {
                const auto initial = initial_quality_kgm3_.find(node.id);
                chemical_nodes.push_back(EpanetChemicalNode{
                    initial == initial_quality_kgm3_.end() ? 0.0 : initial->second,
                    node.type == "RESERVOIR"});
            }
            for (const auto &tank : tanks) {
                auto &node = chemical_nodes.at(node_indices.at(tank.id));
                node.tank_volume_m3 = tank_volume_at_level(tank, tank.level_m);
                const auto coefficient = tank_bulk_per_s_.find(tank.id);
                node.tank_reaction_per_s = coefficient == tank_bulk_per_s_.end()
                    ? global_bulk_per_s_ : coefficient->second;
            }
            double concentration_tolerance = concentration_to_si(0.01);
            double viscosity = 1.1e-5 * 0.3048 * 0.3048;
            double diffusivity = 1.3e-8 * 0.3048 * 0.3048;
            for (const auto &record : records("OPTIONS")) {
                if (record.fields.size() < 2) continue;
                if (upper(record.fields[0]) == "TOLERANCE")
                    concentration_tolerance = concentration_to_si(parse_number(record.fields[1], "quality tolerance"));
                if (upper(record.fields[0]) == "VISCOSITY")
                    viscosity *= parse_number(record.fields[1], "viscosity");
                if (upper(record.fields[0]) == "DIFFUSIVITY")
                    diffusivity *= parse_number(record.fields[1], "diffusivity");
            }
            // First-order gradients must not be collapsed into a mixed pipe
            // by the legacy EPANET concentration-merging tolerance.
            if (!control_.empty() && quality_definition_.id == "chlorine_first_order") concentration_tolerance = 1e-12;
            if (!(viscosity > 0.0) || diffusivity < 0.0 || concentration_tolerance < 0.0)
                throw diagnostics::Error("EPANET.QUALITY_OPTIONS", "Viscosity must be positive; diffusivity and quality tolerance must be non-negative.");
            std::vector<EpanetChemicalLink> chemical_links;
            chemical_links.reserve(result_links.size());
            for (const EpsLinkInfo &link : result_links) {
                double volume = 0.0;
                double reaction = 0.0;
                double wall_mps = 0.0;
                if (link.type == "PIPE" && std::isfinite(link.length_m) &&
                    std::isfinite(link.diameter_m) && link.length_m > 0.0 &&
                    link.diameter_m > 0.0) {
                    const double area = 3.14159265358979323846 *
                        link.diameter_m * link.diameter_m / 4.0;
                    volume = area * link.length_m;
                    const auto bulk = pipe_bulk_per_s_.find(link.id);
                    const auto wall = pipe_wall_mps_.find(link.id);
                    reaction = bulk == pipe_bulk_per_s_.end()
                        ? global_bulk_per_s_ : bulk->second;
                    wall_mps = wall == pipe_wall_mps_.end()
                        ? global_wall_mps_ : wall->second;

                }
                const double to = trace_node_.empty()
                    ? chemical_nodes[link.to_node].initial_concentration_kgm3 : 0.0;
                chemical_links.push_back(EpanetChemicalLink{
                    link.from_node, link.to_node, volume, reaction,
                    to, link.diameter_m, link.length_m, wall_mps, viscosity, diffusivity});
            }
            if (!trace_node_.empty()) {
                if (!node_indices.count(trace_node_))
                    throw diagnostics::Error("QUALITY.TRACE_NODE", "Unknown trace node: " + trace_node_, diagnostics::input_error);
                chemical_nodes.at(node_indices.at(trace_node_)).trace_origin = true;
            }
            chemical = std::make_unique<quality::Transport>(
                quality_definition_, std::move(chemical_nodes), std::move(chemical_links),
                static_cast<double>(quality_timestep_s_), concentration_tolerance);

        }

        std::ofstream quality_output;
        if (tracer_ || quality_age_ || (quality_chemical_ && !control_.empty())) {
            quality_output.open(prefix + "-quality.jsonl");
            if (!quality_output) throw std::runtime_error("Cannot create quality results.");
            write_quality_metadata(quality_output, "eps");
        }
        std::ofstream node_output((prefix + "-nodes.csv").c_str(), std::ios::trunc);
        std::ofstream link_output((prefix + "-links.csv").c_str(), std::ios::trunc);
        std::ofstream tank_output((prefix + "-tanks.csv").c_str(), std::ios::trunc);
        std::ofstream summary_output((prefix + "-summary.csv").c_str(), std::ios::trunc);
        if (!node_output || !link_output || !tank_output || !summary_output)
            throw std::runtime_error("Cannot create EPS CSV output files with prefix: " + prefix);

        node_output << "time_seconds,node_id,elevation_m,pressure_head_m,total_head_m,demand_m3s,converged,water_age_s," << (tracer_ ? (!trace_node_.empty() ? (control_.empty() ? "origin_fraction" : "source_percentage") : "tracer_kgm3") : "chlorine_kgm3") << "\n";
        link_output << "time_seconds,link_id,type,node_from,node_to,flow_m3s,velocity_mps,headloss_m,status,converged,water_age_s," << (tracer_ ? (!trace_node_.empty() ? (control_.empty() ? "origin_fraction" : "source_percentage") : "tracer_kgm3") : "chlorine_kgm3") << "\n";
        tank_output << "time_seconds,tank_id,level_m,volume_m3,inflow_m3s,min_level_m,max_level_m,converged\n";
        node_output << std::setprecision(15);
        link_output << std::setprecision(15);
        tank_output << std::setprecision(15);

        // Transport consumers need EVERY solved hydraulic state, not only
        // report frames (controls/tank events can occur between report times).
        std::ofstream transport_output(prefix + "-transport.jsonl", std::ios::trunc);
        if (!transport_output) throw std::runtime_error("Cannot create EPS transport output: " + prefix);
        nlohmann::json transport_metadata = {{"transport_metadata_version", 1},
            {"mode", "eps"}, {"duration_s", duration_s_},
            {"nodes", nlohmann::json::object()}, {"links", nlohmann::json::object()}};
        for (const auto &node : result_nodes) {
            const std::string kind = node.type == "TANK" ? "tank" :
                node.type == "RESERVOIR" ? "reservoir" : "junction";
            transport_metadata["nodes"][node.id] = {{"kind", kind}};
        }
        for (const auto &link : result_links) {
            const std::string kind = link.type == "PIPE" ? "pipe" : link.type == "PUMP" ? "pump" : "valve";
            auto &record = transport_metadata["links"][link.id];
            record = {{"kind", kind}, {"from", result_nodes[link.from_node].id},
                      {"to", result_nodes[link.to_node].id}};
            if (kind == "pipe") {
                record["length_m"] = link.length_m; record["diameter_m"] = link.diameter_m;
            }
        }
        transport_output << transport_metadata.dump() << '\n';
        const auto write_transport = [&](const EpsResultFrame &frame, long long end_s, const std::vector<double> &transport_flows) {
            nlohmann::json state = {{"activation_time_s", frame.time_s}, {"end_time_s", end_s},
                {"duration_s", end_s - frame.time_s}, {"converged", frame.converged},
                {"nodes", nlohmann::json::object()}, {"links", nlohmann::json::object()}};
            for (size_t i = 0; i < result_nodes.size(); ++i)
                state["nodes"][result_nodes[i].id] = {{"head_m", frame.node_head_m[i]},
                    {"pressure_m", frame.node_pressure_head_m[i]}, {"demand_m3s", frame.node_demand_m3s[i]}};
            for (size_t i = 0; i < result_links.size(); ++i) {
                auto &link = state["links"][result_links[i].id];
                link = {{"flow_m3s", frame.link_flow_rate_m3s[i]}, {"transport_flow_m3s", transport_flows[i]}, {"enabled", frame.link_status[i] != 0}};
                if (result_links[i].type == "PIPE") link["velocity_signed_mps"] = frame.link_velocity_ms[i];
            }
            for (size_t i = 0; i < result_tanks.size(); ++i) {
                auto &node = state["nodes"][result_tanks[i].id];
                node["level_m"] = frame.tank_level_m[i]; node["volume_m3"] = frame.tank_volume_m3[i];
            }
            transport_output << state.dump() << '\n';
            if (!transport_output) throw std::runtime_error("Failed writing EPS transport period");
        };

        const int previous_debug_level = system.Get_debug_level();
        system.Set_debug_level(0);
        system.ini();

        // Native EPANET caps Hstep by pattern/report intervals. This is the
        // maximum step, not an absolute grid; individual events shorten it.
        const long long simulation_step_s = std::min(
            hydraulic_step_s_, std::min(pattern_step_s_, report_step_s_));

        EpsOutputMetadata output_metadata{
            filename_, duration_s_, hydraulic_step_s_, simulation_step_s,
            pattern_step_s_, report_step_s_, quality_timestep_s_, quality_age_,
            quality_chemical_, chemical_name_, quality_definition_.id,
            quality_definition_.quantities.front().id, quality_definition_.quantities.front().unit};
        EpsResultWriter result_writer(prefix, result_nodes, result_links,
                                      result_tanks, output_metadata, 16);
        if (!result_writer.hdf5_enabled())
            warn("OUTPUT", "HDF5", 0,
                 "HDF5 support was not available when STACI was built; only SI CSV and JSON files are written.");

        std::size_t state_count = 0;
        std::size_t failed_count = 0;
        std::map<Agelem *, bool> tank_closed_links;
        const std::size_t control_iterations =
            std::max<std::size_t>(1, controls_.size() + 1);
        double tank_head_tolerance_m = 0.0005 * 0.3048;
        double tank_flow_tolerance_m3s = 0.0001 * 0.028316846592;
        for (const auto &record : records("OPTIONS")) {
            if (record.fields.size() < 2) continue;
            // EPANET's internal status tolerances are specified in ft/cfs.
            if (upper(record.fields[0]) == "HTOL")
                tank_head_tolerance_m = parse_number(record.fields[1], "HTOL") * 0.3048;
            if (upper(record.fields[0]) == "QTOL")
                tank_flow_tolerance_m3s = parse_number(record.fields[1], "QTOL") * 0.028316846592;
        }
        auto settle_tank_link_limits = [&](bool &converged) {
            for (std::size_t pass = 0; pass < system.agelemek.size(); ++pass) {
                bool constrained_links = false;
                for (const TankState &tank : tanks) {
                    const bool at_min = tank.level_m <= tank.min_level_m + tank_head_tolerance_m;
                    const bool at_max = tank.level_m >= tank.max_level_m - tank_head_tolerance_m;
                    if (!at_min && !at_max) continue;
                    for (Agelem *link : system.agelemek) {
                        if (link->Get_Csp_db() != 2 || !link->Is_enabled() ||
                            link->Get_nev().rfind("EPANET_TANK_", 0) == 0 ||
                            link->Get_nev().rfind("EPANET_RESERVOIR_", 0) == 0)
                            continue;
                        const bool from_tank = link->Get_Cspe_Nev() == tank.id;
                        const bool to_tank = link->Get_Cspv_Nev() == tank.id;
                        if (!from_tank && !to_tank) continue;
                        const double flow = link->Get_Q();
                        const double outward_flow = from_tank ? flow : -flow;
                        Csomopont *tank_node = nodes.at(tank.id);
                        Csomopont *other = nodes.at(from_tank ? link->Get_Cspv_Nev() : link->Get_Cspe_Nev());
                        const double dh = tank_node->Get_p() + tank_node->Get_h()
                            - other->Get_p() - other->Get_h();
                        // EPANET tankstatus/cvstatus: use head and flow bands,
                        // retaining the hypothetical CV state inside the band.
                        const bool cv_closed = dh < -tank_head_tolerance_m ||
                            outward_flow < -tank_flow_tolerance_m3s;
                        const bool cv_open = dh > tank_head_tolerance_m &&
                            outward_flow >= -tank_flow_tolerance_m3s;
                        const bool pump = is_pump(link);
                        if (!((at_max && (pump ? to_tank : cv_closed)) ||
                              (at_min && (pump ? from_tank : cv_open)))) continue;
                        tank_closed_links.emplace(link, link->Is_enabled());
                        link->Set_enabled(false);
                        constrained_links = true;
                    }
                }
                if (!constrained_links) break;
                converged = system.solve_system() && converged;
                for (std::size_t control_pass = 0;
                     control_pass < control_iterations; ++control_pass) {
                    if (!apply_node_controls(links, nodes, tanks)) break;
                    converged = system.solve_system() && converged;
                }
            }
        };
        long long time_s = 0;
        long long stop_at_s = -1;
        std::string stop_tank;
        bool converged = true;
        while (time_s <= duration_s_) {
            const bool frozen = !control_.empty() && time_s > input_duration_s_;
            if (!frozen) {
            for (const auto &entry : tank_closed_links)
                entry.first->Set_enabled(entry.second);
            tank_closed_links.clear();
            apply_demands(nodes, time_s);
            apply_reservoir_heads(reservoirs, time_s);
            apply_pump_speeds(links, time_s);
            for (TankState &tank : tanks) {
                tank.boundary->Set_dprop("water_level", tank.level_m);
                tank.boundary->Set_enabled(true);
            }
            apply_time_controls(links, time_s);

            converged = system.solve_system();
            std::size_t control_iteration = 0;
            for (; control_iteration < control_iterations; ++control_iteration) {
                if (!apply_node_controls(links, nodes, tanks))
                    break;
                converged = system.solve_system() && converged;
            }
            if (control_iteration == control_iterations)
                warn("CONTROLS", "", 0,
                     "Node-based controls did not reach a stable state; the last state was retained.");

            settle_tank_link_limits(converged);
            }
            const auto quality_flow_state = quality_flows(system, result_link_objects);
            ++state_count;
            if (!converged)
                ++failed_count;

            // The held hydraulic state may not be continued through a tank limit.
            // Stop at the last whole second at/before that limit (no overshoot).
            if (!control_.empty() && time_s >= input_duration_s_ && time_s < duration_s_) {
                for (const auto &tank : tanks) {
                    const double flow = tank.boundary->Get_Q();
                    if (std::abs(flow) <= 1e-12) continue;
                    const double remaining = (tank_volume_at_level(tank, flow > 0 ? tank.max_level_m : tank.min_level_m)
                        - tank_volume_at_level(tank, tank.level_m)) / flow;
                    if (remaining < duration_s_ - time_s - 1e-9) {
                        const auto stop = time_s + static_cast<long long>(std::floor(std::max(0.0, remaining) + 1e-9));
                        if (stop_at_s < 0 || stop < stop_at_s) { stop_at_s = stop; stop_tank = tank.id; }
                    }
                }
            }
            if (should_report(time_s) || (!control_.empty() && (time_s == duration_s_ || time_s == stop_at_s))) {
                std::vector<double> node_age;
                std::vector<double> link_age;
                std::vector<double> node_chlorine;
                std::vector<double> link_chlorine;
                const auto &flows = quality_flow_state;
                if (water_age) {
                    node_age = water_age->node_values();
                    link_age = water_age->link_values(flows);
                }
                if (chemical) {
                    std::vector<double> external(result_nodes.size(), 0.0);
                    std::vector<EpanetChemicalSource> sources(result_nodes.size());
                    for (std::size_t index = 0; index < system.cspok.size(); ++index)
                        external[index] = -system.cspok[index]->Get_dprop("demand") / 3600.0;
                    for (const auto &entry : chemical_sources_) {
                        const auto node = node_indices.find(entry.first);
                        if (node == node_indices.end())
                            continue;
                        sources[node->second] = EpanetChemicalSource{
                            entry.second.type,
                            entry.second.strength_si *
                                pattern_value(entry.second.pattern_id, time_s)};
                    }
                    // duration=0 updates instantaneous zero-volume links and
                    // applies boundary/source concentrations before reporting.
                    chemical->advance(0.0, flows, external, sources);
                    node_chlorine = chemical->node_values();
                    link_chlorine = chemical->link_values(flows);
                }
                if (!control_.empty() && tracer_) {
                    for (auto &value : node_chlorine) value *= 100.0;
                    for (auto &value : link_chlorine) value *= 100.0;
                }
                const EpsResultFrame frame = collect_frame(
                    system, result_nodes, result_links, result_link_objects,
                    tanks, time_s, converged, node_age, link_age,
                    node_chlorine, link_chlorine);
                result_writer.append(frame);
                if (tracer_ || quality_age_ || (quality_chemical_ && !control_.empty())) {
                    std::vector<std::string> ids, link_ids, statuses(result_nodes.size(), "valid");
                    for (const auto &n : result_nodes) ids.push_back(n.id);
                    for (const auto &l : result_links) link_ids.push_back(l.id);
                    std::vector<double> exchange(result_nodes.size(), 0.0);
                    for (std::size_t e = 0; e < result_links.size(); ++e) {
                        exchange[result_links[e].from_node] += std::abs(flows[e]);
                        exchange[result_links[e].to_node] += std::abs(flows[e]);
                    }
                    for (std::size_t n = 0; n < result_nodes.size(); ++n)
                        if (exchange[n] <= 1e-12 && result_nodes[n].type == "JUNCTION" && result_nodes[n].id != trace_node_)
                            statuses[n] = "no_exchange";
                    if (!converged) std::fill(statuses.begin(), statuses.end(), "hydraulic_failure");
                    write_quality_frame(quality_output, time_s, ids, link_ids, quality_age_ ? node_age : node_chlorine, quality_age_ ? link_age : link_chlorine, statuses, flows);
                }
                write_state(node_output, link_output, tank_output, result_nodes,
                            result_links, result_tanks, frame);
            }

            // Capture before scan_rules: it may schedule future link statuses.
            const auto transport_frame = collect_frame(system, result_nodes, result_links,
                result_link_objects, tanks, time_s, converged, {}, {}, {}, {});
            if (time_s == duration_s_ || time_s == stop_at_s) {
                write_transport(transport_frame, time_s, quality_flow_state); // terminal snapshot, zero duration
                break;
            }
            // EPANET starts a fresh hydraulic step after every event; only
            // pattern and report boundaries remain on their absolute grids.
            long long next_state_s = std::min(time_s + simulation_step_s, duration_s_);
            next_state_s = std::min(next_state_s,
                ((time_s + pattern_start_s_) / pattern_step_s_ + 1) * pattern_step_s_);
            const long long next_report_s = (time_s / report_step_s_ + 1) * report_step_s_;
            next_state_s = std::min(next_state_s, next_report_s);
            if (control_.empty() || time_s < input_duration_s_) {
                if (!control_.empty()) next_state_s = std::min(next_state_s, input_duration_s_);
                const long long control_event_s = next_time_control_event(time_s);
                if (control_event_s > time_s && control_event_s <= duration_s_)
                    next_state_s = std::min(next_state_s, control_event_s);
                next_state_s = next_tank_event(tanks, time_s, next_state_s);
                if (!rule_engine_.empty())
                    next_state_s = scan_rules(links, nodes, tanks, time_s, next_state_s);
            }
            if (stop_at_s >= 0) next_state_s = std::min(next_state_s, stop_at_s);
            const long long step_s = next_state_s - time_s;
            if (step_s <= 0) throw std::runtime_error("EPS hydraulic time integration stalled");
            write_transport(transport_frame, next_state_s, quality_flow_state);
            if (water_age) {
                const auto &flows = quality_flow_state;
                std::vector<double> external(result_nodes.size(), 0.0);
                for (std::size_t n = 0; n < system.cspok.size(); ++n)
                    external[n] = -system.cspok[n]->Get_dprop("demand") / 3600.0;
                water_age->advance(static_cast<double>(step_s), flows, external,
                    std::vector<EpanetChemicalSource>(result_nodes.size()));
            }
            if (chemical) {
                const auto &flows = quality_flow_state;
                std::vector<double> external(result_nodes.size(), 0.0);
                std::vector<EpanetChemicalSource> sources(result_nodes.size());
                for (std::size_t index = 0; index < system.cspok.size(); ++index)
                    external[index] = -system.cspok[index]->Get_dprop("demand") / 3600.0;
                for (const auto &entry : chemical_sources_) {
                    const auto node = node_indices.find(entry.first);
                    if (node == node_indices.end())
                        continue;
                    sources[node->second] = EpanetChemicalSource{
                        entry.second.type,
                        entry.second.strength_si *
                            pattern_value(entry.second.pattern_id, time_s)};
                }
                chemical->advance(static_cast<double>(step_s), flows, external, sources);
            }
            update_tanks(tanks, static_cast<double>(step_s), time_s);
            time_s += step_s;
        }
        system.Set_debug_level(previous_debug_level);

        transport_output.close();
        if (!transport_output) throw std::runtime_error("Failed closing EPS transport output");
        result_writer.finish(state_count, failed_count, warnings_);

        summary_output << "property,value\n"
                       << "input_file," << csv(filename_) << "\n"
                       << "duration_seconds," << duration_s_ << "\n"
                       << "hydraulic_timestep_seconds," << hydraulic_step_s_ << "\n"
                       << "effective_simulation_timestep_seconds," << simulation_step_s << "\n"
                       << "pattern_timestep_seconds," << pattern_step_s_ << "\n"
                       << "report_timestep_seconds," << report_step_s_ << "\n"
                       << "quality_mode," << (tracer_ ? upper(quality_definition_.id) : (quality_age_ ? "AGE" :
                           (quality_chemical_ ? "CHEMICAL" : "NONE"))) << "\n"
                       << "quality_timestep_seconds," << quality_timestep_s_ << "\n"
                       << "simple_controls," << controls_.size() << "\n"
                       << "rules," << rule_engine_.size() << "\n"
                       << "rule_timestep_seconds," << rule_step_s_ << "\n"
                       << "hydraulic_states," << state_count << "\n"
                       << "failed_states," << failed_count << "\n"
                       << "warnings," << warnings_.size() << "\n";

        for (const std::string &warning : warnings_)
            std::cerr << warning << '\n';
        std::cout << "\nEPANET EPS complete: " << state_count << " hydraulic states, "
                  << failed_count << " failed states.\n";
        if (result_writer.hdf5_enabled())
            std::cout << "Results: " << prefix << ".h5, " << prefix
                      << ".meta.json and SI CSV files.\n";
        else
        std::cout << "Results: " << prefix
                      << ".meta.json and SI CSV files (HDF5 unavailable).\n";
        if (stop_at_s >= 0 && time_s == stop_at_s) {
            std::ifstream input(prefix + ".meta.json");
            nlohmann::json metadata; input >> metadata; input.close();
            metadata["simulation"]["status"] = "partial";
            metadata["simulation"]["actual_end_s"] = time_s;
            metadata["simulation"]["stop_tank"] = stop_tank;
            std::ofstream output(prefix + ".meta.json"); output << metadata.dump(2) << '\n';
            throw diagnostics::Error("QUALITY.TANK_LIMIT_HOLD", "Tank '" + stop_tank +
                "' reaches its limit under the held final hydraulic state. Partial results end at " + std::to_string(time_s) +
                " s (last safe whole second).", diagnostics::partial_failure);
        }
        if (failed_count)
            throw diagnostics::Error("EPANET.EPS_PARTIAL_FAILURE", "Network '" + filename_ +
                "': " + std::to_string(failed_count) + " of " + std::to_string(state_count) +
                " hydraulic states failed. Partial results were retained at '" + prefix +
                "'. Inspect HYDRAULICS diagnostics for affected elements and residuals.", diagnostics::partial_failure);
    }

    void run_steady_quality(Staci &system, const std::string &prefix,
                            const std::string &requested_mode,
                            bool compute_sensitivity) {
        if (tracer_ && compute_sensitivity)
            throw diagnostics::Error("QUALITY.TRACER_SENSITIVITY", "Tracer sensitivities are not implemented for corrected physical transport flows.", diagnostics::input_error);
        std::string mode = upper(trim(requested_mode));
        bool solve_age = quality_age_;
        bool solve_chemical = quality_chemical_;
        if (!mode.empty()) {
            solve_age = mode == "AGE" || mode == "BOTH";
            solve_chemical = mode == "CHEMICAL" || mode == "CHLORINE" ||
                             mode == "BOTH" || mode == "TRACER" || mode == "TRACE";
            if (!solve_age && !solve_chemical)
                throw std::runtime_error(
                    "--quality-mode must be tracer, trace, age, chemical, chlorine or both.");
        }
        if (solve_age || !control_.empty())
            for (const auto &record : records("MIXING"))
                if (record.fields.size() > 1 && upper(record.fields[1]) != "MIXED")
                    throw diagnostics::Error("QUALITY.AGE_MIXING", "Water age supports MIXED tank storage only.", diagnostics::input_error);
        if (!solve_age && !solve_chemical)
            throw std::runtime_error(
                "No water-quality mode is selected in [OPTIONS] QUALITY or --quality-mode.");
        if (solve_chemical && (std::abs(bulk_order_ - 1.0) > 1.0e-12 ||
            std::abs(wall_order_ - 1.0) > 1.0e-12))
            throw std::runtime_error(
                "Steady chemical quality requires first-order bulk and wall reactions.");

        std::map<std::string, Csomopont *> nodes;
        for (Csomopont *node : system.cspok)
            nodes[node->Get_nev()] = node;
        validate_tracer(nodes);
        std::map<std::string, Agelem *> links;
        for (Agelem *link : system.agelemek)
            links[link->Get_nev()] = link;

        std::vector<ReservoirState> reservoirs;
        for (ReservoirState reservoir : reservoir_definitions_) {
            const auto boundary = links.find("EPANET_RESERVOIR_" + reservoir.id);
            if (boundary != links.end()) {
                reservoir.boundary = boundary->second;
                reservoirs.push_back(reservoir);
            }
        }
        for (const TankState &tank : tank_definitions_) {
            const auto boundary = links.find("EPANET_TANK_" + tank.id);
            if (boundary != links.end()) {
                boundary->second->Set_dprop("water_level", tank.level_m);
                boundary->second->Set_enabled(true);
            }
        }
        if (!tank_definitions_.empty()) {
            const std::string message = "Tank nodes are prescribed quality boundaries at their initial values for this hydraulic snapshot; this is not a storage equilibrium. Use EPS for storage and mixing.";
            if (solve_age) diagnostics::warning("QUALITY.AGE_TANK_SNAPSHOT", "Steady tank age uses the initial storage volume and hydraulic flows frozen in time; use EPS for changing storage.");
            else if (!control_.empty()) diagnostics::warning("QUALITY.TANK_SNAPSHOT", "Steady tank quality uses frozen initial storage and inflows; EPS is required for changing storage.");
            else if (tracer_) diagnostics::warning("QUALITY.TANK_BOUNDARY", message);
            else warn("QUALITY", "STEADY", 0, message);
        }

        for (const auto &status : initial_status_) {
            const auto link = links.find(status.first);
            if (link == links.end())
                continue;
            auto *valve = dynamic_cast<JelleggorbesFojtas *>(link->second);
            if (valve != nullptr) {
                valve->SetEpanetTcvStatus(
                    status.second == RuleStatus::Active ? EpanetTcvStatus::Active :
                    (status.second == RuleStatus::Open ? EpanetTcvStatus::Open :
                                                        EpanetTcvStatus::Closed));
            } else {
                link->second->Set_enabled(status.second != RuleStatus::Closed);
            }
        }
        for (const auto &setting : initial_settings_) {
            const auto link = links.find(setting.first);
            if (link == links.end())
                continue;
            if (auto *pump = dynamic_cast<EpanetPumpConfigurable *>(link->second)) {
                pump->SetOperatingSpeed(setting.second);
                // parse_status preserves the last pump action in input order.
                const auto status = initial_status_.find(setting.first);
                link->second->Set_enabled(status == initial_status_.end()
                    ? setting.second > 0.0 : status->second != RuleStatus::Closed);
            } else if (auto *valve = dynamic_cast<JelleggorbesFojtas *>(link->second)) {
                valve->SetEpanetTcvSetting(setting.second);
            }
        }

        apply_demands(nodes, 0);
        apply_reservoir_heads(reservoirs, 0);
        apply_pump_speeds(links, 0);
        apply_time_controls(links, 0);
        const int old_debug = system.Get_debug_level();
        system.Set_debug_level(0);
        system.ini();
        const bool converged = system.solve_system();
        system.Set_debug_level(old_debug);
        if (!converged)
            throw std::runtime_error("The fixed hydraulic state did not converge.");

        std::set<std::string> reservoir_ids;
        for (const ReservoirState &reservoir : reservoir_definitions_)
            reservoir_ids.insert(reservoir.id);
        std::set<std::string> tank_ids;
        for (const TankState &tank : tank_definitions_)
            tank_ids.insert(tank.id);
        std::vector<EpanetSteadyQualityNode> quality_nodes;
        std::map<std::string, std::size_t> node_index;
        quality_nodes.reserve(system.cspok.size());
        for (std::size_t index = 0; index < system.cspok.size(); ++index) {
            Csomopont *node = system.cspok[index];
            const std::string id = node->Get_nev();
            node_index[id] = index;
            const auto initial = initial_quality_kgm3_.find(id);
            const bool fixed_boundary = reservoir_ids.count(id) != 0 ||
                                        tank_ids.count(id) != 0;
            EpanetSteadyQualityNode quality_node;
            quality_node.id = id;
            quality_node.fixed_age = reservoir_ids.count(id) != 0;
            if (tank_ids.count(id))
                for (const auto &tank : tank_definitions_) if (tank.id == id)
                    quality_node.age_storage_volume_m3 = tank_volume_at_level(tank, tank.level_m);
            quality_node.fixed_chemical = fixed_boundary;
            quality_node.fixed_concentration_kgm3 =
                initial == initial_quality_kgm3_.end() ? 0.0 : initial->second;
            quality_node.external_inflow_m3s =
                std::max(0.0, -node->Get_dprop("demand") / 3600.0);
            quality_nodes.push_back(quality_node);
        }

        std::vector<Agelem *> quality_link_objects;
        std::vector<EpanetSteadyQualityLink> quality_links;
        std::vector<double> wall_coefficients;
        for (Agelem *link : system.agelemek) {
            if (link->Get_nev().rfind("EPANET_TANK_", 0) == 0 ||
                link->Get_nev().rfind("EPANET_RESERVOIR_", 0) == 0)
                continue;
            const auto from = node_index.find(link->Get_Cspe_Nev());
            const auto to = node_index.find(link->Get_Cspv_Nev());
            if (from == node_index.end() || to == node_index.end())
                continue;
            double volume = 0.0;
            double reaction = 0.0;
            double wall_mps = 0.0;
            if (link->GetType() == "Cso") {
                const double length = link->Get_dprop("length");
                const double diameter = link->Get_dprop("diameter");
                if (length > 0.0 && diameter > 0.0) {
                    volume = 3.14159265358979323846 * diameter * diameter *
                             length / 4.0;
                    const auto bulk = pipe_bulk_per_s_.find(link->Get_nev());
                    const auto wall = pipe_wall_mps_.find(link->Get_nev());
                    reaction = bulk == pipe_bulk_per_s_.end()
                        ? global_bulk_per_s_ : bulk->second;
                    wall_mps = wall == pipe_wall_mps_.end()
                        ? global_wall_mps_ : wall->second;
                    reaction += 4.0 * wall_mps / diameter;
                }
            }
            quality_link_objects.push_back(link);
            quality_links.push_back(EpanetSteadyQualityLink{
                link->Get_nev(), from->second, to->second, link->Is_enabled() ? link->Get_Q() : 0.0,
                volume, reaction});
            wall_coefficients.push_back(wall_mps);
        }

        const auto physical_flows = quality_flows(system, quality_link_objects);
        for (std::size_t i = 0; i < quality_links.size(); ++i) {
            quality_links[i].flow_m3s = physical_flows[i];
            if (!control_.empty() && quality_definition_.id == "chlorine_first_order" && quality_link_objects[i]->GetType() == "Cso") {
                double viscosity = 1.1e-5 * 0.3048 * 0.3048, diffusivity = 1.3e-8 * 0.3048 * 0.3048;
                for (const auto &record : records("OPTIONS")) if (record.fields.size() > 1) {
                    if (upper(record.fields[0]) == "VISCOSITY") viscosity *= parse_number(record.fields[1], "viscosity");
                    if (upper(record.fields[0]) == "DIFFUSIVITY") diffusivity *= parse_number(record.fields[1], "diffusivity");
                }
                if (!(viscosity > 0) || diffusivity < 0) throw diagnostics::Error("QUALITY.OPTIONS", "Invalid viscosity/diffusivity.");
                quality_links[i].reaction_coefficient_per_s = global_bulk_per_s_ + quality::wall_rate(global_wall_mps_,
                    quality_link_objects[i]->Get_dprop("diameter"), quality_link_objects[i]->Get_dprop("length"),
                    physical_flows[i], viscosity, diffusivity);
            }
        }
        std::vector<double> total_inflow(quality_nodes.size(), 0.0);
        std::vector<double> total_outflow(quality_nodes.size(), 0.0);
        for (std::size_t index = 0; index < quality_nodes.size(); ++index)
            total_inflow[index] = quality_nodes[index].external_inflow_m3s;
        for (const EpanetSteadyQualityLink &link : quality_links) {
            if (link.flow_m3s >= 0.0) {
                total_inflow[link.to_node] += link.flow_m3s;
                total_outflow[link.from_node] += link.flow_m3s;
            } else {
                total_inflow[link.from_node] -= link.flow_m3s;
                total_outflow[link.to_node] -= link.flow_m3s;
            }
        }
        if (!control_.empty() && solve_chemical)
            for (std::size_t n = 0; n < quality_nodes.size(); ++n) if (tank_ids.count(quality_nodes[n].id)) {
                auto &node = quality_nodes[n];
                node.chemical_storage_loss_m3s = quality_definition_.id == "chlorine_first_order"
                    ? -global_bulk_per_s_ * node.age_storage_volume_m3 : 0.0;
                node.fixed_chemical = total_inflow[n] <= 1e-12 && std::abs(node.chemical_storage_loss_m3s) <= 1e-12;
            }
        for (const auto &entry : chemical_sources_) {
            const auto found = node_index.find(entry.first);
            if (found == node_index.end())
                continue;
            EpanetSteadyQualityNode &node = quality_nodes[found->second];
            const double strength = entry.second.strength_si *
                                    pattern_value(entry.second.pattern_id, 0);
            if (entry.second.type == EpanetChemicalSourceType::Mass)
                node.mass_source_kgs += strength;
            else if (entry.second.type == EpanetChemicalSourceType::Concentration) {
                if (node.fixed_chemical)
                    node.fixed_concentration_kgm3 = strength;
                else
                    node.external_concentration_kgm3 = strength;
            } else if (entry.second.type == EpanetChemicalSourceType::FlowPaced) {
                node.mass_source_kgs += total_inflow[found->second] * strength;
            } else if (entry.second.type == EpanetChemicalSourceType::Setpoint) {
                if (tracer_ || !control_.empty()) throw diagnostics::Error("QUALITY.STEADY_SETPOINT",
                    "Conditional SETPOINT requires EPS; use a reservoir CONCEN source for a prescribed steady boundary.", diagnostics::input_error);
                node.fixed_chemical = true;
                node.fixed_concentration_kgm3 = strength;
                warn("SOURCES", entry.first, 0,
                     "SETPOINT was represented as a fixed steady concentration; the conditional no-removal behavior is nonlinear and is not applied.");
            }
        }

        // A zero-demand, zero-flow junction can prescribe hydraulic head
        // through a closed or stagnant adapter without exchanging water.
        // Keep its imported initial quality as a passive boundary so the
        // steady quality matrix remains nonsingular; it cannot affect any
        // flowing node. A source or nonzero demand is not a passive anchor.
        constexpr double kQualityFlowEpsilon = 1.0e-12;
        std::set<std::string> decay_equilibrium_nodes;
        for (std::size_t index = 0; index < quality_nodes.size(); ++index) {
            EpanetSteadyQualityNode &node = quality_nodes[index];
            if (node.fixed_age || node.fixed_chemical ||
                chemical_sources_.count(node.id) != 0 ||
                (!tracer_ && !solve_age && control_.empty() && std::abs(system.cspok[index]->Get_dprop("demand") / 3600.0) >
                    kQualityFlowEpsilon) ||
                total_inflow[index] > kQualityFlowEpsilon ||
                total_outflow[index] > kQualityFlowEpsilon)
                continue;
            node.fixed_age = !solve_age;
            node.fixed_chemical = true;
            if (!control_.empty() && quality_definition_.id == "chlorine_first_order") {
                bool has_stored_pipe = false, decay = false, growth = false;
                for (const auto &link : quality_links)
                    if ((link.from_node == index || link.to_node == index) && link.volume_m3 > 0) {
                        has_stored_pipe = true;
                        decay = decay || link.reaction_coefficient_per_s < 0;
                        growth = growth || link.reaction_coefficient_per_s > 0;
                    }
                if (!has_stored_pipe) { decay = global_bulk_per_s_ < 0; growth = global_bulk_per_s_ > 0; }
                if (growth) throw diagnostics::Error("QUALITY.STEADY_GROWTH",
                    "Node '" + node.id + "': stagnant growing quality has no stable finite steady state; use EPS.", diagnostics::calculation_error);
                if (decay) { node.fixed_concentration_kgm3 = 0.0; decay_equilibrium_nodes.insert(node.id); }
            }
        }

        if (!trace_node_.empty()) {
            if (!node_index.count(trace_node_))
                throw diagnostics::Error("QUALITY.TRACE_NODE", "Unknown trace node: " + trace_node_, diagnostics::input_error);
            auto &origin = quality_nodes.at(node_index.at(trace_node_));
            origin.fixed_chemical = true; origin.fixed_concentration_kgm3 = 1.0;
        }
        EpanetSteadyQualitySensitivityInput sensitivity;
        const EpanetSteadyQualitySensitivityInput *sensitivity_pointer = nullptr;
        if (compute_sensitivity) {
            if (system.element_ID.empty() || system.property_ID.empty())
                throw std::runtime_error(
                    "Steady-quality sensitivity requires -e <element> and -p <property>.");
            if (system.property_ID != "diameter" &&
                system.property_ID != "friction_coeff" &&
                system.property_ID != "demand")
                throw std::runtime_error(
                    "Steady-quality sensitivity supports diameter, friction_coeff and demand.");
            system.Compute_dxdmu();
            const std::vector<double> &hydraulic = system.Get_dxdmu();
            sensitivity.parameter_element = system.element_ID;
            sensitivity.parameter_property = system.property_ID;
            sensitivity.link_flow_derivative_m3s.assign(quality_links.size(), 0.0);
            sensitivity.link_volume_derivative_m3.assign(quality_links.size(), 0.0);
            sensitivity.link_reaction_derivative_per_s.assign(quality_links.size(), 0.0);
            sensitivity.external_inflow_derivative_m3s.assign(quality_nodes.size(), 0.0);
            const double parameter_scale = system.property_ID == "demand" ? 3600.0 : 1.0;
            for (std::size_t qindex = 0; qindex < quality_link_objects.size(); ++qindex) {
                Agelem *object = quality_link_objects[qindex];
                const auto original = std::find(system.agelemek.begin(),
                                                system.agelemek.end(), object);
                if (original != system.agelemek.end()) {
                    const std::size_t hydraulic_index = static_cast<std::size_t>(
                        std::distance(system.agelemek.begin(), original));
                    sensitivity.link_flow_derivative_m3s[qindex] =
                        quality_links[qindex].flow_m3s == 0.0 ? 0.0 :
                        hydraulic[hydraulic_index] / object->Get_ro() * parameter_scale;
                }
                if (system.property_ID == "diameter" &&
                    object->Get_nev() == system.element_ID &&
                    object->GetType() == "Cso") {
                    const double diameter = object->Get_dprop("diameter");
                    sensitivity.link_volume_derivative_m3[qindex] =
                        2.0 * quality_links[qindex].volume_m3 / diameter;
                    sensitivity.link_reaction_derivative_per_s[qindex] =
                        -4.0 * wall_coefficients[qindex] / (diameter * diameter);
                }
            }
            if (system.property_ID == "demand") {
                const auto selected = node_index.find(system.element_ID);
                if (selected != node_index.end() &&
                    system.cspok[selected->second]->Get_dprop("demand") < 0.0)
                    sensitivity.external_inflow_derivative_m3s[selected->second] = -1.0;
            }
            sensitivity_pointer = &sensitivity;
        }

        EpanetSteadyQualityResult result = quality_definition_.steady(
            quality_nodes, quality_links, solve_age, solve_chemical, sensitivity_pointer);
        if (tracer_ || (!control_.empty() && solve_chemical)) {
            for (std::size_t i = 0; i < quality_links.size(); ++i)
                if (std::abs(quality_links[i].flow_m3s) <= 1e-12)
                    result.link_average_concentration_kgm3[i] = (!control_.empty() && quality_links[i].reaction_coefficient_per_s < 0)
                        ? 0.0 : (trace_node_.empty() ? quality_nodes[quality_links[i].to_node].fixed_concentration_kgm3 : 0.0);
            if (!control_.empty() && tracer_) {
                for (auto &value : result.node_concentration_kgm3) value *= 100.0;
                for (auto &value : result.link_average_concentration_kgm3) value *= 100.0;
            }
            std::ofstream output(prefix + "-quality.jsonl");
            if (!output) throw std::runtime_error("Cannot create quality results.");
            write_quality_metadata(output, "steady");
            std::vector<std::string> ids, link_ids, statuses;
            for (std::size_t i = 0; i < quality_nodes.size(); ++i) {
                const auto &node = quality_nodes[i]; ids.push_back(node.id);
                std::string status = "valid";
                if (tank_ids.count(node.id)) status = control_.empty() ? "prescribed_tank_boundary" : "frozen_volume_tank";
                else if (!reservoir_ids.count(node.id) && node.id != trace_node_ &&
                         total_inflow[i] <= 1e-12 && total_outflow[i] <= 1e-12) {
                    if (decay_equilibrium_nodes.count(node.id)) {
                        status = "decayed_stagnant";
                        diagnostics::warning("QUALITY.STAGNANT_DECAY", "Node '" + node.id + "': no exchange; zero-concentration first-order-decay equilibrium.");
                    } else {
                        status = "initial_value_retained";
                        diagnostics::warning("QUALITY.STAGNANT", "Node '" + node.id +
                            "': no water exchange; retaining initial quality, not a uniquely determined steady concentration.");
                    }
                }
                statuses.push_back(status);
            }
            for (const auto &link : quality_links) link_ids.push_back(link.id);
            write_quality_frame(output, 0, ids, link_ids, result.node_concentration_kgm3,
                                result.link_average_concentration_kgm3, statuses, physical_flows);
        }
        if (solve_age) {
            std::ofstream output(prefix + "-quality.jsonl");
            if (!output) throw std::runtime_error("Cannot create age results.");
            write_quality_metadata(output, "steady");
            std::vector<std::string> ids, link_ids, statuses;
            for (std::size_t i = 0; i < quality_nodes.size(); ++i) {
                ids.push_back(quality_nodes[i].id);
                const bool finite = std::isfinite(result.node_age_s[i]);
                statuses.push_back(!finite ? "unbounded_age" : (tank_ids.count(ids.back()) ? "frozen_volume_tank" : "valid"));
                if (!finite) diagnostics::warning("QUALITY.AGE_UNBOUNDED", "Node '" + ids.back() + "': no finite steady water age; EPS can follow its continuing ageing.");
            }
            for (const auto &link : quality_links) link_ids.push_back(link.id);
            const auto unbounded_links = std::count_if(result.link_average_age_s.begin(), result.link_average_age_s.end(),
                [](double value) { return !std::isfinite(value); });
            if (unbounded_links) diagnostics::warning("QUALITY.AGE_UNBOUNDED_LINKS",
                std::to_string(unbounded_links) + " links have no finite steady water age; inspect unbounded_age link statuses.");
            write_quality_frame(output, 0, ids, link_ids, result.node_age_s,
                                result.link_average_age_s, statuses, physical_flows);
        }
        const double missing = std::numeric_limits<double>::quiet_NaN();
        std::ofstream node_output((prefix + "-steady-nodes.csv").c_str(),
                                  std::ios::trunc);
        std::ofstream link_output((prefix + "-steady-links.csv").c_str(),
                                  std::ios::trunc);
        std::ofstream summary_output((prefix + "-steady-summary.csv").c_str(),
                                     std::ios::trunc);
        if (!node_output || !link_output || !summary_output)
            throw std::runtime_error("Cannot create steady-quality SI CSV outputs.");
        node_output << "node_id,water_age_s," << (!trace_node_.empty() ? (control_.empty() ? "origin_fraction" : "source_percentage") : "chemical_concentration_kgm3") << "\n"
                    << std::setprecision(15);
        for (std::size_t index = 0; index < system.cspok.size(); ++index)
            node_output << csv(system.cspok[index]->Get_nev()) << ','
                        << (solve_age ? result.node_age_s[index] : missing) << ','
                        << (solve_chemical ? result.node_concentration_kgm3[index] : missing)
                        << '\n';
        link_output << "link_id,node_from,node_to,flow_m3s,travel_time_s,water_age_s," << (!trace_node_.empty() ? (control_.empty() ? "origin_fraction" : "source_percentage") : "chemical_concentration_kgm3") << ",transfer_factor\n"
                    << std::setprecision(15);
        for (std::size_t index = 0; index < quality_links.size(); ++index)
            link_output << csv(quality_links[index].id) << ','
                        << csv(system.cspok[quality_links[index].from_node]->Get_nev()) << ','
                        << csv(system.cspok[quality_links[index].to_node]->Get_nev()) << ','
                        << quality_links[index].flow_m3s << ','
                        << result.link_travel_time_s[index] << ','
                        << (solve_age ? result.link_average_age_s[index] : missing) << ','
                        << (solve_chemical ? result.link_average_concentration_kgm3[index] : missing) << ','
                        << result.link_transfer_factor[index] << '\n';
        summary_output << "property,value\ninput_file," << csv(filename_)
                       << "\nquality_mode," << (tracer_ ? upper(quality_definition_.id) : (solve_age && solve_chemical ? "BOTH" :
                           (solve_age ? "AGE" : "CHEMICAL")))
                       << "\nhydraulic_converged,1\nnodes," << system.cspok.size()
                       << "\nlinks," << quality_links.size()
                       << "\nsensitivity," << (compute_sensitivity ? 1 : 0) << '\n';

        if (compute_sensitivity) {
            std::ofstream output((prefix + "-steady-sensitivity.csv").c_str(),
                                 std::ios::trunc);
            if (!output)
                throw std::runtime_error("Cannot create steady-quality sensitivity CSV.");
            output << "parameter_element,parameter_property,result_quantity,result_id,derivative_per_si_parameter\n"
                   << std::setprecision(15);
            for (std::size_t index = 0; index < system.cspok.size(); ++index) {
                if (solve_age)
                    output << csv(system.element_ID) << ',' << csv(system.property_ID)
                           << ",node_water_age_s," << csv(system.cspok[index]->Get_nev())
                           << ',' << result.node_age_sensitivity[index] << '\n';
                if (solve_chemical)
                    output << csv(system.element_ID) << ',' << csv(system.property_ID)
                           << ",node_chemical_concentration_kgm3,"
                           << csv(system.cspok[index]->Get_nev()) << ','
                           << result.node_concentration_sensitivity[index] << '\n';
            }
            for (std::size_t index = 0; index < quality_links.size(); ++index) {
                output << csv(system.element_ID) << ',' << csv(system.property_ID)
                       << ",link_flow_m3s," << csv(quality_links[index].id)
                       << ',' << sensitivity.link_flow_derivative_m3s[index] << '\n';
                if (solve_age)
                    output << csv(system.element_ID) << ',' << csv(system.property_ID)
                           << ",link_water_age_s," << csv(quality_links[index].id)
                           << ',' << result.link_average_age_sensitivity[index] << '\n';
                if (solve_chemical)
                    output << csv(system.element_ID) << ',' << csv(system.property_ID)
                           << ",link_chemical_concentration_kgm3,"
                           << csv(quality_links[index].id) << ','
                           << result.link_average_concentration_sensitivity[index] << '\n';
            }
        }
        for (const std::string &warning : warnings_)
            std::cerr << warning << '\n';
        std::cout << "\nSteady water-quality solution complete. SI results: "
                  << prefix << "-steady-nodes.csv and " << prefix
                  << "-steady-links.csv.\n";
    }

private:
    nlohmann::json control_;
    long long input_duration_s_ = 0;
    std::vector<double> quality_flows(Staci &system, const std::vector<Agelem *> &links) {
        std::vector<double> flows;
        std::vector<bool> active;
        for (auto *link : links) {
            bool open = link->Is_enabled();
            if (auto *pipe = dynamic_cast<Cso *>(link)) {
                auto *a = system.cspok[link->Get_Cspe_Index()];
                auto *b = system.cspok[link->Get_Cspv_Index()];
                open = open && !pipe->IsCheckValveClosed({a->Get_p(), b->Get_p(), a->Get_h(), b->Get_h()});
            }
            if (auto *pump = dynamic_cast<EpanetPumpConfigurable *>(link))
                open = open && pump->GetOperatingSpeed() > 0.0;
            active.push_back(open);
            flows.push_back(open ? link->Get_Q() : 0.0);
        }
        if (!tracer_ && !quality_age_ && control_.empty()) return flows;
        // Regularization leakage can split across parallel paths, so leaf
        // pruning alone is insufficient. Its total magnitude bounds the
        // continuation flow that can be sustained solely by closed links.
        double leakage_budget = 0.0;
        for (std::size_t i = 0; i < links.size(); ++i)
            if (!active[i]) leakage_budget += std::abs(links[i]->Get_Q());
        leakage_budget = std::min(leakage_budget, 1.0e-8); // at most 0.00001 L/s
        if (leakage_budget > 0.0)
            for (double &flow : flows)
                if (std::abs(flow) <= leakage_budget) flow = 0.0;
        // Closed-valve penalty flow also appears in adjacent dead-end pipes.
        // Prune zero-demand leaves: continuity requires exactly zero physical
        // flow there. Reservoir/tank boundaries and consuming nodes are kept.
        std::map<std::string, std::size_t> index;
        for (std::size_t i = 0; i < system.cspok.size(); ++i) index[system.cspok[i]->Get_nev()] = i;
        std::vector<std::vector<std::size_t>> incident(index.size());
        std::vector<std::size_t> degree(index.size(), 0), from(links.size()), to(links.size());
        std::vector<bool> boundary(index.size(), false), removed(links.size(), false);
        for (const auto &r : reservoir_definitions_) boundary.at(index.at(r.id)) = true;
        for (const auto &t : tank_definitions_) boundary.at(index.at(t.id)) = true;
        for (std::size_t i = 0; i < links.size(); ++i) {
            from[i] = index.at(links[i]->Get_Cspe_Nev()); to[i] = index.at(links[i]->Get_Cspv_Nev());
            if (!active[i]) { removed[i] = true; continue; }
            incident[from[i]].push_back(i); incident[to[i]].push_back(i);
            ++degree[from[i]]; ++degree[to[i]];
        }
        std::vector<std::size_t> pending;
        const auto leaf = [&](std::size_t n) {
            return !boundary[n] && degree[n] == 1 && std::abs(system.cspok[n]->Get_dprop("demand")) < 1e-12;
        };
        for (std::size_t n = 0; n < degree.size(); ++n) if (leaf(n)) pending.push_back(n);
        while (!pending.empty()) {
            const auto n = pending.back(); pending.pop_back();
            if (!leaf(n)) continue;
            for (auto e : incident[n]) if (!removed[e]) {
                removed[e] = true; flows[e] = 0.0;
                --degree[from[e]]; --degree[to[e]];
                const auto other = from[e] == n ? to[e] : from[e];
                if (leaf(other)) pending.push_back(other);
                break;
            }
        }
        bool suppressed = false;
        for (std::size_t i = 0; i < flows.size(); ++i)
            suppressed = suppressed || (flows[i] == 0.0 && std::abs(links[i]->Get_Q()) > 1e-12);
        if (suppressed && warning_keys_.insert("QUALITY.CLOSED_FLOW").second)
            diagnostics::warning("QUALITY.CLOSED_FLOW", "Closed-link numerical leakage and zero-demand dead-end continuation flows are excluded from quality transport.");
        return flows;
    }
    void validate_tracer(const std::map<std::string, Csomopont *> &nodes) const {
        for (const auto &entry : initial_age_s_)
            if (!nodes.count(entry.first))
                throw diagnostics::Error("QUALITY.AGE_INITIAL", "Unknown initial-age node: " + entry.first, diagnostics::input_error);
        if (!tracer_ && control_.empty()) return;
        if (!trace_node_.empty() && !nodes.count(trace_node_))
            throw diagnostics::Error("QUALITY.TRACE_NODE", "Unknown trace node: " + trace_node_, diagnostics::input_error);
        for (const auto &entry : chemical_sources_) {
            if (!nodes.count(entry.first) || !std::isfinite(entry.second.strength_si) || entry.second.strength_si < 0.0)
                throw diagnostics::Error("QUALITY.SOURCE", "Invalid quality source at node '" + entry.first + "'.", diagnostics::input_error);
            if (!epanet_input::no_pattern(entry.second.pattern_id, patterns_.count(entry.second.pattern_id))) {
                const auto pattern = patterns_.find(entry.second.pattern_id);
                if (pattern == patterns_.end() || std::any_of(pattern->second.begin(), pattern->second.end(), [](double v){return !std::isfinite(v) || v < 0.0;}))
                    throw diagnostics::Error("QUALITY.SOURCE_PATTERN", "Invalid quality source pattern at node '" + entry.first + "'.", diagnostics::input_error);
            }
        }
        for (const auto &entry : initial_quality_kgm3_)
            if (!nodes.count(entry.first) || !std::isfinite(entry.second) || entry.second < 0.0)
                throw diagnostics::Error("QUALITY.INITIAL", "Invalid initial quality value at node '" + entry.first + "'.", diagnostics::input_error);
    }
    void write_quality_metadata(std::ostream &out, const std::string &mode) const {
        const auto definition = quality_age_ ? quality::Definition::water_age() : quality_definition_;
        const auto &q = definition.quantities.front();
        out << nlohmann::json({{"schema", 1}, {"model", definition.id},
            {"mode", mode}, {"quantity", q.id}, {"unit", q.unit},
            {"trace_node", trace_node_}, {"tank_steady_policy", quality_age_ ? "frozen_volume_age_balance" : (control_.empty() ? "prescribed_initial_boundary" : "frozen_volume_quality_balance")},
            {"closed_link_transport", "zero"},
            {"input_hydraulic_duration_s", input_duration_s_},
            {"quality_duration_s", mode == "eps" ? duration_s_ : 0},
            {"hydraulic_extension", control_.empty() ? "none" : "hold_last_state"}}).dump() << '\n';
    }
    static void write_quality_frame(std::ostream &out, long long time,
        const std::vector<std::string> &nodes, const std::vector<std::string> &links,
        const std::vector<double> &nv, const std::vector<double> &lv,
        const std::vector<std::string> &status, const std::vector<double> &flows) {
        nlohmann::json frame = {{"time_s", time}, {"nodes", nlohmann::json::object()}, {"links", nlohmann::json::object()}};
        for (std::size_t i = 0; i < nodes.size(); ++i)
            frame["nodes"][nodes[i]] = {{"value", nv.at(i)}, {"status", status.at(i)}};
        for (std::size_t i = 0; i < links.size(); ++i)
            frame["links"][links[i]] = {{"value", lv.at(i)}, {"aggregation", "volume_average"},
                {"transport_flow_m3s", flows.at(i)},
                {"status", !status.empty() && status.front() == "hydraulic_failure" ? "hydraulic_failure" :
                    (!std::isfinite(lv.at(i)) ? "unbounded_age" : (std::abs(flows.at(i)) <= 1e-12 ? "no_exchange" : "valid"))}};
        out << frame.dump() << '\n';
    }
    quality::Definition quality_definition_;
    bool tracer_ = false;
    std::string trace_node_;
    std::map<std::string, double> initial_age_s_;
    std::string filename_;
    std::map<std::string, std::vector<Record> > sections_;
    std::map<std::string, std::vector<double> > patterns_;
    std::map<std::string, std::vector<DemandComponent> > demands_;
    std::map<std::string, double> initial_quality_kgm3_;
    std::map<std::string, ChemicalSourceDefinition> chemical_sources_;
    std::map<std::string, double> tank_bulk_per_s_;
    std::map<std::string, double> pipe_bulk_per_s_;
    std::map<std::string, double> pipe_wall_mps_;
    std::vector<TankState> tank_definitions_;
    std::vector<ReservoirState> reservoir_definitions_;
    std::vector<SimpleControl> controls_;
    EpanetRuleEngine rule_engine_;
    std::map<std::string, RuleStatus> initial_status_;
    std::map<std::string, double> initial_settings_;
    std::map<std::string, double> controlled_pump_settings_;
    std::vector<std::string> warnings_;
    std::set<std::string> warning_keys_;
    std::set<std::string> missing_patterns_;
    std::string flow_units_;
    std::string default_pattern_;
    double demand_multiplier_;
    std::string pressure_units_;
    double specific_gravity_;
    long long start_clock_s_;
    long long duration_s_;
    long long hydraulic_step_s_;
    long long pattern_step_s_;
    long long pattern_start_s_;
    long long report_step_s_;
    long long report_start_s_;
    long long rule_step_s_;
    long long quality_timestep_s_;
    bool quality_age_;
    bool quality_chemical_;
    std::string chemical_name_;
    std::string chemical_units_;
    double bulk_order_;
    double wall_order_;
    double global_bulk_per_s_;
    double global_wall_mps_;

    void parse_file() {
        std::ifstream input(filename_.c_str());
        if (!input)
            throw std::runtime_error("Cannot open EPANET input file: " + filename_);
        std::string section;
        std::string line;
        std::size_t line_number = 0;
        while (std::getline(input, line)) {
            ++line_number;
            const std::size_t comment = line.find(';');
            const std::string data = trim(line.substr(0, comment));
            if (data.empty())
                continue;
            if (data.front() == '[' && data.back() == ']') {
                section = upper(trim(data.substr(1, data.size() - 2)));
                continue;
            }
            sections_[section].push_back(Record{line_number, split_fields(data)});
        }
    }

    const std::vector<Record> &records(const std::string &section) const {
        static const std::vector<Record> empty;
        const auto found = sections_.find(section);
        return found == sections_.end() ? empty : found->second;
    }

    void parse_options() {
        for (const Record &record : records("OPTIONS")) {
            if (record.fields.size() < 2)
                continue;
            const std::string key = upper(record.fields[0]);
            if (key == "UNITS")
                flow_units_ = upper(record.fields[1]) == "SI" ? "LPS" : upper(record.fields[1]);
            else if (key == "PATTERN")
                default_pattern_ = record.fields[1];
            else if (record.fields.size() > 2 && key == "DEMAND" &&
                     upper(record.fields[1]) == "MULTIPLIER")
                demand_multiplier_ = parse_number(record.fields[2], "DEMAND MULTIPLIER");
            else if (key == "PRESSURE")
                pressure_units_ = upper(record.fields[1]);
            else if (key == "QUALITY") {
                const std::string mode = upper(record.fields[1]);
                quality_age_ = mode == "AGE";
                quality_chemical_ = mode != "NONE" && mode != "AGE";
                tracer_ = mode == "TRACER" || mode == "TRACE";
                if (mode == "TRACE") {
                    if (record.fields.size() != 3)
                        throw diagnostics::Error("QUALITY.TRACE_NODE", "QUALITY TRACE requires a node ID.", diagnostics::input_error);
                    trace_node_ = record.fields[2];
                }
                if (quality_chemical_ && mode != "TRACE") {
                    const std::size_t name_index = mode == "CHEMICAL" ? 2 : 1;
                    chemical_name_ = record.fields.size() > name_index
                        ? record.fields[name_index] : "CHEMICAL";
                    chemical_units_ = record.fields.size() > name_index + 1
                        ? record.fields[name_index + 1] : "mg/L";
                }
            }
            else if (record.fields.size() > 2 && key == "SPECIFIC" &&
                     upper(record.fields[1]) == "GRAVITY")
                specific_gravity_ = parse_number(record.fields[2], "SPECIFIC GRAVITY");
        }
        if (pressure_units_.empty())
            pressure_units_ = us_units(flow_units_) ? "PSI" : "METERS";
        if (specific_gravity_ <= 0.0)
            throw std::runtime_error("EPANET specific gravity must be positive.");
    }

    void parse_times() {
        for (const Record &record : records("TIMES")) {
            if (record.fields.size() < 2)
                continue;
            const std::string first = upper(record.fields[0]);
            if (first == "DURATION")
                duration_s_ = parse_duration_seconds(record.fields, 1, "[TIMES]");
            else if (record.fields.size() > 2 && first == "HYDRAULIC" &&
                     upper(record.fields[1]) == "TIMESTEP")
                hydraulic_step_s_ = parse_duration_seconds(record.fields, 2, "[TIMES]");
            else if (record.fields.size() > 2 && first == "PATTERN" &&
                     upper(record.fields[1]) == "TIMESTEP")
                pattern_step_s_ = parse_duration_seconds(record.fields, 2, "[TIMES]");
            else if (record.fields.size() > 2 && first == "PATTERN" &&
                     upper(record.fields[1]) == "START")
                pattern_start_s_ = parse_duration_seconds(record.fields, 2, "[TIMES]");
            else if (record.fields.size() > 2 && first == "REPORT" &&
                     upper(record.fields[1]) == "TIMESTEP")
                report_step_s_ = parse_duration_seconds(record.fields, 2, "[TIMES]");
            else if (record.fields.size() > 2 && first == "REPORT" &&
                     upper(record.fields[1]) == "START")
                report_start_s_ = parse_duration_seconds(record.fields, 2, "[TIMES]");
            else if (record.fields.size() > 2 && first == "QUALITY" &&
                     upper(record.fields[1]) == "TIMESTEP")
                quality_timestep_s_ = parse_duration_seconds(record.fields, 2, "[TIMES]");
            else if (record.fields.size() > 2 && first == "RULE" &&
                     upper(record.fields[1]) == "TIMESTEP")
                rule_step_s_ = parse_duration_seconds(record.fields, 2, "[TIMES] RULE TIMESTEP");
            else if (record.fields.size() > 2 && first == "START" &&
                     upper(record.fields[1]) == "CLOCKTIME")
                start_clock_s_ = parse_clock_seconds(record.fields, 2, "[TIMES] START CLOCKTIME");
        }
        if (rule_step_s_ <= 0)
            rule_step_s_ = std::max(1LL, hydraulic_step_s_ / 10);
    }

    void parse_patterns() {
        for (const Record &record : records("PATTERNS")) {
            if (record.fields.size() < 2)
                continue;
            std::vector<double> &pattern = patterns_[record.fields[0]];
            for (std::size_t i = 1; i < record.fields.size(); ++i)
                pattern.push_back(parse_number(record.fields[i], "[PATTERNS]"));
        }
    }

    void parse_demands() {
        std::set<std::string> overridden_junctions;
        for (const Record &record : records("DEMANDS"))
            if (record.fields.size() >= 2)
                overridden_junctions.insert(record.fields[0]);
        for (const Record &record : records("JUNCTIONS")) {
            if (record.fields.size() < 2)
                continue;
            const double base = record.fields.size() > 2
                ? parse_number(record.fields[2], "[JUNCTIONS]") : 0.0;
            const std::string pattern = record.fields.size() > 3
                ? record.fields[3] : default_pattern_;
            if (overridden_junctions.count(record.fields[0]) == 0)
                demands_[record.fields[0]].push_back(
                    DemandComponent{flow_to_m3_per_hour(base, flow_units_), pattern});
        }
        for (const Record &record : records("DEMANDS")) {
            if (record.fields.size() < 2)
                continue;
            const std::string pattern = record.fields.size() > 2
                ? record.fields[2] : default_pattern_;
            demands_[record.fields[0]].push_back(
                DemandComponent{flow_to_m3_per_hour(
                    parse_number(record.fields[1], "[DEMANDS]"), flow_units_), pattern});
        }
    }

    double concentration_to_si(double value) {
        const std::string unit = upper(chemical_units_);
        if (unit == "MG/L" || unit == "MG/LITER" || unit == "MG/LITRE")
            return value * 1.0e-3;
        if (unit == "UG/L" || unit == "UG/LITER" || unit == "UG/LITRE")
            return value * 1.0e-6;
        if (unit == "KG/M3" || unit == "KG/M^3")
            return value;
        warn("OPTIONS", "QUALITY", 0,
             "Unknown chemical concentration unit '" + chemical_units_ +
             "'; values were interpreted as mg/L and converted to SI kg/m3.");
        return value * 1.0e-3;
    }

    double mass_source_to_si(double value) {
        const std::string unit = upper(chemical_units_);
        if (unit == "UG/L" || unit == "UG/LITER" || unit == "UG/LITRE")
            return value * 1.0e-9 / 60.0;
        if (unit == "KG/M3" || unit == "KG/M^3")
            return value / 60.0;
        // EPANET MASS sources use mass/minute; mg/min is paired with the
        // conventional mg/L chemical concentration declaration.
        return value * 1.0e-6 / 60.0;
    }

    void parse_quality() {
        for (const Record &record : records("QUALITY")) {
            if (!control_.empty() && (quality_age_ || control_.contains("initial_concentration_mg_l"))) continue;
            if (quality_age_ && !quality_chemical_ && record.fields.size() >= 2) {
                const double hours = parse_number(record.fields[1], "initial water age");
                if (!std::isfinite(hours * 3600.0) || hours < 0.0)
                    throw diagnostics::Error("QUALITY.AGE_INITIAL", "Initial age must be finite and non-negative hours.", diagnostics::input_error);
                initial_age_s_[record.fields[0]] = hours * 3600.0;
                continue;
            }
            if (trace_node_.empty() && record.fields.size() >= 2)
                initial_quality_kgm3_[record.fields[0]] = concentration_to_si(
                    parse_number(record.fields[1], "[QUALITY]"));
        }
        for (const Record &record : records("SOURCES")) {
            if (!control_.empty() && control_.contains("sources")) continue;
            if (!trace_node_.empty() || (quality_age_ && !quality_chemical_)) continue;
            if (record.fields.size() < 3) {
                warn("SOURCES", record.fields.empty() ? "" : record.fields[0],
                     record.line_number, "Incomplete chemical source was ignored.");
                continue;
            }
            const std::string type = upper(record.fields[1]);
            ChemicalSourceDefinition source;
            if (type == "CONCEN")
                source.type = EpanetChemicalSourceType::Concentration;
            else if (type == "MASS")
                source.type = EpanetChemicalSourceType::Mass;
            else if (type == "SETPOINT")
                source.type = EpanetChemicalSourceType::Setpoint;
            else if (type == "FLOWPACED")
                source.type = EpanetChemicalSourceType::FlowPaced;
            else {
                warn("SOURCES", record.fields[0], record.line_number,
                     "Unknown source type '" + record.fields[1] + "' was ignored.");
                continue;
            }
            const double raw = parse_number(record.fields[2], "[SOURCES]");
            // EPANET MASS source strength is mass/minute; the other source
            // strengths use the configured concentration unit.
            source.strength_si = source.type == EpanetChemicalSourceType::Mass
                ? mass_source_to_si(raw) : concentration_to_si(raw);
            if (record.fields.size() > 3)
                source.pattern_id = record.fields[3];
            chemical_sources_[record.fields[0]] = source;
        }
        for (const Record &record : records("REACTIONS")) {
            if (!control_.empty()) continue;
            if (record.fields.size() < 3)
                continue;
            const std::string first = upper(record.fields[0]);
            const std::string second = upper(record.fields[1]);
            const double value = parse_number(record.fields[2], "[REACTIONS]");
            if (first == "ORDER" && second == "BULK")
                bulk_order_ = value;
            else if (first == "ORDER" && second == "WALL")
                wall_order_ = value;
            else if (first == "GLOBAL" && second == "BULK")
                global_bulk_per_s_ = value / 86400.0;
            else if (first == "GLOBAL" && second == "WALL")
                global_wall_mps_ = length_to_metres(value, us_units(flow_units_)) / 86400.0;
            else if (first == "TANK")
                tank_bulk_per_s_[record.fields[1]] = value / 86400.0;
            else if (first == "BULK")
                pipe_bulk_per_s_[record.fields[1]] = value / 86400.0;
            else if (first == "WALL")
                pipe_wall_mps_[record.fields[1]] =
                    length_to_metres(value, us_units(flow_units_)) / 86400.0;
        }
        if (quality_chemical_ && !tracer_ && (std::abs(bulk_order_ - 1.0) > 1.0e-12 ||
            std::abs(wall_order_ - 1.0) > 1.0e-12))
            warn("REACTIONS", "ORDER", 0,
                 "STACI chemical EPS currently applies first-order bulk and wall reactions.");
    }

    void parse_boundaries() {
        const bool is_us = us_units(flow_units_);
        for (const Record &record : records("TANKS")) {
            if (record.fields.size() < 7)
                continue;
            const double diameter = diameter_to_metres(
                parse_number(record.fields[5], "[TANKS] diameter"), is_us);
            std::vector<std::pair<double, double> > volume_curve;
            const std::string curve_id = record.fields.size() > 7
                ? record.fields[7] : "";
            if (!curve_id.empty() && curve_id != "*") {
                for (const Record &curve_record : records("CURVES")) {
                    if (curve_record.fields.size() >= 3 &&
                        curve_record.fields[0] == curve_id) {
                        volume_curve.emplace_back(
                            length_to_metres(parse_number(
                                curve_record.fields[1], "[CURVES] tank level"), is_us),
                            volume_to_m3(parse_number(
                                curve_record.fields[2], "[CURVES] tank volume"), is_us));
                    }
                }
                bool valid = volume_curve.size() >= 2;
                for (std::size_t index = 1; valid && index < volume_curve.size(); ++index)
                    valid = volume_curve[index].first > volume_curve[index - 1].first &&
                            volume_curve[index].second > volume_curve[index - 1].second;
                if (!valid) {
                    warn("TANKS", record.fields[0], record.line_number,
                         "Volume curve '" + curve_id +
                         "' is missing or is not strictly increasing; the cylindrical diameter is used.");
                    volume_curve.clear();
                }
            }
            const double min_level = length_to_metres(
                parse_number(record.fields[3], "[TANKS] minimum level"), is_us);
            const double max_level = length_to_metres(
                parse_number(record.fields[4], "[TANKS] maximum level"), is_us);
            if (!volume_curve.empty() &&
                (volume_curve.front().first > min_level ||
                 volume_curve.back().first < max_level))
                warn("TANKS", record.fields[0], record.line_number,
                     "Volume curve '" + curve_id +
                     "' does not span the complete operating level range; endpoint segments are extrapolated.");
            tank_definitions_.push_back(TankState{
                record.fields[0],
                length_to_metres(parse_number(record.fields[2], "[TANKS] initial level"), is_us),
                min_level,
                max_level,
                3.14159265358979323846 * diameter * diameter / 4.0,
                volume_to_m3(parse_number(record.fields[6], "[TANKS] minimum volume"), is_us),
                std::move(volume_curve),
                nullptr});
        }
        for (const Record &record : records("RESERVOIRS")) {
            if (record.fields.size() < 2)
                continue;
            reservoir_definitions_.push_back(ReservoirState{
                record.fields[0],
                length_to_metres(parse_number(record.fields[1], "[RESERVOIRS]"), is_us),
                record.fields.size() > 2 ? record.fields[2] : "",
                nullptr});
        }
    }

    void parse_controls() {
        const bool is_us = us_units(flow_units_);
        std::set<std::string> tank_ids;
        for (const TankState &tank : tank_definitions_)
            tank_ids.insert(tank.id);
        for (const Record &record : records("CONTROLS")) {
            // Some INP exporters use VALVE in place of the generic LINK
            // keyword. Both use the same action and event scheduling path.
            const std::string object = record.fields.empty() ? "" : upper(record.fields[0]);
            if (record.fields.size() < 5 || (object != "LINK" && object != "VALVE")) {
                warn("CONTROLS", record.fields.size() > 1 ? record.fields[1] : "",
                     record.line_number, "Invalid simple control syntax; control was ignored.");
                continue;
            }

            ControlAction action = ControlAction::Setting;
            double setting = 0.0;
            const std::string action_text = upper(record.fields[2]);
            if (action_text == "OPEN")
                action = ControlAction::Open;
            else if (action_text == "CLOSED")
                action = ControlAction::Closed;
            else if (action_text == "ACTIVE")
                action = ControlAction::Active;
            else {
                setting = parse_number(record.fields[2], "[CONTROLS] link setting");
                if (setting < 0.0 && !pressure_valve_setting(record.fields[1])) {
                    warn("CONTROLS", record.fields[1], record.line_number,
                         "Negative link setting was ignored.");
                    continue;
                }
            }

            const std::string trigger_keyword = upper(record.fields[3]);
            if (trigger_keyword == "IF" && record.fields.size() >= 8 &&
                upper(record.fields[4]) == "NODE" &&
                (upper(record.fields[6]) == "ABOVE" || upper(record.fields[6]) == "BELOW")) {
                const std::string node_id = record.fields[5];
                double threshold = parse_number(record.fields[7], "[CONTROLS] node threshold");
                if (tank_ids.count(node_id) != 0) {
                    threshold = length_to_metres(threshold, is_us);
                } else if (pressure_units_ == "KPA") {
                    threshold *= 1000.0 / (1000.0 * specific_gravity_ * 9.81);
                } else if (pressure_units_ == "PSI") {
                    threshold *= 6894.757293168 / (1000.0 * specific_gravity_ * 9.81);
                } else if (pressure_units_ == "FEET") {
                    threshold *= 0.3048;
                } else if (pressure_units_ != "METERS") {
                    warn("CONTROLS", record.fields[1], record.line_number,
                         "Unknown pressure unit; node threshold was interpreted as metres of head.");
                }
                controls_.push_back(SimpleControl{
                    record.fields[1], action, setting,
                    upper(record.fields[6]) == "ABOVE"
                        ? ControlTrigger::NodeAbove : ControlTrigger::NodeBelow,
                    node_id, threshold, 0, record.line_number});
            } else if (trigger_keyword == "AT" && record.fields.size() >= 6 &&
                       upper(record.fields[4]) == "TIME") {
                const long long event_s = parse_time_seconds(record.fields[5]);
                if (event_s < 0) {
                    warn("CONTROLS", record.fields[1], record.line_number,
                         "Negative elapsed control time was ignored.");
                    continue;
                }
                controls_.push_back(SimpleControl{
                    record.fields[1], action, setting, ControlTrigger::ElapsedTime,
                    "", 0.0, event_s, record.line_number});
            } else if (trigger_keyword == "AT" && record.fields.size() >= 6 &&
                       upper(record.fields[4]) == "CLOCKTIME") {
                controls_.push_back(SimpleControl{
                    record.fields[1], action, setting, ControlTrigger::ClockTime,
                    "", 0.0,
                    parse_clock_seconds(record.fields, 5, "[CONTROLS] CLOCKTIME"),
                    record.line_number});
            } else {
                warn("CONTROLS", record.fields[1], record.line_number,
                     "Invalid simple control trigger; control was ignored.");
            }
        }
    }

    double pressure_to_head_m(double value) const {
        if (pressure_units_ == "KPA")
            return value * 1000.0 / (1000.0 * specific_gravity_ * 9.81);
        if (pressure_units_ == "PSI")
            return value * 6894.757293168 / (1000.0 * specific_gravity_ * 9.81);
        if (pressure_units_ == "FEET")
            return value * 0.3048;
        return value;
    }

    static RuleRelation parse_rule_relation(const std::string &text) {
        const std::string value = upper(text);
        if (value == "=" || value == "IS") return RuleRelation::Equal;
        if (value == "<>" || value == "NOT") return RuleRelation::NotEqual;
        if (value == "<" || value == "BELOW") return RuleRelation::Less;
        if (value == "<=") return RuleRelation::LessEqual;
        if (value == ">" || value == "ABOVE") return RuleRelation::Greater;
        if (value == ">=") return RuleRelation::GreaterEqual;
        throw std::runtime_error("Unknown rule relation '" + text + "'.");
    }

    static RuleVariable parse_rule_variable(const std::string &text) {
        const std::string value = upper(text);
        if (value == "DEMAND") return RuleVariable::Demand;
        if (value == "HEAD" || value == "GRADE") return RuleVariable::Head;
        if (value == "PRESSURE") return RuleVariable::Pressure;
        if (value == "LEVEL") return RuleVariable::Level;
        if (value == "FILLTIME") return RuleVariable::FillTime;
        if (value == "DRAINTIME") return RuleVariable::DrainTime;
        if (value == "FLOW") return RuleVariable::Flow;
        if (value == "STATUS") return RuleVariable::Status;
        if (value == "SETTING") return RuleVariable::Setting;
        if (value == "TIME") return RuleVariable::Time;
        if (value == "CLOCKTIME") return RuleVariable::ClockTime;
        throw std::runtime_error("Unknown rule variable '" + text + "'.");
    }

    RulePremise parse_rule_premise(const Record &record, RuleLogic logic) const {
        if (record.fields.size() < 5)
            throw std::runtime_error("Incomplete rule premise.");
        const std::string object = upper(record.fields[1]);
        const bool system = object == "SYSTEM";
        const std::size_t variable_index = system ? 2 : 3;
        const std::size_t relation_index = system ? 3 : 4;
        const std::size_t value_index = system ? 4 : 5;
        if (value_index >= record.fields.size())
            throw std::runtime_error("Incomplete rule premise.");
        static const std::set<std::string> valid_objects = {
            "SYSTEM", "NODE", "JUNCTION", "RESERVOIR", "TANK",
            "LINK", "PIPE", "PUMP", "VALVE"};
        if (valid_objects.count(object) == 0)
            throw std::runtime_error("Unknown rule object '" + object + "'.");

        const RuleVariable variable = parse_rule_variable(record.fields[variable_index]);
        const RuleRelation relation = parse_rule_relation(record.fields[relation_index]);
        const bool node_object = object == "NODE" || object == "JUNCTION" ||
            object == "RESERVOIR" || object == "TANK";
        const bool link_object = object == "LINK" || object == "PIPE" ||
            object == "PUMP" || object == "VALVE";
        if (system && variable != RuleVariable::Demand && variable != RuleVariable::Time &&
            variable != RuleVariable::ClockTime)
            throw std::runtime_error("Invalid SYSTEM rule variable.");
        if (node_object && variable != RuleVariable::Demand && variable != RuleVariable::Head &&
            variable != RuleVariable::Pressure && variable != RuleVariable::Level &&
            variable != RuleVariable::FillTime && variable != RuleVariable::DrainTime)
            throw std::runtime_error("Invalid node rule variable.");
        if (link_object && variable != RuleVariable::Flow && variable != RuleVariable::Status &&
            variable != RuleVariable::Setting)
            throw std::runtime_error("Invalid link rule variable.");

        RulePremise premise{logic, object, system ? "" : record.fields[2], variable,
                            relation, 0.0, 1.0e-3, RuleStatus::Closed, false,
                            record.line_number};
        const std::string raw_value = upper(record.fields[value_index]);
        if (variable == RuleVariable::Status) {
            if (relation != RuleRelation::Equal && relation != RuleRelation::NotEqual)
                throw std::runtime_error("STATUS premises require IS, NOT, =, or <>.");
            premise.status_value = true;
            if (raw_value == "OPEN") premise.status = RuleStatus::Open;
            else if (raw_value == "CLOSED") premise.status = RuleStatus::Closed;
            else if (raw_value == "ACTIVE") premise.status = RuleStatus::Active;
            else throw std::runtime_error("Unknown rule status '" + raw_value + "'.");
            return premise;
        }
        if (variable == RuleVariable::ClockTime) {
            premise.value = static_cast<double>(
                parse_clock_seconds(record.fields, value_index, "[RULES] CLOCKTIME"));
            return premise;
        }
        if (variable == RuleVariable::Time) {
            premise.value = static_cast<double>(
                parse_duration_seconds(record.fields, value_index, "[RULES] TIME"));
            return premise;
        }

        double value = parse_number(record.fields[value_index], "[RULES]");
        if (variable == RuleVariable::Demand) {
            value = flow_to_m3_per_hour(value, flow_units_);
            premise.tolerance = flow_to_m3_per_hour(1.0e-3, flow_units_);
        } else if (variable == RuleVariable::Flow) {
            value = flow_to_m3_per_hour(value, flow_units_) / 3600.0;
            premise.tolerance = flow_to_m3_per_hour(1.0e-3, flow_units_) / 3600.0;
        } else if (variable == RuleVariable::Head || variable == RuleVariable::Level) {
            value = length_to_metres(value, us_units(flow_units_));
            premise.tolerance = length_to_metres(1.0e-3, us_units(flow_units_));
        } else if (variable == RuleVariable::Pressure) {
            value = pressure_to_head_m(value);
            premise.tolerance = pressure_to_head_m(1.0e-3);
        } else if (variable == RuleVariable::FillTime || variable == RuleVariable::DrainTime) {
            value *= 3600.0;
            premise.tolerance = 3.6;
        }
        premise.value = value;
        return premise;
    }

    bool pressure_valve_setting(const std::string& id) const {
        for(const auto& valve:records("VALVES"))
            if(valve.fields.size()>4 && valve.fields[0]==id)
                return upper(valve.fields[4])=="PRV" || upper(valve.fields[4])=="PSV";
        return false;
    }

    RuleAction parse_rule_action(const Record &record) const {
        if (record.fields.size() != 6 ||
            (upper(record.fields[4]) != "IS" && record.fields[4] != "="))
            throw std::runtime_error("Invalid rule action syntax.");
        const std::string object = upper(record.fields[1]);
        if (object != "LINK" && object != "PIPE" && object != "PUMP" && object != "VALVE")
            throw std::runtime_error("Rule action must target a link.");
        const std::string attribute = upper(record.fields[3]);
        if (attribute != "STATUS" && attribute != "SETTING")
            throw std::runtime_error("Rule action requires STATUS or SETTING.");
        const std::string value = upper(record.fields[5]);
        if (value == "OPEN")
            return RuleAction{record.fields[2], ControlAction::Open, 0.0, record.line_number};
        if (value == "CLOSED")
            return RuleAction{record.fields[2], ControlAction::Closed, 0.0, record.line_number};
        if (value == "ACTIVE")
            return RuleAction{record.fields[2], ControlAction::Active, 0.0, record.line_number};
        const double setting = parse_number(record.fields[5], "[RULES] action setting");
        if (setting < 0.0 && !pressure_valve_setting(record.fields[2]))
            throw std::runtime_error("Negative rule settings are supported only for PRV/PSV pressure valves.");
        return RuleAction{record.fields[2], ControlAction::Setting, setting,
                          record.line_number};
    }

    void parse_rules() {
        enum class Phase { None, Premises, ThenActions, ElseActions };
        EpanetRule current;
        Phase phase = Phase::None;
        std::size_t rule_line = 0;
        auto finish_rule = [&]() {
            if (current.id.empty())
                return;
            if (current.premises.empty() || current.then_actions.empty())
                warn("RULES", current.id, rule_line,
                     "Rule requires at least IF and THEN clauses; it was ignored.");
            else
                rule_engine_.add(std::move(current));
            current = EpanetRule{};
            phase = Phase::None;
        };

        for (const Record &record : records("RULES")) {
            if (record.fields.empty())
                continue;
            const std::string keyword = upper(record.fields[0]);
            try {
                if (keyword == "RULE") {
                    finish_rule();
                    if (record.fields.size() < 2)
                        throw std::runtime_error("RULE requires an ID.");
                    current.id = record.fields[1];
                    rule_line = record.line_number;
                } else if (current.id.empty()) {
                    throw std::runtime_error("Clause appears before RULE.");
                } else if (keyword == "IF") {
                    phase = Phase::Premises;
                    current.premises.push_back(parse_rule_premise(record, RuleLogic::And));
                } else if (keyword == "OR") {
                    if (phase != Phase::Premises)
                        throw std::runtime_error("OR is only valid between premises.");
                    current.premises.push_back(parse_rule_premise(record, RuleLogic::Or));
                } else if (keyword == "THEN") {
                    phase = Phase::ThenActions;
                    current.then_actions.push_back(parse_rule_action(record));
                } else if (keyword == "ELSE") {
                    phase = Phase::ElseActions;
                    current.else_actions.push_back(parse_rule_action(record));
                } else if (keyword == "AND") {
                    if (phase == Phase::Premises)
                        current.premises.push_back(parse_rule_premise(record, RuleLogic::And));
                    else if (phase == Phase::ThenActions)
                        current.then_actions.push_back(parse_rule_action(record));
                    else if (phase == Phase::ElseActions)
                        current.else_actions.push_back(parse_rule_action(record));
                    else
                        throw std::runtime_error("Misplaced AND clause.");
                } else if (keyword == "PRIORITY") {
                    if (record.fields.size() < 2)
                        throw std::runtime_error("PRIORITY requires a value.");
                    current.priority = parse_number(record.fields[1], "[RULES] PRIORITY");
                } else {
                    throw std::runtime_error("Unknown rule clause '" + keyword + "'.");
                }
            } catch (const std::exception &error) {
                warn("RULES", current.id, record.line_number, error.what());
            }
        }
        finish_rule();
    }

    void parse_status() {
        std::set<std::string> pump_ids;
        for (const Record &pump : records("PUMPS"))
            if (!pump.fields.empty()) pump_ids.insert(pump.fields[0]);
        for (const Record &record : records("STATUS")) {
            if (record.fields.size() < 2)
                continue;
            const std::string status = upper(record.fields[1]);
            if (status == "OPEN") {
                initial_status_[record.fields[0]] = RuleStatus::Open;
                // EPANET OPEN resets a pump to unit speed; CLOSED retains it.
                if (pump_ids.count(record.fields[0])) initial_settings_[record.fields[0]] = 1.0;
            }
            else if (status == "CLOSED")
                initial_status_[record.fields[0]] = RuleStatus::Closed;
            else if (status == "ACTIVE")
                initial_status_[record.fields[0]] = RuleStatus::Active;
            else {
                const double setting = parse_number(record.fields[1], "[STATUS]");
                if (setting < 0.0 && !pressure_valve_setting(record.fields[0]))
                    warn("STATUS", record.fields[0], record.line_number,
                         "Negative link settings are not supported.");
                else {
                    initial_settings_[record.fields[0]] = setting;
                    if (pump_ids.count(record.fields[0]))
                        initial_status_[record.fields[0]] = setting > 0.0
                            ? RuleStatus::Open : RuleStatus::Closed;
                }
            }
        }
    }

    double pattern_value(const std::string &pattern_id, long long time_s) {
        if (epanet_input::no_pattern(pattern_id, patterns_.count(pattern_id)))
            return 1.0;
        const auto found = patterns_.find(pattern_id);
        if (found == patterns_.end() || found->second.empty()) {
            if (missing_patterns_.insert(pattern_id).second)
                warn("PATTERNS", pattern_id, 0, "Referenced pattern was not found; multiplier 1.0 was used.");
            return 1.0;
        }
        const long long shifted = std::max(0LL, time_s + pattern_start_s_);
        const std::size_t index = static_cast<std::size_t>(shifted / pattern_step_s_) %
                                  found->second.size();
        return found->second[index];
    }

    void apply_demands(const std::map<std::string, Csomopont *> &nodes,
                       long long time_s) {
        for (const auto &node_demands : demands_) {
            const auto node = nodes.find(node_demands.first);
            if (node == nodes.end())
                continue;
            double demand = 0.0;
            for (const DemandComponent &component : node_demands.second)
                demand += component.base_m3_per_hour *
                          pattern_value(component.pattern_id, time_s);
            node->second->Set_dprop("demand", demand * demand_multiplier_);
        }
    }

    void apply_reservoir_heads(std::vector<ReservoirState> &reservoirs,
                               long long time_s) {
        for (ReservoirState &reservoir : reservoirs)
            reservoir.boundary->Set_dprop(
                "head", reservoir.base_head_m * pattern_value(reservoir.pattern_id, time_s));
    }

    void apply_pump_speeds(const std::map<std::string, Agelem *> &links,
                           long long time_s) {
        for (const auto &link : links) {
            auto *pump = dynamic_cast<EpanetPumpConfigurable *>(link.second);
            if (pump == nullptr)
                continue;
            const EpanetPumpMetadata &metadata = pump->GetEpanetPumpMetadata();
            double speed = !metadata.speed_pattern_id.empty()
                ? pattern_value(metadata.speed_pattern_id, time_s)
                : (metadata.initial_setting_specified
                       ? metadata.initial_setting : metadata.base_speed);
            const auto controlled = controlled_pump_settings_.find(link.first);
            if (controlled != controlled_pump_settings_.end())
                speed = controlled->second;
            pump->SetOperatingSpeed(speed);
        }
    }

    bool apply_control_action(const SimpleControl &control,
                              const std::map<std::string, Agelem *> &links,
                              const std::string &section = "CONTROLS") {
        const auto found = links.find(control.link_id);
        if (found == links.end()) {
            warn(section, control.link_id, control.line_number,
                 "Controlled link was not found in the imported STACI system.");
            return false;
        }
        Agelem *link = found->second;
        const bool old_enabled = link->Is_enabled();
        auto *pump = dynamic_cast<EpanetPumpConfigurable *>(link);
        auto *valve = dynamic_cast<JelleggorbesFojtas *>(link);
        const double old_setting = pump != nullptr ? pump->GetOperatingSpeed()
            : (valve != nullptr ? valve->GetEpanetTcvSetting() : 0.0);
        const EpanetTcvStatus old_valve_status = valve == nullptr
            ? EpanetTcvStatus::Closed : valve->GetEpanetTcvStatus();

        if (control.action == ControlAction::Open) {
            if (valve != nullptr)
                valve->SetEpanetTcvStatus(EpanetTcvStatus::Open);
            else
                link->Set_enabled(true);
        } else if (control.action == ControlAction::Closed) {
            if (valve != nullptr)
                valve->SetEpanetTcvStatus(EpanetTcvStatus::Closed);
            else
                link->Set_enabled(false);
        } else if (control.action == ControlAction::Active) {
            if (valve == nullptr) {
                warn(section, control.link_id, control.line_number,
                     "ACTIVE status requires an imported EPANET valve; the control was ignored.");
                return false;
            }
            valve->SetEpanetTcvStatus(EpanetTcvStatus::Active);
        } else if (pump != nullptr) {
            pump->SetOperatingSpeed(control.setting);
            controlled_pump_settings_[control.link_id] = control.setting;
            link->Set_enabled(control.setting > 0.0);
        } else if (valve != nullptr) {
            valve->SetEpanetTcvSetting(control.setting);
        } else if (link->GetType() == "Cso") {
            link->Set_enabled(control.setting > 0.0);
        } else {
            warn(section, control.link_id, control.line_number,
                 "Numeric settings currently require a pipe, EPANET pump, or TCV; the control was ignored.");
            return false;
        }

        return link->Is_enabled() != old_enabled ||
               (pump != nullptr &&
                std::abs(pump->GetOperatingSpeed() - old_setting) > 1.0e-12) ||
               (valve != nullptr &&
                (std::abs(valve->GetEpanetTcvSetting() - old_setting) > 1.0e-12 ||
                 valve->GetEpanetTcvStatus() != old_valve_status));
    }

    bool time_control_is_active(const SimpleControl &control, long long time_s) const {
        if (control.trigger == ControlTrigger::ElapsedTime)
            return time_s == control.event_time_s;
        if (control.trigger == ControlTrigger::ClockTime)
            return (start_clock_s_ + time_s) % (24 * 3600) == control.event_time_s;
        return false;
    }

    long long scan_rules(const std::map<std::string, Agelem *> &links,
                         const std::map<std::string, Csomopont *> &nodes,
                         const std::vector<TankState> &tanks,
                         long long time_s, long long candidate_time_s) {
        std::vector<TankState> projected_tanks = tanks;
        long long projected_time_s = time_s;
        long long previous_check_s = time_s + 1;
        long long check_s = std::min(
            (time_s / rule_step_s_ + 1) * rule_step_s_, candidate_time_s);
        while (check_s > time_s && check_s <= candidate_time_s) {
            std::map<std::string, double> projected_levels;
            for (TankState &tank : projected_tanks) {
                tank.level_m = projected_tank_level(tank, static_cast<double>(check_s - projected_time_s));
                projected_levels[tank.id] = tank.level_m;
            }
            projected_time_s = check_s;

            const EpanetRuleEngine::NumericLookup numeric_lookup =
                [&](const RulePremise &premise, double &value) -> bool {
                    if (premise.object == "SYSTEM" && premise.variable == RuleVariable::Demand) {
                        value = 0.0;
                        for (const auto &node : nodes)
                            value += node.second->Get_dprop("demand");
                        return true;
                    }
                    if (premise.variable == RuleVariable::Demand ||
                        premise.variable == RuleVariable::Head ||
                        premise.variable == RuleVariable::Pressure ||
                        premise.variable == RuleVariable::Level ||
                        premise.variable == RuleVariable::FillTime ||
                        premise.variable == RuleVariable::DrainTime) {
                        const auto node = nodes.find(premise.id);
                        if (node == nodes.end()) {
                            warn("RULES", premise.id, premise.line_number,
                                 "Referenced rule node was not found.");
                            return false;
                        }
                        const auto level = projected_levels.find(premise.id);
                        if (premise.variable == RuleVariable::Demand)
                            value = node->second->Get_dprop("demand");
                        else if (premise.variable == RuleVariable::Level)
                            value = level == projected_levels.end() ? node->second->Get_p() : level->second;
                        else if (premise.variable == RuleVariable::Head)
                            value = node->second->Get_h() +
                                (level == projected_levels.end() ? node->second->Get_p() : level->second);
                        else if (premise.variable == RuleVariable::Pressure)
                            value = level == projected_levels.end() ? node->second->Get_p() : level->second;
                        else {
                            const auto tank = std::find_if(tanks.begin(), tanks.end(),
                                [&](const TankState &item) { return item.id == premise.id; });
                            if (tank == tanks.end())
                                return false;
                            const double flow = tank->boundary->Get_Q();
                            if (premise.variable == RuleVariable::FillTime) {
                                // EPANET treats FILLTIME as an inapplicable
                                // (false) premise unless the tank is filling.
                                if (flow <= 1.0e-12)
                                    return false;
                                value = (tank_volume_at_level(*tank, tank->max_level_m) -
                                         tank_volume_at_level(*tank, level->second)) / flow;
                            } else {
                                // Likewise DRAINTIME is false while a tank is
                                // stationary or filling; infinity would make
                                // an ABOVE comparison incorrectly true.
                                if (flow >= -1.0e-12)
                                    return false;
                                value = (tank_volume_at_level(*tank, level->second) -
                                         tank_volume_at_level(*tank, tank->min_level_m)) / -flow;
                            }
                        }
                        return true;
                    }
                    const auto link = links.find(premise.id);
                    if (link == links.end()) {
                        warn("RULES", premise.id, premise.line_number,
                             "Referenced rule link was not found.");
                        return false;
                    }
                    if (premise.variable == RuleVariable::Flow) {
                        value = std::abs(link->second->Get_Q());
                        return true;
                    }
                    if (premise.variable == RuleVariable::Setting) {
                        auto *pump = dynamic_cast<EpanetPumpConfigurable *>(link->second);
                        auto *valve = dynamic_cast<JelleggorbesFojtas *>(link->second);
                        if (pump == nullptr && valve == nullptr) {
                            warn("RULES", premise.id, premise.line_number,
                                 "SETTING premises currently require an EPANET pump or TCV.");
                            return false;
                        }
                        value = pump != nullptr ? pump->GetOperatingSpeed()
                                                : valve->GetEpanetTcvSetting();
                        return true;
                    }
                    return false;
                };

            const EpanetRuleEngine::StatusLookup status_lookup =
                [&](const RulePremise &premise, RuleStatus &value) -> bool {
                    const auto link = links.find(premise.id);
                    if (link == links.end()) {
                        warn("RULES", premise.id, premise.line_number,
                             "Referenced rule link was not found.");
                        return false;
                    }
                    auto *valve = dynamic_cast<JelleggorbesFojtas *>(link->second);
                    if (valve != nullptr) {
                        const EpanetTcvStatus status = valve->GetEpanetTcvStatus();
                        value = status == EpanetTcvStatus::Active ? RuleStatus::Active
                            : (status == EpanetTcvStatus::Open ? RuleStatus::Open
                                                               : RuleStatus::Closed);
                    } else {
                        const bool open = is_pump(link->second)
                            ? link->second->Get_dprop("status") != 0.0
                            : link->second->Is_enabled();
                        value = open ? RuleStatus::Open : RuleStatus::Closed;
                    }
                    return true;
                };

            const std::vector<RuleAction> actions = rule_engine_.select_actions(
                numeric_lookup, status_lookup, previous_check_s, check_s, start_clock_s_);
            bool changed = false;
            for (const RuleAction &action : actions) {
                const auto target = links.find(action.link_id);
                auto *tcv = target == links.end()
                    ? nullptr : dynamic_cast<JelleggorbesFojtas *>(target->second);
                // EPANET's rule executor applies OPEN only when a link is
                // currently closed. Unlike a simple control, OPEN does not
                // change an already ACTIVE TCV into its fully open state.
                if (action.action == ControlAction::Open && tcv != nullptr &&
                    tcv->GetEpanetTcvStatus() == EpanetTcvStatus::Active)
                    continue;
                const SimpleControl control{
                    action.link_id, action.action, action.setting,
                    ControlTrigger::ElapsedTime, "", 0.0, check_s,
                    action.line_number};
                changed = apply_control_action(control, links, "RULES") || changed;
            }
            if (changed)
                return check_s;
            if (check_s == candidate_time_s)
                break;
            previous_check_s = check_s + 1;
            check_s = std::min(check_s + rule_step_s_, candidate_time_s);
        }
        return candidate_time_s;
    }

    void apply_time_controls(const std::map<std::string, Agelem *> &links,
                             long long time_s) {
        for (const SimpleControl &control : controls_)
            if (time_control_is_active(control, time_s))
                apply_control_action(control, links);
    }

    long long next_time_control_event(long long time_s) const {
        long long next = duration_s_ + 1;
        for (const SimpleControl &control : controls_) {
            if (control.trigger == ControlTrigger::ElapsedTime) {
                if (control.event_time_s > time_s)
                    next = std::min(next, control.event_time_s);
            } else if (control.trigger == ControlTrigger::ClockTime) {
                const long long day_s = 24 * 3600;
                const long long clock_now = (start_clock_s_ + time_s) % day_s;
                long long delta = (control.event_time_s - clock_now + day_s) % day_s;
                if (delta == 0)
                    delta = day_s;
                next = std::min(next, time_s + delta);
            }
        }
        return next;
    }

    long long next_tank_event(const std::vector<TankState> &tanks,
                              long long time_s, long long next_s) const {
        for (const TankState &tank : tanks) {
            const double q = tank.boundary->Get_Q();
            if (std::abs(q) < 1.0e-12) continue;
            const double volume = tank_volume_at_level(tank, tank.level_m);
            auto consider = [&](double level) {
                const double dt = (tank.volume_curve.empty() ? tank.area_m2 * (level - tank.level_m)
                    : tank_volume_at_level(tank, level) - volume) / q;
                if (dt > 0.0) {
                    // Paired with EPANET's one-second volume allowance and
                    // tank status head tolerance (not an exact-level test).
                    const long long seconds = static_cast<long long>(std::floor(dt + 0.5));
                    if (seconds > 0) next_s = std::min(next_s, time_s + seconds);
                }
            };
            consider(q > 0.0 ? tank.max_level_m : tank.min_level_m);
            for (const SimpleControl &control : controls_) {
                if (control.node_id != tank.id) continue;
                if ((control.trigger == ControlTrigger::NodeAbove && q > 0.0 &&
                     tank.level_m < control.threshold_si) ||
                    (control.trigger == ControlTrigger::NodeBelow && q < 0.0 &&
                     tank.level_m > control.threshold_si))
                    consider(control.threshold_si);
            }
        }
        return next_s;
    }

    bool apply_node_controls(const std::map<std::string, Agelem *> &links,
                             const std::map<std::string, Csomopont *> &nodes,
                             const std::vector<TankState> &tanks) {
        std::map<std::string, double> levels;
        for (const TankState &tank : tanks)
            levels[tank.id] = tank.level_m;

        std::map<std::string, std::tuple<bool, double, int> > state_before;
        for (const SimpleControl &control : controls_) {
            const auto link = links.find(control.link_id);
            if (link == links.end())
                continue;
            auto *pump = dynamic_cast<EpanetPumpConfigurable *>(link->second);
            auto *valve = dynamic_cast<JelleggorbesFojtas *>(link->second);
            const double setting = pump != nullptr ? pump->GetOperatingSpeed()
                : (valve != nullptr ? valve->GetEpanetTcvSetting() : 0.0);
            const int valve_status = valve == nullptr
                ? -1 : static_cast<int>(valve->GetEpanetTcvStatus());
            state_before[control.link_id] = std::make_tuple(
                link->second->Is_enabled(),
                setting, valve_status);
        }

        for (const SimpleControl &control : controls_) {
            if (control.trigger != ControlTrigger::NodeAbove &&
                control.trigger != ControlTrigger::NodeBelow)
                continue;

            double value = 0.0;
            const auto level = levels.find(control.node_id);
            if (level != levels.end()) {
                value = level->second;
            } else {
                const auto node = nodes.find(control.node_id);
                if (node == nodes.end()) {
                    warn("CONTROLS", control.link_id, control.line_number,
                         "Control node '" + control.node_id + "' was not found.");
                    continue;
                }
                value = node->second->Get_p();
            }

            bool condition = control.trigger == ControlTrigger::NodeBelow
                ? value < control.threshold_si : value > control.threshold_si;
            if (level != levels.end()) {
                const auto tank = std::find_if(tanks.begin(), tanks.end(),
                    [&](const TankState &item) { return item.id == control.node_id; });
                const double volume = tank_volume_at_level(*tank, value);
                const double target = tank_volume_at_level(*tank, control.threshold_si);
                // EPANET allows one second of flow at rounded events.
                const double allowance = std::abs(tank->boundary->Get_Q());
                condition = control.trigger == ControlTrigger::NodeBelow
                    ? volume <= target + allowance : volume >= target - allowance;
            }
            if (condition)
                apply_control_action(control, links);
        }

        for (const auto &old_state : state_before) {
            const auto link = links.find(old_state.first);
            if (link == links.end())
                continue;
            auto *pump = dynamic_cast<EpanetPumpConfigurable *>(link->second);
            auto *valve = dynamic_cast<JelleggorbesFojtas *>(link->second);
            const double setting = pump != nullptr ? pump->GetOperatingSpeed()
                : (valve != nullptr ? valve->GetEpanetTcvSetting() : 0.0);
            const int valve_status = valve == nullptr
                ? -1 : static_cast<int>(valve->GetEpanetTcvStatus());
            if (link->second->Is_enabled() != std::get<0>(old_state.second) ||
                std::abs(setting - std::get<1>(old_state.second)) > 1.0e-12 ||
                valve_status != std::get<2>(old_state.second))
                return true;
        }
        return false;
    }

    void update_tanks(std::vector<TankState> &tanks, double step_s, long long start_s) {
        // Match the successive tanklevels() calls made by native ruletimestep.
        double elapsed = 0.0;
        while (elapsed < step_s) {
            const double dt = rule_engine_.empty() ? step_s - elapsed :
                std::min(step_s - elapsed, static_cast<double>(rule_step_s_ -
                    ((start_s + static_cast<long long>(elapsed)) % rule_step_s_)));
            for (TankState &tank : tanks)
                tank.level_m = projected_tank_level(tank, dt);
            elapsed += dt;
        }
    }

    bool should_report(long long time_s) const {
        return time_s >= report_start_s_ &&
               time_s % report_step_s_ == 0;
    }

    static bool is_pump(Agelem *link) {
        return link->GetType() == "Szivattyu" || link->GetType() == "EpanetPowerPump";
    }

    EpsResultFrame collect_frame(Staci &system,
                                 const std::vector<EpsNodeInfo> &node_info,
                                 const std::vector<EpsLinkInfo> &link_info,
                                 const std::vector<Agelem *> &links,
                                 const std::vector<TankState> &tanks,
                                 long long time_s, bool converged,
                                 const std::vector<double> &node_age_s,
                                 const std::vector<double> &link_age_s,
                                 const std::vector<double> &node_chlorine_kgm3,
                                 const std::vector<double> &link_chlorine_kgm3) {
        EpsResultFrame frame;
        frame.time_s = time_s;
        frame.converged = converged;
        frame.iterations = 0; // The legacy solver does not expose this counter yet.
        const double missing = std::numeric_limits<double>::quiet_NaN();
        std::map<std::string, double> total_head;
        std::map<std::string,double> external_flows;
        for(auto* edge:system.agelemek) if(edge->Get_Csp_db()==1) external_flows[edge->Get_Cspe_Nev()]+=edge->Get_Q();
        for (std::size_t index = 0; index < system.cspok.size(); ++index) {
            Csomopont *node = system.cspok[index];
            const double head = node->Get_p() + node->Get_h();
            total_head[node->Get_nev()] = head;
            frame.node_head_m.push_back(head);
            frame.node_pressure_head_m.push_back(head - node_info[index].elevation_m);
            double demand=node->DeliveredDemand()/node->Get_dprop("ro");
            demand+=external_flows[node->Get_nev()];
            frame.node_demand_m3s.push_back(demand);
            frame.node_water_age_s.push_back(
                node_age_s.size() == system.cspok.size() ? node_age_s[index] : missing);
            frame.node_chlorine_kgm3.push_back(
                node_chlorine_kgm3.size() == system.cspok.size()
                    ? node_chlorine_kgm3[index] : missing);
        }
        for (std::size_t index = 0; index < links.size(); ++index) {
            Agelem *link = links[index];
            const double flow = link->Get_Q();
            const double diameter = link_info[index].diameter_m;
            const double area = std::isfinite(diameter)
                ? 3.14159265358979323846 * diameter * diameter / 4.0 : 0.0;
            frame.link_flow_rate_m3s.push_back(flow);
            frame.link_velocity_ms.push_back(area > 0.0
                ? flow / area : std::numeric_limits<double>::quiet_NaN());
            frame.link_headloss_m.push_back(
                total_head[link->Get_Cspe_Nev()] - total_head[link->Get_Cspv_Nev()]);
            if (is_pump(link))
                frame.link_status.push_back(link->Get_dprop("status") != 0.0 ? 1 : 0);
            else if (const auto *pipe = dynamic_cast<const Cso *>(link);
                     pipe != nullptr && pipe->IsCheckValve()) {
                const bool closed_against_flow = flow <= 0.0 &&
                    total_head[link->Get_Cspe_Nev()] <=
                    total_head[link->Get_Cspv_Nev()];
                frame.link_status.push_back(
                    link->Is_enabled() && !closed_against_flow ? 1 : 0);
            }
            else
                frame.link_status.push_back(link->Is_enabled() ? 1 : 0);
            frame.link_water_age_s.push_back(
                link_age_s.size() == links.size() ? link_age_s[index] : missing);
            frame.link_chlorine_kgm3.push_back(
                link_chlorine_kgm3.size() == links.size()
                    ? link_chlorine_kgm3[index] : missing);
        }
        for (const TankState &tank : tanks) {
            frame.tank_level_m.push_back(tank.level_m);
            frame.tank_volume_m3.push_back(tank_volume_at_level(tank, tank.level_m));
            frame.tank_inflow_m3s.push_back(tank.boundary->Get_Q());
        }
        return frame;
    }

    void write_state(std::ofstream &node_output, std::ofstream &link_output,
                     std::ofstream &tank_output,
                     const std::vector<EpsNodeInfo> &nodes,
                     const std::vector<EpsLinkInfo> &links,
                     const std::vector<EpsTankInfo> &tanks,
                     const EpsResultFrame &frame) {
        for (std::size_t index = 0; index < nodes.size(); ++index)
            node_output << frame.time_s << ',' << csv(nodes[index].id) << ','
                        << nodes[index].elevation_m << ','
                        << frame.node_pressure_head_m[index] << ','
                        << frame.node_head_m[index] << ','
                        << frame.node_demand_m3s[index] << ','
                        << (frame.converged ? 1 : 0) << ','
                        << frame.node_water_age_s[index] << ','
                        << frame.node_chlorine_kgm3[index] << '\n';
        for (std::size_t index = 0; index < links.size(); ++index)
            link_output << frame.time_s << ',' << csv(links[index].id) << ','
                        << csv(links[index].type) << ','
                        << csv(nodes[links[index].from_node].id) << ','
                        << csv(nodes[links[index].to_node].id) << ','
                        << frame.link_flow_rate_m3s[index] << ','
                        << frame.link_velocity_ms[index] << ','
                        << frame.link_headloss_m[index] << ','
                        << static_cast<unsigned int>(frame.link_status[index]) << ','
                        << (frame.converged ? 1 : 0) << ','
                        << frame.link_water_age_s[index] << ','
                        << frame.link_chlorine_kgm3[index] << '\n';
        for (std::size_t index = 0; index < tanks.size(); ++index)
            tank_output << frame.time_s << ',' << csv(tanks[index].id) << ','
                        << frame.tank_level_m[index] << ','
                        << frame.tank_volume_m3[index] << ','
                        << frame.tank_inflow_m3s[index] << ','
                        << tanks[index].min_level_m << ',' << tanks[index].max_level_m << ','
                        << (frame.converged ? 1 : 0) << '\n';
    }

    void warn(const std::string &section, const std::string &element,
              std::size_t line, const std::string &message) {
        std::ostringstream warning;
        warning << "WARNING [EPANET][EPS][" << section << ']';
        if (!element.empty())
            warning << '[' << element << ']';
        if (line != 0)
            warning << " line " << line;
        warning << ": " << message;
        if (warning_keys_.insert(warning.str()).second)
            warnings_.push_back(warning.str());
    }
};

} // namespace

int run_quality_control(const std::string &filename) {
    namespace fs = std::filesystem;
    using nlohmann::json;
    const auto fail = [](const std::string &message) {
        throw diagnostics::Error("QUALITY.CONTROL", message, diagnostics::input_error);
    };
    const fs::path control_path = fs::absolute(filename);
    std::ifstream input(control_path);
    if (!input) fail("Cannot open quality control: " + control_path.string());
    json config;
    try {
        std::vector<std::set<std::string>> keys;
        config = json::parse(input, [&](int, json::parse_event_t event, json &value) {
            if (event == json::parse_event_t::object_start) keys.emplace_back();
            else if (event == json::parse_event_t::object_end) keys.pop_back();
            else if (event == json::parse_event_t::key && !keys.back().insert(value.get<std::string>()).second)
                fail("Duplicate JSON key: " + value.get<std::string>());
            return true;
        });
    } catch (const json::exception &error) { fail(std::string("Invalid quality JSON: ") + error.what()); }
    if (!config.is_object()) fail("Quality control must be a JSON object.");
    if (config.value("schema_version", 0) == 4) return quality_general::run(filename);
    if (!config.contains("schema_version") || !config["schema_version"].is_number_integer() || config["schema_version"] != 3)
        fail("staci --quality requires schema_version 3. Legacy schema 1/2 files retain their meaning in PSToolboxReactRunner.");
    const auto text_field = [&](const json &object, const std::string &key) -> std::string {
        if (!object.contains(key) || !object.at(key).is_string() || object.at(key).get<std::string>().empty())
            fail("Required nonempty string: " + key);
        return object.at(key).get<std::string>();
    };
    const auto nonnegative = [&](const json &object, const std::string &key) {
        if (!object.contains(key) || !object.at(key).is_number()) fail("Required non-negative number: " + key);
        const double value = object.at(key).get<double>();
        if (!std::isfinite(value) || value < 0.0) fail("Expected finite non-negative value: " + key);
    };
    const std::string kind = text_field(config, "case_type");
    const std::string mode = text_field(config, "mode");
    if (kind != "tracer" && kind != "water_age" && kind != "chlorine") fail("case_type must be tracer, water_age or chlorine.");
    if (mode != "steady" && mode != "eps") fail("mode must be steady or eps.");
    std::set<std::string> allowed{"schema_version", "inp_name", "case_type", "mode", "output_folder"};
    if (kind == "tracer") { allowed.insert("source_node"); text_field(config, "source_node"); }
    if (mode == "eps") {
        allowed.insert("tmax_s"); allowed.insert("dt_s");
        for (const auto &key : {"tmax_s", "dt_s"}) {
            nonnegative(config, key);
            if (!config.at(key).is_number_integer() || config.at(key).get<double>() > 2147483647.0)
                fail(std::string(key) + " must be whole seconds within 0..2147483647 (STACI hydraulic event resolution).");
        }
        if (config.at("dt_s") == 0) fail("dt_s must be positive.");
    }
    if (kind == "chlorine") {
        allowed.insert({"bulk_decay_per_day", "wall_decay_m_per_day", "initial_concentration_mg_l", "sources"});
        for (const auto &key : {"bulk_decay_per_day", "wall_decay_m_per_day"})
            if (!config.contains(key) || !config.at(key).is_number() || !std::isfinite(config.at(key).get<double>()))
                fail(std::string(key) + " must be a finite signed EPANET coefficient (negative=decay, positive=growth).");
        if (config.contains("initial_concentration_mg_l")) nonnegative(config, "initial_concentration_mg_l");
        if (config.contains("sources")) {
            if (!config["sources"].is_array()) fail("sources must be an array.");
            std::set<std::string> nodes;
            for (const auto &source : config["sources"]) {
                if (!source.is_object()) fail("Each source must be an object.");
                const auto node = text_field(source, "node_id");
                if (!nodes.insert(node).second) fail("Duplicate source node: " + node);
                const auto type = text_field(source, "type");
                if (type != "CONCEN" && type != "MASS" && type != "FLOWPACED" && type != "SETPOINT") fail("Invalid EPANET source type: " + type);
                if (mode == "steady" && type == "SETPOINT") fail("Conditional SETPOINT requires EPS.");
                nonnegative(source, "strength");
                if (source.contains("pattern_id")) text_field(source, "pattern_id");
                for (auto item = source.begin(); item != source.end(); ++item)
                    if (item.key() != "node_id" && item.key() != "type" && item.key() != "strength" && item.key() != "pattern_id") fail("Unknown source field: " + item.key());
            }
        }
    }
    for (auto item = config.begin(); item != config.end(); ++item)
        if (!allowed.count(item.key())) fail("Unknown or inapplicable field: " + item.key());
    const auto resolve = [&](const std::string &name) { fs::path path(name); return path.is_absolute() ? path : control_path.parent_path() / path; };
    const fs::path network = resolve(text_field(config, "inp_name"));
    const fs::path output = resolve(text_field(config, "output_folder"));
    if (!fs::is_regular_file(network) || upper(network.extension().string()) != ".INP") fail("inp_name must reference an existing INP file.");
    const std::string requested = kind == "tracer" ? "trace" : kind == "water_age" ? "age" : "chlorine";
    // Parse/validate settings before creating output. Original input is never edited.
    SimulationModel simulation(network.string(), requested, config);
    fs::create_directories(output);
    const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    struct Temporary {
        fs::path path;
        bool owned = false;
        ~Temporary() { if (owned) { std::error_code error; fs::remove_all(path, error); } }
    } temporary{fs::temp_directory_path() / ("staci-quality-" + std::to_string(stamp))};
    if (!fs::create_directory(temporary.path)) fail("Cannot allocate temporary quality workspace.");
    temporary.owned = true;
    const auto copied = temporary.path / "network.inp";
    fs::copy_file(network, copied);
    const auto prefix = (output / "result").string();
    std::vector<std::string> arguments{"staci", mode == "eps" ? "-z" : "-q", copied.string(), "-o", prefix};
    std::vector<char *> argv;
    for (auto &arg : arguments) argv.push_back(arg.data());
    json record = {{"schema_version", 3}, {"control", config}, {"input_file", network.string()},
                   {"status", "started"}, {"hydraulic_extension", "hold_last_state"}};
    const auto save = [&]() {
        std::ofstream out(output / "run.json");
        if (!out) throw std::runtime_error("Cannot write quality run.json");
        out << record.dump(2) << '\n';
    };
    save();
    try {
        Staci system(static_cast<int>(argv.size()), argv.data());
        system.build_system();
        if (mode == "eps") simulation.run(system, prefix);
        else simulation.run_steady_quality(system, prefix, requested, false);
        record["status"] = "complete"; save();
    } catch (const diagnostics::Error &error) {
        record["status"] = error.exit_code == diagnostics::partial_failure ? "partial" : "failed";
        record["error_code"] = error.code; record["message"] = error.what(); save(); throw;
    } catch (const std::exception &error) {
        record["status"] = "failed"; record["message"] = error.what(); save();
        throw diagnostics::Error("QUALITY.RUN", error.what(), diagnostics::calculation_error);
    }
    return 0;
}

bool solve_epanet_initial_hydraulics(Staci &system, const std::string &filename) {
    SimulationModel model(filename);
    return model.solve_initial(system);
}

EpanetExtendedSimulation::EpanetExtendedSimulation(
    const std::string &input_filename, const std::string &output_prefix, const std::string &quality_mode)
    : input_filename_(input_filename), output_prefix_(output_prefix), quality_mode_(quality_mode) {}

void EpanetExtendedSimulation::run(Staci &system) {
    if (output_prefix_.empty())
        throw std::runtime_error("EPANET EPS requires -o <result-prefix>.");
    const std::filesystem::path prefix_path(output_prefix_);
    if (!prefix_path.parent_path().empty())
        std::filesystem::create_directories(prefix_path.parent_path());
    SimulationModel model(input_filename_, quality_mode_);
    model.run(system, output_prefix_);
}

EpanetSteadyQualitySimulation::EpanetSteadyQualitySimulation(
    const std::string &input_filename, const std::string &output_prefix,
    const std::string &quality_mode, bool compute_sensitivity)
    : input_filename_(input_filename), output_prefix_(output_prefix),
      quality_mode_(quality_mode), compute_sensitivity_(compute_sensitivity) {}

void EpanetSteadyQualitySimulation::run(Staci &system) {
    if (output_prefix_.empty())
        throw std::runtime_error(
            "Steady EPANET water quality requires -o <result-prefix>.");
    const std::filesystem::path prefix_path(output_prefix_);
    if (!prefix_path.parent_path().empty())
        std::filesystem::create_directories(prefix_path.parent_path());
    SimulationModel model(input_filename_, quality_mode_);
    model.run_steady_quality(system, output_prefix_, quality_mode_,
                             compute_sensitivity_);
}

namespace epanet_input {
long long time_seconds(const std::vector<std::string> &fields, std::size_t value_index, bool clock) {
    return clock ? parse_clock_seconds(fields, value_index, "[TIMES]")
                 : parse_duration_seconds(fields, value_index, "[TIMES]");
}
} // namespace epanet_input

namespace epanet_input {
std::vector<std::string> inspect_configuration(const std::string &filename) {
    const SimulationModel parsed_input(filename);
    return parsed_input.input_warnings();
}
}

void quality_hydraulic_schedule(const std::string &inp,
    bool eps, long long duration, long long report,
    const std::function<void(const nlohmann::json &, const nlohmann::json &)> &consume,
    const std::function<void(const nlohmann::json &)> &inspect,
    const std::function<void()> &ready,
    nlohmann::json *timings) {
    using Clock=std::chrono::steady_clock;
    auto stamp=Clock::now();
    const auto phase=[&](const char *name) {
      if(timings){auto now=Clock::now();(*timings)[name]=timings->value(name,0.)+std::chrono::duration<double>(now-stamp).count();stamp=now;}
    };
    namespace fs = std::filesystem;
    struct Workspace { fs::path path; bool owned=false; ~Workspace() { if(owned) { std::error_code e; fs::remove_all(path,e); } } };
    Workspace tmp{fs::temp_directory_path() / ("staci-general-hyd-" +
        std::to_string(std::chrono::high_resolution_clock::now().time_since_epoch().count()))};
    if (!fs::create_directory(tmp.path)) throw std::runtime_error("Cannot create hydraulic workspace");
    tmp.owned = true;
    const auto copy = tmp.path / "network.inp";
    fs::copy_file(inp, copy);
    const auto prefix = (tmp.path / "hyd").string();
    std::vector<std::string> args{"staci", eps ? "-z" : "-q", copy.string(), "-o", prefix};
    std::vector<char*> argv; for (auto &a:args) argv.push_back(a.data());
    phase("temporary_setup_s");
    Staci system(static_cast<int>(argv.size()),argv.data());
    system.build_system();
    phase("system_build_s");
    nlohmann::json control={{"case_type","general"},{"mode","eps"},
        {"tmax_s",eps ? duration : 0},{"dt_s",report}};
    SimulationModel simulation(copy.string(), "hydraulics", control);
    phase("simulation_model_build_s");
    simulation.run(system,prefix);
    phase("hydraulic_run_and_export_s");
    std::ifstream input(prefix + "-transport.jsonl");
    if (!input) throw std::runtime_error("Missing hydraulic transport schedule");
    std::string line;
    if (!std::getline(input,line)) throw std::runtime_error("Empty hydraulic metadata");
    nlohmann::json metadata=nlohmann::json::parse(line);
    std::ifstream report_file(prefix + ".meta.json");
    if (!report_file) throw std::runtime_error("Missing hydraulic run metadata");
    report_file >> metadata["result_metadata"];
    // Inspect the complete already-computed schedule without retaining it in RAM.
    const auto states_begin=input.tellg();
    phase("metadata_read_s");
    if(inspect) {
      while(std::getline(input,line)) {
        auto state=nlohmann::json::parse(line);phase("inspection_parse_s");
        inspect(state);phase("inspection_callback_s");
      }
      input.clear();input.seekg(states_begin);
    }
    phase("inspection_finish_s");
    if(ready)ready();
    phase("contraction_build_and_engine_s");
    size_t count=0;
    while (std::getline(input,line)) {
        auto state=nlohmann::json::parse(line);
        if (!eps) { state["end_time_s"]=duration; state["duration_s"]=duration; }
        phase("replay_parse_s");
        consume(metadata,state);phase("transport_callbacks_s");++count;
    }
    if (!count) throw std::runtime_error("Empty hydraulic schedule");
    if(timings){(*timings)["hydraulic_frames"]=count;(*timings)["schedule_bytes"]=fs::file_size(prefix+"-transport.jsonl");}
}
