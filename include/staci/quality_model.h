#ifndef STACI_QUALITY_MODEL_H
#define STACI_QUALITY_MODEL_H

#include "epanet_water_age.h"
#include "epanet_steady_quality.h"
#include <memory>
#include <string>
#include <stdexcept>
#include <vector>
#include <limits>
#include <cmath>

namespace quality {
// Model identity and units are independent of steady/EPS execution.
// A future coupled kinetic model can describe multiple bulk/wall quantities.
enum class Location { Bulk, Wall };
struct Quantity { std::string id, unit; Location location = Location::Bulk; };
struct Definition {
    std::string id = "chemical";
    std::vector<Quantity> quantities{{"concentration", "kg/m3"}};
    bool passive = false;
    static Definition tracer(bool origin = false) {
        return {origin ? "trace" : "tracer",
                {{origin ? "origin_fraction" : "concentration", origin ? "1" : "kg/m3"}}, true};
    }
    static Definition water_age() {
        return {"age", {{"water_age", "s"}}, true};
    }
    void validate_scalar() const {
        if (quantities.size() != 1 || quantities.front().location != Location::Bulk)
            throw std::invalid_argument("This quality backend supports one bulk scalar; coupled bulk/wall models require a dedicated backend.");
    }
    void prepare(std::vector<EpanetChemicalNode> &nodes,
                 std::vector<EpanetChemicalLink> &links) const {
        validate_scalar();
        if (!passive) return;
        for (auto &node : nodes) node.tank_reaction_per_s = 0.0;
        for (auto &link : links) {
            link.reaction_coefficient_per_s = 0.0;
            link.wall_mps = 0.0;
        }
    }
    EpanetSteadyQualityResult steady(std::vector<EpanetSteadyQualityNode> nodes,
        std::vector<EpanetSteadyQualityLink> links, bool age, bool scalar,
        const EpanetSteadyQualitySensitivityInput *sensitivity = nullptr) const {
        validate_scalar();
        if (passive) for (auto &link : links) link.reaction_coefficient_per_s = 0.0;
        // Find regions without replacement water. Their water age has no
        // finite steady limit. Pin only internally to solve the finite part,
        // then return NaN plus explicit caller diagnostics, never fake zero.
        std::vector<bool> unbounded(nodes.size(), false);
        if (age) {
            std::vector<bool> reached(nodes.size(), false);
            for (std::size_t n = 0; n < nodes.size(); ++n)
                reached[n] = nodes[n].fixed_age || nodes[n].external_inflow_m3s > 1e-12;
            bool changed = true;
            while (changed) {
                changed = false;
                for (const auto &link : links) if (std::abs(link.flow_m3s) > 1e-12) {
                    const auto from = link.flow_m3s > 0 ? link.from_node : link.to_node;
                    const auto to = link.flow_m3s > 0 ? link.to_node : link.from_node;
                    if (reached[from] && !reached[to]) { reached[to] = true; changed = true; }
                }
            }
            for (std::size_t n = 0; n < nodes.size(); ++n) unbounded[n] = !reached[n];
            // Undefined incoming age contaminates downstream mixtures unless
            // a prescribed fresh-water boundary resets age.
            changed = true;
            while (changed) {
                changed = false;
                for (const auto &link : links) if (std::abs(link.flow_m3s) > 1e-12) {
                    const auto from = link.flow_m3s > 0 ? link.from_node : link.to_node;
                    const auto to = link.flow_m3s > 0 ? link.to_node : link.from_node;
                    if (unbounded[from] && !unbounded[to] && !nodes[to].fixed_age) {
                        unbounded[to] = true; changed = true;
                    }
                }
            }
            for (std::size_t n = 0; n < nodes.size(); ++n)
                if (unbounded[n]) nodes[n].fixed_age = true;
        }
        auto result = EpanetSteadyQualityModel(std::move(nodes), links).solve(age, scalar, sensitivity);
        const auto missing = std::numeric_limits<double>::quiet_NaN();
        if (age) {
            for (std::size_t n = 0; n < unbounded.size(); ++n) if (unbounded[n]) {
                result.node_age_s[n] = missing;
                if (sensitivity) result.node_age_sensitivity[n] = missing;
            }
            for (std::size_t e = 0; e < links.size(); ++e) {
                const auto &link = links[e];
                const auto from = link.flow_m3s >= 0 ? link.from_node : link.to_node;
                if (unbounded[from] || std::abs(link.flow_m3s) <= 1e-12) {
                    result.link_average_age_s[e] = missing;
                    if (sensitivity) result.link_average_age_sensitivity[e] = missing;
                }
            }
        }
        return result;
    }
};
// Scalar transport adapter. Reaction-free tracing shares the established
// chemical transport backend; future nonlinear/multispecies backends must
// declare their own steady capabilities rather than assume linearity.
class Transport {
    std::unique_ptr<EpanetChemicalModel> engine_;
public:
    Transport(const Definition &model, std::vector<EpanetChemicalNode> nodes,
              std::vector<EpanetChemicalLink> links, double dt, double tolerance) {
        model.prepare(nodes, links);
        if (model.id == "age")
            for (auto &node : nodes) if (node.fixed_external_concentration)
                node.initial_concentration_kgm3 = 0.0;
        engine_ = std::make_unique<EpanetChemicalModel>(std::move(nodes), std::move(links), dt, tolerance, model.passive || model.id == "chlorine_first_order", model.id == "age", model.id == "chlorine_first_order");
    }
    void advance(double dt, const std::vector<double> &flows,
                 const std::vector<double> &external,
                 const std::vector<EpanetChemicalSource> &sources) {
        engine_->advance(dt, flows, external, sources);
    }
    const std::vector<double> &node_values() const { return engine_->node_concentration_kgm3(); }
    std::vector<double> link_values(const std::vector<double> &flows) const {
        return engine_->link_average_concentration_kgm3(flows);
    }
};
}
#endif
