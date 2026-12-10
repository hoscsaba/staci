#include "epanet_water_age.h"
#include "quality_reactions.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace {
constexpr double kFlowEpsilon = 1.0e-12;
constexpr double kVolumeEpsilon = 1.0e-12;
}

EpanetWaterAgeModel::EpanetWaterAgeModel(
    std::vector<EpanetWaterAgeNode> nodes,
    std::vector<EpanetWaterAgeLink> links,
    double quality_timestep_s)
    : nodes_(std::move(nodes)), links_(std::move(links)),
      segments_(links_.size()), node_age_s_(nodes_.size(), 0.0),
      quality_timestep_s_(quality_timestep_s) {
    if (!(quality_timestep_s_ > 0.0) || !std::isfinite(quality_timestep_s_))
        throw std::invalid_argument("Water-age quality timestep must be positive and finite.");
    for (std::size_t index = 0; index < links_.size(); ++index) {
        const EpanetWaterAgeLink &link = links_[index];
        if (link.from_node >= nodes_.size() || link.to_node >= nodes_.size())
            throw std::invalid_argument("Water-age link has an invalid node index.");
        if (link.volume_m3 > kVolumeEpsilon)
            segments_[index].push_back(Segment{link.volume_m3, 0.0});
    }
}

void EpanetWaterAgeModel::advance(
    double duration_s, const std::vector<double> &link_flows_m3s) {
    if (duration_s < 0.0 || !std::isfinite(duration_s))
        throw std::invalid_argument("Water-age transport duration must be finite and non-negative.");
    if (link_flows_m3s.size() != links_.size())
        throw std::invalid_argument("Water-age flow vector does not match the link index.");
    double remaining = duration_s;
    while (remaining > 1.0e-9) {
        // A modest fixed cap limits numerical dispersion without tying the
        // global cost to the smallest/fastest pipe in a large network.
        double dt = std::min(remaining, std::min(quality_timestep_s_, 60.0));
        if (!(dt > 0.0) || !std::isfinite(dt))
            throw std::runtime_error("Water-age transport selected an invalid timestep.");
        step(dt, link_flows_m3s);
        remaining -= dt;
    }
    mix_nodes(0.0, link_flows_m3s);
}

void EpanetWaterAgeModel::step(
    double dt_s, const std::vector<double> &link_flows_m3s) {
    for (std::deque<Segment> &pipe : segments_)
        for (Segment &segment : pipe)
            segment.age_s += dt_s;
    mix_nodes(dt_s, link_flows_m3s);
    for (std::size_t index = 0; index < links_.size(); ++index) {
        const double flow = link_flows_m3s[index];
        if (std::abs(flow) <= kFlowEpsilon || links_[index].volume_m3 <= kVolumeEpsilon)
            continue;
        const std::size_t upstream = flow > 0.0
            ? links_[index].from_node : links_[index].to_node;
        displace(index, flow, dt_s, node_age_s_[upstream]);
    }
}

void EpanetWaterAgeModel::mix_nodes(
    double elapsed_s, const std::vector<double> &link_flows_m3s) {
    std::vector<double> fallback = node_age_s_;
    for (double &age : fallback)
        age += elapsed_s;
    for (std::size_t index = 0; index < nodes_.size(); ++index)
        if (nodes_[index].fixed_zero_age)
            fallback[index] = 0.0;

    std::vector<double> base_mass(nodes_.size(), 0.0);
    std::vector<double> base_flow(nodes_.size(), 0.0);
    for (std::size_t index = 0; index < links_.size(); ++index) {
        const double flow = link_flows_m3s[index];
        if (std::abs(flow) <= kFlowEpsilon || links_[index].volume_m3 <= kVolumeEpsilon)
            continue;
        const std::size_t downstream = flow > 0.0
            ? links_[index].to_node : links_[index].from_node;
        const double magnitude = std::abs(flow);
        base_mass[downstream] += magnitude * outlet_age(index, flow);
        base_flow[downstream] += magnitude;
    }

    std::vector<double> ages = fallback;
    const std::size_t iteration_limit = std::max<std::size_t>(4, nodes_.size() + 1);
    for (std::size_t iteration = 0; iteration < iteration_limit; ++iteration) {
        std::vector<double> mass = base_mass;
        std::vector<double> inflow = base_flow;
        for (std::size_t index = 0; index < links_.size(); ++index) {
            const double flow = link_flows_m3s[index];
            if (std::abs(flow) <= kFlowEpsilon || links_[index].volume_m3 > kVolumeEpsilon)
                continue;
            const std::size_t upstream = flow > 0.0
                ? links_[index].from_node : links_[index].to_node;
            const std::size_t downstream = flow > 0.0
                ? links_[index].to_node : links_[index].from_node;
            const double magnitude = std::abs(flow);
            mass[downstream] += magnitude * ages[upstream];
            inflow[downstream] += magnitude;
        }
        std::vector<double> next = fallback;
        double maximum_change = 0.0;
        for (std::size_t index = 0; index < nodes_.size(); ++index) {
            if (nodes_[index].fixed_zero_age)
                next[index] = 0.0;
            else if (inflow[index] > kFlowEpsilon)
                next[index] = mass[index] / inflow[index];
            maximum_change = std::max(maximum_change,
                                      std::abs(next[index] - ages[index]));
        }
        ages.swap(next);
        if (maximum_change < 1.0e-9)
            break;
    }
    node_age_s_.swap(ages);
}

double EpanetWaterAgeModel::outlet_age(
    std::size_t link_index, double flow_m3s) const {
    const std::deque<Segment> &pipe = segments_[link_index];
    if (pipe.empty()) {
        const std::size_t upstream = flow_m3s >= 0.0
            ? links_[link_index].from_node : links_[link_index].to_node;
        return node_age_s_[upstream];
    }
    return flow_m3s >= 0.0 ? pipe.back().age_s : pipe.front().age_s;
}

void EpanetWaterAgeModel::displace(
    std::size_t link_index, double flow_m3s, double dt_s,
    double inlet_age_s) {
    std::deque<Segment> &pipe = segments_[link_index];
    const double volume = std::min(std::abs(flow_m3s) * dt_s,
                                   links_[link_index].volume_m3);
    double remaining = volume;
    while (remaining > kVolumeEpsilon && !pipe.empty()) {
        Segment &outlet = flow_m3s > 0.0 ? pipe.back() : pipe.front();
        const double removed = std::min(remaining, outlet.volume_m3);
        outlet.volume_m3 -= removed;
        remaining -= removed;
        if (outlet.volume_m3 <= kVolumeEpsilon) {
            if (flow_m3s > 0.0) pipe.pop_back(); else pipe.pop_front();
        }
    }
    if (volume <= kVolumeEpsilon)
        return;
    const Segment inlet{volume, inlet_age_s};
    if (flow_m3s > 0.0) pipe.push_front(inlet); else pipe.push_back(inlet);
}

std::vector<double> EpanetWaterAgeModel::link_average_age_s(
    const std::vector<double> &link_flows_m3s) const {
    if (link_flows_m3s.size() != links_.size())
        throw std::invalid_argument("Water-age flow vector does not match the link index.");
    std::vector<double> result;
    result.reserve(links_.size());
    for (std::size_t index = 0; index < links_.size(); ++index) {
        if (segments_[index].empty()) {
            const std::size_t upstream = link_flows_m3s[index] >= 0.0
                ? links_[index].from_node : links_[index].to_node;
            result.push_back(node_age_s_[upstream]);
            continue;
        }
        double weighted_age = 0.0;
        double volume = 0.0;
        for (const Segment &segment : segments_[index]) {
            weighted_age += segment.volume_m3 * segment.age_s;
            volume += segment.volume_m3;
        }
        result.push_back(volume > kVolumeEpsilon ? weighted_age / volume : 0.0);
    }
    return result;
}

EpanetChemicalModel::EpanetChemicalModel(
    std::vector<EpanetChemicalNode> nodes,
    std::vector<EpanetChemicalLink> links,
    double quality_timestep_s, double concentration_tolerance, bool conservative_transport, bool age_tracking, bool exact_first_order)
    : nodes_(std::move(nodes)), links_(std::move(links)),
      segments_(links_.size()), node_concentration_kgm3_(nodes_.size(), 0.0),
      conservative_transport_(conservative_transport), age_tracking_(age_tracking), exact_first_order_(exact_first_order),
      concentration_tolerance_(concentration_tolerance),
      quality_timestep_s_(quality_timestep_s),
      segment_scale_(links_.size(), 1.0), segment_offset_(links_.size(), 0.0),
      segment_abs_bound_(links_.size(), 0.0) {
    if (!(quality_timestep_s_ > 0.0) || !std::isfinite(quality_timestep_s_))
        throw std::invalid_argument("Chemical quality timestep must be positive and finite.");
    for (std::size_t index = 0; index < nodes_.size(); ++index) {
        const double value = nodes_[index].initial_concentration_kgm3;
        if (value < 0.0 || !std::isfinite(value))
            throw std::invalid_argument("Initial chemical concentration must be finite and non-negative.");
        node_concentration_kgm3_[index] = nodes_[index].trace_origin ? 1.0 : value;
    }
    for (std::size_t index = 0; index < links_.size(); ++index) {
        const EpanetChemicalLink &link = links_[index];
        if (link.from_node >= nodes_.size() || link.to_node >= nodes_.size())
            throw std::invalid_argument("Chemical link has an invalid node index.");
        if (link.volume_m3 < 0.0 || !std::isfinite(link.volume_m3) ||
            link.initial_concentration_kgm3 < 0.0 ||
            !std::isfinite(link.initial_concentration_kgm3) ||
            !std::isfinite(link.reaction_coefficient_per_s))
            throw std::invalid_argument("Chemical link properties must be finite and non-negative where applicable.");
        segment_abs_bound_[index] = std::abs(link.initial_concentration_kgm3);
        if (link.volume_m3 > kVolumeEpsilon)
            segments_[index].push_back(Segment{
                link.volume_m3, link.initial_concentration_kgm3});
    }
}

// Physical segment value = scale * stored value + offset. Uniform pipe
// reaction and ageing change this affine transform, not every stored parcel.
double EpanetChemicalModel::segment_value(std::size_t e, const Segment &segment) const {
    if (!age_tracking_ && !reactive_) return segment.concentration_kgm3;
    return segment_scale_[e] * segment.concentration_kgm3 + segment_offset_[e];
}

void EpanetChemicalModel::normalize_segments(std::size_t e) {
    double bound = 0.0;
    for (auto &segment : segments_[e]) {
        const double value = segment_value(e, segment);
        if (!std::isfinite(value))
            throw std::runtime_error("First-order quality growth exceeded finite concentration range.");
        segment.concentration_kgm3 = value;
        bound = std::max(bound, std::abs(value));
    }
    segment_scale_[e] = 1.0;
    segment_offset_[e] = 0.0;
    segment_abs_bound_[e] = bound;
}

double EpanetChemicalModel::stored_value(std::size_t e, double physical) {
    if (!age_tracking_ && !reactive_) return physical;
    double value = (physical - segment_offset_[e]) / segment_scale_[e];
    if (!std::isfinite(value)) {
        normalize_segments(e);
        value = physical;
    }
    if (!std::isfinite(value))
        throw std::runtime_error("Quality transport produced a non-finite parcel value.");
    segment_abs_bound_[e] = std::max(segment_abs_bound_[e], std::abs(value));
    return value;
}

void EpanetChemicalModel::transform_segments(std::size_t e, double multiplier, double increment) {
    segment_scale_[e] *= multiplier;
    segment_offset_[e] = segment_offset_[e] * multiplier + increment;
    // Rebase well before under/overflow. The bound also detects potential
    // overflow in stagnant parcels; exported/moved parcels are not the only check.
    const double bound = std::abs(segment_scale_[e]) * segment_abs_bound_[e]
        + std::abs(segment_offset_[e]);
    if (segment_scale_[e] < 1e-100 || segment_scale_[e] > 1e100 || !std::isfinite(bound))
        normalize_segments(e);
}

void EpanetChemicalModel::advance(
    double duration_s, const std::vector<double> &link_flows_m3s,
    const std::vector<double> &external_inflows_m3s,
    const std::vector<EpanetChemicalSource> &sources) {
    if (duration_s < 0.0 || !std::isfinite(duration_s))
        throw std::invalid_argument("Chemical transport duration must be finite and non-negative.");
    if (link_flows_m3s.size() != links_.size() ||
        external_inflows_m3s.size() != nodes_.size() || sources.size() != nodes_.size())
        throw std::invalid_argument("Chemical transport vectors do not match the network index.");
    if (age_tracking_ && duration_s == 0.0) return;
    if (conservative_transport_ && duration_s == 0.0) {
        mix_nodes(link_flows_m3s, external_inflows_m3s, sources);
        return;
    }
    prepare_transport(link_flows_m3s);
    double remaining = duration_s;
    while (remaining > 1.0e-9) {
        const double dt = std::min(remaining, transport_timestep_s_);
        if (!(dt > 0.0) || !std::isfinite(dt))
            throw std::runtime_error("Chemical transport selected an invalid timestep.");
        step(dt, link_flows_m3s, external_inflows_m3s, sources);
        remaining -= dt;
    }
}

// Hydraulics are held throughout advance(). Rebuild this cache on every
// advance so flow reversal, closures, rate changes and tank events are honored.
void EpanetChemicalModel::prepare_transport(const std::vector<double> &link_flows_m3s) {
    reactive_ = std::any_of(links_.begin(), links_.end(), [](const auto &link) {
        return link.reaction_coefficient_per_s != 0.0 || link.wall_mps != 0.0;
    }) || std::any_of(nodes_.begin(), nodes_.end(), [](const auto &node) {
        return node.tank_reaction_per_s != 0.0;
    });
    transport_timestep_s_ = quality_timestep_s_;
    reaction_rates_.resize(links_.size());
    reaction_multipliers_.resize(links_.size());
    reaction_dt_s_ = -1.0;
    for (std::size_t i = 0; i < links_.size(); ++i) {
        const auto &link = links_[i];
        if (conservative_transport_ && link.volume_m3 > kVolumeEpsilon &&
            std::abs(link_flows_m3s[i]) > kFlowEpsilon)
            transport_timestep_s_ = std::min(transport_timestep_s_,
                link.volume_m3 / std::abs(link_flows_m3s[i]));
        reaction_rates_[i] = link.reaction_coefficient_per_s + quality::wall_rate(
            link.wall_mps, link.diameter_m, link.length_m, link_flows_m3s[i],
            link.viscosity_m2s, link.diffusivity_m2s);
    }
    incident_.assign(nodes_.size(), {});
    auto &incident = incident_;
    incoming_.assign(nodes_.size(), {});
    auto &incoming = incoming_;
    outgoing_.assign(nodes_.size(), {});
    auto &outgoing = outgoing_;
    std::vector<std::size_t> indegree(nodes_.size(), 0);
    for (std::size_t index = 0; index < links_.size(); ++index) {
        incident[links_[index].from_node].push_back(index);
        incident[links_[index].to_node].push_back(index);
        const double flow = link_flows_m3s[index];
        if (std::abs(flow) <= kFlowEpsilon)
            continue;
        const std::size_t upstream = flow > 0.0
            ? links_[index].from_node : links_[index].to_node;
        const std::size_t downstream = flow > 0.0
            ? links_[index].to_node : links_[index].from_node;
        outgoing[upstream].push_back(index);
        incoming[downstream].push_back(index);
        ++indegree[downstream];
    }
    std::deque<std::size_t> ready;
    for (std::size_t node = 0; node < nodes_.size(); ++node)
        if (indegree[node] == 0)
            ready.push_back(node);
    order_.clear();
    auto &order = order_;
    std::vector<bool> listed(nodes_.size(), false);
    while (!ready.empty()) {
        const std::size_t node = ready.front();
        ready.pop_front();
        if (listed[node]) continue;
        listed[node] = true;
        order.push_back(node);
        for (std::size_t link_index : outgoing[node]) {
            const double flow = link_flows_m3s[link_index];
            const std::size_t downstream = flow > 0.0
                ? links_[link_index].to_node : links_[link_index].from_node;
            if (indegree[downstream] > 0 && --indegree[downstream] == 0)
                ready.push_back(downstream);
        }
    }
    for (std::size_t node = 0; node < nodes_.size(); ++node)
        if (!listed[node]) order.push_back(node);

}

void EpanetChemicalModel::step(
    double dt_s, const std::vector<double> &link_flows_m3s,
    const std::vector<double> &external_inflows_m3s,
    const std::vector<EpanetChemicalSource> &sources) {
    // Strang split of uniform ageing and advection: each parcel ages at
    // one second per second, independently of flow or chemical kinetics.
    if (age_tracking_) {
        for (std::size_t e = 0; e < links_.size(); ++e)
            transform_segments(e, 1.0, 0.5 * dt_s);
        for (std::size_t n = 0; n < nodes_.size(); ++n)
            if (!nodes_[n].fixed_external_concentration) node_concentration_kgm3_[n] += dt_s;
    }
    const bool reactive = reactive_;
    if (reactive && reaction_dt_s_ != dt_s) {
        for (std::size_t e = 0; e < links_.size(); ++e)
            reaction_multipliers_[e] = exact_first_order_
                ? std::exp(0.5 * reaction_rates_[e] * dt_s)
                : std::max(0.0, 1.0 + reaction_rates_[e] * dt_s);
        reaction_dt_s_ = dt_s;
    }
    if (reactive) for (std::size_t index = 0; index < segments_.size(); ++index)
        transform_segments(index, reaction_multipliers_[index], 0.0);
    // EPANET mixes the complete volume arriving during a quality timestep,
    // not merely the instantaneous concentration at a pipe outlet. This is
    // essential when a concentration front reaches a node part-way through a
    // timestep.
    const auto &incident = incident_;
    const auto &incoming = incoming_;
    const auto &outgoing = outgoing_;
    const auto &order = order_;

    const auto take_outflow = [&](std::size_t link_index, double flow,
                                  double requested, double &volume,
                                  double &mass) {
        std::deque<Segment> &pipe = segments_[link_index];
        double remaining = requested;
        while (remaining > kVolumeEpsilon && !pipe.empty()) {
            Segment &segment = flow > 0.0 ? pipe.back() : pipe.front();
            const double amount = std::min(remaining, segment.volume_m3);
            volume += amount;
            mass += amount * segment_value(link_index, segment);
            segment.volume_m3 -= amount;
            remaining -= amount;
            if (segment.volume_m3 <= kVolumeEpsilon) {
                if (flow > 0.0) pipe.pop_back(); else pipe.pop_front();
            }
        }
    };
    const auto add_inflow = [&](std::size_t link_index, double flow,
                                double volume, double concentration) {
        if (links_[link_index].volume_m3 <= kVolumeEpsilon)
            return;
        std::deque<Segment> &pipe = segments_[link_index];
        Segment *last = nullptr;
        if (!pipe.empty()) last = flow > 0.0 ? &pipe.front() : &pipe.back();
        if (last != nullptr && std::abs(segment_value(link_index, *last) - concentration) < concentration_tolerance_) {
            const double mixed = (segment_value(link_index, *last) * last->volume_m3 + concentration * volume) / (last->volume_m3 + volume);
            last->concentration_kgm3 = stored_value(link_index, mixed);
            last->volume_m3 += volume;
        }
        else {
            const double stored = stored_value(link_index, concentration);
            if (flow > 0.0) pipe.push_front(Segment{volume, stored});
            else pipe.push_back(Segment{volume, stored});
        }
    };

    for (std::size_t node : order) {
        if (nodes_[node].tank_volume_m3 >= 0.0)
            node_concentration_kgm3_[node] *= exact_first_order_
                ? std::exp(nodes_[node].tank_reaction_per_s * dt_s)
                : std::max(0.0, 1.0 + nodes_[node].tank_reaction_per_s * dt_s);
        double inflow_volume = 0.0;
        double inflow_mass = 0.0;
        for (std::size_t link_index : incoming[node]) {
            const double flow = link_flows_m3s[link_index];
            const double volume = std::abs(flow) * dt_s;
            if (links_[link_index].volume_m3 <= kVolumeEpsilon) {
                const std::size_t upstream = flow > 0.0
                    ? links_[link_index].from_node : links_[link_index].to_node;
                inflow_volume += volume;
                inflow_mass += volume * node_concentration_kgm3_[upstream];
            } else {
                take_outflow(link_index, flow, volume, inflow_volume, inflow_mass);
            }
        }
        const double external_volume = std::max(0.0, external_inflows_m3s[node]) * dt_s;
        inflow_volume += external_volume;
        if (nodes_[node].tank_volume_m3 >= 0.0) {
            // Complete mixing: mix incoming mass with stored mass, then
            // withdraw the outgoing volume at the new concentration.
            const double mixed_volume = nodes_[node].tank_volume_m3 + inflow_volume;
            if (mixed_volume > kVolumeEpsilon)
                node_concentration_kgm3_[node] =
                    (nodes_[node].tank_volume_m3 * node_concentration_kgm3_[node] + inflow_mass) / mixed_volume;
            double withdrawn = 0.0;
            for (std::size_t link_index : outgoing[node])
                withdrawn += std::abs(link_flows_m3s[link_index]) * dt_s;
            nodes_[node].tank_volume_m3 = std::max(0.0, mixed_volume - withdrawn);
        } else if (!nodes_[node].fixed_external_concentration && inflow_volume > kVolumeEpsilon)
            node_concentration_kgm3_[node] = inflow_mass / inflow_volume;
        else if (!nodes_[node].fixed_external_concentration && reactive) {
            double sum = 0.0;
            std::size_t count = 0;
            for (std::size_t i : incident[node]) {
                if (segments_[i].empty()) continue;
                if (links_[i].from_node == node) {sum += segment_value(i, segments_[i].front()); ++count;}
                else if (links_[i].to_node == node) {sum += segment_value(i, segments_[i].back()); ++count;}
            }
            if (count) node_concentration_kgm3_[node] = sum / count;
        }
        if (nodes_[node].fixed_external_concentration)
            node_concentration_kgm3_[node] = nodes_[node].initial_concentration_kgm3;

        double outflow_volume = std::max(0.0, -external_inflows_m3s[node]) * dt_s;
        for (std::size_t link_index : outgoing[node])
            outflow_volume += std::abs(link_flows_m3s[link_index]) * dt_s;
        const EpanetChemicalSource &source = sources[node];
        if (outflow_volume > kVolumeEpsilon) {
            if (nodes_[node].fixed_external_concentration &&
                source.type == EpanetChemicalSourceType::Concentration)
                node_concentration_kgm3_[node] = source.strength_si;
            else if (nodes_[node].fixed_external_concentration &&
                     source.type == EpanetChemicalSourceType::Mass)
                node_concentration_kgm3_[node] =
                    source.strength_si * dt_s / outflow_volume;
            else if (nodes_[node].fixed_external_concentration &&
                     source.type == EpanetChemicalSourceType::Setpoint)
                node_concentration_kgm3_[node] = conservative_transport_
                    ? std::max(source.strength_si, node_concentration_kgm3_[node])
                    : std::max(source.strength_si - node_concentration_kgm3_[node], 0.0);
            else if (nodes_[node].fixed_external_concentration &&
                     source.type == EpanetChemicalSourceType::FlowPaced)
                node_concentration_kgm3_[node] = source.strength_si;
            else if (source.type == EpanetChemicalSourceType::Concentration &&
                external_volume > kVolumeEpsilon)
                node_concentration_kgm3_[node] +=
                    source.strength_si * external_volume / outflow_volume;
            else if (source.type == EpanetChemicalSourceType::Mass)
                node_concentration_kgm3_[node] += source.strength_si * dt_s / outflow_volume;
            else if (source.type == EpanetChemicalSourceType::Setpoint)
                node_concentration_kgm3_[node] = std::max(
                    node_concentration_kgm3_[node], source.strength_si);
            else if (source.type == EpanetChemicalSourceType::FlowPaced)
                node_concentration_kgm3_[node] += source.strength_si;
        }
        node_concentration_kgm3_[node] = nodes_[node].trace_origin ? 1.0 : std::max(0.0, node_concentration_kgm3_[node]);
        for (std::size_t link_index : outgoing[node]) {
            const double flow = link_flows_m3s[link_index];
            add_inflow(link_index, flow, std::abs(flow) * dt_s,
                       node_concentration_kgm3_[node]);
        }
    }
    if (exact_first_order_ && reactive)
        for (std::size_t e = 0; e < links_.size(); ++e) {
            transform_segments(e, reaction_multipliers_[e], 0.0);
        }
    if (exact_first_order_) {
        for (double value : node_concentration_kgm3_)
            if (!std::isfinite(value))
                throw std::runtime_error("First-order quality growth exceeded finite concentration range.");
    }
    if (age_tracking_)
        for (std::size_t e = 0; e < links_.size(); ++e)
            transform_segments(e, 1.0, 0.5 * dt_s);
}

void EpanetChemicalModel::mix_nodes(
    const std::vector<double> &link_flows_m3s,
    const std::vector<double> &external_inflows_m3s,
    const std::vector<EpanetChemicalSource> &sources) {
    std::vector<double> base_mass(nodes_.size(), 0.0);
    std::vector<double> base_flow(nodes_.size(), 0.0);
    for (std::size_t index = 0; index < links_.size(); ++index) {
        const double flow = link_flows_m3s[index];
        if (std::abs(flow) <= kFlowEpsilon || links_[index].volume_m3 <= kVolumeEpsilon)
            continue;
        const std::size_t downstream = flow > 0.0
            ? links_[index].to_node : links_[index].from_node;
        const double magnitude = std::abs(flow);
        base_mass[downstream] += magnitude * outlet_concentration(index, flow);
        base_flow[downstream] += magnitude;
    }

    std::vector<double> values = node_concentration_kgm3_;
    const std::size_t iteration_limit = std::max<std::size_t>(4, nodes_.size() + 1);
    for (std::size_t iteration = 0; iteration < iteration_limit; ++iteration) {
        std::vector<double> mass = base_mass;
        std::vector<double> inflow = base_flow;
        for (std::size_t index = 0; index < links_.size(); ++index) {
            const double flow = link_flows_m3s[index];
            if (std::abs(flow) <= kFlowEpsilon || links_[index].volume_m3 > kVolumeEpsilon)
                continue;
            const std::size_t upstream = flow > 0.0
                ? links_[index].from_node : links_[index].to_node;
            const std::size_t downstream = flow > 0.0
                ? links_[index].to_node : links_[index].from_node;
            const double magnitude = std::abs(flow);
            mass[downstream] += magnitude * values[upstream];
            inflow[downstream] += magnitude;
        }
        std::vector<double> next = values;
        double maximum_change = 0.0;
        for (std::size_t index = 0; index < nodes_.size(); ++index) {
            const EpanetChemicalSource &source = sources[index];
            if (nodes_[index].trace_origin) {
                next[index] = 1.0;
            } else if (nodes_[index].fixed_external_concentration) {
                next[index] = nodes_[index].initial_concentration_kgm3;
                if (source.type == EpanetChemicalSourceType::Concentration || source.type == EpanetChemicalSourceType::FlowPaced)
                    next[index] = source.strength_si;
                else if (source.type == EpanetChemicalSourceType::Setpoint)
                    next[index] = std::max(next[index], source.strength_si);
                else if (source.type == EpanetChemicalSourceType::Mass) {
                    double outflow = std::max(0.0, -external_inflows_m3s[index]);
                    for (std::size_t e = 0; e < links_.size(); ++e) {
                        if (links_[e].from_node == index) outflow += std::max(0.0, link_flows_m3s[e]);
                        if (links_[e].to_node == index) outflow += std::max(0.0, -link_flows_m3s[e]);
                    }
                    if (outflow > kFlowEpsilon) next[index] = source.strength_si / outflow;
                }
            } else if (nodes_[index].tank_volume_m3 >= 0.0) {
                next[index] = node_concentration_kgm3_[index];
            } else {
                const double external = std::max(0.0, external_inflows_m3s[index]);
                if (source.type == EpanetChemicalSourceType::Concentration && external > 0.0) {
                    mass[index] += external * source.strength_si;
                } else if (source.type == EpanetChemicalSourceType::Mass) {
                    mass[index] += source.strength_si;
                }
                inflow[index] += external;
                if (inflow[index] > kFlowEpsilon)
                    next[index] = mass[index] / inflow[index];
                if (source.type == EpanetChemicalSourceType::Setpoint)
                    next[index] = std::max(next[index], source.strength_si);
                else if (source.type == EpanetChemicalSourceType::FlowPaced)
                    next[index] += source.strength_si;
            }
            next[index] = std::max(0.0, next[index]);
            maximum_change = std::max(maximum_change,
                                      std::abs(next[index] - values[index]));
        }
        values.swap(next);
        if (maximum_change < 1.0e-12)
            break;
    }
    node_concentration_kgm3_.swap(values);
}

double EpanetChemicalModel::outlet_concentration(
    std::size_t link_index, double flow_m3s) const {
    const std::deque<Segment> &pipe = segments_[link_index];
    if (pipe.empty()) {
        const std::size_t upstream = flow_m3s >= 0.0
            ? links_[link_index].from_node : links_[link_index].to_node;
        return node_concentration_kgm3_[upstream];
    }
    return segment_value(link_index, flow_m3s >= 0.0 ? pipe.back() : pipe.front());
}

void EpanetChemicalModel::displace(
    std::size_t link_index, double flow_m3s, double dt_s,
    double inlet_concentration_kgm3) {
    std::deque<Segment> &pipe = segments_[link_index];
    const double volume = std::min(std::abs(flow_m3s) * dt_s,
                                   links_[link_index].volume_m3);
    double remaining = volume;
    while (remaining > kVolumeEpsilon && !pipe.empty()) {
        Segment &outlet = flow_m3s > 0.0 ? pipe.back() : pipe.front();
        const double removed = std::min(remaining, outlet.volume_m3);
        outlet.volume_m3 -= removed;
        remaining -= removed;
        if (outlet.volume_m3 <= kVolumeEpsilon) {
            if (flow_m3s > 0.0) pipe.pop_back(); else pipe.pop_front();
        }
    }
    if (volume <= kVolumeEpsilon)
        return;
    const Segment inlet{volume, stored_value(link_index, inlet_concentration_kgm3)};
    if (flow_m3s > 0.0) pipe.push_front(inlet); else pipe.push_back(inlet);
}

std::vector<double> EpanetChemicalModel::link_average_concentration_kgm3(
    const std::vector<double> &link_flows_m3s) const {
    if (link_flows_m3s.size() != links_.size())
        throw std::invalid_argument("Chemical flow vector does not match the link index.");
    std::vector<double> result;
    result.reserve(links_.size());
    for (std::size_t index = 0; index < links_.size(); ++index) {
        if (segments_[index].empty()) {
            const std::size_t upstream = link_flows_m3s[index] >= 0.0
                ? links_[index].from_node : links_[index].to_node;
            result.push_back(node_concentration_kgm3_[upstream]);
            continue;
        }
        double mass = 0.0;
        double volume = 0.0;
        for (const Segment &segment : segments_[index]) {
            mass += segment.volume_m3 * segment_value(index, segment);
            volume += segment.volume_m3;
        }
        result.push_back(volume > kVolumeEpsilon ? mass / volume : 0.0);
    }
    return result;
}
