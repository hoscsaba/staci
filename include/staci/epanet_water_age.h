#ifndef STACI_EPANET_WATER_AGE_H
#define STACI_EPANET_WATER_AGE_H

#include <cstddef>
#include <deque>
#include <vector>

struct EpanetWaterAgeNode {
    bool fixed_zero_age = false;
};

struct EpanetWaterAgeLink {
    std::size_t from_node = 0;
    std::size_t to_node = 0;
    double volume_m3 = 0.0;
};

enum class EpanetChemicalSourceType {
    None,
    Concentration,
    Mass,
    Setpoint,
    FlowPaced
};

struct EpanetChemicalNode {
    double initial_concentration_kgm3 = 0.0;
    bool fixed_external_concentration = false;
    double tank_volume_m3 = -1.0; // negative means a junction/reservoir
    double tank_reaction_per_s = 0.0;
    bool trace_origin = false;
};

struct EpanetChemicalLink {
    std::size_t from_node = 0;
    std::size_t to_node = 0;
    double volume_m3 = 0.0;
    // First-order total reaction coefficient in SI [1/s]. Negative values
    // consume the chemical and positive values produce it.
    double reaction_coefficient_per_s = 0.0;
    double initial_concentration_kgm3 = 0.0;
    double diameter_m = 0.0;
    double length_m = 0.0;
    double wall_mps = 0.0;
    double viscosity_m2s = 1.1e-5 * 0.3048 * 0.3048;
    double diffusivity_m2s = 1.3e-8 * 0.3048 * 0.3048;
};

struct EpanetChemicalSource {
    EpanetChemicalSourceType type = EpanetChemicalSourceType::None;
    // kg/m3 for CONCEN, SETPOINT, and FLOWPACED; kg/s for MASS.
    double strength_si = 0.0;
};

// Chemical transport uses the same segment displacement and instantaneous
// node-mixing model as the existing water-age calculation. Concentrations are
// stored exclusively in SI kg/m3.
class EpanetChemicalModel {
public:
    EpanetChemicalModel(std::vector<EpanetChemicalNode> nodes,
                        std::vector<EpanetChemicalLink> links,
                        double quality_timestep_s, double concentration_tolerance = 1.0e-12,
                        bool conservative_transport = false, bool age_tracking = false, bool exact_first_order = false);
    // External flows are signed: positive supply, negative consumption.
    void advance(double duration_s,
                 const std::vector<double> &link_flows_m3s,
                 const std::vector<double> &external_inflows_m3s,
                 const std::vector<EpanetChemicalSource> &sources);
    const std::vector<double> &node_concentration_kgm3() const {
        return node_concentration_kgm3_;
    }
    std::vector<double> link_average_concentration_kgm3(
        const std::vector<double> &link_flows_m3s) const;

private:
    struct Segment { double volume_m3; double concentration_kgm3; };
    std::vector<EpanetChemicalNode> nodes_;
    std::vector<EpanetChemicalLink> links_;
    std::vector<std::deque<Segment> > segments_;
    std::vector<double> node_concentration_kgm3_;
    bool conservative_transport_;
    bool age_tracking_;
    bool exact_first_order_;
    double concentration_tolerance_;
    double quality_timestep_s_;

    std::vector<double> segment_scale_, segment_offset_, segment_abs_bound_;
    double segment_value(std::size_t e, const Segment &segment) const;
    double stored_value(std::size_t e, double physical);
    void normalize_segments(std::size_t e);
    void transform_segments(std::size_t e, double multiplier, double increment);

    // Per-hydraulic-interval cache; never reused across advance() calls.
    std::vector<std::vector<std::size_t> > incident_, incoming_, outgoing_;
    std::vector<std::size_t> order_;
    std::vector<double> reaction_rates_, reaction_multipliers_;
    double reaction_dt_s_ = -1.0;
    double transport_timestep_s_ = 0.0;
    bool reactive_ = false;
    void prepare_transport(const std::vector<double> &link_flows_m3s);

    void step(double dt_s, const std::vector<double> &link_flows_m3s,
              const std::vector<double> &external_inflows_m3s,
              const std::vector<EpanetChemicalSource> &sources);
    void mix_nodes(const std::vector<double> &link_flows_m3s,
                   const std::vector<double> &external_inflows_m3s,
                   const std::vector<EpanetChemicalSource> &sources);
    double outlet_concentration(std::size_t link_index, double flow_m3s) const;
    void displace(std::size_t link_index, double flow_m3s, double dt_s,
                  double inlet_concentration_kgm3);
};

class EpanetWaterAgeModel {
public:
    EpanetWaterAgeModel(std::vector<EpanetWaterAgeNode> nodes,
                        std::vector<EpanetWaterAgeLink> links,
                        double quality_timestep_s);
    void advance(double duration_s, const std::vector<double> &link_flows_m3s);
    const std::vector<double> &node_age_s() const { return node_age_s_; }
    std::vector<double> link_average_age_s(
        const std::vector<double> &link_flows_m3s) const;

private:
    struct Segment { double volume_m3; double age_s; };
    std::vector<EpanetWaterAgeNode> nodes_;
    std::vector<EpanetWaterAgeLink> links_;
    std::vector<std::deque<Segment> > segments_;
    std::vector<double> node_age_s_;
    double quality_timestep_s_;

    void step(double dt_s, const std::vector<double> &link_flows_m3s);
    void mix_nodes(double elapsed_s, const std::vector<double> &link_flows_m3s);
    double outlet_age(std::size_t link_index, double flow_m3s) const;
    void displace(std::size_t link_index, double flow_m3s, double dt_s,
                  double inlet_age_s);
};

#endif
