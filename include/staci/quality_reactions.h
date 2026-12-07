#ifndef STACI_QUALITY_REACTIONS_H
#define STACI_QUALITY_REACTIONS_H
#include <cmath>
namespace quality {
// EPANET first-order wall coefficient [m/s], limited by film transfer.
inline double wall_rate(double wall, double diameter, double length, double flow,
                        double viscosity, double diffusivity) {
    if (diameter <= 0.0 || wall == 0.0) return 0.0;
    if (diffusivity > 0.0) {
        const double re = 4.0 * std::abs(flow) / (3.14159265358979323846 * diameter * viscosity);
        const double sc = viscosity / diffusivity;
        double sh = 2.0;
        if (re >= 2300.0) sh = 0.0149 * std::pow(re, 0.88) * std::pow(sc, 0.333);
        else if (re >= 1.0 && length > 0.0) {
            const double y = diameter / length * re * sc;
            sh = 3.65 + 0.0668 * y / (1.0 + 0.04 * std::pow(y, 0.667));
        }
        const double kf = sh * diffusivity / diameter;
        wall *= kf / (kf + std::abs(wall));
    }
    return 4.0 * wall / diameter;
}
}
#endif
