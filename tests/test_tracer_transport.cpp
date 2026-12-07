#include "quality_model.h"
#include <cmath>
#include <iostream>
#include <stdexcept>

void near(double a, double b, const char *label) {
    if (!std::isfinite(a) || std::abs(a-b) > 1e-10) {
        std::cerr << label << ": " << a << " != " << b << '\n';
        throw std::runtime_error(label);
    }
}
int main() {
    const auto model = quality::Definition::tracer();
    // Large requested time step, short pipe: mass must not disappear.
    quality::Transport pipe(model, {{0.002,true},{0.0,false}},
        {{0,1,1.0,-100,0.0,1,1,-100}}, 100, 1e-14);
    double discharged = 0;
    for (int i=0;i<20;++i) {
        pipe.advance(0.25,{1.0},{0.0,-1.0},{{},{}});
        discharged += pipe.node_values()[1]*0.25;
    }
    near(discharged + pipe.link_values({1.0})[0], 0.002*5, "pipe mass balance");
    near(pipe.node_values()[1],0.002,"passive overrides reactions");
    quality::Transport reverse(model, {{0,false},{0.003,true}},{{0,1,2,0,0}},100,1e-14);
    reverse.advance(5,{-1},{-1,0},{{},{}});
    near(reverse.node_values()[0],0.003,"reverse flow");
    quality::Transport mixing(model, {{0.001,true},{0.003,true},{0,false}},
        {{0,2,0,0,0},{1,2,0,0,0}},1,1e-14);
    mixing.advance(1,{1,3},{0,0,-4},{{},{},{}});
    near(mixing.node_values()[2],0.0025,"two-source mixing");
    quality::Transport tank(model, {{0,true},{0.001,false,100,-100},{0,false}},
        {{0,1,0,0,0},{1,2,0,0,0}},10,1e-14);
    tank.advance(10,{1,2},{0,0,0},{{},{},{}});
    const double concentration=0.1/110;
    near(tank.node_values()[1],concentration,"tank mixing");
    near(90*concentration+20*tank.node_values()[2],0.1,"tank mass balance");
    tank.advance(0,{1,2},{0,0,0},{{},{},{}});
    near(tank.node_values()[1],concentration,"report preserves tank storage");
    quality::Transport isolated(model, {{0.007,false}}, {},1,1e-14);
    isolated.advance(100,{}, {0}, {{}});
    near(isolated.node_values()[0],0.007,"isolated initial value");
    // Flow reverses in the same pipe without losing the stored tracer.
    quality::Transport reversal(model, {{0.001,true},{0.003,true}},{{0,1,2,0,0}},1,1e-14);
    reversal.advance(3,{1},{0,0},{{},{}});
    near(reversal.link_values({1})[0],0.001,"filled forward");
    reversal.advance(1,{-1},{0,0},{{},{}});
    near(reversal.link_values({-1})[0],0.002,"reverse retains stored mass");
    // Closed directed circuit conserves mass even though no boundary exists.
    quality::Transport cycle(model, {{0,false},{0,false}},
        {{0,1,1,0,0.001},{1,0,1,0,0.003}},100,1e-14);
    cycle.advance(10,{1,1},{0,0},{{},{}});
    auto values=cycle.link_values({1,1});
    near(values[0]+values[1],0.004,"cycle mass balance");
    return 0;
}
