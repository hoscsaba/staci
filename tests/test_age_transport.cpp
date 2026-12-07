#include "quality_model.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
void near(double a,double b,double tol,const char *label) {
    if (!std::isfinite(a) || std::abs(a-b)>tol) {std::cerr<<label<<": "<<a<<" != "<<b<<'\n';throw std::runtime_error(label);}
}
int main() {
    auto age=quality::Definition::water_age();
    quality::Transport pipe(age,{{0,true},{0,false}},{{0,1,10,0,0}},0.25,1e-12);
    pipe.advance(100,{1},{0,-1},{{},{}});
    near(pipe.node_values()[1],10,0.3,"pipe travel age");
    near(pipe.link_values({1})[0],5,0.15,"pipe mean age");
    quality::Transport stagnant(age,{{100,false}}, {},1,1e-12);
    stagnant.advance(17,{}, {0}, {{}});
    near(stagnant.node_values()[0],117,1e-10,"isolated node ages");
    quality::Transport stagnant_pipe(age,{{100,false},{100,false}},{{0,1,10,0,100}},1,1e-12);
    stagnant_pipe.advance(17,{0},{0,0},{{},{}});
    near(stagnant_pipe.link_values({0})[0],117,1e-10,"isolated stored water ages");
    quality::Transport reverse(age,{{0,false},{0,true}},{{0,1,10,0,0}},0.25,1e-12);
    reverse.advance(100,{-1},{-1,0},{{},{}});
    near(reverse.node_values()[0],10,0.3,"reverse travel age");
    // Tank age moment increases by V*dt without exchange.
    quality::Transport isolated_tank(age,{{40,false,100}}, {},2,1e-12);
    isolated_tank.advance(20,{}, {0}, {{}});
    near(isolated_tank.node_values()[0],60,1e-10,"tank storage ages");
    // Age-moment balance: 100 m3 at 10 s ages for 10 s, receives
    // 10 m3 fresh water, then releases 20 m3 at the mixed age.
    quality::Transport tank_balance(age,{{0,true},{10,false,100},{0,false}},
        {{0,1,0,0,0},{1,2,0,0,0}},10,1e-12);
    tank_balance.advance(10,{1,2},{0,0,0},{{},{},{}});
    near(tank_balance.node_values()[1]*90 + tank_balance.node_values()[2]*20,2000,1e-8,"tank age-moment balance");
    std::vector<EpanetSteadyQualityNode> nodes(3);
    nodes[0].id="R";nodes[0].fixed_age=true;
    nodes[1].id="T";nodes[1].age_storage_volume_m3=100;
    nodes[2].id="D";
    std::vector<EpanetSteadyQualityLink> links={{"P",0,1,1,10,0},{"Q",1,2,1,5,0}};
    auto steady=age.steady(nodes,links,true,false);
    near(steady.node_age_s[1],110,1e-8,"steady mixed tank V/Q");
    near(steady.node_age_s[2],115,1e-8,"steady downstream age");
    quality::Transport tank(age,{{0,true},{0,false,100},{0,false}},
        {{0,1,10,0,0},{1,2,5,0,0}},0.25,1e-12);
    tank.advance(2000,{1,1},{0,0,-1},{{},{},{}});
    near(tank.node_values()[1],steady.node_age_s[1],0.5,"EPS tank approaches steady");
    near(tank.node_values()[2],steady.node_age_s[2],0.5,"EPS downstream approaches steady");
    const auto before=tank.node_values()[1];
    tank.advance(0,{1,1},{0,0,-1},{{},{},{}});
    near(tank.node_values()[1],before,1e-10,"report preserves tank age");
    nodes.push_back({"isolated"});
    steady=age.steady(nodes,links,true,false);
    if (!std::isnan(steady.node_age_s.back())) throw std::runtime_error("isolated steady age must be unbounded");
    // A closed circulation has no finite steady age; the supplied branch survives.
    nodes.push_back({"loop"});links.push_back({"A",3,4,1,1,0});links.push_back({"B",4,3,1,1,0});
    steady=age.steady(nodes,links,true,false);
    if (!std::isnan(steady.node_age_s[3]) || !std::isnan(steady.node_age_s[4])) throw std::runtime_error("circulation must be unbounded");
    near(steady.node_age_s[2],115,1e-8,"finite part survives disconnected circulation");
    return 0;
}
