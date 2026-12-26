#pragma once
#include "hive_comb.hpp"
// Extras beside the shared contract in hive_comb.hpp. Millimetres, seconds.
namespace bee { namespace comb {
// Wax crumbs that break off a hatching cap and fall in world -Y. openAt is the same open(t) curve that drives hatch();
// each piece leaves when the torn edge reaches it, so the result depends only on t. slow = 2 means half-speed action.
void crumbs(Scene&,const Basis&cell,const std::function<float(float)>&openAt,float t,int seed,float slow=1);
}}
