#pragma once
#include "bee.hpp"
#include "legs.hpp"
// Hero daisy shared by shots 6 (landing), 7 (pollen), 8 (nectar). mm, Y up.
// Everything is a pure function of film seconds, so shots cut together exactly.
namespace bee {
constexpr float APPROACH=43.40f;      // film seconds: from here heroPerch is the incoming path and the legs are solved against the flower
constexpr float TOUCHDOWN=44.40f;     // film seconds: FIRST contact, both hind feet. Nothing touches before; the flower moves from this instant on
constexpr float LIFTOFF=55.05f;       // film seconds: the feet leave it at the end of shot 8
// Cue sheet, film seconds. Sound may read these directly; every motion below is driven from them.
constexpr float STEPS_END=46.30f;     // she stops walking and starts to groom
constexpr float GROOM_FROM=46.40f, GROOM_BEAT=1.0f; // three beats: forelegs brush the head (two sweeps, 46.4 46.9), middle legs pass pollen back (47.4),
                                                // hind legs press it into the baskets (48.4); then the head again (49.4 49.9)
constexpr float PUFFS[]={46.62f,47.12f,48.10f,48.75f}; // a little cloud of grains leaves her
constexpr float SHOT7_SPEED=.5f;      // action seconds per screen second
constexpr float SIP_OUT=50.00f, LAP_FROM=50.70f, LAP_PERIOD=.40f; constexpr int LAPS=10; // touches at 50.7 51.1 .. 54.3
constexpr float SIP_IN=54.50f, WINGS_ON=54.80f; // tongue starts to fold; wings start
constexpr float LAP_RATE=5, SHOT8_SPEED=1/(LAP_RATE*LAP_PERIOD); // .5: optics.hpp laps 5 times per action second
// A foot, or anything else resting on the flower. Flower-local position, radius of the dent, depth.
struct Press { V p; float r=.55f, depth=.12f; };
// Something slim lying among the florets, flower-local: a leg segment or the tongue. The florets bend out of its way.
struct Rod { V a,b; float ra=.1f, rb=.1f; bool foot=false; };   // foot: tarsus or claw, which the florets rest against
// Where one foot belongs, flower-local: a fixed point of the drawn surface, its normal, and how far the toe still hangs above it.
struct Foothold { V p,n{0,1,0}; float lift=0; };
struct Bloom {
 V c={0,0,0};                         // rest centre of the disk surface, world
 V up={.085f,.955f,.285f};            // rest normal of the disk (normalised on use)
 float yaw=0;                         // radians around the normal
 float R=11, petal=30;                 // disk radius, ray length beyond the disk
 float ground=-300;                   // world height of the soil
 float t=0, weight=0;                 // seconds for wind; 0 empty .. 1 bee standing (may overshoot)
 V lean={0,0,0};                      // flower-local position of the load: the head tips towards it
 int lod=0, seed=11;                  // 0 macro (<=1.2M tris), 1 near, 2 wide (<=60k), 3 meadow (<400 with plant=false)
 float dew=1;                         // 0 dry .. 1 morning
 bool plant=true;                     // stem, leaves and bracts
 bool hero=false;                     // petals answer the landing and the take-off
 V nectar={0,-99,0}; float fill=0;    // flower-local centre of the open nectar floret (y<-50 = none), 1 full .. 0 drained
 V tip={0,-99,0}; float touch=0;      // flower-local tongue tip, 1 while it is in the liquid
 std::vector<Press> press;            // contacts, flower-local
 std::vector<Rod> rods;               // limbs among the florets, flower-local
 std::vector<float> sway;             // radians each ray lags behind the moving head (empty = none)
 bool placed=false;                   // the hero stands or lands: `feet` and `body` hold
 std::array<Foothold,6> feet;         // leg order of legs.hpp
 Basis body;                          // flower-local thorax frame the footholds were solved for
};
Basis bloomFrame(const Bloom&);       // origin on the disk surface, y = normal. Includes wind and the dip under weight
float bloomHeight(const Bloom&,float x,float z); // flower-local height of the floret tops the feet stand on
void daisy(Scene&,const Bloom&);      // appends the flower only: no camera, lights or bee
Bloom heroBloom(float film);          // the hero flower at film seconds, weight response included
Actor heroPerch(float film);          // hero worker, film >= APPROACH: sinks steadily until TOUCHDOWN, then lands and stands. Blend the flight into this
// One simulation carries her body, the three leg pairs, the flower head on its stem and the lagging rays. Film seconds.
struct Impact { float weight,rise,nose; std::array<float,6> lift; std::array<float,3> force; }; // stem load (1 = at rest), body above its stance mm, nose-up rad, toe gaps mm, share of her weight on each leg pair
Impact heroImpact(float film);
// The disk is a low dome and the rays bend, so feet need the real surface. Draw a standing hero with heroInsect
// (shell, optics, legsOn, wings) instead of insect; it also dusts her fur with pollen, dust 0..1.
FootSurface bloomSurface(const Bloom&,const Actor&);
// Contact mesh: the triangles daisy() draws for the rays near her, as a height map with steep skirts at their edges, and the floret level of the disk.
LegSolid bloomSolid(const Bloom&,const Actor&);
LegGround bloomGround(const Bloom&,const Actor&);   // both, with the toe gaps: hand this to legsOver or legPose
void heroInsect(Scene&,const Actor&,const Bloom&,float dust=.6f);
}
