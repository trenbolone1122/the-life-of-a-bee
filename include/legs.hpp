#pragma once
#include "bee.hpp"
#include <functional>
// Optional helpers around bee::legs. Nothing here changes bee.hpp.
// Leg order everywhere: 0 left fore, 1 right fore, 2 left middle, 3 right middle, 4 left hind, 5 right hind.
// Every position below is Actor-local, unscaled mm. Pass it through Actor::pt for world space.
namespace bee {
struct LegPose {
 V socket,coxa,trochanter,knee,ankle; // coxa, trochanter: distal ends
 V tarsus[5];                         // distal ends of basitarsus, three small tarsomeres, distitarsus
 V toe;                               // = tarsus[4], the point that stays locked while planted
 V outer;                             // normal of the broad outer face of the tibia (the pollen basket on hind legs)
 float phase=0,grip=1;                // step phase [0,1), claw flexion 0 open .. 1 gripping
 bool planted=true;
};
// Where a foot stands. Replaces the flat ground at local y = -3.15. Gets the flat-ground foot target,
// writes the contact point and unit surface normal, returns false to keep the flat ground.
// The lock holds if the surface itself does not move in the world.
using FootSurface=std::function<bool(V flat,V&point,V&normal)>;
// What no part of a leg may enter. Returns the clearance at p: positive outside, negative inside, large when nothing is near.
// n is the unit direction out of the solid. Everything under the upper surface counts as inside, at any depth.
// Describe the surface that is DRAWN, and keep it continuous across edges, or the limbs will jump. Pure and safe to call from several threads. Called a few thousand times per leg near contact.
using LegSolid=std::function<float(V p,V&n)>;
struct LegGround {
 FootSurface foot;                    // empty = flat ground
 LegSolid solid;                      // empty = no limb collision
 float skin=.045f;                    // gap kept by planted legs, mm; limbs in the air keep up to `air` more
 float air=.20f;
 bool stepped=false;                  // for walking over holes. true: `foot` is only asked at the spots where a foot lifts off and lands, so it may snap to a rim. The swing blends
                                      // from one to the other, and each shift is cut to what the leg can reach (0.15 to 1.2 mm by leg and direction). Assumes a straight path
 float clock=-1;                      // film seconds. 0 or more: hanging legs sway slowly on this clock, for slow motion where Actor.t hardly moves. Fades out as flight reaches 0
 std::array<float,6> lift{};          // extra toe height along the ground normal, mm. Claws open while it is above 0; the leg counts as planted at 0
};
// Sample of the real leg skin: segments, pollen load, claws and pad, hair excluded.
enum LegPart {LEG_COXA,LEG_TROCHANTER,LEG_FEMUR,LEG_TIBIA,LEG_POLLEN,LEG_BASITARSUS,LEG_TARSUS,LEG_CLAW};
struct LegPoint {V p;int leg;LegPart part;};
// Round cone along a drawn limb, a to b with radii ra, rb. Broad limbs (hind tibia, hind basitarsus) are three side by side. Hair excluded.
struct LegLimb {V a,b;float ra,rb;int leg;LegPart part;};
struct LegGap {float mm=1e9f;int leg=-1;LegPart part=LEG_COXA;V p,n;};  // smallest clearance found

// Planted feet stay fixed in the world when the actor moves exactly 4.8*scale mm along its +Z per gait cycle.
// `walk` only lifts the feet; it never changes where they are planted.
std::array<LegPose,6> legPose(const Actor&,const FootSurface* =nullptr);
std::array<LegPose,6> legPose(const Actor&,const LegGround&);            // bent clear of the solid
std::vector<LegLimb> legLimbs(const Actor&,const LegGround&);            // the same legs legsOver draws
std::vector<LegPoint> legSkin(const Actor&,const LegGround&,float step=.15f);
LegGap legGap(const Actor&,const LegGround&,float step=.15f);            // after the solve; the same legs legsOver draws
V foot(const Actor&,int leg);         // world contact point on the ground while planted, otherwise the airborne toe
// `work` selects by load. load > .001: pollen grooming, 1.5 s cycle on Actor.t (fore 0-.5, middle .5-1, hind 1-1.5 s),
// four feet planted throughout. load = 0: forefeet knead wax at the mandibles. Hold `gait` constant during either.
void legsOn(Scene&,const Actor&,const FootSurface&);                     // feet follow the surface, limbs are not checked
void legsOver(Scene&,const Actor&,const LegGround&);                     // feet follow it and every limb stays out of the solid
}
