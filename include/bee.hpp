#pragma once
#include "snow.hpp"
#include <array>
#include <utility>
// All geometric quantities are millimetres. Right-handed Y up, +Z forward, +X anatomical left.
// All Mat colors in linear sRGB, roughness 0..1, spec = dielectric normal reflectance.
namespace bee {
using namespace snow;
struct Basis {
 V p{},x{1,0,0},y{0,1,0},z{0,0,1};
 V vec(V v)const{return x*v.x+y*v.y+z*v.z;}
 V pt(V v)const{return p+vec(v);}
};
inline Basis facing(V p,V forward,V up={0,1,0}){
 V z=norm(forward),x=norm(cross(up,z));return {p,x,cross(z,x),z};
}
inline Basis compose(const Basis&a,const Basis&b){return {a.pt(b.p),a.vec(b.x),a.vec(b.y),a.vec(b.z)};}
struct Actor {
 Basis b;                         // thorax centre. Ground plane at local -3.15, head centre (0,.12,2.95)
 float t=0, scale=1;               // seconds on actor clock, uniform scale
 int lod=0,seed=1;                 // 0 macro, 1 near, 2 colony, 3 far
 float walk=0, gait=0;             // walk blend [0,1], phase cycles, plant travel 4.8mm/cycle
 float flight=0, deploy=0;         // 0..1 leg tuck, 0 folded..1 spread
 double beats=0;                   // integrated cycles, not radians
 float speed=1;                    // action seconds per screen second
 float load=0,sip=0,work=0;        // pollen, proboscis extension, cell work
 float age=.5f;                    // 0 callow, .5 adult, 1 worn
 float pitch=0,yaw=0, abdomen=0;   // head nod (+up), look (+left), abdomen (+up), radians
 bool pov=false;                   // antennae, forefeet, mouth only: lens (0,.54,4.0), looks +Z
 bool still=false;                 // no idle when true
 float stroke=1;                   // sweep gain: 0 spread but still; 1 hover; ~1.3 climb
 // Actor geometry is authored in local mm. Transform exactly once via these helpers.
 V pt(V v)const{return b.pt(v*scale);}
 V vec(V v)const{return b.vec(v);}
};
void shell(Scene&,const Actor&);     // head, thorax, abdomen and intrinsic body groom
void optics(Scene&,const Actor&);    // compound eyes, ocelli, antennae, mouthparts
void legs(Scene&,const Actor&);      // legs & baskets
void wings(Scene&,const Actor&);     // coupled flight mechanism and resting wings
Basis head(const Actor&);            // world axes of head, origin at head centre (defined by shell)
void insect(Scene&,const Actor&);    // assembled by root
struct Time { int frame,shot;float t,u,sec,len; }; // film seconds, shot fraction, local seconds, length
void hive(Scene&,const Time&);       // 0..2, 10..12 (include lenses, bees, lights)
void field(Scene&,const Time&);      // 3..6, 9 (ditto)
void blossom(Scene&,const Time&);    // 7..8
void skyGarden(Scene&,const Time&,V center,float horizon); // surrounding meadow; centre of flower, ground height
void scout(Scene&,const Time&);      // 13 reserved for turntable
}
