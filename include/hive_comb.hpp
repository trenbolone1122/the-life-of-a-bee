#pragma once
#include "bee.hpp"
#include <cstdint>
#include <functional>
// Contract between the shots, the tree and the comb builder (src/comb.cpp). Millimetres.
// Sheet frame: origin = centre of cell (0,0) in the plane of the finished rims, +Z out of the comb into the bee space, +Y up, +X along a row.
// Bees stand on local z = 0, so nothing except a cap dome (<= .35) may rise above it.
// Cells have two vertical walls and a point at top and bottom; odd rows shift by +PITCH/2.
namespace bee { namespace comb {
constexpr float PITCH=5.3f, ROW=PITCH*.8660254f, DEPTH=11.5f, TILT=.17f; // TILT: radians the mouth is raised above the base
enum Fill:uint8_t {EMPTY,EGG,LARVA,BROOD,HONEY,NECTAR,POLLEN,BORN,NONE}; // BROOD, HONEY capped. BORN: vacated, ragged cap rim. NONE: no cell. A single one among built cells is the place for a hatch();
// NONE cells that touch other NONE cells, or the end of the range, are open air: the comb thins towards them and closes itself with a rounded, ragged wax edge.
struct Sheet {
 Basis b;                                    // world placement
 int i0=0,i1=0,j0=0,j1=0,seed=1;             // inclusive ranges
 std::function<Fill(int,int)> fill;          // empty = all EMPTY
 std::function<int(int,int)> lod;            // 0 macro, 1 near, 2 colony, 3 far, 4 hidden between combs (closed wax whatever the fill, about 40 triangles). empty = 2
 std::function<float(int,int)> age;          // wax history: 0 fresh ivory-yellow, 1 many brood cycles, dark brown. empty = follows the contents
 // Free-hanging comb. inside(p): mm from local (x,y,0) to the outline, + inside, - in the air. Cells whose centre is not at least 3.3 mm inside are skipped whatever fill says. Towards the outline
 // the whole comb thins (TAPER mm), as where bees are still building: shallower cells, then dents of cells just begun, then a rounded edge 1 to 3 mm outside the outline. Return a large value where the comb is fixed to wood. empty = no outline.
 std::function<float(V)> inside;
 std::function<float(float,float)> bow;      // gentle bend of the whole comb: mm along +Z at local (x,y). Keep it 0 (and level) where bees stand. empty = flat
};
constexpr float TAPER=26, THICK=23.1f;       // width of the thinning border; rim to rim thickness of a two-sided comb
// Share of the full thickness left at a given distance inside the outline, and how far the rims there lie below local z = 0 (mm, positive). Lower feet by recede(in) near a border.
inline float thinning(float in){float u=1-std::min(1.f,std::max(0.f,in/TAPER));return .11f+.89f*(1-std::pow(u,2.2f));}
inline float recede(float in){return in>=TAPER?0.f:(1-thinning(in))*.5f*THICK;}
inline V centre(int i,int j){return {(i+.5f*(j&1))*PITCH,j*ROW,0};}
// Contents of a healthy brood frame. p = cell centre in mm from the middle of the comb, w x h = size of the comb face; the zones scale with it.
// Capped brood in the middle, larvae and eggs round it, an arc of pollen, then open nectar, and capped honey in the top corners.
inline Fill nest(V p,float w,float h,int seed){
 auto rn=[&](int s){uint32_t x=uint32_t(int(std::lround(p.x*8)))*73856093u^uint32_t(int(std::lround(p.y*8)))*19349663u^uint32_t(seed*131+s)*83492791u;x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;x^=x>>16;return (x>>8)*5.9604645e-8f;};
 float x=p.x/(.5f*w),y=p.y/(.5f*h),a=std::atan2(y+.16f,x),k=rn(1);
 float r=std::sqrt(x*x/.46f+(y+.16f)*(y+.16f)/.50f)+.055f*std::sin(3*a+seed)+.04f*std::sin(7*a+2.3f*seed)+.13f*(rn(2)-.5f);
 if(r<.70f)return k<.925f?BROOD:k<.95f?EMPTY:k<.975f?LARVA:BORN;
 if(r<.93f)return k<.60f?LARVA:k<.76f?EGG:k<.86f?EMPTY:BROOD;
 if(r<1.16f)return k<.80f?POLLEN:k<.90f?EMPTY:NECTAR;
 float top=r+.75f*y;return top>1.72f?(k<.93f?HONEY:NECTAR):top>1.25f?(k<.74f?NECTAR:k<.84f?POLLEN:k<.93f?EMPTY:HONEY):(k<.40f?EMPTY:k<.75f?NECTAR:POLLEN);
}
// Outline of a hanging comb for Sheet::inside: a tongue w wide and h long that hangs from y = 0 (no free edge above that line). p in the sheet frame, x = 0 in the middle.
inline float tongue(V p,float w,float h,int seed){
 float a=std::atan2(-p.y+.15f*h,p.x),k=1+.045f*std::sin(3*a+1.7f*seed)+.030f*std::sin(5*a+.9f*seed)+.016f*std::sin(11*a+2.9f*seed),x=std::fabs(p.x)/(.5f*w*k),y=std::max(0.f,-p.y)/(h*k);
 float r=std::pow(std::pow(x,2.5f)+std::pow(y,2.1f),1/2.3f);return (1-r)*std::min(.5f*w,h);
}
// Contents of a wild comb of that shape: capped honey under the branch, open honey, an arc of pollen, brood low in the middle, new empty cells along the edge.
inline Fill wild(V p,float w,float h,int seed){
 uint32_t q=uint32_t(int(std::lround(p.x*8)))*73856093u^uint32_t(int(std::lround(p.y*8)))*19349663u^uint32_t(seed)*83492791u;q^=q>>16;q*=0x7feb352du;q^=q>>15;q*=0x846ca68bu;q^=q>>16;const float k=(q&0xffff)/65536.f,e=(q>>16)/65536.f;
 float x=p.x/(.5f*w),y=-p.y/h,a=std::atan2(y-.62f,x),open=std::sin(.071f*p.x+1.3f*seed)+std::sin(.093f*p.y-.7f*seed+.05f*p.x)+.8f*std::sin(.19f*p.x-.15f*p.y+seed),r=std::sqrt(x*x/.34f+(y-.62f)*(y-.62f)/.105f)+.07f*std::sin(3*a+seed)+.05f*std::sin(7*a+2.3f*seed)+.14f*(e-.5f),in=tongue(p,w,h,seed);
 if(in<9)return k<.80f?EMPTY:NECTAR;
 if(r<.72f)return k<.90f?BROOD:k<.94f?EMPTY:k<.975f?LARVA:BORN;
 if(r<.98f)return k<.62f?LARVA:k<.78f?EGG:k<.88f?EMPTY:BROOD;
 if(r<1.22f)return k<.76f?POLLEN:k<.86f?EMPTY:NECTAR;
 return y+.10f*(e-.5f)+.05f*std::sin(5*x+seed)<.27f?(k<(open>.55f?.22f:.91f)?HONEY:k<.97f?NECTAR:EMPTY):k<.72f?NECTAR:k<.82f?HONEY:k<.93f?EMPTY:POLLEN;
}
// World axes of one cell: p = rim centre, +Z = tilted cell axis pointing out, +Y up, +X along the row. Interior is z in [-DEPTH,0].
inline Basis cell(const Basis&b,int i,int j){float c=std::cos(TILT),s=std::sin(TILT);return compose(b,Basis{centre(i,j),{1,0,0},{0,c,-s},{0,s,c}});}
// Opening of a hatching cap in the cell's local xy. It starts where the jaws work, low on the cap. The lens and head travel through this centre.
inline V gapCentre(float open){float k=open*open*(3-2*open);return {.10f*(1-k),-.95f*(1-k),0};}
inline float gapRadius(float open){return 2.28f*std::sqrt(std::max(0.f,open));} // mean; ragged edge +-8 %. 0 = sealed
void sheet(Scene&,const Sheet&);             // no clock: same geometry each call, so a set can be cached
// A comb with cells on both faces, THICK mm from rim to rim, closed all round: front as in sheet(), the back face THICK behind it with its own contents
// (local i, j of the back run mirrored: its +X is the front's -X). empty back = same rule as the front, mirrored. backLod = detail of the far side.
void lobe(Scene&,const Sheet&front,const std::function<Fill(int,int)>&back={},int backLod=3);
void hatch(Scene&,const Basis&cell,float open,float t,int seed); // one macro cell seen from inside or outside: walls to full depth, cap with gap, loose crumbs. t = seconds
}}
