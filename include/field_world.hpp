#pragma once
// Shared outdoor map and flight corridor. Header only, depends on bee.hpp alone. Owner: bee_field_director.
// WORLD (mm, Y up): origin = top of the slender landing limb, in front of the hanging comb (wildwood.hpp).
//   +Z leaves home towards the garden (south), +X is east (sunrise), -X is west (golden hour).
//   Everything here is one continuous place for shots 3,4,5,6,9. Nothing is re-centred per shot.
#include "bee.hpp"
namespace bee { namespace yard {
constexpr float GROUND=-340;                    // soil level under the meadow
constexpr float WATER_Y=-335;                   // still water surface
constexpr float WATER_Z0=2950, WATER_Z1=3900;   // pond extent along the route
constexpr float WATER_X0=-520, WATER_X1=640;
constexpr V FLOWER{270,-40,4900};               // golden daisy: disk centre at rest, 300 mm above soil (blossom.hpp: c=0, ground=-300)
// SCENE FRAMES. Shots 3,4,9 are drawn with the hive at the origin; shots 5,6 with the flower at the origin (as shots 7,8).
// skyGarden(s,t,center,horizon) gets center=FLOWER-shift(shot), horizon=GROUND-shift(shot).y, constant for the whole shot.
constexpr V shift(int shot){return shot>=5&&shot<=8?FLOWER:V{0,0,0};}   // scene = world - shift
constexpr V BRANCH{88,-128,2790};               // underside of the low branch where the route crosses it (runs roughly along X)
constexpr V LAUNCH{0,3.15f,34};                 // thorax centre standing on the landing limb, shot 3
// RETIRED box hive. Only src/hive.cpp still reads these; nothing outdoors does
constexpr float HIVE_X=215, HIVE_TOP=520, HIVE_BACK=-510;   // body: |x|<HIVE_X, z in [HIVE_BACK,0]
constexpr float LEDGE_Z=78, LEDGE_X=215, LEDGE_T=19;        // ledge: top y=0, z in [0,LEDGE_Z]
// hiveFront is gone: home is wildwood.hpp. These sizes stay only until hive.cpp no longer reads them. //                                     // field.cpp: the whole exterior with ledge and a dark tunnel (|x|<SLOT_X, y 0..SLOT_H, z 0..-150, closed at the back). No bees, light or plants
constexpr float SLOT_X=72, SLOT_H=15;                       // entrance opening: |x|<SLOT_X, y in [0,SLOT_H]
// Slalom stems: the route bends round these. Put a thick waving stem or stalk at each (x,z), rooted at GROUND, top about y.
struct Gate{float x,z,top;};
constexpr Gate GATES[]={{-30,1660,60},{4,2030,40},{20,2585,10},{-428,2130,40},{-236,1840,55},{-392,1540,60},{-205,1385,30}};
constexpr float KEEP=46;                        // solid things stay this far from the lens path; soft tips may brush to 20
constexpr float DT=.5f;                         // seconds between spline knots
// shots 4 and 5 are one unbroken flight: seconds 0..15 = film 24..39
constexpr V OUT[]={
 {34,38,84},{18,45,118},{-32,56,160},{-84,71,222},{-98,87,300},{-42,102,384},{52,115,470},{118,122,566},{108,120,680},{22,108,800},
 {-86,92,918},{-150,74,1050},{-134,46,1196},{-62,2,1366},{30,-56,1544},{52,-102,1724},{-30,-126,1904},{-82,-132,2090},{-14,-140,2278},{78,-160,2470},{94,-196,2668},{48,-236,2882},{14,-276,3104},{0,-301,3328},{22,-306,3556},{72,-300,3774},{128,-264,3968},{168,-192,4136},{188,-108,4286},{200,-38,4424},
 {216,6,4544},{236,18,4640},{249,15,4706},{256,10,4750}};
// shot 9: seconds 0..8 = film 56..64
constexpr V HOME[]={
 {-420,-70,2484},{-402,-62,2330},{-366,-58,2172},{-322,-62,2012},{-300,-70,1848},{-310,-66,1684},{-324,-48,1520},{-298,-18,1352},{-234,18,1184},
 {-160,46,1016},{-96,62,850},{-50,66,688},{-22,60,532},{-8,46,384},{-2,28,236},{0,9,122},{0,3.69f,61},{0,3.69f,47},{0,3.69f,44},{0,3.69f,43}};
template<int N> inline V spline(const V(&c)[N],float s){     // C2, so speed and banking never kink
 float x=std::min(std::max(s/DT,0.f),N-3.001f);int i=int(x);float f=x-i,g=1-f,f2=f*f,f3=f2*f;
 return (c[i]*(g*g*g)+c[i+1]*(3*f3-6*f2+4)+c[i+2]*(-3*f3+3*f2+3*f+1)+c[i+3]*f3)/6;
}
// Lens position in WORLD. shot 4: sec 0..5, shot 5: 0..10, shot 9: 0..8. Pure function of local seconds, safe for sub-frame times.
inline V eye(int shot,float sec){return shot==9?spline(HOME,sec):spline(OUT,shot==5?sec+5:sec);}
// Distance (mm) from a point to the nearest place the lens ever passes. Cheap: bucketed by z.
inline float clearance(V p){                   // WORLD coordinates
 struct Table{std::vector<std::vector<V>> b;Table():b(110){auto add=[&](V q){for(int d=-2;d<=2;d++){int k=int(q.z/50)+d;if(k>=0&&k<110)b[k].push_back(q);}};
  for(int i=0;i<=1500;i++)add(spline(OUT,i*.01f));
  for(int i=0;i<=800;i++)add(spline(HOME,i*.01f));}};
 static const Table t;int k=int(p.z/50);if(p.z<0||k>=110)return 100;float m=1e4f;for(V q:t.b[k])m=std::min(m,dot(q-p,q-p));return std::min(100.f,std::sqrt(m));   // 100 = far enough
}
inline float clearance(V a,V b){float m=100;int n=1+int(len(b-a)/12);for(int i=0;i<=n;i++)m=std::min(m,clearance(mix(a,b,float(i)/n)));return m;}
// Common wind: horizontal displacement direction and strength (-1..1) of a plant tip at p. Multiply by your own bend in mm.
inline V wind(V p,float film){
 float a=film*1.9f-p.z*.0031f-p.x*.0017f,g=.62f+.38f*std::sin(film*.47f-p.z*.0011f);
 return V{.86f,0,.34f}*(g*(.42f+.40f*std::sin(a)+.18f*std::sin(a*2.3f+p.x*.011f)))+V{-.3f,0,.8f}*(.16f*std::sin(a*1.61f+p.z*.013f));
}
// Direction TO the sun. 3,4,5: one dawn, from the east and a little in front, so it skims the face of the comb. 6,7,8: blossom's morning backlight.
// 9: evening, the same from the west, clear of the trunk and the main branch.
inline V sun(int shot){return shot==9?norm(V{-.93f,.28f,.17f}):shot>=6?norm(V{-.55f,.55f,-.62f}):norm(V{.90f,.34f,.34f});}
}
Cam povLens(int shot,float sec);                        // field.cpp: the lens of shots 4, 5 and 9, scene coordinates, sec = seconds into the shot. Safe between frames; focus is left at 0
}
