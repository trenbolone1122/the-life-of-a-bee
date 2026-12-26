#pragma once
// Wild colony: free-hanging combs under a mossy oak branch, with a slender lower limb where the bees land.
// World millimetres, axes of field_world.hpp: +Y up, +Z towards the garden and the lens, soil at y=-340. Needs hive_comb.hpp only.
// Everything inline here is pure math: safe to call from any file without linking wildwood.cpp.
#include "hive_comb.hpp"
namespace bee {
void wildwood(Scene&,int shot,float film=0);    // the whole hero tree with its combs. Built once, one shared Frozen for all shots. No bees, light or meadow
// The same tree as plain triangles, balls and strands at (world - shift), lighter, for interior shots that draw their own combs near the lens.
// combs = which of the four to include, bit k = comb k (12 = only the two behind). Cache the result.
void wildwoodInto(Scene&,int shot,V shift,int combs=12);
namespace wild {
inline float sat(float x){return std::min(1.f,std::max(0.f,x));}
inline float smooth(float a,float b,float x){x=sat((x-a)/(b-a));return x*x*(3-2*x);}
struct Knot{V p;float r;};
constexpr Knot BRANCH[]={{{-1350,120,-640},120},{{-900,235,-450},98},{{-480,330,-240},84},{{-150,388,-97},76},{{120,408,-92},68},{{420,500,-60},58},{{760,690,30},47},{{1120,960,120},34},{{1500,1270,170},20}};
constexpr Knot LIMB[]={{{-1380,-20,-640},52},{{-950,-92,-400},40},{{-560,-66,-170},31},{{-290,-48,-12},25},{{-120,-25,31},20},{{0,-17,35},18},{{110,-25,46},14},{{172,-32,53},11},{{238,-20,45},8},{{300,10,30},5.6f},{{356,52,44},3.2f}}; // ends as a leafy twig
constexpr int BRANCH_N=sizeof(BRANCH)/sizeof(Knot),LIMB_N=sizeof(LIMB)/sizeof(Knot);
// Catmull-Rom through the knots, u in 0..n-1
template<int N> inline Knot along(const Knot(&k)[N],float u){
 u=std::min(std::max(u,0.f),N-1.0001f);int i=int(u);float f=u-i;const Knot&a=k[std::max(0,i-1)],&b=k[i],&c=k[i+1],&d=k[std::min(N-1,i+2)];
 auto h=[f](float p,float q,float r,float s){return q+.5f*f*(r-p+f*(2*p-5*q+4*r-s+f*(3*(q-r)+s-p)));};
 return {{h(a.p.x,b.p.x,c.p.x,d.p.x),h(a.p.y,b.p.y,c.p.y,d.p.y),h(a.p.z,b.p.z,c.p.z,d.p.z)},h(a.r,b.r,c.r,d.r)};}
template<int N> inline float atX(const Knot(&k)[N],float x){float lo=0,hi=N-1.001f;for(int i=0;i<24;i++){float m=.5f*(lo+hi);(along(k,m).p.x<x?lo:hi)=m;}return .5f*(lo+hi);}
// Underside of the main branch (mean surface, bark relief about +-3 mm) for x -600..600. 1e4 where (x,z) is not under it.
inline float under(float x,float z){float u=atX(BRANCH,x);Knot a=along(BRANCH,u),b=along(BRANCH,u+.02f);V d=norm(b.p-a.p);float dz=(z-a.p.z)*std::sqrt(std::max(.05f,1-d.z*d.z));if(std::fabs(dz)>=a.r*.995f)return 1e4f;return a.p.y-std::sqrt(a.r*a.r-dz*dz)/std::sqrt(std::max(.05f,1-d.y*d.y));}
// Landing limb: trodden flat on top around x=0, z=35, rounding off to its natural section further out.
constexpr float LIP_Z=35, LIP_X=60, LIP_HALF=13;             // feet have y=0 within .1 mm for |x|<=30, z 23..46; use foot() anywhere else
inline float treadAt(float x){return smooth(150,45,std::fabs(x));}
inline float lip(float x,float z){                            // height of the top. -1e4 beyond the limb. Bark crumbs and grain stay below it
 if(x<-600||x>170)return -1e4f;Knot a=along(LIMB,atX(LIMB,x));float w=treadAt(x),hw=a.r*(1+.36f*w),dz=std::fabs(z-a.p.z)/hw;if(dz>=1)return -1e4f;
 float n=2+3.5f*w,top=a.p.y+a.r*std::pow(1-std::pow(dz,n),1/n),flat=smooth(75,30,std::fabs(x));return top+(std::min(0.f,top-a.p.y-a.r)-top)*flat;}
inline V lipNormal(float x,float z){const float e=.6f;float a=lip(x-e,z),b=lip(x+e,z),c=lip(x,z-e),d=lip(x,z+e);if(std::min(std::min(a,b),std::min(c,d))<-9e3f)return {0,1,0};return norm(V{(a-b)/(2*e),1,(c-d)/(2*e)});}
inline Basis foot(float x,float z,float yaw){V n=lipNormal(x,z);return facing({x,lip(x,z),z},V{std::sin(yaw),0,std::cos(yaw)}-n*(n.x*std::sin(yaw)+n.z*std::cos(yaw)),n);} // standing frame, p on the wood. Thorax centre = pt({0,3.15f,0})
// The combs, front to back. o = middle of the top edge in the plane of the front rims; each hangs w wide and h long. 12 mm of bee space between 0 and 1, 9.9 mm between the others.
struct Comb{V o;float w,h;int seed;};
constexpr float YAW=-.085f;                                   // all faces turn slightly towards -X
constexpr Comb COMBS[]={{{4,352,-30},372,330,3},{{-28,337,-65.1f},436,292,8},{{22,336,-98.1f},384,258,5},{{6,352,-131.1f},280,196,12}};
constexpr int COMB_N=sizeof(COMBS)/sizeof(Comb);
inline Basis hang(int k){float c=std::cos(YAW),s=std::sin(YAW);return {COMBS[k].o,{c,0,-s},{0,1,0},{s,0,c}};}
inline float bow(float x,float y){return smooth(0,-120,y)*smooth(45,-25,x)*(3.6f*std::sin(x*.0155f+.6f)+2.2f*std::sin(x*.031f-y*.012f+2));} // the same for all combs, so the gaps stay open. Dead flat east of local x=45, where the interior shots play
inline float topLine(int k,float x){V p=hang(k).pt({x,0,-.5f*comb::THICK});float y=under(p.x,p.z);return (y>9e3f?COMBS[k].o.y+6:y)+6-COMBS[k].o.y;} // local y where that comb disappears into the bark
// Each comb is several tongues that were started side by side and have grown together: x = middle, w = width, h = length of each, local mm, lean = drift in x per mm down.
struct Tongue{float x,w,h,lean;};
constexpr Tongue TONGUES[COMB_N][4]={{{4,196,331,.01f},{-104,162,236,-.10f},{104,160,206,.07f},{66,120,262,-.02f}},{{-58,178,294,-.07f},{-146,140,172,-.16f},{104,166,220,.05f},{34,150,266,.03f}},{{-84,170,256,-.05f},{46,176,232,.04f},{132,120,150,.12f},{-142,104,140,-.10f}},{{-46,150,196,-.05f},{58,150,164,.10f},{0,150,150,0},{0,150,150,0}}};
// Open passages between the comb and the bark: x = middle, half width, height
struct Gap{float x,w,h;};
constexpr Gap GAPS[COMB_N][2]={{{-72,15,12},{134,19,17}},{{-128,21,15},{70,13,9}},{{-20,16,11},{118,17,13}},{{-60,14,10},{40,16,12}}};
// mm to the outline of comb k, + inside: leaning rounded lobes with a notch between them, soft shoulders under the branch and an uneven rim
inline float outline(int k,V p){
 const float s=float(COMBS[k].seed),y=std::max(0.f,topLine(k,p.x)-p.y);float best=-1e3f;
 for(int i=0;i<4;i++){const Tongue&t=TONGUES[k][i];const float x=p.x-t.x-t.lean*y,a=std::atan2(y-.25f*t.h,x),q=s+2.1f*i,c=.24f*t.h;
  const float m=1+.024f*std::sin(3*a+1.7f*q)+.014f*std::sin(7*a+.9f*q)+.005f*std::sin(15*a+2.3f*q),X=std::fabs(x)/(.5f*t.w*m),Y=y<c?.66f*(c-y)/c:(y-c)/(t.h*m-c);
  const float d=(1-std::pow(std::pow(X,2.1f)+std::pow(Y,2.05f),1/2.08f))*std::min(.5f*t.w,t.h),e=std::max(0.f,10-std::fabs(best-d))/10;best=std::max(best,d)+e*e*2.5f;}
 for(const Gap&g:GAPS[k]){const float X=(p.x-g.x)/g.w,Y=y/g.h;best=std::min(best,(std::sqrt(X*X+Y*Y)-1)*std::min(g.w,g.h));}
 return best;}
// Local z of the rims: the bend, less what the comb loses where it thins towards its outline (comb::recede). Already in face() and combFace(): do not subtract it again
inline float rimZ(int k,float x,float y){return bow(x,y)-comb::recede(outline(k,{x,y,0}));}
// Standing point on the rims of comb k at local (x,y). False outside the comb.
inline bool face(int k,float x,float y,V&p,V&n){const float in=outline(k,{x,y,0});if(in<3||y>topLine(k,x)-10)return false;Basis b=hang(k);const bool deep=in>comb::TAPER+4;const float e=deep?.5f:1.5f;auto z=[&](float a,float c){return deep?bow(a,c):rimZ(k,a,c);};p=b.pt({x,y,bow(x,y)-comb::recede(in)});n=norm(b.vec({(z(x-e,y)-z(x+e,y))/(2*e),(z(x,y-e)-z(x,y+e))/(2*e),1}));return true;}
// Standing frame there: y = out of the comb, z = the way she faces. heading 0 = up, +pi/2 = towards +X, pi = down. Thorax centre = b.pt({0,3.15f,0}).
inline bool face(int k,float x,float y,float heading,Basis&b){V p,n;if(!face(k,x,y,p,n))return false;b=facing(p,V{std::sin(heading),std::cos(heading),0}-n*(n.x*std::sin(heading)+n.y*std::cos(heading)),n);return true;}
// The same on the front comb by WORLD x and y.
inline bool combFace(float X,float Y,V&p,V&n){Basis b=hang(0);float x=(X-b.p.x)/b.x.x;for(int i=0;i<4;i++)x=(X-b.p.x-b.z.x*rimZ(0,x,Y-b.p.y))/b.x.x;return face(0,x,Y-b.p.y,p,n);}
}}
