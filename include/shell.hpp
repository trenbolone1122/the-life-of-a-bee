#pragma once
// Exact cuticle of the worker, for parts that must sit on it. Rest pose, mm, unscaled.
// Head functions use head-local coordinates (origin and axes of bee::head). Thorax functions use Actor-local coordinates.
#include "bee.hpp"
namespace bee {
namespace form {
inline float sat(float v){return std::min(1.f,std::max(0.f,v));}
inline float smooth(float a,float b,float v){v=sat((v-a)/(b-a));return v*v*(3-2*v);}
inline float bell(float v,float w){v/=w;return std::exp(-v*v);}
inline float smin(float a,float b,float k){float h=std::max(k-std::fabs(a-b),0.f)/k;return std::min(a,b)-h*h*k*.25f;}
inline float smax(float a,float b,float k){return -smin(-a,-b,k);}
inline float ell(V p,V c,V r){p=p-c;V a{p.x/r.x,p.y/r.y,p.z/r.z},b{a.x/r.x,a.y/r.y,a.z/r.z};float k=len(a);return k<1e-4f?-std::min(r.x,std::min(r.y,r.z)):k*(k-1)/std::max(1e-6f,len(b));}
// boxier ellipsoid, exponent e > 2
inline float box(V p,V c,V r,float e){p=p-c;V a{std::fabs(p.x)/r.x,std::fabs(p.y)/r.y,std::fabs(p.z)/r.z};float k=std::pow(std::pow(a.x,e)+std::pow(a.y,e)+std::pow(a.z,e),1/e);
 if(k<1e-4f)return -std::min(r.x,std::min(r.y,r.z));
 V g{std::pow(a.x/k,e-1)/r.x,std::pow(a.y/k,e-1)/r.y,std::pow(a.z/k,e-1)/r.z};return (k-1)/std::max(1e-6f,len(g));}
// Compound eye, left side: base centre, axis (out), long axis (up), front axis. Semi-axes eyeOut, eyeLong, eyeFront. Mirror x for the right.
constexpr float eyeOut=.47f,eyeLong=1.20f,eyeFront=.60f;
inline Basis eyeBase(){Basis b;b.p={1.43f,.15f,.12f};b.x={.79864f,0,.60182f};V f{-.60182f,0,.79864f};float c=std::cos(.1396f),s=std::sin(.1396f);
 V up=norm(V{s,c,0});up=norm(up-b.x*dot(up,b.x));b.y=up;b.z=norm(cross(b.x,up));if(dot(b.z,f)<0)b.z=-b.z;return b;}
inline V eyeCoord(V p){static const Basis b=eyeBase();p.x=std::fabs(p.x);V d=p-b.p;return {dot(d,b.x),dot(d,b.y),dot(d,b.z)};}
// 1 on the edge of the eye, below 1 under it
inline float eyeRing(V p){V q=eyeCoord(p);float a=q.y/eyeLong,b=q.z/eyeFront;return std::sqrt(a*a+b*b);}
constexpr V socketAntenna{.25f,.03f,.80f},ocellusMid{0,1.12f,.52f},ocellusSide{.32f,1.395f,.255f};
// Signed distance to the upper edge of the clypeus, seen from the front. Negative inside.
inline float clypeus(float x,float y){float w=.74f-.30f*smooth(-1.05f,-.30f,y),a=std::fabs(x)/w,b=std::fabs(y+.86f)/.64f,k=std::pow(std::pow(a,3.f)+std::pow(b,3.f),1/3.f);return (k-1)*.60f;}
inline float headForm(V p){ // before fine relief
 V q=p;q.x=std::sqrt(q.x*q.x+1e-6f);
 float d=box(q,{0,.20f,0},{1.60f,1.16f,.70f},2.5f);
 d=smin(d,ell(q,{0,-.55f,.12f},{1.10f,.72f,.58f}),.22f);
 d=smin(d,ell(q,{0,.94f,.02f},{1.00f,.585f,.53f}),.22f);
 d=smin(d,ell(q,{0,-.72f,.42f},{.66f,.56f,.42f}),.14f);        // clypeus
 d=smin(d,ell(q,{0,-.10f,.50f},{.30f,.40f,.31f}),.14f);        // between the antennae
 d=smin(d,ell(q,{.25f,.05f,.50f},{.21f,.23f,.285f}),.08f);     // antennal swellings
 d=smin(d,ell(q,{1.16f,.12f,-.27f},{.61f,1.12f,.42f}),.18f);   // cheek behind the eye
 V e=eyeCoord(q);d=smin(d,ell(q,{.72f,.86f,.02f},{.78f,.50f,.48f}),.26f);d=smin(d,ell(q,{.78f,-.58f,.10f},{.64f,.52f,.48f}),.26f); // crown and cheek run into the eye
 d=smin(d,ell(e,{-.26f,0,0},{.31f,eyeLong+.02f,eyeFront+.05f}),.28f);
 d=smax(d,-.64f-q.z,.20f);d=smax(d,-ell(q,{0,.08f,-1.02f},{.78f,.66f,.50f}),.14f); // hollow back of the head
 d=smax(d,-1.24f-q.y+.22f*smooth(.0f,-.5f,q.z),.12f);
 float ring=std::sqrt(e.y*e.y/(eyeLong*eyeLong)+e.z*e.z/(eyeFront*eyeFront));
 if(e.x>-.5f)d=smax(d,e.x+.030f-.35f*std::max(0.f,ring-.99f),.05f);
 return d;
}
inline float headSdf(V p){
 float d=headForm(p),ax=std::fabs(p.x);
 if(d>.3f||d<-.3f)return d;
 if(p.z>.1f){
  float c=clypeus(p.x,p.y);if(p.y>-1.12f)d+=.015f*bell(c,.024f)-.005f*bell(c+.085f,.06f);
  d+=.010f*bell(p.x,.020f)*smooth(.16f,.34f,p.y)*smooth(1.0f,.8f,p.y);                                       // frontal line
  V s{ax-socketAntenna.x,p.y-socketAntenna.y,0};float r=std::sqrt(s.x*s.x+s.y*s.y);d+=.09f*smooth(.115f,.07f,r)-.008f*bell(r-.145f,.028f)+.005f*bell(r-.205f,.04f);
  float l=std::fabs(ax-(.25f+.16f*sat((-.12f-p.y)/.3f)));d+=.012f*bell(l,.016f)*smooth(-.10f,-.17f,p.y)*smooth(-.50f,-.38f,p.y); // suture below the socket
  d+=.022f*bell(ax-(.62f+.10f*p.y),.20f)*bell(p.y-.42f,.42f);                                                // scape basin
 }
 float o=len(p-ocellusMid),u=len(V{ax,p.y,p.z}-ocellusSide);
 d+=-.016f*bell(o-.185f,.030f)+.045f*smooth(.155f,.11f,o)-.016f*bell(u-.175f,.030f)+.045f*smooth(.145f,.10f,u);
 return d;
}
template<class F>V slope(const F&f,V p,float e=.004f){return norm(V{f(p+V{e,0,0})-f(p-V{e,0,0}),f(p+V{0,e,0})-f(p-V{0,e,0}),f(p+V{0,0,e})-f(p-V{0,0,e})});}
// March from o along unit d to the first surface point. False if there is none within far.
template<class F>bool hit(const F&f,V o,V d,float far,V&p,V&n){float t=0;for(int i=0;i<160&&t<far;i++){float v=f(o+d*t);if(v<.0004f){p=o+d*t;n=slope(f,p);return true;}t+=std::max(.0006f,v*.6f);}return false;}
struct Seat{bool ok=false;V p,n;};
inline Seat face(float x,float y){Seat s;s.ok=hit(headForm,{x,y,1.4f},{0,0,-1},2.f,s.p,s.n);return s;}         // smooth face front, head-local, without pits and rims
inline Seat headAlong(V dir,V from={0,.1f,0}){Seat s;dir=norm(dir);s.ok=hit(headForm,from+dir*2.6f,-dir,2.6f,s.p,s.n);return s;} // head seen from outside, along a direction
// ---- thorax
struct Socket{V p;float r;};
constexpr Socket coxa[3]={{{.55f,-1.42f,1.38f},.34f},{{.78f,-1.62f,.10f},.38f},{{.86f,-1.52f,-1.12f},.46f}};
constexpr V wingFore{1.47f,.92f,.42f},wingHind{1.40f,.70f,-.42f},tegula{1.55f,1.04f,.56f};
constexpr V neckRear{0,.06f,1.78f},neckPivot{0,.08f,2.12f},waist{0,-.12f,-2.15f};
inline float thoraxForm(V p){
 V q=p;q.x=std::sqrt(q.x*q.x+1e-6f);
 float d=ell(q,{0,.10f,.10f},{1.66f,1.50f,1.56f});
 d=smin(d,box(q,{0,.62f,.34f},{1.40f,1.09f,1.30f},2.25f),.22f);  // scutum
 d=smin(d,ell(q,{0,-.02f,-1.12f},{1.30f,1.20f,.86f}),.24f);      // propodeum
 d=smin(d,box(q,{0,-.72f,.16f},{1.22f,.92f,1.50f},2.4f),.24f);   // breast
 d=smin(d,ell(q,{1.13f,-.12f,.70f},{.62f,.92f,.72f}),.20f);      // side plate
 d=smin(d,ell(q,{1.06f,-.10f,-.72f},{.52f,.92f,.44f}),.14f);
 d=smin(d,ell(q,{0,.06f,1.38f},{1.02f,1.00f,.50f}),.12f);        // collar
 d=smin(d,ell(q,{1.18f,.60f,.95f},{.27f,.24f,.28f}),.18f);       // lobe before the wing
 d=smin(d,ell(q,{.52f,-1.04f,1.27f},{.40f,.40f,.40f}),.16f);
 d=smin(d,ell(q,{.72f,-1.20f,.10f},{.44f,.43f,.46f}),.16f);
 d=smin(d,ell(q,{.78f,-1.06f,-1.02f},{.50f,.48f,.50f}),.16f);
 d=smin(d,ell(q,{0,.90f,-1.16f},{.92f,.48f,.46f}),.055f);        // scutellum
 return d;
}
inline float thoraxSdf(V p){
 float d=thoraxForm(p),ax=std::fabs(p.x);if(d>.35f||d<-.35f)return d;
 float top=smooth(.55f,.85f,p.y),side=smooth(.85f,1.1f,ax);
 d+=.050f*bell(p.z+.76f+.13f*(1-ax*ax),.035f)*top;                                                  // before the scutellum
 d+=.012f*bell(p.x,.018f)*top*smooth(.1f,.4f,p.z)+.011f*bell(ax-.56f-.05f*p.z,.017f)*top*smooth(-.65f,-.45f,p.z)*smooth(.45f,.2f,p.z);
 d+=.045f*bell(p.z+.24f-.16f*p.y,.045f)*side*smooth(.62f,.4f,p.y)+.030f*bell(p.z+1.02f+.12f*p.y,.04f)*side*smooth(.7f,.45f,p.y);
 d+=.030f*bell(p.y-.36f-.12f*p.z,.035f)*side*smooth(-.2f,.0f,p.z)*smooth(1.2f,.95f,p.z);
 d+=.040f*bell(p.z-1.16f-.10f*p.y,.035f)*smooth(-.5f,0.f,p.y);                                      // behind the collar
 d+=.020f*bell(p.x,.03f)*smooth(-1.1f,-1.3f,p.y);
 V m{ax,p.y,p.z};d+=.09f*smooth(.20f,.06f,len(m-wingFore))+.07f*smooth(.17f,.05f,len(m-wingHind));
 for(auto&c:coxa){float r=len(m-c.p);d+=.05f*smooth(c.r,c.r*.55f,r)-.018f*bell(r-c.r*1.08f,.05f);}
 V w=m-V{1.27f,.18f,-1.18f};float r=len(w);d+=.05f*smooth(.10f,.04f,r)-.014f*bell(r-.13f,.03f);      // breathing hole
 return d;
}
inline Seat thoraxAlong(V dir,V from={0,0,0}){Seat s;dir=norm(dir);s.ok=hit(thoraxForm,from+dir*3,-dir,3,s.p,s.n);return s;}
// ---- abdomen, straight pose. t 0 at the waist .. 10 at the tip; phi 0 at the top, +-pi underneath, + is left.
struct Ring{float z,top,low,half;};
inline Ring ring(float t){
 static const Ring k[11]={{-2.14f,.17f,-.41f,.30f},{-2.26f,.72f,-.90f,.94f},{-2.60f,1.07f,-1.36f,1.52f},{-3.25f,1.27f,-1.72f,1.88f},{-4.30f,1.37f,-1.93f,2.04f},{-5.40f,1.22f,-1.97f,1.97f},{-6.42f,.99f,-1.91f,1.78f},{-7.42f,.60f,-1.74f,1.44f},{-8.22f,.14f,-1.51f,1.02f},{-8.78f,-.34f,-1.26f,.58f},{-9.10f,-.80f,-.96f,.085f}};
 t=std::min(10.f,std::max(0.f,t));int i=std::min(9,int(t));float f=t-i;auto at=[&](int j)->const Ring&{return k[std::min(10,std::max(0,j))];};
 auto c=[&](float Ring::*m){float a=at(i-1).*m,b=at(i).*m,d=at(i+1).*m,e=at(i+2).*m;return b+.5f*f*(d-a+f*(2*a-5*b+4*d-e+f*(3*(b-d)+e-a)));};
 return {c(&Ring::z),c(&Ring::top),c(&Ring::low),c(&Ring::half)};
}
inline V gasterAt(float t,float phi,float out=0){Ring r=ring(t);float mid=r.low+(r.top-r.low)*.50f,c=std::cos(phi),s=std::sin(phi);float h=c>0?r.top-mid:mid-r.low;
 return {(r.half+out)*s,mid+(h+out)*c,r.z};}
}
// World frames of abdominal segments 2..7 (index 0..5) in this pose; each maps straight-pose Actor-local points: world = b.pt(p*scale).
std::array<Basis,6> gaster(const Actor&);
}
