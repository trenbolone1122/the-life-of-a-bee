// Cross-section QA. Compile with the production comb.cpp and no GPU.
// Intersect emitted triangles with rays in planes below the wax lip and
// measure how much farther a ray runs into each corner than its two flats.
#include "hive_comb.hpp"
#include <cstdio>
#include <cmath>
#include <array>
using namespace bee;
constexpr float pi=3.14159265358979f;
static float intersect(V o,V d,const Tri&t) {
 V u=t.b-t.a,v=t.c-t.a,p=cross(d,v);
 float det=dot(p,u);if(std::abs(det)<1e-10f)return 1e5f;
 float inv=1.f/det;V from=o-t.a;
 float a=dot(p,from)*inv;if(a<-.0001f||a>1.0001f)return 1e5f;
 V r=cross(from,u);float b=dot(r,d)*inv;
 if(b<-.0001f||a+b>1.0001f)return 1e5f;
 float dist=dot(v,r)*inv;return dist>0.f?dist:1e5f;
}
int main(){
 int failures=0;
 for(int lod=0;lod<3;lod++){
  Scene s;comb::Sheet h;h.i0=h.j0=-1;h.i1=h.j1=1;h.seed=7;
  h.lod=[=](int,int){return lod;};h.fill=[](int,int){return comb::EMPTY;};
  comb::sheet(s,h);
  for(float depth:{.55f,1.50f,4.f,8.f}){
   V o{0,-std::tan(comb::TILT)*depth,-depth};
   std::vector<const Tri*> tris;
   for(const auto&t:s.tris){
    if(std::min({t.a.z,t.b.z,t.c.z})>o.z || std::max({t.a.z,t.b.z,t.c.z})<o.z)continue;
    if(len((t.a+t.b+t.c)/3.f-o)<5.5f)tris.push_back(&t);
   }
   std::array<float,360> rr{};
   for(int i=0;i<360;i++){
    V d{std::cos(i*pi/180),std::sin(i*pi/180),0};float r=1e5f;
    for(auto t:tris)r=std::min(r,intersect(o,d,*t));rr[i]=r;
    if(!(r>1.9f&&r<3.4f))failures++;
   }
   float m=0,lo=10;int clear=0;
   for(int i=0;i<6;i++){
    int a=i*60;float corner=*std::max_element(rr.begin()+a+24,rr.begin()+a+37);
    float ratio=2*corner/(rr[a]+rr[(a+60)%360]);
    clear+=ratio>1.075f;lo=std::min(lo,ratio);m+=ratio;
   }
   std::printf("lod %d depth %4.2f mm   distinct %d/6  mean radius ratio %.4f  weakest %.4f\n",lod,depth,clear,m/6,lo);
   failures+=clear<6;
  }
 }
 return failures?1:0;
}
