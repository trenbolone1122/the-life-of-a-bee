#pragma once
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <string>
namespace snow {
// metres, y up, wolf faces +Z, anatomical left +X. Neutral paw floor y=0.
struct V {float x=0,y=0,z=0; V()=default; constexpr V(float a,float b,float c):x(a),y(b),z(c){}
V operator+(V b)const{return {x+b.x,y+b.y,z+b.z};}
V operator-(V b)const{return {x-b.x,y-b.y,z-b.z};}
V operator-()const{return {-x,-y,-z};}
V operator*(float b)const{return {x*b,y*b,z*b};}
V operator/(float b)const{return *this*(1.f/b);}
V& operator+=(V b){return *this=*this+b;} V& operator-=(V b){return *this=*this-b;}
V& operator*=(float b){return *this=*this*b;} };
inline V operator*(float a,V b){return b*a;}
inline float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline float len(V a){return std::sqrt(dot(a,a));}
inline V norm(V a){return a/std::max(1e-12f,len(a));}
inline V mix(V a,V b,float f){return a+(b-a)*f;}
enum Kind:int {DIFFUSE=0,FUR=1,SKIN=2,NOSE=3,EYE=4,GLASS=5,WATER=6,SNOW=7,METAL=8,LIGHT=9,WOOD=10,ICE=11,WAX=12,CHITIN=13,COMPOUND=14,WING=15,PETAL=16,LEAF=17,NECTAR=18,POLLEN=19,BARK=20};
struct Mat { V color={.5f,.5f,.5f}; float rough=.65f; int kind=DIFFUSE; float spec=.04f; float extra=0; };
struct Tri { V a,b,c,na,nb,nc; Mat mat; };
struct Ball {V p; float r; Mat mat;};
struct Strand {V p0,p1,p2,p3;float r0,r1; Mat mat;};
struct Cam {V eye={1.25f,1.12f,2.4f},aim={0,.88f,.55f},up={0,1,0}; float vfov=28,aperture=.002f,focus=0;};
struct Lighting {V sun={-.4f,.52f,-.75f},sunRGB={3.6f,2.8f,1.9f},horizon={.68f,.76f,.96f},zenith={.27f,.42f,.68f}; float sunRadius=.04f,exposure=1;
 float fog=0;                       // metres to 63% haze, sky included. 0 = the old default (250 m, clear sky)
 float drift=0,driftY=0,driftH=1.5f; // blowing snow near the ground: extra haze density at height driftY, as a multiple of the air's, fading over driftH metres
 V fogColor={-1,-1,-1};             // radiance of the haze; negative = taken from the horizon and sky
 float rays=0;                      // sun shafts in the haze, shadowed by the real scene. 0 off, 1 restrained; adds at most .035 radiance. Needs fog > 0
 V blown={0,0,0};};                 // how far the wind has carried the air so far, metres: moves the mist banks
// Indexed mesh with image maps, for dense textured models. TexSource never changes and is uploaded once: keep one shared_ptr for all frames.
// Images are binary P6 PPM files, "" = none, glTF conventions: v = 0 is the top row, colour sRGB, normal +Y up, roughness in G. Metalness is ignored.
struct TexSource {std::vector<uint32_t> index; std::vector<float> uv; std::vector<uint8_t> part; std::string color,normal,rough;}; // 3 per face, 2 per vertex, 1 per face (empty = 0)
// p, n: one per vertex, posed. offset moves the whole mesh. A face uses mats[part], opaque kinds only; texels multiply its color and rough.
struct TexMesh {std::shared_ptr<const TexSource> src; std::vector<V> p,n; V offset; std::vector<Mat> mats={Mat{{1,1,1},1}}; float normalScale=1,wet=0;};
// Opaque triangles that never change while a set stands: built once, shared by every frame, kept on the GPU by the renderer.
struct Frozen {std::vector<Tri> tris;};
inline bool opaqueKind(int k){return k!=GLASS&&k!=WATER&&k!=ICE&&k!=LIGHT&&k!=WING&&k!=NECTAR;}
struct Scene {std::vector<Tri> tris;std::vector<Ball> balls;std::vector<Strand> strands; Cam cam; Lighting light;
void tri(V a,V b,V c,Mat m){V n=norm(cross(b-a,c-a));tris.push_back({a,b,c,n,n,n,m});}
void ball(V p,float r,Mat m){balls.push_back({p,r,m});}
std::vector<TexMesh> meshes; // at most 8
std::vector<std::shared_ptr<const Frozen>> fixed;}; // drawn as if they were in tris; at most 2
inline size_t fixedTris(const Scene&s){size_t n=0;for(auto&f:s.fixed)n+=f->tris.size();return n;}
// Moves the opaque triangles of a finished set out of its scene. Everything else keeps its place and order.
// Off unless SNOW_STATIC_CACHE=1; then nothing in the frame differs from before.
inline void freeze(Scene&s){const char*e=std::getenv("SNOW_STATIC_CACHE");if(!e||std::atoi(e)<=0)return;
 size_t n=0;for(auto&t:s.tris)n+=opaqueKind(t.mat.kind);if(!n)return;
 auto f=std::make_shared<Frozen>();f->tris.reserve(n);std::vector<Tri> rest;rest.reserve(s.tris.size()-n);
 for(auto&t:s.tris)(opaqueKind(t.mat.kind)?f->tris:rest).push_back(t);
 s.tris.swap(rest);s.fixed.push_back(std::move(f));}
// Per-surface groom source, original rest and deformed positions and normals.
enum Zone:int {BODY, RUFF, FACE, MUZZLE, EAR, LIMB, TAIL, PAW};
struct FurVertex {V rest,nrest,p,n;float density=1;V albedo={-1,-1,-1};};
struct FurFace {FurVertex a,b,c;int zone=BODY;};
struct Pose {float head=0,neck=0,shoulder=0,flank=0,ears=0,neckPitch=0,headPitch=0,spray=0;};
// Angles in radians, right-handed rotation around +Z. Positive pitch lifts muzzle.
struct Frame {float t=0,wet=0,quality=1,waterY=-.012f; int index=0;std::string shot="portrait";Pose pose,prev;float dt=1.f/24;
  // Pups are groomed in separate local frames. Sample the common outdoor wind before placing them.
  V airOrigin{}; float airTime=0,airYaw=0,airScale=1;
};
inline float airClock(const Frame& f) {
  return f.t+(f.shot=="walk"?.9f:f.shot=="catch"?7.9f:f.shot=="family"?10.9f:
              f.shot=="shake"?15.9f:f.shot=="exit"?-3.1f:-14.1f);
}
struct Wolf {std::vector<FurFace> skin; V skull={0,.92f,.61f},nose={0,.895f,.816f},withers={0,.76f,.32f};};
void buildWolf(Scene&,Wolf&,const Frame&);
void groomWolf(Scene&,const Wolf&,const Frame&);
void waterFX(Scene&,const Wolf&,const Frame&);
void fish(Scene&,const Wolf&,const Frame&);
void winter(Scene&,const Frame&);
void christmas(Scene&,const Frame&);
void direct(Scene&,Frame&);
void render(const Scene&,const Frame&,int w,int h,int spp,const std::string& output);
}
