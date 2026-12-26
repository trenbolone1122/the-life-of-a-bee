// Shot 6 landing check. Every leg, body and wing vertex of the hero against the real macro petals and florets of daisy(), frame by frame.
// Includes field.cpp, so link it with every film module except field.cpp and main.cpp. Usage: landing [from to step] ; no arguments = the pass/fail run.
#include "../src/field.cpp"
#include "legs.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
using namespace bee;
static V loc(const Basis&b,V w){w-=b.p;return {dot(w,b.x),dot(w,b.y),dot(w,b.z)};}
struct Map{                                                             // highest surface over each 0.1 mm cell of the flower plane
 static constexpr int N=1000;static constexpr float C=.1f;std::vector<float> h=std::vector<float>(size_t(N)*N,-99);
 void tri(V a,V b,V c){float x0=std::min({a.x,b.x,c.x}),x1=std::max({a.x,b.x,c.x}),z0=std::min({a.z,b.z,c.z}),z1=std::max({a.z,b.z,c.z}),D=(b.x-a.x)*(c.z-a.z)-(c.x-a.x)*(b.z-a.z);if(std::fabs(D)<1e-9f)return;
  for(int j=std::max(0,int(std::ceil(z0/C+N/2)));j<=std::min(N-1,int(z1/C+N/2));j++)for(int i=std::max(0,int(std::ceil(x0/C+N/2)));i<=std::min(N-1,int(x1/C+N/2));i++){float x=(i-N/2)*C,z=(j-N/2)*C,u=((x-a.x)*(c.z-a.z)-(c.x-a.x)*(z-a.z))/D,v=((b.x-a.x)*(z-a.z)-(x-a.x)*(b.z-a.z))/D;
   if(u>-.01f&&v>-.01f&&u+v<1.01f){float&q=h[size_t(j)*N+i];q=std::max(q,a.y+(b.y-a.y)*u+(c.y-a.y)*v);}}}
 float at(float x,float z)const{int i=int(std::lround(x/C))+N/2,j=int(std::lround(z/C))+N/2;return i<0||j<0||i>=N||j>=N?-99:h[size_t(j)*N+i];}
};
static const char*PART[10]={"foreL","foreR","midL","midR","hindL","hindR","abdomen","body","head","wings"};
struct Reading{float ray[10],disk[10];V b;float toe[6],toeR[6];V tw[6];float weight;};
static Reading check(float f){
 Reading o;for(int k=0;k<10;k++)o.ray[k]=o.disk[k]=99;
 Time t{int(std::lround(f*60)),f<45-1e-4f?6:7,f,0,0,0};(void)t;Bloom B=heroBloom(f);if(f<TOUCHDOWN)B.weight=0;B.lod=0;B.plant=false;B.dew=0;Basis fr=bloomFrame(B);Scene S;daisy(S,B);
 Map ray,disk;for(auto&q:S.tris){bool r=std::fabs(q.mat.spec-.035f)<1e-5f&&q.mat.extra==.70f;(r?ray:disk).tri(loc(fr,q.a),loc(fr,q.b),loc(fr,q.c));}
 Actor a=hero6(f);a.lod=0;Scene L,H,W;hero6Legs(L,a,f);shell(H,a);wings(W,a);auto P=hero6Pose(a,f);
 auto hit=[&](V w,int k){V q=loc(fr,w);float r=ray.at(q.x,q.z),d=disk.at(q.x,q.z);if(r>-90)o.ray[k]=std::min(o.ray[k],q.y-r);if(d>-90)o.disk[k]=std::min(o.disk[k],q.y-d);};
 for(auto&q:L.tris){V m=loc(a.b,(q.a+q.b+q.c)/3);int best=0;float bd=1e9f;for(int i=0;i<6;i++){V p=P[i].socket;auto seg=[&](V e){V d=e-p;float s=std::min(1.f,std::max(0.f,dot(m-p,d)/std::max(1e-6f,dot(d,d)))),l=len(m-p-d*s);if(l<bd){bd=l;best=i;}p=e;};seg(P[i].coxa);seg(P[i].trochanter);seg(P[i].knee);seg(P[i].ankle);for(V e:P[i].tarsus)seg(e);}
  for(V v:{q.a,q.b,q.c})hit(v,best);}
 for(auto&q:H.tris){V m=loc(a.b,(q.a+q.b+q.c)/3);int k=m.z<-2.1f?6:m.z>1.9f?8:7;for(V v:{q.a,q.b,q.c})hit(v,k);}
 for(auto&q:W.tris)for(V v:{q.a,q.b,q.c})hit(v,9);
 o.b=loc(fr,a.b.p);o.weight=B.weight;for(int i=0;i<6;i++){V w=a.pt(P[i].toe),q=loc(fr,w);o.tw[i]=q;o.toeR[i]=std::hypot(q.x,q.z);float r=ray.at(q.x,q.z),d=disk.at(q.x,q.z);o.toe[i]=q.y-std::max(r,d);}
 return o;
}
// Where she sits in the 16:9 frame: 0 = left/top edge, 1 = right/bottom edge. Real leg, body and antenna vertices, no flower needed.
struct Framing{float x0=9,x1=-9,top=9,feet=-9,width=0;};
static Framing framing(float f){
 Framing o;Actor a=hero6(f);a.lod=0;Cam c=cam6(f);V n=norm(c.aim-c.eye),r=norm(cross(n,c.up)),u=cross(r,n);float t=std::tan(c.vfov*.00872665f);
 auto put=[&](V w,int k){V d=w-c.eye;float z=dot(d,n),x=.5f+.5f*dot(d,r)/(z*t*16/9.f),y=.5f-.5f*dot(d,u)/(z*t);o.x0=std::min(o.x0,x);o.x1=std::max(o.x1,x);o.top=std::min(o.top,y);if(k==0)o.feet=std::max(o.feet,y);};
 Scene L,H;hero6Legs(L,a,f);shell(H,a);optics(H,a);for(auto&q:L.tris)for(V w:{q.a,q.b,q.c})put(w,0);for(auto&q:H.tris)for(V w:{q.a,q.b,q.c})put(w,1);for(auto&q:H.strands){put(q.p0,1);put(q.p3,1);}
 o.width=len(c.eye-a.b.p);return o;}
int main(int c,char**v){
 if(c>1&&!std::strcmp(v[1],"frame")){float f0=c>2?atof(v[2]):39,f1=c>3?atof(v[3]):45,st=c>4?atof(v[4]):.1f;std::printf("film    left  right |  top   feet  | below feet | lens to thorax mm\n");
  for(int i=0;f0+i*st<=f1+1e-4f;i++){float f=f0+i*st;Framing o=framing(f);std::printf("%.3f  %.3f %.3f | %.3f %.3f | %5.1f %% | %.1f\n",f,o.x0,o.x1,o.top,o.feet,100*(1-o.feet),o.width);}return 0;}
 float f0=c>1?atof(v[1]):42.5f,f1=c>2?atof(v[2]):45.f,st=c>3?atof(v[3]):1/60.f;std::printf("film    body(flower mm)      | lowest gap above petals: ");for(auto*p:PART)std::printf("%s ",p);std::printf("| toe gap above surface (radius)\n");
 for(int i=0;f0+i*st<=f1+1e-4f;i++){Reading o=check(f0+i*st);std::printf("%.3f %6.1f %5.2f %6.1f |",f0+i*st,o.b.x,o.b.y,o.b.z);for(int k=0;k<10;k++)o.ray[k]>90?std::printf("   -  "):std::printf(" %5.2f",o.ray[k]);std::printf(" |");for(int k=0;k<6;k++)std::printf(" %5.2f(%.0f)",o.toe[k],o.toeR[k]);std::printf("\n");std::fflush(stdout);}
}
