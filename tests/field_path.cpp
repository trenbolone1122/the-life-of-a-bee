// Numeric checks for the outdoor flight. Includes field.cpp itself, so link it with every film module except field.cpp and main.cpp.
#include "../src/field.cpp"
#include <cstdio>
using namespace bee;
static int bad=0;static void want(bool ok,const char*m){std::printf("%s  %s\n",ok?"ok  ":"FAIL",m);bad+=!ok;}
static float ang(V a,V b){return std::atan2(len(cross(a,b)),dot(a,b))*57.29578f;}
struct Rates{float turn=0,roll=0,jump=0,speed=0,accel=0;};
static Rates scan(int shot,float len_){Rates r;Cam l;V v0;for(int i=0;i<=int(len_*60);i++){Scene s;pov(s,shot,i/60.f);Cam c=s.cam;V f=norm(c.aim-c.eye);if(i){V g=norm(l.aim-l.eye),v=(c.eye-l.eye)*60;float a=ang(f,g)*60;V side=norm(cross(f,V{0,1,0})),side0=norm(cross(g,V{0,1,0}));float ro=(std::asin(dot(c.up,side))-std::asin(dot(l.up,side0)))*57.3f*60;r.turn=std::max(r.turn,a);r.roll=std::max(r.roll,std::fabs(ro));r.speed=std::max(r.speed,len(v));if(i>1)r.accel=std::max(r.accel,len(v-v0)*60);v0=v;}l=c;}return r;}
int main(){
 for(int sh:{4,5,9}){Rates r=scan(sh,sh==4?5:sh==5?10:8);std::printf("shot %d  view turn max %.0f deg/s, roll max %.0f deg/s, speed max %.0f mm/s, accel max %.0f mm/s2\n",sh,r.turn,r.roll,r.speed,r.accel);want(r.turn<150&&r.roll<60,"calm enough");}
 Scene a,b;pov(a,4,5);pov(b,5,0);V e=b.cam.eye+yard::shift(5);want(len(a.cam.eye-e)<.02f&&ang(a.cam.aim-a.cam.eye,b.cam.aim-b.cam.eye)<.05f&&ang(a.cam.up,b.cam.up)<.05f,"shot 4 runs into shot 5 without a jump");
 {Scene s;Actor q=pov(s,9,8);std::printf("end lens %.2f %.2f %.2f, thorax y %.3f, forward %.4f %.4f %.4f\n",s.cam.eye.x,s.cam.eye.y,s.cam.eye.z,q.b.p.y,q.b.z.x,q.b.z.y,q.b.z.z);want(std::fabs(q.b.p.y-3.15f)<.05f&&q.b.z.z<-.9995f,"shot 9 ends standing level on the limb");}
 {float top=-9,low=9;for(int i=-12;i<=12;i++)for(int j=0;j<=20;j++){float y=wild::lip(i,24+j);top=std::max(top,y);low=std::min(low,y);}std::printf("landing limb under her: %.3f to %.3f\n",low,top);want(top<=.10f&&low>-.12f,"feet touch the limb, nothing pokes through");}
 for(int sh:{3,4,5,9}){float comb=1e3f,limb=1e3f,branch=1e3f;for(int i=0;i<=(sh==3?6:sh==4?5:sh==5?1:8)*60;i++){V e=sh==3?cam3(18+i/60.f).eye:path(sh,sh==5?5+i/60.f:i/60.f);
   for(int k=0;k<wild::COMB_N;k++){Basis b=wild::hang(k);V d=e-b.p,q{dot(d,b.x),dot(d,b.y),dot(d,b.z)};float in=wild::outline(k,q),z=q.z-wild::bow(q.x,q.y);comb=std::min(comb,std::hypot(std::max(0.f,-in),std::max(0.f,z)));}
   for(float u=0;u<wild::LIMB_N-1.01f;u+=.02f){auto k=wild::along(wild::LIMB,u);limb=std::min(limb,len(e-k.p)-k.r);}for(float u=0;u<wild::BRANCH_N-1.01f;u+=.02f){auto k=wild::along(wild::BRANCH,u);branch=std::min(branch,len(e-k.p)-k.r);}}
  std::printf("shot %d lens nearest: comb %.1f, limb %.1f, branch %.1f mm\n",sh,comb,limb,branch);want(comb>20&&limb>1.5f&&branch>60,"lens clear of the wild colony");}
 for(int d=0;d<2;d++){auto&w=workers(d);float near=1e3f;int walk=0,lost=0;for(size_t i=0;i<w.size();i++){walk+=w[i].pace>0;for(float t=0;t<=STAY[d];t+=.5f){auto at=[&](const Worker&q,float back){float m=q.pace*t+back;return wild::hang(q.comb).pt({q.x+std::sin(q.heading)*m,q.y+std::cos(q.heading)*m,0});};Basis b;lost+=!wild::face(w[i].comb,w[i].x+std::sin(w[i].heading)*w[i].pace*t,w[i].y+std::cos(w[i].heading)*w[i].pace*t,w[i].heading,b);
   for(size_t j=0;j<i;j++)for(float a:{3.5f,-2.2f,-8.f})for(float c:{3.5f,-2.2f,-8.f})near=std::min(near,len(at(w[i],a)-at(w[j],c)));}}
  std::printf("colony %d: %zu workers, %d crawling, nearest body points %.1f mm\n",d,w.size(),walk,near);want(near>6.5f&&!lost&&w.size()>70,"workers stay on the comb and out of each other");}
 float m=99,mv=0;V l;for(int i=0;i<=360;i++){Cam c=cam3(18+i/60.f);m=std::min(m,c.eye.y);if(i)mv=std::max(mv,len(c.eye-l)*60);l=c.eye;}std::printf("shot 3 lens height min %.2f, speed max %.0f mm/s\n",m,mv);want(m>1.5f,"shot 3 lens stays above the limb");
 {Actor p=hero6(TOUCHDOWN-.001f),q=heroPerch(TOUCHDOWN);std::printf("touchdown gap %.3f mm, %.2f deg, beats %.3f vs %.3f\n",len(p.b.p-q.b.p),ang(p.b.z,q.b.z),p.beats,q.beats);want(len(p.b.p-q.b.p)<.02f&&ang(p.b.z,q.b.z)<.2f&&std::fabs(p.beats-q.beats)<.02,"landing meets heroPerch");}
 {Actor u=hero3(cue::LIFT3-.06f);want(len(u.b.p-yard::LAUNCH)<1e-4f&&u.flight==0,"shot 3 feet stay planted until lift-off");}
 float g=99;for(int i=0;i<=324;i++){Cam c=cam6(39+i/60.f);g=std::min(g,len(c.eye-hero6P(39+i/60.f)));}std::printf("shot 6 lens to bee min %.1f mm\n",g);
#if __has_include("meadow.hpp")
 for(int sh:{3,4,5,6,9}){std::vector<meadow::Clear> v;fieldClear(sh,v);std::printf("fieldClear %d: %zu samples\n",sh,v.size());}
#endif
 std::printf(bad?"%d FAILED\n":"all passed\n",bad);return bad;}
