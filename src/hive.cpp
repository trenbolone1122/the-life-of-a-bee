// Hive interiors: shots 0, 1, 2, 10, 11, 12. Blocking, performance, lens and light. Millimetres.
// The comb comes from comb.hpp, the bees from bee::insect. Every pose is a pure function of Time, so frames render in any order.
// The colony hangs in the open under a branch (wildwood.hpp). Scene frame of shots 0,1,2,10,12: the axes of the combs, origin on a chosen cell of the hero comb.
// Sheet A is the plane z=0, bees stand on it towards +Z; sheet B faces it across GAP. +Y is up, +X runs east along the comb to its free edge.
#include "bee.hpp"
#include "comb.hpp"
#include "optics.hpp"
#include "legs.hpp"
#include "field_world.hpp"
#include "wildwood.hpp"
#include "hive_cues.hpp"
#include <map>
namespace bee {
namespace {
using comb::Sheet;using comb::Fill;
constexpr float PI=3.14159265f, GAP=12.f, STAND=3.15f, RIDE=.10f;  // RIDE: feet rest on rims and low cap domes
constexpr V LENS{0,.42f,1.05f};                      // POV lens in head axes
const V FLOWERS=yard::FLOWER;
const V EMBER{.838f,.469f,.201f}, AMBER{.842f,.573f,.320f}, HONEYED{.886f,.691f,.461f}, PALE{.923f,.831f,.701f};   // colour comes from wax and honey, the lamps stay near neutral
inline float sq(float x){return x*x;}
float sat(float x){return std::min(1.f,std::max(0.f,x));}
float sm(float a,float b,float x){x=sat((x-a)/(b-a));return x*x*(3-2*x);}
float ease(float a,float b,float x){x=sat((x-a)/(b-a));return x*x*x*(x*(6*x-15)+10);}
float pulse(float t,float at,float rise,float fall){return t<at?sm(at-rise,at,t):1-sm(at,at+fall,t);}
float rnd(int n,int s=0){unsigned x=unsigned(n)*374761393u+unsigned(s)*668265263u;x=(x^(x>>13))*1274126177u;x^=x>>16;return (x&0xffffff)/float(0x1000000);}
float wob(float t,int s){float f=std::floor(t),u=t-f;int i=int(f);u=u*u*(3-2*u);return 2*(rnd(i,s)*(1-u)+rnd(i+1,s)*u)-1;}
float filmStart(int shot){constexpr float s[]={0,6,12,18,24,29,39,45,50,56,64,69,74};return s[shot];}

// ---- light: brightness is given as irradiance at the place it is meant for, so lamps can move without re-metering
// show: 2 = lights only, 1.5 = also mirrored in honey and eyes, 1 = in plain view
void lamp(Scene&s,V p,float r,V rgb,float e,V at,float show=2){
 float d=std::max(len(at-p),r*1.05f);s.ball(p,r,Mat{rgb*(e*d*d/(PI*r*r)),1,LIGHT,0,show});
}
V turned(V w){Basis h=wild::hang(0);return {dot(w,h.x),dot(w,h.y),dot(w,h.z)};}         // world direction in the axes of the combs
// The clearing round the tree: garden, sky and sun of the neighbouring outdoor shots. `o` = world place of the scene origin.
void clearing(Scene&s,const Time&T,V o,bool evening){
 Time g=T;g.shot=evening?9:3;skyGarden(s,g,turned(FLOWERS-o),turned({0,yard::GROUND-o.y,0}).y);Lighting&l=s.light;
 l.sun=turned(yard::sun(g.shot));l.sunRadius=.0065f;l.blown={0,0,0};l.fogColor={-1,-1,-1};l.fog=40000;l.rays=.15f;l.exposure=1;
 l.sunRGB=evening?V{4.7f,2.9f,1.45f}:V{4.4f,3.15f,1.95f};l.horizon=evening?V{.50f,.55f,.62f}:V{.60f,.66f,.72f};l.zenith=evening?V{.090f,.19f,.48f}:V{.13f,.27f,.56f};
}

// ---- motion
struct Key{float t,v;};struct Run{float s=0,v=0;};
// Distance and speed for a piecewise linear speed curve. Zero distance at t=0, exact at any time.
Run run(const std::vector<Key>&k,float t){
 auto at=[&](float q){float s=0;if(q<k[0].t)return (q-k[0].t)*k[0].v;
  for(size_t i=0;i+1<k.size();i++){float d=k[i+1].t-k[i].t,u=std::min(q,k[i+1].t)-k[i].t;s+=k[i].v*u+.5f*(k[i+1].v-k[i].v)*u*u/std::max(d,1e-5f);if(q<=k[i+1].t)return s;}
  return s+(q-k.back().t)*k.back().v;};
 float v=k.back().v;if(t<=k[0].t)v=k[0].v;else for(size_t i=0;i+1<k.size();i++)if(t<=k[i+1].t){v=k[i].v+(k[i+1].v-k[i].v)*(t-k[i].t)/std::max(k[i+1].t-k[i].t,1e-5f);break;}
 return {at(t)-at(0),v};
}
// A bee on a comb. x, y, heading are in world axes seen from in front of sheet A, whichever sheet carries her.
struct Worker{float x,y,h;int lod=2;float v=0,turn=0;float from=-30,to=60;float age=.5f,load=0,scale=1;};
// How far the rims lie below the plane of the comb at local (x,y): it thins towards its outline.
float sink(const Sheet&c,float x,float y){return c.inside?comb::recede(c.inside({x,y,0})):0.f;}
Actor on(const Sheet&c,float wx,float wy,float h,float scale=1){
 V X{wx-c.b.p.x,wy-c.b.p.y,0},d{std::cos(h),std::sin(h),0},n=c.b.z;Actor a;a.scale=scale;const float x=dot(X,c.b.x),y=dot(X,c.b.y);d=norm(d-n*dot(d,n));V p=c.b.p+c.b.x*x+c.b.y*y;
 // near the border she stands on the plane that fits the rims under her feet
 if(c.inside&&c.inside({x,y,0})<comb::TAPER+8){const V f{dot(d,c.b.x),dot(d,c.b.y),0},s{-f.y,f.x,0};auto at=[&](float u,float v){return sink(c,x+(f.x*u+s.x*v)*scale,y+(f.y*u+s.y*v)*scale);};
  const float fl=at(4.2f,3.2f),fr=at(4.2f,-3.2f),ml=at(.3f,4.9f),mr=at(.3f,-4.9f),hl=at(-7.1f,3.8f),hr=at(-7.1f,-3.8f);              // the six feet
  const float du=(fl+fr-hl-hr)/(2*11.3f*scale),dv=(fl+ml+hl-fr-mr-hr)/(2*11.9f*scale),mean=(fl+fr+ml+mr+hl+hr)/6+.87f*scale*du;
  p-=n*mean;const V k=c.b.x*(f.x*du+s.x*dv)+c.b.y*(f.y*du+s.y*dv);n=norm(n+k);d=norm(d-n*dot(d,n));}
 a.b=facing(p+n*(STAND*scale+RIDE),d,n);return a;
}
Actor walker(const Sheet&c,const Worker&w,float t,int seed){
 Run r=w.v==0?Run{}:run({{w.from,0},{w.from+.3f,w.v},{w.to-.3f,w.v},{w.to,0}},t);
 float h=w.h+w.turn*r.s,x=w.x,y=w.y;
 if(std::fabs(w.turn)<1e-4f){x+=std::cos(h)*r.s;y+=std::sin(h)*r.s;}else{x+=(std::sin(h)-std::sin(w.h))/w.turn;y-=(std::cos(h)-std::cos(w.h))/w.turn;}
 Actor a=on(c,x,y,h,w.scale);a.t=t+7.3f*rnd(seed,3);a.lod=w.lod;a.seed=seed;a.age=w.age;a.load=w.load;
 a.walk=w.v==0||r.v==0?0:std::max(.25f,sat(std::fabs(r.v/w.v)*1.6f));a.gait=r.s/(4.8f*w.scale)+rnd(seed,5);
 float busy=1-.6f*a.walk;a.yaw=.22f*busy*wob(a.t*.9f,seed);a.pitch=.10f*busy*wob(a.t*.7f,seed+50);a.abdomen=.05f*wob(a.t*1.1f,seed+90);
 return a;
}
// Room for everyone: bodies are capsules in the comb plane, checked over the whole shot and pushed apart once at the start.
struct Body{V a,b;float r;};using Keep=std::function<Body(float)>;
Body body(const Actor&a){V f=a.b.z;return {{a.b.p.x+2.4f*f.x,a.b.p.y+2.4f*f.y,0},{a.b.p.x-6.4f*f.x,a.b.p.y-6.4f*f.y,0},2.3f*a.scale};}
V push(const Body&p,const Body&q){float m=1e9f;V w{};for(int i=0;i<6;i++)for(int j=0;j<6;j++){V d=mix(p.a,p.b,i*.2f)-mix(q.a,q.b,j*.2f);float l=len(d);if(l<m){m=l;w=d;}}float over=p.r+q.r-m;return over>0?(m>1e-3f?w/m:V{0,1,0})*over:V{};}
std::vector<Worker> spread(std::vector<Worker> w,const Sheet&c,float t0,float t1,const std::vector<Keep>&keep={}){
 for(int it=0;it<60;it++){bool moved=false;for(int k=0;k<=16;k++){float t=t0+(t1-t0)*k/16;std::vector<Body> b;for(size_t i=0;i<w.size();i++)b.push_back(body(walker(c,w[i],t,0)));
   auto shift=[&](size_t i,V d){w[i].x+=d.x;w[i].y+=d.y;b[i].a+=d;b[i].b+=d;moved=true;};
   for(size_t i=0;i<w.size();i++){for(size_t j=i+1;j<w.size();j++){V d=push(b[i],b[j]);if(dot(d,d)>1e-5f){shift(i,d*.52f);shift(j,d*-.52f);}}for(auto&q:keep){V d=push(b[i],q(t));if(dot(d,d)>1e-5f)shift(i,d*1.02f);}}}
  if(!moved)break;}
 return w;
}
// Nearest place a claw can hold: over an open cell the rim, on a cap the cap.
bool rimAt(const Sheet&c,V w,V&at){
 V q=w-c.b.p;const float x=dot(q,c.b.x),y=dot(q,c.b.y);const int j0=int(std::lround(y/comb::ROW));float best=1e9f;int bi=0,bj=0;V bc{};
 for(int j=j0-1;j<=j0+1;j++){int i=int(std::lround(x/comb::PITCH-.5f*(j&1)));V p=comb::centre(i,j);float d=sq(p.x-x)+sq(p.y-y);if(d<best){best=d;bi=i;bj=j;bc=p;}}
 const Fill f=c.fill(bi,bj);if(f==comb::BROOD||f==comb::HONEY)return false;V p{x-bc.x,y-bc.y,0},m=p;float far=-1e9f;for(int e=0;e<6;e++){float a=PI*e/3;V n{std::cos(a),std::sin(a),0};float k=dot(p,n);if(k>far){far=k;m=p+n*(.5f*comb::PITCH-k);}}
 at=c.b.p+c.b.x*(bc.x+m.x)+c.b.y*(bc.y+m.y)+c.b.z*(.04f-sink(c,bc.x+m.x,bc.y+m.y));return true;
}
// A bee drawn with her feet on the rims. Same parts as insect().
void stand(Scene&s,const Actor&a,const Sheet&c){
 const V o=a.b.p-c.b.p;const bool border=c.inside&&c.inside({dot(o,c.b.x),dot(o,c.b.y),0})<comb::TAPER+10;
 if(a.flight>0||a.work>0||(a.lod>0&&!border)){insect(s,a);return;}   // rims matter for the sharp, close ones only; the falling border for all
 LegGround g;g.stepped=a.lod==0;g.foot=[&](V flat,V&p,V&n){V at;const V w=a.pt(flat);
  if(a.lod>0||!rimAt(c,w,at)){if(!border)return false;const V q=w-c.b.p;const float x=dot(q,c.b.x),y=dot(q,c.b.y);at=c.b.p+c.b.x*x+c.b.y*y+c.b.z*(RIDE-sink(c,x,y));}
  V d=(at-a.b.p)/a.scale;p={dot(d,a.b.x),dot(d,a.b.y),dot(d,a.b.z)};n={0,1,0};return true;};
 shell(s,a);optics(s,a);legsOver(s,a,g);wings(s,a);
}
bool onComb(const Sheet&c,V w,float room){if(!c.inside)return true;V q=w-c.b.p;return c.inside({dot(q,c.b.x),dot(q,c.b.y),0})>room;}
// Bees that would walk off the free edge during the shot stay at home. Their numbers stay taken, so nobody else changes.
std::vector<Worker> keepOn(std::vector<Worker> w,const Sheet&c,float t0,float t1){for(auto&k:w)for(int i=0;i<=12;i++)if(!onComb(c,walker(c,k,t0+(t1-t0)*i/12,0).b.p,7))k.lod=-1;return w;}
// Levels are chosen from the measured size in the lens and hold for as long as a bee is in frame. `past`: bees wholly behind this head only cast shadows.
void crowd(Scene&s,const Sheet&c,const std::vector<Worker>&w,float t,int seed,const Basis*past=nullptr){for(size_t i=0;i<w.size();i++)if(w[i].lod>=0){Actor a=walker(c,w[i],t,seed+int(i));if(past&&dot(a.b.p-past->p,past->z)<-14)a.lod=std::max(a.lod,2);stand(s,a,c);}}
Keep spot(V p,float r){return [=](float){return Body{p,p,r};};}
// One face of a hanging comb. k = comb of the tree, (x,y) = place of the scene origin on that comb, back = its rear face, seen across the gap.
Sheet hung(int k,bool back,float x,float y,float w0,float w1,float h0,float h1,std::function<Fill(int,int,Fill)> own,V u,V v,float r0,float r1,float r2){
 const wild::Comb q=wild::COMBS[k];Sheet c;c.seed=q.seed+(back?100:0);const float m=back?-1.f:1.f;if(back){c.b.p={0,0,GAP};c.b.x={-1,0,0};c.b.z={0,0,-1};}
 c.i0=int(std::floor((back?-w1:w0)/comb::PITCH));c.i1=int(std::ceil((back?-w0:w1)/comb::PITCH));c.j0=int(std::floor(h0/comb::ROW));c.j1=int(std::ceil(std::min(h1,wild::topLine(k,x)-y+4)/comb::ROW));
 const int seed=c.seed;c.fill=[=](int i,int j){V p=comb::centre(i,j);Fill f=comb::wild({m*p.x+x,p.y+y,0},q.w,q.h,seed);return own?own(i,j,f):f;};
 c.inside=[=](V p){return wild::outline(k,{m*p.x+x,p.y+y,0});};
 const Basis b=c.b;c.lod=[=](int i,int j){V p=b.pt(comb::centre(i,j));p.z=0;V d=v-u;float e=sat(dot(p-u,d)/std::max(dot(d,d),1e-6f)),l=len(p-u-d*e);return l<r0?0:l<r1?1:l<r2?2:3;};return c;
}
float brink(int k,float y){float a=60,b=300;for(int i=0;i<24;i++){float m=.5f*(a+b);(wild::outline(k,{m,y,0})>0?a:b)=m;}return a;}   // east edge of comb k at height y, in its own frame
// Comb 0 seen from the frame of comb 1: a point (x,y) there is (x-SX, y-SY) here.
const float SX=[]{Basis h=wild::hang(0);return dot(h.p-wild::hang(1).p,h.x);}(),SY=wild::COMBS[0].o.y-wild::COMBS[1].o.y;
V place(int k,float x,float y){return wild::hang(k).pt({x,y,0});}
// Branch, limb, twigs and the combs further back, turned into the scene frame.
void tree(Scene&q,int shot,V o){
 Scene w;wildwoodInto(w,shot,o,12);auto D=[](V v){return turned(v);};for(auto t:w.tris){t={D(t.a),D(t.b),D(t.c),D(t.na),D(t.nb),D(t.nc),t.mat};q.tris.push_back(t);}for(auto b:w.balls){b.p=D(b.p);q.balls.push_back(b);}
 for(auto h:w.strands){h.p0=D(h.p0);h.p1=D(h.p1);h.p2=D(h.p2);h.p3=D(h.p3);q.strands.push_back(h);}for(auto&f:w.fixed)q.fixed.push_back(f);
}
// Head down in a cell, body raised at the angle the cell mouth allows, abdomen level with the comb.
Actor dipped(const Sheet&c,int col,int row,float h,float t,int seed){
 Basis m=comb::cell(c.b,col,row);V n=c.b.z,d=norm(c.b.x*(std::cos(h)*c.b.x.x)+c.b.y*std::sin(h)),f=norm(d*.54f-n*.84f);
 Actor a;a.b=facing(m.p-f*(2.35f+.22f*wob(t*1.6f,seed)),f,norm(n*.54f+d*.84f));a.t=t;a.seed=seed;a.lod=1;a.work=1;a.abdomen=-.55f;return a;
}
int pick(int i,int j,int s){return int(100*rnd(i*131+j*17+4096,s));}
// Edge of the brood nest: patches of capped brood among open cells, so the six walls of most cells are in view.
Fill margin(int i,int j,int s){float n=std::sin(.9f*i+.5f*j+s)+std::sin(.45f*i-.8f*j+2*s);int k=pick(i,j,s);if(n>.45f)return k<90?comb::BROOD:comb::EMPTY;return k<34?comb::EMPTY:k<54?comb::LARVA:k<62?comb::EGG:k<84?comb::NECTAR:k<96?comb::POLLEN:comb::BORN;}
bool ring(int i,int j){V c=comb::centre(i,j);return len(c)<6.5f;}      // the hero cell and its six neighbours
// The comb of a shot is built once. Loose parts are appended every frame, opaque triangles stay with the renderer when its cache is on.
void set(Scene&s,int shot,const std::function<void(Scene&)>&build){
 static std::map<int,Scene> sets;auto it=sets.find(shot);if(it==sets.end()){sets.clear();it=sets.emplace(shot,Scene{}).first;build(it->second);freeze(it->second);}
 const Scene&q=it->second;s.tris.insert(s.tris.end(),q.tris.begin(),q.tris.end());s.balls.insert(s.balls.end(),q.balls.begin(),q.balls.end());s.strands.insert(s.strands.end(),q.strands.begin(),q.strands.end());s.fixed.insert(s.fixed.end(),q.fixed.begin(),q.fixed.end());
}
// Cap opening for a list of bites: each one tears the gap to its level within .14 s, then it holds.
float tear(float t,std::initializer_list<std::pair<float,float>> steps){float o=0;for(auto&k:steps)o=mix(V{o,0,0},V{k.second,0,0},sm(k.first-.02f,k.first+.12f,t)).x;return o;}

// ---- camera
void lens(Scene&s,V eye,V aim,V up,float vfov,float iris,float focus){s.cam.eye=eye;s.cam.aim=aim;s.cam.up=up;s.cam.vfov=vfov;s.cam.aperture=iris;s.cam.focus=focus;}
void throughEyes(Scene&s,const Actor&a,float vfov,float iris,float focus,float tilt=0){
 Basis h=head(a);V e=h.pt(LENS*a.scale),f=norm(h.z+h.y*tilt);lens(s,e,e+f*10,h.y,vfov,iris,focus);
}

// ---- two workers face to face along X. The receiver's tongue ends inside the drop that hangs in the donor's open jaws.
constexpr float MEET=13.4f;                         // thorax to thorax when resting antenna tips touch
constexpr float NOD=.22f, SIP=.42f;                 // short reach: mouths 2 mm apart
struct Share{float sep=9.4f,pitch=.45f;};
V dropAt(const Actor&giver){return mouthPoint(giver)+giver.b.z*(.16f*giver.scale)-giver.b.y*.04f;}
Share fit(float donorPitch,float sip,float scale){   // vertical match by the receiver's head pitch, horizontal by the distance
 Actor g,r;g.b=facing({0,STAND,0},{-1,0,0});g.pitch=donorPitch;g.still=true;r.b=facing({0,STAND*scale,0},{1,0,0});r.scale=scale;r.sip=sip;r.still=true;V m=dropAt(g);
 auto miss=[&](float p){r.pitch=p;return tongueContact(r).y-m.y;};float a=.15f,b=.85f;
 if(miss(a)>0)b=a;else if(miss(b)<0)a=b;for(int i=0;i<24;i++){float c=.5f*(a+b);(miss(c)<0?a:b)=c;}
 r.pitch=.5f*(a+b);Share s;s.pitch=r.pitch;s.sep=std::min(12.5f,std::max(7.6f,tongueContact(r).x-m.x));return s;
}
// Solves head pitch, head yaw and tongue length so the tongue meets `goal` whatever the two bodies are doing. w = share applied.
void drink(Actor&r,V goal,float w){
 if(w<=0)return;Actor q=r;q.still=true;for(int it=0;it<7;it++){V c=tongueContact(q),e=goal-c;if(len(e)<.004f)break;const float h=.01f;Actor a=q,b=q,d=q;a.pitch+=h;b.yaw+=h;d.sip+=h;V x=(tongueContact(a)-c)/h,y=(tongueContact(b)-c)/h,z=(tongueContact(d)-c)/h;
  float D=dot(x,cross(y,z));if(std::fabs(D)<1e-5f)break;auto lim=[](float v,float m){return std::max(-m,std::min(m,v));};
  q.pitch+=lim(dot(e,cross(y,z))/D,.2f);q.yaw+=lim(dot(x,cross(e,z))/D,.2f);q.sip+=lim(dot(x,cross(y,e))/D,.15f);q.pitch=std::max(-.1f,std::min(.85f,q.pitch));q.yaw=lim(q.yaw,.45f);q.sip=std::max(.22f,std::min(.75f,q.sip));}
 r.pitch+=(q.pitch-r.pitch)*w;r.yaw+=(q.yaw-r.yaw)*w;r.sip+=(q.sip-r.sip)*w;
}
void droplet(Scene&s,const Actor&giver,float k){if(k<.02f)return;s.ball(dropAt(giver),.46f*std::cbrt(k)*giver.scale,Mat{{.97f,.80f,.40f},.01f,NECTAR,.024f,2.f});}

// ================================================================ 0: the cell
void cell(Scene&s,const Time&T){
 using namespace cue;const float t=T.sec;constexpr float HY=-150;static const float HX=std::min(brink(1,HY),brink(0,HY-SY)+SX)-58;       // the free edge is 58 mm to the east, the hatch deeper in than the thin border
 const V o=place(1,HX,HY);clearing(s,T,o,false);
 Sheet a=hung(1,false,HX,HY,-88,66,-58,58,[](int i,int j,Fill f){return !i&&!j?comb::NONE:ring(i,j)?comb::BROOD:len(comb::centre(i,j))<34?margin(i,j,11):f;},{0,0,0},{14,0,0},6.5f,14,26);
 Sheet b=hung(0,true,HX-SX,HY-SY,-88,66,-58,58,[](int i,int j,Fill f){V p=comb::centre(i,j);return len(p-V{-6,0,0})<30?margin(i,j,12):f;},{2,0,0},{18,0,0},7,15,30);
 set(s,0,[&](Scene&q){comb::lobe(q,a);comb::lobe(q,b);tree(q,0,o);});
 auto openAt=[](float q){return tear(q,{{BITE0[2],.05f},{BITE0[3],.17f},{BITE0[4],.36f},{BITE0[5],.58f},{BITE0[6],.80f},{PUSH0+.05f,.92f},{PUSH0+.2f,1.f}});};
 const Basis c=comb::cell(a.b,0,0);comb::hatch(s,c,openAt(t),t,5);comb::crumbs(s,c,openAt,t,5);
 // The lens is placed, the body hangs behind it. While she gnaws the jaws reach the lower edge of the tear on every bite.
 float bite=0;for(float x:BITE0)bite+=pulse(t,x,.11f,.24f);bite=std::min(1.f,bite);
 const float push=sm(PUSH0,HEAD0,t),out=sm(HEAD0-.05f,FREE0,t),turn=sm(4.55f,5.70f,t),effort=sm(PUSH0-.1f,PUSH0+.4f,t)*(1-sm(4.7f,FREE0,t));
 V eye{.07f*wob(t*.8f,4)*(1-turn)+.20f*effort*std::sin(7.7f*t)+2.6f*turn+.5f*sm(5.3f,6.2f,t),-.42f+.05f*wob(t*.9f,6)*(1-turn)-.06f*bite*(1-push)+.42f*push+.5f*turn,-1.80f+.40f*bite*(1-push)+2.05f*push+2.9f*out+1.1f*turn+.04f*std::sin(t*5.1f)*(1-push)};
 float roll=.05f*wob(t*1.3f,2)*(1-turn)+.025f*bite*(1-push)+.11f*effort*std::sin(9.6f*(t-PUSH0)),yaw=.04f*wob(t*.9f,3)*(1-turn)+.06f*effort*std::sin(6.9f*(t-PUSH0)+1)+1.10f*turn,nod=-.035f*bite*(1-push)+.05f*effort*std::sin(8.3f*(t-PUSH0));
 Basis q=facing({},norm(V{std::sin(yaw),std::sin(nod),std::cos(yaw)}),norm(V{std::sin(roll),std::cos(roll),0}));q.p=eye-q.vec({0,.54f,4.f});
 Actor me;me.pov=true;me.flight=1;me.b=compose(c,q);me.t=t;me.seed=3;me.age=0;me.yaw=.12f*turn+.05f*sm(5.5f,6.2f,t);me.pitch=.04f*turn;
 // jaw clock: exactly one opening and closing per bite, shut on the cue
 float jaw=t,p0=0;int n=0;for(;n<7&&t>BITE0[n];n++)p0=BITE0[n];if(n<7)jaw=(n+(t-p0)/(BITE0[n]-p0))/3.1f;else jaw=7/3.1f+(t-p0);
 Actor face=me;face.t=t<PUSH0+.5f?jaw:t;face.work=(.52f+.48f*bite)*(1-sm(PUSH0-.05f,PUSH0+.35f,t));optics(s,face);
 // Forefeet: they scrape and pull at the lower edge, left and right in turn, then swing up and take hold of the rim on their cues.
 auto grip=[&](V flat,V&p,V&n){const float side=flat.x>0?1.f:-1.f,cueT=side>0?FOOT0L:FOOT0R,u=sat((t-(cueT-.40f))/.40f),k=u*u*(3-2*u);
  auto local=[&](V w){w=w-me.b.p;return V{dot(w,me.b.x),dot(w,me.b.y),dot(w,me.b.z)};};
  float pull=0;for(int i=0;i<7;i++)pull+=pulse(t,BITE0[i]+((i&1)==(side>0)?.05f:.17f),.10f,.20f);pull=std::min(1.f,pull)*(1-push);
  const float r=comb::gapRadius(openAt(t));V g=comb::gapCentre(openAt(t));float ex=side*std::min(1.05f,.62f+.35f*r),in=1-sq(std::min(.97f,(ex-g.x)/std::max(r,.01f)));float ey=std::max(-1.72f,std::min(-1.18f,g.y-r*std::sqrt(std::max(0.f,in))));
  V edge=local(c.pt({ex,ey+.10f-.26f*pull,.12f-.30f*pull})),hold=local(c.pt({1.95f*side,-1.30f,.02f}));
  p=mix(edge,hold,k)+V{.30f*side,.50f,-.35f}*(4*k*(1-k));V up{dot(c.z,me.b.x),dot(c.z,me.b.y),dot(c.z,me.b.z)};n=norm(mix(V{0,.5f,-1},up,k));return true;};
 if(t<5.0f){me.flight=0;legsOn(s,me,grip);}
 // one nurse sits over the upper corner of the cap and breaks the light, another walks across it before the first bite
 static const std::vector<Worker> pass{{-7.5f,.6f,.05f,1,15.5f,0,-30,2.9f}};
 static const std::vector<Worker> near=spread({{-5.2f,5.6f,.55f,1,0},{12,8,2.7f,2,4,.03f},{19,-6,2.9f,2,6},{27,6,-2.9f,1,5},{-13,-10,.6f,2,0},{-18,8,-.5f,1,4,-.04f},{34,-3,2.8f,0,6},{39,9,-2.7f,0,5},{8,-12,1.9f,2,3}},a,0,6,{spot({0,0,0},4.4f),spot({4,.5f,0},3.6f),[&](float q){return body(walker(a,pass[0],q,0));}});
 static const std::vector<Worker> over=spread({{11,6,-.4f,1,4,.03f},{17,-4,2.8f,0,6},{25,5,3.0f,0,6},{32,-6,2.9f,0,7},{3,-10,1.1f,1,0},{-9,5,.3f,1,4},{38,8,-2.9f,1,5},{-15,-8,.9f,1,0},{24,-13,1.6f,1,4},{14,15,-1.9f,0,3}},b,0,6);
 crowd(s,a,pass,t,19);crowd(s,a,near,t,20);crowd(s,b,over,t,40);
 const V rim=c.p;lamp(s,{-11,10.5f,5.0f},1.0f,HONEYED,9.f*(1-.45f*turn),rim);                                  // rakes over the cap past the sitting nurse
 lamp(s,{-9,14,2.6f},1.1f,PALE,7.5f,{5,0,GAP},1.5f);                                                               // one wall of every open cell across the gap is lit, the other falls into shadow, honey gets a glint
 lamp(s,{30,-15,8.6f},1.6f,PALE,4.f,{12,0,4},1.5f);lamp(s,{47,7,5.5f},2.2f,HONEYED,8.f,{20,0,5},1.5f);                 // the day at the end of the gap reaches in along the comb
 lamp(s,c.pt({-.9f,1.3f,std::min(eye.z,0.f)-1.6f}),.35f,AMBER,.40f*(1-push),c.pt({0,0,0}));                        // lets jaws and feelers read before the cap opens
 float d=1.95f-.38f*bite;d+=(7.5f-d)*sm(3.0f,4.2f,t);d+=(13.5f-d)*sm(4.7f,5.7f,t);
 throughEyes(s,me,70,.040f+.02f*turn,d,-.20f*(1-sm(PUSH0-.1f,HEAD0,t)));s.light.exposure=1.05f;
}

// ================================================================ 1 and 10: food passes from mouth to mouth
void meal(Scene&s,const Time&T,bool giving){
 const float sec=T.sec;const int shot=giving?10:1;const float f=filmStart(shot)+sec,t=.6f*sec+(giving?40:0);
 const float touch=giving?cue::TOUCH10:cue::TOUCH1,in=giving?cue::FEED10A:cue::FEED1A,off=giving?cue::FEED10B:cue::FEED1B;
 const float hx=giving?52.f:110.f,hy=giving?-190.f:-112.f;const V o=place(0,hx,hy);clearing(s,T,o,giving);          // both on the front of the first comb: 1 high up beside the honey, 10 low, near where the foragers come in
 Sheet a=hung(0,false,hx,hy,giving?-75.f:-150.f,giving?100.f:105.f,giving?-45.f:-88.f,130,[=](int i,int j,Fill g){V p=comb::centre(i,j);if(giving)return i==3&&j==-1?comb::POLLEN:i==-2&&j==-1?comb::NECTAR:len(p)<34?[](int k){return k<30?comb::EMPTY:k<60?comb::NECTAR:k<77?comb::POLLEN:k<89?comb::LARVA:comb::BROOD;}(pick(i,j,51)):g;
   // where nectar is being ripened hardly a cell is closed yet: shining honey, empty cells between, pollen towards the brood, white caps only higher up
   if(g==comb::NONE||p.y>46+7*std::sin(.13f*p.x))return g;const int k=pick(i,j,31);const float low=sat((-6-p.y)/26);return k<34?comb::EMPTY:k<72-26*low?comb::NECTAR:k<78+8*low?comb::POLLEN:k<88+4*low?comb::BORN:low>.3f?comb::LARVA:comb::HONEY;},{-5,0,0},{5,0,0},6,17,giving?46.f:90.f);
 set(s,shot,[&](Scene&q){comb::lobe(q,a);tree(q,shot,o);});
 // receiver on the left faces +X, donor on the right faces -X
 const float small=giving?1.f:.97f;static const Share fits[2]={fit(NOD,SIP,.97f),fit(NOD,SIP,1.f)};const Share k=fits[giving];
 float feed=sm(in-.38f,in,f)*(1-sm(off-.18f,off+.06f,f)),meet=sm(touch-.25f,touch,f)*(1-sm(off+.5f,off+1.2f,f));
 auto close=[&](float q){float d=MEET+(giving?9.4f*(1-sm(64.f-.35f,cue::STOP10,q)):1.5f*(1-sm(6.05f,touch,q)));   // approach, reach, part
  d+=(k.sep-d)*sm(touch+.18f,in-.12f,q);return d+(giving?0.f:1.5f*sm(off+.12f,cue::PART1+.35f,q));};
 float gap=close(f),rate=std::fabs(close(f+.01f)-close(f-.01f))/.02f;const float x0=.5f*k.sep;
 Actor young=on(a,x0-(giving?k.sep:gap),0,.03f,small),old=on(a,giving?x0-k.sep+gap:x0,0,PI-.04f);
 young.lod=old.lod=0;young.seed=101+shot;old.seed=131+shot;young.age=giving?.2f:0;old.age=giving?.85f:.55f;old.load=giving?1:0;young.t=t+2;old.t=t+9;
 (giving?old:young).gait=(k.sep-gap)/(4.8f*(giving?1:small));(giving?old:young).walk=rate<.02f?0:std::max(.25f,sat(rate/2.5f));   // a whole step count while they feed
 float eager=.05f*wob(t*2.6f,shot),pump=std::sin(t*2*PI*2.4f)*feed;
 young.pitch=.10f+.10f*meet+eager*(1-feed);young.pitch+=(k.pitch-young.pitch)*feed;young.yaw=.12f*wob(t*1.5f,shot+1)*(1-feed);young.sip=SIP*feed;
 old.pitch=.06f+.14f*meet;old.pitch+=(NOD-old.pitch)*feed+.012f*pump;old.yaw=-.10f*wob(t*1.3f,shot+2)*(1-.8f*feed);old.sip=.17f*sm(in-.55f,in-.1f,f)*(1-sm(off,off+.3f,f));
 young.abdomen=.05f*std::sin(t*5.2f);old.abdomen=.07f*std::sin(t*6.6f)*(.4f+.6f*feed);   // breathing; the donor pumps
 drink(young,dropAt(old)+a.b.x*(.10f*pump),feed);                                        // the tongue works in and out of the drop and never leaves it
 if(giving&&f>cue::TURN10){float q=f-cue::TURN10,turn=1.05f*sm(0,.85f,q);Actor n=on(a,old.b.p.x+1.2f*sm(.3f,.85f,q),old.b.p.y+.9f*sm(.2f,.85f,q),PI-.04f-turn);
  n.lod=0;n.seed=old.seed;n.age=old.age;n.load=1;n.t=old.t;n.pitch=old.pitch;n.yaw=old.yaw-.12f*pulse(q,.3f,.3f,.5f);n.abdomen=old.abdomen;n.sip=old.sip;n.gait=old.gait+.62f*sm(0,.85f,q);n.walk=sm(0,.1f,q)*(1-sm(.75f,.85f,q));old=n;}
 insect(s,young);insect(s,old);droplet(s,old,sm(in-.50f,in-.08f,f)*(1-.92f*sm(in+.4f,off-.05f,f))*(1-sm(off-.12f,off,f)));
 const Keep pair=[=](float){return Body{{-13,0,0},{giving?24.f:13.f,0,0},2.7f};},view=[=](float){return giving?Body{{1,-6,0},{6,-22,0},3.2f}:Body{{0,-6,0},{-6,-24,0},3.2f};};
 if(giving){
  const Actor dip=dipped(a,-1,2,2.4f,t+3,160);insect(s,dip);
  static const std::vector<Worker> w=keepOn(spread({{-15,8.5f,-.35f,1,4,.02f},{10,12.5f,2.9f,1,3},{-3,22,.4f,1,4},{17,20,-2.6f,1,5},{-24,16,.2f,1,6},{27,12,2.8f,1,5},{8,29,1.2f,1,0},{-13,31,-.8f,1,3},{-27,4,.4f,2,3},{24,34,2.7f,2,4},{-4,41,2.2f,2,3},{14,47,-1.9f,2,3},{-17,53,.6f,2,4},{4,60,1.5f,2,0},{-17,-9,.35f,1,0},{19,-10,2.7f,1,0}},a,0,3.1f,{pair,view,[=](float){return body(dip);}}),a,0,3.1f);crowd(s,a,w,t-40,170);
  float u=sm(.7f,2.6f,sec);lens(s,mix(V{8.6f,-21.5f,7.0f},V{3.4f,-16.2f,4.7f},u)+V{.12f*sec,0,0},mix(V{1.6f,.3f,2.9f},V{.15f,.1f,2.45f},u),norm(V{-.05f,0,1}),23,.30f,0);
  lamp(s,{26,27,4.6f},1.7f,HONEYED,7.5f,{0,0,3.5f},1.5f);lamp(s,{16,-17,13},2.4f,PALE,3.2f,{0,0,3.f},1.5f);lamp(s,{-24,82,28},6,HONEYED,3.f,{0,40,0},1.5f);   // sun from the left; a rim light behind her and soft sky from the lens side
 }else{
  static const std::vector<Worker> w=keepOn(spread({{-10,9.5f,.25f,0,4,-.02f},{9,10,2.7f,1,4},{-2,17.5f,-2.9f,1,5},{16,19,-2.2f,1,4},{-20,16,.1f,1,6},{3,27,.5f,1,0},{-12,27,-.6f,1,4},{25,10,3.0f,1,5},{-27,6,.5f,1,4},{20,29,-1.7f,1,3},{18,-9,2.8f,1,0},{-17,-10,.4f,1,0}},a,0,3.6f,{pair,view}),a,0,3.6f);crowd(s,a,w,t,60);
  // the rest of the comb, loosely peopled so that the cells stay in view
  static const std::vector<Worker> far=[&]{std::vector<Keep> k{pair,view};for(auto&q:w)if(q.lod>=0)k.push_back([&a,q](float x){return body(walker(a,q,x,0));});
   return keepOn(spread({{-48,34,.4f,2,3},{-72,8,1.9f,2,4},{-52,-20,-.6f,2,3},{-96,40,-.2f,2,4},{-88,-26,.8f,2,0},{38,42,2.5f,2,3},{46,14,2.0f,1,3},{33,-6,-2.7f,1,4},{-26,58,.2f,2,4},{8,66,-2.4f,2,3},{-64,68,-.9f,2,3},{-22,-34,2.9f,2,3},{14,-42,.3f,2,3},{-112,2,1.2f,2,4},{58,-4,-1.2f,2,0},{-40,-48,1.7f,2,0}},a,0,3.6f,k),a,0,3.6f);}();crowd(s,a,far,t,90);
  for(int k=0;k<3;k++){const int c[3][2]={{-9,6},{-14,-3},{-2,10}};Actor d=dipped(a,c[k][0],c[k][1],.9f+1.7f*k,t+k,120+k);d.lod=2;insect(s,d);}
  // One slow move: straight into the mouths of some hundred open cells with the free edge and the trees beside them, then in and down to the level of the two.
  const float w1=ease(-.25f,2.20f,sec),w2=ease(.30f,2.35f,sec),u=sm(0,2.6f,sec);const V E=mix(V{-6.5f,-22.0f,6.2f},V{-2.6f,-16.2f,4.5f},u)+V{.10f*sec,0,0},A=mix(V{-.3f,.3f,3.0f},V{.05f,.1f,2.45f},u);
  const V aim=mix(V{24,3,0},A,ease(-.25f,1.75f,sec)),n0=norm(V{-.06f,-.10f,1}),n1=norm(E-A);const float D=std::exp(mix(V{std::log(74.f),0,0},V{std::log(len(E-A)),0,0},w1).x),q=std::acos(dot(n0,n1));
  const V dir=(n0*std::sin((1-w2)*q)+n1*std::sin(w2*q))/std::sin(q),F=-dir,R=norm(V{1,0,-.05f*w2});lens(s,aim+dir*D,aim,cross(norm(R-F*dot(R,F)),F),36-13*w1,.30f,0);
  // The same light for the whole move: low sun from the upper left rakes over the rims, so every open cell has a bright wall and a dark one. The sky from the lens side is mirrored in the honey.
  lamp(s,{-46,54,15},3.2f,HONEYED,6.5f,{0,0,2.f},1.5f);lamp(s,{26,96,30},6,PALE,3.2f,{4,48,0},1.5f);lamp(s,{-20,-30,30},5,PALE,2.4f,{0,0,3.f},1.5f);
 }
 V n=norm(s.cam.aim-s.cam.eye);s.cam.focus=dot(mix(young.pt({-.3f,.3f,3.4f}),old.pt({.3f,.3f,3.4f}),giving?.6f:.35f)-s.cam.eye,n)-.5f;s.cam.focus+=(dot(dropAt(old)-s.cam.eye,n)-.35f-s.cam.focus)*feed;s.light.exposure=.95f;
}

// ================================================================ 2: the corridor
struct Step{V p;float h,s;};
Step corridor(float t){                                // heading curve integrated at a fixed rate from the start of the shot
 auto turn=[](float q){float f=12+q;return .10f*std::sin(q*1.1f)+.42f*sm(cue::LEFT2A,cue::LEFT2B,f)-.80f*sm(cue::RIGHT2A,cue::RIGHT2B,f)+.38f*sm(16.2f,17.1f,f);};
 V p{-48,-5,0};float ds=1/480.f,sg=t<0?-1.f:1.f;t=std::fabs(t);int n=int(t/ds);for(int i=0;i<=n;i++){float d=i<n?ds:t-n*ds,h=turn(sg*(i*ds+.5f*d));p+=V{std::cos(h),std::sin(h),0}*(sg*d*cue::WALK2);}
 return {p,turn(sg*t),sg*t*cue::WALK2};
}
// Two combs hang side by side. She walks east between them, on the left one, bracing her right foot against the other, and leaves by the free edge.
void passage(Scene&s,const Time&T){
 const float t=T.sec;constexpr float HY=-150;static const float door=corridor(cue::EXIT2-12).p.x+4,HX=std::min(brink(1,HY),brink(0,HY-SY)+SX)-door;   // the lens passes the edge on EXIT2
 const V o=place(1,HX,HY);clearing(s,T,o,false);
 auto open=[](int q){return [q](int i,int j,Fill f){return f==comb::BROOD||f==comb::HONEY?(pick(i,j,q)<45?f:margin(i,j,q)):f;};};
 Sheet a=hung(1,false,HX,HY,-92,70,-70,70,open(21),{-48,-3,0},{door-6,4,0},6.f,14,30),b=hung(0,true,HX-SX,HY-SY,-92,70,-70,70,open(22),{-46,-2,0},{door-6,3,0},5.f,14,30);
 set(s,2,[&](Scene&q){comb::lobe(q,a);comb::lobe(q,b);tree(q,2,o);});
 Step w=corridor(t);const float down=1-ease(.50f,1.45f,t),loose=sm(cue::EXIT2-12-.25f,cue::EXIT2-12+.12f,t);
 const V eye=V{w.p.x,w.p.y,0}+V{std::cos(w.h),std::sin(w.h),0}*4.f+V{0,0,5.6f+.06f*std::sin(4*PI*w.s/4.8f)};
 const float side=.55f*down+.05f*wob(t*1.2f,7),h=w.h+.45f*(corridor(t+.35f).h-w.h)+.03f*wob(t*.9f,8);                       // starts with a look at the open cells on her right, then along the gap
 Actor me;me.b=facing({},V{std::cos(h)*std::cos(side),std::sin(h),std::cos(h)*std::sin(side)},V{0,1,.04f*wob(t*1.1f,5)});me.b.p=eye-me.b.vec({0,.54f,4.f});
 me.pov=true;me.t=t+3;me.seed=3;me.age=.3f;me.gait=w.s/4.8f;me.walk=1;me.still=true;me.flight=loose;optics(s,me);
 const V along{std::cos(w.h),std::sin(w.h),0};
 legsOn(s,me,[&](V flat,V&p,V&n){float reach=flat.z;V q=eye+along*(reach-4.f)+V{0,-1.7f,0};const bool left=flat.x>0;q.z=left?.05f:GAP-.05f;V d=q-me.b.p;p={dot(d,me.b.x),dot(d,me.b.y),dot(d,me.b.z)};V m{0,0,left?1.f:-1.f};n={dot(m,me.b.x),dot(m,me.b.y),dot(m,me.b.z)};return true;});
 // four bees brush past on their cue: placed beside the lens at that moment, walking the other way
 static std::vector<Worker> pass,floor,roof;if(pass.empty()){
  for(int k=0;k<4;k++){float c=cue::PASS2[k]-12;Step at=corridor(c+4/cue::WALK2);V r{std::sin(at.h),-std::cos(at.h),0};V p=at.p+r*(cue::SIDE2[k]*(k==1?6.6f:7.0f));float v=k==3?1.7f:k==2?6.f:12.f,h=at.h+PI+.10f*cue::SIDE2[k];pass.push_back({p.x-std::cos(h)*v*c,p.y-std::sin(h)*v*c,h,1,v});}
  std::vector<Keep> way{[](float q){Step n=corridor(q+4/cue::WALK2);return Body{n.p,corridor(q+16/cue::WALK2).p,4.3f};}},over{[](float q){Step n=corridor(q+2/cue::WALK2);return Body{n.p,corridor(q+14/cue::WALK2).p,4.6f};}};for(auto&o:pass)way.push_back([&a,o](float q){return body(walker(a,o,q,0));});
  floor=keepOn(spread({{-31,9,-.3f,1,4},{-22,-15,1.0f,1,3},{-10,14,2.6f,1,4},{-3,-13,-.35f,1,4},{9,13,2.4f,1,3},{17,-13,2.8f,1,3},{27,12,2.9f,1,4},{-37,-17,.8f,2,2},{-15,24,-.4f,2,4},{4,25,-2.7f,2,3},{6,-24,1.3f,2,3},{25,-22,2.3f,2,3},{31,23,-2.6f,2,3},{-26,10,-2.9f,2,3},{-4,16,.3f,1,0},{2,-15,2.9f,2,4},{14,-10,.2f,1,0},{20,9,.4f,1,3}},a,0,6,way),a,0,6);
  roof=keepOn(spread({{-36,-9,.2f,1,-4},{-26,8,2.8f,1,4},{-17,-10,-.4f,1,5},{-7,9,2.4f,1,4},{3,-10,.6f,1,4},{12,10,3.0f,1,5},{21,-9,-.3f,1,3},{-12,-20,1.1f,2,3},{0,20,-.9f,1,4},{16,-20,2.0f,2,3},{24,18,-2.5f,1,3},{-30,20,.1f,2,4},{-21,-11,2.7f,1,3},{-11,14,.5f,1,0},{6,14,-.3f,1,4},{10,-13,2.5f,1,0},{17,-15,.5f,1,3}},b,0,6,over),b,0,6);}
 const Basis eyes=head(me);crowd(s,a,pass,t,210,&eyes);crowd(s,a,floor,t,230,&eyes);crowd(s,b,roof,t,260,&eyes);
 const float outside=sm(cue::GLOW2-1.2f,cue::SLIT2,12+t);
 for(int k=0;k<4;k++){float x=-42+22.f*k;lamp(s,{x,(k&1)?25.f:-25.f,(k&1)?4.6f:7.4f},1.3f,(k&1)?PALE:HONEYED,(k&1)?9.f:5.f,{x+5,0,(k&1)?GAP:0.f},1.5f);}      // daylight rakes across both walls, stronger from above, so every cell keeps a lit side and a dark one
 lamp(s,me.pt({0,3.2f,1.0f}),.7f,PALE,1.0f*(1-.7f*outside),me.pt({0,0,9}));
 throughEyes(s,me,70,.040f,8.f+6*sm(15.6f,17.4f,12+t)-1.5f*down);s.light.exposure=1.20f-.25f*outside;
}

// ================================================================ 11: dusk on the limb under the combs, in the outdoor map of field_world.hpp
Actor limbBee(float x,float z,float h,int lod,float t,int seed){Actor a;Basis g=wild::foot(x,z,PI/2-h);a.b=facing(g.pt({0,STAND-.08f,0}),g.z,g.y);a.lod=lod;a.t=t;a.seed=seed;return a;}
// Top of the wood as it is drawn round their paths, sampled once. The bark has grain that wild::lip() leaves out, and close to the lens a foot must rest on that.
struct Bark{
 static constexpr float X0=-36,Z0=12,H=.1f;static constexpr int W=960,D=420;std::vector<float> y;
 explicit Bark(const Scene&s):y(size_t(W)*D,-1e4f){for(auto&f:s.fixed)for(const Tri&t:f->tris){
  if(t.mat.kind!=BARK||std::max(t.a.y,std::max(t.b.y,t.c.y))<-4||std::min(t.a.y,std::min(t.b.y,t.c.y))>3)continue;
  const V a{(t.a.x-X0)/H,t.a.y,(t.a.z-Z0)/H},b{(t.b.x-X0)/H,t.b.y,(t.b.z-Z0)/H},c{(t.c.x-X0)/H,t.c.y,(t.c.z-Z0)/H};const float d=(b.x-a.x)*(c.z-a.z)-(c.x-a.x)*(b.z-a.z);if(std::fabs(d)<1e-9f)continue;
  const int i0=std::max(0,int(std::ceil(std::min(a.x,std::min(b.x,c.x))))),i1=std::min(W-1,int(std::floor(std::max(a.x,std::max(b.x,c.x))))),j0=std::max(0,int(std::ceil(std::min(a.z,std::min(b.z,c.z))))),j1=std::min(D-1,int(std::floor(std::max(a.z,std::max(b.z,c.z)))));
  for(int j=j0;j<=j1;j++)for(int i=i0;i<=i1;i++){const float u=((i-a.x)*(c.z-a.z)-(c.x-a.x)*(j-a.z))/d,v=((b.x-a.x)*(j-a.z)-(i-a.x)*(b.z-a.z))/d;if(u<-.002f||v<-.002f||u+v>1.002f)continue;float&q=y[size_t(j)*W+i];q=std::max(q,a.y+u*(b.y-a.y)+v*(c.y-a.y));}}}
 float top(float x,float z)const{const int i=int(std::lround((x-X0)/H)),j=int(std::lround((z-Z0)/H));float m=-1e4f;for(int q=j-1;q<=j+1;q++)for(int p=i-1;p<=i+1;p++)if(p>=0&&q>=0&&p<W&&q<D)m=std::max(m,y[size_t(q)*W+p]);return m>-9e3f?m:wild::lip(x,z);}   // the highest grain under the pad carries it
};
// A bee on the limb, every foot on the drawn bark. Same parts as insect().
void tread(Scene&s,const Actor&a,const Bark&w){
 LegGround g;g.stepped=true;g.foot=[&](V flat,V&p,V&n){V q=a.pt(flat);q.y=w.top(q.x,q.z);const V d=(q-a.b.p)/a.scale;p={dot(d,a.b.x),dot(d,a.b.y),dot(d,a.b.z)};n={0,1,0};return true;};
 shell(s,a);optics(s,a);legsOver(s,a,g);wings(s,a);
}
void dusk(Scene&s,const Time&T){
 const float sec=T.sec,f=69+sec,u=sat(sec/5);Time g=T;g.shot=9;skyGarden(s,g,yard::FLOWER,yard::GROUND);wildwood(s,11,T.t);constexpr float Z=wild::LIP_Z;static const Bark wood(s);
 // Her clock runs down to a stop, so every small movement slows with it and nothing is switched off.
 const float T0=cue::STEP11[3]-69,T1=cue::STILL11-69;float q=sat((sec-T0)/(T1-T0)),clock=.8f*(std::min(sec,T0)+(T1-T0)*(q-q*q*q+.5f*q*q*q*q));
 float steps=0,lift=0;for(float x:cue::STEP11){steps+=.25f*sm(x-.24f,x,f);lift=std::max(lift,sm(x-.24f,x-.18f,f)*(1-sm(x-.04f,x+.02f,f)));}
 // she faces the last light, three quarters to the lens
 const float go=4.8f*(steps-1);Actor old=limbBee(1.5f,Z,0,0,clock+3,301);old.b=facing(old.b.p,V{-.955f,0,.296f});old.b.p+=old.b.z*go;old.age=1;old.gait=steps;old.walk=lift;
 float rest=sm(T0+.1f,T1,sec);old.pitch=.06f*(1-rest)-.20f*rest;old.yaw=.10f*(1-rest)*wob(clock*1.2f,9)+.05f*rest;old.abdomen=.035f*std::sin(clock*4.4f)*(1-rest)-.10f*rest;
 old.deploy=.13f*pulse(f,cue::FLICK11[0],.07f,.20f)+.07f*pulse(f,cue::FLICK11[1],.09f,.30f);tread(s,old,wood);
 // the colony goes on: one fans on the limb, others come home along it and climb about on the lower rims of the comb
 const float t=.8f*sec+20;Actor fan=limbBee(23,Z-8.5f,PI+.42f,1,t,310);fan.deploy=.92f;fan.beats=t*173.;fan.speed=.8f;fan.abdomen=.12f;fan.pitch=-.12f;tread(s,fan,wood);
 struct Go{float x,z,h,v;};const Go w[]={{7,-8.2f,PI,3.2f},{-21.5f,-7.5f,.12f,1.2f},{44,1,PI+.06f,2.6f}};
 int id=320;for(auto&k:w){float d=k.v*.8f*sec;Actor b=limbBee(k.x+std::cos(k.h)*d,Z+k.z+std::sin(k.h)*d,k.h,1,t+id*.37f,id);b.walk=1;b.gait=d/4.8f+rnd(id,5);tread(s,b,wood);id++;}
 const float hang[][4]={{-9,6,.5f,1.5f},{3,8,-2.7f,0},{15,7,-.6f,1.2f},{27,8,2.9f,1.6f},{39,7,.8f,0},{8,24,1.9f,1.5f},{24,25,-.9f,0}};   // on the lowest lobe of the first comb, behind her
 for(int k=0;k<7;k++){const float*c=hang[k];float y=-360,go=c[3]*.8f*sec;while(y<-200&&wild::outline(0,{c[0],y,0})<c[1])y+=1;Basis b;if(!wild::face(0,c[0]+std::cos(c[2])*go,y+std::sin(c[2])*go,PI/2-c[2],b))continue;
  Actor a;a.b=facing(b.pt({0,STAND,0}),b.z,b.y);a.lod=2;a.t=t+k*1.3f;a.seed=330+k;a.walk=go>0?1:0;a.gait=go/4.8f+rnd(k,5);insect(s,a);}
 // The low sun comes in under the branch from the left and behind: gold along her back and on the comb, then only its afterglow. A cool sky from the lens side keeps the eye and the near legs readable to the end.
 const float set=sm(.4f,5,sec);Lighting&l=s.light;l.sun=norm(V{-.80f,.17f-.05f*u,-.58f});l.sunRadius=.030f;l.sunRGB=mix(V{4.9f,2.7f,1.15f},V{1.5f,.62f,.24f},set);l.blown={0,0,0};l.rays=.12f;
 l.horizon=mix(V{1.30f,.82f,.46f},V{.84f,.52f,.42f},set);l.zenith=mix(V{.36f,.40f,.56f},V{.24f,.29f,.46f},set);l.fog=30000;l.fogColor=mix(V{1.05f,.66f,.38f},V{.66f,.42f,.36f},set);
 const V her{1.f,3.4f,Z};auto glow=[&](V p,float rad,V c0,float e0,V c1,float e1,V at){lamp(s,p,rad,mix(c0*e0,c1*e1,set),1,at,1.5f);};
 glow({-104,33,-34},6.f,{1,.64f,.30f},9.0f,{1,.56f,.34f},4.6f,her);                                       // rim: the sun itself, past the trunk
 glow({-92,27,76},9.f,{1,.68f,.36f},3.6f,{1,.62f,.42f},1.9f,her);                                         // side key on face and flank
 glow({34,46,104},16.f,{.72f,.80f,1.f},.95f,{.66f,.76f,1.f},1.05f,her);                                   // twilight from behind the lens
 glow({24,-16,86},8.f,{1,.70f,.42f},.55f,{.95f,.70f,.55f},.40f,{1,1.5f,Z});                               // warm bounce from below
 lens(s,mix(V{-13.5f,5.4f,Z+30.5f},V{-9.5f,4.7f,Z+26.f},sm(0,1,u)),{1.6f,mix(V{5.3f,0,0},V{4.4f,0,0},sm(0,1,u)).x,Z-.5f},{0,1,0},25,.40f,0);V n=norm(s.cam.aim-s.cam.eye);s.cam.focus=dot(old.pt({.9f,.3f,3.3f})-s.cam.eye,n);l.exposure=1.05f+.15f*set;
}

// ================================================================ 12: another begins
void dawn(Scene&s,const Time&T){
 const float sec=T.sec,f=74+sec,t=.8f*sec;constexpr float HX=58,HY=-178;const V o=place(0,HX,HY);clearing(s,T,o,false);          // front of the first comb, at the edge of the brood
 Sheet a=hung(0,false,HX,HY,-62,75,-42,48,[](int i,int j,Fill g){if(!i&&!j)return comb::NONE;if(ring(i,j))return j==0?(i<0?comb::BORN:comb::EMPTY):j==1&&i==0?comb::NECTAR:j==-1&&i==0?comb::LARVA:comb::BROOD;return len(comb::centre(i,j))<30?margin(i,j,91):g;},{},{},7,16,60);
 set(s,12,[&](Scene&q){comb::lobe(q,a);tree(q,12,o);});
 auto openAt=[](float q){using namespace cue;return tear(q+74,{{BITE12[1],.12f},{BITE12[2],.42f},{ANT12,.72f},{HEAD12A+.1f,1.f}});};
 const Basis c=comb::cell(a.b,0,0);comb::hatch(s,c,openAt(sec),t,9);comb::crumbs(s,c,openAt,sec,9);
 float bite=0;for(float x:cue::BITE12)bite+=pulse(f,x,.10f,.22f);const float mid=.5f*(cue::HEAD12A+cue::HEAD12B);
 float h1=sm(cue::HEAD12A,mid+.05f,f),h2=sm(mid,cue::HEAD12B,f),effort=sm(cue::HEAD12A-.1f,cue::HEAD12A+.3f,f)*(1-sm(76.3f,76.8f,f));
 float z=-7.6f+.18f*bite+.5f*sm(cue::ANT12-.25f,cue::ANT12,f)+2.6f*h1+2.7f*h2+.35f*sm(76.7f,78,f);
 float roll=.16f*effort*std::sin(8.4f*(f-cue::HEAD12A))+.03f*wob(sec*1.1f,3),yaw=.07f*effort*std::sin(6.1f*(f-cue::HEAD12A));
 Actor kid;kid.b=compose(c,facing({.14f*effort*std::sin(7.1f*f),.32f,z},norm(V{std::sin(yaw),0,1}),norm(V{std::sin(roll),std::cos(roll),0})));
 kid.lod=0;kid.seed=401;kid.age=0;kid.t=t+1;kid.scale=.97f;kid.work=std::min(1.f,bite)*(1-h1);kid.flight=1-.35f*sm(cue::FOOT12-.4f,cue::FOOT12,f);
 float aware=sm(76.5f,77.2f,f);kid.pitch=.05f*effort*std::sin(7.4f*f)+.07f*aware;kid.yaw=aware*(.16f*std::sin(1.7f*(f-76.5f)));insect(s,kid);
 static const std::vector<Worker> w=spread({{-12.5f,5,-.5f,0,4,-.03f},{13,-5.5f,2.4f,1,3.5f},{3,12.5f,3.0f,1,4},{-9,-11.5f,.3f,0,4},{20,8,2.8f,1,3},{-23,-3.7f,.4f,0,2.6f},{8,-19,2.6f,1,0},{-21,13,-.3f,0,4}},a,5,8.3f,{spot({0,0,0},4.6f)});crowd(s,a,w,t+5,410);
 // a low light from the left rakes over the comb: rims shine, one wall of each cell is lit and the other dark. The sky from the lens side opens the shadows.
 V m=c.p;lamp(s,{-23,12,9.f},1.4f,PALE,2.5f,m,1.5f);lamp(s,{5,-12,26},2.2f,PALE,1.4f,m,1.5f);
 // Soft light from the mouth of the cell, falling across the new worker's face.
 lamp(s,c.pt({-3.7f,3.2f,9.3f}),2.25f,PALE,2.25f*sm(.60f,1.84f,sec),c.pt({0,.22f,.75f}));
 float u=sm(0,4,sec),far=1-ease(.30f,1.55f,sec);V e=mix(V{2.6f,-1.6f,23.5f},V{.9f,-.4f,18.f},u);float d=e.z*std::exp(far*std::log(66/23.5f));   // opens on some fifty cells, straight into their mouths, and closes in as the cap gives way
 lens(s,c.pt(V{e.x-9.f*far,e.y+4.f*far,d}),c.pt(mix(V{.2f,0,0},V{0,.15f,.8f},u)),{0,1,0},22,.36f,0);
 s.cam.focus=dot(kid.pt({0,.1f,3.6f})-s.cam.eye,norm(s.cam.aim-s.cam.eye));s.cam.focus=std::min(s.cam.focus,dot(c.pt({0,0,.2f})-s.cam.eye,norm(s.cam.aim-s.cam.eye)));
}
}  // namespace

void hive(Scene&s,const Time&t){
 switch(t.shot){case 0:cell(s,t);break;case 1:meal(s,t,false);break;case 2:passage(s,t);break;
  case 10:meal(s,t,true);break;case 11:dusk(s,t);break;case 12:dawn(s,t);break;}
}
}
