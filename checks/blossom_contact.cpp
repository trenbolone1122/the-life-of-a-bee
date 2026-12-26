// CPU check of shots 7 and 8 on the DRAWN geometry: what daisy(), legsOver(), shell() and optics() emit, not the contact mesh the solver used.
//   checks/blossom_contact.sh clear 44.40 56 .1      rays, florets and grains against legs, body and head; claws and foot pads against the floor
//   checks/blossom_contact.sh shaft 50.7 54.5 .2      florets and grains against the drawn tongue
//   checks/blossom_contact.sh sip                     drawn tongue tip against the drawn drop, 120 Hz
//   checks/blossom_contact.sh flow 44.2 46.6 240      feet, body and flower from frame to frame: slip, speed, jumps, first motion
#include "blossom.hpp"
#include "optics.hpp"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unordered_map>
using namespace bee;
static V in(const Basis&f,V w){w-=f.p;return {dot(w,f.x),dot(w,f.y),dot(w,f.z)};}
static const char*PART[]={"coxa","trochanter","femur","tibia","pollen","basitarsus","tarsus","claw"};
struct Map{ // highest or lowest drawn point over each 0.04 mm cell, in flower space
 static constexpr float C=.04f;static constexpr int N=720;float x0,z0,sign;std::vector<float> h;
 Map(V mid,float s):x0(mid.x-.5f*N*C),z0(mid.z-.5f*N*C),sign(s),h(size_t(N)*N,-1e9f){}
 void put(int i,int j,float y){if(i<0||j<0||i>=N||j>=N)return;float&k=h[size_t(j)*N+i];k=std::max(k,y*sign);}
 void tri(V a,V b,V c){float ax=(a.x-x0)/C,az=(a.z-z0)/C,bx=(b.x-x0)/C,bz=(b.z-z0)/C,cx=(c.x-x0)/C,cz=(c.z-z0)/C;put(int(ax+.5f),int(az+.5f),a.y);float det=(bx-ax)*(cz-az)-(cx-ax)*(bz-az);if(std::fabs(det)<1e-9f)return;
  int i0=std::max(0,int(std::ceil(std::min({ax,bx,cx})))),i1=std::min(N-1,int(std::floor(std::max({ax,bx,cx})))),j0=std::max(0,int(std::ceil(std::min({az,bz,cz})))),j1=std::min(N-1,int(std::floor(std::max({az,bz,cz}))));
  for(int j=j0;j<=j1;j++)for(int i=i0;i<=i1;i++){float u=((i-ax)*(cz-az)-(cx-ax)*(j-az))/det,v=((bx-ax)*(j-az)-(i-ax)*(bz-az))/det;if(u<0||v<0||u+v>1)continue;put(i,j,a.y+(b.y-a.y)*u+(c.y-a.y)*v);}}
 void ball(V p,float r){int R=int(r/C)+1,ci=int((p.x-x0)/C+.5f),cj=int((p.z-z0)/C+.5f);for(int j=-R;j<=R;j++)for(int i=-R;i<=R;i++){float dx=x0+(ci+i)*C-p.x,dz=z0+(cj+j)*C-p.z,q=r*r-dx*dx-dz*dz;if(q>=0)put(ci+i,cj+j,p.y+sign*std::sqrt(q));}}
 bool at(int i,float&y)const{y=h[i]*sign;return h[i]>-1e8f;}
 float over(V p)const{int i=int((p.x-x0)/C+.5f),j=int((p.z-z0)/C+.5f);return i<0||j<0||i>=N||j>=N||h[size_t(j)*N+i]<-1e8f?-1e9f:h[size_t(j)*N+i];}
};
static bool ray(const Mat&m){return m.kind==PETAL&&std::fabs(m.extra-.70f)<.011f&&std::fabs(m.spec-.035f)<.004f;}
static int clearance(float a,float b,float step){
 float worstWing=9,worstRay=9,worstBody=9,worstFlo=9;int bad=0;
 printf("%-7s %-26s %-34s %-22s %-22s\n","film","leg skin over drawn rays","floret points inside legs, deepest","body over rays","body over florets");
 for(float film=a;film<b+1e-4f;film+=step){Bloom B=heroBloom(film);B.lod=0;B.plant=false;B.dew=0;Actor A=heroPerch(film);if(getenv("NO_YIELD"))B.rods.clear(); /* control: florets ignore the legs, so this must report hits */const Basis f=bloomFrame(B);Scene D;daisy(D,B);LegGround G=bloomGround(B,A);
  const V mid=in(f,A.pt({0,0,-1.5f}));Map rays(mid,1),top(mid,1),low(mid,-1),high(mid,1);std::vector<V> flo;
  for(auto&t:D.tris){V p=in(f,t.a),q=in(f,t.b),r=in(f,t.c);if(ray(t.mat))rays.tri(p,q,r);else if(t.mat.kind==PETAL){top.tri(p,q,r);if(p.y>-1.2f)flo.push_back(p);if(r.y>-1.2f)flo.push_back((p+q+r)/3.f);}}
  for(auto&s:D.balls)if(s.mat.kind!=WATER&&s.mat.kind!=NECTAR){V p=in(f,s.p);top.ball(p,s.r);flo.push_back(p);}
  float gap=9;int leg=-1,part=0;for(auto&q:legSkin(A,G,.12f)){V p=in(f,A.pt(q.p));float g=p.y-rays.over(p);if(g<gap){gap=g;leg=q.leg;part=q.part;}}
  // florets against the round cones of the drawn legs
  auto limbs=legLimbs(A,G);for(auto&l:limbs){l.a=in(f,A.pt(l.a));l.b=in(f,A.pt(l.b));}float deep=0;int hits=0,fl=-1,fp=0;V at{};int by[8]{};
  for(V p:flo){float d=-9;int w=0;for(size_t i=0;i<limbs.size();i++){auto&l=limbs[i];V v=l.b-l.a;float t=std::max(0.f,std::min(1.f,dot(p-l.a,v)/std::max(1e-9f,dot(v,v)))),e=l.ra+(l.rb-l.ra)*t-len(p-l.a-v*t);if(e>d){d=e;w=int(i);}}if(d>.01f){hits++;by[limbs[w].part]++;if(d>deep){deep=d;fl=limbs[w].leg;fp=limbs[w].part;at=p;}}}
  // underside of shell and mouthparts against the tops below it
  Scene S;shell(S,A);size_t shellTris=S.tris.size();optics(S,A);const float reach=A.sip>.05f?1e9f:0;(void)reach;for(size_t i=0;i<S.tris.size();i++){auto&t=S.tris[i];if(i>=shellTris&&A.sip>.05f){V m=in(f,(t.a+t.b+t.c)/3.f),c=in(f,mouthPoint(A));if(m.y<c.y+.1f)continue;}V p=in(f,t.a),q=in(f,t.b),r=in(f,t.c);low.tri(p,q,r);high.tri(p,q,r);}
  float br=9,bf=9;V bat{};for(int i=0;i<Map::N*Map::N;i++){float l,h,y;if(!low.at(i,l))continue;high.at(i,h);if(rays.at(i,y)&&y<h)br=std::min(br,l-y);if(top.at(i,y)&&y<h&&l-y<bf){bf=l-y;bat={low.x0+(i%Map::N)*Map::C,y,low.z0+(i/Map::N)*Map::C};}}
  bat=in(A.b,f.pt(bat));
  float wing=9;if(A.deploy>.02f){Scene W;wings(W,A);Map wl(mid,-1);for(auto&t:W.tris)wl.tri(in(f,t.a),in(f,t.b),in(f,t.c));for(int i=0;i<Map::N*Map::N;i++){float l,y;if(!wl.at(i,l))continue;if(rays.at(i,y))wing=std::min(wing,l-y);if(top.at(i,y))wing=std::min(wing,l-y);}}
  printf("%-7.3f %+.3f leg %d %-10s  %4d deepest %.3f leg %d %-10s  %+.3f  %+.3f at body %.1f %.1f %.1f |",film,gap,leg,PART[part],hits,deep,fl,PART[fp],br,bf,bat.x,bat.y,bat.z);for(int k=2;k<8;k++)printf(" %d",by[k]);printf(" | wings %+.2f\n",wing);fflush(stdout);
  worstRay=std::min(worstRay,gap);worstBody=std::min({worstBody,br,bf});worstFlo=std::min(worstFlo,-deep);worstWing=std::min(worstWing,wing);bad+=gap<0||br<0||bf<0||wing<0||deep>.06f;}
 printf("worst: legs over rays %+.3f, florets in legs %+.3f, body %+.3f, wings %+.3f; %d frames need a look\n",worstRay,worstFlo,worstBody,worstWing,bad);return bad;
}
// Florets and grains against the drawn tongue: its skin is cut into 48 slices along mouth to tip, each with its own centre and radius. The cup that holds the drop is left out.
static int shaft(float a,float b,float step){
 int bad=0;float worst=9;for(float film=a;film<b+1e-4f;film+=step){Bloom B=heroBloom(film);B.lod=0;B.plant=false;B.dew=0;Actor A=heroPerch(film);if(getenv("NO_YIELD"))B.rods.clear();const Basis f=bloomFrame(B);Scene D,S;daisy(D,B);optics(S,A);
  const V m=in(f,mouthPoint(A)),e=in(f,tongue(A).tip),d=e-m;const float L=len(d);const V u=d/L;constexpr int K=48;V mid[K]{};float rad[K]{};int n[K]{};auto slice=[&](V p){return int(std::floor(dot(p-m,u)/L*K));};
  for(int pass=0;pass<2;pass++){for(auto&t:S.tris)for(V w:{t.a,t.b,t.c}){V p=in(f,w);int k=slice(p);if(k<4||k>=K||len(p-(m+u*dot(p-m,u)))>.45f)continue;if(!pass){mid[k]+=p;n[k]++;}else rad[k]=std::max(rad[k],len((p-mid[k])-u*dot(p-mid[k],u)));}if(!pass)for(int k=0;k<K;k++)if(n[k])mid[k]=mid[k]/float(n[k]);}
  float near=9;V at{};int in_=0;auto test=[&](V p,float r){int k=slice(p);if(k<4||k>=K||!n[k]||std::hypot(p.x-B.nectar.x,p.z-B.nectar.z)<.95f)return;V q=p-mid[k];float g=len(q-u*dot(q,u))-rad[k]-r;in_+=g<0;if(g<near){near=g;at=p;}};
  for(auto&t:D.tris)if(t.mat.kind==PETAL&&!ray(t.mat)){V p=in(f,t.a),q=in(f,t.b),r=in(f,t.c);test(p,0);test(q,0);test(r,0);test((p+q+r)/3.f,0);}for(auto&q:D.balls)if(q.mat.kind==POLLEN||q.mat.kind==PETAL)test(in(f,q.p),q.r);
  printf("%.3f shaft %.2f mm long, nearest floret or grain %+.3f mm, %d inside, %.2f from the drop\n",film,L,near,in_,std::hypot(at.x-B.nectar.x,at.z-B.nectar.z));fflush(stdout);worst=std::min(worst,near);bad+=near<0;}
 printf("worst %+.3f mm, %d frames with a hit\n",worst,bad);return bad;}
static int sip(){
 int bad=0;float first=0;bool was=false;for(int i=0;i<=int(6*120);i++){float film=50+i/120.f;if(film>=LIFTOFF)break;Bloom B=heroBloom(film);B.lod=2;B.dew=0; /* the drop is the same mesh at every lod */ B.plant=false;Actor A=heroPerch(film);const Basis f=bloomFrame(B);Scene D;Bloom q=B;q.rods.clear();q.press.clear();
  Tongue g=tongue(A);V tip=in(f,g.tip);
  // drawn liquid: only the NECTAR triangles
  static std::vector<Tri> none;daisy(D,q);float top=-9,near=9;V c=B.nectar;for(auto&t:D.tris){if(t.mat.kind!=NECTAR)continue;V p=in(f,t.a);if(p.y>c.y-.2f)near=std::min(near,len(p-tip));V a=p,b=in(f,t.b),e=in(f,t.c);float det=(b.x-a.x)*(e.z-a.z)-(e.x-a.x)*(b.z-a.z);if(std::fabs(det)<1e-12f)continue;float u=((tip.x-a.x)*(e.z-a.z)-(e.x-a.x)*(tip.z-a.z))/det,v=((b.x-a.x)*(tip.z-a.z)-(tip.x-a.x)*(b.z-a.z))/det;if(u<0||v<0||u+v>1)continue;top=std::max(top,a.y+(b.y-a.y)*u+(e.y-a.y)*v);}
  bool over=top>-8;float depth=over?top-tip.y:-near;bool wet=over&&depth>0;V off=tip-c;float side=std::hypot(off.x,off.z);
  float lap=(film-LAP_FROM)/LAP_PERIOD,ph=lap-std::floor(lap);bool want=lap>=0&&lap<LAPS&&ph>.03f&&ph<.485f;bool dry=lap<-.03f||(lap>=0&&ph>.56f&&ph<.97f)||lap>LAPS;
  if(wet!=was){printf("%.4f %s, %.3f mm from the axis of the drop\n",film,wet?"enters":"leaves",side);was=wet;if(wet&&!first)first=film;}
  if(want&&!wet){bad++;printf("%.4f MISS depth %.3f side %.3f\n",film,depth,side);}if(dry&&wet){bad++;printf("%.4f wet when it should be clear\n",film);}}
 printf("first touch %.4f (cue %.2f), %d wrong samples\n",first,LAP_FROM,bad);return bad;
}
static int flow(float a,float b,float hz){
 float turn=0,turnAt=0;Basis last;
 std::array<LegPose,6> L0;V body0{},v0{},head0{};float w0=0;bool held[6]{};V spot[6];float slip[6]{},jump=0,at=0,vmax=0,first=0,firstTouch=0;bool have=false,haveV=false;
 for(int i=0;i<=int((b-a)*hz+.5f);i++){float film=a+i/hz;Bloom B=heroBloom(film);Actor A=heroPerch(film);const Basis f=bloomFrame(B);auto L=legPose(A,bloomGround(B,A));
  for(int k=0;k<6;k++){V p=in(f,A.pt(L[k].toe));if(L[k].planted){if(!held[k]){held[k]=true;spot[k]=p;if(!firstTouch)firstTouch=film;printf("%.4f foot %d down\n",film,k);}slip[k]=std::max(slip[k],len(p-spot[k]));}else if(held[k]){held[k]=false;printf("%.4f foot %d up, slid %.4f while down\n",film,k,slip[k]);slip[k]=0;}}
  if(!first&&B.weight>1e-4f)first=film;
  V p=A.b.p;if(have){V v=(p-body0)*hz;vmax=std::max(vmax,len(v));if(haveV){float d=len(v-v0);if(d>jump){jump=d;at=film;}}v0=v;haveV=true;}body0=p;have=true;L0=L;w0=B.weight;if(i){float d=std::acos(std::min(1.f,dot(A.b.z,last.z)));if(d>turn){turn=d;turnAt=film;}}last=A.b;}
 for(int k=0;k<6;k++)if(held[k])printf("end foot %d down, slid %.4f\n",k,slip[k]);
 printf("first touch %.4f, flower moves %.4f; fastest body %.1f mm/s, largest change of speed in one step %.2f mm/s at %.4f\n",firstTouch,first,vmax,jump,at);printf("fastest turn of the body %.4f rad in one step at %.4f\n",turn,turnAt);(void)head0;(void)w0;(void)L0;return 0;
}
int main(int c,char**v){auto n=[&](int i,float d){return c>i?float(atof(v[i])):d;};if(c<2)return 2;if(!strcmp(v[1],"clear"))return clearance(n(2,44.4f),n(3,56),n(4,.1f))>0;if(!strcmp(v[1],"sip"))return sip()>0;if(!strcmp(v[1],"shaft"))return shaft(n(2,50.7f),n(3,54.5f),n(4,.2f))>0;return flow(n(2,44.2f),n(3,46.6f),n(4,240));}
