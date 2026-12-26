// The hero tree: old oak trunk, mossy branch, landing limb, crown and the free-hanging wild combs.
// Built once per process into one Frozen. Nothing here depends on time. WILD_DETAIL=.3 gives a light version for CPU tests.
#include "wildwood.hpp"
#include "tree_leaf.hpp"
#include "field_world.hpp"
#include <cstdio>
#include <functional>
#include <mutex>
namespace bee { namespace comb { __attribute__((weak)) void lobe(Scene&,const Sheet&,const std::function<Fill(int,int)>&,int); __attribute__((weak)) void lobeFineRim(Scene&,const Sheet&,const std::function<Fill(int,int)>&,int); } }
namespace bee { namespace {
using namespace meadow::kit; using wild::Knot;
constexpr V MOSS{.075f,.135f,.022f},MOSS_TIP{.17f,.25f,.045f},RIDGE{.150f,.137f,.117f},FURROW{.040f,.034f,.027f},GOLDEN{.56f,.34f,.125f},LICHEN{.31f,.36f,.26f},YOLK{.50f,.29f,.035f};
float unit(uint32_t h){return (h>>8)*5.9604645e-8f;}
float pn(float x,float y,int per,uint32_t s){int X=int(std::floor(x)),Y=int(std::floor(y));float a=x-X,b=y-Y;a=a*a*(3-2*a);b=b*b*(3-2*b);auto h=[&](int i,int j){int k=(X+i)%per;return unit(hash2(k<0?k+per:k,Y+j,s));};return lerp(lerp(h(0,0),h(1,0),a),lerp(h(0,1),h(1,1),a),b);} // noise that closes round a stem
struct Cell{float edge,f;uint32_t id;};
Cell cells(float x,float y,int per,uint32_t s){int X=int(std::floor(x)),Y=int(std::floor(y));float a=9,b=9;uint32_t id=0;for(int j=-1;j<2;j++)for(int i=-1;i<2;i++){int k=(X+i)%per;uint32_t h=hash2(k<0?k+per:k,Y+j,s),g=h*2654435761u;float dx=X+i+.14f+.72f*unit(h)-x,dy=Y+j+.10f+.80f*unit(g^g>>13)-y,d=std::sqrt(dx*dx+dy*dy);if(d<a)b=a,a=d,id=h;else if(d<b)b=d;}return {b-a,a,id};}

// ---- bark: long plates with deep furrows between them, cross cracks, fibres
struct Skin{int around=26;float cell=46,depth=6;uint32_t seed=1;float moss=0,lichen=.35f;}; // moss: -1 none .. +.5 everywhere on top
struct Relief{float h,ridge,tone,crack;};
Relief bark(const Skin&k,float s,float a){
 const int q=std::max(3,k.around/4);float y=s/k.cell,x=a*k.around;x+=2.0f*(pn(a*q,y*.55f,q,k.seed+3)-.5f)+.7f*(pn(a*k.around,y*2.1f,k.around,k.seed+4)-.5f);y+=1.1f*(pn(a*k.around,y*.4f,k.around,k.seed+5)-.5f);
 Cell c=cells(x,y,k.around,k.seed),d=cells(x*3,y*4.5f,k.around*3,k.seed+1);float ridge=smooth(.02f,.34f,c.edge),crack=smooth(0,.20f,d.edge),tone=unit(c.id*31u),f=pn(a*k.around*7,s*.55f,k.around*7,k.seed+2);
 return {k.depth*(ridge*(.76f+.24f*crack)-.55f+.20f*(tone-.5f)*ridge+.10f*(f-.5f)),ridge,tone,crack};}
struct Vtx{V p,n,c;float moss=0,h=0;int kind=BARK;float extra=0;Relief b{};float s=0,a=0;V o{};};
struct Path{std::vector<V> p,x,y,z;std::vector<float> r,s;int n()const{return int(p.size());}Basis at(int i)const{return {p[i],x[i],y[i],z[i]};}};
void frames(Path&P){const int n=P.n();P.x.resize(n);P.y.resize(n);P.z.resize(n);P.s.assign(n,0);for(int i=0;i<n;i++){P.z[i]=norm(P.p[std::min(n-1,i+1)]-P.p[std::max(0,i-1)]);V x=i?P.x[i-1]:meadow::kit::along(P.p[0],P.z[0]).x;P.x[i]=norm(x-P.z[i]*dot(x,P.z[i]));P.y[i]=cross(P.z[i],P.x[i]);if(i)P.s[i]=P.s[i-1]+len(P.p[i]-P.p[i-1]);}}
template<int N,class S> Path trace(const Knot(&k)[N],S step){Path P;for(float u=0;;){Knot a=wild::along(k,u);P.p.push_back(a.p);P.r.push_back(a.r);if(u>=N-1.001f)break;float g=len(wild::along(k,std::min(N-1.f,u+.01f)).p-a.p)*100;u=std::min(N-1.f,u+step(a.p)/std::max(1.f,g));}frames(P);return P;}
Path walk(V p,V d,float L,float r0,float r1,int n,Rng&r,float wander,V pull){Path P;d=norm(d);V w{r.n(),r.n(),r.n()};for(int i=0;i<=n;i++){float u=float(i)/n;P.p.push_back(p);P.r.push_back(lerp(r0,r1,std::pow(u,.85f)));w=w*.72f+V{r.n(),r.n(),r.n()}*.5f;d=norm(d+(w*wander+pull)*(1.f/n));p+=d*(L/n);}frames(P);return P;}

struct Out{Tris t;float q=1,leaf=1;bool tight=false;V tone{1,1,1};std::function<void(Tris&)> drain;void ease(){if(drain&&t.size()>400000)drain(t);}};                                  // q: detail, 1 = film
void moss1(Tris&T,V p,V n,float l,Rng&r,V tone){                 // one feathery shoot
 V d=norm(n+V{0,.45f,0}+V{r.n(),r.n(),r.n()}*.42f),x=norm(cross(d,std::fabs(d.y)<.8f?V{0,1,0}:V{1,0,0})),y=cross(d,x);Mat m=green(vary(tone,r,.25f),.55f,.5f);m.spec=.03f;hair(T,p-d*(.15f*l),p+d*l,.035f*l,m,false);
 const int N=6;float a0=r.f(0,TAU);for(int i=0;i<N;i++){float u=.22f+.78f*i/(N-1),a=a0+GOLD*i;V o=x*std::cos(a)+y*std::sin(a),b=p+d*(l*u);m.color=mix(tone,MOSS_TIP,.25f+.6f*u*r.f(.6f,1.1f));hair(T,b,b+(o*.75f+d*.65f)*(l*(.46f-.16f*u)),.055f*l,m,false);}}
void drip(Tris&T,V p,float l,Rng&r){V a=p,d{r.n()*.12f,-1,r.n()*.12f};int n=std::max(3,int(l/4));Mat m=green(vary(MOSS,r,.3f),.55f,.5f);for(int i=0;i<n;i++){V b=a+norm(d)*(l/n);d+=V{r.n(),0,r.n()}*.13f;m.color=mix(MOSS,MOSS_TIP,float(i)/n);hair(T,a,b,.28f,m);for(int k=0;k<3;k++){V o=norm(V{r.n(),-.5f,r.n()});hair(T,a,a+o*r.f(1.6f,3.4f),.24f,m,false);}a=b;}}
void beard(Tris&T,V p,V n,float l,int depth,Rng&r){Mat m=dull(vary({.36f,.41f,.29f},r,.2f),.85f);V e=p+norm(n+V{r.n(),r.n(),r.n()}*.35f)*l;hair(T,p,e,.05f*l+.12f,m);if(depth)for(int k=0;k<3;k++)beard(T,mix(p,e,r.f(.55f,1)),n+V{r.n(),r.n(),r.n()}*.7f,l*r.f(.45f,.7f),depth-1,r);} // branching lichen

// Skin over any set of sections. base(i,a,p,o): surface point and outward direction. paint(v): last word on relief, colour and kind; displacement is applied after it.
template<class B,class F> std::vector<Vtx> skin(Out&O,int n,int m,const std::vector<float>&s,const Skin&k,B base,F paint){
 std::vector<Vtx> g(size_t(n)*m);
 #pragma omp parallel for schedule(dynamic,8)
 for(int i=0;i<n;i++)for(int j=0;j<m;j++){Vtx&v=g[size_t(i)*m+j];v.a=float(j)/m;v.s=s[i];base(i,v.a,v.p,v.o);v.b=bark(k,v.s,v.a);const int q=std::max(4,k.around/3);
  float wet=.95f*(fbm(v.s/85+40,v.p.y*.012f+v.p.z*.012f+30,k.seed+20,3)-.5f)+.5f*(pn(v.a*q,v.s/22,q,k.seed+21)-.5f);v.moss=k.moss<=-1?0:smooth(.22f,.62f,v.o.y*.75f+k.moss+wet);Cell c=cells(v.a*k.around*1.4f,v.s/11,std::max(3,int(k.around*1.4f)),k.seed+22);
  v.h=lerp(v.b.h,std::max(v.b.h,0.f)*.5f+(1.6f+4.2f*(1-sat(c.f*1.25f))+1.2f*pn(v.a*q*9,v.s/3,q*9,k.seed+23))*std::min(1.f,k.depth/5),v.moss);
  v.c=mix(FURROW,RIDGE,v.b.ridge*(.55f+.45f*v.b.crack))*(.74f+.52f*v.b.tone);v.c=mix(v.c,V{.10f,.115f,.05f},.40f*smooth(-.2f,.8f,v.o.y+wet));v.kind=BARK;
  if(k.lichen>0&&v.moss<.4f){const int e=std::max(3,k.around/3);Cell l=cells(v.a*e+.25f*(pn(v.a*k.around*2,v.s/7,k.around*2,k.seed+30)-.5f),v.s/34+.2f*(noise(v.s/6,v.a*40,k.seed+31)-.5f),e,k.seed+32);float R=unit(l.id*7u);if(R<k.lichen&&v.b.ridge>.35f){float w=.16f+.26f*unit(l.id*13u),z=smooth(w,w*.86f,l.f);if(z>.02f){V t=unit(l.id*17u)<.16f?YOLK:LICHEN;v.c=mix(v.c,t*(.72f+.45f*smooth(.3f*w,w,l.f)+.25f*(noise(v.s*1.3f,v.a*k.around*9,k.seed+33)-.5f)),z);v.h+=.55f*z;if(z>.5f)v.kind=DIFFUSE;}}}
  if(v.moss>.5f)v.kind=POLLEN,v.extra=.12f,v.c=mix(MOSS*.55f,MOSS*1.15f,1-sat(c.f*1.2f));
  paint(v);v.p+=v.o*v.h;}
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n;i++)for(int j=0;j<m;j++){auto G=[&](int a,int b)->const V&{return g[size_t(std::min(n-1,std::max(0,a)))*m+(b+m)%m].p;};V d=G(i+1,j)-G(i-1,j),e=G(i,j+1)-G(i,j-1),q=cross(d,e);Vtx&v=g[size_t(i)*m+j];float l=len(q);v.n=l>1e-9f?q/l:v.o;if(dot(v.n,v.o)<0)v.n=-v.n;}
 const size_t at=O.t.size();O.t.resize(at+size_t(n-1)*m*2);
 #pragma omp parallel for schedule(static)
 for(int i=0;i<n-1;i++)for(int j=0;j<m;j++){const Vtx&a=g[size_t(i)*m+j],&b=g[size_t(i)*m+(j+1)%m],&c=g[size_t(i+1)*m+j],&d=g[size_t(i+1)*m+(j+1)%m];auto put=[&](size_t w,const Vtx&x,const Vtx&y,const Vtx&z){Mat t;t.color=(x.c+y.c+z.c)/3;t.kind=y.kind;t.extra=y.extra;t.rough=y.kind==POLLEN?.9f:y.kind==WOOD?.55f:.84f;t.spec=.035f;O.t[w]={x.p,y.p,z.p,x.n,y.n,z.n,t};};size_t w=at+(size_t(i)*m+j)*2;put(w,a,b,d);put(w+1,a,d,c);}
 return g;}
float heading(V d){return std::fabs(d.y)>.8f?10.f:std::atan2(d.z,d.x);}
// Living moss on the skin: every (mm between shoots) at p, 0 = none
template<class E> void plant(Out&O,const std::vector<Vtx>&g,int m,uint32_t seed,E every,float size){Rng r(seed);const int n=int(g.size()/m);for(int i=0;i+1<n;i++,O.ease())for(int j=0;j<m;j++){const Vtx&v=g[size_t(i)*m+j];if(v.moss<.42f)continue;float e=every(v.p);if(e<=0)continue;e/=std::sqrt(O.q);float A=len(cross(g[size_t(i+1)*m+j].p-v.p,g[size_t(i)*m+(j+1)%m].p-v.p))/(e*e);for(;A>0;A-=1)if(A>=1||r.p(A)){V q=v.p+(g[size_t(i+1)*m+j].p-v.p)*r.f()+(g[size_t(i)*m+(j+1)%m].p-v.p)*r.f();float l=size*r.f(.5f,1.35f)*(.35f+.95f*noise(q.x*.045f+60,q.z*.045f+q.y*.03f+60,seed+3))*(.6f+.4f*v.moss)*std::max(1.f,e/2.4f);moss1(O.t,q,v.n,l,r,mix(MOSS,MOSS_TIP,.15f+.35f*noise(q.x*.03f+50,q.z*.03f+50,seed)));}}}
template<class F> std::vector<Vtx> stem(Out&O,const Path&P,int m,const Skin&k,F paint){m=std::max(6,int(m*std::min(1.f,O.q)));return skin(O,P.n(),m,P.s,k,[&](int i,float a,V&p,V&o){o=P.x[i]*std::cos(TAU*a)+P.y[i]*std::sin(TAU*a);p=P.p[i]+o*P.r[i];},[&](Vtx&v){if(v.kind==BARK)v.extra=k.seed?0:0;paint(v);});}

// Torn end: long fibres of golden heartwood round a dark ring. f.z = outwards
void torn(Out&O,const Basis&f,float r,Rng&g,float reach){
 const int A=int(56*std::sqrt(O.q))+8,R=9;std::vector<V> p((R+1)*A);std::vector<V> c(p.size());uint32_t s=g.next()&4095;
 for(int i=0;i<=R;i++)for(int j=0;j<A;j++){float u=float(i)/R,a=TAU*j/A,x=std::cos(a)*u*r,y=std::sin(a)*u*r;float h=noise(x*.42f+60,y*.42f+60,s),k=noise(x*1.6f+60,y*1.6f+60,s+1);p[i*A+j]=f.pt({x*1.01f,y*1.01f,u>.97f?-1.5f:reach*(.62f*h*h+.30f*k*k+.10f*std::sin(x*.25f+s)-.08f)});c[i*A+j]=mix(GOLDEN*(.70f+.65f*k),V{.16f,.10f,.055f},smooth(.80f,.98f,u));}
 Mat m;m.kind=WOOD;m.rough=.62f;m.extra=heading(f.z);for(int i=0;i<R;i++)for(int j=0;j<A;j++){int a=i*A+j,b=i*A+(j+1)%A;auto put=[&](int x,int y,int z){V n=cross(p[y]-p[x],p[z]-p[x]);if(dot(n,n)<1e-12f)return;n=norm(n);if(dot(n,f.z)<0)n=-n;m.color=(c[x]+c[y]+c[z])/3;O.t.push_back({p[x],p[y],p[z],n,n,n,m});};put(a,b,b+A);put(a,b+A,a+A);}
 for(int i=0,N=int(90*O.q)+20;i<N;i++){float a=g.f(0,TAU),u=std::sqrt(g.f())*.95f,l=reach*g.f(.4f,1.5f)*(1-.4f*u),w=r*g.f(.018f,.06f);V o=f.pt({std::cos(a)*u*r,std::sin(a)*u*r,-2});V d=norm(f.z+V{g.n(),g.n(),g.n()}*.07f),x=norm(cross(d,f.x*std::sin(a)+f.y*std::cos(a)+f.z*.01f)),y=cross(d,x);m.color=vary(mix(GOLDEN,V{.66f,.46f,.22f},g.f()),g,.2f);V q[4]={o+x*w,o+y*(w*.45f),o-x*w,o-y*(w*.45f)},e=o+d*l;for(int k=0;k<4;k++){V n=norm(cross(q[(k+1)&3]-q[k],e-q[k]));if(dot(n,q[k]+q[(k+1)&3]-o*2.f)<0)n=-n;O.t.push_back({q[k],q[(k+1)&3],e,n,n,n,m});}}}

// ---- leaves and twigs. Space kept free: round the combs, the lens corridor in front, the way out to the east
bool open(const Out&O,V p){const float f=std::max(0.f,p.z-60);if(std::fabs(p.x)<(O.tight?212:285)+.42f*f&&p.y>-90-.1f*f&&p.y<385+.24f*f&&p.z>-250&&p.z<2600)return true;return p.x>150&&p.x<430&&std::fabs(p.y-265)<85&&std::fabs(p.z+45)<90;}
// Leaf detail goes where the lens comes close: nearest point of shots 3, 4, 9 and the start of 5
int fineness(const Out&O,V p,float l){if(O.q<.9f)return 4;static const std::vector<V> eye=[]{std::vector<V> e{{12,38,95},{-14,8,40}};for(float t=0;t<=5;t+=.12f)e.push_back(yard::eye(4,t));for(float t=0;t<=3;t+=.25f)e.push_back(yard::eye(5,t));for(float t=1;t<=8;t+=.12f)e.push_back(yard::eye(9,t));return e;}();float d=1e9f;for(V q:eye)d=std::min(d,dot(q-p,q-p));float px=935*l/std::max(40.f,std::sqrt(d));return px>180?0:px>85?1:px>60?2:px>24?3:4;} // about 60, 1000, 1200, 13000 and 5500 leaves
// tender: 0 = full-grown and leathery, 1 = just unfolded
void oak(Out&O,V p,V d,V up,float l,float tender,Rng&twigs){
 Rng r(1+uint32_t(twigs.f()*16777216.f)); // its own stream: changing how a leaf is made never moves the tree
 O.ease(); V e=p+norm(d)*l;l*=O.leaf;if(open(O,p)||open(O,e)||open(O,mix(p,e,.5f)))return;foliage::Blade L;L.fine=fineness(O,p,l);L.len=l;L.width=r.f(.46f,.70f);L.petiole=l*r.f(.05f,.10f);L.lobes=tender>.5f?r.p(.4f)?3:4:r.p(.18f)?3:r.p(.55f)?4:r.p(.8f)?5:6;L.cleft=r.f(.30f,.58f);L.belly=r.f(.36f,.58f);L.spread=r.f(.56f,.76f);
 L.age=sat((1-tender)*r.f(.35f,1.05f));L.bend=lerp(r.f(.10f,.85f),r.f(-.5f,.3f),tender);L.sway=r.f(-.28f,.28f);L.twist=r.f(-.5f,.5f);L.fold=lerp(r.f(.05f,.24f),r.f(.22f,.50f),tender);L.droop=lerp(r.f(.04f,.34f),-.10f,tender);L.ruffle=r.f(.12f,.34f);L.roll=r.f(.25f,.95f);L.pucker=lerp(r.f(.003f,.009f),.010f,tender);L.bites=r.p(.11f*(1-tender))?1+int(r.f(0,2.99f)):0;
 // mostly deep forest green, some blue-green, some fresh, one in twelve turning. Each twig has its own lean, each leaf its own on top; the shader adds about 17% more
 const float k=r.f();V c=k<.46f?mix(V{.030f,.078f,.021f},V{.047f,.106f,.025f},r.f()):k<.62f?mix(V{.030f,.080f,.034f},V{.046f,.104f,.043f},r.f()):k<.92f?mix(V{.056f,.124f,.028f},V{.086f,.160f,.034f},r.f()):mix(V{.125f,.160f,.038f},V{.170f,.150f,.042f},r.f());
 L.color=vary(mix(mulv(c,O.tone),r.p(.18f)?V{.185f,.150f,.062f}:mix(V{.100f,.190f,.045f},V{.145f,.215f,.055f},r.f()),tender),r,.15f);L.gold=k>.92f?r.f(.4f,.8f):r.f(0,.24f);L.uneven=r.f(.25f,.95f);if(L.fine>1)L.bites=0;else if(L.bites==0&&r.p(.09f))L.chewed=r.f(.5f,1.f);
 L.share=lerp(r.f(.24f,.33f),r.f(.36f,.44f),tender);L.rough=lerp(r.f(.33f,.44f),.50f,tender);blade(O.t,facing(p,d,norm(up+V{r.n(),r.n(),r.n()}*.30f)),L,r);}
void bud(Out&O,V p,V d,float l,Rng&r){if(open(O,p)||O.q<.9f)return;Mat m=dull(vary({.21f,.115f,.050f},r,.25f),.5f);for(int i=0;i<4;i++){V z=norm(d+V{r.n(),r.n(),r.n()}*(i?.35f:.05f));float s=l*(i?r.f(.45f,.7f):1.f);grain(O.t,meadow::kit::along(p+z*(s*.7f),z),s,s*.42f,s*.42f,m,4,7);}} // cluster of scaly buds at a shoot tip
void twig(Out&O,V p,V d,float L,float r0,int depth,float leafs,bool near,Rng&r){
 if(open(O,p))return;{const float b=r.f(.84f,1.20f),h=r.f(-.08f,.08f);O.tone={b*(1+h),b,b*(1-h)};}const int n=near?18:7;Path P=walk(p,d,L,r0,std::max(.9f,r0*.42f),n,r,near?1.15f:.75f,V{0,.28f,0});for(int i=2;i<n;i+=3)P.r[i]*=1.16f;int N=0;while(N<=n&&!open(O,P.p[N]))N++;if(N<2)return;
 Mat m;m.kind=BARK;m.rough=.8f;m.extra=heading(d);V c=mix(V{.13f,.095f,.06f},RIDGE*.9f,r.f());tube(O.t,P.p.data(),N,near?8:4,[&](float u){float x=u*(N-1);int i=std::min(N-2,int(x));return lerp(P.r[i],P.r[i+1],x-i)*(1+.10f*std::sin(x*5));},[&](float u,float a){return c*(.85f+.3f*noise(u*9+7,a+7,11));},m);
 if(depth>0){int k=2+int(r.f(0,2.3f));for(int i=0;i<k;i++){int q=std::min(N-1,1+int((.25f+.7f*(i+r.f())/k)*(n-1)));V o=norm(P.x[q]*r.n()+P.y[q]*r.n());twig(O,P.p[q],P.z[q]*.75f+o*.8f+V{0,.1f,0},L*r.f(.48f,.75f),P.r[q]*.72f,depth-1,leafs,near,r);}}
 if(N<=n)return;auto put=[&](V at,V z,V side,float s,float tender){V o=norm(z*.55f+side*.95f+V{0,lerp(-r.f(0,.42f),.25f,tender),0});V up=norm(V{0,1,0}-o*o.y+V{.01f,0,0});oak(O,at,o,up,s,tender,r);};
 int along=int((3+2*(depth==0))*leafs+r.f());for(int i=0;i<along;i++){float u=.35f+.6f*(i+r.f(.2f,.8f))/along;int q=std::min(n-1,int(u*n));float a=GOLD*i*1.3f+r.f(0,1);put(P.p[q],P.z[q],P.x[q]*std::cos(a)+P.y[q]*std::sin(a),r.f(56,104),r.f(0,.25f));}
 // full-grown leaves in a loose whorl under the tip, two or three soft ones above them, then the buds
 int tip=int(5*leafs+r.f());float a0=r.f(0,TAU);for(int i=0;i<tip;i++){float a=a0+TAU*i/tip+r.f(-.3f,.3f);put(P.p[n]-P.z[n]*r.f(0,9),P.z[n],P.x[n]*std::cos(a)+P.y[n]*std::sin(a),r.f(66,114),r.f(0,.35f));}
 int soft=1+int(r.f(0,2.2f));for(int i=0;i<soft;i++){float a=a0+1+TAU*i/soft+r.f(-.4f,.4f);put(P.p[n],P.z[n]*1.6f,(P.x[n]*std::cos(a)+P.y[n]*std::sin(a))*.7f,r.f(24,52),r.f(.65f,1));}bud(O,P.p[n],P.z[n],std::max(1.6f,2.6f*O.leaf),r);}
void spray(Out&O,V p,V d,float L,float r0,int depth,float leafs,bool near,uint32_t seed){Rng r(seed);twig(O,p,d,L,r0,depth,leafs,near,r);O.tone={1,1,1};}
void bough(Out&O,V p,V d,float L,float r0,float r1,V pull,uint32_t seed,int sprays,float leafs){Rng r(seed);const int n=std::max(12,int(L/(5/std::sqrt(O.q))));Path P=walk(p,d,L,r0,r1,n,r,.9f,pull);Skin k;k.around=std::max(9,int(r0*.38f));k.cell=12+r0*.55f;k.depth=1+r0*.055f;k.seed=seed;k.moss=.02f;const float h=heading(d);
 auto g=stem(O,P,int(26+r0*.75f),k,[&](Vtx&v){if(v.kind==BARK)v.extra=h;});plant(O,g,int(g.size()/P.n()),seed+5,[](V){return 9.f;},9);
 for(int i=0;i<sprays;i++){float u=.22f+.78f*(i+r.f(.1f,.9f))/sprays;int q=std::min(n,int(u*n));float a=r.f(0,TAU);V o=P.x[q]*std::cos(a)+P.y[q]*std::sin(a);twig(O,P.p[q],P.z[q]*.7f+o+V{0,.25f,0},r.f(150,330)*(1.15f-.4f*u),std::max(2.5f,P.r[q]*.30f),2,leafs,false,r);}
 twig(O,P.p[n],P.z[n],260,r1,2,leafs,false,r);}
// Ivy that climbs along a stem
void ivy(Out&O,const Path&P,int i0,int i1,float a0,float turns,uint32_t seed,float gap){Rng r(seed);std::vector<V> c;std::vector<V> n;float a=a0;for(int i=i0;i<i1;i+=std::max(1,int(6/std::max(.5f,len(P.p[std::min(P.n()-1,i0+1)]-P.p[i0]))))){float u=float(i-i0)/(i1-i0);a=a0+TAU*turns*u+.5f*std::sin(P.s[i]*.021f+seed);V o=P.x[i]*std::cos(a)+P.y[i]*std::sin(a);c.push_back(P.p[i]+o*(P.r[i]+4));n.push_back(o);}
 if(c.size()<4)return;Mat m;m.kind=BARK;m.rough=.8f;tube(O.t,c.data(),int(c.size()),6,[](float u){return lerp(3.4f,1.2f,u);},[](float,float){return V{.14f,.10f,.065f};},m);float d=0;int side=1;
 for(size_t i=1;i+1<c.size();i++){d+=len(c[i]-c[i-1]);if(d<gap)continue;d=0;side=-side;V z=norm(c[i+1]-c[i-1]),x=cross(n[i],z)*float(side);V q=c[i]+(n[i]*.9f+x*.7f)*r.f(8,16);if(open(O,q))continue;hair(O.t,c[i],q,.7f,green({.16f,.14f,.05f},.5f,.2f));foliage::Blade L;L.heart=true;L.lobes=2;L.point=r.f(.60f,.90f);L.cleft=r.f(.26f,.44f);L.spread=.85f;L.foot=.26f;L.belly=.16f;L.len=r.f(24,46);L.width=r.f(.92f,1.12f);L.petiole=0;L.bend=r.f(.1f,.6f);L.twist=r.f(-.3f,.3f);L.fold=r.f(.05f,.16f);L.droop=r.f(.05f,.25f);L.pucker=.007f;L.ruffle=.16f;L.roll=.35f;L.age=r.f(0,.5f);L.color=r.p(.22f)?vary({.095f,.150f,.040f},r,.2f):vary({.036f,.078f,.021f},r,.28f);L.rough=r.f(.26f,.36f);L.share=.20f;L.fine=fineness(O,q,L.len);blade(O.t,facing(q,x*.8f+V{0,-.7f,0}+z*r.f(-.4f,.4f),n[i]+V{0,.25f,0}),L,r);}}

// ---- parts of the tree
float trunkR(float y){return y<0?230+100*std::pow(sat(-y/340),1.6f):230-70*smooth(0,2200,y)-85*smooth(1900,3700,y);}
void trunk(Out&O){
 static const float ROOT[7]={.25f,1.05f,1.95f,2.75f,3.75f,4.7f,5.6f};Path P;const float st=5.5f/std::sqrt(O.q);for(float y=-400;y<3700;y+=st){P.p.push_back({-1500+36*std::sin(y*.0013f)+.02f*std::max(0.f,y),y,-700+30*std::sin(y*.0017f+1)});P.r.push_back(trunkR(y));}frames(P);
 Skin k;k.around=44;k.cell=150;k.depth=19;k.seed=71;k.moss=-.05f;k.lichen=.30f;auto g=stem(O,P,300,k,[&](Vtx&v){
  float th=std::atan2(v.o.z,v.o.x),low=smooth(330,-330,v.p.y),f=0;for(float t:ROOT)f=std::max(f,std::exp(-5.5f*(1-std::cos(th-t))));v.h+=low*(150*f-30)+14*(fbm(th*1.4f+20,v.p.y*.0032f+9,5)-.5f);
  float wet=smooth(420,-320,v.p.y)*.9f+.6f*(fbm(th*3+30,v.p.y*.008f+20,8,3)-.5f)+.25f*sat(-v.o.z);float M=smooth(.42f,.70f,wet);if(M>v.moss){v.moss=M;if(M>.5f){v.kind=POLLEN;v.extra=.12f;v.c=mix(MOSS*.5f,MOSS*1.1f,v.b.ridge);v.h+=3;}}if(v.kind==BARK)v.extra=10;});
 plant(O,g,int(g.size()/P.n()),72,[](V){return 11.f;},14);
 for(int i=0;i<7;i++){Rng r(80+i);float a=ROOT[i];V d{std::cos(a),0,std::sin(a)};Knot K[5];for(int q=0;q<5;q++){float u=q/4.f;V s=V{-d.z,0,d.x}*(r.n()*60*u);K[q]={V{-1512,0,-690}+d*(190+590*u)+s+V{0,lerp(-215,-392,std::pow(u,.62f)),0},lerp(105,22,std::pow(u,.7f))};}
  Path R=trace(K,[&](V){return 5.f/std::sqrt(O.q);});Skin e;e.around=16;e.cell=90;e.depth=8;e.seed=90+i;e.moss=.22f;const float h=heading(d);auto G=stem(O,R,90,e,[&](Vtx&v){v.h+=16*(fbm(v.s/90+9,v.a*5+3,91+i,3)-.5f);if(v.kind==BARK)v.extra=h;});plant(O,G,int(G.size()/R.n()),190+i,[](V){return 9.f;},13);}
 ivy(O,P,int(120/st),int(2500/st),.9f,1.2f,31,30);ivy(O,P,int(100/st),int(1900/st),2.2f,-.8f,32,32);}
Path branch(Out&O){
 const float q=1/std::sqrt(O.q);Path P=trace(wild::BRANCH,[&](V p){return q*lerp(1.35f,3.4f,smooth(300,620,std::fabs(p.x)));});Skin k;k.around=30;k.cell=52;k.depth=6.2f;k.seed=11;k.moss=.07f;k.lichen=.42f;
 struct Knob{V p;float r,h;};static const Knob KN[]={{{-420,395,-160},34,16},{{300,520,-60},30,15},{{-60,468,-90},26,10},{{610,560,40},30,14},{{-820,330,-330},46,20}};
 const float R0=P.r[0];auto g=stem(O,P,330,k,[&](Vtx&v){
  const V p=v.p;for(auto&K:KN){V d=p-K.p;float l=len(d)/K.r;v.h+=K.h*std::exp(-l*l)*(1+.25f*std::sin(l*9));}v.h+=26*smooth(260,0,v.s)+0*R0;if(std::fabs(p.x)>230)v.h+=9*(fbm(v.s/120+7,v.a*3+4,13,3)-.5f)*smooth(230,420,std::fabs(p.x));
  const bool under=std::fabs(p.x)<275&&v.o.y<-.25f;if(under&&v.moss>0){v.moss*=smooth(-.25f,.0f,v.o.y+.25f);}
  // where the combs hang, the bees have varnished the bark
  float glue=0;for(int c=0;c<wild::COMB_N;c++){const Basis b=wild::hang(c);V d=p-b.p;float x=dot(d,b.x),z=dot(d,b.z)+.5f*comb::THICK,e=wild::outline(c,{x,wild::topLine(c,x)-12,0});glue=std::max(glue,smooth(-16,6,e)*smooth(34,10,std::fabs(z)));}
  glue*=smooth(-.05f,-.4f,v.o.y);if(glue>.02f){v.c=mix(v.c,mix(V{.13f,.052f,.016f},V{.27f,.125f,.035f},v.b.ridge),.85f*glue);v.moss*=1-glue;v.h=mix(V{v.h,0,0},V{std::max(v.h,-1.2f),0,0},glue).x;if(glue>.5f)v.kind=DIFFUSE;}
  if(v.kind==BARK){float u=wild::atX(wild::BRANCH,p.x);v.extra=heading(norm(wild::along(wild::BRANCH,u+.02f).p-wild::along(wild::BRANCH,u).p));}});
 const int m=int(g.size()/P.n());plant(O,g,m,41,[](V p){float d=std::fabs(p.x);return d<330?2.5f:d<700?4.f:7.f;},8.5f);
 Rng r(43);for(size_t i=0;i<g.size();i++){const Vtx&v=g[i];float d=std::fabs(v.p.x);if(v.moss>.30f&&v.o.y<.30f&&v.o.y>-.30f&&r.p(d<300?.012f*(1/O.q):.03f))drip(O.t,v.p,d<290&&v.p.z>-60?r.f(6,15):r.f(12,52),r);if(v.moss<.1f&&v.b.ridge>.9f&&v.o.y>-.3f&&d<900&&r.p(.0011f/O.q))beard(O.t,v.p,v.n+V{0,.2f,0},r.f(5,11),2,r);}
 return P;}
void limb(Out&O){
 struct Part{float a,b,step,dense;int m;};static const Part PT[]={{-1380,-129,0,0,170},{-131,-45,.42f,.30f,300},{-46,46,.21f,.62f,430},{45,356,.55f,.15f,190}};
 struct Knob{float x,a,r,h;};static const Knob KN[]={{84,.06f,11,6.5f},{-93,.02f,14,8},{137,.27f,10,5.5f},{58,.80f,12,6},{-52,.93f,9,4},{205,.40f,8,3.5f},{-210,.15f,17,9},{-345,.33f,20,10}};
 for(int part=0;part<4;part++){const Part&T=PT[part];std::vector<float> X;const float q=1/std::sqrt(O.q);for(float x=T.a;x<T.b;)X.push_back(x),x+=q*(part?T.step:lerp(1.0f,2.6f,smooth(-140,-420,x)));X.push_back(T.b);
  std::vector<float> s;for(float x:X)s.push_back(x+2000);const int m=std::max(24,int(T.m*std::min(1.f,O.q)));Skin k;k.around=14;k.cell=27;k.depth=3.0f;k.seed=21;k.moss=-.04f;k.lichen=.5f;
  auto g=skin(O,int(X.size()),m,s,k,[&](int i,float&a,V&p,V&o){a-=T.dense*std::sin(TAU*(a-.25f))/TAU;const float x=X[i];Knot c=wild::along(wild::LIMB,wild::atX(wild::LIMB,x));float w=wild::treadAt(x),hw=c.r*(1+.36f*w),co=std::cos(TAU*a),si=std::sin(TAU*a),n=si>0?2+3.5f*w:2+.5f*w;const float ro=std::pow(std::pow(std::fabs(co),n)+std::pow(std::fabs(si),n),-1/n),dz=hw*ro*co,dy=c.r*ro*si;p={x,c.p.y+dy,c.p.z+dz};if(si>0&&x>-600&&x<170){float t=wild::lip(x,c.p.z+dz*.9995f);if(t>-9e3f)p.y=lerp(p.y,t,smooth(.45f,.72f,dy/c.r));} // lip() is steep at the flanks: use it only for the top
   o=norm(V{0,std::copysign(std::pow(std::fabs(dy/c.r)+1e-4f,n-1)/c.r,si),std::copysign(std::pow(std::fabs(dz/hw)+1e-4f,n-1)/hw,co)});},[&](Vtx&v){
   const float x=v.p.x,ax=std::fabs(x),thin=smooth(130,300,x),top=smooth(.0f,.5f,v.o.y);if(thin>0){v.h*=1-.78f*thin;v.moss*=1-.6f*thin;}
   v.h+=2.6f*(1-.7f*thin)*(fbm(x*.021f+30,v.a*4+9,28,3)-.5f)*(1-top);
   float eye=0;for(auto&K:KN){float R=wild::along(wild::LIMB,wild::atX(wild::LIMB,x)).r,da=v.a-K.a;da-=std::round(da);float u=(x-K.x)/K.r,w=da*TAU*R/K.r,l=std::sqrt(u*u+w*w);if(l>2.6f)continue;v.h+=K.h*(std::exp(-l*l*1.1f)-.85f*std::exp(-l*l*9))+.35f*std::sin(l*13)*std::exp(-l*l);eye=std::max(eye,smooth(.42f,.18f,l));}
   if(eye>0)v.c=mix(v.c,V{.05f,.033f,.02f},.8f*eye);
   // where the bees land and walk (|x| to 80): the same bark, worn level. Furrows stay dark but only a third of a millimetre deep, so every foot finds wood
   const float worn=smooth(118,94,ax+26*(noise(x*.06f+30,v.p.z*.09f+30,24)-.5f))*smooth(.10f,.45f,v.o.y);
   if(worn>0&&part){const float fib=pn(v.a*170,x*.55f+90,170,25),fine=pn(v.a*430,x*1.7f+90,430,26),plate=smooth(.06f,.50f,v.b.ridge);const float wa=.9f*(noise(x*.10f+60,v.a*40+9,31)-.5f);Cell c2=cells(v.a*52+wa,x*.105f+.35f*(noise(x*.3f+20,v.a*60+5,32)-.5f),52,27);const float cr=smooth(.01f,.05f+.12f*noise(x*.16f+70,v.a*30+7,33),c2.edge),t2=unit(c2.id*11u);
     const float h=-.008f-.26f*(1-plate)-.10f*(1-cr)*plate-.035f*(1-fib)-.030f*(1-fine)-.030f*t2;v.h=lerp(v.h,h,worn);v.moss*=1-worn;
     V c=mix(FURROW*.75f,mix(V{.060f,.055f,.048f},V{.168f,.156f,.137f},.06f+.30f*t2+.20f*v.b.tone+.44f*fib),plate*(.35f+.65f*cr))*(.66f+.62f*fine);c=mix(c,V{.17f,.088f,.034f},.35f*plate*cr*smooth(44,10,ax)*smooth(.45f,.80f,noise(x*.13f+20,v.p.z*.17f+20,29)));v.c=mix(v.c,c,worn);if(worn>.35f)v.kind=BARK;}
   if(ax<170&&v.o.y>0){const Knot c=wild::along(wild::LIMB,wild::atX(wild::LIMB,x));v.h=std::min(v.h,-.01f+smooth(88,120,ax)*2.2f+9*(1-smooth(.12f,.74f,(v.p.y-c.p.y)/c.r)));} // nothing rises above the lip, and the bark swells out gradually below the shoulder
   if(v.kind==BARK){V d=wild::along(wild::LIMB,wild::atX(wild::LIMB,x)+.02f).p-wild::along(wild::LIMB,wild::atX(wild::LIMB,x)).p;v.extra=heading(norm(d));}});
  plant(O,g,m,51+part,[](V p){return p.x>-280?2.3f:4.f;},part?4.2f:7.f);Rng r(53+part);if(part!=2)for(auto&v:g){float ax=std::fabs(v.p.x);if(v.b.ridge>.85f&&v.moss<.2f&&ax>62&&ax<700&&(ax>150||v.o.y<.2f)&&r.p((part?.0010f:.0014f)/O.q))beard(O.t,v.p,v.n,ax<130?r.f(2.5f,5):r.f(4,9),2,r);if(!part&&v.moss>.3f&&std::fabs(v.o.y)<.3f&&r.p(.012f/O.q))drip(O.t,v.p,r.f(8,34),r);}}
 // it lives on: small young leaves on the thin end and on two side shoots
 O.tight=true;O.leaf=.46f;auto from=[&](float x){return wild::along(wild::LIMB,wild::atX(wild::LIMB,x));};{Knot e=wild::LIMB[wild::LIMB_N-1];spray(O,e.p-V{4,3,1},{.75f,.62f,.25f},120,3.1f,2,1.1f,true,57);e=from(292);spray(O,e.p,{.7f,-.25f,.65f},85,2.6f,1,1.1f,true,58);e=from(246);spray(O,e.p,{.45f,.6f,-.65f},90,2.8f,1,1.2f,true,59);}O.tight=false;O.leaf=1;}
// A fold of old wax behind the landing place, seen in shot 11 only: it would fill the lens at the end of shot 9
void fold(Tris&T){const int N=110,M=14;std::vector<V> p((N+1)*M),n(p.size());for(int i=0;i<=N;i++){float u=2.f*i/N-1,x=21*u,z=18.6f+1.3f*std::sin(x*.17f)+.5f*std::sin(x*.6f),R=std::sqrt(std::max(.004f,1-u*u)),h=2.3f*R*(.62f+.55f*noise(x*.22f+20,3,61)),w=2.5f*R*(.75f+.4f*noise(x*.3f+20,9,62));for(int j=0;j<M;j++){float a=TAU*j/M,Z=z+w*std::cos(a),y=std::sin(a);p[i*M+j]={x,wild::lip(x,Z)+(y>0?h*y:.9f*y),Z};n[i*M+j]=norm(V{u*.3f,std::sin(a)/std::max(.2f,h),std::cos(a)/std::max(.2f,w)});}}
 Mat m;m.kind=WAX;m.rough=.38f;m.extra=.8f;for(int i=0;i<N;i++)for(int j=0;j<M;j++){int a=i*M+j,b=i*M+(j+1)%M;m.color=mix(V{.62f,.36f,.10f},V{.38f,.17f,.045f},noise(i*.13f+5,j*.5f+5,63));T.push_back({p[a],p[b],p[b+M],n[a],n[b],n[b+M],m});T.push_back({p[a],p[b+M],p[a+M],n[a],n[b+M],n[a+M],m});}}

// ---- wax
// Local y where the front or the rear face of comb k meets the bark
float faceTop(int k,float x,bool rear){V p=wild::hang(k).pt({x,0,(rear?-comb::THICK:0.f)+wild::bow(x,-20)});float y=wild::under(p.x,p.z);return y>9e3f?wild::topLine(k,x):y-wild::COMBS[k].o.y;}
// Deep in the gap between two combs, or on the far side of the last one: nobody sees these cells, so they get the cheapest filling
bool buried(int k,V p,bool rear){const int o=rear?k+1:k-1;if(o<0)return false;if(o>=wild::COMB_N)return wild::outline(k,p)>30;const Basis a=wild::hang(k),b=wild::hang(o);V d=a.pt(p)-b.p;V q{dot(d,b.x),d.y,0};return q.y<wild::topLine(o,q.x)&&wild::outline(o,q)>44;}
void combs(Scene&S,int mask,float q,bool rears,bool fineRim=false){
 for(int k=0;k<wild::COMB_N;k++){if(!(mask>>k&1))continue;const wild::Comb&C=wild::COMBS[k];comb::Sheet a;a.b=wild::hang(k);a.seed=C.seed;a.i0=-int(C.w*.75f/comb::PITCH);a.i1=-a.i0;a.j0=-int((C.h+24)/comb::ROW);a.j1=int(60/comb::ROW);a.bow=[](float x,float y){return wild::bow(x,y);};a.inside=[k](V p){return wild::outline(k,p);};
  auto what=[k,C](V p,int seed,bool rear){float top=wild::topLine(k,p.x);if(p.y>faceTop(k,p.x,rear)+3)return comb::NONE;float in=wild::outline(k,p);if(in<0)return comb::NONE;if(in<11)return comb::EMPTY;if(buried(k,p,rear))return comb::BROOD;auto f=comb::wild({p.x,p.y-top,0},C.w*1.12f,C.h*1.04f,seed);return f==comb::NONE?comb::EMPTY:f;};
  a.fill=[what,C](int i,int j){return what(comb::centre(i,j),C.seed,false);};a.lod=[k,q,a](int i,int j){V p=a.b.pt(comb::centre(i,j));if(q>.9f&&k==0)return std::fabs(p.x-2)<46&&p.y<78?1:2;return buried(k,comb::centre(i,j),false)?4:q>.9f&&k==1?2:3;};
  auto back=[what,C](int i,int j){V p=comb::centre(i,j);p.x=-p.x;return what(p,C.seed+100,true);};
  if(fineRim&&k==0&&rears&&comb::lobeFineRim)comb::lobeFineRim(S,a,back,3);else if(comb::lobe&&rears)comb::lobe(S,a,back,3);else{comb::sheet(S,a);if(rears){comb::Sheet b=a;b.b={a.b.pt({0,0,-comb::THICK}),-a.b.x,a.b.y,-a.b.z};b.fill=back;b.lod=[](int,int){return 3;};b.seed=C.seed+100;b.bow=[](float x,float y){return -wild::bow(-x,y);};b.inside=[k](V p){return wild::outline(k,{-p.x,p.y,0});};comb::sheet(S,b);}}}}
// Wax and propolis that spread from the comb onto the bark, on both faces: low in most places, with pillars and drips, fading out at every free edge
void roots(Out&O,int mask){
 for(int k=0;k<wild::COMB_N;k++){if(!(mask>>k&1))continue;const Basis b=wild::hang(k);const float st=1.1f/std::sqrt(O.q);constexpr int R=9;const uint32_t s=300+k;
  for(int f=0;f<2;f++){std::vector<V> p,c;std::vector<char> on;int n=0;for(float x=-270;x<270;x+=st,n++){float t=faceTop(k,x,f),in=wild::outline(k,{x,t-7,0}),fade=smooth(0,13,in);on.push_back(in>.3f);
     const float a=noise(x*.052f+40,f*9+3,s),d=noise(x*.13f+40,f*9+3,s+1),e=noise(x*.47f+40,f*9+7,s+3),drop=(.5f+9*a*a*a+9*std::pow(d,3.5f)+2.5f*e*e)*fade,B=wild::bow(x,t-8);float flare=(2.5f+9*a*a+2.5f*d*d)*(.3f+.7f*fade);
     // where the branch curves away the bark climbs fast: the wax follows it up a few mm, no more, or every bulge becomes a spike
     {auto rise=[&](float q){V w=b.pt({x,0,(f?-comb::THICK-.10f:.10f)+B+(f?-q:q)});float y=wild::under(w.x,w.z);return y>9e3f?99.f:y-b.p.y-t;};const float lim=3.f+5*a;if(rise(flare)>lim){float lo=0,hi=flare;for(int i=0;i<12;i++){float m=.5f*(lo+hi);(rise(m)>lim?hi:lo)=m;}flare=lo;}}
     for(int i=0;i<=R;i++){float u=float(i)/R,z=(f?-comb::THICK-.10f:.10f)+B+(f?-1:1)*(flare*u*u+.9f*std::sin(PI*u)*(e+.2f));V w=b.pt({x,0,z});float y=wild::under(w.x,w.z);if(y>9e3f)y=b.p.y+t;y+=2.2f-b.p.y;float Y=lerp(std::min(y-2,t-1-drop),y,std::pow(u,.70f))+.5f*(noise(x*.5f+9,u*6+f*20,s+4)-.5f);p.push_back(b.pt({x,Y,z+.5f*(noise(x*.35f+30,u*5+f*20,s+5)-.5f)*u}));c.push_back(mix(V{.60f,.36f,.10f},V{.13f,.047f,.015f},smooth(.10f,.72f,u+.55f*(noise(x*.16f+20,u*3+5,s+6)-.5f))));}}
   Mat m;m.kind=WAX;m.rough=.46f;m.extra=-1;m.spec=.04f;auto N=[&](int i,int j){auto P=[&](int a,int d)->V&{return p[size_t(std::min(n-1,std::max(0,a)))*(R+1)+std::min(R,std::max(0,d))];};V q=norm(cross(P(i+1,j)-P(i-1,j),P(i,j+1)-P(i,j-1)));return dot(q,b.z)*(f?-1:1)<0?-q:q;};
   for(int i=0;i+1<n;i++){if(!on[i]||!on[i+1])continue;for(int j=0;j<R;j++){size_t A=size_t(i)*(R+1)+j,D=A+R+1;m.color=(c[A]+c[D+1])*.5f;O.t.push_back({p[A],p[D],p[D+1],N(i,j),N(i+1,j),N(i+1,j+1),m});O.t.push_back({p[A],p[D+1],p[A+1],N(i,j),N(i+1,j+1),N(i,j+1),m});}}}}}

void grow(Out&O,int mask){
 trunk(O);Path B=branch(O);limb(O);roots(O,mask);
 auto at=[&](float x){int i=0;while(i+1<B.n()&&B.p[i].x<x)i++;return i;};
 // side shoots of the main branch, kept to the flanks of the comb
 struct Shoot{float x;V d;float L,r;int depth;float leafs;};static const Shoot SH[]={{-1010,{-.1f,.9f,.6f},330,11,2,1},{-840,{.3f,.3f,1},360,12,2,1},{-700,{.2f,1,-.2f},300,10,2,.8f},{-560,{-.25f,-.45f,.9f},300,9,2,1},{-470,{-.2f,.8f,.7f},280,9,2,1},{-395,{-.5f,.1f,1},230,7,2,.9f},{-330,{-.2f,1,-.5f},260,8,2,.8f},{-190,{-.15f,1,.25f},170,6,1,.9f},{-20,{.25f,1,-.6f},200,6,1,.8f},{140,{.3f,1,.35f},190,6,1,.9f},{255,{.35f,.9f,-.5f},260,8,2,.8f},{370,{.35f,.35f,1},260,9,2,1},{455,{.5f,-.55f,.75f},270,8,2,1},{540,{.2f,1,.5f},300,10,2,1},{655,{.6f,-.5f,.35f},280,9,2,1},{740,{-.2f,.9f,.7f},300,9,2,1},{860,{.7f,-.1f,.7f},300,9,2,1},{980,{.1f,1,-.5f},300,8,2,1},{1090,{.8f,-.2f,.5f},300,8,2,1},{1210,{.2f,.8f,.8f},300,7,2,1},{1330,{.9f,.1f,-.4f},280,7,2,1},{1440,{.7f,.8f,.3f},260,6,2,1},{-520,{-.25f,-.75f,.5f},230,8,2,1.1f}};
 int c=0;for(auto&s:SH){int i=at(s.x);V d=norm(s.d);V o=norm(d-B.z[i]*(dot(d,B.z[i])*.8f));spray(O,B.p[i]+o*(B.r[i]*.8f),d,s.L,s.r,s.depth,s.leafs,s.x>-700&&s.x<800,500+c++);}
 {int e=B.n()-1;spray(O,B.p[e],B.z[e],420,18,3,1,false,540);}
 // two dead stubs with torn golden wood
 {Rng r(61);for(float x:{318.f,-640.f}){int i=at(x);V d=norm(x>0?V{.45f,.62f,.75f}:V{-.2f,.5f,.95f}),p=B.p[i]+d*(B.r[i]*.7f);Path P=walk(p,d,x>0?88:120,x>0?17:22,x>0?12:16,int(60*std::sqrt(O.q))+8,r,.25f,{});Skin k;k.around=11;k.cell=26;k.depth=2.4f;k.seed=62;k.moss=-.05f;const float h=heading(d);auto g=stem(O,P,110,k,[&](Vtx&v){if(v.kind==BARK)v.extra=h;v.h+=9*smooth(26,0,v.s);});plant(O,g,int(g.size()/P.n()),63,[](V){return 3.f;},6);torn(O,P.at(P.n()-1),P.r.back(),r,24);}}
 // twiglets on the landing limb, well to the sides
 for(float x:{-520.f,-400.f,-315.f}){Knot k=wild::along(wild::LIMB,wild::atX(wild::LIMB,x));Rng r(uint32_t(700-x));twig(O,k.p+V{0,k.r*.6f,k.r*.5f},{-.35f,.45f,.9f},r.f(110,170),3.6f,1,.8f,true,r);}
 {const float st=1.35f/std::sqrt(O.q);(void)st;ivy(O,B,at(-1180),at(-330),2.4f,1.3f,33,26);ivy(O,B,at(420),at(1000),1.2f,.9f,34,30);}
 // upper boughs and crown
 struct Bough{float y,az,el,L,r0;int sprays;};static const Bough BO[]={{820,.35f,.30f,1250,58,15},{1150,-.55f,.18f,1300,60,15},{1350,.95f,.25f,1150,52,14},{1650,.10f,.22f,1700,72,20},{1900,2.6f,.30f,1000,55,12},{2050,-.25f,.28f,1800,70,20},{2300,.65f,.30f,1500,60,17},{2550,3.9f,.35f,900,50,10},{2700,.15f,.40f,1700,62,18},{2950,-.8f,.45f,1100,48,12}};
 c=0;for(auto&b:BO){V p{-1500+36*std::sin(b.y*.0013f)+.02f*b.y,b.y,-700+30*std::sin(b.y*.0017f+1)};V d{std::cos(b.az)*std::cos(b.el),std::sin(b.el),std::sin(b.az)*std::cos(b.el)};bough(O,p+d*(trunkR(b.y)*.6f),d,b.L,b.r0,11,{0,b.y<1700?.15f:-.15f,.12f},600+c++,int(b.sprays*std::min(1.f,.35f+.65f*O.q)),.85f);}
}
struct Set{std::shared_ptr<Frozen> f;std::vector<Tri> clear;std::vector<Ball> balls;std::vector<Strand> strands;};
Set build(float q,int mask,bool rears,bool fineRim=false){Out O;O.q=q;Scene S;combs(S,mask,q,rears,fineRim);size_t w=S.tris.size();grow(O,mask);Set r;r.f=std::make_shared<Frozen>();r.f->tris=std::move(O.t);r.f->tris.reserve(r.f->tris.size()+w);const Basis h=wild::hang(0);for(auto t:S.tris){if(t.mat.kind==NECTAR&&(q<.9f||dot(t.a-h.p,h.z)<-.5f*comb::THICK))t.mat.kind=WAX,t.mat.extra=-1,t.mat.rough=.07f,t.mat.color={.40f,.19f,.035f};(opaqueKind(t.mat.kind)?r.f->tris:r.clear).push_back(t);} // far nectar: glossy amber is enough and stays in the fixed set
 r.balls=std::move(S.balls);r.strands=std::move(S.strands);
 std::fprintf(stderr,"wildwood: %.2fM triangles (%.2fM wax), %zu clear, %zu balls, %zu strands\n",r.f->tris.size()*1e-6,w*1e-6,r.clear.size(),r.balls.size(),r.strands.size());return r;}
}
void wildwood(Scene&s,int shot,float){
 static std::mutex mu;static std::shared_ptr<const Set> kept;static bool keptFine=false;std::shared_ptr<const Set> set;{std::lock_guard<std::mutex> l(mu);const bool fine=shot==3||shot==4||shot==9;if(!kept||keptFine!=fine){kept.reset();keptFine=fine; // finer front border for the close outdoor shots; every other shot keeps the tree as it was
  const char*e=std::getenv("WILD_DETAIL");float q=e?std::min(1.f,std::max(.05f,float(std::atof(e)))):1.f;kept=std::make_shared<const Set>(build(q,15,true,fine));}set=kept;}
 s.fixed.push_back(set->f);s.tris.insert(s.tris.end(),set->clear.begin(),set->clear.end());s.balls.insert(s.balls.end(),set->balls.begin(),set->balls.end());s.strands.insert(s.strands.end(),set->strands.begin(),set->strands.end());if(shot==11)fold(s.tris);}
void wildwoodInto(Scene&s,int,V o,int mask){
 Set b=build(.22f,mask,false);auto add=[&](std::vector<Tri>&T){for(auto&t:T){t.a-=o;t.b-=o;t.c-=o;s.tris.push_back(t);}};s.tris.reserve(s.tris.size()+b.f->tris.size()+b.clear.size());add(b.f->tris);add(b.clear);for(auto&q:b.balls)q.p-=o,s.balls.push_back(q);for(auto&q:b.strands)q.p0-=o,q.p1-=o,q.p2-=o,q.p3-=o,s.strands.push_back(q);}
}
