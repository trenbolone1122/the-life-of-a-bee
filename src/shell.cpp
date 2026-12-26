// Worker body: head capsule, thorax, six abdominal segments, neck, waist and all body hair.
// Everything is sculpted once per level of detail in rest pose, then carried rigidly by its body part, so nothing swims.
#include "shell.hpp"
#include <mutex>
namespace bee {
namespace {
using namespace form;
constexpr float PI=3.14159265f;
enum Part:uint8_t{THORAX=0,HEAD=1,SEG=2}; // SEG..SEG+5 = abdominal segments 2..7
struct RTri{V a,b,c,na,nb,nc;Mat m;uint8_t pa,pb,pc,plate;float t,phi;}; // plate 0 none, 1 tergite, 2 sternite, 3 hidden or membrane
struct Hair{Strand s;uint8_t part;float key,wear;};
struct Rest{std::vector<RTri> tris;std::vector<Hair> hairs;};

// ---- repeatable random numbers and noise
inline uint32_t mixu(uint32_t x){x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;return x^x>>16;}
struct Rng{uint32_t s;explicit Rng(uint32_t k):s(mixu(k*2654435761u+91u)){} float operator()(){s=s*1664525u+1013904223u;return (mixu(s)>>8)*(1.f/16777216.f);} float sym(){return 2*(*this)()-1;}
 float gauss(){float a=0;for(int i=0;i<4;i++)a+=(*this)();return (a-2)*1.732f;}
 V ball(){for(;;){V v{sym(),sym(),sym()};if(dot(v,v)<=1)return v;}}};
inline float cell(int x,int y,int z,int k=0){return (mixu(uint32_t(x)*73856093u^uint32_t(y)*19349663u^uint32_t(z)*83492791u^uint32_t(k)*2971215073u)>>8)*(1.f/16777216.f);}
float noise(V p,int k=0){int x=int(std::floor(p.x)),y=int(std::floor(p.y)),z=int(std::floor(p.z));float u=p.x-x,v=p.y-y,w=p.z-z;u=u*u*u*(u*(u*6-15)+10);v=v*v*v*(v*(v*6-15)+10);w=w*w*w*(w*(w*6-15)+10);
 auto L=[](float a,float b,float f){return a+(b-a)*f;};
 auto c=[&](int i,int j,int l){return cell(x+i,y+j,z+l,k);};
 return 2*L(L(L(c(0,0,0),c(1,0,0),u),L(c(0,1,0),c(1,1,0),u),v),L(L(c(0,0,1),c(1,0,1),u),L(c(0,1,1),c(1,1,1),u),v),w)-1;}
float fbm(V p,int o,int k=0){float a=0,g=.55f;for(int i=0;i<o;i++){a+=g*noise(p,k+i);p=V{p.y*2.03f+7.1f,p.z*2.03f-3.7f,p.x*2.03f+1.9f};g*=.5f;}return a;}
// nearest scattered point; returns distance
float scatter(V p,V&q,int k){int x=int(std::floor(p.x)),y=int(std::floor(p.y)),z=int(std::floor(p.z));float best=9;for(int i=-1;i<2;i++)for(int j=-1;j<2;j++)for(int l=-1;l<2;l++){
 V c{x+i+.1f+.8f*cell(x+i,y+j,z+l,k),y+j+.1f+.8f*cell(x+i,y+j,z+l,k+1),z+l+.1f+.8f*cell(x+i,y+j,z+l,k+2)};float d=len(c-p);if(d<best){best=d;q=c;}}return best;}
// height of the fine sculpture on hard cuticle: shallow pits and a soft leathery grain
float relief(V p,float pits){V q;float d=scatter(p*(1/.105f),q,40);return -.0056f*pits*bell(d,.27f)+.0011f*noise(p*(1/.060f),50)+.0030f*noise(p*(1/.17f),51);}
V roughen(V p,V n,float amount,float pits){if(amount<=0)return n;const float e=.012f;V g{relief(p+V{e,0,0},pits)-relief(p-V{e,0,0},pits),relief(p+V{0,e,0},pits)-relief(p-V{0,e,0},pits),relief(p+V{0,0,e},pits)-relief(p-V{0,0,e},pits)};
 g=g*(amount/(2*e));g-=n*dot(g,n);return norm(n-g);}
inline V tangent(V v,V n){return v-n*dot(v,n);}
constexpr float GRAIN=-.22f; // CHITIN extra below 0: slight dome per triangle, fine relief that moves with the body
inline Mat chitin(V c,float rough,float clear=GRAIN){return {c,rough,CHITIN,.045f,clear};}

// ---- closed forms: a cube grid pushed onto the surface from outside
template<class F,class C>void skin(Rest&R,uint8_t part,const F&f,V o,V r,int N,float swell,float amount,float pits,float eps,const C&paint){
 const int W=N+1;std::vector<V> P(size_t(6)*W*W),Q(P.size());
 #pragma omp parallel for schedule(dynamic,4)
 for(int k=0;k<6*W;k++){int s=k/W,j=k%W;for(int i=0;i<W;i++){
  float ju=i&&i<N&&j&&j<N?.56f*(cell(i,j,s,150)-.5f):0,jv=i&&i<N&&j&&j<N?.56f*(cell(i,j,s,151)-.5f):0;float u=std::tan((2.f*(i+ju)/N-1)*PI/4),v=std::tan((2.f*(j+jv)/N-1)*PI/4);V d=s==0?V{1,v,-u}:s==1?V{-1,v,u}:s==2?V{u,1,-v}:s==3?V{u,-1,v}:s==4?V{u,v,1}:V{-u,v,-1};
  d=norm(d);d=norm({d.x*r.x,d.y*r.y,d.z*r.z});V p=o,n=d;
  if(!hit(f,o+d*3.2f,-d,3.2f,p,n)){p=o;n=d;}else{n=slope(f,p,eps);n=roughen(p,n,amount,pits);p+=n*swell;}
  P[size_t(k)*W+i]=p;Q[size_t(k)*W+i]=n;}}
 for(int s=0;s<6;s++)for(int j=0;j<N;j++)for(int i=0;i<N;i++){size_t a=(size_t(s)*W+j)*W+i,b=a+1,c=a+W,d=c+1;
  auto put=[&](size_t x,size_t y,size_t z){Mat t=paint((P[x]+P[y]+P[z])*(1/3.f),norm(Q[x]+Q[y]+Q[z]));R.tris.push_back({P[x],P[y],P[z],Q[x],Q[y],Q[z],t,part,part,part,0,0,0});};
  if(len(P[a]-P[d])<len(P[b]-P[c])){put(a,b,d);put(a,d,c);}else{put(a,b,c);put(b,d,c);}}
}
struct Vert{V p;uint8_t part;};
// open sheet from a grid of points; normals point away from `axis(i)`; paint(i,j,point,normal) and tag(tri,i,j) fill the rest
template<class C,class G>void sheet(Rest&R,int nu,int nv,const std::vector<Vert>&g,bool flip,float amount,float pits,const C&paint,const G&tag){ // paint gets fractional grid coordinates
 std::vector<V> n(g.size());auto at=[&](int i,int j)->const V&{return g[size_t(std::min(nu,std::max(0,i)))*(nv+1)+std::min(nv,std::max(0,j))].p;};
 for(int i=0;i<=nu;i++)for(int j=0;j<=nv;j++){V a=at(i+1,j)-at(i-1,j),b=at(i,j+1)-at(i,j-1),k=norm(cross(a,b));if(flip)k=-k;n[size_t(i)*(nv+1)+j]=roughen(at(i,j),k,amount,pits);}
 for(int i=0;i<nu;i++)for(int j=0;j<nv;j++){size_t a=size_t(i)*(nv+1)+j,b=a+1,c=a+nv+1,d=c+1;
  auto put=[&](size_t x,size_t y,size_t z){auto row=[&](size_t e){return float(e/(nv+1));};auto col=[&](size_t e){return float(e%(nv+1));};Mat t=paint((row(x)+row(y)+row(z))/3,(col(x)+col(y)+col(z))/3,(g[x].p+g[y].p+g[z].p)*(1/3.f),norm(n[x]+n[y]+n[z]));RTri q{g[x].p,g[y].p,g[z].p,n[x],n[y],n[z],t,g[x].part,g[y].part,g[z].part,0,0,0};tag(q,i,j);R.tris.push_back(q);};
  if(flip){put(a,b,d);put(a,d,c);}else{put(a,d,b);put(a,c,d);}}
}

// ---- cuticle colour
const V INK{.0135f,.0095f,.0068f},UMBER{.046f,.023f,.011f},AMBER{.200f,.104f,.038f},HONEY{.275f,.160f,.066f},TAN{.27f,.170f,.085f};
const V GOLD{.69f,.445f,.150f},OCHRE{.57f,.315f,.082f},CREAM{.77f,.595f,.325f},BROWN{.150f,.078f,.030f},BLACK{.030f,.020f,.013f};
Mat headPaint(V p,V n){float g=fbm(p*2.6f,3,3),f=fbm(p*19,2,8);V c=mix(INK,UMBER,sat(.12f+.35f*g));
 if(p.z>.2f){float k=clypeus(p.x,p.y);c=mix(c,UMBER*1.3f,.55f*smooth(-.86f,-1.16f,p.y)*smooth(.05f,-.05f,k));}
 c=mix(c,UMBER*1.7f,.65f*smooth(.62f,.78f,std::fabs(p.x))*smooth(-.75f,-1.12f,p.y));              // cheek next to the jaw
 float rim=eyeCoord(p).x>-.4f?bell(eyeRing(p)-1.02f,.13f):0;c=mix(c,UMBER*.8f,.2f*rim);
 c=c*(1+.28f*f);float under=smooth(-.45f,-.85f,n.y)*smooth(-1.0f,-1.15f,p.y);c=mix(c,INK*.6f,under);
 return chitin(c,std::min(.55f,std::max(.28f,.37f+.10f*g+.09f*f+.12f*under+.13f*rim)));}
Mat thoraxPaint(V p,V n){float g=fbm(p*2.2f,3,13),f=fbm(p*17,2,18),ax=std::fabs(p.x);float dull=0;V c=mix(INK,UMBER,sat(.10f+.40f*g));
 c=mix(c,UMBER*1.9f,.55f*smooth(-.9f,-1.2f,p.z)*smooth(.85f,1.1f,p.y));                             // scutellum rim
 c=mix(c,UMBER*1.8f,.60f*smooth(.36f,.10f,len(V{ax,p.y,p.z}-V{1.30f,.62f,1.0f})));
 for(auto&k:coxa){float r=len(V{ax,p.y,p.z}-k.p)/k.r;c=mix(c,UMBER*1.4f,.6f*bell(r-1.05f,.30f));}
 for(V h:{wingFore,wingHind}){float r=len(V{ax,p.y,p.z}-h);c=mix(c,UMBER*1.1f,.8f*smooth(.26f,.08f,r));dull=std::max(dull,smooth(.62f,.25f,r));}
 (void)n;return chitin(c*(1+.25f*f),std::min(.62f,std::max(.30f,.43f+.09f*g+.08f*f+.16f*dull)));}
constexpr float SEAM[7]={0,3.50f,4.62f,5.72f,6.72f,7.72f,10.f}; // rear edges of segments 2..7 in ring units
// hair and bands share this: 0 amber front of a plate .. 1 dark rear
float band(int s,float t,float phi){ // ragged edge: broad waves, small teeth and a width that changes around the body
 float u=(t-SEAM[s])/(SEAM[s+1]-SEAM[s]),af=std::fabs(phi),side=smooth(1.0f,2.0f,af),k=float(s)*7.3f;static const float at[6]={.74f,.50f,.37f,.20f,-.3f,-.5f};
 V q{std::sin(phi)*3.1f,std::cos(phi)*3.1f,k};float e=at[s]+(.10f+.04f*s)*side-(s<4?.075f*bell(phi+.05f*(s-1),.34f):0)+.095f*noise(q*.55f,60)+.050f*noise(q*1.7f,61);
 if(s==1)e+=.05f*bell(phi+.35f,.2f)-.12f*bell(phi-.62f,.17f)*(1+.4f*noise(q*4,64)); // this bee's own marking, left of the midline
 float w=.085f+.075f*(.5f+.5f*noise(q*.8f,62));V m{q.x,q.y,u*5+k};return smooth(e-w,e+w*.8f,u+.050f*noise(m*1.8f,63)+.040f*noise(m*4.3f,65)+.022f*noise(m*9.f,67));}
Mat tergitePaint(int s,float t,float phi,V p){float d=band(s,t,phi),g=fbm(p*2.1f,3,23),f=fbm(p*13,2,28),u=(t-SEAM[s])/(SEAM[s+1]-SEAM[s]),af=std::fabs(phi);
 static const float amber[6]={1,.92f,.74f,.46f,.10f,.05f};V light=mix(UMBER*1.7f,mix(AMBER,HONEY,sat(.30f+.9f*g+.30f*smooth(1,2,af))),amber[s]*(1-.22f*sat(.4f+1.4f*fbm(p*5.5f,2,25))));
 float rim=smooth(SEAM[s+1]-.085f,SEAM[s+1]-.01f,t);V dark=mix(INK,UMBER,sat(.16f+.45f*g+.20f*smooth(1.2f,2.f,af)));if(s==5)dark=mix(dark,UMBER*1.5f,smooth(8.8f,9.7f,t));
 if(s==0)light=mix(light,UMBER*1.2f,.70f*smooth(1.25f,.5f,t));
 light=light*(1-.30f*smooth(.10f,.0f,u)*(s>0));                                                      // stained where it slides under the plate before
 V c=mix(light,dark,d);c=mix(c,mix(UMBER*2.6f,AMBER*.8f,.5f+.5f*noise(p*2.7f,29)),(.34f+.2f*noise(p*4,30))*rim)*(1+.22f*f);
 Mat m=chitin(c,std::min(.64f,std::max(.42f,.510f+.09f*g+.10f*f-.03f*d)),[&]{float q=.20f*(1-d)*amber[s];return q>.03f?q:GRAIN;}());m.spec=.036f;return m;}
Mat sternitePaint(int s,float u,float x,V p){float g=fbm(p*2.6f,3,33),f=fbm(p*15,2,38);V c=mix(TAN,AMBER,sat(.30f+.5f*g));float dark=.12f+.13f*s;if(s>=4)dark+=.18f;
 c=mix(c,UMBER,sat(dark+.35f*smooth(.62f,.95f,u)+.25f*smooth(.55f,1,std::fabs(x))-.10f));return chitin(c*(1+.15f*f),std::min(.5f,.36f+.07f*g+.06f*f),.24f*(1-.6f*dark));}

// ---- abdomen
inline float seat(int s,float t){ // height over the outline: each plate slides out from under the last, swells, dips behind and ends in a lip
 float u=(t-SEAM[s])/(SEAM[s+1]-SEAM[s]);static const float swell[6]={.040f,.052f,.050f,.046f,.040f,.026f};float o=-.010f+swell[s]*smooth(.02f,.42f,u)-(s<5?.030f*smooth(.66f,.83f,u)-.016f*smooth(.90f,.985f,u):0);
 if(s)o-=.050f*(1-smooth(-.04f,.30f,u))+.030f*(1-smooth(-.32f,-.02f,u));else o-=.020f*smooth(.9f,.2f,t);return o;}
inline float dent(int s,float t,float phi){ // uneven, hand-made surface: broad hollows, a shallow side crease, folds along the rear band
 float u=(t-SEAM[s])/(SEAM[s+1]-SEAM[s]),af=std::fabs(phi);V q=gasterAt(t,phi);return .021f*fbm(q*1.15f,2,70)+.0075f*fbm(q*3.6f,2,72)-.020f*bell(af-1.28f-.05f*s,.16f)*smooth(.05f,.3f,u)*smooth(1.f,.7f,u)+.0035f*noise({phi*17,u*3,float(s)*5},76)*smooth(.70f,.92f,u);}
void plates(Rest&R,int tu,int tv,int su,int sv,float amount){
 for(int s=0;s<6;s++){ // back plates
  const float t0=s?SEAM[s]-.40f:0.f,t1=s==5?9.93f:SEAM[s+1],wide=s==0?2.02f:s==5?2.18f:2.10f;const int nu=tu+3,edge=2,nv=(tv*(s<3?100:s==3?88:s==4?72:54)/100)+2*edge;std::vector<Vert> g(size_t(nu+1)*(nv+1));
  auto along=[&](int i,float&t,float&o){if(i<=tu){float f=float(i)/tu;t=t0+(t1-t0)*f;o=seat(s,t);}else{static const float dt[3]={.006f,-.05f,-.20f},dn[3]={-.016f,-.030f,-.042f};t=t1+dt[i-tu-1];o=seat(s,t1)+dn[i-tu-1];}};
  auto margin=[&](float phi){return s<5?.055f*std::cos(phi*1.5f)-.10f*smooth(1.55f,2.08f,std::fabs(phi))+.030f*noise({phi*1.6f,s*9.1f,0},77)+.010f*noise({phi*7,s*9.1f,4},78):0.f;};
  auto across=[&](int j,float&phi,float&o){float e=wide;o=0;int m=nv-2*edge;if(j<edge){phi=-e+.05f*(edge-1-j);o=-.018f*(edge-j);}else if(j>nv-edge){int k=j-(nv-edge);phi=e-.05f*(k-1);o=-.018f*k;}else phi=-e+2*e*(j-edge)/m;};
  for(int i=0;i<=nu;i++)for(int j=0;j<=nv;j++){float t,o,phi,q;along(i,t,o);across(j,phi,q);if(i&&i<tu-1&&j>edge&&j<nv-edge){t+=.5f*(t1-t0)/tu*(cell(i,j,s,152)-.5f)*(tu>8);phi+=1.f*wide/(nv-2*edge)*(cell(i,j,s,153)-.5f)*(tu>8);o=seat(s,t);}float bow=margin(phi)*smooth(t0,t1,t);V p=gasterAt(t+bow,phi,o+q+dent(s,t,phi));g[size_t(i)*(nv+1)+j]={p,uint8_t(SEG+s)};}
  sheet(R,nu,nv,g,true,amount,.75f,[&](float i,float j,V p,V){float t=t0+(t1-t0)*std::min(1.f,i/tu),phi=std::min(wide,std::max(-wide,-wide+2*wide*(j-edge)/(nv-2*edge)));return tergitePaint(s,t,phi,p);},
   [&](RTri&k,int i,int j){float t,o,phi,q;along(std::min(i,tu),t,o);across(j,phi,q);k.t=t;k.phi=phi;k.plate=i>=tu||j<edge||j>=nv-edge||(s&&t<SEAM[s]-.02f)?3:1;});
 }
 for(int s=0;s<6;s++){ // belly plates, tucked inside the back plates
  const float t0=s?SEAM[s]-.42f:.9f,t1=s==5?9.86f:SEAM[s+1]-.04f,half=PI-1.93f;const int nu=su+2,nv=std::max(4,sv*(s<3?100:s==3?88:s==4?72:54)/100);std::vector<Vert> g(size_t(nu+1)*(nv+1));
  auto pose=[&](int i,int j,float&t,float&x,float&o){x=2.f*j/nv-1;float f=std::min(1.f,float(i)/su);float rear=t1+(s<5?.10f*(x*x-.35f):0);t=t0+(rear-t0)*f;o=-.052f+(s?-.052f*(1-smooth(SEAM[s]-.1f,SEAM[s]+.45f,t)):0)+.030f*smooth(.1f,.6f,f)-.016f*smooth(.72f,.88f,f)+.014f*smooth(.9f,1,f);if(i>su){t+=i==su+1?.004f:-.10f;o-=i==su+1?.012f:.028f;}};
  for(int i=0;i<=nu;i++)for(int j=0;j<=nv;j++){float t,x,o;pose(i,j,t,x,o);V p=gasterAt(t,PI-x*half,o+.020f*fbm(gasterAt(t,PI-x*half)*1.6f,2,74));g[size_t(i)*(nv+1)+j]={p,uint8_t(SEG+s)};}
  sheet(R,nu,nv,g,false,amount,.5f,[&](float i,float j,V p,V){return sternitePaint(s,std::min(1.f,i/su),2*j/nv-1,p);},
   [&](RTri&k,int i,int j){float t,x,o;pose(std::min(i,su),j,t,x,o);k.t=t;k.phi=PI-x*half;k.plate=i>=su||(s&&t<SEAM[s]-.04f)||std::fabs(x)>.93f?3:2;});
 }
 // soft lining between the plates, shared by neighbouring segments
 const int mu=std::max(12,tu*2),mv=std::max(10,tv/4);std::vector<Vert> g(size_t(mu+1)*(mv+1));
 for(int i=0;i<=mu;i++)for(int j=0;j<=mv;j++){float t=.05f+9.9f*i/mu;int s=0;while(s<5&&t>SEAM[s+1]-.2f)s++;g[size_t(i)*(mv+1)+j]={gasterAt(t,2*PI*j/mv-PI,-std::min(.150f,.04f+ring(t).half*.14f)),uint8_t(SEG+s)};}
 sheet(R,mu,mv,g,true,0,0,[&](float,float,V p,V){return chitin(mix(UMBER,TAN,.30f+.2f*noise(p*3,80)),.45f,.3f);},[&](RTri&k,int,int){k.plate=3;});
 // closing cap at the sting
 V tip=gasterAt(10,0)*.5f+gasterAt(10,PI)*.5f+V{0,0,.03f};const int m=std::max(8,tv/8);for(int j=0;j<m;j++){V a=gasterAt(9.95f,2*PI*j/m,-.012f),b=gasterAt(9.95f,2*PI*(j+1)/m,-.012f),n{0,-.3f,-.95f};R.tris.push_back({a,tip,b,n,n,n,chitin(INK,.5f),SEG+5,SEG+5,SEG+5,3,0,0});}
}
void tegulae(Rest&R,int n){for(int s=-1;s<2;s+=2){ // small domed shields over the forewing roots
 V z=norm(V{-.10f*s,-.10f,1}),y=norm(tangent(V{.78f*s,.62f,0},z)),x=cross(y,z);const int nu=n,nv=2*n;std::vector<Vert> g(size_t(nu+1)*(nv+1));V c{tegula.x*s-.05f*s,tegula.y-.04f,tegula.z};
 for(int i=0;i<=nu;i++)for(int j=0;j<=nv;j++){float a=PI*.62f*i/nu,b=2*PI*j/nv,r=std::sin(a);V q=x*(r*std::cos(b)*.155f*(1+.12f*std::sin(b)))+z*(r*std::sin(b)*.215f)+y*(std::cos(a)*.075f+.012f*bell(a-1.45f,.16f));V p=c+q;g[size_t(i)*(nv+1)+j]={p+norm(q)*.004f*noise(p*9,90),THORAX};}
 sheet(R,nu,nv,g,dot(cross(x,z),y)>0,.6f,.6f,[&](float i,float,V p,V){return chitin(mix(UMBER*.9f,AMBER*.42f,sat(.15f+.6f*i/nu+.4f*noise(p*6,91))),.38f+.05f*noise(p*20,92),.08f);},[&](RTri&k,int,int){k.plate=3;});}}

// ---- hair
struct Style{float rho=0,length=.3f,radius=.0042f,lift=.6f,curl=.35f;V flow{0,0,-1},tint{.6f,.4f,.16f};float barbs=3,barb=.09f,wear=.2f,clump=.22f,mess=.2f;};
inline float ramp(float a,float b,float f){return a+(b-a)*sat(f);}
V pick(Rng&g,V a,V b,float dark,V deep){V c=mix(a,b,g());if(g()<dark)c=mix(deep,c,.18f*g());return c*(1+.16f*g.sym());}
// a real coat has depth: fine feathery wool below, ordinary hairs, a few long plain ones above
void layer(Style&s,Rng&g,float w){float a=g();if(a<.36f*w){s.length*=.38f+.22f*g();s.radius*=.60f;s.lift*=.82f;s.barbs*=1.35f;s.barb*=.72f;s.mess*=1.5f;s.tint=mix(s.tint,V{.40f,.285f,.145f},.55f);}
 else if(a>1-.075f*w){s.length*=1.16f+.12f*g();s.radius*=1.12f;s.barbs*=.45f;s.tint=mix(s.tint,g()<.5f?OCHRE*.8f:CREAM,.55f);}}
Style headHair(V p,V n,Rng&g){Style s;float ax=std::fabs(p.x);V e=eyeCoord(p);float r=eyeRing(p);
 if(r<1.005f&&e.x>-.35f)return s;V m{ax,p.y,p.z};if(len(m-ocellusSide)<.205f||len(m-ocellusMid)<.215f)return s;float so=len(V{ax-socketAntenna.x,p.y-socketAntenna.y,0});if(p.z>.3f&&so<.17f)return s;
 if(p.y<-1.08f&&n.y<-.35f)return s;if(std::fabs(ax-.70f)<.20f&&p.y<-1.02f)return s;
 float top=smooth(.46f,1.12f,p.y+.19f*noise(p*2.4f,140)+.11f*noise(p*6,141)),front=smooth(.12f,.42f,p.z)*smooth(-.05f,.35f,n.z),back=smooth(-.05f,-.35f,p.z),eye=smooth(1.0f,1.30f,r);
 float cl=p.z>.2f?clypeus(p.x,p.y):1.f,plate=smooth(.02f,-.06f,cl)*front;
 // crown: long, upright, brown among gold
 s.rho=ramp(290,430,back+top*.6f);s.length=ramp(.34f,.60f,top+.3f*back)*ramp(.72f,1,eye);s.lift=.80f;s.flow=V{p.x*.28f,.75f*top-.55f*(1-top),-.75f+1.05f*top*smooth(-.1f,.3f,p.z)};s.tint=pick(g,GOLD,OCHRE,.30f*top,BROWN*.8f);s.barbs=4;s.barb=.085f;s.curl=.30f;s.mess=.24f;
 // face: short, pale, lying toward the mouth
 float f=front*(1-top);s.rho=ramp(s.rho,560,f);s.length=ramp(s.length,.185f+.10f*smooth(.30f,.75f,p.y),f);s.lift=ramp(s.lift,.42f,f)+.34f*f*top+.20f*bell(top-.5f,.26f)*front;s.radius=ramp(s.radius,.0030f,f);s.flow=mix(s.flow,V{p.x*.32f,-1,.25f},smooth(.10f,.80f,f+.22f*g.sym()));if(g()<smooth(.15f,.75f,f)){s.tint=pick(g,CREAM,GOLD,.03f,BROWN);s.barbs=3.4f;s.barb=.055f;}
 float brow=bell(top-.48f,.36f)*front;s.rho*=1+.75f*brow;s.mess+=.12f*brow; // the two coats interlock here
 // bare gloss beside the antennae and on the clypeus
 float bare=bell(ax-(.62f+.10f*p.y),.20f)*bell(p.y-.38f,.24f)*front;s.rho*=1-.80f*bare;if(plate>0){s.rho=ramp(s.rho,300,plate);s.length=ramp(s.length,.13f,plate);s.lift=ramp(s.lift,.50f,plate);s.barbs=ramp(s.barbs,1.2f,plate);}
 // cheeks sweep back behind the eye
 float ch=smooth(.95f,1.25f,ax)*(1-front);s.length=ramp(s.length,.40f,ch*(1-top));if(ch>.3f&&top<.5f)s.tint=pick(g,CREAM,GOLD,.02f,BROWN);s.lift=ramp(s.lift,.52f,ch*(1-top));
 if(back>.5f&&len(V{p.x,p.y-.08f,0})<.46f)s.rho=0;s.wear=.25f*top;s.clump=.18f;layer(s,g,std::max(top,back)*(1-plate));
 // short pale fringe rooted just outside the eye, lying along its edge and leaning a little over it
 float hem=e.x>-.55f?smooth(1.30f,1.10f,r):0;if(hem>0&&g()<.72f*hem){static const Basis b=eyeBase();float k=p.x<0?-1.f:1.f;V in=b.y*(-e.y/(eyeLong*eyeLong))+b.z*(-e.z/(eyeFront*eyeFront));in=norm(in);V along=b.x;along=cross(along,in);if(along.y>0)along=-along;V w=along*.75f+in*.60f+b.x*.15f;
  s.flow={w.x*k,w.y,w.z};s.rho=1150;s.length=.10f+.055f*g();s.lift=.40f;s.radius=.0026f;s.curl=.25f;s.mess=.24f;s.clump=0;s.barbs=1.8f;s.barb=.035f;s.wear=.15f;s.tint=pick(g,CREAM,GOLD,.05f,BROWN);}
 return s;}
Style thoraxHair(V p,V n,Rng&g){Style s;float ax=std::fabs(p.x);V m{ax,p.y,p.z};if(len(m-wingFore)<.17f||len(m-wingHind)<.15f)return s;{V t=m-tegula;if(t.x*t.x+t.y*t.y+t.z*t.z*.6f<.030f)return s;}
 if(len(V{p.x,p.y+.12f,0})<.42f&&p.z<-1.5f)return s;if(len(V{p.x,p.y-.06f,0})<.50f&&p.z>1.6f)return s;
 float cap=9;for(auto&c:coxa){float r=len(m-c.p)-c.r;if(r<.02f)return s;cap=std::min(cap,ramp(.12f,.24f,r/.35f)+2.2f*std::max(0.f,r-.42f));}
 float up=smooth(.15f,.75f,n.y),low=smooth(-.05f,-.65f,n.y),side=(1-up)*(1-low),rear=smooth(-.85f,-1.25f,p.z);
 float disc=smooth(1.0f,.45f,std::sqrt(sat(p.x*p.x/.95f)+.62f*(p.z-.28f)*(p.z-.28f)))*smooth(1.1f,1.4f,p.y);
 s.rho=ramp(520,300,disc);s.length=.70f;s.lift=.84f;s.flow=V{p.x*.45f,.15f+.5f*smooth(.7f,1.5f,p.z),-.9f+1.5f*smooth(.8f,1.6f,p.z)*(1-.75f*side)};s.tint=pick(g,GOLD,OCHRE,.10f+.16f*up,BROWN);s.barbs=6.5f;s.barb=.075f;s.curl=.34f;s.radius=.0044f;s.mess=.22f;
 s.length=ramp(s.length,.30f,disc);s.wear=.25f+.7f*disc;
 if(side>.3f){s.flow=mix(s.flow,V{p.x*.2f,-.85f,-.55f},side);s.length=ramp(s.length,.62f,side);s.lift=ramp(s.lift,.62f,side);s.curl=ramp(s.curl,.62f,side);s.rho=ramp(s.rho,400,side);s.clump=.26f;s.mess=.29f;}
 if(low>.2f){s.tint=pick(g,CREAM,GOLD,.02f,BROWN);s.flow=mix(s.flow,V{p.x*.3f,-.6f,-.8f},low);s.length=ramp(s.length,.52f,low);s.rho=ramp(s.rho,380,low);s.lift=ramp(s.lift,.60f,low);}
 if(rear>0){s.flow=mix(s.flow,V{p.x*.5f,.10f,-1},rear);s.length=ramp(s.length,ramp(.42f,.68f,smooth(.5f,.9f,p.y)),rear);if(rear>.5f)s.tint=pick(g,CREAM,GOLD,.05f,BROWN);}
 {float b=bell(len(m-V{1.22f,.52f,.94f}),.52f);s.flow=mix(s.flow,V{p.x*.06f,-.50f,-.95f},.92f*b);s.lift=ramp(s.lift,.36f,b);s.rho*=1+.45f*b;s.length*=1-.12f*b;} // the lobe before the wing is combed over, not a whorl
 layer(s,g,1-.6f*disc);s.length=std::min(s.length,cap);if(cap<.35f)s.barbs=2;return s;}
Style gasterHair(int part,uint8_t plate,float t,float phi,V p,V n,Rng&g){Style s;int k=part-SEG;float w=SEAM[k+1]-SEAM[k],u=(t-SEAM[k])/w,af=std::fabs(phi);if(plate==1){
  float side=smooth(1.05f,1.95f,af),d=band(k,t,phi);
  s.flow=norm(V{n.x*.10f,-.25f*side,-1});s.radius=.0034f;
  if(k==0){float f=smooth(2.7f,1.1f,t);s.rho=ramp(300,460,f);s.length=ramp(.20f,.46f,f+.35f*side);s.lift=ramp(.40f,.74f,f);s.flow=norm(V{n.x*.4f,.45f*f,-1});s.tint=pick(g,GOLD,CREAM,.03f,BROWN);s.barbs=3.6f;s.barb=.08f;s.radius=.0040f;if(t<.55f)s.rho=0;}
  else{float patch=sat(.62f+.75f*fbm(p*1.9f,2,68)+.35f*noise(p*7,69));s.rho=ramp(330,290,d)*(.45f+.75f*patch);s.length=ramp(.165f,.32f,side)*(.85f+.3f*patch);s.lift=ramp(.30f,.48f,side);s.tint=pick(g,GOLD,OCHRE,.10f+.38f*d*(k>=2?1:.5f)*(1-.5f*patch),BLACK);s.barbs=1.5f;s.barb=.045f;s.mess=.17f;s.curl=.28f;
   if(g()<.30f){s.length*=.55f;s.radius=.0022f;s.lift=.18f;s.barbs=.6f;s.tint=pick(g,CREAM,GOLD,0,BROWN);} // fine down between the longer hairs
   float edge=.33f+.10f*noise({phi*2.6f,k*7.f,0},66)+.05f*noise({phi*9,k*7.f,3},79),felt=k<=4?smooth(edge+.10f,edge-.14f,u)*(k==4?.55f:1.f)*(.62f+.55f*patch):0;if(g()<felt*.88f){s.rho=1050;s.length=.115f;s.lift=.22f;s.radius=.0025f;s.tint=pick(g,CREAM,GOLD,0,BROWN);s.barbs=1.3f;s.barb=.035f;}
   if(k==5){s.rho=250;s.length=.19f;s.lift=.42f;s.tint=pick(g,BROWN,OCHRE,.45f,BLACK);}
   }
  if(k<5&&u>.90f){float full=sat(.80f+.55f*noise({phi*3.3f,k*5.f,1},81)+.25f*noise({phi*13,k*5.f,2},82))*(k==4?.55f:1.f);if(g()<full){s.rho=900;s.length=.185f+.10f*side;s.lift=.16f;s.radius=.0030f;s.curl=.20f;s.mess=.12f;s.tint=pick(g,CREAM,GOLD,.02f,BROWN);s.barbs=2.2f;s.barb=.045f;}} // buff fringe over the seam
  s.wear=k>=2?.55f:.25f;s.clump=.14f;if(k==0)layer(s,g,smooth(2.7f,1.1f,t));
 }else if(plate==2){s.rho=190;s.length=ramp(.26f,.40f,u);s.lift=.40f;s.radius=.0036f;s.flow=norm(V{n.x*.25f,-.25f,-1});s.tint=pick(g,CREAM,GOLD,.05f,BROWN);s.barbs=2.6f;s.barb=.075f;s.curl=.45f;s.clump=.25f;if(u>.80f)s.rho=330;if(k==5){s.rho=130;s.length=.18f;}s.wear=.15f;}
 return s;}
inline V bez(const Strand&s,float u){float v=1-u;return s.p0*(v*v*v)+s.p1*(3*u*v*v)+s.p2*(3*u*u*v)+s.p3*(u*u*u);}
inline V bezT(const Strand&s,float u){float v=1-u;return norm((s.p1-s.p0)*(v*v)+(s.p2-s.p1)*(2*u*v)+(s.p3-s.p2)*(u*u));}
struct Grid{float c;std::vector<std::vector<V>> h{1u<<14};size_t key(int x,int y,int z)const{return mixu(uint32_t(x)*73856093u^uint32_t(y)*19349663u^uint32_t(z)*83492791u)&((1u<<14)-1);}
 bool put(V p,float r){int x=int(std::floor(p.x/c)),y=int(std::floor(p.y/c)),z=int(std::floor(p.z/c)),k=int(std::ceil(r/c));for(int i=-k;i<=k;i++)for(int j=-k;j<=k;j++)for(int l=-k;l<=k;l++)for(V&q:h[key(x+i,y+j,z+l)])if(dot(q-p,q-p)<r*r)return false;h[key(x,y,z)].push_back(p);return true;}};
void groom(Rest&R,float dens,float thick,float branch,float grow){
 std::array<Grid,8> grid;for(auto&g:grid)g.c=dens>.2f?.07f:.4f;const size_t n=R.tris.size();
 for(size_t i=0;i<n;i++){const RTri q=R.tris[i];if(q.plate==3)continue;V cr=cross(q.b-q.a,q.c-q.a);float area=len(cr)*.5f;Rng g(uint32_t(i)*7919u+17u);V m=(q.a+q.b+q.c)*(1/3.f),nn=norm(q.na+q.nb+q.nc);
  auto style=[&](V p,V nv){return q.pa==HEAD?headHair(p,nv,g):q.pa==THORAX?thoraxHair(p,nv,g):gasterHair(q.pa,q.plate,q.t,q.phi,p,nv,g);};
  Style probe=style(m,nn);if(probe.rho<=0)continue;float want=area*probe.rho*dens*1.9f;int c=int(want+g());
  for(int k=0;k<c;k++){float a=g(),b=g();if(a+b>1){a=1-a;b=1-b;}V p=q.a+(q.b-q.a)*a+(q.c-q.a)*b,nv=norm(q.na*(1-a-b)+q.nb*a+q.nc*b);Style s=style(p,nv);if(s.rho<=0)continue;V flow=tangent(s.flow,nv);float sure=smooth(.10f,.60f,len(flow));s.rho*=1.35f-.35f*sure;s.lift=ramp(std::max(s.lift,.92f),s.lift,sure);s.mess+=.10f*(1-sure);s.length*=.86f+.14f*sure;if(!grid[q.pa].put(p,.66f/std::sqrt(s.rho*dens)))continue;
   flow=len(flow)<.05f?tangent(V{.1f,-1,.1f},nv):flow;flow=norm(flow);V wander{noise(p*1.5f,100),noise(p*1.5f,101),noise(p*1.5f,102)};flow=norm(tangent(flow+wander*.55f,nv));
   V hub;scatter(p*(1/.19f),hub,110);V pull=tangent(hub*.19f-p,nv)*(1/.10f)*sat(.5f+1.1f*noise(p*2.3f,112));if(g()<.07f)s.mess*=2.1f;s.curl*=.45f+1.1f*g();
   float L=s.length*grow*std::max(.35f,.96f+.26f*g.gauss()),lift=sat(s.lift+.10f*g.gauss());V d=norm(nv*(lift+.10f)+flow*(1.05f-lift)+g.ball()*s.mess),bend=flow*s.curl+pull*(.42f*s.clump)+g.ball()*(s.mess*.9f),late=g.ball()*(s.mess*.8f);
   float r=s.radius*thick*(.80f+.42f*g());// hue drifts slowly over the body and jumps a little from hair to hair
   V tone=s.tint;{float lum=.35f*tone.x+.55f*tone.y+.10f*tone.z;tone=mix(tone,V{lum*1.28f,lum*.97f,lum*.50f},sat(.06f+.34f*noise(p*.95f,142)+.14f*g.sym()));tone=tone*(1+.15f*noise(p*1.7f,143)+.09f*noise(p*6.5f,144));tone=V{tone.x*(1+.05f*g.sym()),tone.y*(1+.05f*g.sym()),tone.z*(1+.20f*g.sym())};}
   Mat mt{tone,.25f+.14f*g(),FUR,0,0};Strand h;h.p0=p-nv*.010f;h.p1=h.p0+d*(L*.34f);h.p2=h.p1+norm(d+bend*.55f)*(L*.34f);h.p3=h.p2+norm(d+bend*1.15f+late)*(L*.32f);
   {V e=h.p3-p;float o=dot(e,nv);if(o<.03f*L)h.p3+=nv*(.03f*L-o);}
   h.r0=r;h.r1=r*.22f;h.mat=mt;float key=g();R.hairs.push_back({h,q.pa,key,s.wear});
   int nb=int(s.barbs*branch*(.45f+1.1f*g())+g());float turn=g()*6.283f;for(int j=0;j<nb;j++){float u=.16f+.78f*(j+.15f+.7f*g())/nb;V o=bez(h,u),t=bezT(h,u),x=norm(cross(t,std::fabs(t.y)<.9f?V{0,1,0}:V{1,0,0})),y=cross(t,x);turn+=2.4f+.5f*g.sym();V out=x*std::cos(turn)+y*std::sin(turn);float A=.50f+.28f*g(),B=s.barb*(1.15f-.55f*u)*(.65f+.7f*g());V e=t*std::cos(A)+out*std::sin(A);
    Strand z;z.p0=o;z.p1=o+e*(B*.33f);z.p2=z.p1+norm(e+t*.22f)*(B*.33f);z.p3=z.p2+norm(e+t*.45f+g.ball()*.12f)*(B*.34f);z.r0=(h.r0+(h.r1-h.r0)*u)*.50f;z.r1=.0005f*thick;z.mat=mt;z.mat.color=mix(mt.color,V{.8f,.68f,.46f},.12f);R.hairs.push_back({z,q.pa,key,s.wear});}
  }}
}
// Levels 1 and 2 only: short fine wool between the long hairs, so skin never shows as a bare form. Level 0 has its own layers.
void undercoat(Rest&R,size_t n,float rho,float thick,bool eyelets){
 Grid grid[8];for(auto&g:grid)g.c=.07f;
 for(size_t i=0;i<n;i++){const RTri q=R.tris[i];if(q.plate==3||q.plate==2)continue;Rng g(uint32_t(i)*6271u+401u);const float woolly=q.pa==THORAX?1.3f:1.f;float area=len(cross(q.b-q.a,q.c-q.a))*.5f;int c=int(area*rho*woolly*1.9f+g());
  for(int k=0;k<c;k++){float a=g(),b=g();if(a+b>1){a=1-a;b=1-b;}V p=q.a+(q.b-q.a)*a+(q.c-q.a)*b,nv=norm(q.na*(1-a-b)+q.nb*a+q.nc*b),m{std::fabs(p.x),p.y,p.z};Style s;float w=1;
   if(q.pa==HEAD){s=headHair(p,nv,g);if(s.rho<=0){ // the skin round the simple eyes is only kept clear where they are modelled
      if(eyelets||(len(m-ocellusSide)>.205f&&len(m-ocellusMid)>.215f))continue;s.flow=V{p.x*.3f,.4f,-.5f};s.tint=pick(g,GOLD,OCHRE,.1f,BROWN);s.lift=.7f;}
    w=p.z>.2f?1-.75f*smooth(.02f,-.06f,clypeus(p.x,p.y)):1.f;s.length=ramp(.13f,.20f,smooth(.4f,.9f,p.y));}
   else if(q.pa==THORAX){s=thoraxHair(p,nv,g);if(s.rho<=0)continue;s.length=std::min(s.length,.24f);s.lift=std::min(s.lift,.62f);}
   else{s=gasterHair(q.pa,q.plate,q.t,q.phi,p,nv,g);if(s.rho<=0)continue;w=q.pa==SEG?.8f:.42f;s.length=std::min(s.length,.13f);s.lift=std::min(s.lift,.34f);}
   if(g()>w||!grid[q.pa].put(p,.66f/std::sqrt(rho*w*woolly)))continue;
   V flow=tangent(s.flow,nv);flow=norm(tangent((len(flow)<.05f?V{.1f,-1,.1f}:norm(flow))+V{noise(p*3.1f,160),noise(p*3.1f,161),noise(p*3.1f,162)}*.9f,nv));
   float L=s.length*(.70f+.60f*g()),lift=sat(s.lift*.72f+.12f*g.gauss());V d=norm(nv*(lift+.12f)+flow*(1.05f-lift)+g.ball()*.34f),bend=flow*(.5f*g())+g.ball()*.34f;Strand h;h.p0=p-nv*.008f;h.p1=h.p0+d*(L*.34f);h.p2=h.p1+norm(d+bend*.6f)*(L*.34f);h.p3=h.p2+norm(d+bend*1.3f)*(L*.32f);{float o=dot(h.p3-p,nv);if(o<.05f*L)h.p3+=nv*(.05f*L-o);}
   h.r0=.0031f*thick*(.8f+.4f*g());h.r1=h.r0*.25f;V tone=mix(s.tint,V{.40f,.285f,.145f},.42f)*(1+.13f*noise(p*1.7f,143)+.12f*g.sym());h.mat=Mat{tone,.30f+.12f*g(),FUR,0,0};R.hairs.push_back({h,q.pa,g(),s.wear*.5f});}}
}

// ---- one sculpt per level of detail
const Rest& rest(int lod){static Rest store[4];static std::once_flag once[4];lod=std::min(3,std::max(0,lod));std::call_once(once[lod],[lod]{Rest&R=store[lod];
 static const int cube[4]={82,32,12,4};const int N=cube[lod];const V ho{0,.10f,0},hr{1.75f,1.40f,.95f},to{0,.05f,0},tr{1.70f,1.65f,1.85f};
 if(lod<2){float a=lod?.7f:1.f;skin(R,HEAD,headSdf,ho,hr,N,0,a,1,lod?.010f:.004f,headPaint);skin(R,THORAX,thoraxSdf,to,tr,N,0,a,1,lod?.010f:.004f,thoraxPaint);
  if(lod)for(auto&t:R.tris){t.m.color=mix(t.m.color,V{.105f,.070f,.034f},.30f);t.m.rough=std::max(t.m.rough,.56f);t.m.spec=.026f;} // skin seen between the hairs of a neighbour: shade, not gloss
  if(lod)plates(R,16,76,10,30,a);else plates(R,36,196,24,88,a);tegulae(R,lod?7:18);groom(R,lod?.98f:1.f,lod?1.16f:1.f,lod?.09f:1.f,1);if(lod)undercoat(R,R.tris.size(),530,1.27f,true);}
 else if(lod==2){ // colony: smooth body in the shade colour of the wool, under a full coat of fine unbranched hair
  auto calm=[](Mat m,V wool,float k){m.color=mix(m.color,wool,k);m.rough=std::max(m.rough,.60f);m.spec=.025f;if(m.extra<0)m.extra=0;return m;}; // no per-triangle relief: these triangles are large enough to see
  auto top=[&](V p,V n){return calm(thoraxPaint(p,n),V{.125f,.082f,.038f},.70f);};
  auto face=[&](V p,V n){return calm(headPaint(p,n),V{.105f,.070f,.034f},.55f*(1-.6f*smooth(.02f,-.06f,p.z>.2f?clypeus(p.x,p.y):1.f)));};
  skin(R,HEAD,headForm,ho,hr,17,0,0,0,.015f,face);skin(R,THORAX,thoraxForm,to,tr,17,0,0,0,.02f,top);const size_t from=R.tris.size();plates(R,14,64,6,18,0);
  for(size_t i=from;i<R.tris.size();i++)R.tris[i].m=calm(R.tris[i].m,V{.105f,.066f,.028f},.18f);
  groom(R,.26f,1.85f,0,1);undercoat(R,R.tris.size(),165,2.6f,false);}
 else{ // hair volume is modelled, not grown
  auto fuzz=[](V p,V n){float up=smooth(-.3f,.6f,n.y),disc=smooth(1.0f,.4f,std::sqrt(p.x*p.x+.6f*(p.z-.28f)*(p.z-.28f)))*smooth(1.2f,1.5f,p.y);V c=mix(V{.40f,.30f,.17f},V{.30f,.185f,.070f},up);c=mix(c,V{.095f,.058f,.026f},.8f*disc);return Mat{c*(1+.25f*noise(p*3.1f,120)),.9f,DIFFUSE,.02f,0};};
  auto face=[](V p,V n){float top=smooth(.6f,1.1f,p.y),back=smooth(.1f,-.3f,p.z);V c=mix(V{.060f,.044f,.027f},V{.27f,.17f,.07f},std::max(top,back));(void)n;return Mat{c*(1+.2f*noise(p*3,121)),.7f,DIFFUSE,.035f,0};};
  skin(R,HEAD,headForm,ho,hr,3,.03f,0,0,.03f,face);skin(R,THORAX,thoraxForm,to,tr,4,.17f,0,0,.05f,fuzz);plates(R,2,8,1,4,0);}
 });return store[lod];}

// ---- pose
inline float drift(float t,int k){return noise({t,k*13.7f,k*3.1f},130);}
V bodyRotate(V v,float pitch,float yaw){float c=std::cos(pitch),s=std::sin(pitch);v={v.x,v.y*c-v.z*s,v.y*s+v.z*c};c=std::cos(yaw);s=std::sin(yaw);return {v.x*c+v.z*s,v.y,-v.x*s+v.z*c};}
struct Hinge{V x{1,0,0},y{0,1,0},z{0,0,1},d{};V pt(V v)const{return x*v.x+y*v.y+z*v.z+d;}};
Hinge turn(V pivot,float pitch,float yaw,V slide={0,0,0}){Hinge h;h.x=bodyRotate({1,0,0},pitch,yaw);h.y=bodyRotate({0,1,0},pitch,yaw);h.z=bodyRotate({0,0,1},pitch,yaw);h.d=pivot-(h.x*pivot.x+h.y*pivot.y+h.z*pivot.z)+slide;return h;}
Hinge chain(const Hinge&a,const Hinge&b){Hinge h;auto v=[&](V q){return a.x*q.x+a.y*q.y+a.z*q.z;};h.x=v(b.x);h.y=v(b.y);h.z=v(b.z);h.d=a.pt(b.d);return h;}
template<class T>void lift(std::vector<T>&v,size_t n,size_t&at){at=v.size();v.resize(at+n);}
}

Basis head(const Actor&a){float p=a.pitch,y=a.yaw;if(!a.still){float t=a.t,k=float(a.seed);p+=.016f*drift(t*1.3f,int(k)*4+1)+.010f*a.walk*std::sin(4*PI*a.gait);y+=.022f*drift(t*.9f,int(k)*4+2)+.012f*a.walk*std::sin(2*PI*a.gait);}
 V z{std::sin(y)*std::cos(p),std::sin(p),std::cos(y)*std::cos(p)};Basis l=facing({0,0,0},z);V c=neckPivot+l.vec(V{0,.12f,2.95f}-neckPivot);return {a.pt(c),a.vec(l.x),a.vec(l.y),a.vec(l.z)};}

std::array<Basis,6> gaster(const Actor&a){ // lifting the tip is a negative pitch about +X for parts that lie behind the pivot
 float breath=0,swing=0,nod=0;if(!a.still){float t=a.t+a.seed*1.37f,on=ramp(.35f,1,.5f+.9f*drift(t*.31f,a.seed*4+3)),rate=ramp(1.7f,3.6f,a.flight);breath=on*(.5f-.5f*std::cos(2*PI*rate*t));swing=.022f*a.walk*std::sin(2*PI*a.gait)+.008f*drift(t*.7f,a.seed*4+4);nod=.012f*a.walk*std::sin(4*PI*a.gait+.8f)+.010f*drift(t*.5f,a.seed*4+5);}
 std::array<Basis,6> out;Hinge h=turn(waist,-(a.abdomen*.42f+nod-.012f*breath),swing);for(int i=0;i<6;i++){if(i){Ring r=ring(SEAM[i]);V piv{0,.45f*r.top+.55f*r.low,r.z};static const float share[6]={0,.10f,.12f,.13f,.13f,.10f};h=chain(h,turn(piv,-(a.abdomen*share[i]-.0035f*breath),swing*.25f,{0,0,.030f-.052f*breath}));}
  out[i]={a.pt(h.d),a.vec(h.x),a.vec(h.y),a.vec(h.z)};}return out;}

void shell(Scene&s,const Actor&a){
 if(a.pov)return;const Rest&R=rest(a.lod);
 Basis part[8];part[THORAX]=a.b;part[HEAD]=head(a);{auto g=gaster(a);for(int i=0;i<6;i++)part[SEG+i]=g[i];}
 // individual: seed 1 is the hero and stays as painted
 Rng g(uint32_t(a.seed)*977u+5u);float own=a.seed==1?0.f:1.f,warm=own*.16f*g.sym(),deep=own*.18f*g.sym(),pale=own*.10f*g.sym(),young=sat(1-2*a.age),worn=sat(2*a.age-1);const float k=a.scale;
 auto dye=[&](Mat m){bool light=m.color.x>.12f;if(light)m.color=V{m.color.x*(1+deep),m.color.y*(1+deep+warm*.6f),m.color.z*(1+deep)};if(young>0&&m.kind==CHITIN){m.color=mix(m.color,V{.21f,.135f,.075f},.45f*young);if(m.extra>=0||young>.5f)m.extra=std::max(m.extra,.25f*young);}if(worn>0)m.rough*=1-.12f*worn;return m;};
 size_t at;lift(s.tris,R.tris.size(),at);
 #pragma omp parallel for schedule(static) if(R.tris.size()>20000)
 for(long i=0;i<long(R.tris.size());i++){const RTri&q=R.tris[i];const Basis&A=part[q.pa],&B=part[q.pb],&C=part[q.pc];s.tris[at+i]={A.pt(q.a*k),B.pt(q.b*k),C.pt(q.c*k),A.vec(q.na),B.vec(q.nb),C.vec(q.nc),dye(q.m)};}
 s.strands.reserve(s.strands.size()+R.hairs.size());
 for(const Hair&h:R.hairs){if(h.key<worn*h.wear*.85f)continue;const Basis&A=part[h.part];Strand t=h.s;t.p0=A.pt(t.p0*k);t.p1=A.pt(t.p1*k);t.p2=A.pt(t.p2*k);t.p3=A.pt(t.p3*k);t.r0*=k;t.r1*=k;V c=t.mat.color*(1+pale);c.z*=1-warm*.5f;if(young>0)c=mix(c,V{.70f,.63f,.50f},.55f*young);if(worn>0)c=mix(c,V{.36f,.24f,.11f},.25f*worn);t.mat.color=c;s.strands.push_back(t);}
 // neck and waist bend with the parts they join
 if(a.lod<3){const int nu=a.lod==0?14:a.lod==1?7:3,nv=a.lod==0?56:a.lod==1?24:8;auto tube=[&](const Basis&A,V pa,float ra,const Basis&B,V pb,float rb,V colour,float folds){
   std::vector<V> P(size_t(nu+1)*nv);V a0=A.pt(pa*k),b0=B.pt(pb*k);for(int i=0;i<=nu;i++){float f=float(i)/nu,w=smooth(0,1,f);for(int j=0;j<nv;j++){float an=2*PI*j/nv,r=(ra+(rb-ra)*f)*(1+folds*std::cos(f*PI*6))*k;V x=norm(mix(A.x,B.x,w)),y=norm(mix(A.y,B.y,w));P[size_t(i)*nv+j]=mix(a0,b0,f)+(x*std::cos(an)+y*std::sin(an))*r;}}
   auto nrm=[&](int i,int j){auto q=[&](int u,int v)->V{return P[size_t(std::min(nu,std::max(0,u)))*nv+(v+nv)%nv];};V n=norm(cross(q(i,j+1)-q(i,j-1),q(i+1,j)-q(i-1,j)));V c=mix(a0,b0,float(i)/nu);return dot(n,q(i,j)-c)<0?-n:n;};
   for(int i=0;i<nu;i++)for(int j=0;j<nv;j++){int l=(j+1)%nv;V p[4]={P[size_t(i)*nv+j],P[size_t(i)*nv+l],P[size_t(i+1)*nv+j],P[size_t(i+1)*nv+l]},n[4]={nrm(i,j),nrm(i,l),nrm(i+1,j),nrm(i+1,l)};Mat m=dye(chitin(colour*(1+.2f*((i*7+j*3)%5-2)*.2f),.45f,.15f));
    auto put=[&](int x,int y,int z){V f=cross(p[y]-p[x],p[z]-p[x]);if(dot(f,n[x])<0)std::swap(y,z);s.tris.push_back({p[x],p[y],p[z],n[x],n[y],n[z],m});};put(0,1,2);put(1,3,2);}};
  tube(part[THORAX],neckRear,.50f,part[HEAD],{0,.08f,-.42f},.40f,UMBER*1.3f,.03f);
  tube(part[THORAX],{0,-.12f,-1.78f},.40f,part[SEG],{0,-.12f,-2.22f},.33f,UMBER,.05f);}
}
}
