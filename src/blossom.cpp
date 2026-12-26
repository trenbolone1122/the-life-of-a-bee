// Shots 7 and 8: the daisy, the pollen and the nectar. All motion is a pure function of film seconds.
// Flower-local space: origin on the disk, +Y out of the flower, mm. See blossom.hpp for the cue sheet.
#include "blossom.hpp"
#include "field_world.hpp"
#include "optics.hpp"
#include "shell.hpp"
#include "tree_leaf.hpp"
namespace bee {
namespace {
constexpr float PI=3.14159265f, TAU=6.2831853f, GOLDEN=2.39996323f;
float sat(float x){return std::min(1.f,std::max(0.f,x));}
float ss(float a,float b,float x){x=sat((x-a)/(b-a));return x*x*(3-2*x);}
float ease(float a,float b,float x){x=sat((x-a)/(b-a));return x*x*x*(x*(6*x-15)+10);}
float lerp(float a,float b,float f){return a+(b-a)*f;}
float gauss(float x){return std::exp(-x*x);}
uint32_t hash(uint32_t x){x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;return x^(x>>16);}
float rnd(int a,int b,int c=0){return (hash(uint32_t(a)*73856093u^hash(uint32_t(b)*19349663u^uint32_t(c)*83492791u))>>8)*5.9604645e-8f;}
float rs(int a,int b,int c=0){return 2*rnd(a,b,c)-1;}
float noise(float x,int seed){int i=int(std::floor(x));float f=x-i;f=f*f*(3-2*f);return lerp(rs(i,seed,91),rs(i+1,seed,91),f);}
float noise2(float x,float y,int s){int j=int(std::floor(y));float f=y-j;f=f*f*(3-2*f);return lerp(noise(x,s+j*57),noise(x,s+(j+1)*57),f);}
V spin(V v,V k,float a){float c=std::cos(a),s=std::sin(a);return v*c+cross(k,v)*s+k*(dot(k,v)*(1-c));}
V local(const Basis&b,V w){w-=b.p;return {dot(w,b.x),dot(w,b.y),dot(w,b.z)};}
V tint(V c,float k){return {c.x*k,c.y*k,c.z*k};}
Mat mat(V c,float rough,int kind,float extra=0,float spec=.04f){Mat m;m.color=c;m.rough=rough;m.kind=kind;m.extra=extra;m.spec=spec;return m;}

// ---- a rectangular patch of points, shaded smoothly
struct Grid {
 int nu,nv;bool wrap;std::vector<V> p,n;
 Grid(int u,int v,bool w):nu(u),nv(v),wrap(w),p(size_t(u+1)*(v+1)),n(p.size()){}
 V& at(int u,int v){return p[size_t(v)*(nu+1)+u];}
 void normals(){
  for(int v=0;v<=nv;v++)for(int u=0;u<=nu;u++){
   int a=u?u-1:wrap?nu-1:0,b=u<nu?u+1:wrap?1:nu,c=std::max(0,v-1),d=std::min(nv,v+1);
   V x=at(b,v)-at(a,v),y=at(u,d)-at(u,c),k=cross(x,y);
   if(dot(k,k)<1e-14f){int e=v<nv/2?std::min(nv,v+1):std::max(0,v-1);x=at(b,e)-at(a,e);k=cross(x,y);}
   if(dot(k,k)<1e-16f)k={0,1,0};
   n[size_t(v)*(nu+1)+u]=norm(k);}
 }
 // leaf space for the shader's veins: u -1..1 across, v 0..1 from the root. Call last; the normals then carry it in their length. face -1 turns the upper side outwards.
 template<class F> void veined(F along,float face=1){if(meadow::kit::plainLeaves())return;for(int v=0;v<=nv;v++)for(int u=0;u<=nu;u++){V&m=n[size_t(v)*(nu+1)+u];m=meadow::kit::mapped(m*face,2.f*u/nu-1,along(float(v)/nv));}}
 template<class M> void emit(std::vector<Tri>&out,M material){
  for(int v=0;v<nv;v++)for(int u=0;u<nu;u++){
   size_t a=size_t(v)*(nu+1)+u,b=a+1,c=a+nu+1,d=c+1;Mat m=material((u+.5f)/nu,(v+.5f)/nv);
   auto put=[&](size_t i,size_t j,size_t k){V x=cross(p[j]-p[i],p[k]-p[i]);if(dot(x,x)>1e-18f)out.push_back({p[i],p[j],p[k],n[i],n[j],n[k],m});};
   put(a,b,d);put(a,d,c);}
 }
};
void append(std::vector<Tri>&a,const std::vector<Tri>&b){a.insert(a.end(),b.begin(),b.end());}
// what the shader draws on a sheet in leaf space, packed into `extra` with the light it lets through. Petals keep clear of the seeds that wither.
float skinned(float share,int style,int seed){
 if(meadow::kit::plainLeaves())return share;unsigned k=hash(uint32_t(seed))&255;if(style==meadow::kit::SILK_)for(int i=0;i<64&&foliage::patterns()[k].luck<.17f;i++)k=(k+37)&255;
 return share+float(style)+8.f*float(k);
}
// round tube along a polyline
template<class C,class R,class M> void tube(std::vector<Tri>&out,int nu,int nv,C centre,R radius,M material,bool veins=false){
 Grid g(nu,nv,true);V side{1,0,0};
 for(int v=0;v<=nv;v++){float f=float(v)/nv;V c=centre(f),t=norm(centre(std::min(1.f,f+.01f))-centre(std::max(0.f,f-.01f)));
  side=side-t*dot(side,t);if(len(side)<.05f)side=cross(t,V{0,.3f,1});side=norm(side);V b=cross(side,t);
  for(int u=0;u<=nu;u++){float a=TAU*(u%nu)/nu,r=radius(f,a);g.at(u,v)=c+(side*std::cos(a)+b*std::sin(a))*r;}}
 g.normals();if(veins)g.veined([](float v){return v;},-1);g.emit(out,material);
}

// ---- the disk
struct Detail{int pu,pv,cu,cv,au,av,bu,bv;};       // petal, corolla, anther column, bud
constexpr Detail DETAIL[5]={{78,72,30,13,15,8,20,11},{44,64,20,8,8,4,10,6},{8,16,5,3,3,1,5,2},{2,3,0,0,0,0,0,0},{112,136,54,24,22,13,30,18}};
float dome(float R,float r){return .30f-.35f*(r/R)*(r/R)-.50f*gauss(r/2.8f)-1.55f*ss(.82f,1.03f,r/R);}
float domeAt(const Bloom&B,float x,float z){
 float h=dome(B.R,std::sqrt(x*x+z*z));
 if(B.nectar.y>-50){float dx=x-B.nectar.x,dz=z-B.nectar.z,k=std::exp(-(dx*dx+dz*dz)/2.6f),q=dome(B.R,std::sqrt(B.nectar.x*B.nectar.x+B.nectar.z*B.nectar.z));
  h+=(B.nectar.y+.06f-q)*k;}   // the florets around the open one share its level
 return h;
}

// ---- the rays. A petal lives in a vertical plane at azimuth th; `rho`, `y` tabulate its midrib.
struct Petal {
 int id;float th,L,W,e0,e1,cup,twist,phase,base;V dir,side;
 static constexpr int N=64;float rho[N+1],y[N+1],dy[N+1];
 float width(float s)const{float tip=s<.70f?1.f:std::sqrt(std::max(0.f,1-std::pow((s-.70f)/.30f,2.5f)));return W*lerp(.30f,1.f,ss(-.03f,.46f,s))*tip;}
 float find(float a)const{if(a<=rho[0])return 0;for(int i=0;i<N;i++)if(rho[i+1]>=a)return (i+(a-rho[i])/std::max(1e-5f,rho[i+1]-rho[i]))/N;return 1.01f;}
 float mid(const float*t,float s)const{float x=sat(s)*N;int i=std::min(N-1,int(x));return lerp(t[i],t[i+1],x-i);}
 // relief across the petal, w in -1..1
 // fine veins that fork and wander, and the swelling of the skin cells between them
 float micro(float s,float w)const{float v=w*88+2.6f*noise(s*9,id+410)+1.4f*noise2(s*26,w*5+11,id+420);return .011f*std::cos(v)*(.65f+.35f*noise(s*15+w*3,id+430))+.0045f*noise2(s*150,w*34+40,id+440);}
 float relief(float s,float w,bool fine)const{
  float a=std::fabs(w),h=cup*W*(w*w-.25f)*(1-1.62f*ss(.06f,.50f,s))+twist*s*w*W;
  h+=.42f*ss(.55f,1.f,a)*ss(.12f,.6f,s)*(std::sin(s*11+phase+(w>0?1.9f:0))+.5f*std::sin(s*23+phase*2.3f));
  if(!fine)return h;
  h-=.25f*gauss((a-.36f)/.095f)*ss(.03f,.2f,s)*ss(1.f,.75f,s);                       // the two long folds
  h+=.056f*std::cos(w*31+1.3f*noise(s*5,id+400))*ss(1.f,.85f,a)*ss(0.f,.06f,s);                      // veins
  return h+.030f*noise2(s*30,w*7+20,id+600);
 }
};
std::vector<Petal> petals(const Bloom&B){
 const int n=B.lod>=3?17:26;std::vector<Petal> out(n);
 for(int k=0;k<n;k++){
  Petal&q=out[k];int sd=B.seed*131+k;bool low=k&1;q.id=sd;q.th=TAU*(k+.20f*rs(sd,1))/n+.1f;
  q.dir={std::sin(q.th),0,std::cos(q.th)};q.side={std::cos(q.th),0,-std::sin(q.th)};
  float front=ss(-.1f,.9f,dot(q.dir,norm(V{.45f,0,.89f})));                            // rays on the lens side lie lower
  q.L=B.petal*(1+.09f*rs(sd,2));q.W=B.petal*.113f*(1+.13f*rs(sd,3));if(n<20)q.W*=1.45f;
  q.e0=lerp(.40f,.10f,front)+.06f*rs(sd,4)-(low?.13f:0);q.e1=lerp(-.17f,-.34f,front)+.16f*rs(sd,5);
  q.cup=.42f+.15f*rs(sd,6);q.twist=.30f*rs(sd,7);q.phase=TAU*rnd(sd,8);q.base=B.R*.885f;
  float d=.010f*std::sin(B.t*2.1f+q.th*2+q.phase)+.007f*std::sin(B.t*5.3f+q.phase);
  if(k<int(B.sway.size()))d+=B.sway[k];                                                    // the landing: solved with the head, see impact()
  if(B.hero){float b=B.t-LIFTOFF,w=TAU*(2.5f+.7f*rnd(sd,9)),g=.7f+.6f*rnd(sd,10);if(b>0)d-=.20f*g*std::exp(-2.0f*b)*std::sin(w*b);}
  float r=q.base,y=dome(B.R,B.R)-(low?1.34f:.88f);
  for(int i=0;i<=Petal::N;i++){float s=float(i)/Petal::N,e=lerp(q.e0,q.e1,std::pow(s,.8f))+d*(.35f+s)+.05f*std::sin(s*7+q.phase)+.52f*std::exp(-s*15);
   q.rho[i]=r;q.y[i]=y;q.dy[i]=0;r+=q.L/Petal::N*std::cos(e);y+=q.L/Petal::N*std::sin(e);}
 }
 return out;
}
// Height of the drawn ray over (x,z), fine relief included; the upper one where two overlap.
bool rayAt(const std::vector<Petal>&P,float x,float z,float&h){
 bool ok=false;for(const Petal&q:P){float a=x*q.dir.x+z*q.dir.z,b=x*q.side.x+z*q.side.z;if(a<q.base+.02f)continue;
  float s=q.find(a);if(s>=1)continue;float w=q.width(s);b-=q.L*.022f*std::sin(q.phase)*s*s;if(std::fabs(b)>w)continue;
  float y=q.mid(q.y,s)+q.mid(q.dy,s)+q.relief(s,b/w,true);if(!ok||y>h){h=y;ok=true;}}
 return ok;
}
V rayPoint(const Petal&q,const Bloom&B,float s,float w,bool fine,bool micro=false){
 float a=std::fabs(w),W=q.width(s);
 if(fine)W*=1+ss(.15f,.5f,s)*(.012f*noise(s*70,q.id+(w>0?31:77))+.008f*noise(s*190,q.id+(w>0?131:177)));
 float tooth=.5f-.5f*std::cos(TAU*1.5f*w+.5f*std::sin(q.phase)),along=q.mid(q.rho,s)-q.L*ss(.72f,1.f,s)*(.030f*tooth+(fine?.012f*(1+noise(w*17,q.id+9)):0));
 float x=w*W+q.L*.022f*std::sin(q.phase)*s*s,y=q.mid(q.y,s)+q.mid(q.dy,s)+q.relief(s,w,fine)+(micro?q.micro(s,w)*ss(1.f,.9f,a):0);
 V p=q.dir*along+q.side*x;p.y=y;
 for(auto&f:B.press){float dx=p.x-f.p.x,dz=p.z-f.p.z,g=std::exp(-(dx*dx+dz*dz)/(f.r*f.r*.55f));if(g>.01f&&f.p.y<p.y+.6f)p.y=std::min(p.y,lerp(p.y,f.p.y-.02f,g));}
 (void)a;return p;
}
// How finely daisy() draws each ray, and where along it the rows fall. Shared with the contact mesh, so both hold the same triangles.
struct Cut{bool near;Detail d;};
Cut cutOf(const Petal&q,const Bloom&B,int L){
 // shot 8 looks at a few petal bases from 13 mm: those get the resolution, spent near the disk; the rest are far out of focus
 const bool close=L==0&&B.nectar.y>-50,near=close&&dot(q.dir,B.nectar)>0&&std::fabs(dot(q.side,B.nectar))<8.2f;return {near,near?DETAIL[4]:close?DETAIL[1]:DETAIL[L]};
}
float rowAt(const Cut&c,int L,float v){return .995f*(c.near?std::pow(v,1.7f):L<3?lerp(v,std::sin(v*PI*.5f),.25f):v);}
// The contact mesh: the triangles of the rays around her, rasterised to a height map (0.08 mm cells, flower-local) whose edges
// fall away as steep skirts, so the surface has no jumps. Over the disk it is the level the feet stand on; the anthers above it give way.
struct Relief{
 static constexpr float CELL=.08f,SKIRT=3.f;static constexpr int N=352;float x0,z0;std::vector<float> h;
 Relief(const Bloom&B,const std::vector<Petal>&P,V mid):x0(mid.x-.5f*N*CELL),z0(mid.z-.5f*N*CELL),h(size_t(N)*N,-40.f){
  for(int j=0;j<N;j++)for(int i=0;i<N;i++){float x=x0+i*CELL,z=z0+j*CELL;if(x*x+z*z<B.R*B.R)h[size_t(j)*N+i]=domeAt(B,x,z)+.03f;}
  const float half=.5f*N*CELL;std::vector<V> g;
  for(const Petal&q:P){float a=dot(q.dir,mid),b=dot(q.side,mid);if(std::fabs(b)>half*1.42f+q.W*1.3f||a+half*1.42f<q.base)continue;
   const Cut c=cutOf(q,B,0);const int U=c.d.pu,W=c.d.pv;g.assign(size_t(U+1)*(W+1),V{});int last=W;
   for(int v=0;v<=W;v++){float s=rowAt(c,0,float(v)/W);for(int u=0;u<=U;u++)g[size_t(v)*(U+1)+u]=rayPoint(q,B,s,2.f*u/U-1,true,c.near);if(q.mid(q.rho,s)>a+half*1.5f){last=v;break;}}
   for(int v=0;v<last;v++)for(int u=0;u<U;u++){const V&p=g[size_t(v)*(U+1)+u],&r=g[size_t(v)*(U+1)+u+1],&t=g[size_t(v+1)*(U+1)+u],&o=g[size_t(v+1)*(U+1)+u+1];fill(p,r,o);fill(p,o,t);}}
  const float d1=SKIRT*CELL,d2=d1*1.4142f;auto pull=[&](size_t i,size_t k,float d){h[i]=std::max(h[i],h[k]-d);};
  for(int j=1;j<N;j++){for(int i=0;i<N;i++){size_t k=size_t(j)*N+i;pull(k,k-N,d1);if(i){pull(k,k-1,d1);pull(k,k-N-1,d2);}if(i<N-1)pull(k,k-N+1,d2);}for(int i=N-2;i>=0;i--){size_t k=size_t(j)*N+i;pull(k,k+1,d1);}}
  for(int j=N-2;j>=0;j--){for(int i=0;i<N;i++){size_t k=size_t(j)*N+i;pull(k,k+N,d1);if(i){pull(k,k-1,d1);pull(k,k+N-1,d2);}if(i<N-1)pull(k,k+N+1,d2);}for(int i=N-2;i>=0;i--){size_t k=size_t(j)*N+i;pull(k,k+1,d1);}}
 }
 void fill(V a,V b,V c){
  float ax=(a.x-x0)/CELL,az=(a.z-z0)/CELL,bx=(b.x-x0)/CELL,bz=(b.z-z0)/CELL,cx=(c.x-x0)/CELL,cz=(c.z-z0)/CELL,det=(bx-ax)*(cz-az)-(cx-ax)*(bz-az);if(std::fabs(det)<1e-9f)return;
  int i0=std::max(0,int(std::ceil(std::min({ax,bx,cx})))),i1=std::min(N-1,int(std::floor(std::max({ax,bx,cx})))),j0=std::max(0,int(std::ceil(std::min({az,bz,cz})))),j1=std::min(N-1,int(std::floor(std::max({az,bz,cz}))));
  for(int j=j0;j<=j1;j++)for(int i=i0;i<=i1;i++){float u=((i-ax)*(cz-az)-(cx-ax)*(j-az))/det,v=((bx-ax)*(j-az)-(i-ax)*(bz-az))/det;if(u<-1e-4f||v<-1e-4f||u+v>1.0001f)continue;float&k=h[size_t(j)*N+i];k=std::max(k,a.y+(b.y-a.y)*u+(c.y-a.y)*v+.05f);}   // the rolled rim stands .05 proud
 }
 float at(float x,float z,float&gx,float&gz)const{
  float u=std::min(N-1.001f,std::max(0.f,(x-x0)/CELL)),v=std::min(N-1.001f,std::max(0.f,(z-z0)/CELL));int i=int(u),j=int(v);u-=i;v-=j;const float*p=&h[size_t(j)*N+i],*q=p+N;
  gx=lerp(p[1]-p[0],q[1]-q[0],v)/CELL;gz=lerp(q[0]-p[0],q[1]-p[1],u)/CELL;return lerp(lerp(p[0],p[1],u),lerp(q[0],q[1],u),v);}
};
Mat rayMat(const Petal&q,float s,float w,bool micro=false){
 V c=mix(V{.64f,.60f,.25f},V{.87f,.815f,.655f},ss(.0f,.14f,s));c=mix(c,V{.90f,.865f,.765f},ss(.3f,1.f,s));
 float vein=.5f+.5f*std::cos(w*31+1.3f*noise(s*5,q.id+400)),line=std::pow(vein,2.6f),k=1-.15f*line-.09f*gauss((std::fabs(w)-.36f)/.095f)-.05f*ss(.86f,1.f,std::fabs(w))+.045f*rs(q.id,12)+.02f*noise2(s*14,w*3+9,q.id+800);
 if(micro){float v=w*88+2.6f*noise(s*9,q.id+410)+1.4f*noise2(s*26,w*5+11,q.id+420);k*=(1-.13f*std::pow(.5f-.5f*std::cos(v),2.f))*(1+.035f*rs(int(w*260+900),int(s*900),q.id));}
 c=tint(mix(c,V{.70f,.72f,.40f},.24f*line*ss(1.f,.35f,s)),k);c.z*=1-.05f*vein;return mat(c,.52f,PETAL,.70f,.035f);
}

// ---- florets, built once per detail level and stamped with a transform. y=0 is the level of the open lobes.
struct Stamp{std::vector<Tri> t;std::vector<Ball> b;std::vector<std::pair<V,float>> skin;};   // skin: the points a limb can touch, each with a radius
constexpr V GOLD{.92f,.63f,.045f},AMBER{.80f,.41f,.022f},LIME{.60f,.50f,.050f};
Stamp openFloret(const Detail&d,int seed,int lod){
 Stamp o;float curl=.75f+.5f*rnd(seed,1),flare=1+.2f*rs(seed,2);
 {Grid g(d.cu,d.cv,true);
  for(int v=0;v<=d.cv;v++)for(int u=0;u<=d.cu;u++){
   float f=float(v)/d.cv,a=TAU*(u%d.cu)/d.cu,c=.5f+.5f*std::cos(5*a),r,y;
   if(f<.46f){float q=f/.46f;y=lerp(-2.4f,-.36f,q);r=.125f+.115f*ss(.25f,1.f,q)*(1+.05f*std::cos(5*a));}
   else{float q=(f-.46f)/.54f,lobe=std::pow(c,.75f);r=.24f+q*(.035f+.225f*lobe*flare)+.018f*std::sin(q*PI)*std::cos(15*a);
    y=-.36f+q*(.10f+.40f*lobe)-curl*.23f*q*q*q*lobe+.02f*noise(a*3+q*2,seed);r*=1-.10f*curl*q*q*q*lobe;if(d.cu>40)y+=q*(.0065f*std::cos(45*a+3*q)+.005f*noise2(q*13,a*9,seed+3));}
   g.at(u,v)={r*std::cos(a),y,r*std::sin(a)};}
  g.normals();g.emit(o.t,[&](float u,float v){float c=.5f+.5f*std::cos(5*TAU*u),q=ss(.40f,1.f,v);V k=mix(tint(AMBER,.62f),GOLD,q);k=mix(k,V{.95f,.73f,.11f},q*c*.85f);
   return mat(tint(k,1+.06f*std::cos(15*TAU*u)*q),.46f,PETAL,.45f,.04f);});}
 float lean=.10f*rs(seed,3),lx=.10f*rs(seed,4),top=.36f+.16f*rnd(seed,5);auto axis=[&](float f){float y=lerp(-.55f,top,f);return V{lean*f*f,y,lx*f*f};};
 tube(o.t,d.au,d.av,axis,[&](float f,float a){return (.092f+.026f*ss(.55f,.85f,f)-.075f*ss(.86f,1.f,f))*(1+.13f*std::cos(5*a));},
  [&](float u,float v){return mat(mix(V{.58f,.265f,.014f},V{.83f,.47f,.028f},v+.2f*std::cos(5*TAU*u)),.55f,PETAL,.25f,.04f);});
 if(lod>1)return o;
 for(int arm=0;arm<2;arm++){float az=TAU*rnd(seed,6)+arm*PI,h=.19f+.07f*rnd(seed,7+arm);V out{std::cos(az),0,std::sin(az)};V root=axis(1);
  auto c=[&](float f){float q=f*2.4f;return root+out*(.115f*(1-std::cos(q))+.02f*f)+V{0,h*std::sin(std::min(q,1.9f))*.85f-.03f,0};};
  tube(o.t,std::max(4,d.au/2),std::max(3,d.av),c,[&](float f,float){return .034f*(1-.25f*f)*(f>.97f?.35f:1.f);},[&](float,float v){return mat(mix(GOLD,V{.94f,.68f,.08f},v),.6f,PETAL,.35f,.04f);});
  int n=lod?3:11;for(int i=0;i<n;i++){float f=.25f+.75f*rnd(seed,20+arm*40,i),r=.019f+.013f*rnd(seed,21+arm*40,i);V e=norm(V{rs(seed,22+arm,i),.6f+rs(seed,24+arm,i),rs(seed,26+arm,i)});
   o.b.push_back({c(f)+e*(.030f+r*.6f),r,mat(tint({.93f,.66f,.07f},.88f+.24f*rnd(seed,28,i)),.62f,POLLEN,.2f)});}}
 int n=lod?3:15;for(int i=0;i<n;i++){float a=TAU*rnd(seed,30,i),y=lerp(-.05f,top,rnd(seed,31,i)),r=.018f+.012f*rnd(seed,32,i);V c=axis((y+.55f)/(top+.55f));   // shed onto the anthers
  o.b.push_back({c+V{std::cos(a),0,std::sin(a)}*(.105f+r*.4f),r,mat(tint({.92f,.63f,.06f},.85f+.3f*rnd(seed,33,i)),.62f,POLLEN,.2f)});}
 return o;
}
Stamp budFloret(const Detail&d,int seed,float ripe){
 Stamp o;Grid g(d.bu,d.bv,true);
 for(int v=0;v<=d.bv;v++)for(int u=0;u<=d.bu;u++){float f=float(v)/d.bv,a=TAU*(u%d.bu)/d.bu,r,y;
  if(f<.35f){float q=f/.35f;y=lerp(-1.8f,-.42f,q);r=lerp(.14f,.27f,q);}
  else{float q=(f-.35f)/.65f,b=q*PI*.5f;y=-.42f+.46f*std::sin(b);r=.27f*std::pow(std::max(0.f,std::cos(b)),.72f);
   float seam=std::pow(std::fabs(std::sin(2.5f*a)),.45f);r*=lerp(.80f,1.f,seam);y-=.055f*(1-seam)*std::sin(b);y-=.10f*gauss((q-1)/.12f)*(.4f+ripe);}
  g.at(u,v)={r*std::cos(a),y,r*std::sin(a)};}
 g.normals();V top=mix(LIME,GOLD,ripe);
 g.emit(o.t,[&](float u,float v){float seam=std::pow(std::fabs(std::sin(2.5f*TAU*u)),.45f);return mat(tint(mix(tint(top,.45f),top,ss(.2f,.75f,v)),lerp(.72f,1.05f,seam)),.42f,PETAL,.35f,.045f);});
 return o;
}
// The floret she drinks from: spent, wide open, brimming.
Stamp cupFloret(){
 Stamp o;Grid g(60,30,true);
 for(int v=0;v<=30;v++)for(int u=0;u<=60;u++){float f=v/30.f,a=TAU*(u%60)/60,c=.5f+.5f*std::cos(5*a),r,y;
  if(f<.45f){float q=f/.45f;y=lerp(-2.3f,-.16f,q);r=lerp(.17f,.355f,ss(.1f,1.f,q));}
  else{float q=(f-.45f)/.55f,l=std::pow(c,.7f);r=.355f+q*(.05f+.37f*l)+.012f*std::sin(q*PI)*std::cos(15*a);y=-.16f+q*(.15f+.32f*l)-.30f*q*q*q*l+.018f*noise(a*3+q*3,5);}
  g.at(u,v)={r*std::cos(a),y,r*std::sin(a)};}
 g.normals();g.emit(o.t,[](float u,float v){float c=.5f+.5f*std::cos(5*TAU*u),q=ss(.36f,1.f,v);V k=mix(V{.62f,.32f,.018f},V{.93f,.66f,.06f},q);k=mix(k,V{.95f,.76f,.15f},q*c);
  return mat(tint(k,1+.05f*std::cos(15*TAU*u)),.36f,PETAL,.50f,.045f);});
 return o;
}
void skinOf(Stamp&s){
 std::vector<V> q;auto put=[&](V v){if(v.y>-.55f)q.push_back(v);};
 for(auto&t:s.t){for(V v:{t.a,t.b,t.c})put(v);if(std::max({len(t.a-t.b),len(t.b-t.c),len(t.c-t.a)})>.05f)put((t.a+t.b+t.c)/3);}
 auto key=[](V v){return std::array<int,3>{int(std::lround(v.x*500)),int(std::lround(v.y*500)),int(std::lround(v.z*500))};};
 std::sort(q.begin(),q.end(),[&](V a,V b){return key(a)<key(b);});q.erase(std::unique(q.begin(),q.end(),[&](V a,V b){return key(a)==key(b);}),q.end());
 for(V v:q)s.skin.push_back({v,0.f});for(auto&b:s.b)if(b.p.y>-.55f)s.skin.push_back({b.p,b.r});
}
struct Library{Stamp open[8],bud[6],cup;};
const Library& library(int lod){          // 3 holds the finest florets
 static const std::array<Library,4> L=[]{std::array<Library,4> a;for(int l=0;l<4;l++){const Detail&d=DETAIL[l<3?l:4];for(int i=0;i<8;i++)a[l].open[i]=openFloret(d,100+i,l<3?l:0);for(int i=0;i<6;i++)a[l].bud[i]=budFloret(d,200+i,i/5.f);a[l].cup=cupFloret();for(auto&s:a[l].open)skinOf(s);for(auto&s:a[l].bud)skinOf(s);}return a;}();
 return L[std::min(3,std::max(0,lod))];
}
struct Seat{const Stamp*s;Basis b;float k,shade;};
// A limb lying among the florets: each floret it would cross leans aside and sinks until its corolla and anther column clear the limb.
void yield(const std::vector<Rod>&rods,V at,float&h,V&up,float k,bool open){
 if(rods.empty())return;const float reach=open?.70f*k:.10f*k;   // as drawn: a column .20 wide that opens into a crown .34 wide over its last quarter; buds are .28
 auto fatAt=[&](float y){return open?k*lerp(.20f,.34f,ss(.36f*k,.48f*k,y)):.28f*k;};
 const Rod*close[160];int n=0;for(const Rod&r:rods){V lo=r.a,d=r.b-r.a;float t=sat(((at.x-lo.x)*d.x+(at.z-lo.z)*d.z)/std::max(1e-6f,d.x*d.x+d.z*d.z));V c=lo+d*t;float R=std::max(r.ra,r.rb);
  if(std::hypot(c.x-at.x,c.z-at.z)<R+1.3f&&std::min(r.a.y,r.b.y)-R<h+1.2f&&n<160)close[n++]=&r;}
 for(int pass=0;pass<10&&n;pass++)for(int j=0;j<n*2;j++){if(j&1&&!open)continue;const Rod&r=*close[j/2];V foot{at.x,h,at.z},p=foot-up*(.25f*k),u=up*(reach+.25f*k),d=r.b-r.a,w=p-r.a;  // column p..p+u against limb a..b
  float A=dot(u,u),Bq=dot(u,d),C=std::max(1e-9f,dot(d,d)),D=dot(u,w),E=dot(d,w),den=A*C-Bq*Bq,s=den>1e-9f?sat((Bq*E-C*D)/den):0,t=sat((Bq*s+E)/C);s=sat((Bq*t-D)/A);if(j&1){s=(.58f*k+.25f*k)/(reach+.25f*k);t=sat((Bq*s+E)/C);}   // then the crown by itself: it can hit where the stalk does not
  V x=p+u*s,y=r.a+d*t,g=x-y;float R=lerp(r.ra,r.rb,t),need=R+fatAt(s*(reach+.25f*k)-.25f*k)+.02f-len(g);
  if(need>0){V side{g.x,0,g.z};float sl=len(side);if(sl<1e-3f){side=V{-d.z,0,d.x};sl=std::max(1e-4f,len(side));}side=side/sl;const float over=sat((y.y-foot.y)/(.55f*k));   // overhead: sink; beside: lean away
   up=norm(up+side*(std::min(need,.30f)*(1.05f-.55f*over)/std::max(.35f,reach*s+.2f)));h-=need*(.18f+.62f*over);}
  if(open){float rr=std::hypot(y.x-at.x,y.z-at.z),lobe=h+.06f*k,gap=y.y-R-lobe-.02f;if(gap<0&&rr<.62f*k+R)h+=gap*ss(.62f*k+R,.40f*k+R*.6f,rr);}                      // never rests inside an open corolla
  if(up.y<.45f){V o{up.x,0,up.z};o=norm(o)*.893f;up={o.x,.45f,o.z};}h=std::max(h,at.y-1.9f);}
}
// The last fraction of a millimetre is settled on the drawn floret itself. One that stands just short of a foot leans in and touches it;
// then it is nudged aside or down until none of its points lies in a limb.
V giveWay(const Stamp&st,const Basis&g,float k,const std::vector<Rod>&rods){
 std::vector<const Rod*> near;V move{0,0,0};auto foot=[](const Rod&r,V p){V d=r.b-r.a;return sat(dot(p-r.a,d)/std::max(1e-9f,dot(d,d)));};
 for(auto&r:rods){V m=g.p+g.y*(.1f*k);float t=foot(r,m);if(len(m-(r.a+(r.b-r.a)*t))<std::max(r.ra,r.rb)+1.05f*k)near.push_back(&r);}
 if(near.empty())return move;
 {float least=1;V to{0,0,0};for(auto&s:st.skin){const V p=g.p+g.vec(s.first)*k;for(const Rod*r:near){if(!r->foot)continue;const float t=foot(*r,p);const V w=p-(r->a+(r->b-r->a)*t);const float d=len(w),e=d-lerp(r->ra,r->rb,t)-s.second*k;if(e<least){least=e;to=w/std::max(1e-5f,d);}}}
  if(least>.014f)move-=to*((least-.014f)*ss(.27f,.17f,least));}
 for(int pass=0;pass<18;pass++){
  float worst=0;V n{0,-1,0},along{1,0,0},at=g.p+move;
  for(auto&s:st.skin){const V p=at+g.vec(s.first)*k;for(const Rod*r:near){const float t=foot(*r,p),R=lerp(r->ra,r->rb,t)+.012f+s.second*k;const V w=p-(r->a+(r->b-r->a)*t);const float d2=dot(w,w);if(d2>=R*R)continue;const float d=std::sqrt(d2);if(R-d>worst){worst=R-d;n=d>1e-5f?w/d:V{0,-1,0};along=r->b-r->a;}}}
  if(worst<=0)break;
  V go=n;if(go.y>0){go.y=0;if(len(go)<.3f){go=V{-along.z,0,along.x};if(dot(go,n)<0)go=go*-1.f;if(len(go)<1e-5f)go={1,0,0};}go=norm(go);}
  move+=go*((worst+.002f)/std::max(.35f,dot(go,n)));
  const float side=std::hypot(move.x,move.z);if(side>.26f){move.x*=.26f/side;move.z*=.26f/side;}if(side>.26f||pass>8)move.y-=worst+.004f;   // held on both sides: down
 }
 return move;
}
void stamp(const Seat&q,Tri*t,Ball*b){
 auto pt=[&](V v){return q.b.p+q.b.vec(v)*q.k;};
 for(auto&i:q.s->t){Tri o{pt(i.a),pt(i.b),pt(i.c),q.b.vec(i.na),q.b.vec(i.nb),q.b.vec(i.nc),i.mat};o.mat.color=tint(o.mat.color,q.shade);*t++=o;}
 for(auto&i:q.s->b){Ball o{pt(i.p),i.r*q.k,i.mat};*b++=o;}
}
// ---- one echinate pollen grain: a ball with a spine on every vertex of a subdivided icosahedron
const std::vector<Tri>& grain(){
 static const std::vector<Tri> G=[]{
  const float f=1.618034f;std::vector<V> v={{-1,f,0},{1,f,0},{-1,-f,0},{1,-f,0},{0,-1,f},{0,1,f},{0,-1,-f},{0,1,-f},{f,0,-1},{f,0,1},{-f,0,-1},{-f,0,1}};for(auto&q:v)q=norm(q);
  const int F[20][3]={{0,11,5},{0,5,1},{0,1,7},{0,7,10},{0,10,11},{1,5,9},{5,11,4},{11,10,2},{10,7,6},{7,1,8},{3,9,4},{3,4,2},{3,2,6},{3,6,8},{3,8,9},{4,9,5},{2,4,11},{6,2,10},{8,6,7},{9,8,1}};
  std::vector<Tri> o;Mat m=mat({.93f,.65f,.065f},.55f,PETAL,.25f,.045f),tip=mat({.95f,.70f,.15f},.45f,PETAL,.4f,.045f);std::vector<V> at=v;
  auto face=[&](V a,V b,V c){o.push_back({a*.8f,b*.8f,c*.8f,a,b,c,m});};
  for(auto&k:F){V a=v[k[0]],b=v[k[1]],c=v[k[2]],x=norm(a+b),y=norm(b+c),z=norm(c+a);face(a,x,z);face(x,b,y);face(z,y,c);face(x,y,z);
   for(V q:{x,y,z}){bool had=false;for(V w:at)had|=len(w-q)<.01f;if(!had)at.push_back(q);}}
  for(V d:at){V x=norm(cross(d,std::fabs(d.y)<.9f?V{0,1,0}:V{1,0,0})),y=cross(d,x);V r[3];for(int i=0;i<3;i++)r[i]=d*.77f+(x*std::cos(i*TAU/3)+y*std::sin(i*TAU/3))*.15f;
   for(int i=0;i<3;i++){V a=r[i],b=r[(i+1)%3],n0=norm(a-d*.77f+d*.2f),n1=norm(b-d*.77f+d*.2f);o.push_back({a,b,d*1.18f,n0,n1,norm(n0+n1),tip});}}
  return o;}();
 return G;
}
void spiky(std::vector<Tri>&out,V p,float r,int seed,float shade){
 V k=norm(V{rs(seed,1),rs(seed,2),rs(seed,3)}+V{0,.01f,0});float a=TAU*rnd(seed,4);
 for(auto&t:grain()){Tri o{p+spin(t.a,k,a)*r,p+spin(t.b,k,a)*r,p+spin(t.c,k,a)*r,spin(t.na,k,a),spin(t.nb,k,a),spin(t.nc,k,a),t.mat};o.mat.color=tint(o.mat.color,shade);out.push_back(o);}
}

// ---- nectar: a closed drop in the throat. The film climbs the wall, clings to the tongue and rings when it lets go.
void nectar(std::vector<Tri>&out,const Bloom&B,const Basis&seat){
 constexpr float R0=.352f;constexpr int NU=72,NR=30,NB=8;V tip=local(seat,B.tip);
 float lap=(B.t-LAP_FROM)/LAP_PERIOD,ph=lap-std::floor(lap);bool on=lap>=0&&lap<LAPS;float since=on||(lap>=LAPS&&lap<LAPS+2)?(lap>=LAPS?lap-LAPS+1:ph)-.515f:-1; // tip leaves .515 of a lap after it enters
 float neck=on?ss(0,.10f,ph)*ss(.60f,.50f,ph):0,ring=since>0?.030f*std::exp(-since*5.f):0,level=lerp(-.075f,0.f,B.fill);
 auto y=[&](float r,float x,float z){float d=std::hypot(x-tip.x,z-tip.z);
  float h=level+.080f*std::exp(-(R0-r)/.055f)+neck*.075f*std::exp(-d/.055f)+ring*std::cos(d*34-since*21)*std::exp(-d*3.2f);
  return h+.0035f*std::sin(9*x+B.t*3)*std::cos(11*z-B.t*2.3f);};
 Grid g(NU,NR+NB,true);
 for(int v=0;v<=NR+NB;v++)for(int u=0;u<=NU;u++){float a=TAU*(u%NU)/NU;
  if(v<=NR){float r=R0*std::max(.002f,std::pow(float(v)/NR,.8f)),x=r*std::cos(a),z=r*std::sin(a);g.at(u,v)={x,y(r,x,z),z};}
  else{float q=float(v-NR)/NB,r=R0*std::max(.002f,std::cos(q*PI*.5f));V e=g.at(u,NR);g.at(u,v)={r*std::cos(a),e.y-.42f*std::sin(q*PI*.5f),r*std::sin(a)};}}
 g.normals();for(int v=0;v<=NR+NB;v++)for(int u=0;u<=NU;u++){size_t i=size_t(v)*(NU+1)+u;V want=v<NR?V{0,1,0}:g.at(u,v)+V{0,.1f,0};if(dot(g.n[i],want)<0)g.n[i]=-g.n[i];g.n[i]=seat.vec(g.n[i]);g.p[i]=seat.pt(g.p[i]);}
 Mat m=mat({.97f,.84f,.44f},.02f,NECTAR,.4f,.030f);size_t from=out.size();g.emit(out,[&](float,float){return m;});
 for(size_t i=from;i<out.size();i++){Tri&t=out[i];if(dot(cross(t.b-t.a,t.c-t.a),t.na+t.nb+t.nc)<0){std::swap(t.b,t.c);std::swap(t.nb,t.nc);}}
}

void plant(std::vector<Tri>&T,std::vector<Strand>&H,const Bloom&B,const Basis&f){
 const int L=B.lod;V top=f.pt({0,-3.0f,0}),foot{B.c.x-14,B.ground,B.c.z-26},down=-f.y;
 V a=top+down*95,b=foot+V{-3,110,-4};auto c=[&](float q){float g=1-q;return top*(g*g*g)+a*(3*q*g*g)+b*(3*q*q*g)+foot*(q*q*q);};
 const V green{.105f,.200f,.034f};const int sg=meadow::kit::GRASS_;
 // seven ribs with paler furrows between them; reddish where the sun has caught it, towards the foot
 tube(T,L?(L>1?6:14):56,L?(L>1?10:40):130,c,[&](float q,float an){return (1.18f+.5f*q+.7f*gauss(q/.012f)+(L?0:.035f*noise(q*46,B.seed+3)))*(1+(L>1?0:.055f*std::cos(7*an)+(L?0:.012f*std::cos(21*an+2*q))));},
  [&](float u,float v){const float rib=.5f+.5f*std::cos(7*TAU*u),red=.5f*ss(.25f,.95f,v)*ss(-.2f,.7f,noise(u*9+v*5,B.seed+5));return mat(tint(mix(mix(V{.15f,.245f,.06f},green,rib),V{.15f,.095f,.045f},red*rib),(1-.25f*v)*(1+.07f*noise(v*70,B.seed+6))),.46f,LEAF,L>1?.15f:skinned(.15f,sg,B.seed),.04f);},L<2);
 // receptacle: closes the disk from below, and gives the gaps between the florets a warm dark floor
 {int nu=L?24:64,nv=L?8:22;Grid g(nu,nv,true);for(int v=0;v<=nv;v++)for(int u=0;u<=nu;u++){float q=float(v)/nv,an=TAU*(u%nu)/nu,r,y;if(q<.7f){r=B.R*.955f*std::max(.001f,q/.7f);y=dome(B.R,r)-.95f;}else{float w=(q-.7f)/.3f;r=B.R*.955f*std::cos(w*1.42f);y=dome(B.R,B.R*.955f)-.95f-2.3f*std::sin(w*1.5f);}
   g.at(u,v)=f.pt({r*std::cos(an),y,r*std::sin(an)});}g.normals();g.emit(T,[&](float,float v){return v<.7f?mat({.25f,.135f,.013f},.8f,DIFFUSE):mat(mix(V{.22f,.15f,.025f},V{.115f,.185f,.042f},ss(.70f,.78f,v)),.7f,DIFFUSE);});}
 // bracts, three overlapping rows with papery brown margins
 int rows=L>1?1:3,per=L>1?13:21;for(int r=0;r<rows;r++)for(int k=0;k<per;k++){int sd=B.seed*977+r*41+k;float an=TAU*(k+.5f*r+.15f*rs(sd,1))/per;V d{std::sin(an),0,std::cos(an)},s{std::cos(an),0,-std::sin(an)};
  int nu=L?4:12,nv=L?4:18;Grid g(nu,nv,false);float len=(6.15f-r*1.15f)*(1+.05f*rs(sd,2));const float curl=-.28f*rnd(sd,3);for(int v=0;v<=nv;v++)for(int u=0;u<=nu;u++){float q=float(v)/nv,w=2.f*u/nu-1,wd=1.55f*std::sqrt(std::max(0.f,1-q*q*q))*(.7f+.5f*q);
   V p=d*(3.6f+r*.4f+len*std::sin(q*1.45f)*1.08f)+s*(w*wd)+V{0,-4.05f-r*.16f+q*q*1.35f-.22f*w*w+(L?0:curl*q*q*q+.05f*gauss(w/.16f)*(1-q)-.05f*std::sin(q*9+sd)*w*w),0};if(!L)p+=s*(.10f*q*q*noise(v*1.7f,sd+9));g.at(u,v)=f.pt(p);}
  g.normals();if(L<2)g.veined([](float v){return .92f*v;});g.emit(T,[&](float u,float v){float w=std::fabs(2*u-1),rag=.07f*noise(v*13+(u>.5f?40:0),sd+4),e=std::max(ss(.70f,.95f,w+rag),ss(.84f,.99f,v+rag));   // green keel, brown papery rim
   return mat(tint(mix(mix(V{.145f,.245f,.055f},V{.105f,.20f,.036f},ss(.05f,.5f,w)),V{.21f,.115f,.05f},e),1+.10f*rs(sd,5)),lerp(.46f,.62f,e),LEAF,L>1?.3f:skinned(lerp(.24f,.5f,e),sg,sd));});}
 // leaves, long and deeply lobed, each with its own faults: the shared modelled leaf, so side veins, tissue and net agree with the shader
 const int leaves=L>1?3:6;for(int k=0;k<leaves;k++){const int sd=B.seed*313+k;const float q=.22f+.13f*k,an=GOLDEN*k+.8f;const V o=c(q),z=norm(V{std::sin(an),.62f,std::cos(an)}),x=norm(cross(V{0,1,0},z));
  meadow::kit::Rng r{uint32_t(sd)};foliage::Blade l;l.len=36+16*rnd(sd,1)+12*q;l.width=.34f+.06f*rnd(sd,2);l.petiole=5;l.lobes=5;l.cleft=.40f+.10f*rnd(sd,3);l.point=.45f+.2f*rnd(sd,4);l.spread=.55f;l.foot=.07f;l.belly=.52f;
  l.bend=.75f+.35f*rnd(sd,5);l.sway=.16f*rs(sd,6);l.twist=.35f*rs(sd,7);l.fold=.20f;l.droop=.18f;l.pucker=.011f;l.ruffle=.24f;l.roll=.6f;l.color=mix(V{.092f,.180f,.030f},V{.125f,.215f,.042f},rnd(sd,8));l.age=.25f+.45f*q;l.bites=k==2||k==5;l.fine=L;
  foliage::blade(T,Basis{o,x,cross(z,x),z},l,r);}
 if(!L)for(int i=0;i<900;i++){float q=std::pow(rnd(i,B.seed,5),1.6f)*.5f,an=TAU*rnd(i,B.seed,6);V p=c(q),t=norm(c(q+.01f)-p),x=norm(cross(t,V{.2f,.1f,1})),n=x*std::cos(an)+cross(t,x)*std::sin(an);p+=n*(1.16f+.5f*q);float l=.35f+.5f*rnd(i,B.seed,7);
  H.push_back({p,p+n*(l*.35f),p+n*(l*.7f)+t*(l*.1f),p+n*l+t*(l*.25f),.016f,.005f,mat({.62f,.66f,.46f},.35f,FUR)});}
}
}  // namespace

Basis bloomFrame(const Bloom&B){
 V n=norm(B.up),w=yard::wind(yard::FLOWER+B.c,B.t);float s=std::min(1.f,-B.ground/300)*.55f;
 Basis f;V x0=norm(cross(n,V{0,0,1}));V z0=cross(x0,n);float a=B.yaw,c=std::cos(a),k=std::sin(a);f.x=x0*c-z0*k;f.z=x0*k+z0*c;f.y=n;
 V lean=f.vec({B.lean.x,0,B.lean.z})*(.0065f*B.weight)+w*(s*.0065f);   // tips towards the load and with the gusts
 V up=norm(n+lean),ax=cross(n,up);float sn=len(ax);if(sn>1e-6f){ax=ax/sn;float g=std::asin(std::min(1.f,sn));f.x=spin(f.x,ax,g);f.y=spin(f.y,ax,g);f.z=spin(f.z,ax,g);}
 f.p=B.c+w*s+V{0,-2.3f*B.weight,0}+lean*9;return f;
}
float bloomHeight(const Bloom&B,float x,float z){
 float r=std::sqrt(x*x+z*z);if(r<B.R*.93f)return domeAt(B,x,z)+.02f;
 float h=0;if(rayAt(petals(B),x,z,h))return h;return domeAt(B,x,z);
}
namespace {
// Line of sight from the lens of shot 8 to the tongue: the florets that would stand in front of the shaft are younger, their pollen columns still short.
struct Sight{V mouth,tip,eye[2];};const Sight& sight();
void keepClear(float x,float z,float&h,float&k){
 const Sight&q=sight();float top=1e9f;for(const V&e:q.eye)for(int i=0;i<=20;i++){const V s=mix(q.mouth,q.tip,i/20.f*.93f);const float dx=e.x-s.x,dz=e.z-s.z,t=((x-s.x)*dx+(z-s.z)*dz)/(dx*dx+dz*dz);if(t<.012f||t>.6f)continue;
  if(std::hypot(x-s.x-dx*t,z-s.z-dz*t)<.34f*k+.16f)top=std::min(top,s.y+(e.y-s.y)*t-.24f);}
 constexpr float TALL=.74f;if(h+TALL*k<=top)return;k=std::max(.60f*k,(top-h)/TALL);h-=std::min(.30f,std::max(0.f,h+TALL*k-top));
}
}
void daisy(Scene&S,const Bloom&B){
 const Basis f=bloomFrame(B);const int L=std::min(3,std::max(0,B.lod));const Detail&D=DETAIL[L];
 std::vector<Petal> P=petals(B);
 {std::vector<std::vector<Tri>> parts(P.size());
#pragma omp parallel for schedule(dynamic)
  for(int k=0;k<int(P.size());k++){const Petal&q=P[k];const Cut cut=cutOf(q,B,L);const bool near=cut.near;const Detail&d=cut.d;
   auto along=[&](float v){return rowAt(cut,L,v);};const float skin=skinned(.70f,meadow::kit::SILK_,q.id);
   Grid g(d.pu,d.pv,false);for(int v=0;v<=d.pv;v++)for(int u=0;u<=d.pu;u++)g.at(u,v)=f.pt(rayPoint(q,B,along(float(v)/d.pv),2.f*u/d.pu-1,L<2,near));
   const bool silk=L<2&&!near;g.normals();if(silk)g.veined(along,-1);parts[k].reserve(size_t(d.pu)*d.pv*2+size_t(d.pv)*24);g.emit(parts[k],[&](float u,float v){int i=int(u*d.pu),j=int(v*d.pv);   // the colour is dithered between rows, so the mesh never shows as bands
    Mat m=rayMat(q,along(sat(v+1.5f*rs(i,j,q.id)/d.pv)),std::max(-1.f,std::min(1.f,2*(u+.35f*rs(j,i,q.id+7)/d.pu)-1)),near);if(silk)m.extra=skin;return m;});
   if(L<2)for(int e=0;e<2;e++){const int nu=near?8:5;Grid h(nu,d.pv,true);          // the blade is about 0.09 mm thick: a rolled rim catches the light
    for(int v=0;v<=d.pv;v++){int c=e?d.pu:0,i=e?d.pu-1:1;V o=g.at(c,v),in=norm(g.at(i,v)-o+V{0,1e-6f,0}),t=norm(g.at(c,std::min(d.pv,v+1))-g.at(c,std::max(0,v-1))),n=norm(cross(t,in)),s=cross(n,t);float r=.046f*(1+.16f*noise(v*.9f,q.id+e))*ss(1.f,.96f,float(v)/d.pv)+.004f;
     for(int u=0;u<=nu;u++){float a=TAU*(u%nu)/nu;h.at(u,v)=o+(s*std::cos(a)+n*std::sin(a))*r;}}
    h.normals();h.emit(parts[k],[&](float,float v){Mat m=rayMat(q,along(v),e?1.f:-1.f);m.color=tint(m.color,1.06f);m.rough=.42f;return m;});}}
  size_t n=0;for(auto&v:parts)n+=v.size();S.tris.reserve(S.tris.size()+n);for(auto&v:parts)append(S.tris,v);}
 if(L==3){Grid g(8,3,true);for(int v=0;v<=3;v++)for(int u=0;u<=8;u++){float r=B.R*std::max(.01f,v/3.f),a=TAU*(u%8)/8;g.at(u,v)=f.pt({r*std::cos(a),B.R*.30f*(1-(v/3.f)*(v/3.f)),r*std::sin(a)});}
  g.normals();g.emit(S.tris,[&](float,float v){return mat(mix(GOLD,AMBER,v*.5f),.7f,DIFFUSE);});if(B.plant){std::vector<Tri> t;Bloom q=B;q.lod=2;plant(t,S.strands,q,f);append(S.tris,t);}return;}

 // florets on the golden spiral: closed in the middle, open from the rim inwards
 const Library&lib=library(L);const int N=int(5.55f*B.R*B.R);std::vector<Seat> seats;seats.reserve(N+1);const bool cup=B.nectar.y>-50;int skip=-1;
 auto spot=[&](int i,float&x,float&z){float r=B.R*.985f*std::sqrt((i+.5f)/N),a=GOLDEN*i+B.seed;x=r*std::cos(a);z=r*std::sin(a);return r;};
 if(cup){float best=1e9f;for(int i=0;i<N;i++){float x,z;spot(i,x,z);float d=std::hypot(x-B.nectar.x,z-B.nectar.z);if(d<best){best=d;skip=i;}}}
 for(int i=0;i<N;i++){
  if(i==skip)continue;float x,z,r=spot(i,x,z);
  if(cup){float dx=x-B.nectar.x,dz=z-B.nectar.z,d=std::max(.05f,std::hypot(dx,dz)),push=.46f*gauss(d/1.15f);x+=dx/d*push;z+=dz/d*push;}
  float q=r/B.R,open=ss(.24f,.37f,q+.05f*rs(i,B.seed,1)),h=domeAt(B,x,z)+.05f*rs(i,B.seed,2);
  V out=r>.01f?V{x/r,0,z/r}:V{0,0,0};V up=norm(V{0,1,0}+out*(.10f*q+.62f*ss(.80f,1.f,q))+V{rs(i,B.seed,3),0,rs(i,B.seed,4)}*.07f);float k=(.80f+.24f*q)*(1+.07f*rs(i,B.seed,5));
  if(open<.5f)k*=lerp(.80f,1.f,ss(0,.3f,q));else if(cup&&B.hero)keepClear(x,z,h,k);
  for(auto&p:B.press){float dx=x-p.p.x,dz=z-p.p.z,d=std::sqrt(dx*dx+dz*dz),g=std::exp(-d*d/(p.r*p.r));if(g<.02f||p.p.y>h+.5f)continue;    // pushed down and splayed by a foot
   float near=ss(.5f,.0f,p.p.y-h);V away=d>.02f?V{dx/d,0,dz/d}:V{1,0,0};h=std::min(h,lerp(h,p.p.y-.03f,g*near));up=norm(up+away*(.55f*g*near));if(open>=.5f)h-=.22f*g*near;}
  if(cup){float dx=x-B.nectar.x,dz=z-B.nectar.z,d=std::max(.05f,std::hypot(dx,dz));up=norm(up+V{dx/d,0,dz/d}*(.42f*gauss(d/1.1f)));h-=.20f*gauss(d/1.05f);}
  yield(B.rods,{x,h,z},h,up,k,open>=.5f);
  Seat s;s.b=compose(f,facing({x,h,z},norm(cross(norm(V{std::cos(i*1.7f),0,std::sin(i*1.7f)}),up)),up));{V X=s.b.x,Y=f.vec(up),Z=norm(cross(X,Y));s.b.x=norm(cross(Y,Z));s.b.y=Y;s.b.z=Z;}
  s.k=k;s.shade=(1-.12f*ss(.6f,1.f,q))*(1+.10f*rs(i,B.seed,6));const Library&lb=!(cup&&L==0)?lib:std::hypot(x-B.nectar.x,z-B.nectar.z)<3.2f?library(3):std::hypot(x-B.nectar.x,z-B.nectar.z)>8.f?library(1):lib;s.s=open>.5f?&lb.open[hash(i*7+B.seed)%8]:&lb.bud[std::min(5,int(6*sat((q-.04f)/.30f)))];seats.push_back(s);
 }
 Basis seat;if(cup){V n=norm(V{B.nectar.x,0,B.nectar.z}),up=norm(V{0,1,0}+n*.22f);Seat s;s.b=compose(f,facing(B.nectar,cross(V{up.z,0,-up.x},up),up));seat=s.b;s.b.p=seat.p;s.k=1;s.shade=1;s.s=&lib.cup;seats.push_back(s);}
 if(!B.rods.empty()){auto in=[&](V v){return V{dot(v,f.x),dot(v,f.y),dot(v,f.z)};};const int n=int(seats.size())-cup;
#pragma omp parallel for schedule(dynamic,32)
  for(int i=0;i<n;i++){Seat&s=seats[i];Basis g;g.p=in(s.b.p-f.p);g.x=in(s.b.x);g.y=in(s.b.y);g.z=in(s.b.z);s.b.p+=f.vec(giveWay(*s.s,g,s.k,B.rods));}}
 std::vector<size_t> ot(seats.size()+1,S.tris.size()),ob(seats.size()+1,S.balls.size());for(size_t i=0;i<seats.size();i++){ot[i+1]=ot[i]+seats[i].s->t.size();ob[i+1]=ob[i]+seats[i].s->b.size();}
 S.tris.resize(ot.back());S.balls.resize(ob.back());
#pragma omp parallel for schedule(static)
 for(int i=0;i<int(seats.size());i++)stamp(seats[i],S.tris.data()+ot[i],S.balls.data()+ob[i]);
 std::vector<Tri> T;
 if(cup&&L==0&&B.fill>0){   // extreme macro: the grains near the drop get their spines, and a few have fallen on its lobes
  V n=f.pt(B.nectar);std::vector<Ball> keep;keep.reserve(S.balls.size()-ob[0]);int made=0;
  for(size_t i=ob[0];i<S.balls.size();i++){const Ball&b=S.balls[i];if(made<760&&len(b.p-n)<2.6f){spiky(T,b.p,b.r*1.06f,int(i-ob[0]),.9f+.2f*rnd(int(i-ob[0]),77));made++;}else keep.push_back(b);}
  S.balls.resize(ob[0]);S.balls.insert(S.balls.end(),keep.begin(),keep.end());
  for(int i=0;i<34;i++){float a=TAU/5*(i%5)+.35f*rs(i,3),r=.44f+.22f*rnd(i,4),q=(r-.355f)/.42f,k=.020f+.010f*rnd(i,5);spiky(T,seat.pt({r*std::cos(a),-.16f+q*.47f-.30f*q*q*q+k*.8f,r*std::sin(a)}),k,900+i,.95f+.15f*rnd(i,6));}
  for(int i=0;i<7;i++){float a=TAU/5*(i%5)+.22f*rs(i,13),r=.42f+.12f*rnd(i,14),q=(r-.355f)/.42f,k=.016f+.026f*rnd(i,15);S.ball(seat.pt({r*std::cos(a),-.16f+q*.47f-.30f*q*q*q+k*.35f,r*std::sin(a)}),k,mat({.97f,.84f,.44f},.02f,NECTAR,.4f,.030f));}
 }
 if(cup&&B.fill>0)nectar(T,B,seat);
 if(B.plant)plant(T,S.strands,B,f);append(S.tris,T);
 if(B.dew>0&&L<2){   // dew sits in the folds, larger towards the tips
  int n=int((L?26:64)*B.dew);for(int i=0;i<n;i++){const Petal&q=P[hash(i*31+B.seed)%P.size()];float s=.22f+.72f*std::sqrt(rnd(i,B.seed,41)),w=(i%3?(.36f*(rnd(i,B.seed,42)<.5f?-1:1)+.10f*rs(i,B.seed,43)):.85f*rs(i,B.seed,44));
   V a=rayPoint(q,B,s,w,true),b=rayPoint(q,B,s+.01f,w,true),c=rayPoint(q,B,s,w+.04f,true),nn=norm(cross(c-a,b-a));if(nn.y<0)nn=-nn;
   bool stepped=false;for(auto&p:B.press)stepped|=len(p.p-a)<1.6f;if(stepped)continue;float r=.10f+.40f*std::pow(rnd(i,B.seed,45),2.6f);S.ball(f.pt(a+nn*(r*.42f)),r,mat({.97f,.99f,1.f},.01f,WATER));}}
}

// ---- the hero: where she stands on the flower, in flower-local space
namespace {
const V WAY=norm(V{.80f,0,.60f});                                    // heading, shots 6-8
constexpr float STRIDE=4.8f;
constexpr float SPOT=-.9f;                                          // where she lands, mm along WAY from the middle of the disk
float walked(float film){return .5f*STRIDE*ease(45.02f,STEPS_END,film);} // one gentle step of every foot, 2.4 mm
float clockAt(float film){                                           // action seconds
 if(film>=SIP_OUT)return ((film-LAP_FROM)/LAP_PERIOD+.175f+100)/LAP_RATE;  // lap phase .175 = the tip enters, exactly on the cue
 return SHOT7_SPEED*(film-GROOM_FROM)+15;                              // legs.hpp: a groom cycle starts at multiples of 1.5 s
}
// ---- the landing. Her body (heave and pitch), three sprung leg pairs, the head on its stem and 26 lagging rays are integrated together from
// the first contact, so every load reaches the flower in the instant it appears. Units: her mass 1, mm, film seconds.
constexpr float PAIR[3]={4.25f,.40f,-7.15f},SHARE[3]={.187f,.400f,.413f},COM=-2.f;   // foot pairs and centre of mass along the body; the shares balance about it
constexpr float SINK=14.f,NOSE=.08f,EXTEND=1.f,GIVE=2.3f;             // arrival: mm/s, nose-up. A free leg hangs 1 mm below its stance; her weight lowers the head 2.3 mm
struct Fall{float rise,nose,weight,lean,lift[3],force[3],sway[26];};
constexpr int FALL_HZ=960;constexpr float FALL_END=50.02f;
const std::vector<Fall>& fall(){
 static const std::vector<Fall> T=[]{
  // MF: the part of the head that answers her first touch, in bee masses. Light, and met by stiff hind legs (BRACE, gone in 20 ms), so the head moves off with her feet in the same frame.
  constexpr float MF=.15f,BRACE=30,WF=14.5f,ZF=.27f,WEIGHT=GIVE*WF*WF*(1+MF),KB=WEIGHT/EXTEND;const float CB=2*.62f*std::sqrt(KB),CF=2*ZF*WF*(1+MF);
  float y=EXTEND+NOSE*(COM-PAIR[2]),v=-SINK,th=NOSE,om=0,D=0,Dv=0,q=0,qv=0,ph[26]{},pv[26]{},w[26],side[26];bool held[3]{};float since[3]{};
  Bloom B;const std::vector<Petal> P=petals(B);for(int k=0;k<26;k++){w[k]=TAU*(2.1f+.7f*rnd(P[k].id,9));side[k]=dot(P[k].dir,WAY);}
  std::vector<Fall> out;constexpr int SUB=4;const float dt=1.f/(FALL_HZ*SUB);const int n=int((FALL_END-TOUCHDOWN)*FALL_HZ)+2;
  for(int i=0;i<n*SUB;i++){const float t=i*dt,at=SPOT+walked(TOUCHDOWN+t);float F[3],e[3],sum=0,turn=0,mom=0;
   for(int k=0;k<3;k++){const float arm=PAIR[k]-COM;e[k]=y+D+th*arm;const float de=v+Dv+om*arm,in=EXTEND-e[k];held[k]|=in>=0;F[k]=held[k]?std::max(0.f,SHARE[k]*(KB*in-CB*(k==2?1+BRACE*std::exp(-since[k]/.02f):1)*de)):0;since[k]+=held[k]*dt;sum+=F[k];turn+=F[k]*arm;mom+=F[k]*(at+PAIR[k]);}
   if(i%SUB==0){Fall f;f.rise=y+D-COM*th;f.nose=th;f.weight=D/GIVE;f.lean=q;for(int k=0;k<3;k++){f.lift[k]=held[k]?0:std::max(0.f,e[k]-EXTEND);f.force[k]=F[k]/WEIGHT;}for(int k=0;k<26;k++)f.sway[k]=ph[k];out.push_back(f);}
   const float air=WEIGHT*(1-ss(-.05f,.16f,t)),a=sum+air-WEIGHT,Da=(sum-WEIGHT/GIVE*D-CF*Dv)/MF,qa=WF*WF*(mom/WEIGHT-q)-2*ZF*WF*qv;
   v+=a*dt;y+=v*dt;om+=(turn/9.f-2.5f*om)*dt;th+=om*dt;Dv+=Da*dt;D+=Dv*dt;qv+=qa*dt;q+=qv*dt;
   for(int k=0;k<26;k++){pv[k]+=(-w[k]*w[k]*ph[k]-2*.24f*w[k]*pv[k]+(Da+.0065f*qa*side[k]*20)/20.f)*dt;ph[k]+=pv[k]*dt;}}
  return out;}();
 return T;
}
Fall fallAt(float film){
 const std::vector<Fall>&T=fall();if(film<=TOUCHDOWN){Fall f=T[0];const float up=SINK*(TOUCHDOWN-film);f.rise+=up;for(float&x:f.lift)x+=up;for(float&x:f.force)x=0;return f;}
 const float x=std::min((film-TOUCHDOWN)*FALL_HZ,float(T.size())-1.001f);const int i=int(x);Fall a=T[i];const Fall&b=T[i+1];float*p=&a.rise;const float*r=&b.rise;
 for(size_t k=0;k<sizeof(Fall)/sizeof(float);k++)p[k]=lerp(p[k],r[k],x-i);return a;
}
float weightAt(float film){
 if(film<SIP_OUT)return film<=TOUCHDOWN?0:fallAt(film).weight;
 float w=1;if(film>LIFTOFF-.22f)w+=.30f*ss(LIFTOFF-.22f,LIFTOFF,film);const float s=film-LIFTOFF;return s<0?w:w*std::exp(-2.4f*s)*std::cos(8.5f*s);   // never overtakes her
}
float sweep(float film){float x=(film-GROOM_FROM)/(GROOM_BEAT*.5f),c=x-6*std::floor(x/6);return x<0||c>=2?0:std::sin(PI*(c-std::floor(c)));} // head down into the forelegs
// Level pose on the flower, head not yet aimed at the drop. The landing is added in settle().
Actor stance(float film){
 Actor a;a.lod=0;a.seed=1;a.t=clockAt(film);a.age=.45f;
 if(film<SIP_OUT){
  float d=walked(film);V p=WAY*(SPOT+d);p.y=3.22f;
  float k=sweep(film),g=ss(STEPS_END-.08f,GROOM_FROM+.12f,film),pack=ss(GROOM_FROM+1.8f*GROOM_BEAT,GROOM_FROM+2.1f*GROOM_BEAT,film)*ss(GROOM_FROM+3.05f*GROOM_BEAT,GROOM_FROM+2.8f*GROOM_BEAT,film);
  a.b=facing(p,WAY);a.gait=d/STRIDE;a.walk=ss(45.0f,45.18f,film)*ss(STEPS_END,STEPS_END-.2f,film);a.speed=lerp(.05f,SHOT7_SPEED,ss(44.5f,45.f,film));
  a.deploy=1-ease(TOUCHDOWN+.25f,TOUCHDOWN+1.0f,film);a.beats=2.3*(1-std::exp(-5.0*std::max(0.f,film-TOUCHDOWN)));
  a.work=film>=GROOM_FROM;a.stroke=1-.80f*ease(TOUCHDOWN,TOUCHDOWN+.17f,film)-.20f*ease(TOUCHDOWN+.17f,TOUCHDOWN+.45f,film);   // the beat dies as the legs take her, before the flower carries her down. Each pair eases in by itself, so nothing twitches before the first beat
  a.load=.004f*ss(STEPS_END-.05f,GROOM_FROM-.01f,film)+.09f*ss(GROOM_FROM+1.1f*GROOM_BEAT,GROOM_FROM+2*GROOM_BEAT,film)+.756f*ss(GROOM_FROM+2*GROOM_BEAT,GROOM_FROM+3*GROOM_BEAT,film);   // she arrives with empty baskets
  a.pitch=-.06f*g-.12f*k;a.yaw=g*(.06f*std::sin(1.9f*(film-46))+(film-GROOM_FROM<.5f*GROOM_BEAT?.08f:-.08f)*k);
  a.abdomen=-.05f+.03f*std::sin(film*5.2f)-.05f*pack;   // breathing
  a.b.p.y-=.05f*k;return a;
 }
 V p=WAY*3.32f;p.y=2.98f;a.b=facing(p,norm(WAY+V{0,-.045f,0}));a.speed=SHOT8_SPEED;a.load=.85f;
 float in=ease(SIP_OUT-.15f,LAP_FROM-.04f,film),out=ease(SIP_IN,SIP_IN+.45f,film);a.sip=.96f*in*(1-out);
 a.pitch=lerp(.02f,.27f,ease(SIP_OUT-.3f,SIP_OUT+.55f,film))-.12f*out;a.abdomen=-.04f+.045f*std::sin((film-LAP_FROM)/LAP_PERIOD*TAU*.5f)*(1-out);
 a.deploy=ease(WINGS_ON-.28f,WINGS_ON+.06f,film);float w=std::max(0.f,film-WINGS_ON);a.beats=230*SHOT8_SPEED*(w<.2f?w*w*2.5:w-.1);a.flight=ease(LIFTOFF+.18f,LIFTOFF+.68f,film);   // the legs push first and hang only once there is room below
 a.stroke=.68f*ss(WINGS_ON-.05f,LIFTOFF-.05f,film)+.62f*ss(LIFTOFF+.14f,LIFTOFF+.42f,film)-.3f*ss(LIFTOFF+.5f,LIFTOFF+.9f,film);   // a shallow beat while the florets are close below, full depth once she has risen
 a.b.p.y+=.14f*ss(LIFTOFF-.25f,LIFTOFF,film)-.10f*gauss((film-LIFTOFF+.20f)/.09f);   // crouch, then spring
 return a;
}
V nectarSpot(){static const V p=[]{Actor a=stance(52.0f);a.still=true;return tongueContact(a);}();return p;}
float fillAt(float film){return 1-.75f*sat((film-LAP_FROM)/(LAPS*LAP_PERIOD));}
V nectarUp(){V c=nectarSpot(),n=norm(V{c.x,0,c.z});return norm(V{0,1,0}+n*.22f);}   // axis of the open floret, as daisy() seats it
// The same pose with the tongue aimed: head and reach are solved so its contact point lies .03 mm under the liquid level of this frame.
Actor stand(float film){
 Actor a=stance(film);if(film<SIP_OUT)return a;
 const float w=ease(SIP_OUT-.15f,LAP_FROM-.04f,film)*(1-ease(SIP_IN,SIP_IN+.45f,film));if(w>0)aimTongue(a,nectarSpot()+nectarUp()*(lerp(-.075f,0.f,fillAt(film))-.03f),w);return a;
}
// The pose with the landing in it: raised and nose-up as the simulation has her. The feet are placed in the level frame, so they do not slide with this.
Actor settle(float film){
 Actor a=stand(film);if(film>=SIP_OUT)return a;const Fall f=fallAt(film);a.b.p.y+=f.rise;const float c=std::cos(f.nose),s=std::sin(f.nose);const V y=a.b.y,z=a.b.z;a.b.z=z*c+y*s;a.b.y=y*c-z*s;a.pitch-=.7f*f.nose;return a;
}
Bloom loaded(float film);
const Sight& sight(){static const Sight q=[]{
 Sight o;const Actor a=stand(52.3f);o.mouth=mouthPoint(a);o.tip=nectarSpot();const V fw=a.b.z,rt=-a.b.x,face=head(a).p;const Bloom R=loaded(52.f);const Basis b=bloomFrame(R);const V up{b.x.y,b.y.y,b.z.y};
 const V side=norm(norm(fw*.60f+rt*.80f+up*.30f)+fw*.08f);o.eye[0]=mix(face,o.tip,.64f)+side*14.8f;o.eye[1]=mix(face,o.tip,.80f)+side*12.4f;return o;}();return q;}
Bloom loaded(float film){                                            // the flower as it moves: wind, dip, lean and lagging rays. No contacts yet
 Bloom B;B.t=film;B.hero=true;B.weight=weightAt(film);
 if(film>=SIP_OUT){B.lean=WAY*3.32f;return B;}
 if(film>TOUCHDOWN){const Fall f=fallAt(film);B.lean=WAY*(f.weight>1e-5f?f.lean/f.weight:SPOT+PAIR[2]);B.sway.assign(f.sway,f.sway+26);}
 return B;
}
// The drawn surface under a point: floret level on the disk, the ray itself beyond it.
void ground(const Bloom&B,const std::vector<Petal>&P,V&q,V&n){
 auto h=[&](float x,float z){float r=std::sqrt(x*x+z*z),y=domeAt(B,x,z)+.03f,g;if(r>B.R*.90f&&rayAt(P,x,z,g)&&(r>B.R*.97f||g>y))y=g;return y;};
 const float e=.12f,x1=h(q.x+e,q.z),x0=h(q.x-e,q.z),z1=h(q.x,q.z+e),z0=h(q.x,q.z-e);q.y=h(q.x,q.z);n=norm(V{std::max(-.8f,std::min(.8f,(x0-x1)/(2*e))),1,std::max(-.8f,std::min(.8f,(z0-z1)/(2*e)))});
}
int legOf(V flat){return (flat.z>2.2f?0:flat.z<-3.6f?4:2)+(flat.x<0);}
Basis within(const Basis&f,const Basis&b){auto dir=[&](V v){return V{dot(v,f.x),dot(v,f.y),dot(v,f.z)};};return {local(f,b.p),dir(b.x),dir(b.y),dir(b.z)};}
LegSolid solidIn(const Bloom&B,const Basis&b,float scale){           // b: her thorax in flower space
 auto R=std::make_shared<const Relief>(B,petals(B),b.p-b.z*1.5f);
 return [R,b,scale](V p,V&n){V q=b.pt(p*scale);float gx,gz,h=R->at(q.x,q.z,gx,gz);V m=norm(V{-gx,1,-gz});n={dot(m,b.x),dot(m,b.y),dot(m,b.z)};return (q.y-h)*m.y/scale;};
}
FootSurface groundUnder(const Bloom&B,const Basis&l){                 // whatever lies below her feet now
 auto P=std::make_shared<const std::vector<Petal>>(petals(B));
 return [P,B,l](V flat,V&p,V&n){V q=l.pt(flat),m;ground(B,*P,q,m);p=local(l,q);n={dot(m,l.x),dot(m,l.y),dot(m,l.z)};return true;};
}
}  // namespace

Impact heroImpact(float film){
 Impact I{};I.weight=weightAt(film);if(film>=SIP_OUT)return I;const Fall f=fallAt(film);I.rise=f.rise;I.nose=f.nose;for(int i=0;i<6;i++)I.lift[i]=f.lift[i/2];for(int k=0;k<3;k++)I.force[k]=f.force[k];return I;
}
FootSurface bloomSurface(const Bloom&B,const Actor&a){
 if(B.placed){                                                        // fixed points of the flower, seen from the body they were solved for
  const std::array<Foothold,6> F=B.feet;const Basis b=B.body;const float k=a.scale;
  return [F,b,k](V flat,V&p,V&n){const Foothold&f=F[legOf(flat)];p=local(b,f.p+(V{0,1,0}-f.n)*f.lift)/k;n={dot(f.n,b.x),dot(f.n,b.y),dot(f.n,b.z)};return true;};
 }
 return groundUnder(B,within(bloomFrame(B),a.b));
}
LegSolid bloomSolid(const Bloom&B,const Actor&a){return solidIn(B,within(bloomFrame(B),a.b),a.scale);}
LegGround bloomGround(const Bloom&B,const Actor&a){LegGround G;G.foot=bloomSurface(B,a);G.solid=bloomSolid(B,a);if(B.placed)for(int i=0;i<6;i++)G.lift[i]=B.feet[i].lift/a.scale;return G;}
Bloom heroBloom(float film){
 Bloom B=loaded(film);if(film<APPROACH-.05f)return B;
 if(film>=SIP_OUT-.001f){Actor a=stand(film);B.nectar=nectarSpot();B.fill=fillAt(film);B.tip=tongueTip(a);B.touch=a.sip>.5f?1:0;}
 if(film>LIFTOFF+.5f)return B;
 Actor a;LegGround G;
 if(film<=LIFTOFF){
  const Actor flat=stand(film);a=settle(film);const std::vector<Petal> P=petals(B);const Fall f=fallAt(std::min(film,FALL_END-.01f));std::array<Foothold,6>&F=B.feet;
  FootSurface take=[&](V v,V&p,V&n){Foothold&h=F[legOf(v)];h.p=flat.b.pt(v);ground(B,P,h.p,h.n);p=v;n={0,1,0};return true;};legPose(flat,&take);
  for(int i=0;i<6;i++)F[i].lift=film<SIP_OUT?f.lift[i/2]:0;
  B.placed=true;B.body=a.b;
 }else{a=heroPerch(film);a.b=within(bloomFrame(B),a.b);}
 if(film<TOUCHDOWN-.2f)return B;
 G.foot=B.placed?bloomSurface(B,a):groundUnder(B,a.b);                // the legs are solved in flower space
 G.solid=solidIn(B,a.b,a.scale);if(B.placed)for(int i=0;i<6;i++)G.lift[i]=B.feet[i].lift;
 for(const LegLimb&l:legLimbs(a,G)){V p=a.pt(l.a),q=a.pt(l.b);if(std::min(p.y-l.ra,q.y-l.rb)<2.4f)B.rods.push_back({p,q,l.ra,l.rb,l.part>=LEG_TARSUS});}
 for(const LegPose&l:legPose(a,G)){V p=a.pt(l.toe);if(p.y-domeAt(B,p.x,p.z)<.7f)B.press.push_back({p,.52f,.12f});}
 if(a.sip>.05f&&film>=SIP_OUT)B.rods.push_back({mouthPoint(a),tongueContact(a),.22f,.18f});   // drawn .20 with its bow, .22 with hairs
 return B;
}
Actor heroPerch(float film){
 Actor a=settle(film);const Bloom B=loaded(film);
 if(film<=LIFTOFF){a.b=compose(bloomFrame(B),a.b);return a;}
 // off the flower: up, round to the right and away into the light, towards the heading shot 9 opens with
 Actor h=stand(LIFTOFF);Bloom F;F.t=LIFTOFF;F.weight=weightAt(LIFTOFF);F.lean=B.lean;Basis from=compose(bloomFrame(F),h.b);
 float s=film-LIFTOFF,turn=ease(.20f,1.10f,s);V z0=from.z,z1=norm(V{.17f,.10f,-.98f});float a0=std::atan2(z0.x,z0.z),a1=std::atan2(z1.x,z1.z),an=lerp(a0,a1,turn);
 V z=norm(V{std::sin(an),lerp(z0.y/std::hypot(z0.x,z0.z),.34f*(1-.5f*turn),ss(.10f,.46f,s)),std::cos(an)}),   // keeps the slope she stood on, and noses up only once the abdomen has room
   up=norm(mix(from.y,V{0,1,0},ss(.08f,.4f,s))-V{std::cos(an),0,-std::sin(an)}*(.42f*std::sin(PI*sat((s-.12f)/.83f))));
 V p=from.p+V{0,1,0}*(25*(s-.045f*(1-std::exp(-s/.045f)))+35*s*s)+V{std::sin(a0),0,std::cos(a0)}*(8*std::max(0.f,s-.12f)*ss(.10f,.35f,s)*(1-turn))+V{.17f,0,-.98f}*(44*s*s*s);a.b=facing(p,z,up);return a;
}
void heroInsect(Scene&S,const Actor&a,const Bloom&B,float dust){
 size_t from=S.strands.size();shell(S,a);size_t to=S.strands.size();
 optics(S,a);legsOver(S,a,bloomGround(B,a));wings(S,a);
 // pollen caught in the pile: grains sit on real hairs, thickest on the face, breast and flanks
 if(dust<=0||a.lod>1||to==from)return;size_t n=to-from;const int most=2600;
 for(int i=0;i<most;i++){float here=ss(float(i)/most,float(i)/most+.03f,dust*1.03f);if(here<.05f)break;const Strand&h=S.strands[from+size_t(double(hash(i*2+1))/4294967296.0*n)];if(h.mat.kind!=FUR||len(h.p3-h.p0)<.12f*a.scale)continue;
  V q=local(a.b,h.p1)/a.scale;float likes=.10f+.9f*std::max(ss(1.2f,2.2f,q.z),ss(.5f,-.7f,q.y));likes*=lerp(.25f,1.f,ss(-6.f,-1.f,q.z));if(rnd(i,501)>likes)continue;
  int c=1+int(3.2f*rnd(i,502)*rnd(i,503)+.4f);float f=.35f+.6f*rnd(i,504);V p=mix(h.p1,h.p3,f);for(int k=0;k<c;k++){float r=(.017f+.014f*rnd(i,505,k))*a.scale*here;V e=norm(V{rs(i,506,k),rs(i,507,k),rs(i,508,k)}+V{0,.01f,0});S.ball(p+e*(r*.9f+k*.012f),r,mat(tint({.93f,.60f,.05f},.85f+.3f*rnd(i,509,k)),.62f,POLLEN,.2f));}}
}

namespace {
// Loose grains sink at a few mm per second and are carried by the breeze; they come to rest on what is below.
void drift(Scene&S,const Bloom&B,const Basis&f,float film){
 for(int j=0;j<4;j++){float t0=PUFFS[j],s=film-t0;if(s<0||s>1.5f)continue;Actor a=heroPerch(t0);Bloom q=heroBloom(t0);auto L=legPose(a,bloomGround(q,a));
  for(int i=0;i<150;i++){int e=j<2?0:j<3?2:4;V o=mix(a.pt(L[e+(i&1)].toe),a.pt(j<2?V{0,-.7f,3.3f}:j<3?V{0,-1.5f,0}:V{-1.4f,-1.6f,-3.2f}),rnd(i,j,61));V v=norm(V{rs(i,j,62),.35f+rs(i,j,63),rs(i,j,64)}+a.b.z*.35f)*(9*std::pow(rnd(i,j,65),1.5f)+1);
   V p=o+V{rs(i,j,66),rs(i,j,67),rs(i,j,68)}*.22f+v*((1-std::exp(-6*s))/6)+V{.9f*s+.22f*noise(s*3+i,71),-(6.5f+6*rnd(i,j,69))*s,.5f*s+.22f*noise(s*3+i,72)};
   float r=.015f+.014f*rnd(i,j,70);V l=local(f,p);float h=std::hypot(l.x,l.z)<B.R*.95f?domeAt(B,l.x,l.z)+.10f:-9;if(l.y<h){l.y=h;p=f.pt(l);}r*=ss(1.5f,1.1f,s);if(r>.004f)S.ball(p,r,mat({.95f,.66f,.09f},.6f,POLLEN,.2f));}}
}
void motes(Scene&S,V c,float span,float r,int n,float film){
 for(int i=0;i<n;i++){V p=c+V{rs(i,81)*span,rs(i,82)*span*.6f,rs(i,83)*span};p+=V{.8f*noise(film*.35f+i,84),.6f*noise(film*.3f+i,85)-.12f*film+.12f*50,.8f*noise(film*.33f+i,86)}*(span*.10f);S.ball(p,r*(.6f+.8f*rnd(i,87)),mat({.95f,.78f,.38f},.6f,POLLEN,.2f));}
}
void card(Scene&S,V at,V to,float w,float h,V L,float show=1.5f/*seen in reflections only; 2: only as light*/){V z=norm(to-at),x=norm(cross(V{0,1,0},z)),y=cross(z,x);x=x*w;y=y*h;Mat m=mat(L,1,LIGHT,show);V a=at-x-y,b=at+x-y,c=at+x+y,d=at-x+y;S.tris.push_back({a,b,c,z,z,z,m});S.tris.push_back({a,c,d,z,z,z,m});}
V path(const V*k,const float*t,int n,float x){int i=0;while(i<n-2&&x>t[i+1])i++;float h=t[i+1]-t[i],f=sat((x-t[i])/h);auto sl=[&](int j){return j<=0||j>=n-1?V{0,0,0}:(k[j+1]-k[j-1])/(t[j+1]-t[j-1]);};
 float f2=f*f,f3=f2*f;return k[i]*(2*f3-3*f2+1)+sl(i)*(h*(f3-2*f2+f))+k[i+1]*(3*f2-2*f3)+sl(i+1)*(h*(f3-f2));}
}  // namespace

void blossom(Scene&S,const Time&T){
 const float film=T.t;skyGarden(S,T,{0,0,0},-300);
 Bloom B=heroBloom(film);B.lod=0;daisy(S,B);const Basis f=bloomFrame(B);Actor a=heroPerch(film);
 S.light.sun=yard::sun(T.shot);S.light.sunRGB={3.7f,3.05f,2.2f};S.light.sunRadius=.030f;S.light.horizon={.55f,.66f,.82f};S.light.zenith={.10f,.24f,.58f};S.light.exposure=.92f;S.light.fog=8e4f;S.light.fogColor={-1,-1,-1};S.light.rays=1;   // as shot 6
 // Lens positions are set on the resting flower; the operator absorbs most of its sway.
 Bloom R;R.t=0;R.weight=1;R.lean=loaded(T.shot==7?49.f:52.f).lean;Basis rest=bloomFrame(R);rest.p=V{0,-2.3f,0};const V follow=(f.p-rest.p)*(T.shot==7?.45f:.85f);
 V eye,aim,sharp;Cam&c=S.cam;c.up={0,1,0};
 if(T.shot==7){
  Actor q=a;q.b=compose(rest,stand(49.f).b);V bee=q.b.p,fwd=q.b.z,right=-q.b.x;      // framing uses where she stops, so her steps read
  const float t[4]={45,46.5f,48.4f,50};
  const V look[4]={bee-fwd*1.6f-V{0,1.3f,0},bee+fwd*.4f-V{0,1.0f,0},bee+fwd*1.4f-V{0,1.0f,0},bee-fwd*2.6f-V{0,1.5f,0}+right*1.2f};
  const V from[4]={V{-.10f,.36f,1.f},V{.02f,.33f,1.f},V{.16f,.30f,1.f},V{-.12f,.26f,1.f}};const V dist[4]={{54,0,0},{44,0,0},{32,0,0},{30,0,0}};
  aim=path(look,t,4,film);eye=aim+norm(path(from,t,4,film))*path(dist,t,4,film).x;c.vfov=20;c.aperture=lerp(.62f,.42f,ss(46,49,film));
  sharp=mix(bee+fwd*1.2f+right*1.1f,aim+right*.6f,ss(46,48,film));
 }else{
  Actor q=a;Bloom W=R;q=stand(51.5f);q.b=compose(rest,q.b);V face=head(q).p,drop=rest.pt(nectarSpot());(void)W;
  V fwd=q.b.z,right=-q.b.x,side=norm(fwd*.60f+right*.80f+V{0,.30f,0});
  const float t[6]={50,51.1f,53.2f,54.3f,55.15f,56};
  const V look[6]={mix(face,drop,.42f),mix(face,drop,.66f),mix(face,drop,.80f),mix(face,drop,.60f),mix(face,drop,.30f),mix(face,drop,.30f)};
  const V dist[6]={{18.5f,0,0},{14.6f,0,0},{12.4f,0,0},{17.f,0,0},{34,0,0},{52,0,0}};
  aim=path(look,t,6,film);eye=aim+norm(side+fwd*(.10f*std::sin((film-50)*.5f)))*path(dist,t,6,film).x;if(film>54.6f)eye.y-=7*ease(54.6f,56,film);
  // the head of the camera stays on her from the crouch through the turn, and only falls behind as she leaves
  if(film>54.4f){const float late=.17f*ease(55.5f,56,film);Actor h=heroPerch(film-late);aim=mix(aim,h.b.p+h.b.z*.6f-h.b.y*.5f-follow,ease(54.4f,55.02f,film));}
  c.vfov=lerp(20,30,ease(54.5f,56,film));c.aperture=lerp(.20f,.42f,ease(54.7f,55.8f,film));
  V eyeball=q.b.pt({-1.45f,.45f,3.35f});sharp=mix(eyeball,drop,ease(50.35f,51.0f,film));sharp=mix(sharp,a.b.p-follow,ease(54.45f,55.0f,film));
 }
 c.eye=eye+follow;c.aim=aim+follow;c.focus=std::max(2.f,dot(sharp+follow-c.eye,norm(c.aim-c.eye)));
 {V fw=norm(c.aim-c.eye),rt=norm(cross(fw,V{0,1,0}));V at=c.aim-fw*46+rt*34+V{0,44,0};card(S,at,c.aim,15,10,V{5.2f,4.9f,4.4f});}      // one soft window: fill, and a highlight in eye, dew and nectar
 if(T.shot==8){   // bounce for the shadow side of head, legs and florets; and a small warm window, brighter to its middle, where the liquid mirrors it into the lens
  const V fw=norm(c.aim-c.eye),rt=norm(cross(fw,V{0,1,0}));card(S,c.aim-fw*30-rt*24+V{0,9,0},c.aim,22,16,V{.66f,.58f,.43f},2);
  const V d=f.pt(nectarSpot()),n=f.vec(nectarUp()),v=norm(c.eye-d),r=n*(2*dot(n,v))-v;const float on=ease(54.9f,54.4f,film);if(on>0)for(int i=0;i<3;i++)card(S,d+r*(40-i*.4f),d,5.6f-1.5f*i,3.8f-1.05f*i,(i==0?V{3.f,2.6f,1.95f}:i==1?V{7.f,6.2f,4.7f}:V{13.f,11.6f,9.f})*on);
 }
 heroInsect(S,a,B,T.shot==7?.80f*ss(44.8f,46.5f,film)-.30f*ss(46.7f,49.6f,film):.50f);   // the florets dust her, the brushes move it to the baskets
 if(T.shot==7){drift(S,B,f,film);motes(S,c.aim,16,.016f,90,film);}
 else{motes(S,c.aim,6,.0065f,60,film);
  float lap=(film-LAP_FROM)/LAP_PERIOD,ph=lap-std::floor(lap);if(lap>=0&&lap<LAPS){float k=ss(.45f,.56f,ph)*ss(1.f,.72f,ph);if(k>.05f){Tongue g=tongue(a);S.ball(g.tip-g.dir*.02f,.062f*k,mat({.97f,.84f,.44f},.02f,NECTAR,.4f,.030f));}}}   // the drop she carries up
}
}
