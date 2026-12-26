// Natural worker comb: closed two-skin wax walls of real thickness, worked rims, caps, stores and a hatching cap.
// Millimetres, linear colour. Every shared line (rim crest, wall warp) is a function of world position alone, so
// neighbouring cells, and a hatch() dropped into a NONE cell, meet without seams and without any stored state.
#include "comb.hpp"
#include <array>
#include <cstring>
#include <unordered_map>
namespace bee { namespace comb {
namespace {
constexpr float PI_=3.14159265f, A=PITCH*.5f, RC=PITCH*.57735027f;     // half pitch, corner radius
const float CT=std::cos(TILT), ST=std::sin(TILT), SHEAR=ST/CT;
constexpr float DELTA=1.02f;                                           // relief of the three-sided base
const float D0=DEPTH*CT-DELTA-.02f;

// ---- noise
inline uint32_t hs(uint32_t x){x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;x^=x>>16;return x;}
inline uint32_t h3(int x,int y,int z,uint32_t s){return hs(uint32_t(x)*73856093u^uint32_t(y)*19349663u^uint32_t(z)*83492791u^s*2654435761u);}
inline float rnd(uint32_t a,uint32_t b){return (hs(a*0x9e3779b9u^hs(b+0x51ed27u))>>8)*5.9604645e-8f;}
inline float sat(float x){return std::min(1.f,std::max(0.f,x));}
inline float smooth(float a,float b,float x){x=sat((x-a)/(b-a));return x*x*(3-2*x);}
inline float mixf(float a,float b,float t){return a+(b-a)*t;}
inline float sq(float x){return x*x;}
float noise(V p,uint32_t s){ // gradient noise, about -1..1
 int X=int(std::floor(p.x)),Y=int(std::floor(p.y)),Z=int(std::floor(p.z));float fx=p.x-X,fy=p.y-Y,fz=p.z-Z;
 auto q=[](float t){return t*t*t*(t*(t*6-15)+10);};float u=q(fx),v=q(fy),w=q(fz),r=0;
 for(int i=0;i<8;i++){int a=i&1,b=i>>1&1,c=i>>2;uint32_t h=h3(X+a,Y+b,Z+c,s);float x=fx-a,y=fy-b,z=fz-c;
  int k=h&15;float g=k<8?x:y,e=k<4?y:(k==12||k==14)?x:z;float d=((k&1)?-g:g)+((k&2)?-e:e);
  r+=d*(a?u:1-u)*(b?v:1-v)*(c?w:1-w);}
 return r;
}
inline float fbm(V p,uint32_t s,int o){float r=0,a=1;for(int i=0;i<o;i++){r+=a*noise(p,s+i*17);p=p*2.03f+V{3.1f,1.7f,5.3f};a*=.5f;}return r;}
inline float ridge(V p,uint32_t s){float n=noise(p,s);return 1-2*std::sqrt(n*n+.004f);}   // soft dabs with worked ridges between them

// ---- one cell. B: untilted sheet axes with the origin at the cell's mouth centre
struct Site{Basis B;uint32_t id=1;int lod=0;};
inline V under(float x,float y,float z){return {x,y+SHEAR*z,z};}                          // follow the sloped axis; z<=0
inline V warp(const Basis&B,V p){ // how far bees strayed from the ideal lattice, by ideal position
 V q=B.pt(p);q=B.p*0.f+q;V s=q*.27f,f=q*.95f;
 return {.15f*noise(s,11)+.035f*noise(f,13),.15f*noise(s,12)+.035f*noise(f,14),0};
}
inline float crestZ(const Basis&B,float x,float y){ // finished rim height, always below the walking plane
 V q=B.pt({x,y,0});float n=noise(q*.42f,21),m=noise(q*1.5f,22),k=ridge(q*1.05f,23);
 float z=-.105f+.085f*n+.045f*m+.035f*(k-.35f)-.20f*smooth(.30f,.62f,noise(q*.55f,24));
 float bite=smooth(.05f,.50f,noise(q*1.15f,25));z-=bite*(.035f+.045f*sat(.5f+noise(q*4.3f,26)));                    // chewed stretches
 return std::min(z,-.034f);
}
// Places along one side of a cell, 0 to 1. The first and last FIL hold the corner fillet. Every coarse list is contained in the finer ones, so rims of different detail share vertices.
constexpr float FIL=.066f;
const std::vector<float>&nodes(int n){
 static const auto make=[](int m,int f){std::vector<float> v;for(int i=0;i<=f;i++)v.push_back(FIL*i/(f+1));for(int i=0;i<=m;i++)v.push_back(FIL+(1-2*FIL)*i/m);for(int i=f;i>=0;i--)v.push_back(1-FIL*i/(f+1));return v;};
 static const std::vector<float> a=make(1,0),b=make(3,0),c=make(6,0),d=make(12,1),e=make(24,3),h=make(36,3);return n<=3?a:n<=5?b:n<=8?c:n<=16?d:n<=32?e:h;
}
struct Col{int edge;float s,corner;};                                                      // side, place along it, mm to the nearest corner
std::vector<Col> columns(const int*n){std::vector<Col> c;for(int e=0;e<6;e++){const auto&l=nodes(n[e]);for(size_t i=0;i+1<l.size();i++)c.push_back({e,l[i],RC*std::min(l[i],1-l[i])});}return c;}
struct Look{float age=.4f,brood=0,wet=.5f;std::vector<std::pair<V,float>> near;};         // near: cell centres and their ages, for one continuous wear map
struct Out{std::vector<Tri> t;std::vector<Ball> b;std::vector<Strand> s;};
// A cell is the straight-sided hexagon between six corners that it shares with its neighbours. Only the corners stray from the lattice, so every wall stays a flat plane from rim to floor.
struct Tube{
 const Site&S;std::vector<Col> c;float worn;V K[6],N[6];float apo[6],thk[6],rc[6];             // corners clockwise from the top; per side: inward normal, distance from the axis, share of the wall; fillet radius
 Tube(const Site&s,const int*n,float w):S(s),c(columns(n)),worn(w){
  for(int k=0;k<6;k++){float a=PI_/2-k*PI_/3;V q{RC*std::cos(a),RC*std::sin(a),0},d=warp(S.B,q);K[k]={q.x+d.x,q.y+d.y,0};rc[k]=mixf(.09f,.20f,worn)*(1+.5f*noise(S.B.pt(q)*.7f,16));}
  for(int e=0;e<6;e++){V t=norm(K[(e+1)%6]-K[e]);N[e]={t.y,-t.x,0};apo[e]=-dot(N[e],K[e]);thk[e]=std::min(1.18f,std::max(.80f,1+.36f*noise(S.B.pt((K[e]+K[(e+1)%6])*.5f)*.6f,15)));}}
 float half(float d)const{return .046f+.018f*worn+(.056f+.010f*worn)*std::exp(-std::pow(std::max(d,0.f)/.34f,1.5f));}      // a wall is about a tenth of a millimetre, its coping twice that
 V crest(size_t i)const{return mix(K[c[i].edge],K[(c[i].edge+1)%6],c[i].s);}
 V corner(int a,int b,V k,float h)const{float ha=h*thk[a],hb=h*thk[b],D=N[a].x*N[b].y-N[a].y*N[b].x;return {k.x+(ha*N[b].y-hb*N[a].y)/D,k.y+(N[a].x*hb-N[b].x*ha)/D,0};} // where two wall faces meet
 V face(size_t i,float h,V&in)const{ // outline of the bore for a half wall h: straight sides, a small fillet in each corner
  const int e=c[i].edge,f=(e+1)%6,g=(e+5)%6;V a=corner(g,e,K[e],h),b=corner(e,f,K[f],h);float L=len(b-a),s=c[i].s;in=N[e];const bool lo=s<.5f;const V J=lo?a:b,M=lo?N[g]:N[f];const float r=rc[lo?e:f],x=(lo?s:1-s)*L,cd=dot(N[e],M),t=r*std::sqrt((1-cd)/(1+cd));
  if(x>=t)return mix(a,b,s);
  V bis=norm(N[e]+M);in=norm(mix(bis,N[e],x/t));return J+(N[e]+M)*(r/(1+cd))-in*r;
 }
 V inward(size_t i)const{V n;face(i,.05f,n);return n;}
 V inner(size_t i,float d,float grow=1)const{V n,q=face(i,half(d),n);return under(q.x*grow,q.y*grow,-d);}   // wall skin at depth d below the plane
 float hexr(float x,float y)const{float s=0;for(int e=0;e<6;e++){float v=1-(N[e].x*(x-K[e].x)+N[e].y*(y-K[e].y))/apo[e];if(v>0){v*=v;float w=v*v*v;s+=w*w*w*v*v;}}return std::pow(s,1/22.f);} // 0 on the axis, 1 on the outline
};
inline float baseDepth(float x,float y,int flip){ // three rhombi meeting at the keel
 float m=0,s=0;for(int k=0;k<3;k++){float a=PI_/2+(2*k+flip)*PI_/3,v=x*std::cos(a)+y*std::sin(a);if(v>0){s+=v*v*v*v*v*v*v*v;m=std::max(m,v);}}
 return D0+DELTA-(2*DELTA/RC)*(s>0?std::pow(s,.125f):m);
}

// ---- colour. Light wax in young stores, amber where brood was raised
inline float ageAt(const Look&L,float x,float y){if(L.near.empty())return L.age;float s=0,w=0;for(auto&n:L.near){float k=std::exp(-(sq(x-n.first.x)+sq(y-n.first.y))/6.5f);s+=k*n.second;w+=k;}return w>1e-6f?s/w:L.age;}
enum Part{RIM,WALL,FLOOR,CAP_BROOD,CAP_HONEY,TORN,LINING,LIP};
// Pores of a brood cap: 0 on the felt, 1 at the bottom of a pore.
float pore(V p,uint32_t s){constexpr float C=.31f;float u=p.x/C,v=p.y/C,k=0;int X=int(std::floor(u)),Y=int(std::floor(v));
 for(int j=-1;j<=1;j++)for(int i=-1;i<=1;i++){uint32_t h=h3(X+i,Y+j,7,s);if(rnd(h,1)>.52f)continue;float x=(u-X-i-.15f-.7f*rnd(h,2))*C,y=(v-Y-j-.15f-.7f*rnd(h,3))*C,r=.046f+.040f*sq(rnd(h,4));k=std::max(k,smooth(1.f,.35f,std::sqrt(x*x+y*y)/r));}return k;}
// extra = scattering distance in mm. Fresh wax lets light through and tints it; walls that have held many cocoons are nearly closed, so an open cell gets dark with depth.
Mat waxMat(const Site&S,const Look&L,Part part,V p,float deep){
 V q=S.B.pt(p);float a=sat(ageAt(L,p.x,p.y)+.16f*noise(q*.21f,31)),m=noise(q*.75f,32),f=noise(q*2.6f,33),g=noise(q*6.3f,34);Mat k;k.kind=snow::WAX;k.spec=.042f;float speck=.5f;
 V rim=mix(V{.84f,.650f,.300f},V{.50f,.300f,.125f},smooth(.05f,.95f,a)),wall=mix(V{.83f,.600f,.225f},V{.225f,.108f,.040f},smooth(.05f,.85f,a));
 switch(part){
 case RIM:{k.color=mix(rim,wall,smooth(.12f,1.1f,deep));k.rough=mixf(.52f,.40f,a);k.extra=mixf(.050f,.022f,a);const float top=smooth(.42f,.02f,deep);
  k.color=mix(k.color,V{.72f,.53f,.27f},.55f*top*a*smooth(.10f,.50f,.35f*g-m));                                      // a stretch mended with new wax
  k.color=mix(k.color,V{.135f,.054f,.019f},.80f*(.22f+.78f*a)*top*smooth(-.08f,.42f,m+.45f*f));speck=.8f;break;}       // brown where many feet and jaws have worked
 case WALL:k.color=wall*mixf(1.f,.40f,smooth(1.f,8.f,deep)*(.40f+.60f*a));k.rough=mixf(.40f,.24f,a);k.extra=mixf(.045f,.014f,a);speck=.45f;break;
 case FLOOR:{const float q=mixf(.62f,.27f,a);k.color={wall.x*q,wall.y*q*.93f,wall.z*q*.80f};}k.rough=mixf(.42f,.27f,a);k.extra=mixf(.045f,.014f,a);speck=.45f;break;
 case CAP_BROOD:k.color=mix(V{.62f,.415f,.205f},V{.315f,.165f,.067f},sat(.10f+.42f*a+.42f*m+.26f*f));k.rough=mixf(.68f,.80f,sat(.5f+g));k.extra=.030f;k.spec=.034f;speck=1.1f;break;
 case CAP_HONEY:{float w=sat(1.05f*L.wet-.16f+.50f*m+.28f*f);k.color=mix(V{.83f,.690f,.390f},V{.60f,.375f,.115f},w);k.rough=mixf(.54f,.34f,w);k.extra=mixf(.036f,.050f,w);speck=.45f;break;}
 case LIP:k.color=mix(V{.86f,.665f,.290f},V{.74f,.470f,.135f},sat(.45f+.75f*m+.40f*f));k.rough=mixf(.38f,.56f,sat(.5f+g));k.extra=.050f;speck=.6f;break;
 case TORN:k.color=mix(V{.76f,.565f,.30f},V{.52f,.315f,.130f},a);k.rough=.57f;k.extra=.040f;speck=.9f;break;
 case LINING:k.color=mix(V{.60f,.395f,.180f},V{.335f,.180f,.068f},sat(.38f+.70f*m+.32f*f));k.rough=.40f;k.extra=.038f;speck=.9f;break;}
 float v=1+speck*(.13f*m+.13f*f+.15f*g);k.color=V{sat(k.color.x*mixf(1,v,.80f)),sat(k.color.y*v),sat(k.color.z*v*(1-.08f*speck*f))};return k;
}

// ---- grid of rows x columns, closed around
struct Grid{int R,C;std::vector<V> p,n;std::vector<float> d;Grid(int r,int c):R(r),C(c),p(size_t(r)*c),n(size_t(r)*c),d(size_t(r)*c,0.f){}
 V&at(int r,int c){return p[size_t(r)*C+c];}V&nr(int r,int c){return n[size_t(r)*C+c];}float&dp(int r,int c){return d[size_t(r)*C+c];}
 void normals(float sign,int from=0){for(int r=from;r<R;r++)for(int c=0;c<C;c++){V u=at(r,(c+1)%C)-at(r,(c+C-1)%C),v=at(std::min(r+1,R-1),c)-at(std::max(r-1,0),c),k=cross(u,v)*sign;nr(r,c)=len(k)>1e-12f?norm(k):V{0,0,1};}}
};
struct None{bool operator()(int)const{return false;}};
template<class M,class Skip=None> void emit(Out&o,const Basis&B,Grid&g,int r0,int r1,bool flip,M mat,Skip skip={}){ // rows r0..r1, one material per quad
 if(r1<=r0)return;const size_t base=o.t.size(),row=size_t(g.C)*2;o.t.resize(base+row*(r1-r0));std::vector<uint8_t> ok(row*(r1-r0),1);bool gaps=false;
 #pragma omp parallel for schedule(static) reduction(||:gaps) if(row*(r1-r0)>20000)
 for(int r=r0;r<r1;r++)for(int c=0;c<g.C;c++){if(skip(c)){size_t k=row*(r-r0)+2*c;ok[k]=ok[k+1]=0;gaps=true;continue;}int e=(c+1)%g.C;const int q[4][2]={{r,c},{r,e},{r+1,e},{r+1,c}};V P[4],N[4],m{0,0,0};float d=0;for(int j=0;j<4;j++){P[j]=g.at(q[j][0],q[j][1]);N[j]=g.nr(q[j][0],q[j][1]);m+=P[j]*.25f;d+=.25f*g.dp(q[j][0],q[j][1]);}
  const Mat k=mat(m,d);static const int f[2][2][3]={{{0,1,2},{0,2,3}},{{0,1,3},{1,2,3}}};const auto&w=f[(r+c)&1];
  for(int h=0;h<2;h++){int i0=w[h][0],i1=w[h][1],i2=w[h][2];if(flip)std::swap(i1,i2);const size_t at=row*(r-r0)+2*c+h;V cr=cross(P[i1]-P[i0],P[i2]-P[i0]);if(dot(cr,cr)<1e-16f){ok[at]=0;gaps=true;continue;}
   o.t[base+at]={B.pt(P[i0]),B.pt(P[i1]),B.pt(P[i2]),B.vec(N[i0]),B.vec(N[i1]),B.vec(N[i2]),k};}}
 if(gaps){size_t w=base;for(size_t i=0;i<ok.size();i++)if(ok[i])o.t[w++]=o.t[base+i];o.t.resize(w);}
}
struct Res{int edge,rim,wall,floor,fill,cap,under,capWall;};
const Res RES[5]={{16,9,34,11,22,42,10,9},{8,5,14,5,12,24,5,6},{5,2,5,2,4,8,2,3},{3,1,2,1,2,3,1,2},{3,1,2,1,2,1,1,2}};
const Res FINE={32,12,40,14,26,72,14,9};                               // lod 0 while a sheet has few of them
const Res HERO={32,16,84,22,0,0,0,0};
const int EDGE_NB[2][6][2]={{{0,1},{1,0},{0,-1},{-1,-1},{-1,0},{-1,1}},{{1,1},{1,0},{1,-1},{0,-1},{-1,0},{0,1}}}; // by row parity: neighbour across edge e, clockwise from the top corner

// Crest row shared with neighbours. When the neighbour is coarser, stay on its polyline.
V crestAt(const Tube&T,int e,float s,int n){
 auto on=[&](float u){V p=mix(T.K[e],T.K[(e+1)%6],u),q=T.S.B.pt(p);p.z=std::min(crestZ(T.S.B,p.x,p.y)+.018f*fbm(q*2.3f,41,3),-.004f);return p;};
 const auto&l=nodes(n);size_t j=0;while(j+2<l.size()&&l[j+1]<=s+1e-5f)j++;float f=sat((s-l[j])/(l[j+1]-l[j]));return f<1e-3f?on(l[j]):f>.999f?on(l[j+1]):mix(on(l[j]),on(l[j+1]),f);
}
V crestPoint(const Tube&T,size_t i,const int*n,const int*nb){const Col&k=T.c[i];return crestAt(T,k.edge,k.s,std::min(n[k.edge],nb[k.edge]));}
// Open cell: rim bead, wall, floor. With a seat the wall starts at those depths, inside the underside of a cap. to < 0 runs to the floor, else stops there.
void tube(Out&o,const Tube&T,const Look&L,const Res&R,const int*n,const int*nb,const std::vector<float>*seat,float to,int flip,bool lining,float flat=0,const std::vector<V>*join=nullptr){
 auto base=[&](float x,float y){float b=baseDepth(x,y,flip);return b-flat*(b-D0+DELTA);};           // flat: a floor smoothed by wax, 0 to 1
 const float from=seat?1:0;
 const Site&S=T.S;const int C=int(T.c.size()),rim=from>0?0:R.rim,wall=from>0&&R.capWall?R.capWall:R.wall,fl=to>0?0:from>0?std::max(1,R.floor/3):R.floor,N=rim+wall+1+fl;Grid g(N,C);
 constexpr float HB=.115f;
 #pragma omp parallel for schedule(static) if(C>150)
 for(int c=0;c<C;c++){
  V P=crestPoint(T,c,n,nb),in=T.inward(c);float H=P.z,top=seat?(*seat)[c]:HB-H;
  for(int r=0;r<rim;r++){ // rounded bead from the crest to the lip
   float th=.5f*PI_*r/rim,s=std::sin(th),z=H-HB*(1-std::cos(th));V Q=mix(P,T.inner(c,std::max(.01f,-z)),s);Q.z=z;V n0=in*s+V{0,0,std::cos(th)};
   if(r){V q=S.B.pt(Q);float k=.018f*fbm(q*2.3f,41,3)*(1-.5f*s)+.016f*s*(ridge(q*1.7f,42)-.35f);Q=Q+n0*k;if(Q.z>-.004f)Q.z=-.004f;}
   g.at(r,c)=Q;g.dp(r,c)=std::max(0.f,-z-.05f);}
  V foot=T.inner(c,D0);float bd=to>0?to:base(foot.x,foot.y-SHEAR*foot.z)-.18f;
  for(int r=0;r<=wall;r++){float u=float(r)/wall,d=top+(bd-top)*std::pow(u,wall<3?2.3f:1.55f);V Q=T.inner(c,d),q=S.B.pt(Q);
   float near=std::exp(-(d-top)/.8f),k=.016f*near*(from>0?0:1)*(ridge(q*1.7f,42)-.35f)+.010f*noise(V{q.x*.9f,q.y*.9f,q.z*.5f},43)+.0045f*fbm(q*3.1f,44,2);
   if(from>0&&!r)k=-.03f;Q=Q+in*k;if(join&&!r)Q=(*join)[c];g.at(rim+r,c)=Q; // a cap and its wall share one ring of points
   g.dp(rim+r,c)=d;}
  for(int r=1;r<=fl;r++){float u=1-float(r)/fl,rr=std::sin(u*PI_*.5f);rr=mixf(u,rr,.5f);V F=foot*rr;float x=F.x,y=(foot.y-SHEAR*foot.z)*rr,d=base(x,y)-.18f*std::pow(rr,12.f);V q=S.B.pt(under(x,y,-d));d+=.02f*noise(q*.9f,45)+.006f*noise(q*3.f,46);
   g.at(rim+wall+r,c)=under(x,y,-d);g.dp(rim+wall+r,c)=d;}
 }
 g.normals(-1);
 if(rim)for(int c=0;c<C;c++){ // crest: same normal from both sides
  V t=norm(g.at(0,(c+1)%C)-g.at(0,(c+C-1)%C));float k=1-std::exp(-sq(T.c[c].corner/.22f));g.nr(0,c)=norm(V{0,0,1}-t*(t.z*k));}
 if(fl){V m{0,0,0};for(int c=0;c<C;c++)m+=g.nr(N-2,c);m=norm(m);for(int c=0;c<C;c++)g.nr(N-1,c)=m;}
 if(rim)emit(o,S.B,g,0,rim,true,[&](V p,float d){return waxMat(S,L,RIM,p,d);});
 emit(o,S.B,g,rim,rim+wall,true,[&](V p,float d){Mat m=waxMat(S,L,lining?LINING:d<2.2f&&!rim?WALL:d<2.2f?RIM:WALL,p,d);if(lining){Mat w=waxMat(S,L,WALL,p,d);float k=smooth(.3f,1.8f,d);m.color=mix(w.color,m.color,k);m.extra=mixf(w.extra,m.extra,k);}return m;});
 if(fl)emit(o,S.B,g,rim+wall,N-1,true,[&](V p,float d){return waxMat(S,L,FLOOR,p,d);});
 else if(to>0){V m{0,0,0};for(int c=0;c<C;c++)m+=g.at(N-1,c)*(1.f/C);const Mat k=waxMat(S,L,FLOOR,m,to);const V M=S.B.pt(m),Z=S.B.z;for(int c=0;c<C;c++){V A=S.B.pt(g.at(N-1,c)),D=S.B.pt(g.at(N-1,(c+1)%C));V u=cross(A-M,D-M);if(dot(u,u)<1e-16f)continue;if(dot(u,Z)<0)std::swap(A,D);o.t.push_back({M,A,D,Z,Z,Z,k});}} // under a filling the wax is closed by itself
}
// Back skin of the midrib, so that light coming through the comb crosses a wall of real thickness.
void midrib(Out&o,const Tube&T,const Look&L,int flip,int rows){
 const int C=int(T.c.size());Grid g(rows+1,C);for(int c=0;c<C;c++)for(int r=0;r<=rows;r++){float u=1-float(r)/rows;V p=T.crest(c)*u;float d=baseDepth(p.x,p.y,flip)+.15f+.02f*noise(T.S.B.pt(p)*.8f,47);g.at(r,c)=under(p.x,p.y,-d);g.dp(r,c)=d;}
 g.normals(1);for(int c=0;c<C;c++)g.nr(rows,c)={0,0,-1};emit(o,T.S.B,g,0,rows,false,[&](V p,float d){return waxMat(T.S,L,FLOOR,p,d);});
}
// Outer face where the comb simply ends: flat sides, mitred where two of them meet.
void outside(Out&o,const Tube&T,const Look&L,const int*n,const int*nb,const bool*wall,int flip){
 const int C=int(T.c.size());const Basis&B=T.S.B;const float z[5]={0,.10f,.45f,3.f,0};
 for(int c=0;c<C;c++){int e=T.c[c].edge;if(!wall[e])continue;int d=(c+1)%C;const V a=crestPoint(T,c,n,nb),b=crestAt(T,e,T.c[d].edge==e?T.c[d].s:1.f,std::min(n[e],nb[e])),out=-T.N[e];
  auto push=[&](int k,V v,bool at0,bool at1){float dp=k==4?baseDepth(v.x,v.y,flip)+.15f:-v.z+z[k],h=k==0?0:k==1?.085f:T.half(dp);V q=v+out*h;int g=at0?(e+5)%6:(e+1)%6;if((at0||at1)&&wall[g])q=at0?T.corner(g,e,T.K[e],-h):T.corner(e,g,T.K[g],-h);return under(q.x,q.y,k?-dp:v.z);};
  V pa=a,pb=b;const bool s0=T.c[c].s<1e-5f,s1=T.c[d].edge!=e||T.c[d].s<1e-5f;
  for(int k=1;k<5;k++){V qa=push(k,a,s0,false),qb=push(k,b,false,s1),N=B.vec(k==1?norm(out+V{0,0,1}):out);Mat m=waxMat(T.S,L,k<3?RIM:WALL,(qa+qb)*.5f,k<3?.2f:4.f);
   o.t.push_back({B.pt(pa),B.pt(qb),B.pt(qa),N,N,N,m});o.t.push_back({B.pt(pa),B.pt(pb),B.pt(qb),N,N,N,m});pa=qa;pb=qb;}}
}

// ---- caps, whole or broken
// A break spreads from `from`, low on the cap, where the first bite goes through, to a ragged ring round `mid`: along the lower edge, up the flanks, the roof last.
// Its corners advance in leaps at different moments; between two corners the edge is one mandible scallop or a straight snap. Wax that is gone never comes back.
struct Break{static constexpr int N=13;V from{},mid{};float open=0,full=2.28f,tau=0;uint32_t id=1;float a[N],ph[N],jit[N],s0[N],s1[N],bul[N];
float rch[N],crisp=0;
 void seed(uint32_t s,bool hex=false){ // after from, mid and full. hex: the finished hole follows the six walls (full = its half width across the flats), else a ring of radius full
  id=s;crisp=hex?1:0;for(int i=0;i<N;i++){ph[i]=rnd(s,550+i);jit[i]=rnd(s,570+i)-.5f;
   if(hex){int k=i<12?i/2:5;float u=i==12?.72f:i&1?(i==11?.36f:.5f)+.16f*(rnd(s,510+i)-.5f):0,a0=PI_/6+k*PI_/3,R=full*1.1547f*(i&1||i==12?1:.985f);V x=mix(V{std::cos(a0),std::sin(a0),0},V{std::cos(a0+PI_/3),std::sin(a0+PI_/3),0},u)*(R*(1+.045f*jit[i]))+mid-from;
    a[i]=std::atan2(x.y,x.x);rch[i]=len(x);if(i)while(a[i]<=a[i-1])a[i]+=6.2831853f;}
   else{a[i]=6.2831853f*(i+.82f*(rnd(s,510+i)-.5f))/N;V d{std::cos(a[i]),std::sin(a[i]),0},m=from-mid;float R=full*(1+.07f*jit[i]),b=dot(m,d),c=dot(m,m)-R*R;rch[i]=-b+std::sqrt(std::max(0.f,b*b-c));}
   float w=.5f+.5f*std::sin(a[i]);s0[i]=std::max(0.f,.58f*w+.16f*(rnd(s,530+i)-.5f)-.02f);s1[i]=std::min(1.f,.46f+.54f*w+.16f*(rnd(s,590+i)-.5f));bul[i]=rnd(s,610+i)<.3f?.06f:.45f+.5f*rnd(s,630+i);}}
 float stage(int i,float u)const{ // 0..1, never falls
  float x=sat((u-s0[i])/(s1[i]-s0[i])),k=x*2.6f+.4f*ph[i],f=std::floor(k),q=(f+smooth(.45f,1.f,k-f)-smooth(.45f,1.f,.4f*ph[i])),e=2.6f+.4f*ph[i],fe=std::floor(e),z=fe+smooth(.45f,1.f,e-fe)-smooth(.45f,1.f,.4f*ph[i]);
  return sat(.09f*smooth(0.f,.12f,u)+.91f*mixf(x,sat(q/z),.65f));}
 float reach(int i)const{return rch[i];}
 float area(float u)const{float v[N],s=0;for(int i=0;i<N;i++)v[i]=reach(i)*stage(i,u);for(int i=0;i<N;i++){int j=(i+1)%N;float w=a[j]-a[i]+(j?0:6.2831853f);s+=.5f*v[i]*v[j]*std::sin(w);}return s;}
 void set(float o){open=o;if(o<=0||o>=1){tau=sat(o);return;}float lo=0,hi=1,want=o*area(1);for(int k=0;k<26;k++){float m=.5f*(lo+hi);(area(m)<want?lo:hi)=m;}tau=.5f*(lo+hi);} // open = share of the final area, so gapRadius(open) stays the mean radius
 float grow(int i)const{return stage(i,tau);}
};
// The parts of a hero cap that never move, sampled once over the cell mouth: relief of both faces, thickness, colours.
struct Field{static constexpr int N=400;static constexpr float X0=-3.35f,H=6.7f/(N-1);std::vector<float> z,th,in;std::vector<Mat> up,low,torn;
 float cubic(const std::vector<float>&v,float x,float y)const{float u=(x-X0)/H,w=(y-X0)/H;int i=std::max(1,std::min(N-3,int(u))),j=std::max(1,std::min(N-3,int(w)));u=sat(u-i);w=sat(w-j);auto k=[](float a,float b,float c,float d,float t){return b+.5f*t*(c-a+t*(2*a-5*b+4*c-d+t*(3*(b-c)+d-a)));};
  float r[4];for(int q=0;q<4;q++){const float*p=&v[size_t(j-1+q)*N+i-1];r[q]=k(p[0],p[1],p[2],p[3],u);}return k(r[0],r[1],r[2],r[3],w);}
 const Mat&near(const std::vector<Mat>&v,float x,float y)const{int i=std::max(0,std::min(N-1,int((x-X0)/H+.5f))),j=std::max(0,std::min(N-1,int((y-X0)/H+.5f)));return v[size_t(j)*N+i];}
};
struct Cap{
 const Tube&T;bool brood;float dome,sag;const Look&L;bool fine=false;const Break*G=nullptr;const Field*F=nullptr;
 V q(float x,float y)const{return T.S.B.pt({x,y,0});}
 float hexr(float x,float y)const{return T.hexr(x,y);}
 float edge(V d)const{ // distance from G->from to the broken edge
  if(!G||G->open<=0)return 0;constexpr int N=Break::N;float an=std::atan2(d.y,d.x);int i=N-1;float t=an;while(t<G->a[0])t+=6.2831853f;while(t>=G->a[0]+6.2831853f)t-=6.2831853f;for(int k=0;k<N;k++)if(t>=G->a[k])i=k;
  int j=(i+1)%N;float a0=G->a[i],a1=G->a[j]+(j?0:6.2831853f),v0=G->reach(i)*G->grow(i)+1e-5f,v1=G->reach(j)*G->grow(j)+1e-5f,v=v0*v1*std::sin(a1-a0)/(v0*std::sin(t-a0)+v1*std::sin(a1-t));
  float f=sat((t-a0)/(a1-a0)),ch=(a1-a0)*std::min(v0,v1);v+=G->bul[i]*mixf(1.f,.16f,G->crisp*smooth(.55f,1.f,std::min(G->grow(i),G->grow(j))))*.5f*ch*std::sqrt(std::max(0.f,4*f*(1-f)));
  V p=q(G->from.x+d.x*v,G->from.y+d.y*v);return std::max(0.f,v+sat(v/.45f)*(.050f*noise(p*2.7f,61)+.030f*ridge(p*6.1f,62)+.016f*noise(p*15.f,63)));}
 float felt(float x,float y)const{return fibres(y+5,x-3);}
 float rest(float x,float y)const{ // outer face before anything is torn
  if(F)return F->cubic(F->z,x,y);
  V p=q(x,y);float r=std::min(1.f,hexr(x,y)),m=(1-r)*A,cw=std::exp(-sq(m/.15f)),z;
  if(brood){ // reworked wax and cocoon silk: a grainy cushion with a crease where it meets the walls
   z=dome*(1-std::pow(r,2.6f))-.125f*std::exp(-sq((m-.27f)/.13f))+.034f*noise(p*1.15f,51)+.024f*(ridge(p*2.3f,52)-.4f)+.013f*fbm(p*5.2f,53,2);
   if(fine)z+=.0070f*(ridge(p*8.5f,59)-.4f)+.0035f*noise(p*19.f,60)+.013f*(felt(x,y)-.3f)-.034f*pore({x,y,0},T.S.id)*smooth(.25f,.5f,m);}
  else{ // thin sheets of new wax pressed on by many mandibles: folds, dabs, a sag over the honey
   float fold=ridge(V{p.x*.62f+.35f*noise(p*.5f,56),p.y*1.25f,p.z*.62f},54);z=dome*(1-std::pow(r,3.f))-.120f*std::exp(-sq((m-.28f)/.14f))-sag*(1-r*r)+.036f*noise(p*.6f,55)+.034f*(fold-.4f)+.019f*(ridge(p*2.2f,57)-.4f)+.0065f*fbm(p*6.f,58,2);}
  return z*(1-cw)+(crestZ(T.S.B,x,y)+.018f*fbm(p*2.3f,41,3))*cw;
 }
 static float soft(float z){return z>.26f?.26f+.08f*std::tanh((z-.26f)/.08f):z;}
 float full(float x,float y)const{if(F)return F->cubic(F->th,x,y);V p=q(x,y);if(!brood)return .13f*(1+.28f*noise(p*1.1f,66)+.18f*noise(p*2.9f,69));
  return .165f*std::max(.5f,1+.42f*noise(p*.95f,66)+.30f*noise(p*2.5f,69)+(fine?.55f*(ridge(p*3.1f,64)-.35f)+.16f*noise(p*8.f,65):0.f));} // pellets of old wax pressed together: lumps glow darker, seams lighter
 float thick(float x,float y,float e)const{float t=full(x,y);return G?t*mixf(.42f,1.f,smooth(-.02f,.20f,e+.07f*noise(q(x,y)*4.f,67))):t;} // thinner where it tore
 float fibres(float x,float y)const{float s=0;for(int k=0;k<3;k++){float a=.35f+k*1.13f+.5f*noise(q(x,y)*.35f,70+k),c=std::cos(a),d=std::sin(a);s+=ridge({(x*c+y*d)*1.3f,(-x*d+y*c)*9.5f,k*7.3f+T.S.id%97},73+k);}return s/3;}
 float weave(float x,float y)const{return F?F->cubic(F->in,x,y):.012f*(fibres(x,y)-.3f)+.020f*noise(V{x*1.6f,y*1.6f,9},79)+.005f*noise(V{x*8,y*8,3},78);} // felted lining, with the dents of the pupa
 float under(float x,float y,float e)const{return -thick(x,y,e)+(fine?weave(x,y):0.f);}
 Mat outer(V p)const{Mat m=waxMat(T.S,L,brood?CAP_BROOD:CAP_HONEY,p,0);float k=std::exp(-sq((1-std::min(1.f,hexr(p.x,p.y)))*A/.15f));Mat w=waxMat(T.S,L,RIM,p,.05f);const float cm=(1-std::min(1.f,hexr(p.x,p.y)))*A;m.color=mix(m.color,w.color,.85f*k)*(1-(brood?.24f:.20f)*std::exp(-sq((cm-.28f)/.13f)));m.extra=mixf(m.extra,w.extra,k);m.rough=mixf(m.rough,w.rough,k);if(fine&&brood)m.color=m.color*((.80f+.42f*felt(p.x,p.y))*(1-.62f*(1-k)*pore({p.x,p.y,0},T.S.id)));return m;}
 Mat inside(V p)const{Mat m=waxMat(T.S,L,brood?LINING:CAP_HONEY,p,0);if(fine)m.color=m.color*(.80f+.42f*fibres(p.x,p.y));return m;}
 Mat torn(V p)const{return F?F->near(F->torn,p.x,p.y):waxMat(T.S,L,TORN,p,0);}
 Mat skin(V p,float d,bool low)const{Mat m=F?F->near(low?F->low:F->up,p.x,p.y):low?inside(p):outer(p);if(float z=G?std::exp(-d/.11f):0.f;z>.004f){Mat t=torn(p);m.color=mix(m.color,t.color,.8f*z);m.extra=mixf(m.extra,t.extra,z);}return m;}
 V slope(float x,float y,bool low,V d,float dl,float dt)const{ // outward normal of either face; dl, dt = steepness of a lifted flap and of the thinning, along d
  const float h=fine?.008f:.02f;auto f=[&](float a,float b){return rest(a,b)+(low?(fine?weave(a,b):0.f)-full(a,b):0.f);};V n=norm(V{-(f(x+h,y)-f(x-h,y))/(2*h)-d.x*(dl+(low?dt:0)),-(f(x,y+h)-f(x,y-h))/(2*h)-d.y*(dl+(low?dt:0)),1});return low?-n:n;}
 void sample(Field&f)const{const int N=Field::N;for(auto*v:{&f.z,&f.th,&f.in})v->resize(N*N);for(auto*v:{&f.up,&f.low,&f.torn})v->resize(N*N);
  #pragma omp parallel for schedule(static)
  for(int j=0;j<N;j++)for(int i=0;i<N;i++){float x=Field::X0+i*Field::H,y=Field::X0+j*Field::H;size_t k=size_t(j)*N+i;V p{x,y,0};f.z[k]=rest(x,y);f.th[k]=full(x,y);f.in[k]=weave(x,y);p.z=f.z[k];f.up[k]=outer(p);f.low[k]=inside(p);f.torn[k]=torn(p);}}
 V foot(int c)const{V I=T.inner(c,.24f,1.012f);return {I.x,I.y-SHEAR*I.z,0};}
 std::vector<float> seats()const{std::vector<float> d(T.c.size());for(size_t c=0;c<d.size();c++){V w=foot(int(c));d[c]=std::max(.06f,full(w.x,w.y)-rest(w.x,w.y)-.05f);}return d;}
};
struct Crack{float ang,len,wide;int id;};
// One cap: both faces, and if broken the torn band, open cracks and the flaps between them.
void cap(Out&o,const Cap&K,const int*n,const int*nb,int rows,int under_,const std::vector<Crack>&cr={},float lift=0,float t=0,std::vector<V>*foot=nullptr){
 const Tube&T=K.T;const Basis&B=T.S.B;const int C0=int(T.c.size());const bool gap=K.G&&K.G->open>0;const V O=K.G?K.G->from:V{0,0,0};
 struct Ray{int c;int crack;float side;float ang;};std::vector<Ray> ray;std::vector<int> at(C0,-1);
 std::vector<V> P(C0);std::vector<float> an(C0);for(int c=0;c<C0;c++){P[c]=crestPoint(T,c,n,nb);an[c]=std::atan2(P[c].y-O.y,P[c].x-O.x);}
 if(gap)for(size_t k=0;k<cr.size();k++){int b=0;float best=9;for(int c=0;c<C0;c++){float d=std::fabs(std::remainder(an[c]-cr[k].ang,6.2831853f));if(d<best){best=d;b=c;}}if(at[b]<0)at[b]=int(k);}
 for(int c=0;c<C0;c++){if(at[c]>=0){ray.push_back({c,at[c],-1,an[c]});ray.push_back({c,at[c],1,an[c]});}else ray.push_back({c,-1,0,an[c]});}
 const int C=int(ray.size());
 // for each ray: the crack on either side, to blend crack paths, flap length and flap lift between them
 struct Mixr{int a=-1,b=-1;float f=0;};std::vector<Mixr> mx(C);std::vector<int> cut;for(int i=0;i<C;i++)if(ray[i].side>0)cut.push_back(i);
 if(!cut.empty())for(int i=0;i<C;i++){int a=cut.back(),b=cut[0];for(int k:cut){if(k<=i)a=k;}for(auto it=cut.rbegin();it!=cut.rend();++it)if(*it>i)b=*it;if(ray[i].side<0){b=i+1;a=cut.back();for(int k:cut)if(k<i)a=k;}
  float w=std::remainder(ray[b].ang-ray[a].ang,6.2831853f);if(w>0)w-=6.2831853f;float u=std::remainder(ray[i].ang-ray[a].ang,6.2831853f);if(u>1e-5f)u-=6.2831853f;if(ray[i].side>0)u=0;if(ray[i].side<0)u=w;mx[i]={ray[a].crack,ray[b].crack,cut.size()==1?0.f:sat(u/std::min(w,-1e-4f))};} // columns run clockwise
 auto path=[&](int k,float rho){V p{rho*2.1f,float(cr[k].id%89),.5f};return (.17f*noise(p,96)+.055f*noise(V{rho*6.5f,p.y,2},97)+.02f*noise(V{rho*15,p.y,3},98))*smooth(.05f,.4f,rho);};   // sideways wander, mm, fixed to the wax
 Grid a(rows+1,C),b(under_+1,C),e5(5,C),s1(rows+1,C);std::vector<float> wide(size_t(rows+1)*C,0.f);
 #pragma omp parallel for schedule(static) if(C>150)
 for(int i=0;i<C;i++){const Ray&Y=ray[i];const Mixr&M=mx[i];V top=P[Y.c],w=K.foot(Y.c);float dl=len(V{top.x-O.x,top.y-O.y,0}),wl=len(w-O);auto dir=[](float g){return V{std::cos(g),std::sin(g),0};};
  float wander=1-(M.a<0?0:4*M.f*(1-M.f)*.35f);auto drift=[&](float rho){return M.a<0?0.f:(path(M.a,rho)*(1-M.f)+path(M.b,rho)*M.f)*wander/std::max(rho,.12f);};
  float e=0;if(gap){e=K.edge(dir(Y.ang));e=K.edge(dir(Y.ang+drift(e)));float lim=wl-.10f;if(e>lim-.12f)e=lim-.12f*std::exp(-(e-lim+.12f)/.12f);}
  float L0=M.a<0?0:mixf(cr[M.a].len,cr[M.b].len,M.f)*std::min(1.f,(wl-e)/.9f),up=0;if(M.a>=0&&L0>.01f){uint32_t id=hs(cr[M.a].id*31u+7);float h=std::sin(PI_*M.f);float low=smooth(.35f,-.45f,std::sin(Y.ang));up=lift*mixf(.16f*(rnd(id,1)-.35f),-(.16f+.42f*rnd(id,2)),low)*(.45f+.55f*h)+lift*.10f*(rnd(id,3)-.5f)*(1-2*M.f)+lift*.004f*noise(V{t*2.1f,float(id%71),0},65);}
  auto flap=[&](float s,float&g){float x=L0>.01f?s/L0:1;if(x>=1){g=0;return 0.f;}g=-2*up*(1-x)/std::max(L0,.01f);return up*(1-x)*(1-x);};
  auto put=[&](Grid&g,int r,float u,bool low){float end=low?wl:dl,rho=mixf(e,end,u),fade=1-u*u*u*u;V d=dir(Y.ang+(gap?drift(rho)*fade:0));if(low){V dw=norm(w-O);d=norm(mix(d,dw,u*u));}V p=O+d*rho;float s=rho-e;
   if(Y.crack>=0){float c=cr[Y.crack].wide*std::pow(std::max(0.f,1-s/std::max(cr[Y.crack].len*std::min(1.f,(wl-e)/.9f),1e-3f)),.75f);p=p+V{-d.y,d.x,0}*(-Y.side*.5f*c);if(!low)wide[size_t(r)*C+i]=c;}
   float fg,z=K.rest(p.x,p.y)+flap(s,fg);z=Cap::soft(z);if(!low&&r==rows){p=top;z=top.z;}else if(low)z+=K.under(p.x,p.y,gap?s:9);p.z=z;g.at(r,i)=p;float th=K.G?-K.full(p.x,p.y)*2.2f*std::exp(-s/.09f):0;g.nr(r,i)=K.slope(p.x,p.y,low,d,fg,gap?th:0);g.dp(r,i)=gap?s:9;};
  for(int r=0;r<=rows;r++){float u=float(r)/rows;if(!gap){static const float M[6]={0,.09f,.18f,.28f,.40f,.58f};int q=rows-r;const int m=rows>=9?5:3;u=rows<4?(r==0?0.f:q==0?1.f:q==1?1-.20f/A:q==2?1-.42f/A:0.f):q<=m?1-(m==5?M[q]:M[std::min(5,q*4/3+(q>0))])/A:u*(1-(m==5?M[5]:M[5])/A)*rows/(rows-m);}put(a,r,gap?std::pow(u,1.25f):u,false);}
  if(under_)for(int r=0;r<=under_;r++){float u=float(r)/under_;put(b,r,gap?std::pow(u,1.15f):u,true);}
  if(gap){V d=norm(V{a.at(1,i).x-a.at(0,i).x,a.at(1,i).y-a.at(0,i).y,1e-6f});V g=B.pt(a.at(0,i));for(int r=0;r<5;r++){float u=r*.25f;V p=mix(a.at(0,i),b.at(0,i),u);p=p-d*(std::sin(u*PI_)*(.012f+.020f*noise(V{g.x*9,g.y*9,g.z*9+u*2.5f},68)));e5.at(r,i)=p;}
   if(Y.crack>=0)for(int r=0;r<=rows;r++){V p=a.at(r,i);p.z+=K.under(p.x,p.y,a.dp(r,i));s1.at(r,i)=p;}}
 }
 if(!gap)for(Grid*g:{&a,&b}){if(g->R<2)continue;V m{0,0,0};for(int c=0;c<C;c++)m+=g->nr(1,c);m=norm(m);for(int c=0;c<C;c++)g->nr(0,c)=m;}
 for(int i=0;i<C;i++){int c=ray[i].c;V u=norm(P[(c+1)%C0]-P[(c+C0-1)%C0]);float k=1-std::exp(-sq(T.c[c].corner/.22f));a.nr(rows,i)=norm(V{0,0,1}-u*(u.z*k));}
 auto slot=[&](int c){return ray[c].side<0;};                                          // between the two lips of a crack
 std::vector<std::pair<float,V>> mean;if(!gap&&!K.F&&rows>1&&rows<=8)for(int r=0;r<rows;r++){V m{0,0,0};float h=0;for(int i=0;i<12;i++){int c=i*C/12;V p=(a.at(r,c)+a.at(r+1,(c+1)%C))*.5f;m+=K.skin(p,9,false).color*(1/12.f);h+=K.hexr(p.x,p.y)/12;}mean.push_back({h,m});}
 emit(o,B,a,0,rows,false,[&](V p,float d){Mat m=K.skin(p,d,false);if(!mean.empty()){float h=K.hexr(p.x,p.y);const auto*b=&mean[0];for(auto&q:mean)if(std::fabs(q.first-h)<std::fabs(b->first-h))b=&q;m.color=mix(b->second,m.color,.30f);}return m;},slot);
 if(foot&&under_){foot->resize(C0);for(int i=0;i<C;i++)(*foot)[ray[i].c]=b.at(under_,i);}
 if(under_)emit(o,B,b,0,under_,true,[&](V p,float d){return K.skin(p,d,true);},slot);
 if(!gap)return;
 for(int c=0;c<C;c++)for(int r=0;r<5;r++){int l=ray[c].side>0?c:(c+C-1)%C,h=ray[c].side<0?c:(c+1)%C;V u=e5.at(r,h)-e5.at(r,l),v=e5.at(std::min(r+1,4),c)-e5.at(std::max(r-1,0),c),k=cross(u,v);V in=O-e5.at(r,c);in.z=0;k=len(k)>1e-12f?norm(k):norm(in);if(dot(k,in)<0)k=-k;e5.nr(r,c)=k;}
 emit(o,B,e5,0,4,false,[&](V p,float){return K.torn(p);},slot);
 for(int i=0;i<C;i++)if(ray[i].side)for(int r=0;r<rows;r++){float w0=wide[size_t(r)*C+i],w1=wide[size_t(r+1)*C+i];if(w0<2e-4f)break;V p[4]={a.at(r,i),a.at(r+1,i),s1.at(r+1,i),s1.at(r,i)};if(w1<=0){p[1]=mix(p[1],p[2],.5f);p[2]=p[1];}
  V N=norm(cross(p[1]-p[0],V{0,0,1}))*(ray[i].side<0?-1.f:1.f);V other=a.at(r,ray[i].side<0?i+1:i-1)-p[0];if(dot(N,other)<0)N=-N;N=B.vec(N);Mat m=K.torn(p[0]);auto add=[&](V x,V y,V z){V c=cross(y-x,z-x);if(dot(c,c)<1e-18f)return;V X=B.pt(x),Y=B.pt(y),Z=B.pt(z);if(dot(cross(Y-X,Z-X),N)<0)std::swap(Y,Z);o.t.push_back({X,Y,Z,N,N,N,m});};
  add(p[0],p[1],p[2]);add(p[0],p[2],p[3]);}
}

// ---- stores and brood
// A full pool of honey. Its height is one smooth function of position that climbs all six walls, a little higher in the corners, with exact normals, so reflections stay round and liquid at any mesh size.
void nectar(Out&o,const Tube&T,int rows,float depth,uint32_t id){
 const int C=int(T.c.size());Grid g(rows+1,C);const float tx=.030f*(rnd(id,5)-.5f),ty=.026f*(rnd(id,6)-.5f)-.012f,rise=.32f+.09f*rnd(id,8),wv=.020f+.02f*rnd(id,9),hw=T.half(depth);
 auto deep=[&](float x,float y){float k=0;for(int e=0;e<6;e++)k+=std::exp(-std::max(0.f,T.N[e].x*(x-T.K[e].x)+T.N[e].y*(y-T.K[e].y)-hw*T.thk[e]+.02f));
  return depth+.42f-rise*(k-.42f)+tx*x+ty*y+wv*noise(V{x*.5f,y*.5f,float(id%67)+.5f},88);};
 for(int c=0;c<C;c++){V W=T.inner(c,depth,1.012f);const float wy=W.y-SHEAR*W.z;for(int r=0;r<=rows;r++){const float u=1-std::pow(float(r)/rows,1.9f),x=W.x*u,y=wy*u,h=.012f,dx=(deep(x+h,y)-deep(x-h,y))/(2*h),dy=(deep(x,y+h)-deep(x,y-h))/(2*h);g.at(r,c)=under(x,y,-deep(x,y));g.nr(r,c)=norm(cross(V{1,-SHEAR*dx,-dx},V{0,1-SHEAR*dy,-dy}));}}
 Mat k;k.kind=snow::NECTAR;k.spec=.039f;k.extra=10.f;k.rough=.02f;k.color=mix(V{.975f,.870f,.470f},V{.960f,.770f,.270f},sq(rnd(id,7)));emit(o,T.S.B,g,0,rows,true,[&](V,float){return k;});
}
const V POLLENS[7]={{.70f,.44f,.085f},{.80f,.57f,.13f},{.66f,.33f,.060f},{.56f,.38f,.140f},{.42f,.225f,.070f},{.76f,.62f,.30f},{.62f,.37f,.105f}}; // ochre, yellow, dull orange, tan, brown, cream, amber
void pollen(Out&o,const Tube&T,int rows,float depth,uint32_t id,int lod){
 const int C=int(T.c.size());Grid g(rows+1,C);struct Pel{float x,y,r,h;V col;};std::vector<Pel> pel;int main=int(rnd(id,20)*6.99f),second=int(rnd(id,21)*6.99f);
 for(int i=0;i<26;i++){float a=i*2.39996f+rnd(id,22)*6,r=2.5f*std::sqrt((i+.5f)/26);V c=mix(POLLENS[main],POLLENS[second],rnd(id,30+i)<.84f?.16f*rnd(id,90+i):.45f+.45f*rnd(id,60+i));
  pel.push_back({r*std::cos(a)+.3f*(rnd(id,120+i)-.5f),r*std::sin(a)+.3f*(rnd(id,150+i)-.5f),.52f+.16f*rnd(id,180+i),.16f*(rnd(id,210+i)-.5f),c*(.84f+.30f*rnd(id,240+i))});}
 auto at=[&](float x,float y,int&best,V*col=nullptr){float b1=9,b2=9;int next=0;best=0;{V w=T.S.B.pt({x,y,3});x+=.11f*noise(w*1.9f,86);y+=.11f*noise(w*1.9f,89);}for(size_t i=0;i<pel.size();i++){float d=std::hypot(x-pel[i].x,y-pel[i].y)/pel[i].r;if(d<b1){b2=b1;next=best;b1=d;best=int(i);}else if(d<b2){b2=d;next=int(i);}}
  if(col)*col=mix(pel[next].col,pel[best].col,.5f+.5f*smooth(0.f,.45f,b2-b1))*(1-.48f*smooth(.52f,.95f,b1));
  float k=smooth(0,.55f,b2-b1);V q=T.S.B.pt({x,y,-depth});return .55f*pel[best].h*k+.36f*(1-std::min(1.1f,b1*b1))+.035f*noise(q*2.6f,81)+.030f*noise(q*7.f,82);};
 if(lod>0){ // Every pellet is its own rounded mound in one colour, sunk into its neighbours, over a dark floor. The mesh follows the pellets, so no level shows spokes or tiles.
  const int K=lod==1?14:lod==2?9:6,Q=lod==1?4:lod==2?3:1;static const float ring[3][4]={{.36f,.70f,.98f,1.30f},{.52f,.92f,1.28f,0},{1.15f,0,0,0}};const float*rg=ring[lod==1?0:lod==2?1:2];const float hw=T.half(depth),wet=smooth(.45f,.8f,rnd(id,23));
  auto room=[&](float x,float y,int e){return T.N[e].x*(x-T.K[e].x)+T.N[e].y*(y-T.K[e].y)-hw*T.thk[e]+.03f;};auto bowl=[&](float x,float y){return depth+.22f*(1-std::min(1.f,(x*x+y*y)/6.5f));};
  Mat k;k.kind=snow::POLLEN;k.rough=mixf(.78f,.42f,wet);k.spec=.036f;k.extra=.06f;V dark=POLLENS[main]*.34f;
  Mat f=k;f.color=dark;f.rough=.8f;const V mid=T.S.B.pt(under(0,0,-(depth+.40f)));for(int c=0;c<C;c++){V a=T.inner(c,depth+.18f,1.02f),b=T.inner((c+1)%C,depth+.18f,1.02f);V A=T.S.B.pt(a),D=T.S.B.pt(b),N=T.S.B.z;if(dot(cross(A-mid,D-mid),N)<0)std::swap(A,D);o.t.push_back({mid,A,D,N,N,N,f});}
  for(size_t i=0;i<pel.size();i++){Pel q=pel[i];for(int g=0;g<3;g++)for(int e=0;e<6;e++){float d=room(q.x,q.y,e);if(d<.20f){q.x+=T.N[e].x*(.20f-d);q.y+=T.N[e].y*(.20f-d);}}
   const V w=T.S.B.pt({q.x,q.y,-depth});const V col=q.col*((1-.18f*wet)*(1+.20f*noise(w*3.f,83)));const float spin=6.28f*rnd(id,300+int(i));V P[5][14],M[5][14];float rho[5][14];
   for(int a=0;a<K;a++){float t=spin+6.2831853f*a/K,cx=std::cos(t),cy=std::sin(t),R=q.r*(1+.13f*noise(w+V{cx,cy,0}*.9f,86)),far=9;for(int e=0;e<6;e++){float g=T.N[e].x*cx+T.N[e].y*cy;if(g<-1e-4f)far=std::min(far,room(q.x,q.y,e)/-g);}
    for(int g=0;g<=Q;g++){float l=g?std::min(far,rg[g-1]*R):0,x=q.x+cx*l,y=q.y+cy*l,h=l/R;float z=-bowl(x,y)+.55f*q.h+.36f*(1-h*h);if(lod==1)z+=.030f*noise(w+V{cx*l,cy*l,0}*7.f,82);float dx=.72f*cx*l/(R*R),dy=.72f*cy*l/(R*R);P[g][a]=T.S.B.pt(under(x,y,std::min(z,-.25f)));M[g][a]=T.S.B.vec(norm(cross(V{1,-SHEAR*dx,-dx},V{0,1-SHEAR*dy,-dy})));rho[g][a]=h;}}
   for(int g=0;g<Q;g++)for(int a=0;a<K;a++){int b=(a+1)%K;float h=(rho[g][a]+rho[g][b]+rho[g+1][a]+rho[g+1][b])*.25f;k.color=col*(1-.46f*smooth(.50f,1.05f,h));if(lod==1){V m=(P[g][a]+P[g+1][b])*.5f;k.color=k.color*(1+.12f*noise(m*6.f,85));}
    auto put=[&](int g0,int a0,int g1,int a1,int g2,int a2){V A=P[g0][a0],D=P[g1][a1],E=P[g2][a2],u=cross(D-A,E-A);if(dot(u,u)<1e-14f)return;if(dot(u,T.S.B.z)<0){std::swap(D,E);std::swap(g1,g2);std::swap(a1,a2);}o.t.push_back({A,D,E,M[g0][a0],M[g1][a1],M[g2][a2],k});};
    if(g)put(g,a,g+1,b,g,b);put(g,a,g+1,a,g+1,b);}}
  return;}
 for(int c=0;c<C;c++){V W=T.inner(c,depth,1.02f);float wy=W.y-SHEAR*W.z;for(int r=0;r<=rows;r++){float u=1-float(r)/rows;int b;float x=W.x*u,y=wy*u,d=depth+.22f*(1-u*u)-at(x,y,b);d=std::max(d,.25f);g.at(r,c)=under(x,y,-d);}}
 g.normals(-1);V m{0,0,0};for(int c=0;c<C;c++)m+=g.nr(rows-1,c);m=norm(m);for(int c=0;c<C;c++)g.nr(rows,c)=m;
 auto mat=[&](V p){int b;V tone;at(p.x,p.y-SHEAR*p.z,b,&tone);Mat k;k.kind=snow::POLLEN;float wet=smooth(.45f,.8f,rnd(id,23));V q=T.S.B.pt(p);k.rough=mixf(.78f,.34f,wet*smooth(-.3f,.3f,noise(q*1.3f,84)));k.spec=.036f;k.extra=.06f;k.color=tone*((1-.18f*wet)*(1+.16f*noise(q*3.f,83)+.24f*noise(q*8.5f,85)));return k;};
 emit(o,T.S.B,g,0,rows,true,[&](V p,float){return mat(p);});
 if(lod==0)for(int i=0;i<420;i++){float u=std::sqrt(rnd(id,1000+i))*.97f,a=rnd(id,1500+i)*C;int c=int(a)%C;V W=T.inner(c,depth);float x=W.x*u,y=(W.y-SHEAR*W.z)*u;int b;float d=depth+.22f*(1-u*u)-at(x,y,b);float r=.014f+.014f*rnd(id,2000+i);Mat k=mat(under(x,y,-d));k.color=k.color*(.95f+.25f*rnd(id,2500+i));o.b.push_back({T.S.B.pt(under(x,y,-d+.5f*r)),r,k});}
}
void grub(Out&o,const Tube&T,int lod,uint32_t id,bool egg){ // a pearly larva curled on its side in white brood food, or a standing egg
 if(egg&&lod>2)return;const int nu=lod==0?(egg?18:104):lod==1?(egg?10:52):egg?5:lod==2?30:20,nv=lod==0?22:lod==1?14:lod==2?9:6;const float grown=std::sqrt(rnd(id,301)),size=mixf(.62f,1.14f,grown),turn=rnd(id,302)*6.28f;const Basis&B=T.S.B;
 const float bed=mixf(8.2f,5.9f,grown);                                           // depth of the food she floats on
 Mat k;k.kind=snow::WAX;k.color=egg?V{.95f,.915f,.80f}:V{.965f,.915f,.775f};k.rough=.20f;k.spec=.045f;k.extra=.085f;
 auto face=[&](V x,V y,V z,V nx,V ny,V nz,const Mat&m){V w=cross(y-x,z-x);if(dot(w,w)<1e-16f)return;o.t.push_back({B.pt(x),B.pt(y),B.pt(z),B.vec(nx),B.vec(ny),B.vec(nz),m});};
 std::vector<V> p((nu+1)*nv),n((nu+1)*nv);
 for(int i=0;i<=nu;i++){float u=float(i)/nu;V c,ax;float r;
  if(egg){float l=1.50f*u;float bend=.16f*l*l;c={.35f*std::cos(turn)+bend*std::cos(turn),.35f*std::sin(turn)+bend*std::sin(turn),l};ax=norm(V{.32f*l*std::cos(turn),.32f*l*std::sin(turn),1});r=.18f*std::pow(std::max(0.f,1-sq(2*u-1)),.42f);}
  else{float a=turn+mixf(4.3f,5.35f,grown)*u,R=1.24f*size;c={R*std::cos(a),R*std::sin(a),.60f*size+.05f*std::sin(3*a)};ax={-std::sin(a),std::cos(a),0};float e=std::pow(std::max(0.f,1-std::pow(std::fabs(2*u-1),3.4f)),.5f),seg=std::fabs(std::sin(PI_*13*u));
   r=.70f*size*e*(.74f+.26f*std::sin(PI_*std::pow(u,.8f)))*(1-.13f*std::pow(1-seg,2.2f));}                                                               // thirteen rings
  V s=norm(cross(std::fabs(ax.z)<.7f?V{0,0,1}:V{1,0,0},ax)),t=cross(ax,s);float fz=egg?-baseDepth(c.x*.8f,c.y*.8f,0):-bed-.22f*size;
  for(int j=0;j<nv;j++){float b=6.2831853f*j/nv;V d=s*std::cos(b)+t*std::sin(b);V q=c+d*r;p[i*nv+j]=under(q.x,q.y,fz+.12f+q.z);n[i*nv+j]=d;}}
 if(!egg&&lod<2){std::vector<V> m(n.size());for(int i=0;i<=nu;i++)for(int j=0;j<nv;j++){V u=p[i*nv+(j+1)%nv]-p[i*nv+(j+nv-1)%nv],v=p[std::min(i+1,nu)*nv+j]-p[std::max(i-1,0)*nv+j],w=cross(u,v);m[i*nv+j]=len(w)>1e-9f?norm(dot(w,n[i*nv+j])<0?-w:w):n[i*nv+j];}n.swap(m);}
 for(int i=0;i<nu;i++)for(int j=0;j<nv;j++){int e=(j+1)%nv,q[4]={i*nv+j,i*nv+e,(i+1)*nv+e,(i+1)*nv+j};face(p[q[0]],p[q[1]],p[q[2]],n[q[0]],n[q[1]],n[q[2]],k);face(p[q[0]],p[q[2]],p[q[3]],n[q[0]],n[q[2]],n[q[3]],k);}
 if(egg||lod>2)return;
 const int C=int(T.c.size()),R=lod==0?12:9;Grid g(R+1,C);                          // brood food: a milky pool from wall to wall, thick round her, thin and brown at the edge
 for(int c=0;c<C;c++){V W=T.inner(c,bed,1.012f);float wy=W.y-SHEAR*W.z;for(int r=0;r<=R;r++){float u=1-float(r)/R;g.at(r,c)=under(W.x*u,wy*u,-bed+.10f*std::pow(u,8.f)+.03f*noise(V{W.x*u*1.3f,wy*u*1.3f,float(id%53)},87));}}
 g.normals(-1);V m{0,0,0};for(int c=0;c<C;c++)m+=g.nr(R-1,c);m=norm(m);for(int c=0;c<C;c++)g.nr(R,c)=m;const float reach=1.24f*size+.62f*size+.18f;
 emit(o,B,g,0,R,true,[&](V p,float){float q=std::hypot(p.x,p.y-SHEAR*p.z)+.22f*noise(V{p.x*1.6f,p.y*1.6f,float(id%41)},90);Mat j;j.kind=snow::DIFFUSE;j.color=mix(V{.87f,.775f,.53f},V{.36f,.200f,.075f},smooth(reach-.15f,reach+.55f,q));j.rough=.15f;j.spec=.045f;return j;});
}
// A torn flake of wax: closed, faceted by growth, 80 triangles.
void flake(Out&o,V p,V ax,V ay,V az,float r,float flat,uint32_t id,Mat m){
 static const std::vector<std::array<V,3>> ico=[]{std::vector<std::array<V,3>> t;float g=1.618034f;V v[12]={{-1,g,0},{1,g,0},{-1,-g,0},{1,-g,0},{0,-1,g},{0,1,g},{0,-1,-g},{0,1,-g},{g,0,-1},{g,0,1},{-g,0,-1},{-g,0,1}};int f[20][3]={{0,11,5},{0,5,1},{0,1,7},{0,7,10},{0,10,11},{1,5,9},{5,11,4},{11,10,2},{10,7,6},{7,1,8},{3,9,4},{3,4,2},{3,2,6},{3,6,8},{3,8,9},{4,9,5},{2,4,11},{6,2,10},{8,6,7},{9,8,1}};
  for(auto&k:f){V a=norm(v[k[0]]),b=norm(v[k[1]]),c=norm(v[k[2]]),d=norm(a+b),e=norm(b+c),h=norm(c+a);t.push_back({a,d,h});t.push_back({d,b,e});t.push_back({h,e,c});t.push_back({d,e,h});}return t;}();
 auto pt=[&](V d){float k=r*(1+.42f*noise(d*1.35f+V{float(id%61),float(id%37),0},91)+.16f*noise(d*3.7f+V{0,float(id%53),1},92));return p+ax*(d.x*k)+ay*(d.y*k)+az*(d.z*k*flat);};
 auto nr=[&](V d){V u=norm(cross(std::fabs(d.x)<.8f?V{1,0,0}:V{0,1,0},d)),w=cross(d,u);const float h=.12f;return norm(cross(pt(norm(d+u*h))-pt(norm(d-u*h)),pt(norm(d+w*h))-pt(norm(d-w*h))));};
 for(auto&t:ico)o.t.push_back({pt(t[0]),pt(t[1]),pt(t[2]),nr(t[0]),nr(t[1]),nr(t[2]),m});
}

float ageOf(Fill f,uint32_t id){float r=rnd(id,401);switch(f){case BROOD:case BORN:return .60f+.28f*r;case LARVA:case EGG:return .46f+.28f*r;case NONE:return .72f;case POLLEN:return .42f+.24f*r;case HONEY:return .06f+.14f*r;case NECTAR:return .18f+.20f*r;default:return .40f+.36f*r;}}
uint32_t cellId(int i,int j,int seed){return hs(uint32_t(i+4096)*73856093u^uint32_t(j+4096)*19349663u^uint32_t(seed)*83492791u);}
// ---- free-hanging comb
constexpr float HT=THICK*.5f,EDGE_IN=3.3f,ROUND=1.9f;                                      // half thickness, how far inside the outline a cell centre must be, width of the rounded edge
struct Shape{ // outline, taper and bend sampled once over the sheet
 float H=.5f;float x0=0,y0=0;int W=0,R=0;bool free=false,bent=false;std::vector<float> in,ix,iy,e,ex,ey,b,bx,by;               // in: to the outline. e: to the ragged edge just outside it
 float get(const std::vector<float>&v,float x,float y)const{float u=(x-x0)/H,w=(y-y0)/H;int i=std::max(0,std::min(W-2,int(std::floor(u)))),j=std::max(0,std::min(R-2,int(std::floor(w))));u=sat(u-i);w=sat(w-j);const float*p=&v[size_t(j)*W+i];return mixf(mixf(p[0],p[1],u),mixf(p[W],p[W+1],u),w);}
 V out(float x,float y)const{const float h=2.2f;return {(get(in,x-h,y)-get(in,x+h,y))/(2*h),(get(in,x,y-h)-get(in,x,y+h))/(2*h),0};}
 template<class F> void fill(std::vector<float>&v,F f){v.resize(size_t(W)*R);
  #pragma omp parallel for schedule(static)
  for(int j=0;j<R;j++)for(int i=0;i<W;i++)v[size_t(j)*W+i]=f(x0+i*H,y0+j*H);}
 void slope(const std::vector<float>&v,std::vector<float>&dx,std::vector<float>&dy){dx.resize(v.size());dy.resize(v.size());for(int j=0;j<R;j++)for(int i=0;i<W;i++){int a=std::max(0,i-1),c=std::min(W-1,i+1),d=std::max(0,j-1),e=std::min(R-1,j+1);dx[size_t(j)*W+i]=(v[size_t(j)*W+c]-v[size_t(j)*W+a])/((c-a)*H);dy[size_t(j)*W+i]=(v[size_t(e)*W+i]-v[size_t(d)*W+i])/((e-d)*H);}}
 // Squeeze towards the middle plane near the outline, keeping rims and tilt as they are; then bend. Returns the moved point, turns n with it.
 V move(V p,V*n,int count)const{
  const float y=p.y-SHEAR*p.z,z=p.z,ez=std::exp(std::min(z,0.f)/.5f),q=1+z/HT;float zk=0,fz=1,z1=z,kx_=0,ky_=0;
  if(free){const float a=get(in,p.x,y),c=get(e,p.x,y);if(a<TAPER||c<ROUND){
   const float t=thinning(a),u=1-sat(c/ROUND),o=std::sqrt(std::max(1e-6f,1-u*u)),k=t*o,ta=(thinning(a+.05f)-thinning(a-.05f))*10,oc=c<ROUND?std::min(40.f,u/(o*ROUND)):0;
   kx_=ta*o*get(ix,p.x,y)+t*oc*get(ex,p.x,y);ky_=ta*o*get(iy,p.x,y)+t*oc*get(ey,p.x,y);z1=-(1-k)*HT+k*z-(1-k)*.5f*(1-ez)*q;zk=HT+z+.5f*(1-ez)*q;fz=k+(1-k)*(ez*q-.5f*(1-ez)/HT);}}
  const float b_=bent?get(b,p.x,y):0,bx_=bent?get(bx,p.x,y):0,by_=bent?get(by,p.x,y):0;
  const V zz{zk*kx_,zk*ky_,fz-SHEAR*zk*ky_},r0{1,0,0},r1{SHEAR*zz.x,1+SHEAR*zz.y,SHEAR*(zz.z-1)},r2{zz.x+bx_,zz.y+by_,zz.z-SHEAR*by_},a=cross(r1,r2),b2=cross(r2,r0),c=cross(r0,r1);
  for(int i=0;i<count;i++){V m{dot(a,n[i]),dot(b2,n[i]),dot(c,n[i])};if(dot(m,m)>1e-12f)n[i]=norm(m);}
  return {p.x,y+SHEAR*z1,z1+b_};
 }
};
float lattice(float x,float y){int j=int(std::lround(y/ROW));float best=1e9f,ax=0,ay=0;for(int q=j-1;q<=j+1;q++){float o=.5f*(q&1);int i=int(std::lround(x/PITCH-o));float dx=x-(i+o)*PITCH,dy=y-q*ROW,d=dx*dx+dy*dy;if(d<best){best=d;ax=dx;ay=dy;}}float m=0;for(int k=0;k<6;k++)m=std::max(m,ax*std::cos(k*PI_/3)+ay*std::sin(k*PI_/3));return A-m;} // mm to the nearest wall line
struct Skin{ // welded surface with smooth normals
 std::vector<V> p,n,q;std::vector<uint8_t> up;std::vector<std::array<int,3>> f;std::unordered_map<uint64_t,int> at;static constexpr float Q=.004f;
 static uint64_t key(int x,int y,int z){return (uint64_t(uint32_t(x)&0x1fffff)<<42)|(uint64_t(uint32_t(y)&0x1fffff)<<21)|(uint32_t(z)&0x1fffff);}
 int id(V v,bool top){int c[3][2];const float w[3]={v.x,v.y,v.z};for(int k=0;k<3;k++){c[k][0]=int(std::floor(w[k]/Q-.05f));c[k][1]=int(std::floor(w[k]/Q+.05f));}
  for(int m=0;m<8;m++){auto it=at.find(key(c[0][m&1],c[1][m>>1&1],c[2][m>>2]));if(it!=at.end())return it->second;}
  int i=int(p.size());p.push_back(v);n.push_back({0,0,0});up.push_back(top);for(int m=0;m<8;m++)at.emplace(key(c[0][m&1],c[1][m>>1&1],c[2][m>>2]),i);return i;}
 void face(int a,int b,int c){if(a==b||b==c||c==a)return;f.push_back({a,b,c});}
 void settle(const Shape&F){q.resize(p.size());for(size_t i=0;i<p.size();i++){V u{0,0,1};q[i]=F.move(p[i],&u,1);if(up[i])n[i]=u;}for(auto&t:f){V w=cross(q[t[1]]-q[t[0]],q[t[2]]-q[t[0]]);for(int v:t)if(!up[v])n[v]+=w;}for(auto&v:n)v=len(v)>1e-12f?norm(v):V{0,0,1};}
};
// The growing border along one open side: from the last rims out to the ragged edge. It is laid flat here; Shape::move() thins it, so the surface depends on position alone
// and shows no trace of the zigzag of cells behind it. Cells not built yet are shallow hexagonal dents that fade out in a rounded edge.
constexpr int LIP_N=16,LIP_ROWS=13,LIP_FINE=44;
void lip(Skin&k,Out&o,const Tube&T,const Look&L,V c0,int e,int n,const Shape&F,const Basis&W,bool joined,const int LIP_R){
 const auto&l=nodes(LIP_N);std::vector<std::vector<int>> v(l.size(),std::vector<int>(LIP_R+1));std::vector<V> foot(l.size()),tip(l.size());const Basis&B=T.S.B;
 for(size_t i=0;i<l.size();i++){V P=crestAt(T,e,l[i],n);const float X=c0.x+P.x,Y=c0.y+P.y;V g=F.out(X,Y);g=len(g)>1e-3f?norm(g):-T.N[e];
  auto at=[&](float w){return F.get(F.e,X+g.x*w,Y+g.y*w);};float lo=0,hi=.25f;while(hi<11&&at(hi)>0){lo=hi;hi+=.25f;}for(int q=0;q<14;q++){float m=.5f*(lo+hi);(at(m)>0?lo:hi)=m;}const float w=std::max(.02f,lo);
  for(int r=0;r<=LIP_R;r++){const float a=r>=LIP_R-1?1:1-std::pow(1-float(r)/(LIP_R-1),1.8f);float x=X+g.x*w*a,y=Y+g.y*w*a,z=P.z*(1-smooth(0.f,.5f,a*w))-.05f*smooth(0.f,.5f,a*w);
   if(r&&r<LIP_R){const V q=W.pt(under(x,y,0));const float to=F.get(F.e,x,y),in=smooth(0.f,.30f,a*w),m=lattice(x+.10f*noise(q*.8f,106),y+.10f*noise(q*.8f,107));z+=in*(.09f*noise(q*.8f,104)+.05f*(ridge(q*2.1f,105)-.35f));z-=in*.62f*HT*smooth(.08f,1.25f,m)*smooth(.5f,2.4f,to);z=std::max(-.9f*HT,std::min(-.02f,z));}
   if(r==LIP_R)z=-HT;
   v[i][r]=k.id(under(x,y,z),r==0);}
  tip[i]=k.p[size_t(v[i][LIP_R])];foot[i]=under(X,Y,-HT);}
 for(size_t i=0;i+1<l.size();i++)for(int r=0;r<LIP_R;r++){int a=v[i][r],b=v[i+1][r],c=v[i+1][r+1],d=v[i][r+1];if((i+r)&1){k.face(a,b,d);k.face(b,c,d);}else{k.face(a,b,c);k.face(a,c,d);}}
 const Mat m=waxMat(T.S,L,LIP,T.K[e],0);const V back=B.vec({0,0,-1}),in=B.vec(T.N[e]);auto add=[&](V a,V b,V c,V N){V w=cross(b-a,c-a);if(dot(w,w)<1e-14f)return;if(dot(w,N)<0)std::swap(b,c);o.t.push_back({a,b,c,N,N,N,m});};
 if(!joined)for(size_t i=0;i+1<l.size();i++){V a=W.pt(tip[i]),b=W.pt(tip[i+1]),c=W.pt(foot[i+1]),d=W.pt(foot[i]);add(a,b,c,back);add(a,c,d,back);}
 const int C=int(T.c.size());for(int c=0;c<C;c++)if(T.c[c].edge==e){int d=(c+1)%C;auto low=[&](V p){return under(p.x,p.y,-(baseDepth(p.x,p.y,0)+.15f+.02f*noise(B.pt(p)*.8f,47)));};V p=T.crest(c),q=T.crest(d);V a=B.pt(low(p)),b=B.pt(low(q)),x=B.pt(under(p.x,p.y,-HT)),y=B.pt(under(q.x,q.y,-HT));add(a,b,y,in);add(a,y,x,in);}
}
void append(Scene&s,Out&o){s.tris.insert(s.tris.end(),o.t.begin(),o.t.end());s.balls.insert(s.balls.end(),o.b.begin(),o.b.end());s.strands.insert(s.strands.end(),o.s.begin(),o.s.end());}
void build(Scene&s,const Sheet&h,bool joined,int lipRows=LIP_ROWS){
 const int W=h.i1-h.i0+1,H=h.j1-h.j0+1;if(W<1||H<1)return;struct Info{Fill f;int lod;uint32_t id;float age;bool air;};std::vector<Info> in(size_t(W)*H);
 for(int j=h.j0;j<=h.j1;j++)for(int i=h.i0;i<=h.i1;i++){Info&k=in[size_t(j-h.j0)*W+i-h.i0];k.f=h.fill?h.fill(i,j):EMPTY;k.lod=h.lod?std::max(0,std::min(4,h.lod(i,j))):2;k.id=cellId(i,j,h.seed);k.air=h.inside&&h.inside(centre(i,j))<EDGE_IN;if(k.air)k.f=NONE;k.age=h.age?sat(h.age(i,j)):ageOf(k.f,k.id)*(h.inside?.62f:1.f)*(h.inside?.35f+.65f*smooth(2.f,34.f,h.inside(centre(i,j))):1.f);}
 int heroes=0;for(auto&k:in)heroes+=k.lod==0&&k.f!=NONE;const bool rich=heroes<=16;auto res=[&](int lod)->const Res&{return lod==0&&rich?FINE:RES[lod];};
 auto get=[&](int i,int j)->const Info*{return i<h.i0||i>h.i1||j<h.j0||j>h.j1?nullptr:&in[size_t(j-h.j0)*W+i-h.i0];};std::vector<Out> out(in.size());
 if(h.inside)for(int turn=0;turn<2;turn++){std::vector<size_t> lone;for(int j=h.j0;j<=h.j1;j++)for(int i=h.i0;i<=h.i1;i++){size_t k=size_t(j-h.j0)*W+i-h.i0;if(in[k].f==NONE)continue;int n=0,cut=0;for(int e=0;e<6;e++){const Info*q=get(i+EDGE_NB[j&1][e][0],j+EDGE_NB[j&1][e][1]);const bool out=q?q->air:h.inside(centre(i+EDGE_NB[j&1][e][0],j+EDGE_NB[j&1][e][1]))<EDGE_IN;cut+=out;n+=q&&q->f!=NONE;}if(cut&&n<=2)lone.push_back(k);}for(size_t k:lone){in[k].f=NONE;in[k].air=true;}} // no single cell dangles from the border
 bool holes=false;for(int j=h.j0;j<=h.j1;j++)for(int i=h.i0;i<=h.i1;i++){Info&k=in[size_t(j-h.j0)*W+i-h.i0];if(k.f!=NONE||k.air)continue;for(int e=0;e<6;e++){const Info*q=get(i+EDGE_NB[j&1][e][0],j+EDGE_NB[j&1][e][1]);if(!q||q->f==NONE)k.air=true;}holes|=k.air;} // a lone gap waits for a hatch()
 Shape F;F.free=h.inside||holes;F.bent=bool(h.bow);
 if(F.free||F.bent){const float M=16;F.x0=h.i0*PITCH-M;F.y0=h.j0*ROW-M;F.H=W*H>2500?1.f:.5f;F.W=int(((W+.5f)*PITCH+2*M)/F.H)+2;F.R=int((H*ROW+2*M)/F.H)+2;
  if(h.inside)F.fill(F.in,[&](float x,float y){return h.inside({x,y,0});});
  else if(holes)F.fill(F.in,[&](float x,float y){float a=30,b=30;int J=int(std::lround(y/ROW)),I=int(std::lround(x/PITCH));for(int j=J-3;j<=J+3;j++)for(int i=I-4;i<=I+4;i++)if(const Info*q=get(i,j)){V c=centre(i,j);float d=std::hypot(c.x-x,c.y-y);(q->air?a:b)=std::min(q->air?a:b,d);}return .5f*(a-b);});
  if(F.free){F.slope(F.in,F.ix,F.iy);F.fill(F.e,[&](float x,float y){const V m=h.b.pt(under(x,y,-HT));return F.get(F.in,x,y)+std::max(.75f,1.25f+1.7f*noise(m*.11f,101)+.9f*noise(m*.36f,102)+.30f*noise(m*1.0f,103));});F.slope(F.e,F.ex,F.ey);}
  if(F.bent){F.fill(F.b,[&](float x,float y){return h.bow(x,y);});F.slope(F.b,F.bx,F.by);}}
 auto move=[&](std::vector<Tri>&t,std::vector<Ball>&ball){if(!F.free&&!F.bent)return;const Basis&B=h.b;auto lo=[&](V p){V d=p-B.p;return V{dot(d,B.x),dot(d,B.y),dot(d,B.z)};};auto ld=[&](V d){return V{dot(d,B.x),dot(d,B.y),dot(d,B.z)};};
  for(auto&q:t){V*P[3]={&q.a,&q.b,&q.c},*N[3]={&q.na,&q.nb,&q.nc};for(int c=0;c<3;c++){V n=ld(*N[c]);*P[c]=B.pt(F.move(lo(*P[c]),&n,1));*N[c]=B.vec(n);}}for(auto&q:ball)q.p=B.pt(F.move(lo(q.p),nullptr,0));};
 Skin skin;std::vector<std::vector<int>> hem(in.size());
 #pragma omp parallel for schedule(dynamic,1)
 for(int k=0;k<int(in.size());k++){
  int i=h.i0+k%W,j=h.j0+k/W;const Info&I=in[k];Out&o=out[k];if(I.f==NONE)continue;V c0=centre(i,j);Site S;S.B={h.b.pt(c0),h.b.x,h.b.y,h.b.z};S.id=I.id;S.lod=I.lod;
  const Res&R=res(I.lod);int n[6],nb[6];bool wall[6];for(int e=0;e<6;e++){const Info*q=get(i+EDGE_NB[j&1][e][0],j+EDGE_NB[j&1][e][1]);n[e]=R.edge;const bool end=!q||q->air;nb[e]=end?R.edge:q->f==NONE?RES[0].edge:res(q->lod).edge;const V c=centre(i+EDGE_NB[j&1][e][0],j+EDGE_NB[j&1][e][1]);const bool rag=end&&(h.inside?h.inside(c)<EDGE_IN||(q&&q->air&&h.inside(centre(i,j))<TAPER):q!=nullptr);wall[e]=end&&!rag;if(rag)hem[k].push_back(e);}
  Look L;L.age=I.age;L.wet=.15f+.7f*rnd(I.id,402);for(int b=-2;b<=2;b++)for(int a=-3;a<=3;a++)if(const Info*q=get(i+a,j+b);q&&!q->air){V d=centre(i+a,j+b)-c0;if(dot(d,d)<90)L.near.push_back({d,q->age});}
  bool old=I.f==BROOD||I.f==BORN||I.f==LARVA||I.f==EGG;Tube T(S,n,old?.55f+.4f*rnd(I.id,403):.25f*rnd(I.id,403));const int flip=0;o.t.reserve(I.lod==0?(rich?34000:15000):I.lod==1?4000:900);
  const bool fine=I.lod==0&&rich;
  if(I.lod==4||((I.f==BROOD||I.f==HONEY)&&I.lod==3)){Cap K{T,I.f!=HONEY,I.f==HONEY?.10f+.08f*rnd(I.id,404):.21f+.12f*rnd(I.id,404),0,L,false};cap(o,K,n,nb,R.cap,0);} // far away a closed cell is one block of wax
  else if(I.f==BROOD||I.f==HONEY){
   Cap K{T,I.f==BROOD,I.f==BROOD?.21f+.12f*rnd(I.id,404):.10f+.08f*rnd(I.id,404),I.f==BROOD?0.f:.16f*sq(rnd(I.id,412)),L,fine};Break G;
   if(I.f==HONEY&&I.lod<2&&rnd(I.id,405)<.10f){G.from=G.mid={1.1f*(rnd(I.id,406)-.5f),1.1f*(rnd(I.id,407)-.5f),0};G.full=.24f+.32f*rnd(I.id,408);G.seed(I.id);G.set(1);K.G=&G;} // the last hole is not closed yet
   auto seat=K.seats();std::vector<V> foot;cap(o,K,n,nb,R.cap,R.under,{},0,0,&foot);tube(o,T,L,R,n,nb,&seat,-1,flip,false,0,&foot);
  }else if(I.f==BORN){
   Cap K{T,true,.30f,0,L,fine};Break G;G.from={.8f*(rnd(I.id,413)-.5f),.8f*(rnd(I.id,414)-.5f),0};G.full=2.36f;G.seed(I.id,true);G.set(.84f+.16f*rnd(I.id,411));K.G=&G;
   auto seat=K.seats();Res Q=R;Q.capWall=R.wall;Q.floor=R.floor*3;std::vector<V> foot;cap(o,K,n,nb,std::max(2,R.cap/5),std::max(1,R.under/2),{},0,0,&foot);tube(o,T,L,Q,n,nb,&seat,-1,flip,true,0,&foot);
  }else{
   float d=I.f==NECTAR?.42f+1.7f*std::pow(rnd(I.id,409),2.f):2.0f+3.2f*rnd(I.id,410);bool full=I.f==POLLEN;tube(o,T,L,R,n,nb,nullptr,full?d+.9f:-1,flip,false,I.f==NECTAR?.72f:0.f);
   if(I.f==NECTAR)nectar(o,T,R.fill,d,I.id);
   if(full)pollen(o,T,R.fill,d,I.id,I.lod);
   if(I.f==LARVA||I.f==EGG)grub(o,T,I.lod,I.id,I.f==EGG);
  }
  midrib(o,T,L,flip,I.lod==0?6:I.lod==1?3:1);outside(o,T,L,n,nb,wall,flip);
  move(o.t,o.b);
 }
 if(F.free){Out o;for(size_t k=0;k<in.size();k++)if(!hem[k].empty()){ // the closing edge is one welded skin, the same from either face
   const int i=h.i0+int(k)%W,j=h.j0+int(k)/W;V c0=centre(i,j);Site S;S.B={h.b.pt(c0),h.b.x,h.b.y,h.b.z};S.id=in[k].id;const Res&R=res(in[k].lod);int n[6];for(int&e:n)e=R.edge;Look L;L.age=.1f;Tube T(S,n,0);for(int e:hem[k])lip(skin,o,T,L,c0,e,R.edge,F,h.b,joined,lipRows);}
  Site S;S.B=h.b;Look L;L.age=.1f;move(o.t,o.b);skin.settle(F);
  for(auto&t:skin.f){V a=skin.q[t[0]],b=skin.q[t[1]],c=skin.q[t[2]];if(dot(cross(b-a,c-a),cross(b-a,c-a))<1e-16f)continue;o.t.push_back({h.b.pt(a),h.b.pt(b),h.b.pt(c),h.b.vec(skin.n[t[0]]),h.b.vec(skin.n[t[1]]),h.b.vec(skin.n[t[2]]),waxMat(S,L,LIP,(a+b+c)/3.f,0)});}
  append(s,o);}
 size_t nt=s.tris.size();for(auto&o:out)nt+=o.t.size();s.tris.reserve(nt);for(auto&o:out)append(s,o);
}

} // namespace

void sheet(Scene&s,const Sheet&h){build(s,h,false);}
static void both(Scene&s,const Sheet&h,const std::function<Fill(int,int)>&back,int backLod,int lipRows){
 build(s,h,true,lipRows);Sheet g;g.b={h.b.p-h.b.z*THICK,-h.b.x,h.b.y,-h.b.z};g.i0=-h.i1-1;g.i1=-h.i0;g.j0=h.j0;g.j1=h.j1;g.seed=h.seed+101;g.lod=[=](int,int){return backLod;};
 auto same=[](int i,int j){return -i-(j&1);};                                              // the cell of the front face behind which this one lies
 g.fill=[&,same](int i,int j){int q=same(i,j);if(q<h.i0||q>h.i1)return NONE;Fill f=h.fill?h.fill(q,j):EMPTY;if(f==NONE){for(int e=0;e<6;e++){int a=q+EDGE_NB[j&1][e][0],b=j+EDGE_NB[j&1][e][1];if(a<h.i0||a>h.i1||b<h.j0||b>h.j1||(h.fill&&h.fill(a,b)==NONE))return NONE;}return EMPTY;}if(back){f=back(i,j);if(f==NONE)f=EMPTY;}return f;};
 if(h.age)g.age=[&,same](int i,int j){return h.age(std::max(h.i0,std::min(h.i1,same(i,j))),j);};
 if(h.inside)g.inside=[&](V p){p.x=-p.x;return h.inside(p);};
 if(h.bow)g.bow=[&](float x,float y){return -h.bow(-x,y);};
 build(s,g,true);
}
void lobe(Scene&s,const Sheet&h,const std::function<Fill(int,int)>&back,int backLod){both(s,h,back,backLod,LIP_ROWS);}
// Same comb and same surface, with a finer mesh on the front border
void lobeFineRim(Scene&s,const Sheet&h,const std::function<Fill(int,int)>&back,int backLod){both(s,h,back,backLod,LIP_FINE);}

void hatch(Scene&s,const Basis&cell,float open,float t,int seed){
 open=sat(open);Site S;S.B={cell.p,cell.x,cell.y*CT+cell.z*ST,cell.z*CT-cell.y*ST};S.id=hs(uint32_t(seed)*7919u+11);int n[6],nw[6],nb[6];for(int e=0;e<6;e++){n[e]=44;nw[e]=HERO.edge;nb[e]=RES[0].edge;}
 Look L;L.age=.72f;Tube T(S,n,.72f);Break G;G.from=gapCentre(0);G.mid=gapCentre(1);G.full=2.20f;G.seed(S.id,true);G.set(open);Cap K{T,true,.30f,0,L,true};
 static thread_local struct{Basis b;int seed=-1;std::vector<Tri> t;Field f;} keep; // walls and relief never move
 if(keep.seed!=seed||std::memcmp(&keep.b,&cell,sizeof cell)){Out o;Tube W(S,nw,.72f);Cap Q{W,true,K.dome,0,L,false};auto seat=Q.seats();tube(o,W,L,HERO,nw,nb,&seat,-1,0,true);midrib(o,W,L,0,8);K.sample(keep.f);keep.b=cell;keep.seed=seed;keep.t.swap(o.t);}
 Out o;K.F=&keep.f;K.G=&G;
 // cracks run ahead of the gap from its corners; new ones start as the bites go on
 std::vector<Crack> cr;for(int i=0;i<Break::N;i++){uint32_t id=hs(S.id+i*911u);if(rnd(id,1)<.36f)continue;float born=.70f*rnd(id,2);float k=smooth(born,born+.16f,open+.03f*(born<.12f));cr.push_back({G.a[i],k*(.45f+1.25f*rnd(id,3)),k*(.022f+.060f*sq(rnd(id,4))),int(id&0xffff)});}
 cap(o,K,n,nb,66,96,cr,smooth(.01f,.22f,open)*(1-.45f*smooth(.8f,1.f,open)),t);
 // cocoon silk felted into the inner face; threads end where the cap is torn
 Mat silk;silk.kind=snow::FUR;silk.color={.78f,.54f,.24f};silk.rough=.34f;silk.spec=0;
 for(int i=0;i<760;i++){uint32_t id=hs(S.id+i*31u);float r=2.35f*std::sqrt(rnd(id,1)),a=6.2831853f*rnd(id,2),dir=6.2831853f*rnd(id,3),l=.35f+1.05f*rnd(id,4);V c{r*std::cos(a),r*std::sin(a),0},d{std::cos(dir),std::sin(dir),0},w{-d.y,d.x,0};float b=.30f*(rnd(id,5)-.5f);V p[4]={c-d*(l*.5f),c-d*(l*.17f)+w*(b*l),c+d*(l*.17f)+w*(b*l*1.2f),c+d*(l*.5f)};
  if(len(p[0])>2.30f||len(p[3])>2.30f)continue;
  auto bz=[&](float u){float v=1-u;return p[0]*(v*v*v)+p[1]*(3*u*v*v)+p[2]*(3*u*u*v)+p[3]*(u*u*u);};
  auto left=[&](V q){V g=q-G.from;float m=len(g);return m<1e-5f?-1.f:m-K.edge(g/m);};float u0=0,u1=1; // wax still there at q
  if(open>0){const int N=12;float f[N+1];for(int k=0;k<=N;k++)f[k]=left(bz(float(k)/N));int A0=-1,B0=-1;for(int k=0;k<=N;){if(f[k]<=0){k++;continue;}int e=k;while(e<N&&f[e+1]>0)e++;if(A0<0||e-k>B0-A0){A0=k;B0=e;}k=e+1;}
   if(A0<0)continue;
   u0=A0?(A0-f[A0]/(f[A0]-f[A0-1]))/N:0;u1=B0<N?(B0+f[B0]/(f[B0]-f[B0+1]))/N:1;}
  float span=u1-u0;if(span<.02f)continue;
  auto dv=[&](float u){float v=1-u;return ((p[1]-p[0])*(v*v)+(p[2]-p[1])*(2*u*v)+(p[3]-p[2])*(u*u))*3.f;};V q0=bz(u0),q3=bz(u1),q[4]={q0,q0+dv(u0)*(span/3),q3-dv(u1)*(span/3),q3};float up=.006f+.02f*rnd(id,6);
  for(auto&x:q)x.z=K.rest(x.x,x.y)+K.under(x.x,x.y,open>0?std::max(0.f,left(x)):9)-up;
  float cut=u1<1?smooth(0,.12f,1-u1)*smooth(0,.3f,open):0;q[3]=q[3]+V{0,0,cut*(.12f*(rnd(id,7)-.3f)+.012f*noise(V{t*2.5f,float(i),0},95))};
  float rad=(.0022f+.0026f*rnd(id,8))*smooth(.02f,.12f,span);Strand k;k.p0=S.B.pt(q[0]);k.p1=S.B.pt(q[1]);k.p2=S.B.pt(q[2]);k.p3=S.B.pt(q[3]);k.r0=rad;k.r1=rad*.75f;k.mat=silk;o.s.push_back(k);}
 // crumbs swept along by the torn edge; each grows out of the cap as the edge arrives, so nothing appears at once
 for(int i=0;i<54;i++){uint32_t id=hs(S.id+i*77u+5);float a=6.2831853f*rnd(id,1),at=.03f+.9f*rnd(id,2),k=smooth(at,at+.09f,open);if(k<=0)continue;
  V d{std::cos(a),std::sin(a),0};float e=K.edge(d),off=.02f+.34f*sq(rnd(id,3)),r=(.022f+.060f*sq(rnd(id,4)))*k;V p=G.from+d*(e+off);float hx=K.hexr(p.x,p.y);if(hx>.985f)p=p*(.985f/hx);
  p.z=std::min(Cap::soft(K.rest(p.x,p.y))+.35f*r,.345f-r*.6f);float w=6.28f*rnd(id,5);V x=norm(V{std::cos(w),std::sin(w),.3f*(rnd(id,6)-.5f)}),z=norm(V{.5f*(rnd(id,7)-.5f),.5f*(rnd(id,8)-.5f),1}),y=norm(cross(z,x));x=cross(y,z);Mat m=waxMat(S,L,rnd(id,9)<.5f?TORN:CAP_BROOD,p,0);m.extra=-m.extra;flake(o,S.B.pt(p),S.B.vec(x),S.B.vec(y),S.B.vec(z),r,.55f,id,m);}
 s.tris.reserve(s.tris.size()+keep.t.size()+o.t.size());s.tris.insert(s.tris.end(),keep.t.begin(),keep.t.end());append(s,o);
}

void crumbs(Scene&s,const Basis&cell,const std::function<float(float)>&openAt,float t,int seed,float slow){
 if(!openAt)return;Site S;S.B={cell.p,cell.x,cell.y*CT+cell.z*ST,cell.z*CT-cell.y*ST};S.id=hs(uint32_t(seed)*7919u+11);Look L;L.age=.72f;Out o;slow=std::max(.05f,slow);const float life=.34f*slow,step=1/240.f;
 for(int i=0;i<64;i++){uint32_t id=hs(S.id+i*131u+9);float at=.02f+.95f*rnd(id,1);if(sat(openAt(t))<at||sat(openAt(t-life))>=at)continue;
  float a=t-life,b=t;for(float q=t-life;q<t;q+=step)if(sat(openAt(q+step))>=at){a=q;b=std::min(t,q+step);break;}for(int k=0;k<14;k++){float m=.5f*(a+b);(sat(openAt(m))>=at?b:a)=m;}
  float x=(t-b)/slow,an=6.2831853f*rnd(id,2);V d{std::cos(an),std::sin(an),0};V p=gapCentre(at)+d*gapRadius(at);p.z=.12f;V v=d*(8*rnd(id,3)-3)+V{0,0,14+26*rnd(id,4)};float drag=9,k=(1-std::exp(-drag*x))/drag;
  V w=S.B.pt(p)+S.B.vec(v)*k+V{0,-9810.f/drag*(x-k),0};float r=(.025f+.055f*sq(rnd(id,5)))*smooth(0,.012f,x),sp=(rnd(id,6)-.5f)*60*x;V z=norm(V{rnd(id,7)-.5f,rnd(id,8)-.5f,rnd(id,9)-.5f}),u=norm(cross(std::fabs(z.x)<.8f?V{1,0,0}:V{0,1,0},z)),y=cross(z,u);V ax=u*std::cos(sp)+y*std::sin(sp),ay=cross(z,ax);
  Mat m=waxMat(S,L,rnd(id,10)<.5f?TORN:CAP_BROOD,p,0);m.extra=-m.extra;if(r>1e-4f)flake(o,w,ax,ay,z,r,.5f,id,m);}
 append(s,o);
}
}}

#ifdef COMB_CHECK
// Rules for the cells, measured on the triangles themselves. Build: g++ -std=c++17 -O2 -fopenmp -DCOMB_CHECK -Iinclude src/comb.cpp -o build/comb_check
#include <cstdio>
using namespace bee;using namespace bee::comb;
namespace {
struct Seg{V a,b;};
std::vector<Seg> slice(const std::vector<Tri>&t,V c,float z){std::vector<Seg> o;for(auto&q:t){V p[3]={q.a,q.b,q.c},x[3];int n=0;if(std::hypot(q.a.x-c.x,q.a.y-c.y)>8)continue;for(int i=0;i<3;i++){V a=p[i],b=p[(i+1)%3];if((a.z<z)!=(b.z<z))x[n++]=mix(a,b,(z-a.z)/(b.z-a.z));}if(n==2)o.push_back({x[0],x[1]});}return o;}
std::vector<float> hits(const std::vector<Seg>&s,V o,V d){std::vector<float> r;for(auto&q:s){float ax=q.a.x-o.x,ay=q.a.y-o.y,bx=q.b.x-q.a.x,by=q.b.y-q.a.y,D=d.x*by-d.y*bx;if(std::fabs(D)<1e-12f)continue;float t=(ax*by-ay*bx)/D,u=(ax*d.y-ay*d.x)/D;if(t>0&&u>=-1e-4f&&u<=1.0001f)r.push_back(t);}std::sort(r.begin(),r.end());return r;}
struct Hex{float bend=0,angle=0,fill=0,ratio=9,thin=9,thick=0;};
Hex measure(const std::vector<Tri>&t,V c,float z,bool walls){ // the bore around c at height z
 auto s=slice(t,c,z);const float PI=3.14159265f;Hex h;V n[6];float dist[6],wall[6];std::vector<V> pt(720);for(int i=0;i<720;i++){float a=i*PI/360;V d{std::cos(a),std::sin(a),0};auto r=hits(s,c,d);pt[i]=d*(r.empty()?99.f:r[0]);}
 for(int e=0;e<6;e++){std::vector<V> q;for(int i=e*120-48;i<=e*120+48;i++)q.push_back(pt[(i+720)%720]);V m{};for(auto&p:q)m+=p;m=m/float(q.size());float xx=0,xy=0,yy=0;for(auto&p:q){V k=p-m;xx+=k.x*k.x;xy+=k.x*k.y;yy+=k.y*k.y;}float g=.5f*std::atan2(2*xy,xx-yy);n[e]={-std::sin(g),std::cos(g),0};dist[e]=dot(n[e],m);if(dist[e]<0){dist[e]=-dist[e];n[e]=-n[e];}for(auto&p:q)h.bend=std::max(h.bend,std::fabs(dot(n[e],p)-dist[e]));
  auto r=hits(s,c,n[e]);wall[e]=r.size()>1?r[1]-r[0]:0;if(walls){h.thin=std::min(h.thin,wall[e]);h.thick=std::max(h.thick,wall[e]);}}
 for(int e=0;e<6;e++){int f=(e+1)%6;float D=n[e].x*n[f].y-n[e].y*n[f].x;V x{(dist[e]*n[f].y-dist[f]*n[e].y)/D,(n[e].x*dist[f]-n[f].x*dist[e])/D,0};auto r=hits(s,c,norm(x));h.fill=std::max(h.fill,len(x)-(r.empty()?0:r[0]));h.angle=std::max(h.angle,std::fabs(std::acos(dot(n[e],n[f]))*57.2958f-60));h.ratio=std::min(h.ratio,2*(r.empty()?0:r[0])/(dist[e]+dist[f]));}
 return h;}
}
int main(){
 int bad=0;auto rule=[&](bool ok){bad+=!ok;return ok?"ok":"FAIL";};
 std::printf("Rules: side within .04 mm of straight | corner rounded off by <= .06 mm | corners 120 +-9 deg | corner/flat radius >= 1.125 (circle 1, perfect hexagon 1.155) | shared wall .07-.16 mm below the rim\n");
 for(int lod=0;lod<4;lod++)for(float d:{.5f,2.f,5.f,8.f}){Hex w;for(int seed:{3,7,11}){Scene s;Sheet h;h.i0=h.j0=-3;h.i1=h.j1=3;h.seed=seed;h.b.p={seed*41.f,seed*23.f,0};h.lod=[=](int,int){return lod;};sheet(s,h);for(int j=-1;j<=1;j++)for(int i=-1;i<=1;i++){V c=h.b.p+centre(i,j);c.y-=std::tan(TILT)*d;Hex q=measure(s.tris,c,-d,true);w.bend=std::max(w.bend,q.bend);w.fill=std::max(w.fill,q.fill);w.angle=std::max(w.angle,q.angle);w.ratio=std::min(w.ratio,q.ratio);w.thin=std::min(w.thin,q.thin);w.thick=std::max(w.thick,q.thick);}}
  std::printf("level %d depth %.1f  bend %.3f  corner %.3f  angle %4.1f  ratio %.3f  wall %.3f-%.3f  %s\n",lod,d,w.bend,w.fill,w.angle,w.ratio,w.thin,w.thick,rule(w.bend<=.04f&&w.fill<=.06f&&w.angle<=9&&w.ratio>=1.125f&&(d<1||(w.thin>=.07f&&w.thick<=.16f))));}
 const Basis c=cell(Basis{},0,0);
 for(int seed:{5,9}){Scene s;hatch(s,c,1,0,seed);for(float d:{2.f,5.f,8.f}){Hex q=measure(s.tris,{0,-std::tan(TILT)*d,0},-d,false);std::printf("hatch %d walls depth %.1f  bend %.3f  corner %.3f  angle %4.1f  ratio %.3f  %s\n",seed,d,q.bend,q.fill,q.angle,q.ratio,rule(q.bend<=.04f&&q.fill<=.06f&&q.angle<=9&&q.ratio>=1.125f));}
  std::vector<float> r(360,9.f);float zm=-9;for(auto&t:s.tris)for(V p:{t.a,t.b,t.c}){zm=std::max(zm,p.z);if(p.z<-1.0f)continue;int a=int(std::atan2(p.y,p.x)*57.29578f+360)%360;r[a]=std::min(r[a],std::hypot(p.x,p.y));}float flat=0,corner=0,lo=9;for(int e=0;e<6;e++){float f=0,k=0;for(int i=-6;i<=6;i++){f+=r[(e*60+i+360)%360]/13;k+=r[(e*60+30+i)%360]/13;}flat+=f/6;corner+=k/6;}for(float x:r)lo=std::min(lo,x);
  std::printf("hatch %d open hole: flat %.2f  corner %.2f  ratio %.3f  narrowest %.2f mm  top %.3f  %s\n",seed,flat,corner,corner/flat,lo,zm,rule(corner/flat>=1.07f&&lo>=1.9f&&zm<=.35f));}
 { // hanging comb: finite, repeatable, and closed. Every straight line enters and leaves the wax equally often
  Sheet h;h.i0=-6;h.i1=6;h.j0=-11;h.j1=0;h.seed=4;h.inside=[](V p){return tongue(p,60,48,4);};h.bow=[](float x,float y){return .8f*std::sin(.06f*x)*std::sin(.04f*y);};h.fill=[](int i,int j){return wild(centre(i,j),60,48,4);};h.lod=[](int i,int){return i>0?1:2;};Scene s,s2;lobe(s,h);lobe(s2,h);size_t nan=0,flip=0;float top=-9,low=9;for(auto&t:s.tris){for(V p:{t.a,t.b,t.c}){nan+=!std::isfinite(p.x+p.y+p.z);top=std::max(top,p.z);low=std::min(low,p.z);}for(V n:{t.na,t.nb,t.nc})nan+=!(std::fabs(len(n)-1)<.01f);flip+=dot(cross(t.b-t.a,t.c-t.a),t.na+t.nb+t.nc)<0;}
  int leak=0,rays=0;
  #pragma omp parallel for reduction(+:leak,rays) schedule(dynamic,8)
  for(int k=0;k<1200;k++){V a=V{70*(rnd(k,1)-.5f),-60*rnd(k,2)-1,60.f},b=V{70*(rnd(k,3)-.5f),-60*rnd(k,4)-1,-80.f};if(k%3==0){a={90,-50*rnd(k,1)-4,-23*rnd(k,2)};b={-90,-50*rnd(k,3)-4,-23*rnd(k,4)};}V d=b-a;int sum=0,n=0;for(auto&t:s.tris){if(t.mat.kind!=snow::WAX)continue;V u=t.b-t.a,v=t.c-t.a,p=cross(d,v);float det=dot(u,p);if(std::fabs(det)<1e-9f)continue;V w=a-t.a;float x=dot(w,p)/det;if(x<0||x>1)continue;V q=cross(w,u);float y=dot(d,q)/det;if(y<0||x+y>1)continue;float z=dot(v,q)/det;if(z<0||z>1)continue;sum+=det>0?1:-1;n++;}rays++;leak+=sum!=0;}
  const bool same=s.tris.size()==s2.tris.size()&&!std::memcmp(s.tris.data(),s2.tris.data(),s.tris.size()*sizeof(Tri));
  std::printf("hanging comb: %zu tris  z %.2f to %.2f  invalid %zu  normals against the face %.2f %%  open lines %d of %d  repeat %s  %s\n",s.tris.size(),low,top,nan,100.*flip/s.tris.size(),leak,rays,same?"identical":"DIFFERENT",rule(!nan&&same&&leak*50<=rays));}
 std::printf("%d rule%s broken\n",bad,bad==1?"":"s");return bad?1:0;
}
#endif
