#include "optics.hpp"
#include "shell.hpp"
// Compound eyes, ocelli, antennae, labrum, mandibles, proboscis. Everything is built in unscaled head-local mm and placed once by Face.
// Eyes, sockets, ocelli and labrum are seated on bee::form (shell.hpp). Pure function of Actor, no state besides shared templates.
namespace bee {
namespace {
constexpr float PI=3.14159265f;
// ---- head-local anchors, left side, mirror x
struct Seats{Basis eye;V socket,socketN,oc[3],ocN[3];float lipZ,lipBow;};
const Seats& seats(){static const Seats S=[]{Seats q;q.eye=form::eyeBase();V a=form::socketAntenna;auto f=form::face(a.x,a.y);q.socket=f.ok?f.p:a;q.socketN=f.ok?norm(mix(f.n,V(.12f,.15f,.98f),.5f)):V(.12f,.15f,.98f);
  V side=form::ocellusSide,o[3]={form::ocellusMid,side,{-side.x,side.y,side.z}};for(int i=0;i<3;i++){auto h=form::headAlong(o[i]-V(0,.1f,0));q.oc[i]=h.ok?h.p:o[i];q.ocN[i]=h.ok?h.n:norm(o[i]);}
  auto m=form::face(0,-1.12f),e=form::face(.40f,-1.12f);q.lipZ=m.ok?m.p.z-.035f:.66f;q.lipBow=m.ok&&e.ok?std::max(.1f,(m.p.z-e.p.z)/.16f):.5f;return q;}();return S;}
constexpr float EYE_EDGE=1.655f,EYE_SKIRT=1.80f; // lenses run on under the cuticle edge, dark backing below them
const V JAW{.70f,-1.20f,.24f},JAW_TIP{-.015f,-1.83f,.47f},TONGUE{0,-1.38f,.12f},MOUTH{0,-1.72f,.43f};
constexpr float SCAPE=1.35f,FLAG=2.87f,LAPS=5.f,SLACK=.45f,DIP=.10f,LIFT=.65f,REACH=4.6f,REST=1.05f;

float sat(float x){return x<0?0:x>1?1:x;}
float mixf(float a,float b,float t){return a+(b-a)*t;}
float smooth(float a,float b,float x){x=sat((x-a)/(b-a));return x*x*(3-2*x);}
uint32_t hashu(uint32_t x){x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;return x^x>>16;}
struct Rng{uint32_t s;float operator()(){s=hashu(s+0x9e3779b9u);return (s>>8)*(1.f/16777216.f);}float pm(){return 2*(*this)()-1;}};
// C2 value noise, -1..1
float wander(float x,int seed){float f=std::floor(x);int i=int(f);x-=f;auto h=[&](int k){return (hashu(uint32_t(k)*7919u+uint32_t(seed)*104729u+17u)>>8)*(2.f/16777216.f)-1;};
 return mixf(h(i),h(i+1),x*x*x*(x*(6*x-15)+10));}
V spin(V v,V k,float a){float c=std::cos(a),s=std::sin(a);return v*c+cross(k,v)*s+k*(dot(k,v)*(1-c));}
V flip(V v,int side){return {v.x*side,v.y,v.z};}
Mat mat(int kind,V c,float rough,float spec=.045f,float extra=0){Mat m;m.kind=kind;m.color=c;m.rough=rough;m.spec=spec;m.extra=extra;return m;}
V tone(V c,float f){return c*f;}

struct Face {
 Scene&s;const Actor&a;Basis h;float k;
 Face(Scene&S,const Actor&A):s(S),a(A),h(head(A)),k(A.scale){}
 V pt(V v)const{return h.p+h.vec(v)*k;}
 V local(V actor)const{V d=(a.pt(actor)-h.p)/k;return {dot(d,h.x),dot(d,h.y),dot(d,h.z)};} // actor-local to head-local
 V callow(V c)const{return mix(c,V(.26f,.20f,.13f),.45f*sat(1-2*a.age));}
 void tri(V p,V q,V r,V np,V nq,V nr,const Mat&m){V g=cross(q-p,r-p);if(dot(g,np+nq+nr)<0){std::swap(q,r);std::swap(nq,nr);}
  s.tris.push_back({pt(p),pt(q),pt(r),h.vec(np),h.vec(nq),h.vec(nr),m});}
 void hair(V p,V d,V bend,float L,float r0,float r1,const Mat&m){V e=p+d*L+bend*L;
  s.strands.push_back({pt(p),pt(p+d*(L*.33f)+bend*(L*.08f)),pt(p+d*(L*.67f)+bend*(L*.42f)),pt(e),r0*k,r1*k,m});}
 // Rows of points, rows*cols, closed around columns when wrap. M(i,j) colours a quad. Normals from the grid, turned away from the row centres.
 template<class M> void grid(const std::vector<V>&P,int rows,int cols,bool wrap,M&&m){
  std::vector<V> N(P.size()),C(rows);auto at=[&](int i,int j){return P[size_t(i*cols+j)];};
  for(int i=0;i<rows;i++){V c;for(int j=0;j<cols;j++)c+=at(i,j);C[i]=c/float(cols);}
  for(int i=0;i<rows;i++)for(int j=0;j<cols;j++){int jl=wrap?(j+cols-1)%cols:std::max(0,j-1),jr=wrap?(j+1)%cols:std::min(cols-1,j+1),iu=std::max(0,i-1),id=std::min(rows-1,i+1);
   V n=cross(at(i,jr)-at(i,jl),at(id,j)-at(iu,j));V o=at(i,j)-C[i];
   if(wrap&&dot(o,o)<1e-8f){n=i==0?C[0]-C[1]:C[rows-1]-C[rows-2];o=n;}      // closed end
   else if(!wrap)o=at(i,j)-(C[0]+C[rows-1])*.5f;
   if(dot(n,n)<1e-13f){n=i==0?C[0]-C[1]:i==rows-1?C[rows-1]-C[rows-2]:o;o=n;} // collapsed edge
   if(dot(n,o)<0)n=-n;
   N[size_t(i*cols+j)]=norm(n);}
  for(int i=0;i+1<rows;i++)for(int j=0;j<(wrap?cols:cols-1);j++){int q=(j+1)%cols;size_t a0=i*cols+j,a1=i*cols+q,b0=a0+cols,b1=a1+cols;Mat mm=m(i,j);
   tri(P[a0],P[a1],P[b1],N[a0],N[a1],N[b1],mm);tri(P[a0],P[b1],P[b0],N[a0],N[b1],N[b0],mm);}
 }
};

// ---------------------------------------------------------------- eyes
const V EYE_R{form::eyeOut,form::eyeLong,form::eyeFront}; // x out, y long, z front
V eyeSphere(V s){return seats().eye.pt({EYE_R.x*s.x,EYE_R.y*s.y,EYE_R.z*s.z});}
V eyeNormal(V s){return norm(seats().eye.vec({s.x/EYE_R.x,s.y/EYE_R.y,s.z/EYE_R.z}));}
V eyePolar(float th,float ph){float r=std::sin(th);return {std::cos(th),r*std::sin(ph),r*std::cos(ph)};}
struct Facet{V c,n,in[6],nin[6],rim[6],nrim[6];float tint;};
struct EyeModel{std::vector<Facet> f;std::vector<std::pair<V,V>> bristle;float pitch=0;};
// Unroll the dome along its meridians, lay an honest hexagonal lattice on it, larger low in front, then roll it back.
V unroll(float x,float y,float&theta){
 float r=std::sqrt(x*x+y*y);theta=0;if(r<1e-7f)return {1,0,0};
 V d=norm(V(0,y/EYE_R.y,x/EYE_R.z));auto speed=[&](float th){float c=std::cos(th);return len(V(-EYE_R.x*std::sin(th),EYE_R.y*d.y*c,EYE_R.z*d.z*c));};
 float th=0,done=0,h=.02f;while(done<r&&th<2.2f){float v=speed(th+h*.5f),st=std::min(h,(r-done)/v);th+=st;done+=st*v;if(st<h)break;}
 theta=th;return V(std::cos(th),0,0)+d*std::sin(th);
}
const EyeModel& eyeModel(){
 static const EyeModel model=[]{
  EyeModel m;auto warp=[](float x,float y,float&X,float&Y){float t=y/1.45f;X=x*(1-.13f*t+.05f*x);Y=y*(1-.065f*t);}; // facets grow downward and forward
  auto count=[&](float d){int n=0,R=int(2.f/d)+2;for(int j=-R;j<=R;j++)for(int i=-R;i<=R;i++){float x=(i+.5f*(j&1))*d,y=j*d*.8660254f,X,Y,th;if(x*x+y*y>3.4f)continue;warp(x,y,X,Y);unroll(X,Y,th);n+=th<EYE_EDGE;}return n;};
  float d=.026f;for(int i=0;i<4;i++)d*=std::sqrt(count(d)/5080.f);m.pitch=d;
  int R=int(2.f/d)+2;float cr=d/std::sqrt(3.f);Rng g{911};
  for(int j=-R;j<=R;j++)for(int i=-R;i<=R;i++){float x=(i+.5f*(j&1))*d,y=j*d*.8660254f,X,Y,th;if(x*x+y*y>3.4f)continue;warp(x,y,X,Y);V s=unroll(X,Y,th);if(th>=EYE_EDGE)continue;
   Facet f;V n=eyeNormal(s),flat=eyeSphere(s);float a1=std::sin(7.1f*Y+3.3f*X+.4f),a2=std::sin(5.3f*X-4.7f*Y+1.9f),a3=std::sin(13.7f*Y+9.1f*X+2.6f);
   V set=V(g.pm(),g.pm(),g.pm())*.017f+V(.4f*a2,a1,a2)*.010f+V(0,a3,-a3)*.005f;set=set-n*dot(set,n);float arch=.90f+.20f*g();
   f.n=norm(n+set);f.c=flat+n*.0016f;f.tint=(.95f+.10f*g())*(1+.09f*a1*a2+.05f*a3);
   for(int q=0;q<6;q++){float a=PI/6+q*PI/3,cx,cy,ct;warp(x+cr*std::cos(a),y+cr*std::sin(a),cx,cy);V cs=unroll(cx,cy,ct);V p=eyeSphere(cs),cn=eyeNormal(cs),o=norm(p-flat);
    f.rim[q]=p-cn*.0016f;f.nrim[q]=norm(cn+o*(.40f*arch)+set);f.in[q]=mix(flat,p,.80f)-n*.0002f;f.nin[q]=norm(n+o*(.24f*arch)+set);}
   m.f.push_back(f);
   // bristles stand on facet corners about 70 um apart: one facet in seven
   if(th<1.46f&&hashu(uint32_t((i+500)*4099+(j+500)))%7==0)m.bristle.push_back({f.rim[0],eyeNormal(s)});}
  return m;}();
 return model;
}
void eyes(Face&F){
 const Actor&a=F.a;V base=F.callow({.0115f,.0076f,.0056f});
 for(int side:{1,-1}){
  if(a.lod==0){
   const EyeModel&E=eyeModel();
   for(auto&f:E.f){float low=.9f+.25f*sat(.5f-f.c.y*.5f);Mat lens=mat(COMPOUND,tone(base,f.tint*low),.21f,.045f,E.pitch),seam=mat(COMPOUND,mix(base,V(.030f,.019f,.011f),.45f),.30f,.045f,E.pitch);
    V c=flip(f.c,side),n=flip(f.n,side);V in[6],nin[6],r[6],nr[6];for(int q=0;q<6;q++){in[q]=flip(f.in[q],side);nin[q]=flip(f.nin[q],side);r[q]=flip(f.rim[q],side);nr[q]=flip(f.nrim[q],side);}
    for(int q=0;q<6;q++){int w=(q+1)%6;F.tri(c,in[q],in[w],n,nin[q],nin[w],lens);F.tri(in[q],r[q],r[w],nin[q],nr[q],nr[w],seam);F.tri(in[q],r[w],in[w],nin[q],nr[w],nin[w],seam);}}
  }
  // smooth dome: the backing behind the facets at lod 0, the whole eye beyond
  int rows=a.lod==0?20:a.lod==1?27:a.lod==2?7:4,cols=a.lod==0?40:a.lod==1?52:a.lod==2?14:7;float edge=EYE_SKIRT,in=a.lod==0?.010f:0;
  Mat m=a.lod==0?mat(CHITIN,F.callow({.020f,.0135f,.0092f}),.55f,.035f):mat(COMPOUND,base,a.lod==1?.27f:.32f);
  std::vector<V> P(size_t(rows*cols)),N(P.size());
  for(int i=0;i<rows;i++)for(int j=0;j<cols;j++){V s=eyePolar(edge*i/(rows-1),2*PI*j/cols);V n=eyeNormal(s);P[size_t(i*cols+j)]=flip(eyeSphere(s)-n*in,side);N[size_t(i*cols+j)]=flip(n,side);}
  for(int i=0;i+1<rows;i++)for(int j=0;j<cols;j++){int q=(j+1)%cols,A=i*cols+j,B=i*cols+q,C=A+cols,D=B+cols;if(i)F.tri(P[A],P[B],P[D],N[A],N[B],N[D],m);F.tri(P[A],P[D],P[C],N[A],N[D],N[C],m);}
  if(a.lod<=1){const EyeModel&E=eyeModel();Rng g{uint32_t(a.seed*977+side*31+5)};Mat hm=mat(FUR,F.callow({.215f,.160f,.098f}),.40f,0);
   for(size_t i=0;i<E.bristle.size();i++){float u=g(),v=g(),w=g(),L=mixf(.07f,.20f,std::pow(g(),1.3f));if(a.lod==1&&i%2)continue;if(u<.30f*smooth(.55f,1,a.age))continue;
    auto&b=E.bristle[i];V n=flip(b.second,side),dn=norm(V(0,-1,0)-n*(-n.y));V d=norm(n+dn*.16f+V(v-.5f,w-.5f,u-.5f)*.42f);
    F.hair(flip(b.first,side),d,dn*(.05f+.12f*v),L,a.lod?.0028f:.0019f,.0003f,hm);}}
 }
}
void ocelli(Face&F){
 if(F.a.lod>=2)return;
 const Seats&S=seats();
 int rows=F.a.lod?6:13,cols=F.a.lod?16:36;Mat m=mat(COMPOUND,F.callow({.020f,.0095f,.0036f}),.06f,.045f);
 for(int l=0;l<3;l++){struct{V p,n;float r;}o{S.oc[l],S.ocN[l],l?.14f:.15f};V x=norm(cross(o.n,V(0,0,1))),y=cross(o.n,x);std::vector<V>P,N;float big=o.r*1.42f,mx=std::asin(1/1.42f)+.16f,sink=big*std::cos(std::asin(1/1.42f))+.006f;V c=o.p-o.n*sink;
  for(int i=0;i<rows;i++)for(int j=0;j<cols;j++){float t=mx*i/(rows-1),f=2*PI*j/cols;V n=o.n*std::cos(t)+(x*std::cos(f)+y*std::sin(f))*std::sin(t);P.push_back(c+n*big);N.push_back(n);}
  for(int i=0;i+1<rows;i++)for(int j=0;j<cols;j++){int q=(j+1)%cols,A=i*cols+j,B=i*cols+q,C=A+cols,D=B+cols;if(i)F.tri(P[A],P[B],P[D],N[A],N[B],N[D],m);F.tri(P[A],P[D],P[C],N[A],N[D],N[C],m);}}
}

// ---------------------------------------------------------------- antennae
struct Antenna{V root,elbow,tip,bow;};
V aim(float out,float up,int side){return {side*std::sin(out)*std::cos(up),std::sin(up),std::cos(out)*std::cos(up)};}
Antenna antenna(const Face&F,int side){
 const Actor&a=F.a;int sd=a.seed*8+(side>0?1:5);float live=a.still?0.f:1.f,t=a.t,fl=sat(a.flight),calm=mixf(1,.30f,fl)*live;
 Antenna A;A.root=flip(seats().socket,side);
 if(a.pov){ // staged to the lens in actor space, so head motion cannot break the framing
  V e{side*1.30f,.95f,3.95f},p{side*2.26f,.96f,6.75f};p+=V(side*.06f*wander(t*1.3f,sd),.07f*wander(t*1.6f,sd+1),.05f*wander(t*.9f,sd+2))*live;
  p.y+=live*.006f*std::sin(float(2*double(PI)*std::fmod(a.beats,1.0)));A.elbow=F.local(e);A.tip=F.local(p);A.bow=F.local(V(0,.33f,0))-F.local({});
 }else{
  float w=sat(a.walk)*(1-fl),eat=smooth(.2f,.6f,a.sip),wk=sat(a.work),meet=smooth(.1f,.3f,a.pitch)*smooth(.02f,.12f,a.sip);
  float so=.62f+.15f*wander(t*.8f,sd)*calm,su=.60f+.13f*wander(t*.95f,sd+1)*calm;       // scape: slow socket sweeps
  float fo=.35f+.17f*wander(t*1.25f,sd+2)*calm,fu=-.55f+.20f*wander(t*1.7f,sd+3)*calm;  // distal arm: quicker elbow bends
  so=mixf(so,.56f,fl*.8f);su=mixf(su,.36f,fl*.8f);fo=mixf(fo,.30f,fl*.8f);fu=mixf(fu,-.16f,fl*.8f);
  float step=2*PI*a.gait+(side>0?0:PI);fu+=w*live*(-.16f+.20f*std::sin(step));fo+=w*live*.10f*std::cos(step);
  fu+=eat*(-.16f+live*.10f*wander(t*3.1f,sd+4));so+=.10f*eat;
  fu+=wk*(-.34f+live*.13f*wander(t*4.2f,sd+5));fo-=.18f*wk;
  so+=.34f*meet;fo+=.62f*meet;fu+=.42f*meet;
  if(side<0){float hold=smooth(.35f,.55f,a.sip);su+=.22f*hold;fo+=.22f*hold;fu+=.30f*hold;} // right one stays clear of the feeding camera
  A.elbow=A.root+aim(so,su,side)*SCAPE;V d=aim(fo,fu,side);A.tip=A.elbow+d*FLAG;V up=norm(V(0,1,0)-d*d.y);
  A.bow=up*(.16f+.08f*calm*wander(t*1.1f,sd+6)+.10f*wk);
  A.tip.y+=fl*live*.004f*std::sin(float(2*double(PI)*std::fmod(a.beats,1.0)));
 }
 return A;
}
struct Path{V a,b,c;std::vector<float> cum;float L=0; // quadratic arc walked by length
 Path(V A,V bow,V C):a(A),b((A+C)*.5f+bow),c(C){V q=a;cum.push_back(0);for(int i=1;i<=48;i++){V p=at(i/48.f);L+=len(p-q);cum.push_back(L);q=p;}}
 V at(float u)const{return a*((1-u)*(1-u))+b*(2*u*(1-u))+c*(u*u);}
 V tan(float u)const{return norm((b-a)*(1-u)+(c-b)*u);}
 float u(float s)const{s=std::max(0.f,std::min(L,s));int i=1;while(i<48&&cum[size_t(i)]<s)i++;float d=cum[size_t(i)]-cum[size_t(i-1)];return (i-1+(d>0?(s-cum[size_t(i-1)])/d:0))/48.f;}
};
void antennae(Face&F){
 const Actor&a=F.a;int lod=a.lod;int sides=lod==0?30:lod==1?14:lod==2?8:3;
 V dark=F.callow({.0165f,.0098f,.0060f}),brown=F.callow({.040f,.0195f,.0088f}),under=F.callow({.098f,.043f,.0150f});
 for(int side:{1,-1}){
  Antenna A=antenna(F,side);V sc=A.elbow-A.root;float sl=len(sc),chord=len(A.tip-A.elbow);
  if(!a.pov){Path q(A.elbow,A.bow,A.tip);A.tip=A.elbow+(A.tip-A.elbow)*(FLAG/q.L);}(void)chord;Path arc(A.elbow,A.bow,A.tip);
  V ref=norm(cross(sc,A.tip-A.elbow));if(!(dot(ref,ref)>.5f))ref={float(side),0,0};
  struct Row{V c,t;float r;int seg;};std::vector<Row> rows;
  V st=norm(sc),sn=norm(flip(seats().socketN,side));
  if(lod<=2){ // scape: radicle ball, neck, shaft swelling to the joint. The shaft leaves the socket along its normal, then straightens
   const float U[]={0,.012f,.03f,.052f,.075f,.10f,.135f,.18f,.26f,.38f,.52f,.66f,.78f,.88f,.94f,.975f,1.f},R[]={.004f,.050f,.076f,.081f,.066f,.052f,.062f,.076f,.081f,.080f,.082f,.087f,.093f,.097f,.094f,.078f,.040f};
   for(int i=0;i<17;i++){if(lod&&(i==1||i==3||i==6||i==9||i==11||i==14))continue;if(lod==2&&(i==5||i==7||i==10||i==13))continue;float u=U[i];V c=A.root+st*(sl*u)+(sn-st*dot(sn,st))*(.11f*u*(1-u)*(1-u));rows.push_back({c,st,R[i],0});}
  }else{rows.push_back({A.root,st,.06f,0});rows.push_back({A.elbow,st,.088f,0});}
  auto emit=[&](const std::vector<Row>&R,float rough0){std::vector<V> P;P.reserve(R.size()*size_t(sides));
   for(auto&r:R){V x=norm(ref-r.t*dot(ref,r.t)),y=cross(r.t,x);for(int j=0;j<sides;j++){float f=2*PI*j/sides;P.push_back(r.c+(x*std::cos(f)+y*std::sin(f))*r.r);}}
   F.grid(P,int(R.size()),sides,true,[&](int i,int j){auto&r=R[size_t(i)];if(r.seg==0)return mat(CHITIN,dark,rough0,.05f);
    V x=norm(ref-r.t*dot(ref,r.t)),y=cross(r.t,x);float f=2*PI*(j+.5f)/sides;V n=x*std::cos(f)+y*std::sin(f);float vent=smooth(-.2f,.9f,-n.y),dist=smooth(1.f,5.f,float(r.seg));
    V c=mix(mix(dark,brown,dist),under,vent*.75f*dist);bool seam=R[size_t(i)].r<.0815f&&r.seg>1;return mat(CHITIN,seam?c*.6f:c,r.seg==1?.34f:.50f,.045f,.15f*dist);});};
  emit(rows,.27f);
  // pedicel and ten flagellomeres
  std::vector<Row> fr;float s=0,scale=arc.L/FLAG;const float LEN[11]={.205f,.245f,.235f,.255f,.262f,.265f,.266f,.265f,.262f,.260f,.350f};
  if(lod<=2){float at[12]={0};for(int i=0;i<11;i++)at[i+1]=at[i]+LEN[i]*scale;
   for(int g=0;g<11;g++){float r=g==0?.074f:g==1?.079f:g==2?.088f:.0945f-.0016f*(g-3),L=LEN[g]*scale;
    auto add=[&](float u,float q){float z=arc.u(at[g]+L*u);fr.push_back({arc.at(z),arc.tan(z),r*q,g+1});};
    if(lod==2){if(g==0){add(0,.25f);add(.12f,.75f);add(.75f,1.06f);}else{add(.02f,.82f);add(.15f,1.f);if(g<10)add(.88f,1.f);else{add(.68f,.97f);add(.86f,.80f);add(.97f,.44f);add(1.f,.02f);}}continue;}
    if(g==0){add(0,.25f);add(.10f,.66f);if(!lod)add(.28f,.90f);add(.55f,1.04f);if(!lod)add(.8f,1.08f);add(.95f,.95f);}
    else{add(.012f,.80f);if(!lod)add(.045f,.93f);add(.12f,.985f);if(!lod){add(.35f,1.f);add(.62f,1.01f);}else add(.5f,1.f);
     if(g<10){add(.87f,1.f);if(!lod)add(.955f,.95f);add(.99f,.81f);}else{add(.70f,.97f);add(.84f,.84f);if(!lod)add(.92f,.66f);add(.97f,.44f);add(1.f,.02f);}}}}
  else for(int i=0;i<3;i++){float u=i/2.f;fr.push_back({arc.at(u),arc.tan(u),i==2?.045f:.10f,4});}
  emit(fr,.4f);(void)s;
  if(lod<=2){ // short outstanding setae on the scape, sensillar plush on the flagellum
   Rng g{uint32_t(a.seed*131+side*7+40)};int ns=lod==0?420:lod==1?70:18,nf=lod==0?4300:lod==1?500:150;Mat sm=mat(FUR,F.callow({.30f,.215f,.125f}),.45f,0),fm=mat(FUR,F.callow({.21f,.125f,.060f}),.5f,0);
   for(int i=0;i<ns;i++){float u=.14f+.82f*g(),f=2*PI*g();V x=norm(ref-st*dot(ref,st)),y=cross(st,x),n=x*std::cos(f)+y*std::sin(f),p=A.root+st*(sl*u)+(sn-st*dot(sn,st))*(.11f*u*(1-u)*(1-u))+n*.078f;
    F.hair(p,norm(n*.75f+st*.65f+V(g.pm(),g.pm(),g.pm())*.15f),st*.12f,.045f+.05f*g(),lod?.0034f:.0021f,.0007f,sm);}
   for(int i=0;i<nf;i++){float q=(.215f+.785f*g()*.985f)*arc.L,f=2*PI*g(),z=arc.u(q);V t=arc.tan(z),x=norm(ref-t*dot(ref,t)),y=cross(t,x),n=x*std::cos(f)+y*std::sin(f);
    float r=.0915f*(q>arc.L*.955f?.62f:1.f)*(q<arc.L*.16f?.85f:1.f);F.hair(arc.at(z)+n*r,norm(n*.8f+t*.6f+V(g.pm(),g.pm(),g.pm())*.18f),t*.1f,.018f+.016f*g(),lod?.0026f:.0013f,.0005f,fm);}
  }
 }
}

// ---------------------------------------------------------------- mouth
// SLACK: reach kept in hand while lapping. The tip dips DIP past the contact point and withdraws LIFT behind it.
struct Reach{V dir;float L,sheath,tip,contact,flare,phase,bend;};
float lapping(float sip){return smooth(.5f,.9f,sip);}
float reachLen(float sip){return mixf(REST,REACH,sat((sip-.15f)/.85f));}
float contactLen(float sip){return reachLen(sip)-SLACK*lapping(sip);}
Reach reach(const Actor&a){
 Reach r;float sip=sat(a.sip),sw=smooth(0,.45f,sip),psi=mixf(-.05f,1.9495f+.5f*smooth(.1f,.35f,a.pitch),sw);r.dir={0,-std::sin(psi),-std::cos(psi)};
 double c=double(a.t)*LAPS;r.phase=a.still?.42f:float(c-std::floor(c));float p=r.phase,q=p<.95f?p+.05f:p-.95f,ext=smooth(0,.292f,q)*(1-smooth(.669f,.980f,q)),amt=lapping(sip);  // crosses the contact point at phase .175 and .69
 r.flare=amt*smooth(.28f,.46f,p)*(1-smooth(.88f,1.f,p));r.L=reachLen(sip);r.contact=contactLen(sip);r.tip=r.contact+amt*(DIP-(DIP+LIFT)*(1-ext));r.sheath=r.L-(.03f+1.27f*smooth(.3f,.9f,sip)+.18f*amt);r.bend=mixf(.11f*smooth(.3f,1,sip),-.05f,amt);return r;
}
// centre line of the drawn tongue, head-local: a slight bow that ends at the contact point, straight beyond it.
// Drinking, it arches a little upward, clear of the florets below
V tongueFront(const Reach&r){return {0,-r.dir.z,r.dir.y};}
V tongueAt(const Reach&r,float s){return TONGUE+r.dir*s+tongueFront(r)*(r.bend*std::sin(PI*sat(s/r.contact)));}
void proboscis(Face&F){
 const Actor&a=F.a;Reach R=reach(a);if(a.pov&&a.sip<.02f)return;int lod=a.lod;if(lod==3||(lod==2&&a.sip<.02f))return;
 V d=R.dir,x{1,0,0},f=tongueFront(R); // f: front of the tongue
 auto axis=[&](float s){return tongueAt(R,s);};
 V amber=F.callow({.150f,.062f,.0185f}),dark=F.callow({.030f,.0145f,.0068f});
 int sides=lod==0?14:lod==1?8:4;
 if(lod==2){std::vector<V>P;for(int i=0;i<4;i++)for(int j=0;j<sides;j++){float u=i/3.f,w=2*PI*j/sides,r=i==3?.02f:.13f-.07f*u;P.push_back(axis(u*R.tip)+(x*std::cos(w)+f*std::sin(w))*r);}F.grid(P,4,sides,true,[&](int,int){return mat(CHITIN,amber,.4f);});return;}
 // a blade: centre offset, half widths and roll as functions of 0..1
 auto blade=[&](float s0,float s1,int n,auto&&off,auto&&wide,auto&&thick,float roll,V col,float rough){std::vector<V>P;
  for(int i=0;i<n;i++){float u=i/float(n-1),e=std::sqrt(std::max(0.f,1-std::pow(std::fabs(2*u-1),i*2<n?14.f:7.f)));V o=off(u),c=axis(mixf(s0,s1,u))+x*o.x+f*o.y;V wx=x*std::cos(roll)+f*std::sin(roll),wy=f*std::cos(roll)-x*std::sin(roll);
   for(int j=0;j<sides;j++){float w=2*PI*j/sides;P.push_back(c+wx*(std::cos(w)*wide(u)*e)+wy*(std::sin(w)*thick(u)*e));}}
  F.grid(P,n,sides,true,[&](int i,int){float u=i/float(n-1);return mat(CHITIN,mix(col,amber,.6f*smooth(.45f,1,u)),rough,.045f,.10f+.18f*u);});};
 float sh=R.sheath,pre=std::min(1.55f,sh*.52f),root=.34f*smooth(.45f,.70f,a.sip);int n=lod?8:22;   // root: fully out, the stalk runs up into the head
 blade(-.12f-root,pre,lod?6:14,[&](float){return V(0,-.075f,0);},[](float u){return .150f-.045f*u;},[](float u){return .105f-.030f*u;},0,dark,.30f);                // prementum
 for(int side:{1,-1}){float q=float(side);
  blade(.02f-root,sh,n,[&](float u){return V(q*(.112f-.062f*u),.040f-.012f*u,0);},[](float u){return .100f*(1-u)*(1-.2f*u)+.046f;},[](float u){return .036f-.017f*u;},q*-.55f,dark,.33f);  // galeae
  float pl=sh+.05f*smooth(.3f,1,a.sip);
  blade(pre*.75f,pl,n,[&](float u){float t=smooth(.86f,1,u);return V(q*(.070f-.018f*u+.075f*t),-.062f+.012f*u,0);},[&](float u){float j=std::min(std::fabs(u-.60f),std::min(std::fabs(u-.88f),std::fabs(u-.94f)));return (.044f-.024f*u)*(.72f+.28f*sat(j/.018f));},[](float u){return .024f-.010f*u;},q*.4f,amber*.8f,.36f);  // labial palps
 }
 // glossa: ringed, slides out of the sheath, hairs flare while it is wet
 float span=std::min(1.75f,R.tip*.6f),from=R.tip-span;float ring=.034f;int per=lod?2:4,cnt=std::max(6,int(span/ring)*per);if(lod)cnt=std::min(cnt,26);
 auto rad=[&](float m){return (.046f+.024f*sat(m/1.3f))*(m<.05f?std::sqrt(sat(m/.05f))*.98f+.02f:1);}; // m: distance from the tip, fixed to the tissue
 std::vector<V>P;for(int i=0;i<=cnt;i++){float m=span*(1-i/float(cnt));float r=rad(m)*(1+(lod?0:.085f)*std::cos(2*PI*m/ring));V c=axis(from+span-m);float flat=1-.45f*(1-smooth(.05f,.16f,m)),wide=1+.35f*(1-smooth(.06f,.15f,m));
  for(int j=0;j<sides;j++){float w=2*PI*j/sides;P.push_back(c+x*(std::cos(w)*r*wide)+f*(std::sin(w)*r*flat));}}
 F.grid(P,cnt+1,sides,true,[&](int i,int){return mat(CHITIN,mix(amber,amber*.55f,(i/std::max(1,per))&1?.35f:0.f),.30f,.045f,.32f);});
 if(a.sip<.05f)return;
 Rng g{uint32_t(a.seed*61+9)};int nh=lod?700:5200;Mat hm=mat(FUR,F.callow({.40f,.215f,.075f}),.36f,0);float al=mixf(.17f,.98f,R.flare),ca=std::cos(al),sa=std::sin(al);
 for(int i=0;i<nh;i++){float m=span*g(),w=2*PI*g(),j=g(),l=g();m=std::floor(m/ring)*ring+.012f+.004f*j;float s=from+span-m;if(m>span||s<sh-.04f)continue;V n=x*std::cos(w)+f*std::sin(w);
  float wob=(j-.5f)*.16f;V dd=norm(d*(ca-wob*sa)+n*(sa+wob*ca)+x*(l-.5f)*.05f);F.hair(axis(s)+n*(rad(m)*.96f),dd,(d-n*.35f)*(.16f*R.flare),(.068f+.034f*l)*(m<.1f?.62f:1),lod?.0036f:.0021f,.0007f,hm);}
 for(int side:{1,-1})for(int i=0,nn=lod?14:80;i<nn;i++){float u=.25f+.74f*g(),w=g();V n=norm(x*side+f*(-.6f+.9f*w));F.hair(axis(sh*u)+x*(side*(.10f-.035f*u))+f*(-.05f+.05f*w),norm(n+d*.7f),d*.15f,.05f+.06f*g(),.0024f,.0008f,hm);}
}
void jaws(Face&F){
 const Actor&a=F.a;int lod=a.lod;if(lod==3)return;if(a.pov&&a.work<.02f)return;
 float wk=sat(a.work),part=smooth(.02f,.15f,a.sip),bite=a.still?.35f:.5f-.5f*std::cos(2*PI*3.1f*a.t)*(1+.12f*wander(a.t*2,a.seed+70));
 V dark=F.callow({.034f,.0155f,.0070f}),red=F.callow({.090f,.032f,.0105f});int rows=lod==0?30:lod==1?12:5,cols=lod==0?26:lod==1?12:5;
 Rng g{uint32_t(a.seed*37+3)};Mat hm=mat(FUR,F.callow({.36f,.25f,.13f}),.42f,0);
 for(int side:{1,-1}){
  V H=JAW,T=JAW_TIP,ax=norm(V(0,.22f,1));T.z+=side*.045f;
  if(a.pov){float lift=mixf(-.55f,0,smooth(.02f,1,wk));H=F.local({.75f,-1.05f+lift,5.0f});T=F.local({.06f,-.34f+lift,5.5f});ax=-norm(V(0,-.55f,1));}
  float open=(side>0?.05f:.035f)+.46f*part+wk*(.06f+.34f*bite)*(1-.6f*part);
  if(!a.pov)H=H-(T-H)*.10f+V(0,.02f,-.02f);
  V l=T-H,dir=norm(l),W=norm(cross(ax,dir)),D=cross(dir,W);
  auto pose=[&](V p){return flip(H+spin(p-H,ax,a.pov?-open*-1.f:open),side);};
  std::vector<V>P;for(int i=0;i<rows;i++){float u=i/float(rows-1),cap=std::sqrt(std::max(0.f,1-std::pow(u,9.f)))*std::sqrt(sat(1.02f-std::pow(1-std::min(1.f,u/.13f),2.f)));if(i==0)cap=.02f;
   float w=(.115f*(1-smooth(0,.50f,u))+.128f+.052f*smooth(.45f,.80f,u))*cap,th=(.070f*(1-smooth(0,.5f,u))+.064f-.024f*u)*cap;V c=H+l*u+W*(.012f*std::sin(PI*u))+D*(.05f*std::sin(PI*u));
   for(int j=0;j<cols;j++){float f=2*PI*j/cols,cu=std::cos(f),su=std::sin(f);float scoop=su<0?.55f*smooth(.45f,.8f,u):0;P.push_back(pose(c+W*(cu*w)+D*(su*th*(1-scoop)+(-.030f*cu*cu*smooth(.5f,.9f,u)))));}}
  F.grid(P,rows,cols,true,[&](int i,int){float u=i/float(rows-1);V c=mix(dark,red,smooth(.35f,.85f,u)*.85f);return mat(CHITIN,mix(c,V(.012f,.006f,.004f),smooth(.90f,1,u)),mixf(.34f,.22f,u),.05f,.20f*smooth(.4f,.9f,u));});
  if(lod<=1)for(int i=0,n=lod?20:150;i<n;i++){float u=.06f+.80f*g(),f=PI*(.05f+.9f*g());float w=.115f*(1-smooth(0,.50f,u))+.128f+.052f*smooth(.45f,.80f,u),th=.070f*(1-smooth(0,.5f,u))+.064f-.024f*u;
   V c=H+l*u+W*(.012f*std::sin(PI*u)+std::cos(f)*w)+D*(.05f*std::sin(PI*u)+std::sin(f)*th),q=c+W*std::cos(f)*.4f+D*std::sin(f)*.7f+dir*.55f+V(g.pm(),g.pm(),g.pm())*.12f;V p0=pose(c),p1=pose(q);F.hair(p0,norm(p1-p0),V(0,-.12f,0),.07f+.09f*g(),lod?.0036f:.0025f,.0008f,hm);}
 }
 if(a.pov)return;
 // labrum: a hinged flap with a bristled lip, raised when she feeds or chews
 int lr=lod==0?18:lod==1?8:3,lc=lod==0?36:lod==1?18:6;float lift=.05f+.22f*part+.10f*wk*bite;V hinge{0,-1.125f,seats().lipZ-.045f};float bow=seats().lipBow;std::vector<V>P;
 auto lip=[&](float cu,float su,float v){float e=std::sqrt(std::max(0.f,1-std::pow(v,3.6f))),rx=.455f*(1-.08f*v)*(.12f+.88f*e)*(v>=1?0.f:1.f),X=rx*(cu<0?-1:1)*std::pow(std::fabs(cu),.8f);V p{X,-.41f*v,su*(.034f*e+.002f)+.050f*std::sin(PI*v*.8f)-.05f*v-bow*X*X};return hinge+spin(p,{1,0,0},-lift);};
 for(int i=0;i<lr;i++)for(int j=0;j<lc;j++){float f=2*PI*j/lc;P.push_back(lip(std::cos(f),std::sin(f),i/float(lr-1)));}
 F.grid(P,lr,lc,true,[&](int i,int){float v=i/float(lr-1);return mat(CHITIN,mix(dark*.8f,red,.45f*smooth(.45f,1,v)),.36f,.045f,.14f*v);});
 if(lod<=1)for(int i=0,n=lod?24:170;i<n;i++){float v=.35f+.6f*std::sqrt(g()),f=PI*g();V p=lip(std::cos(f),.75f,v);F.hair(p,norm(V(.25f*std::cos(f)+.1f*g.pm(),-.85f,.50f+.2f*g.pm())),V(0,-.05f,-.16f),.05f+.075f*g(),lod?.0034f:.0021f,.0008f,hm);}
}
Tongue placed(const Actor&a){
 Reach r=reach(a);Basis h=head(a);auto P=[&](float s){return h.p+h.vec(tongueAt(r,s))*a.scale;};
 return {P(0),h.vec(r.dir),P(r.tip),P(r.contact),.046f*a.scale,r.flare,r.phase};
}
} // namespace

Tongue tongue(const Actor&a){return placed(a);}
V tongueTip(const Actor&a){return placed(a).tip;}
V tongueContact(const Actor&a){return placed(a).contact;}
V mouthPoint(const Actor&a){Basis h=head(a);return h.p+h.vec(MOUTH)*a.scale;}
float sipFor(const Actor&a,V world){Basis h=head(a);float d=len(world-(h.p+h.vec(TONGUE)*a.scale))/a.scale,lo=.15f,hi=1;for(int i=0;i<24;i++){float m=.5f*(lo+hi);(contactLen(m)<d?lo:hi)=m;}return .5f*(lo+hi);}

float aimTongue(Actor&a,V goal,float w){
 Actor q=a;q.sip=std::max(.5f,sipFor(a,goal));auto lim=[](float v,float m){return std::max(-m,std::min(m,v));};float miss=len(goal-tongueContact(q)),best=miss;Actor top=q;
 for(int it=0;it<16&&best>2e-4f*a.scale;it++){
  const float h=.004f;V c=tongueContact(q),e=goal-c;auto slope=[&](float Actor::*m,float d){Actor u=q;u.*m+=d;return (tongueContact(u)-c)/d;};
  V x=slope(&Actor::pitch,h),y=slope(&Actor::yaw,h),z=slope(&Actor::sip,q.sip>.99f?-h:h);float D=dot(x,cross(y,z));if(std::fabs(D)<1e-6f)break;
  q.pitch+=lim(dot(e,cross(y,z))/D,.12f);q.yaw+=lim(dot(x,cross(e,z))/D,.12f);q.sip=std::max(.15f,std::min(1.f,q.sip+lim(dot(x,cross(y,e))/D,.08f)));
  miss=len(goal-tongueContact(q));if(miss<best){best=miss;top=q;}
 }
 float turn=smooth(0,.50f,w),lin=sat((w-.12f)/.88f),out=mixf(lin,smooth(0,1,lin),.5f);   // she lines her head up first, then unfolds down that line: the tongue never sweeps through the florets
 a.pitch+=(top.pitch-a.pitch)*turn;a.yaw+=(top.yaw-a.yaw)*turn;a.sip=w>0?top.sip*out:a.sip;return best;
}

void optics(Scene&s,const Actor&a){
 Face F(s,a);
 if(!a.pov){eyes(F);ocelli(F);}
 antennae(F);jaws(F);proboscis(F);
}
}
