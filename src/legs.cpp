// Six articulated worker legs: coxa, trochanter, femur, tibia, five tarsomeres, claws, arolium, groom, baskets and pollen.
// Everything is posed and built for a LEFT leg in Actor-local mm; Pen mirrors x for the right side and applies Actor::pt/vec once.
// Hind leg dimensions in mm: femur 2.4-2.6, tibia 2.9-3.2, basitarsus 1.8-2.1 x 1.0-1.2.
// Hairs are branched on the coxa, trochanter and femur only.
#include "legs.hpp"
#include "shell.hpp"
namespace bee {
namespace {
constexpr float PI=3.14159265f,GROUND=-3.15f,STRIDE=4.8f,DUTY=.56f,TOE=.075f;
float sat(float v){return std::min(1.f,std::max(0.f,v));}
float smooth(float a,float b,float v){v=sat((v-a)/(b-a));return v*v*(3-2*v);}
float lerp(float a,float b,float f){return a+(b-a)*f;}
float fract(double v){return float(v-std::floor(v));}
V had(V a,V b){return {a.x*b.x,a.y*b.y,a.z*b.z};}
V aim(V a,V b,float f){return norm(mix(a,b,f));}
V slerp(V a,V b,float f){float c=std::min(1.f,std::max(-1.f,dot(a,b)));if(c>.9995f)return norm(mix(a,b,f));V o=b-a*c;float l=len(o);if(l<1e-3f){o=cross(a,std::fabs(a.y)<.8f?V{0,1,0}:V{1,0,0});l=len(o);}float w=std::acos(c)*f;return norm(a*std::cos(w)+o*(std::sin(w)/l));}
V flat(V v,V n){return v-n*dot(v,n);}
uint32_t mixbits(uint32_t x){x^=x>>16;x*=0x7feb352dU;x^=x>>15;x*=0x846ca68bU;return x^(x>>16);}
struct Rng{uint32_t s;explicit Rng(uint32_t a):s(mixbits(a+0x9e3779b9U)){} float operator()(){s=s*1664525U+1013904223U;return (mixbits(s)>>8)*(1.f/16777216);} float pm(){return (*this)()*2-1;}};
float cell(int x,int y,int z,uint32_t s){return (mixbits(uint32_t(x)*73856093U^uint32_t(y)*19349663U^uint32_t(z)*83492791U^s)>>8)*(2.f/16777216)-1;}
float noise(V p,uint32_t s){
 float fx=std::floor(p.x),fy=std::floor(p.y),fz=std::floor(p.z);int x=int(fx),y=int(fy),z=int(fz);
 float u=p.x-fx,v=p.y-fy,w=p.z-fz;u=u*u*(3-2*u);v=v*v*(3-2*v);w=w*w*(3-2*w);
 auto e=[&](int j,int k){return lerp(cell(x,y+j,z+k,s),cell(x+1,y+j,z+k,s),u);};
 return lerp(lerp(e(0,0),e(1,0),v),lerp(e(0,1),e(1,1),v),w);
}
V bez(V a,V b,V c,V d,float t){float s=1-t;return a*(s*s*s)+b*(3*s*s*t)+c*(3*s*t*t)+d*(t*t*t);}
V bezd(V a,V b,V c,V d,float t){float s=1-t;return (b-a)*(3*s*s)+(c-b)*(6*s*t)+(d-c)*(3*t*t);}

// ---------------------------------------------------------------- pose
struct Dim{float cox,tro,fem,tib,bas,tar,dis;};
constexpr Dim D[3]={{.60f,.34f,2.15f,1.70f,1.05f,.19f,.46f},{.58f,.36f,2.35f,2.05f,1.20f,.21f,.50f},{.72f,.42f,2.55f,3.16f,2.05f,.25f,.56f}};
constexpr V AXIS[3]={{.25f,-.93f,.27f},{.42f,-.90f,.05f},{.45f,-.86f,-.25f}};   // coxa directions agreed with the shell
constexpr V FOOT[3]={{3.35f,GROUND,4.25f},{4.95f,GROUND,.40f},{3.80f,GROUND,-7.15f}}; // mid-stance contacts
struct Raw{V cox,tro,fem,tib,tar[5],n,up{0,1,0};float grip=1,phase=0,contact=0;bool planted=true;}; // up: ground normal; contact 1 = the toe is held
float tarsal(const Dim&d,int i){return i==0?d.bas:i==4?d.dis:d.tar;}
V hipEnd(int k,const Raw&r){return form::coxa[k].p+r.cox*D[k].cox+r.tro*D[k].tro;}
void reach(int k,Raw&r,V ankle,V pole){ // two-bone solve; the knee rises toward `pole`
 V T=hipEnd(k,r),along=ankle-T;float F=D[k].fem,B=D[k].tib,d=len(along);along=along/std::max(d,1e-5f);
 d=std::min(F+B-.02f,std::max(std::fabs(F-B)+.05f,d));
 float x=(F*F-B*B+d*d)/(2*d),h=std::sqrt(std::max(0.f,F*F-x*x));V up=norm(flat(pole,along)),knee=T+along*x+up*h;
 r.fem=norm(knee-T);r.tib=norm(T+along*d-knee);r.n=norm(cross(along,up));
}
V tarsusVec(int k,const Raw&r){V s{};for(int i=0;i<5;i++)s+=r.tar[i]*tarsal(D[k],i);return s;}
// How far a planted foot can be moved from its usual spot and still be reached through a whole step without folding the leg or
// crowding the next foot, by direction: every 45 degrees from forward, turning outwards.
float legShift(int k,float x,float z){static const float R[3][8]={{1.1f,1.0f,1.2f,.9f,.25f,.35f,.6f,1.0f},{.25f,.8f,1.2f,1.2f,.7f,.6f,.5f,.25f},{.15f,.6f,1.2f,1.2f,1.2f,1.2f,.4f,.15f}};float a=std::atan2(x,z)*(4/PI);a=a<0?a+8:a;int i=int(a)&7;return lerp(R[k][i],R[k][(i+1)&7],a-std::floor(a));}
Raw stand(const Actor&A,int k,int side,const LegGround*G){
 static const float beat[3][2]={{.27f,.77f},{.75f,.25f},{.23f,.73f}};/* whole and half values of gait give a settled stance */ const float sx=side?-1.f:1.f,amp=.5f*STRIDE*DUTY;
 Raw r;float ph=fract(double(A.gait)+beat[k][side]),late=0,air=0,lift=0;V P=FOOT[k];Rng rg(uint32_t(A.seed)*977u+k*31u+side*7u);P.x+=.10f*rg.pm();P.z+=.10f*rg.pm();r.phase=ph;const V home=P;
 if(ph<DUTY){late=ph/DUTY;P.z+=amp-STRIDE*ph;late=late*late*late;}
 else{ // the body-frame speed matches the ground at lift-off and touch-down
  float u=(ph-DUTY)/(1-DUTY),m=-STRIDE*(1-DUTY),u2=u*u,u3=u2*u;
  P.z+=-amp*(2*u3-3*u2+1)+m*(u3-2*u2+u)+amp*(-2*u3+3*u2)+m*(u3-u2);
  float up=16*u2*(1-u)*(1-u)*smooth(0,.25f,A.walk);air=up;lift=up*(k==0?.50f:k==1?.42f:.40f);P.x+=(k==1?.14f:k==0?.06f:-.04f)*up;late=(1-u)*(1-u)*(1-u);
 }
 V nrm{0,1,0};if(G&&G->foot){
  auto ask=[&](V p,V&off,V&up){V q,n;off={};up={0,1,0};if(G->foot({p.x*sx,p.y,p.z},q,n)){off=V{q.x*sx,q.y,q.z}-p;up=norm(V{n.x*sx,n.y,n.z});}};
  V off,up;if(!G->stepped)ask(P,off,up);
  else{ // the surface is only asked where this foot stood last and where it lands next; the swing crosses from one to the other
   auto held=[&](V p,V&o,V&u){ask(p,o,u);float l=std::sqrt(o.x*o.x+o.z*o.z),m=l>1e-5f?legShift(k,o.x,o.z):1;if(l>m){o.x*=m/l;o.z*=m/l;V o2;ask(p+V{o.x,0,o.z},o2,u);o.y=std::sqrt(o2.x*o2.x+o2.z*o2.z)<.3f?o2.y:o.y;}o.y=std::min(.60f,std::max(-.35f,o.y));};
   if(ph<DUTY)held(P,off,up);
   else{V a=home,b=home,ob,ub;a.z+=-amp-STRIDE*(ph-DUTY);b.z+=amp+STRIDE*(1-ph);held(a,off,up);held(b,ob,ub);float f=smooth(.08f,.92f,(ph-DUTY)/(1-DUTY));off=mix(off,ob,f);up=norm(mix(up,ub,f));}
  }
  P+=off;nrm=up;}
 if(G&&G->lift[k*2+side]>0){float e=G->lift[k*2+side];lift+=e;air=1-(1-air)*(1-smooth(0,.8f,e));}
 r.planted=lift<.004f;r.grip=1-.85f*smooth(0,.5f,air);r.up=nrm;r.contact=1-smooth(0,.5f,air);P+=nrm*(TOE+lift);
 V S=form::coxa[k].p,ax=norm(AXIS[k]),h=norm(flat(P-S,nrm));r.cox=norm(ax+h*.20f);r.tro=k?norm(r.cox*.25f+h*.9f+V{0,k==2?.16f:.10f,0}):norm(r.cox*.55f+h*.75f+V{0,-.12f,0});
 V T=hipEnd(k,r),out=flat(P-T,nrm);float dh=len(out);out=out/std::max(dh,1e-4f);
 const float e0=k==0?1.16f:k==1?.76f:.54f,e1=k==0?.76f:k==1?.66f:.38f,d0=k==0?2.4f:k==1?3.0f:4.3f,d1=k==0?4.3f:k==1?4.0f:7.0f;
 float e=lerp(e0,e1,sat((dh-d0)/(d1-d0)))+(k==2?.10f:.20f)*late-(k==2?.10f:.16f)*air;static const float fall[5]={1,.66f,.46f,.30f,.13f};
 for(int i=0;i<5;i++){float a=e*fall[i]+air*.05f*i;r.tar[i]=norm(out*std::cos(a)-nrm*std::sin(a));}
 V pole=norm(V{0,1,0}+V{k==0?1.45f:k==1?.55f:.66f,0,k==0?-.30f:0});if(!A.still)pole=norm(pole+V{.018f*std::sin(A.t*1.7f+k*2.1f+side+A.seed),0,.014f*std::sin(A.t*1.13f+k+side*3.f)});
 reach(k,r,P-tarsusVec(k,r),pole);return r;
}
Raw posed(int k,V fem,V tib,V tar,V n,float curl){
 Raw r;V ax=norm(AXIS[k]);r.fem=norm(fem);r.tib=norm(tib);r.cox=norm(ax+flat(r.fem,ax)*.30f);r.tro=aim(r.cox,r.fem,.5f);r.n=len(n)>0?norm(n):norm(cross(r.tib,r.fem));
 V t=norm(tar),in=norm(flat(V{-.55f,-.5f,0},t));for(int i=0;i<5;i++)r.tar[i]=norm(t+in*(curl*i*.25f));r.grip=.35f;r.planted=false;return r;
}
Raw dangle(int k,bool pov){ // reaching for a landing
 if(k==0)return pov?posed(0,{.62f,.16f,.90f},{.10f,.10f,1.f},{-.02f,-.30f,1.f},{},.25f):posed(0,{.48f,.12f,.86f},{.18f,-.72f,.68f},{.08f,-.78f,.62f},{},.10f);
 if(k==1)return posed(1,{.86f,.26f,.06f},{.36f,-.93f,.02f},{.18f,-.97f,.12f},{},.10f);
 return posed(2,{.62f,.20f,-.70f},{.08f,-.94f,.02f},{.00f,-.62f,-.76f},{1,.05f,-.1f},.26f);
}
Raw tuck(int k){
 if(k==0)return posed(0,{.44f,.10f,.80f},{-.22f,-.52f,-.80f},{-.20f,-.10f,-.97f},{},.30f);
 if(k==1)return posed(1,{.82f,.16f,-.18f},{-.46f,-.66f,-.60f},{-.24f,-.34f,-.90f},{},.30f);
 return posed(2,{.50f,-.24f,-.84f},{.02f,-.56f,-.83f},{-.05f,-.64f,-.77f},{1,.08f,-.05f},.22f);
}
Raw compact(int k){ // folded flat along the underside, to fit a brood cell
 if(k==0)return posed(0,{.16f,.02f,.95f},{-.16f,-.10f,-.97f},{-.16f,.02f,-.97f},{-.3f,-1,0},0);
 if(k==1)return posed(1,{.20f,.06f,.96f},{-.10f,-.12f,-.97f},{-.22f,.0f,-.97f},{.9f,-.4f,0},0);
 return posed(2,{.14f,.05f,-.97f},{-.04f,-.12f,.98f},{-.20f,-.04f,-.97f},{.35f,-1,0},0);
}
Raw blend(const Raw&a,const Raw&b,float f){
 if(f<=0)return a;if(f>=1){Raw r=b;r.phase=a.phase;r.up=a.up;return r;}
 Raw r=a;r.cox=slerp(a.cox,b.cox,f);r.tro=slerp(a.tro,b.tro,f);r.fem=slerp(a.fem,b.fem,f);r.tib=slerp(a.tib,b.tib,f);for(int i=0;i<5;i++)r.tar[i]=slerp(a.tar[i],b.tar[i],f);
 r.n=slerp(a.n,b.n,f);r.grip=lerp(a.grip,b.grip,f);r.contact=lerp(a.contact,b.contact,f);r.planted=a.planted&&f<.002f;return r;
}
Raw airborne(int k,V toe,V dir,V curl,V pole,V hint){ // free foot: `dir` runs from ankle to toe
 Raw r;V ax=norm(AXIS[k]);r.cox=norm(ax+hint*.28f);r.tro=norm(r.cox*.6f+hint*.7f);for(int i=0;i<5;i++)r.tar[i]=norm(dir+curl*(.25f*(i-1)));
 r.grip=.5f;r.planted=false;reach(k,r,toe-tarsusVec(k,r),norm(pole));return r;
}
Raw groom(const Actor&A,int k,int side,float u){ // u runs 0..1 through this pair's active beat
 float two=fract(u*2),down=smooth(0,.55f,two)*(1-smooth(.60f,1,two));if(k==0){ // two strokes, crown to mouth
  auto f=form::face(lerp(1.02f,.36f,down),lerp(.72f,-1.12f,down));V p=f.ok?f.p:V{.6f,0,1.f},n=f.ok?f.n:V{0,0,1};
  V dir=norm(mix(V{-.22f,1,-.12f},V{-.90f,.30f,.16f},down)+n*.10f);
  Actor o=A;o.b=Basis{};o.scale=1;const Basis h=head(o);const float m=side?-1.f:1.f; // follow the nodding, turning head; m mirrors the right leg
  auto turn=[&](V v){v.x*=m;v=h.vec(v);v.x*=m;return v;};V c=h.p;c.x*=m;
  return airborne(0,c+turn(p+n*lerp(.17f,.27f,down)),turn(dir),turn(n*-.04f),{1.f,.55f,.30f},{.55f,-.1f,.8f});
 }
 if(k==1){down=smooth(.04f,.96f,u);V toe=mix(V{1.15f,-2.35f,2.35f},V{1.25f,-2.72f,-1.75f},down);toe.y-=.10f*std::sin(PI*down);return airborne(1,toe,norm(V{-.60f,-.34f,lerp(.62f,-.62f,down)}),{0,.05f,0},{1,.75f,0},{.9f,.1f,.1f});}
 float rub=std::sin(2*PI*(3*u+.5f*side));return airborne(2,{.24f,-2.74f+.13f*rub,-6.05f+.34f*rub},{-.12f,-.05f,-1},{0,.03f,0},{1,.42f,0},{.7f,.1f,-.6f});
}
Raw knead(int side,float t){float a=2*PI*2.6f*t+side*PI;return airborne(0,{.40f+.10f*std::sin(a),-1.86f+.15f*std::sin(a+.7f),4.02f+.14f*std::cos(a)},{-.72f,.30f,.52f},{0,.05f,-.08f},{1,.30f,.25f},{.6f,-.1f,.7f});}
Raw pose(const Actor&A,int k,int side,const LegGround*G){
 Raw r=stand(A,k,side,G);float f=sat(A.flight);
 if(f>0){
  r=blend(r,dangle(k,A.pov),smooth(0,.38f,f));Raw t=blend(compact(k),tuck(k),smooth(0,.8f,A.deploy));
  float sx=side?-1.f:1.f;V g{-A.b.x.y*sx,1-A.b.y.y,-A.b.z.y};float m=len(g);if(m>.7f)g=g*(.7f/m); // apparent pull away from the body's own down
  static const float give[3]={.10f,.20f,.46f};float s=give[k]*f*smooth(0,.8f,A.deploy),roll=std::min(1.f,std::fabs(A.b.x.y));
  r=blend(r,t,smooth(.42f,1,f));
  if(!A.still){float w=A.t*2.3f+A.seed*1.7f+k*2.f+side*1.3f;g+=V{.10f*std::sin(w),.06f*std::sin(w*1.7f),.09f*std::sin(w*.77f+1)};}
  if(k==2)g+=V{.10f*roll,-.55f*roll-.22f*sat(A.load),.10f*roll}; // hind legs drop and spread to steady a roll; a load hangs lower
  if(G&&G->clock>=0&&!A.still){ // film-time sway for slow motion: each leg on its own rhythm, the feet trailing the thighs; gone by the time she stands
   const float c=G->clock,own=k*2.1f+side*2.6f+A.seed*.7f,on=smooth(0,.34f,f)*(1-.9f*smooth(.5f,.95f,f))*(k==2?1.f:.75f);auto wave=[&](float late){return V{std::sin(c*(1.55f+.17f*k+.11f*side)+own-late),.6f*std::sin(c*(1.13f+.13f*side)+own*1.7f-late),.9f*std::sin(c*(1.31f+.09f*k)+own*.6f-late)};};
   r.fem=norm(r.fem+wave(0)*(.045f*on));r.tib=norm(r.tib+wave(.5f)*(.085f*on));for(int i=0;i<5;i++)r.tar[i]=norm(r.tar[i]+wave(.9f+.12f*i)*((.10f+.012f*i)*on));}
  r.fem=norm(r.fem+g*(s*.30f));r.tib=norm(r.tib+g*(s*.80f));for(int i=0;i<5;i++)r.tar[i]=norm(r.tar[i]+g*(s*(1+.10f*i)));
 }
 float w=sat(A.work);if(w>0){
  float pack=smooth(.0005f,.004f,A.load);float c=fract(double(A.t)/1.5)*3-k; // each pair owns half a second
  if(c>0&&c<1&&pack>0){float in=smooth(0,.27f,c)*(1-smooth(.73f,1,c));r=blend(r,groom(A,k,side,sat((c-.13f)/.74f)),in*w*pack);}
  if(k==0&&pack<1)r=blend(r,knead(side,A.t),w*(1-pack));
 }
 return r;
}
LegPose joints(int k,const Raw&r){
 LegPose p;const Dim&d=D[k];p.socket=form::coxa[k].p;p.coxa=p.socket+r.cox*d.cox;p.trochanter=p.coxa+r.tro*d.tro;p.knee=p.trochanter+r.fem*d.fem;p.ankle=p.knee+r.tib*d.tib;
 V q=p.ankle;for(int i=0;i<5;i++){q+=r.tar[i]*tarsal(d,i);p.tarsus[i]=q;}p.toe=q;p.outer=norm(flat(r.n,r.tib));p.phase=r.phase;p.grip=r.grip;p.planted=r.planted;return p;
}

// ---------------------------------------------------------------- output
struct Pen{
 Scene&S;const Actor&A;float sx;const LegSolid*solid=nullptr;
 V yield(V v)const{V n;float d=(*solid)({v.x*sx,v.y,v.z},n);n.x*=sx;return d<.006f&&d>-.6f?v+n*(.006f-d):v;}
 V P(V v)const{v.x*=sx;return A.pt(v);} V N(V v)const{v.x*=sx;return A.vec(v);}
 bool lens(V v)const{if(!A.pov)return false;V q=v-V{0,.54f,4.f};float d=len(q);return d<.45f||(q.z>0&&q.z>d*.8988f);} // nothing within 26 degrees of the lens axis
 void tri(V a,V b,V c,V na,V nb,V nc,const Mat&m){
  if(lens(a)||lens(b)||lens(c))return;if(sx<0){std::swap(b,c);std::swap(nb,nc);}S.tris.push_back({P(a),P(b),P(c),N(na),N(nb),N(nc),m});}
 void hair(V a,V b,V c,V d,float r0,float r1,const Mat&m){if(lens(a)||lens(b)||lens(c)||lens(d))return;if(solid){b=yield(b);c=yield(c);d=yield(d);}S.strands.push_back({P(a),P(b),P(c),P(d),r0*A.scale,r1*A.scale,m});}
 void grain(V p,float r,const Mat&m){if(!lens(p))S.balls.push_back({P(p),r*A.scale,m});}
};
struct Quality{float grid;float hair;float thick;bool detail;float barb;};
Mat chitin(V c,float rough,float glow=.12f){return {c,rough,CHITIN,.045f,glow};}
Mat setaMat(V c,float rough=.30f){return {c,rough,FUR,0,0};}
struct Tone{V femur,tibia,basket,tarsus,toes,claw,soft,down,seta,comb,spine;};
Tone tone(const Actor&A){
 Tone t{{.0190f,.0092f,.0050f},{.0270f,.0122f,.0058f},{.0200f,.0095f,.0050f},{.058f,.0245f,.0092f},{.110f,.046f,.0155f},{.045f,.017f,.0068f},{.105f,.055f,.026f},{.66f,.47f,.245f},{.36f,.195f,.070f},{.50f,.245f,.066f},{.13f,.054f,.019f}};
 float young=1-smooth(0,.28f,A.age),worn=smooth(.6f,1,A.age);if(young>0)for(V*c:{&t.femur,&t.tibia,&t.basket,&t.tarsus,&t.toes})*c=mix(*c,*c*2.1f+V{.05f,.034f,.018f},young*.8f);
 t.down=mix(mix(t.down,{.80f,.68f,.46f},young),{.52f,.34f,.16f},worn*.6f);return t;
}

// ---------------------------------------------------------------- segments
enum Part{COXA,TROCH,FEMUR,TIBIA,BASI,TARS,DISTI};
struct Seg{
 V o,d,w,s;float L;Part part;int k;uint32_t seed;float rough0=0; // d proximal to distal, w extensor edge, s outer (basket) face
 Seg(V from,V to,V n,Part p,int leg,uint32_t sd,float back=0):part(p),k(leg),seed(sd){d=norm(to-from);o=from-d*back;L=len(to-from)+back;s=norm(flat(n,d));w=cross(s,d);}
 static float cap(float t,float a,float b){float f=1;if(t<a){float x=1-t/a;f*=std::sqrt(std::max(.0016f,1-x*x));}if(t>1-b){float x=1-(1-t)/b;f*=std::sqrt(std::max(.0016f,1-x*x));}return f;}
 float capA()const{switch(part){case COXA:return .05f;case TROCH:return .18f;case FEMUR:return .045f;case TIBIA:return k==2?.045f:.05f;case BASI:return k==2?.09f:.06f;case TARS:return .16f;default:return .09f;}}
 float capB()const{switch(part){case COXA:return .20f;case TROCH:return .20f;case FEMUR:return .055f;case TIBIA:return k==2?.075f:.05f;case BASI:return k==2?.15f:.09f;case TARS:return .18f;default:return .14f;}}
 float half(float t)const{ // half-width in w
  switch(part){
   case COXA:return lerp(form::coxa[k].r-.02f,k==2?.235f:.20f,smooth(0,.95f,t))*(1+.07f*std::sin(PI*t))*cap(t,.05f,.20f);
   case TROCH:return (k==2?.185f:.155f)*(1+.16f*std::sin(PI*std::pow(t,1.4f)))*cap(t,.18f,.20f);
   case FEMUR:{float m=k==2?.335f:k==1?.245f:.255f,e0=k==2?.165f:.135f,e1=k==2?.215f:.165f;float b=std::sin(PI*std::pow(t,k==2?1.02f:.80f));return (lerp(e0,e1,t)+(m-lerp(e0,e1,.5f))*std::pow(std::max(0.f,b),1.25f)+.018f*std::exp(-sq((t-.955f)/.03f)))*cap(t,.045f,.055f);}
   case TIBIA:if(k==2)return lerp(.145f,.555f,std::pow(t,.90f))*(1+.035f*std::sin(PI*t)-.10f*smooth(.84f,1,t))*cap(t,.045f,.075f);
    return (lerp(.112f,k==1?.215f:.178f,smooth(.02f,.95f,t))+.014f*std::sin(PI*t)+.014f*std::exp(-sq((t-.03f)/.03f)))*cap(t,.05f,.05f);
   case BASI:if(k==2)return .535f*lerp(.60f,1.f,std::sin(.5f*PI*sat(t/.42f)))*(1-.40f*sq(sat((t-.40f)/.60f)))*cap(t,.09f,.15f);
    return (k==1?lerp(.135f,.165f,std::sin(PI*std::pow(t,.8f))):lerp(.118f,.108f,t)+.02f*std::sin(PI*t))*cap(t,.06f,.09f);
   case TARS:return lerp(k==2?.092f:.070f,k==2?.146f:.110f,smooth(.05f,.80f,t))*cap(t,.16f,.18f);
   default:return lerp(k==2?.066f:.056f,k==2?.100f:.086f,smooth(.05f,.75f,t))*cap(t,.09f,.14f);
  }}
 static float sq(float v){return v*v;}
 float thick(float t)const{
  switch(part){
   case COXA:return .92f;case TROCH:return .94f;case FEMUR:return k==2?.74f:.82f;
   case TIBIA:return k==2?(.150f+.050f*std::sin(PI*std::pow(t,.8f)))/lerp(.150f,.555f,std::pow(t,.90f)):.84f;
   case BASI:return k==2?.38f:k==1?.68f:.82f;case TARS:return .72f;default:return .80f;}}
 V loc(float t,float th)const{
  float c=std::cos(th),q=std::sin(th),a=half(t),b=a*thick(t),x=c,y=q;
  if(k==2&&(part==TIBIA||part==BASI)){float ex=part==TIBIA?.84f:.93f,ey=part==TIBIA?.70f:.88f;x=std::copysign(std::pow(std::fabs(c),ex),c);y=std::copysign(std::pow(std::fabs(q),ey),q);
   if(part==TIBIA)y*=y>0?1-.50f*smooth(.12f,.34f,t)*(1-x*x):1+.16f*(1-x*x); // corbicula: a shallow dish between raised edges, over a rounded inner face
   if(part==BASI){y*=(1+.14f*x)*(1-(y>0?.17f:.05f)*std::exp(-sq((x-.22f+.25f*t)/.20f)));x*=x>0?1.05f+.08f*std::sin(PI*t):.95f-.05f*std::sin(PI*t*1.6f);}} // fuller hind margin, a soft furrow
  if(part==FEMUR&&c<0)x*=1-.10f*std::sin(PI*t);                          // flatter flexor side
  V p{a*x,b*y,L*t};
  if(part==TIBIA&&k==2)p.z+=.10f*x*smooth(.75f,1,t);                     // oblique distal margin
  if(part==FEMUR)p.x+=(k==2?.05f:.035f)*std::sin(PI*t);if(part==TIBIA&&k<2)p.x-=.03f*std::sin(PI*t);if(part==COXA)p.x+=.03f*std::sin(PI*t);
  if(part==BASI&&k==0){float u=(t-.20f)/.115f;if(std::fabs(u)<1)p.x+=.118f*std::sqrt(1-u*u)*sat(-c*1.5f);} // antenna-cleaning notch
  if(part==BASI&&k==2){p.z+=.085f*x*smooth(.55f,1,t)-.05f*x*(1-smooth(0,.3f,t));p.x+=.055f*std::sin(PI*t);float r=.22f*(t-.45f),u=p.x*std::cos(r)-p.y*std::sin(r);p.y=p.x*std::sin(r)+p.y*std::cos(r);p.x=u;} // slight bow and twist
  return p;}
 V at(float t,float th)const{V q=loc(t,th);return o+w*q.x+s*q.y+d*q.z;}
 V skin(float t,float th,float bump)const{ // with fine relief
  V q=loc(t,th);float a=half(t);if(bump>0){V r=q+V{seed%97*.31f,seed%89*.27f,0};float g=bump*(.0065f*noise(r*5.5f,seed+2)+.0034f*noise(r*17,seed)+.0015f*noise(r*41,seed+5))*sat(a*12);
   if(part==TIBIA&&k==2&&std::sin(th)>0)g*=.18f;q.x+=g*std::cos(th);q.y+=g*std::sin(th);}
  return o+w*q.x+s*q.y+d*q.z;}
 V nor(float t,float th)const{float e=.012f,t0=std::max(.002f,t-e),t1=std::min(.998f,t+e);V n=cross(at(t,th+.03f)-at(t,th-.03f),at(t1,th)-at(t0,th));return norm(n);}
};
template<class M> void draw(Pen&P,const Seg&g,int nu,int nv,float bump,M mat){
 std::vector<V> p((nu+1)*nv),n(p.size());std::vector<float> ts(nu+1);
 if(nu>24)for(int i=0;i<=nu;i++){float x=float(i)/nu;ts[i]=lerp(x,.5f-.5f*std::cos(PI*x),.72f);}
 else{ // few rings: spend them on the round ends first, so a limb never shrinks to a point
  float a=g.capA(),b=g.capB();const float e[3]={0,.10f,.42f};int m=nu>=9?3:2;for(int i=0;i<m;i++){float q=m==3?e[i]:i*.22f;ts[i]=a*q;ts[nu-i]=1-b*q;}
  for(int i=m;i<=nu-m;i++)ts[i]=lerp(a,1-b,float(i-m)/std::max(1,nu-2*m));}
 for(int i=0;i<=nu;i++)for(int j=0;j<nv;j++)p[i*nv+j]=g.skin(ts[i],2*PI*j/nv,bump);
 for(int i=0;i<=nu;i++)for(int j=0;j<nv;j++){V dt=p[std::min(nu,i+1)*nv+j]-p[std::max(0,i-1)*nv+j],da=p[i*nv+(j+1)%nv]-p[i*nv+(j+nv-1)%nv],m=cross(da,dt);float l=len(m);
  m=l>1e-12f?m/l:g.w*std::cos(2*PI*j/nv)+g.s*std::sin(2*PI*j/nv);if(i==0)m=norm(m-g.d*1.5f);if(i==nu)m=norm(m+g.d*1.5f);n[i*nv+j]=m;}
 for(int i=0;i<nu;i++)for(int j=0;j<nv;j++){int k=(j+1)%nv,a=i*nv+j,b=i*nv+k,c=a+nv,e=b+nv;Mat m=mat(.5f*(ts[i]+ts[i+1]),2*PI*(j+.5f)/nv);if(bump>0){V q=g.loc(ts[i],2*PI*(j+.5f)/nv)*6+V{g.seed%61*.4f,0,0};float v=noise(q,g.seed+11),u=noise(q*3.3f,g.seed+12);m.color=m.color*(1+.24f*v+.13f*u);m.rough=std::min(.6f,std::max(.25f,m.rough+.055f*u-.03f*v));}P.tri(p[a],p[b],p[e],n[a],n[b],n[e],m);P.tri(p[a],p[e],p[c],n[a],n[e],n[c],m);}
 V a=g.o+g.d*g.loc(0,0).z,b=g.o+g.d*g.L;Mat m0=mat(0,0),m1=mat(1,0);
 for(int j=0;j<nv;j++){int k=(j+1)%nv;P.tri(a,p[k],p[j],-g.d,-g.d,-g.d,m0);P.tri(b,p[nu*nv+j],p[nu*nv+k],g.d,g.d,g.d,m1);}
}
void tube(Pen&P,V a,V b,V c,V d,float r0,float r1,float squash,V side,int nu,int nv,const Mat&m){ // tapered horn on a curve
 std::vector<V> p((nu+1)*nv),n(p.size());for(int i=0;i<=nu;i++){float t=float(i)/nu;V q=bez(a,b,c,d,t),z=norm(bezd(a,b,c,d,std::min(.995f,std::max(.005f,t)))),x=norm(flat(side,z)),y=cross(z,x);float r=lerp(r0,r1,std::pow(t,1.3f));
  for(int j=0;j<nv;j++){float f=2*PI*j/nv,e=std::cos(f),h=std::sin(f);p[i*nv+j]=q+x*(e*r)+y*(h*r*squash);n[i*nv+j]=norm(x*(e*squash)+y*h);}}
 for(int i=0;i<nu;i++)for(int j=0;j<nv;j++){int k=(j+1)%nv,A=i*nv+j,B=i*nv+k,C=A+nv,E=B+nv;P.tri(p[A],p[B],p[E],n[A],n[B],n[E],m);P.tri(p[A],p[E],p[C],n[A],n[E],n[C],m);}
 V e=norm(d-c);for(int j=0;j<nv;j++)P.tri(d,p[nu*nv+j],p[nu*nv+(j+1)%nv],e,e,e,m);
}
void blob(Pen&P,V c,V x,V y,V z,int nu,int nv,const Mat&m,float wrinkle=0){ // right-handed half-axes, z along the limb
 auto f=[&](float t,float a){float s=std::sin(PI*t),r=1+wrinkle*std::sin(t*44);return c+x*(s*r*std::cos(a))+y*(s*r*std::sin(a))-z*std::cos(PI*t);};
 V X=x/dot(x,x),Y=y/dot(y,y),Z=z/dot(z,z);auto g=[&](float t,float a){float s=std::sin(PI*t);V n=norm(X*(s*std::cos(a))+Y*(s*std::sin(a))-Z*std::cos(PI*t));return wrinkle>0?norm(n-norm(z)*(wrinkle*6*std::cos(t*44)*s)):n;};
 for(int i=0;i<nu;i++)for(int j=0;j<nv;j++){float t=float(i)/nu,u=float(i+1)/nu,a=2*PI*j/nv,b=2*PI*(j+1)/nv;V p=f(t,a),q=f(t,b),r=f(u,b),s=f(u,a),n=g(t,a),o=g(t,b),v=g(u,b),w=g(u,a);
  if(i)P.tri(p,q,r,n,o,v,m);if(i<nu-1)P.tri(p,r,s,n,v,w,m);}
}

// ---------------------------------------------------------------- groom
struct Coat{int n;float t0,t1,a0,a1,L,r,lean;Mat m;int barbs=0;float curl=.25f,jitter=.16f;};
void grow(Pen&P,const Quality&Q,const Seg&g,const Coat&c,uint32_t salt){
 int n=int(c.n*Q.hair+.5f);if(n<=0)return;Rng r(g.seed*7919u+salt*104729u);float off=r(),of2=r();int barbs=int(c.barbs*Q.barb);
 for(int i=0;i<n;i++){float t=lerp(c.t0,c.t1,fract(off+i*.7548776662)),a=lerp(c.a0,c.a1,fract(of2+i*.5698402910));t=std::min(.985f,std::max(.015f,t+.012f*r.pm()));a+=.05f*r.pm();
  V p=g.at(t,a),nn=g.nor(t,a),x=norm(flat(g.d,nn)),y=cross(nn,x);float L=c.L*(.68f+.62f*r());V u=norm(nn*(1-c.lean)+x*c.lean+y*(c.jitter*r.pm())+x*(c.jitter*.6f*r.pm())),e=norm(u+x*(c.curl*(.6f+.8f*r()))+y*(.18f*r.pm())),f=norm(e+x*(c.curl*.8f)+nn*(.05f*r.pm()));
  Mat m=c.m;float v=.55f+.80f*r();m.color=mix(m.color*v,V{.62f,.43f,.21f},r()<.22f?.45f:0);V a0=p-nn*.006f,a1=a0+u*(L*.34f),a2=a1+e*(L*.34f),a3=a2+f*(L*.34f);float rr=c.r*Q.thick*(.82f+.36f*r());P.hair(a0,a1,a2,a3,rr,rr*.24f,m);
  for(int b=0;b<barbs;b++){float s=.26f+.62f*(b+r())/barbs;V q=bez(a0,a1,a2,a3,s),z=norm(bezd(a0,a1,a2,a3,s));float h=2*PI*(b*.38f+r()*.3f);V o=norm(flat(nn*std::cos(h)+y*std::sin(h)+x*.1f,z)),k=norm(z*.72f+o*.70f);float l=(.036f+.034f*r())*(1.15f-.5f*s);P.hair(q,q+k*(l*.33f),q+norm(k+z*.12f)*(l*.66f),q+norm(k+z*.30f)*l,c.r*.44f,c.r*.18f,m);}
 }
}
void spine(Pen&P,V p,V dir,V bend,float L,float r,const Mat&m){dir=norm(dir);V a=p+dir*(L*.33f),b=a+norm(dir+bend*.5f)*(L*.33f),c=b+norm(dir+bend)*(L*.34f);P.hair(p-dir*.01f,a,b,c,r,r*.22f,m);}

// ---------------------------------------------------------------- pollen
struct Pellet{ // in the hind tibia frame: grows out of the press at the distal end and is pushed up the basket
 float len,W,H,end,base;uint32_t seed;
 Pellet(float load,float L,uint32_t s):seed(s){load=sat(load);len=2.62f*std::pow(load,.58f);W=.79f*std::pow(load,.46f);H=.98f*std::pow(load,.54f);end=L*.965f+.13f*load;base=.055f;}
 V at(float v,float a)const{ // v 0 at the oldest, upper tip .. 1 at the press
  float z=2*v-1,r=std::pow(std::max(0.f,1-z*z),.44f)*lerp(.76f,1.04f,smooth(0,.8f,v)),c=std::cos(a),s=std::sin(a);V q{c*1.4f,s*1.4f,v*3.1f};
  float l=1+.17f*noise(q*1.25f+V{3,1,2},seed)+.075f*noise(q*3.3f,seed+3)+.026f*noise(q*9,seed+9)-.07f*std::exp(-(c-.15f)*(c-.15f)*30)*(s>0?1:0);
  return {W*r*c*l,base+(s>0?H*r*std::pow(s,.80f)*l:.055f*r*s),end-len*(1-v)};}
 V clear(V p)const{ // keep a basket hair outside the pellet
  float z=(p.z-(end-len*.5f))/(len*.5f+.02f),x=p.x/(W+.012f),y=(p.y-base)/(H+.012f);if(y<=0)return p;float r=std::sqrt(x*x+y*y+z*z*z*z);if(r>=1.05f||r<1e-4f)return p;float k=1.05f/r;return {p.x*k,base+(p.y-base)*k,p.z};}
};
V frame(const Seg&g,V q){return g.o+g.w*q.x+g.s*q.y+g.d*q.z;}
Mat grainMat(Rng&r){float v=.78f+.36f*r(),h=r();return {had(mix(V{.80f,.40f,.045f},V{.86f,.50f,.085f},h),{v,v,v}),.6f,POLLEN,.04f,0};}
void pollen(Pen&P,const Seg&g,const Pellet&b,float load,int lod){
 if(load<=.002f)return;static const int nu[3]={60,22,7},nv[3]={42,18,8},ng[3]={7000,1000,0};int U=nu[lod],W=nv[lod];
 std::vector<V> p((U+1)*W),n(p.size());for(int i=0;i<=U;i++)for(int j=0;j<W;j++){float v=.5f-.5f*std::cos(PI*std::min(.996f,std::max(.004f,float(i)/U)));p[i*W+j]=b.at(v,2*PI*j/W);}
 for(int i=0;i<=U;i++)for(int j=0;j<W;j++){V m=cross(p[i*W+(j+1)%W]-p[i*W+(j+W-1)%W],p[std::min(U,i+1)*W+j]-p[std::max(0,i-1)*W+j]);n[i*W+j]=norm(m);}
 Mat core{{.60f,.285f,.030f},.68f,POLLEN,.04f,0};if(lod==2)core.color={.76f,.39f,.045f};auto F=[&](V q){return frame(g,q);};auto G=[&](V q){return g.w*q.x+g.s*q.y+g.d*q.z;};
 for(int i=0;i<U;i++)for(int j=0;j<W;j++){int a=i*W+j,c=i*W+(j+1)%W,d=a+W,e=c+W;P.tri(F(p[a]),F(p[c]),F(p[e]),G(n[a]),G(n[c]),G(n[e]),core);P.tri(F(p[a]),F(p[e]),F(p[d]),G(n[a]),G(n[e]),G(n[d]),core);}
 Rng r(g.seed*31u+77u);float share=std::min(1.f,std::pow(load,1.02f)+.02f);
 for(int i=0;i<ng[lod];i++){float v=.012f+.976f*r(),a=lerp(-1.05f,PI+1.05f,r()),h=r(),rad=lerp(.0135f,.0185f,r()),in=r();Mat m=grainMat(r);float on=smooth(h-.03f,h+.03f,share*1.06f-.03f);if(on<=.02f)continue;
  V q=b.at(v,a),e=cross(b.at(v,a+.03f)-b.at(v,a-.03f),b.at(std::min(.999f,v+.01f),a)-b.at(std::max(.001f,v-.01f),a));if(len(e)<1e-12f)continue;q+=norm(e)*(rad*lerp(-.45f,.45f,in));P.grain(F(q),rad*on*(lod?2.2f:1),m);}
}
void dust(Pen&P,const Seg&g,int n,float load,float t0,float t1,float out){Rng r(g.seed*131u+9u);for(int i=0;i<n;i++){float t=lerp(t0,t1,r()),a=2*PI*r(),h=r(),o=out*r()*r();Mat m=grainMat(r);float on=smooth(h,h+.08f,load*1.08f);if(on>.02f)P.grain(g.at(t,a)+g.nor(t,a)*(o+.008f),lerp(.012f,.017f,r())*on,m);}}

// ---------------------------------------------------------------- one leg
void foreCleaner(Pen&P,const Quality&Q,const Seg&tib,const Seg&bas,const Tone&T){ // notch comb and the tibial clasp that closes it
 int n=int(66*Q.hair);for(int i=0;i<n;i++){float t=.092f+.216f*(i+.5f)/n;V p=bas.at(t,PI*.80f);spine(P,p,bas.w*-.9f+bas.s*-.55f,{},.062f,.0042f*Q.thick,setaMat(T.comb));}
 V a=frame(tib,{-tib.half(.95f)*.80f,-.02f,tib.L*.965f}),b=bas.at(.10f,PI)-bas.w*.055f,c=bas.at(.22f,PI)-bas.w*.150f,d=bas.at(.335f,PI)-bas.w*.012f;
 tube(P,a,b,c,d,.050f,.009f,.42f,bas.s,Q.detail?18:7,Q.detail?12:6,chitin(T.toes,.34f,.30f));
}
void hindTools(Pen&P,const Quality&Q,const Seg&tib,const Seg&bas,const Tone&T,const Pellet&pel,float load){
 Rng r(tib.seed*53u+3u);auto keep=[&](V q){return load>.002f?pel.clear(q):q;};
 for(int e=0;e<2;e++){ // corbicular fringes: long, curved over the basket from both edges
  float sg=e?-1.f:1.f;int n=int((e?92:112)*Q.hair);for(int i=0;i<n;i++){float t=lerp(.10f,.975f,(i+r())/n),a=(e?PI-.30f:.30f)+.16f*r.pm(),L=(e?.60f:.76f)*(.72f+.45f*r())*lerp(.62f,1.f,smooth(.08f,.45f,t));V q=tib.loc(t,a);
   V u=norm(V{sg*(.62f+.2f*r()),.72f,.24f+.15f*r.pm()}),v=norm(V{sg*.10f,.80f,.50f}),w=norm(V{-sg*(.55f+.25f*r()),.40f,.72f});V b=q+u*(L*.32f),c=b+v*(L*.34f),d=c+w*(L*.36f);
   float rr=.0068f*Q.thick*(.8f+.4f*r());Mat m=setaMat(T.seta*(.85f+.4f*r()),.26f);P.hair(frame(tib,q),frame(tib,keep(b)),frame(tib,keep(c)),frame(tib,keep(d)),rr,rr*.20f,m);}}
 if(Q.detail){V q=tib.loc(.70f,PI*.52f);spine(P,frame(tib,q),tib.s+tib.d*.2f,tib.d*.25f,.62f,.0080f,setaMat(T.seta,.26f)); // the single bristle that pins the pellet
  grow(P,Q,tib,{40,.12f,.90f,.9f,PI-.9f,.030f,.0022f,.72f,setaMat(T.seta)},61);}
 int n=int(24*Q.hair+2);for(int i=0;i<n;i++){float x=-.84f+1.68f*(i+.5f)/n;V p=tib.at(.982f,2*PI-std::acos(std::copysign(std::pow(std::fabs(x),1.35f),x)));spine(P,p,tib.d*.95f-tib.s*.30f,-tib.s*.10f,.17f+.02f*r.pm(),.0105f*std::min(1.5f,Q.thick),setaMat(T.spine,.24f));} // rastellum
 for(int row=0;row<10;row++){int m=int(38*Q.hair+.5f);for(int i=0;i<m;i++){float x=.90f*(2*(i+r())/m-1),t=.115f+.086f*row+.008f*r.pm()+.016f*x*x;V p=bas.at(std::min(.97f,t),2*PI-std::acos(std::copysign(std::pow(std::fabs(x),1.35f),x)));spine(P,p,bas.d*.80f-bas.s*.62f,bas.d*.35f,.205f*(.85f+.3f*r()),.0066f*Q.thick,setaMat(T.comb*(.85f+.35f*r()),.26f));}} // pollen combs
 blob(P,frame(bas,{bas.half(.05f)*.52f,.055f,.035f}),bas.w*.27f,bas.s*.085f,bas.d*.080f,Q.detail?14:6,Q.detail?22:8,chitin(T.tarsus,.36f,.15f)); // auricle, the pollen press
 int f=int(36*Q.hair);for(int i=0;i<f;i++){float x=.04f+.96f*(i+r())/f;spine(P,frame(bas,{bas.half(.05f)*x*.98f,.115f,.005f}),bas.s*.8f-bas.d*.45f+bas.w*.2f,-bas.d*.2f,.125f,.0042f*Q.thick,setaMat(T.comb));}
}
V toeUp(const Raw&r,const Seg&tib){V free=norm(flat(tib.w,r.tar[4])),held=flat(r.up,r.tar[4]);return len(held)<.05f?free:slerp(free,norm(held),r.contact);} // soles face the ground as they meet it
void pretarsus(Pen&P,const Quality&Q,int k,V toe,V d,V up,float grip,const Tone&T,uint32_t seed){
 d=norm(d);V side=norm(cross(up,d)),u=cross(d,side);const float z=k==2?1.10f:1.f;const bool far=Q.hair<.1f;const int nu=Q.detail?14:far?4:6,nv=Q.detail?12:far?5:6;
 blob(P,toe+d*(.018f*z),side*(.062f*z),u*(.046f*z),d*(.060f*z),Q.detail?12:far?4:6,Q.detail?16:far?6:7,chitin(T.claw,.34f));
 float drop=lerp(.10f,1.f,grip);for(int e=0;e<2;e++){V s=side*(e?-1.f:1.f);V a=toe+s*(.040f*z)+d*(.03f*z)+u*.010f,b=a+s*(.085f*z)+d*(.075f*z)+u*(.045f*z),c=b+s*(.050f*z)+d*(.105f*z)-u*(.020f*z*drop),h=c+s*(.004f*z)+d*(.050f*z)-u*((.030f+.070f*drop)*z);
  tube(P,a,b,c,h,.031f*z,.0045f*z,.74f,u,nu,nv,chitin(T.claw,.27f,.18f));if(far)continue;                                      // outer point
  V m=bez(a,b,c,h,.40f);tube(P,m,m+d*(.035f*z)-s*(.012f*z)-u*(.008f*z),m+d*(.062f*z)-s*(.022f*z)-u*(.026f*z*drop+.01f),m+d*(.078f*z)-s*(.024f*z)-u*(.058f*z*drop+.012f),.018f*z,.0035f*z,.8f,u,Q.detail?8:4,Q.detail?8:5,chitin(T.claw,.27f,.18f));} // inner tooth: worker claws are split
 V out=norm(mix(u*.75f+d*.65f,d*.86f-u*.22f,grip)),pu=norm(cross(out,side));float g=lerp(.72f,1.f,grip); // the pad folds up as the claws open
 blob(P,toe+d*(.045f*z)+out*(.075f*z)-u*(.014f*grip),side*(.070f*z*g),pu*(.026f*z*lerp(1.4f,1,grip)),out*(.080f*z),Q.detail?18:far?4:6,Q.detail?22:far?6:8,chitin({.26f,.150f,.066f},.46f,.42f),Q.detail?.035f:0);
 if(Q.hair>0){Rng r(seed+401u);int n=int(26*Q.hair);for(int i=0;i<n;i++){float a=2*PI*r();V q=toe+side*(std::cos(a)*.05f*z)+u*(std::sin(a)*.036f*z);spine(P,q,d*.75f+side*std::cos(a)*.7f+u*std::sin(a)*.6f,d*.2f-u*.15f,.085f+.05f*r(),.0032f*Q.thick,setaMat(T.seta));}
  spine(P,toe+d*(.07f*z)+u*(.03f*z),d*.8f+u*.45f,-u*.5f,.17f*z,.0042f*Q.thick,setaMat(T.seta));}
}
void leg(Pen&P,int k,int side,const LegPose&p,const Raw&r,const Tone&T,int lod){
 const Actor&A=P.A;static const Quality qs[3]={{1,1,1,true,1},{.51f,.60f,1.25f,false,.5f},{.20f,.040f,2.7f,false,0}};const Quality&Q=qs[lod];const uint32_t sd=uint32_t(A.seed)*6151u+k*811u+side*397u+17u;
 const float load=k==2?sat(A.load):0;auto grid=[&](int n,int least,int far=0){return lod==2?(far?far:least):std::max(least,int(n*Q.grid+.5f));};auto each=[](Mat m){return [m](float,float){return m;};};
 Seg cox(p.socket,p.coxa,r.n,COXA,k,sd+1,.12f),tro(p.coxa,p.trochanter,r.n,TROCH,k,sd+2,.05f),fem(p.trochanter,p.knee,r.n,FEMUR,k,sd+3,.03f),tib(p.knee,p.ankle,r.n,TIBIA,k,sd+4,.03f),bas(p.ankle,p.tarsus[0],r.n,BASI,k,sd+5,.02f);
 const Mat dark=chitin(T.femur,.34f,.05f),soft=chitin(T.soft,.55f,.30f);
 auto femM=[&](float t,float){Mat m=dark;m.color=mix(m.color,T.tarsus,.55f*smooth(.90f,1,t)+.25f*(1-smooth(0,.08f,t)));m.extra=.05f+.10f*smooth(.86f,1,t);return m;};
 auto tibM=[&](float t,float a){Mat m=chitin(T.tibia,.33f,.10f);m.color=mix(m.color,T.tarsus,.60f*(1-smooth(0,.09f,t))+.55f*smooth(.86f,1,t));if(k==2){float o=smooth(.15f,.55f,std::sin(a))*smooth(.10f,.25f,t);m.color=mix(m.color,T.basket,o);m.rough=lerp(m.rough,.28f,o);m.extra=lerp(.14f,.08f,o);}return m;};
 auto basM=[&](float t,float){Mat m=chitin(mix(T.tibia,T.tarsus,k==2?.45f+.4f*t:.65f+.35f*t),.36f,.18f);return m;};
 const float bump=lod==2?0:1;
 draw(P,cox,grid(24,8,6),grid(40,10,8),bump,each(dark));draw(P,tro,grid(16,7,5),grid(30,8,8),bump,each(dark));draw(P,fem,grid(k==2?64:56,12,8),grid(46,11,10),bump,femM);
 draw(P,tib,grid(k==2?80:52,14,k==2?10:9),grid(k==2?62:40,k==2?20:11,k==2?12:10),bump,tibM);draw(P,bas,grid(k==2?60:k==0?56:36,k==0?16:11,8),grid(k==2?50:34,k==2?16:10,k==2?12:8),bump,basM);
 auto joint=[&](V c,V d,V n,float R){V z=norm(d),y=norm(flat(n,z)),x=cross(y,z);blob(P,c,x*R,y*(R*.92f),z*(R*1.05f),grid(14,6,4),grid(20,9,8),soft,Q.detail?.02f:0);};
 joint(p.coxa,r.cox+r.tro,r.n,k==2?.170f:.145f);joint(p.trochanter,r.tro+r.fem,r.n,k==2?.155f:.128f);joint(p.knee,r.tib-r.fem*.2f,r.n,k==2?.150f:.118f);joint(p.ankle,r.tib+r.tar[0],r.n,k==2?.105f:.098f);
 V from=p.tarsus[0];for(int i=1;i<5;i++){Seg t(from,p.tarsus[i],r.n,i==4?DISTI:TARS,k,sd+20+i,.035f);draw(P,t,grid(i==4?18:14,8,5),grid(20,9,6),.7f*bump,each(chitin(mix(T.tarsus,T.toes,.3f+.17f*i),.37f,.26f)));
  if(lod<2)joint(p.tarsus[i-1],r.tar[i-1]+r.tar[i],r.n,k==2?.056f:.044f);
  grow(P,Q,t,{i==4?46:40,.10f,.95f,0,2*PI,.110f,.0031f,.62f,setaMat(T.seta)},31+i);
  int n=int(12*Q.hair);for(int j=0;j<n;j++){float a=PI+1.25f*(2*(j+.5f)/n-1);spine(P,t.at(.90f,a),t.d*.8f-t.w*.45f,t.d*.2f,.125f,.0066f*Q.thick,setaMat(T.spine,.25f));}
  from=p.tarsus[i];}
 const V up=toeUp(r,tib);pretarsus(P,Q,k,p.toe,r.tar[4],up,p.grip,T,sd);
 const Mat down=setaMat(T.down),seta=setaMat(T.seta);
 grow(P,Q,cox,{86,.22f,.95f,0,2*PI,.25f,.0042f,.40f,down,4},1);grow(P,Q,tro,{44,.15f,.90f,0,2*PI,.20f,.0040f,.42f,down,4},2);
 grow(P,Q,fem,{k==2?170:150,.05f,.72f,k==2?PI*.65f:PI*.55f,k==2?PI*1.65f:PI*1.55f,.30f,.0042f,.42f,down,4},3);grow(P,Q,fem,{330,.04f,.97f,0,2*PI,.120f,.0027f,.66f,seta},4);
 const Mat edge=setaMat(mix(T.seta,T.comb,.45f),.28f);grow(P,Q,fem,{84,.10f,.97f,-.26f,.26f,.225f,.0043f,.44f,edge,0,.22f,.10f},21);grow(P,Q,fem,{72,.16f,.97f,PI-.26f,PI+.26f,.205f,.0043f,.44f,edge,0,.22f,.10f},22); // bristle rows, upper and lower edge
 grow(P,Q,tib,{76,.08f,.97f,-.24f,.24f,k==2?.26f:.215f,.0043f,.44f,edge,0,.22f,.10f},23);grow(P,Q,tib,{70,.10f,.97f,PI-.24f,PI+.24f,.205f,.0043f,.44f,edge,0,.22f,.10f},24);
 if(k==2){Pellet pel(load,tib.L,sd);grow(P,Q,tib,{420,.05f,.96f,PI+.15f,2*PI-.15f,.140f,.0029f,.68f,seta},5);grow(P,Q,tib,{130,.05f,.97f,-.42f,.30f,.21f,.0034f,.56f,seta},51);grow(P,Q,tib,{110,.05f,.97f,PI-.30f,PI+.42f,.18f,.0034f,.58f,seta},52);hindTools(P,Q,tib,bas,T,pel,load);
  grow(P,Q,bas,{130,.006f,.11f,0,2*PI,.105f,.0029f,.60f,seta,0,.1f,.24f},9);grow(P,Q,bas,{520,.05f,.97f,.15f,PI-.15f,.135f,.0029f,.70f,seta,0,.12f,.24f},6);grow(P,Q,bas,{190,.04f,.98f,-.34f,.34f,.270f,.0037f,.50f,seta,0,.22f,.24f},7);grow(P,Q,bas,{150,.04f,.98f,PI-.34f,PI+.34f,.200f,.0035f,.55f,seta,0,.22f,.24f},8);
  pollen(P,tib,pel,load,lod);if(Q.detail){dust(P,bas,210,load,.05f,.95f,.10f);dust(P,tib,60,load,.10f,.95f,.05f);}
 }else{grow(P,Q,tib,{470,.04f,.97f,0,2*PI,.140f,.0029f,.64f,seta,0,.15f,.24f},5);grow(P,Q,tib,{110,.25f,.97f,-.6f,.6f,.205f,.0035f,.52f,seta,0,.2f,.24f},6);
  grow(P,Q,bas,{390,k==0?.36f:.05f,.96f,0,2*PI,k==0?.155f:.165f,.0031f,.60f,seta,0,.18f,.24f},7);grow(P,Q,bas,{140,k==0?.38f:.10f,.97f,PI*.70f,PI*1.30f,.165f,.0056f,.42f,setaMat(T.comb,.26f)},8);
  if(lod==2);else if(k==0)foreCleaner(P,Q,tib,bas,T);else{V a=frame(tib,{-tib.half(.94f)*.80f,-.03f,tib.L*.965f}),d=norm(bas.d-bas.w*.34f);tube(P,a,a+d*.14f,a+d*.29f+bas.d*.01f,a+d*.38f+bas.d*.05f,.024f,.004f,.85f,bas.s,Q.detail?14:6,Q.detail?10:5,chitin(T.toes,.32f,.28f));} // middle spur
  if(Q.detail)dust(P,bas,k?46:34,sat(A.load),.10f,.95f,.09f);}
}
} // namespace

// ---------------------------------------------------------------- limbs against the ground
namespace {
// Skin samples ride on their bone, in its (w,s,d) frame. bone 0 femur, 1 tibia, 2..6 tarsus; t is the share taken by the distal joint.
struct Skin{V q;int bone;float t;LegPart part;};
Seg bone(int k,int i,V a,V b,V n){static const Part part[7]={FEMUR,TIBIA,BASI,TARS,TARS,TARS,DISTI};static const float back[7]={.03f,.03f,.02f,.035f,.035f,.035f,.035f};return Seg(a,b,n,part[i],k,0,back[i]);}
void clawPoints(std::vector<V>&o,int k,V toe,V d,V up,float grip){ // the lowest and outermost points pretarsus() draws
 d=norm(d);V side=norm(cross(up,d)),u=cross(d,side);const float z=k==2?1.10f:1.f,drop=lerp(.10f,1.f,grip);
 for(int e=0;e<2;e++){V s=side*(e?-1.f:1.f),a=toe+s*(.040f*z)+d*(.03f*z)+u*.010f,b=a+s*(.085f*z)+d*(.075f*z)+u*(.045f*z),c=b+s*(.050f*z)+d*(.105f*z)-u*(.020f*z*drop),h=c+s*(.004f*z)+d*(.050f*z)-u*((.030f+.070f*drop)*z);o.push_back(h);o.push_back(bez(a,b,c,h,.75f)-u*.016f);
  V m=bez(a,b,c,h,.40f);o.push_back(m+d*(.078f*z)-s*(.024f*z)-u*(.058f*z*drop+.012f));}
 V out=norm(mix(u*.75f+d*.65f,d*.86f-u*.22f,grip)),pu=norm(cross(out,side));float th=.026f*z*lerp(1.4f,1,grip);V c=toe+d*(.045f*z)+out*(.075f*z)-u*(.014f*grip);
 if(dot(pu,u)<0)pu=-pu;o.push_back(c+out*(.080f*z));o.push_back(c-pu*th);o.push_back(c+out*(.05f*z)-pu*(th*.75f));
}
const std::vector<Skin>& skinOf(int k){
 static const std::array<std::vector<Skin>,3> S=[]{std::array<std::vector<Skin>,3> o;static const int nu[7]={7,9,7,3,3,3,4},nv[7]={8,10,10,6,6,6,6};static const LegPart part[7]={LEG_FEMUR,LEG_TIBIA,LEG_BASITARSUS,LEG_TARSUS,LEG_TARSUS,LEG_TARSUS,LEG_TARSUS};
  for(int k=0;k<3;k++)for(int i=0;i<7;i++){float L=i==0?D[k].fem:i==1?D[k].tib:tarsal(D[k],i-2);Seg g=bone(k,i,V{},V{0,0,L},V{0,1,0});
   for(int a=0;a<nu[i];a++)for(int b=0;b<nv[i];b++){float t=lerp(g.capA()*.6f,1-g.capB()*.5f,float(a)/(nu[i]-1));V q=g.loc(t,2*PI*(b+.5f*(a&1))/nv[i]);o[k].push_back({q,i,sat(q.z/g.L),part[i]});}}
  return o;}();return S[k];
}
float bodyGap(V p,V&n){ // thorax and the abdomen's outline, for a leg that is being pushed up
 auto f=[](V p){float d=form::thoraxForm(p);if(p.z<-1.9f&&p.z>-8.6f){float q=std::sqrt(p.x*p.x/(2.04f*2.04f)+(p.y+.05f)*(p.y+.05f)/(1.92f*1.92f)+(p.z+5)*(p.z+5)/(3.5f*3.5f));d=std::min(d,(q-1)*1.9f);}return d;};
 float d=f(p);const float e=.02f;n=norm(V{f(p+V{e,0,0})-d,f(p+V{0,e,0})-d,f(p+V{0,0,e})-d});return d;
}
struct Chain{ // hip, knee, ankle, five tarsal joints
 V N[8];float L[7],least[6];
 Chain(int k,const Raw&r){const Dim&d=D[k];L[0]=d.fem;L[1]=d.tib;for(int i=0;i<5;i++)L[2+i]=tarsal(d,i);N[0]=hipEnd(k,r);N[1]=N[0]+r.fem*L[0];N[2]=N[1]+r.tib*L[1];for(int i=0;i<5;i++)N[3+i]=N[2+i]+r.tar[i]*L[2+i];
  for(int i=0;i<6;i++){static const float bend[6]={-.86f,-.20f,.50f,.64f,.64f,.64f};float c=std::min(bend[i],dot(norm(N[i+1]-N[i]),norm(N[i+2]-N[i+1])));least[i]=std::sqrt(std::max(0.f,L[i]*L[i]+L[i+1]*L[i+1]+2*L[i]*L[i+1]*c));}} // no joint folds further than this, or than it already was
 void hold(float grip,V toe,int rounds,float eps){ // exact lengths between the hip and a held toe
  V hip=N[0];for(int it=0;it<rounds;it++){
   for(int i=0;i<6;i++){V v=N[i+2]-N[i];float l=len(v);if(l<least[i]&&l>1e-5f){V e=v*((least[i]-l)/l*.5f);N[i+2]+=e;if(i)N[i]-=e;}}
   if(grip>0){V to=mix(N[7],toe,grip);N[7]=to;for(int i=6;i>=1;i--)N[i]=N[i+1]+norm(N[i]-N[i+1])*L[i];}
   N[0]=hip;for(int i=0;i<7;i++)N[i+1]=N[i]+norm(N[i+1]-N[i])*L[i];
   if(grip<=0||len(N[7]-mix(N[7],toe,grip))<eps)break;}
 }
 void give(Raw&r)const{r.fem=norm(N[1]-N[0]);r.tib=norm(N[2]-N[1]);for(int i=0;i<5;i++)r.tar[i]=norm(N[3+i]-N[2+i]);}
};
struct Side{float sx;const LegSolid&f;float operator()(V p,V&n)const{p.x*=sx;float d=f(p,n);n.x*=sx;return d;}};
// Slides joints out of the solid until every skin sample keeps its gap. A held toe stays on its spot and only rises along the ground normal.
// Same input, same answer; no memory between frames.
void yieldTo(const Actor&A,int k,int side,Raw&r,const LegGround&G){
 if(!G.solid)return;const Side D3{side?-1.f:1.f,G.solid};std::vector<Skin> pts=skinOf(k);
 const float load=k==2?sat(A.load):0;if(load>.002f){Pellet pel(load,D[2].tib+.03f,uint32_t(A.seed)*6151u+k*811u+side*397u+21u);for(int i=0;i<8;i++)for(int j=0;j<12;j++){V q=pel.at((i+.5f)/8,2*PI*j/12);pts.push_back({q,1,sat(q.z/D[2].tib),LEG_POLLEN});}}
 Chain c(k,r);V held=c.N[7];const float hold=r.contact,gap=G.skin+G.air*(1-hold);std::vector<float> safe(pts.size(),-1e9f);std::vector<V> claws;std::vector<std::pair<int,V>> hit;V out{};
 // soles first: a held foot rises until its lowest claw or pad just touches
 auto sole=[&](){claws.clear();Seg t=bone(k,1,c.N[1],c.N[2],r.n);Raw q=r;c.give(q);clawPoints(claws,k,c.N[7],q.tar[4],toeUp(q,t),r.grip);};
 const int most=48;for(int it=0;it<most;it++){
  V push[8]{};float w[8]{},worst=0;auto add=[&](int i,V v,float need){push[i]+=v*need;w[i]+=need;};
  Seg g[7]={bone(k,0,c.N[0],c.N[1],r.n),bone(k,1,c.N[1],c.N[2],r.n),bone(k,2,c.N[2],c.N[3],r.n),bone(k,3,c.N[3],c.N[4],r.n),bone(k,4,c.N[4],c.N[5],r.n),bone(k,5,c.N[5],c.N[6],r.n),bone(k,6,c.N[6],c.N[7],r.n)};V was[8];std::copy(c.N,c.N+8,was);
  hit.clear();V sum{};
  for(size_t i=0;i<pts.size();i++){if(safe[i]>0)continue;const Skin&s=pts[i];V p=frame(g[s.bone],s.q),n;float d=D3(p,n),m=s.bone>=3?lerp(gap,.012f,hold):gap;safe[i]=d-m;if(safe[i]<0){hit.push_back({int(i),n});sum+=n*(safe[i]*safe[i]);}}
  if(len(sum)>1e-9f)out=it?norm(out*.6f+norm(sum)*.4f):norm(sum); // the way out most of the leg agrees on: between two petals the edges alone would push it from one to the other
  for(auto&h:hit){const Skin&s=pts[h.first];float need=-safe[h.first],a=s.bone?1-s.t:0,b=s.bone<6||hold<=0?s.t:s.t*(1-hold),q=std::max(.10f,a*a+b*b);worst=std::max(worst,need);
   V n=norm(h.second*.35f+out);n=n*(need/std::max(.30f,dot(n,h.second)));const float k=need*need;if(a>0)add(s.bone,n*(a/q),k);if(b>0)add(s.bone+1,n*(b/q),k);}
  sole();float up=0;for(V p:claws){V n;float d=D3(p,n),need=lerp(gap,.004f,hold)-d;if(need>0){up=std::max(up,need);worst=std::max(worst,need);}}
  if(up>0){if(hold>0)held+=r.up*(up*hold);if(hold<1){V n;D3(c.N[7],n);add(7,n*up,up*up);add(6,n*(up*.6f),up*up);}}
  if(worst<.0015f&&it)break;if(worst<=0)return;
  for(int i=1;i<8;i++)if(w[i]>0)c.N[i]+=push[i]/w[i];
  for(int i=1;i<3;i++){V n;float d=bodyGap(c.N[i],n),m=k==2?.36f:.30f;if(d<m)c.N[i]+=n*((m-d)*.7f);} // never up into her own body
  c.hold(hold,held,6,1e-5f);float far=0;for(int i=0;i<8;i++)far=std::max(far,len(c.N[i]-was[i]));for(float&x:safe)x-=far*1.8f;
 }
 c.hold(hold,held,60,2e-6f);c.give(r);
}
Raw solve(const Actor&A,int k,int side,const LegGround*G){Raw r=pose(A,k,side,G);if(G)yieldTo(A,k,side,r,*G);return r;}
void flip(LegPose&p){for(V*v:{&p.socket,&p.coxa,&p.trochanter,&p.knee,&p.ankle,&p.toe,&p.outer})v->x=-v->x;for(V&v:p.tarsus)v.x=-v.x;}
std::array<LegPose,6> all(const Actor&A,const LegGround*G){std::array<LegPose,6> out;for(int i=0;i<6;i++){out[i]=joints(i/2,solve(A,i/2,i&1,G));if(i&1)flip(out[i]);}return out;}
Seg limb(int k,int i,const LegPose&p,V n){const V q[8]={p.trochanter,p.knee,p.ankle,p.tarsus[0],p.tarsus[1],p.tarsus[2],p.tarsus[3],p.tarsus[4]};return bone(k,i,q[i],q[i+1],n);}
}

std::array<LegPose,6> legPose(const Actor&A,const FootSurface*surface){if(!surface)return all(A,nullptr);LegGround G;G.foot=*surface;return all(A,&G);}
std::array<LegPose,6> legPose(const Actor&A,const LegGround&G){return all(A,&G);}
V foot(const Actor&A,int i){i=std::min(5,std::max(0,i));LegPose p=joints(i/2,solve(A,i/2,i&1,nullptr));V q=p.toe;if(i&1)q.x=-q.x;if(p.planted)q.y-=TOE;return A.pt(q);}
std::vector<LegPoint> legSkin(const Actor&A,const LegGround&G,float step){
 std::vector<LegPoint> o;step=std::max(.02f,step);static const LegPart part[7]={LEG_FEMUR,LEG_TIBIA,LEG_BASITARSUS,LEG_TARSUS,LEG_TARSUS,LEG_TARSUS,LEG_TARSUS};
 for(int i=0;i<6;i++){const int k=i/2;Raw r=solve(A,k,i&1,&G);LegPose p=joints(k,r);auto put=[&](V v,LegPart w){if(i&1)v.x=-v.x;o.push_back({v,i,w});};
  auto cover=[&](const Seg&g,LegPart w){int nu=std::max(2,int(g.L/step)),nv=std::max(6,int(4*g.half(.5f)/step)+4);for(int a=0;a<=nu;a++)for(int b=0;b<nv;b++)put(g.at(lerp(.004f,.996f,float(a)/nu),2*PI*b/nv),w);};
  cover(Seg(p.socket,p.coxa,r.n,COXA,k,0,.12f),LEG_COXA);cover(Seg(p.coxa,p.trochanter,r.n,TROCH,k,0,.05f),LEG_TROCHANTER);for(int j=0;j<7;j++)cover(limb(k,j,p,r.n),part[j]);
  std::vector<V> c;Seg t=limb(k,1,p,r.n);clawPoints(c,k,p.toe,r.tar[4],toeUp(r,t),r.grip);for(V v:c)put(v,LEG_CLAW);
  if(k==2&&A.load>.002f){Pellet pel(A.load,t.L,uint32_t(A.seed)*6151u+k*811u+(i&1)*397u+21u);int nu=std::max(4,int(pel.len/step)),nv=std::max(8,int(4*pel.W/step));for(int a=0;a<=nu;a++)for(int b=0;b<nv;b++)put(frame(t,pel.at(lerp(.01f,.99f,float(a)/nu),2*PI*b/nv)),LEG_POLLEN);}}
 return o;
}
std::vector<LegLimb> legLimbs(const Actor&A,const LegGround&G){
 std::vector<LegLimb> o;static const LegPart part[7]={LEG_FEMUR,LEG_TIBIA,LEG_BASITARSUS,LEG_TARSUS,LEG_TARSUS,LEG_TARSUS,LEG_TARSUS};
 for(int i=0;i<6;i++){const int k=i/2;Raw r=solve(A,k,i&1,&G);LegPose p=joints(k,r);auto put=[&](V a,V b,float ra,float rb,LegPart w){if(i&1){a.x=-a.x;b.x=-b.x;}o.push_back({a,b,ra,rb,i,w});};
  Seg c(p.socket,p.coxa,r.n,COXA,k,0,.12f),t(p.coxa,p.trochanter,r.n,TROCH,k,0,.05f);put(c.o,p.coxa,c.half(.10f),c.half(.75f),LEG_COXA);put(t.o,p.trochanter,t.half(.5f),t.half(.75f),LEG_TROCHANTER);
  for(int j=0;j<7;j++){Seg g=limb(k,j,p,r.n);auto mid=[&](float u){return (g.at(u,0)+g.at(u,PI))*.5f;};
   if(k==2&&(j==1||j==2)){                                               // broad limbs: three abreast in two lengths, then grown to hold the drawn section
    const float cut[3]={j==1?.06f:.09f,.5f,j==1?.93f:.91f};const size_t from=o.size();
    auto span=[&](float u,V&c,float&r)->float{float lo=9,hi=-9,t=0;V m=mid(u);for(int b=0;b<24;b++){V d=g.at(u,2*PI*b/24)-m;float x=dot(d,g.w);lo=std::min(lo,x);hi=std::max(hi,x);t=std::max(t,std::fabs(dot(d,g.s)));}c=m+g.w*((lo+hi)*.5f);float w=(hi-lo)*.5f;r=std::max(.42f*w,t);return std::max(0.f,w-r);};
    for(int h=0;h<2;h++){V ca,cb;float ra,rb,wa=span(cut[h],ca,ra),wb=span(cut[h+1],cb,rb);for(int e=-1;e<=1;e++)put(ca+g.w*(e*wa),cb+g.w*(e*wb),ra,rb,part[j]);}
    float grow[6]{};for(int a=0;a<=16;a++)for(int b=0;b<24;b++){V v=g.at(lerp(.02f,.98f,a/16.f),2*PI*b/24);if(i&1)v.x=-v.x;float best=1e9f;int at=0;for(int n=0;n<6;n++){const LegLimb&l=o[from+n];V d=l.b-l.a;float u=sat(dot(v-l.a,d)/std::max(1e-9f,dot(d,d))),q=len(v-l.a-d*u)-lerp(l.ra,l.rb,u);if(q<best){best=q;at=n;}}grow[at]=std::max(grow[at],best);}
    for(int n=0;n<6;n++){o[from+n].ra+=grow[n];o[from+n].rb+=grow[n];}}
   else{float m=std::max(g.half(.3f),g.half(.5f));put(mid(.03f),mid(.5f),std::max(.6f*m,g.half(.2f)),m,part[j]);put(mid(.5f),mid(.97f),m,std::max(.6f*m,g.half(.88f)),part[j]);}}
  std::vector<V> q;Seg tib=limb(k,1,p,r.n);clawPoints(q,k,p.toe,r.tar[4],toeUp(r,tib),r.grip);put(p.toe,q[0],.05f,.02f,LEG_CLAW);put(p.toe,q[3],.05f,.02f,LEG_CLAW);put(p.toe,q[6],.05f,.04f,LEG_CLAW);
  if(k==2&&A.load>.002f){Pellet e(A.load,tib.L,0);float R=e.W;V a=frame(tib,{0,e.base+.25f*e.H,e.end-e.len+R*.7f}),b=frame(tib,{0,e.base+.35f*e.H,e.end-R*.7f});put(a,b,R*.85f,R*1.05f,LEG_POLLEN);}}
 return o;
}
LegGap legGap(const Actor&A,const LegGround&G,float step){LegGap g;if(!G.solid)return g;for(auto&q:legSkin(A,G,step)){V n;float d=G.solid(q.p,n);if(d<g.mm)g={d,q.leg,q.part,q.p,n};}return g;}

static void build(Scene&S,const Actor&A,const LegGround*G){
 if(A.pov&&A.flight>.85f&&A.work<=0)return; // tucked forelegs lie wholly behind the lens
 const Tone T=tone(A);const int lod=std::max(0,A.lod);
 for(int i=0;i<6;i++){int k=i/2;if(A.pov&&k)continue;Raw r=solve(A,k,i&1,G);LegPose p=joints(k,r);Pen P{S,A,i&1?-1.f:1.f};if(G&&G->solid&&lod<2)P.solid=&G->solid;
  if(lod<3){leg(P,k,i&1,p,r,T,lod);continue;}
  if(A.flight>.5f&&k<2)continue; // far away only trailing hind legs break the outline
  const uint32_t sd=uint32_t(A.seed)*6151u+k*811u+(i&1)*397u+17u;auto one=[](Mat m){return [m](float,float){return m;};};const Mat hard=chitin(T.tibia,.4f),toe=chitin(mix(T.tibia,T.toes,.6f),.42f,.2f);
  draw(P,Seg(p.coxa,p.trochanter,r.n,TROCH,k,sd,.25f),5,5,0,one(hard));draw(P,Seg(p.trochanter,p.knee,r.n,FEMUR,k,sd,.03f),5,6,0,one(hard));draw(P,Seg(p.knee,p.ankle,r.n,TIBIA,k,sd,.03f),6,k==2?8:6,0,one(hard));draw(P,Seg(p.ankle,p.tarsus[0],r.n,BASI,k,sd,.02f),k==2?6:5,k==2?8:6,0,one(hard));
  V z=norm(r.tib-r.fem*.2f),y=norm(flat(r.n,z));float R=k==2?.170f:.135f;blob(P,p.knee,cross(y,z)*R,y*R,z*R,3,6,hard);V a=p.tarsus[0]-r.tar[0]*.05f,b=p.toe+r.tar[4]*.10f,v=b-a;tube(P,a,mix(a,b,.33f)+(p.tarsus[1]-mix(a,b,.33f))*.8f,p.tarsus[3],b,k==2?.105f:.085f,.055f,.8f,norm(flat(r.n,norm(v))),3,5,toe);
  if(k==2&&A.load>.05f){Seg t(p.knee,p.ankle,r.n,TIBIA,k,sd,.03f);Pellet e(A.load,t.L,sd);blob(P,frame(t,{0,e.base+.40f*e.H,e.end-.5f*e.len}),t.w*(e.W*.95f),t.s*(e.H*.58f),t.d*(e.len*.5f),5,7,{{.76f,.39f,.045f},.6f,POLLEN,.04f,0});}
 }
}
void legs(Scene&S,const Actor&A){build(S,A,nullptr);}
void legsOn(Scene&S,const Actor&A,const FootSurface&f){LegGround G;G.foot=f;build(S,A,&G);}
void legsOver(Scene&S,const Actor&A,const LegGround&G){build(S,A,&G);}
}
