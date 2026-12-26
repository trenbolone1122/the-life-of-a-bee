// bee::field - outdoor flight: shots 3 launch, 4 orientation flight, 5 garden flight, 6 landing, 9 loaded return.
// Everything is a pure function of Time::shot and Time::sec, so sub-frame times are safe for shutter accumulation.
// World map, lens path and sun: field_world.hpp. Timing: field_cues.hpp. Flower: blossom.hpp. Meadow: skyGarden.
#include "field_world.hpp"
#include "field_cues.hpp"
#include "wildwood.hpp"
#include "blossom.hpp"
#if __has_include("meadow.hpp")
#include "meadow.hpp"
#endif
#include <functional>
namespace bee {
void wildwood(Scene&,int shot,float film) __attribute__((weak));        // geometry tests link without it; any real render needs wildwood.o
namespace {
using cue::ramp;
constexpr float PI=3.14159265f;
const float START[]={0,6,12,18,24,29,39,45,50,56};
float lerp(float a,float b,float f){return a+(b-a)*f;}
float sat(float x){return std::min(1.f,std::max(0.f,x));}
float smooth(float a,float b,float x){x=sat((x-a)/(b-a));return x*x*(3-2*x);}
uint32_t hash(uint32_t x){x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;return x^(x>>16);}
float rnd(int a,int b=0,int c=0,int d=0){return (hash(uint32_t(a)*73856093u^uint32_t(b)*19349663u^uint32_t(c)*83492791u^uint32_t(d)*2654435761u)>>8)*5.9604645e-8f;}
V heading(float yaw,float pitch){return {std::sin(yaw)*std::cos(pitch),std::sin(pitch),std::cos(yaw)*std::cos(pitch)};}
Basis rolled(Basis b,float a){V x=b.x*std::cos(a)-b.y*std::sin(a),y=b.y*std::cos(a)+b.x*std::sin(a);b.x=x;b.y=y;return b;} // + = leans to her left
Basis blend(const Basis&a,const Basis&b,float f){Basis r=facing(mix(a.p,b.p,f),mix(a.z,b.z,f),mix(a.y,b.y,f));return r;}

// ---------------------------------------------------------------- lens
V path(int shot,float T){                       // shots 4 and 5 share T = film-24. Runs on in a straight line past either end
 int k=shot==9?9:4;float hi=shot==9?8.f:15.2f;if(T>=0&&T<=hi)return yard::eye(k,T);float e=T<0?0:hi,h=.05f;V a=yard::eye(k,e),v=T<0?(yard::eye(k,h)-a)/h:(a-yard::eye(k,e-h))/h;return a+v*(T-e);}
struct Gaze{V p;float yaw,pitch,roll;};
void travel(int shot,float T,float&yaw,float&pitch){ // where she is going, averaged over about a second: the head stays calmer than the body
 V d{};for(int i=-4;i<=4;i++){float w=std::exp(-.12f*i*i);d+=norm(path(shot,T+i*.11f+.42f)-path(shot,T+i*.11f-.10f))*w;}d=norm(d);yaw=std::atan2(d.x,d.z);pitch=std::asin(d.y);}
void aimAt(V from,V to,float&yaw,float&pitch){V d=norm(to-from);yaw=PI+std::atan2(-d.x,-d.z);pitch=std::asin(d.y);} // yaw stays near pi for hive-facing views
float yawAt(int shot,float T,float*pitch=nullptr){
 float y,p;travel(shot,T,y,p);
 if(shot==9){if(y<0)y+=2*PI;float hy,hp;V e=path(9,T);aimAt(e,{0,lerp(158,3.69f,ramp(5.0f,7.45f,T)),-30},hy,hp);float w=ramp(2.7f,4.6f,T);if(pitch)*pitch=lerp(p*.6f,hp,w)*(1-ramp(6.6f,7.6f,T));return lerp(y,hy,w);}
 float hy,hp;V e=path(4,T);aimAt(e,{lerp(e.x*.30f,4,ramp(.6f,2.4f,T)),lerp(58,176,ramp(.2f,2.5f,T)),-30},hy,hp);float w=ramp(cue::BANK4A-24,cue::BANK4B-24,T);
 float fy,fp;V d=norm(yard::FLOWER+V{0,2,0}-e);fy=std::atan2(d.x,d.z);fp=std::asin(d.y);float g=ramp(12.0f,14.4f,T);   // the daisy takes her eye
 y=lerp(y,fy,g);p=lerp(p*.72f,fp*.92f,g);if(pitch)*pitch=lerp(hp,p,w);return lerp(hy,y+2*PI,w);}
Gaze gaze(int shot,float T){
 Gaze g;g.p=path(shot,T);g.yaw=yawAt(shot,T,&g.pitch);float rate=0,k=0;for(int i=-3;i<=3;i++){float w=1-std::fabs(i)*.22f;rate+=w*(yawAt(shot,T+i*.07f+.09f)-yawAt(shot,T+i*.07f-.09f))/.18f;k+=w;}rate/=k;
 g.roll=.37f*std::tanh(.95f*rate);                                  // coordinated bank, tops out at 21 degrees
 V a=(path(shot,T+.2f)+path(shot,T-.2f)-g.p*2)/.04f,left{std::cos(g.yaw),0,-std::sin(g.yaw)};if(shot!=9&&T<cue::BANK4B-24)g.roll+=.085f*std::tanh(dot(a,left)/300)*(1-ramp(2.6f,4.f,T));
 float land=shot==9?1-ramp(6.7f,7.55f,T):1,heavy=shot==9?1.7f:1;       // living hover: small, slow and rounded, never jitter
 g.roll=g.roll*land+land*heavy*(.013f*std::sin(T*4.1f)+.007f*std::sin(T*7.3f+1));g.pitch+=land*heavy*(.005f*std::sin(T*5.2f+2)+.003f*std::sin(T*8.9f));
 float calm=land*sat(T/.4f+.3f);g.p+=V{.5f*std::sin(T*4.7f),heavy*(.7f*std::sin(T*5.9f+.6f)+.25f*std::sin(T*11.3f)),0}*calm;
 if(shot==9){float q=T+56-cue::LAND9;if(q>0&&q<.13f*PI)g.p.y-=.10f*std::sin(q/.13f);}
 return g;}
Actor pov(Scene&s,int shot,float sec){
 float T=shot==5?sec+5:sec,film=START[shot]+sec;Gaze g=gaze(shot,T);V z=heading(g.yaw,g.pitch);Basis b=rolled(facing(g.p-yard::shift(shot),z),g.roll);
 Actor a;a.pov=true;a.t=film;a.lod=0;a.speed=1;a.flight=1;a.deploy=1;a.beats=cue::WINGBEAT*double(film);
 if(shot==9){a.load=1;float d=ramp(62.4f,cue::LAND9-.1f,film);a.flight=1-d;a.stroke=1.25f;a.deploy=1-ramp(cue::LAND9+.12f,64.4f,film);a.beats=cue::WINGBEAT*(double(std::min(film,cue::LAND9+.12f)));}
 a.b=b;a.b.p=b.p-b.vec({0,.54f,4.0f});
 V see=b.z,top=b.y;if(shot==9){float k=.17f*ramp(7.3f,8.0f,T);see=b.z*std::cos(k)+b.y*std::sin(k);top=b.y*std::cos(k)-b.z*std::sin(k);}   // home: she looks up at the comb, body still level
 s.cam.eye=b.p;s.cam.aim=b.p+see*100;s.cam.up=top;s.cam.vfov=shot==4?lerp(50,66,ramp(.2f,3.2f,T)):shot==9?lerp(66,50,ramp(3.4f,7.1f,T)):66;s.cam.aperture=.022f;return a;}   // longer lens beside the ledge, wide in the open
float focusTo(V p){return std::max(6.f,len(p));}

// ---------------------------------------------------------------- hero, shot 3 (hive frame)
constexpr V RISE[]={{0,3.15f,34},{0,3.15f,34},{0,3.15f,34},{.3f,6.6f,38.5f},{2.4f,12.6f,48},{8.6f,19.5f,58.5f},{16.5f,25.4f,65.5f},{22.4f,29.2f,69},{25.6f,31.6f,71},{27.6f,33,72.6f}};
Actor hero3(float f){
 using namespace cue;Actor a;a.lod=0;a.seed=1;a.speed=speed3(f);const float up=LIFT3-.05f;float air=ramp(up,up+.9f,f);
 double clock=0;const double h=1./480;for(double x=18;x<f-1e-9;){double d=std::min(h,double(f)-x);clock+=speed3(float(x+d*.5))*d;x+=d;}
 a.t=float(18+clock);a.beats=beats3(f);a.deploy=ramp(SPREAD3A,SPREAD3B,f);a.stroke=ramp(BEAT3,BEAT3FULL,f)*(1+.3f*ramp(BEAT3FULL,LIFT3+.2f,f)*(1-ramp(22.4f,23.6f,f)));a.flight=ramp(up,TUCK3,f);
 V p=f<up?V(yard::LAUNCH):yard::spline(RISE,(f-up)*(3.5f/3.05f));
 float yaw=PI*ramp(TURN3A,TURN3B,f),rate=(ramp(TURN3A,TURN3B,f+.05f)-ramp(TURN3A,TURN3B,f-.05f))*10*PI;
 float tilt=.64f*ramp(up,up+1.3f,f);                                         // measured hover: body about 37 degrees nose-up, stroke plane level
 a.b=rolled(facing(p,heading(yaw,tilt)),.30f*std::tanh(rate*.55f)*air);
 a.pitch=.05f*std::sin((f-18)*1.3f)-.62f*tilt;                              // the head stays level while the body tips up
 a.yaw=.20f*ramp(ANT3-.2f,ANT3+.35f,f)*(1-ramp(19.5f,20.2f,f))+.22f*std::tanh(rate*.5f)*air;a.abdomen=.05f*std::sin((f-18)*5.2f)*(1-air)-.10f*air;
 return a;}
V hero3P(float f){const float up=cue::LIFT3-.05f;return f<up?V(yard::LAUNCH):yard::spline(RISE,(f-up)*(3.5f/3.05f));}
Cam cam3(float f){
 V p{};float k=0;for(int i=-5;i<=5;i++){float w=std::exp(-.09f*i*i);p+=hero3P(f+i*.055f)*w;k+=w;}p=p/k;       // the operator follows a touch late and smoothly
 float go=ramp(20.5f,23.3f,f),orb=ramp(21.5f,23.95f,f),push=ramp(18.5f,20.3f,f);                     // opens on the eye, eases back as the wings unfold
 float az=lerp(lerp(.20f,-.02f,push),1.02f,orb),el=lerp(lerp(.02f,.05f,push),.20f,go),d=lerp(lerp(11.5f,20.5f,push),47,go);           // azimuth 0 = west side looking into the sunrise, pi/2 = garden side looking home
 V off{-std::cos(az)*std::cos(el),std::sin(el),std::sin(az)*std::cos(el)};
 V look=p+mix(mix(V{0,.55f,2.75f},V{0,1.05f,1.6f},push),V{.6f,.3f,-3.2f},go);Cam c;c.eye=look+off*d;if(c.eye.y<2.2f)c.eye.y=2.2f;c.aim=look;c.vfov=lerp(24.5f,30,go);c.aperture=lerp(lerp(.16f,.26f,push),.34f,go);
 return c;}

// ---------------------------------------------------------------- hero, shot 6 (flower frame)
const V FWD6=norm(V{.8f,0,.6f}),RIGHT6{-.6f,0,.8f};
// The way in, in the flower's own frame: along her heading and to her right of the disk centre, and height above the disk plane. The rays rise to
// about 3 mm behind the disk and her unfolding hind legs hang 8 to 11 mm below her, so she stays level and high over them and only then comes down.
struct Leg6{float film,along,right,up;};
constexpr Leg6 WAY6[]={{38.4f,-130.2f,8.4f,16.4f},{39.0f,-115.6f,7.0f,16.4f},{39.6f,-100.7f,5.6f,16.4f},{40.2f,-85.6f,4.2f,16.4f},{40.8f,-70.0f,2.9f,16.4f},{41.4f,-54.2f,1.8f,16.6f},{42.0f,-39.0f,1.0f,17.0f},{42.6f,-25.0f,.4f,17.6f},{43.2f,-13.0f,.1f,17.8f},{43.8f,-4.4f,0,13.2f},{44.4f,-.9f,0,4.9f},{45.0f,-.9f,0,-3.4f}};
constexpr float JOINED6=44.2f;                              // from here on the flower's own simulation carries her: heroPerch
V way6(float f){                                                        // C2 through the knots
 constexpr int N=int(std::size(WAY6));static const std::array<std::array<V,2>,N> K=[]{std::array<std::array<V,2>,N> k{};float c[N]{};V d[N];const float h=.6f;auto at=[](int i){return V{WAY6[i].along,WAY6[i].up,WAY6[i].right};};
  for(int i=1;i<N-1;i++){float m=4-c[i-1];c[i]=1/m;d[i]=((at(i+1)-at(i)*2+at(i-1))*(6/(h*h))-d[i-1])/m;}for(int i=N-2;i>0;i--)d[i]=d[i]-d[i+1]*c[i];for(int i=0;i<N;i++)k[i]={at(i),d[i]};return k;}();
 const float h=.6f;int i=std::min(N-2,std::max(0,int((f-WAY6[0].film)/h)));float b=(f-WAY6[i].film)/h,a=1-b;V q=K[i][0]*a+K[i+1][0]*b+(K[i][1]*(a*a*a-a)+K[i+1][1]*(b*b*b-b))*(h*h/6);
 static const Basis fr=[]{Bloom B=heroBloom(TOUCHDOWN);B.weight=0;return bloomFrame(B);}();return fr.pt(V{.8f*q.x-.6f*q.z,q.y,.6f*q.x+.8f*q.z});}
V hero6P(float f){if(f>=JOINED6)return heroPerch(f).b.p;V p=way6(f);return f<=APPROACH?p:mix(p,heroPerch(f).b.p,ramp(APPROACH,JOINED6,f));}
Actor hero6(float f){
 using namespace cue;Actor q=heroPerch(std::max(f,APPROACH));q.load=0;if(f>=TOUCHDOWN)return q;Actor a=q,rest=heroPerch(TOUCHDOWN);   // first flower of the trip: clean baskets
 float in=ramp(APPROACH,JOINED6,f);V p=hero6P(f),v=norm(hero6P(f+.05f)-hero6P(f-.05f)+FWD6*.35f),fw=norm(V{v.x,0,v.z});
 V acc=(hero6P(f+.25f)+hero6P(f-.25f)-hero6P(f)*2)/.0625f;float tilt=.38f+.10f*ramp(42.6f,43.6f,f);                             // flares nose-up before the feet reach
 Basis fly=rolled(facing(p,fw*std::cos(tilt)+V{0,std::sin(tilt),0}),-.012f*dot(acc,RIGHT6)*(1-in)+.012f*std::sin(f*2.2f)*(1-in));a.b=blend(fly,q.b,in);a.b.p=p;
 double clock=beatsLeft6(f)/WINGBEAT;
 a.stroke=lerp(1,q.stroke,ramp(44.1f,TOUCHDOWN,f))+.2f*ramp(42.6f,43.6f,f)*(1-ramp(43.9f,TOUCHDOWN,f));
 a.beats=rest.beats-beatsLeft6(f);a.t=rest.t-float(clock);a.speed=speed6(f);a.deploy=lerp(1,q.deploy,ramp(44.0f,TOUCHDOWN,f));a.flight=lerp(lerp(1,.34f,ramp(LEGS6A+.5f,LEGS6B+.2f,f)),q.flight,in);   // the legs unfold and hang on the cue; the landing itself is heroPerch's
 float e=ramp(43.7f,TOUCHDOWN,f);a.pitch=lerp(-.60f*tilt,q.pitch,in);a.yaw=lerp(.05f*std::sin(f*1.7f),q.yaw,e);a.abdomen=lerp(-.10f,q.abdomen,e);a.walk=lerp(0,q.walk,e);a.pov=false;a.lod=0;return a;}
Cam cam6(float f){
 V p{};float k=0;for(int i=-5;i<=5;i++){float w=std::exp(-.09f*i*i);p+=hero6P(f+i*.07f)*w;k+=w;}p=p/k;
 float s=ramp(39.6f,44.2f,f),az=lerp(.72f,1.62f,s),el=lerp(.30f,.20f,s),air=1-ramp(43.45f,44.2f,f),d=lerp(50,34,ramp(40,43.6f,f))*(1+.07f*air*ramp(41.2f,42.4f,f));  // 0 = dead astern, pi/2 = her right flank
 V off=(FWD6*-std::cos(az)+RIGHT6*std::sin(az))*std::cos(el)+V{0,std::sin(el),0};V look=p+FWD6*lerp(6,1.2f,s)+V{0,lerp(-1.5f,-.6f,s)-.056f*d*air,0};   // in the air the frame sits lower: hanging feet, and the gap under them, stay in the picture
 Cam c;c.eye=look+off*d;c.aim=look;c.vfov=30;c.aperture=.42f;c.up=norm(V{0,1,0}+RIGHT6*(.018f*std::sin((f-39)*.9f)));return c;}

// ---------------------------------------------------------------- air, neighbours, light
void motes(Scene&s,V eyeW,V shift,float film,float reach,float cell,float size){  // lit dust and pollen: gives the eye scale and speed
 int R=int(std::ceil(reach/cell));V dr{film*14,film*2.2f,film*5};V q=eyeW-dr;int cx=int(std::floor(q.x/cell)),cy=int(std::floor(q.y/cell)),cz=int(std::floor(q.z/cell));
 for(int k=-R;k<=R;k++)for(int j=-R;j<=R;j++)for(int i=-R;i<=R;i++){int X=cx+i,Y=cy+j,Z=cz+k;if(rnd(X,Y,Z,1)>.62f)continue;
  V p=V{(X+rnd(X,Y,Z,2))*cell,(Y+rnd(X,Y,Z,3))*cell,(Z+rnd(X,Y,Z,4))*cell}+dr;p+=V{std::sin(film*1.3f+X),std::sin(film*1.7f+Y*2),std::cos(film*1.1f+Z)}*2.5f;
  float d=len(p-eyeW),r=size*(.35f+.65f*rnd(X,Y,Z,5))*smooth(reach,reach*.72f,d)*smooth(9,26,d);if(r<.004f||p.y<yard::WATER_Y+4||(p.z<-22&&p.z>-165&&std::fabs(p.x)<235&&p.y>8))continue;
  s.ball(p-shift,r,Mat{{.86f,.70f,.36f},.7f,DIFFUSE,.04f,.5f});}}
Actor neighbour(V p,float yaw,float film,int seed,int lod,float walk=0){Actor a;a.b=facing(p,heading(yaw,0));a.t=film+seed*3.7f;a.seed=seed;a.lod=lod;a.walk=walk;a.age=.3f+.5f*rnd(seed,9);
 a.yaw=.25f*std::sin(film*.9f+seed*2);a.abdomen=.05f*std::sin(film*5+seed);return a;}
// ---------------------------------------------------------------- the colony at home
// Workers live on the comb faces of wildwood.hpp: loose groups with bare cells between them, most of them settled, some crawling. Shots 3 and 4 share one
// morning, shot 9 has its own evening. Every place is a pure function of film time, so nobody jumps at the cut from 3 to 4.
struct Arrival{int day;float t0,t1;V from;int comb;float x,y,turn;int seed;};
constexpr Arrival ARRIVE[]={{0,21.4f,23.62f,{350,235,70},-1,22,31,-2.0f,71},{0,22.4f,25.1f,{520,210,330},0,62,-196,-.7f,72},{0,23.6f,26.6f,{-520,260,420},0,-150,-120,.6f,73},
 {1,60.2f,62.9f,{330,150,1010},-1,46,37,-1.5f,81},{1,61.2f,63.75f,{-280,150,690},0,-34,-262,.5f,82},{1,60.5f,62.6f,{300,230,930},0,96,-190,-.4f,83}};
struct Worker{int comb,seed;float x,y,heading,pace;bool fan;};          // comb-local mm, pace mm/s along her heading
constexpr float DAY[2]={18,56},STAY[2]={11,8};
const std::vector<Worker>& workers(int day){
 static const std::array<std::vector<Worker>,2> all=[]{std::array<std::vector<Worker>,2> o;for(int d=0;d<2;d++){std::vector<std::array<V,9>> taken;int k=0;auto r=[&]{return rnd(k++,d,611);};
   auto offer=[&](int comb,float x,float y,float h,float pace,bool fan,float rim=11){std::array<V,9> q;V f{std::sin(h),std::cos(h),0};
    for(int i=0;i<9;i++){q[i]=V{x,y,0}+f*(pace*STAY[d]*(i/3)*.5f+(i%3==0?3.5f:i%3==1?-2.2f:-8.f));V a,b;if(wild::outline(comb,q[i])<rim||!wild::face(comb,q[i].x,q[i].y,a,b))return false;
     if(comb){V l=wild::hang(0).p,w=wild::hang(comb).pt(q[i]);if(wild::outline(0,{(w.x-l.x)/std::cos(wild::YAW),w.y-l.y,0})>-6)return false;}q[i].z=comb*40.f;}
    for(auto&t:taken)for(V a:t)for(V b:q)if(dot(a-b,a-b)<74)return false;
    taken.push_back(q);o[d].push_back({comb,int(100+o[d].size()+200*d),x,y,h,pace,fan});return true;};
   for(auto&g:ARRIVE)if(g.day==d&&g.comb==0){std::array<V,9> q;V f{std::sin(g.turn),std::cos(g.turn),0};for(int i=0;i<9;i++)q[i]=V{g.x,g.y,0}+f*(i%3==0?3.5f:i%3==1?-2.2f:-8.f);taken.push_back(q);}   // places kept for those who fly in
   constexpr float GROUP[][4]={{-98,-92,36,13},{52,-66,42,15},{118,-168,32,11},{-26,-186,38,13},{-116,-212,24,7},{40,-262,30,9},{4,-290,30,9}};   // x, y, spread, how many
   for(auto&g:GROUP){int n=0;float lean=r()*6.28f;for(int t=0;t<900&&n<int(g[3]);t++){float a=r()*6.28f,l=g[2]*std::sqrt(r());float h=lean+2.2f*(r()-.5f)+(r()<.3f?PI:0);n+=offer(0,g[0]+l*std::cos(a),g[1]+l*std::sin(a)*.85f,h,r()<.28f?1+1.6f*r():0,r()<.05f);}}
   // along the growing edge, following it: low tips first, then the sides
   for(int band=0;band<3;band++)for(int n=0,t=0;t<9000&&n<(band==2?14:9);t++){float x=band==2?-185+370*r():-62+128*r(),y=band==2?-300+230*r():band?-300+60*r():-334+44*r(),e=wild::outline(0,{x,y,0});if(e<7||e>(band?15:22))continue;
    V g{wild::outline(0,{x+1,y,0})-wild::outline(0,{x-1,y,0}),wild::outline(0,{x,y+1,0})-wild::outline(0,{x,y-1,0}),0};float h=std::atan2(g.y,-g.x)+(r()<.5f?PI:0)+.5f*(r()-.5f);n+=offer(0,x,y,h,r()<.45f?.8f+1.2f*r():0,false,6.5f);}
   for(int n=0,t=0;t<900&&n<16;t++)n+=offer(0,-180+360*r(),-325+310*r(),r()*6.28f,r()<.6f?1.2f+2*r():0,false);
   for(int n=0,t=0;t<3000&&n<12;t++)n+=offer(1,-215+430*r(),-285+270*r(),r()*6.28f,r()<.3f?1+r():0,false);}return o;}();
 return all[day];}
// Detail follows the size on screen, px per mm at 1080 lines. The two coarsest builds are only for bees under about 100 px.
int detail(const Cam&c,V p,float reach=16){V z=norm(c.aim-c.eye),d=p-c.eye;float D=dot(d,z);if(D<-reach)return -1;V x=norm(cross(c.up,z)),y=cross(z,x);float t=std::tan(c.vfov*PI/360),w=std::max(D,1.f)*t;
 if(std::fabs(dot(d,x))>w*1.78f+reach*1.6f||std::fabs(dot(d,y))>w+reach*1.6f)return -1;float px=540/(std::max(len(d),1.f)*t);return px>26?0:px>6.5f?1:px>1.3f?2:3;}
struct Crossing{float film,x,z,yaw,pace;int seed;};                    // at x at that film second
constexpr Crossing CROSS[2]={{23.4f,50,33,1.5708f,4,51},{63.6f,9,26,-1.5708f,8,52}};
// The landing limb as her legs feel it: feet stand on its top, and nothing of a leg may go into the wood, pushing off or coming down. Rounded box section, as drawn.
float limbGap(V q,V&n){const wild::Knot c=wild::along(wild::LIMB,wild::atX(wild::LIMB,q.x));const float w=wild::treadAt(q.x),hw=c.r*(1+.36f*w),e=2+3.5f*w,z=(q.z-c.p.z)/hw,y=std::max(0.f,(q.y-wild::lip(q.x,c.p.z))/c.r+1);
 const float u=std::max(1e-3f,std::fabs(z)),F=std::pow(std::pow(u,e)+std::pow(y,e),1/e);V g{0,std::pow(y/F,e-1)/c.r,std::copysign(std::pow(u/F,e-1)/hw,z)};const float m=std::max(1e-6f,len(g));n=g/m;return (F-1)/m;}
LegGround limbGround(const Actor&a){const Basis b=a.b;auto in=[b](V d){return V{dot(d,b.x),dot(d,b.y),dot(d,b.z)};};LegGround g;
 g.foot=[b,in](V f,V&p,V&n){V q=b.pt(f);float y=wild::lip(q.x,q.z);if(y<-9)return false;V u=wild::lipNormal(q.x,q.z);q.y=y;p=in(q-b.p);n=in(u);return true;};
 g.solid=[b,in](V p,V&n){V u;float d=limbGap(b.pt(p),u);n=in(u);return d;};return g;}
// Where a foot is held while the leg is drawn up, from its standing spot f: middle feet forward, hind feet back, so the pairs keep clear of each other.
V heldUp(V f){return f.z>2?V{f.x*.86f,f.y+.35f,f.z*.86f+.3f}:f.z>-1.6f?V{f.x,f.y+.35f,f.z+.6f}:V{f.x*1.10f,f.y,f.z*.86f-1.2f};}
// Take-off: each foot stays where it stood while its leg pushes straight, then comes up with her, forelegs first, hind legs last. She only lets them hang and fold once there is room under her.
constexpr float OFF[3]={21.32f,21.44f,21.52f},UP=.55f,PUSH0=21.95f,PUSH1=22.60f;
Actor pushing(const Actor&a,float film,LegGround&g){Actor l=a;l.flight=ramp(PUSH0,PUSH1,film);g=limbGround(a);const Basis b=a.b,o=hero3(cue::LIFT3-.06f).b;float s[3];for(int k=0;k<3;k++){s[k]=ramp(OFF[k],OFF[k]+UP,film);g.lift[k*2]=g.lift[k*2+1]=.8f*s[k];}
 const std::array<float,3> u{s[0],s[1],s[2]};
 g.foot=[b,o,u](V f,V&p,V&n){const float k=u[f.z>2?0:f.z>-1.6f?1:2];V q=o.pt(f);float y=wild::lip(q.x,q.z);if(y<-9)return false;V w=wild::lipNormal(q.x,q.z);q.y=y;V t=b.pt(heldUp(f));float low=wild::lip(q.x,q.z)+.5f;t.y=low+.5f*(t.y-low+std::sqrt((t.y-low)*(t.y-low)+.6f));
  q=mix(q,t,k);w=norm(mix(w,b.y,k));V d=q-b.p;p={dot(d,b.x),dot(d,b.y),dot(d,b.z)};n={dot(w,b.x),dot(w,b.y),dot(w,b.z)};return true;};return l;}
// A bee flying in: t0 leaves `from`, t1 touches down. comb < 0: on the limb at (x, z = y). Otherwise on that comb at local (x, y). turn = yaw or heading there.
Actor arrival(const Arrival&q,float film,bool&there){
 Basis g;if(q.comb<0)g=wild::foot(q.x,q.y,q.turn);else if(!wild::face(q.comb,q.x,q.y,q.turn,g))g=Basis{};const V d=g.pt({0,3.15f,0}),n=g.y,home=norm(V{q.from.x,0,q.from.z});
 const V c=d+n*26.f+V{0,5,0}+home*8.f,b=mix(q.from,c,.62f)+V{0,28,0};auto at=[&](float f){float u=sat((f-q.t0)/(q.t1-q.t0));u=1-std::pow(1-u,1.6f);float w=1-u;V p=q.from*(w*w*w)+b*(3*w*w*u)+c*(3*w*u*u)+d*(u*u*u);
  float free=1-smooth(.55f,.95f,u);return p+V{5*std::sin(f*3.1f+q.seed),4*std::sin(f*4.3f+q.seed*2),4*std::cos(f*2.7f+q.seed)}*free;};
 const V p=at(film);V v=at(film+.05f)-at(film-.05f);v.y*=.25f;v=norm(v+norm(d-q.from)*.02f);V fw=norm(V{v.x,0,v.z});const float in=ramp(q.t1-.55f,q.t1,film);there=film>q.t1-.02f;
 Actor a=neighbour(p,0,film,q.seed,1);Basis fly=facing(p,fw*std::cos(.42f)+V{0,std::sin(.42f),0});a.b=blend(fly,g,in);a.b.p=p;a.pitch=-.35f*(1-in);a.flight=1-ramp(q.t1-.5f,q.t1,film);
 a.deploy=1-ramp(q.t1+.10f,q.t1+.75f,film);a.beats=cue::WINGBEAT*double(std::min(film,q.t1+.10f))+q.seed;a.stroke=1-.8f*ramp(q.t1,q.t1+.10f,film);a.load=q.seed%2;return a;}
// Coming down is the take-off run backwards, timed by her height over the spot: the hanging legs draw up, reach for their places, and take her weight as she arrives. No limb enters the wood or the comb.
Actor settling(const Actor&a,const Arrival&q,LegGround&g){Actor l=a;Basis o;if(q.comb<0){o=wild::foot(q.x,q.y,q.turn);g=limbGround(a);}else if(!wild::face(q.comb,q.x,q.y,q.turn,o))return l;const Basis b=a.b;const V c=o.p,N=o.y;auto in=[b](V d){return V{dot(d,b.x),dot(d,b.y),dot(d,b.z)};};
 o.p=o.pt({0,3.15f,0});const float h=dot(a.b.p-o.p,N),k=smooth(.15f,3.2f,h);l.flight=smooth(5,10,h);for(float&v:g.lift)v=.8f*k;const bool wood=q.comb<0;
 if(!wood)g.solid=[b,in,c,N](V p,V&n){n=in(N);return dot(b.pt(p)-c,N);};
 g.foot=[=](V f,V&p,V&n){V w=o.pt(f),m=N;if(wood){float y=wild::lip(w.x,w.z);if(y<-9)return false;w.y=y;m=wild::lipNormal(w.x,w.z);}V t=b.pt(heldUp(f));const float e=dot(t-c,N)-.5f;t+=N*(.5f*(std::sqrt(e*e+.6f)-e));p=in(mix(w,t,k)-b.p);n=in(norm(mix(m,b.y,k)));return true;};return l;}
// Slow drifting flights that never start or stop, so none can pop. gaze 0 = looks where she flies, 1 = faces the comb while she slides past, as young bees learning home do.
struct Loop{int day;V c,r;float w,phase,gaze;int seed;};
constexpr Loop LOOPS[]={{0,{128,46,42},{46,18,26},1.25f,.4f,.7f,60},{0,{-150,64,60},{52,22,24},1.05f,2.2f,.6f,61},{0,{290,170,-40},{70,46,60},.80f,1.0f,.2f,62},{0,{430,250,-420},{190,50,120},.55f,3.0f,0,63},{0,{-330,150,-330},{120,44,90},.60f,5.1f,0,64},{0,{150,90,-460},{210,40,110},.50f,.9f,0,65},
 {1,{104,42,20},{34,14,18},1.20f,.9f,.7f,66},{1,{-112,40,26},{36,15,18},1.05f,3.6f,.7f,67},{1,{275,150,-60},{70,40,60},.80f,2.0f,.2f,68},{1,{330,210,-420},{190,46,110},.55f,.4f,0,69},{1,{-210,92,-380},{120,34,90},.60f,4.0f,0,70},{1,{60,70,-520},{220,34,110},.45f,2.6f,0,74}};
V loopAt(const Loop&q,float f){float a=q.w*f+q.phase;return q.c+V{q.r.x*std::sin(a)+.18f*q.r.x*std::sin(2.7f*a+q.seed),q.r.y*std::sin(1.63f*a+q.seed)+.2f*q.r.y*std::sin(4.1f*a),q.r.z*std::cos(a)+.2f*q.r.z*std::sin(2.2f*a+1)};}
void colony(Scene&s,int shot,float film){
 const int day=shot==9;const float since=film-DAY[day];
 for(const Worker&w:workers(day)){float m=w.pace*since;Basis b;if(!wild::face(w.comb,w.x+std::sin(w.heading)*m,w.y+std::cos(w.heading)*m,w.heading,b))continue;b.p=b.pt({0,3.15f,0});int l=detail(s.cam,b.p);if(l<0)continue;
  Actor a=neighbour(b.p,0,film,w.seed,l);a.b=b;a.walk=w.pace>0;a.gait=m/4.8f;if(w.fan){a.deploy=1;a.stroke=.55f;a.beats=170*double(film);a.abdomen=.16f;}insect(s,a);}
 auto perch=[&](float x,float z,float yaw,int seed,float walked=0,const Actor*as=nullptr){Basis g=wild::foot(x,z,yaw);Actor a=as?*as:neighbour(g.pt({0,3.15f,0}),yaw,film,seed,1);if(!as)a.b=facing(a.b.p,g.z,g.y);if(walked!=0){a.walk=1;a.gait=walked/4.8f;}a.lod=std::max(0,detail(s.cam,a.b.p));if(detail(s.cam,a.b.p)<0)return;   // on the round twig: every foot finds the bark
  const Basis b=a.b;shell(s,a);optics(s,a);legsOn(s,a,[b](V f,V&p,V&n){V q=b.pt(f);float y=wild::lip(q.x,q.z);if(y<b.p.y-9)return false;V u=wild::lipNormal(q.x,q.z);q.y=y;V d=q-b.p;p={dot(d,b.x),dot(d,b.y),dot(d,b.z)};n={dot(u,b.x),dot(u,b.y),dot(u,b.z)};return true;});wings(s,a);};
 if(day)perch(-37,34,1.30f,41);
 {                                                                       // one crosses the limb on foot, from side to side, just behind the landing place
  const Crossing&c=CROSS[day];float m=c.pace*(film-c.film),x=c.x+(c.yaw>0?m:-m);if(std::fabs(x)<74)perch(x,c.z,c.yaw,c.seed,m);}
 for(const Arrival&q:ARRIVE)if(q.day==day){                              // some come in and settle, on the limb and on the comb
  bool there=false;Actor a=arrival(q,film,there);if(film<q.t0)continue;int l=detail(s.cam,a.b.p);if(l<0)continue;a.lod=l;LegGround g;const Actor L=settling(a,q,g);shell(s,a);optics(s,a);legsOver(s,L,g);wings(s,a);}
 for(const Loop&q:LOOPS)if(q.day==day){V p=loopAt(q,film);int l=detail(s.cam,p);if(l<0)continue;
  V v=loopAt(q,film+.05f)-loopAt(q,film-.05f),acc=(loopAt(q,film+.12f)+loopAt(q,film-.12f)-p*2)/.0144f;v=v*10.f;V fw=norm(v+(V{0,170,-60}-p)*(q.gaze*.4f));float yaw=std::atan2(fw.x,fw.z);V left{std::cos(yaw),0,-std::sin(yaw)};
  Actor a=neighbour(p,0,film,q.seed,l);a.b=rolled(facing(p,heading(yaw,.38f)),-.5f*std::tanh(dot(acc,left)/900));a.flight=a.deploy=1;a.pitch=-.3f;a.beats=cue::WINGBEAT*double(film)+q.seed;a.load=q.seed%3==1;insect(s,a);}
}
// Stems she shoulders past. They stand inside the corridor the meadow leaves empty, lean aside as the lens arrives, then spring back.
struct Brush{float T;int side,kind;float off;};                          // T = path seconds, off = mm from the lens line as it passes
constexpr Brush OUTB[]={{5.45f,1,0,19},{5.80f,-1,1,17},{6.15f,1,1,21},{6.55f,-1,0,15},{6.95f,1,0,18},{7.30f,-1,1,20},{11.75f,1,0,17},{12.10f,-1,1,19},{12.5f,1,1,22},{12.95f,-1,0,20}},
 HOMEB[]={{.55f,-1,1,18},{.95f,1,0,16},{1.40f,-1,0,20},{1.80f,1,1,17},{2.25f,-1,1,19},{2.70f,1,0,18},{3.15f,-1,0,22}};
void brush(Scene&s,int shot,float T){
 const Brush*b=shot==9?HOMEB:OUTB;int n=shot==9?int(std::size(HOMEB)):int(std::size(OUTB));V sh=yard::shift(shot);
 for(int i=0;i<n;i++){const Brush&q=b[i];V p=path(shot,q.T);if((p.z>yard::WATER_Z0-30&&p.z<yard::WATER_Z1+30)||std::fabs(q.T-T)>3.5f)continue;
  V v=norm(path(shot,q.T+.02f)-path(shot,q.T-.02f)),l=norm(V{v.z,0,-v.x})*float(q.side);float e=T-q.T,push=e<0?smooth(-.16f,0,e):std::exp(-2.6f*e)*std::cos(10.5f*e);
  float up=p.y-yard::GROUND,top=up+26+34*rnd(i,q.kind,shot);V root{p.x+l.x*(q.off+10),yard::GROUND,p.z+l.z*(q.off+10)},w=yard::wind(root,(shot==9?56.f:24.f)+T);root=root-sh;
  auto at=[&](float h,float a){float k=h/up,arch=a*k*k*k;return root+V{0,h-.05f*a*k*k,0}+l*(-10*k*k+7.5f*push*k*k)+(V{v.x,0,v.z}*(6*push)+w*4.5f)*(k*k)+V{v.x,0,v.z}*arch;};
  V g=mix(V{.085f,.190f,.030f},V{.165f,.225f,.050f},rnd(i,7,shot));
  auto ribbon=[&](float H,float a,float wd,float sx){                    // a real blade: keeled, ribbed, toothed and hairy, edges rolling in, twisting as it rises, tip drying to straw.
   // Leaf space rides in the normals, so the shader adds ribs, fine veins, spots and age
   const int N=128,C=16;const uint32_t id=hash(uint32_t(i*977+int(H*8)+shot*131));const float leaf=.42f+1+8*float(id&255);std::vector<V> P(size_t(N+1)*(C+1)),Q(P.size());float twist=(.5f+.9f*rnd(i,int(H),3))*(sx<0?-1:1);
   for(int j=0;j<=N;j++){float f=float(j)/N,h=H*f;V c=at(h,a)+V{v.x,0,v.z}*(sx*(1-.6f*f)),t=norm(at(h+1,a)-at(h-1,a)),x=norm(cross(t,l)),m=norm(cross(x,t));float w0=twist*f*f*1.6f+.16f*std::sin(f*8+float(id>>9&7))*f;V X=x*std::cos(w0)+m*std::sin(w0),M=m*std::cos(w0)-x*std::sin(w0);
    float r=wd*std::pow(std::max(0.f,1-f),.75f)*(.62f+.38f*smooth(0,.25f,f))+.012f;r*=1+.07f*(rnd(i,j/3,int(H))-.5f)*(1-f);for(int k=0;k<=C;k++){float u=2.f*k/C-1,vein=.022f*wd*std::cos(u*PI*4);P[size_t(j)*(C+1)+k]=c+X*(u*r*(1-.10f*u*u))+M*(r*(.30f*std::fabs(u)-.10f*u*u)+vein*(1-f)+.10f*r*std::sin(f*23+u*2+i));}}
   for(int j=0;j<=N;j++)for(int k=0;k<=C;k++){V A=P[size_t(std::min(j+1,N))*(C+1)+k]-P[size_t(std::max(j-1,0))*(C+1)+k],B=P[size_t(j)*(C+1)+std::min(k+1,C)]-P[size_t(j)*(C+1)+std::max(k-1,0)];V n=cross(A,B);float z=len(n);Q[size_t(j)*(C+1)+k]=(z>1e-12f?n/z:V{0,1,0})*(2+float(1+int(509.f*k/C+.5f)+512*int(511.f*j/N+.5f))/262144.f);}
   for(int j=0;j<N;j++)for(int k=0;k<C;k++){float f=(j+.5f)/N,u=std::fabs(2*(k+.5f)/C-1);size_t A=size_t(j)*(C+1)+k,B=A+C+1;V col=g*((u<.12f?1.14f:1)*(.80f+.35f*f)*(.95f+.10f*rnd(i,j/9,k)));col=mix(col,V{.36f,.27f,.115f},.85f*smooth(.90f,1,f)+.30f*smooth(.80f,1,u)*f);Mat z{col,.40f,LEAF,.045f,leaf};
    s.tris.push_back({P[A],P[A+1],P[B+1],Q[A],Q[A+1],Q[B+1],z});s.tris.push_back({P[A],P[B+1],P[B],Q[A],Q[B+1],Q[B],z});}
   // where the lens goes by: forward-pointing teeth along both rims, short hairs on the upper face
   auto on=[&](float f,float u){float y=f*N,x=(u+1)*.5f*C;int b=std::min(N-1,int(y)),c=std::min(C-1,int(x));y-=b;x-=c;size_t A=size_t(b)*(C+1)+c;return mix(mix(P[A],P[A+1],x),mix(P[A+C+1],P[A+C+2],x),y);};
   const float f0=sat((up-90)/H),f1=std::min(.97f,(up+80)/H);const Mat tooth{mix(g,V{.42f,.40f,.22f},.45f),.45f,LEAF,.045f,.5f},down{{.42f,.44f,.30f},.4f,LEAF,.045f,.5f};
   for(int m=0,n=f1>f0?int((f1-f0)*H/.8f):0;m<n;m++)for(int d=-1;d<=1;d+=2){float f=f0+(f1-f0)*(m+.7f*rnd(i,m,d+5,int(H)))/n;V o=on(f,float(d)),t=norm(on(f+.004f,float(d))-o),x=norm(o-on(f,d*.8f)),e=o+(t*.78f+x*.42f)*(.20f+.16f*rnd(i,m,d+9));s.strands.push_back({o-t*.10f,o+x*.05f,mix(o,e,.6f)+x*.02f,e,.040f,.006f,tooth});}
   for(int m=0,n=f1>f0?520:0;m<n;m++){float f=f0+(f1-f0)*rnd(i,m,21,int(H)),u=1.84f*rnd(i,m,22,int(H))-.92f;V o=on(f,u),t=norm(on(f+.004f,u)-o),x=norm(on(f,u+.05f)-o),k=cross(x,t)*(rnd(i,m,23)<.75f?-1.f:1.f),e=o+(k*.75f+t*.55f)*(.22f+.30f*rnd(i,m,24));s.strands.push_back({o,o+k*.08f,mix(o,e,.6f)+k*.03f,e,.0085f,.003f,down});}};
  if(q.kind==0){ribbon(top,14,1.75f,0);ribbon(top*.86f,-22,1.45f,9);ribbon(top*.72f,30,1.30f,-8);}
  else{Mat st{{.21f,.235f,.075f},.5f,LEAF,.045f,.25f};for(int j=0;j<14;j++){float h0=top*j/14.f,h1=top*(j+1)/14.f;V a=at(h0,9),d=at(h1,9);s.strands.push_back({a,mix(a,d,1/3.f),mix(a,d,2/3.f),d,.62f-.02f*j,.62f-.02f*(j+1),st});
    if(j==5||j==9){V c=norm(d-a);s.strands.push_back({a-c*.9f,a-c*.3f,a+c*.3f,a+c*.9f,.80f-.02f*j,.70f-.02f*j,{{.115f,.105f,.045f},.55f,LEAF,.045f,.1f}});}}   // joints
   for(int j=0;j<150;j++){float f=(j+.5f)/150,h=top-34+38*f,an=j*2.399963f,r=2.3f*std::sqrt(std::max(0.f,std::sin(PI*(.06f+.88f*f))));V c=at(h,9),o=norm(V{std::cos(an),.55f,std::sin(an)}),d=c+o*r;Mat m{mix(V{.30f,.26f,.105f},V{.24f,.17f,.095f},rnd(i,j)),.6f,LEAF,.04f,.3f};   // timothy head: overlapping spikelets with short awns
    s.strands.push_back({c+o*(r*.25f),c+o*(r*.6f),d,d+V{0,.9f,0},.42f,.10f,m});s.strands.push_back({d,d+V{0,.4f,0}+o*.3f,d+V{0,.8f,0}+o*.5f,d+V{0,1.5f,0}+o*.6f,.05f,.012f,m});}
   ribbon(top*.62f,26,1.4f,3);}}}
// The sun does the comb: from the side and a little in front, it skims the face, so rims, capped honey and thin edges catch it.
// Under the leaves the near bees get what a film crew would give them: a soft pale fill from the lens side and a warm rim from the sun's side, seen only as
// light. Both are small and close, so they fall to a few hundredths beyond 150 mm and leave the forest and the comb as they are.
// `gain` = light arriving at `to`, in the units of sunRGB.
void softbox(Scene&s,V at,V to,float size,V tint,float gain){
 if(gain<.002f)return;V n=norm(to-at),x=norm(cross(V{0,1,0},n))*(size*.5f),y=norm(cross(n,x))*(size*.5f),d=to-at;Mat m{tint*(gain*PI*dot(d,d)/(size*size)),1,LIGHT,0,2};s.tri(at-x-y,at+x-y,at+x+y,m);s.tri(at-x-y,at+x+y,at-x+y,m);}
void rig(Scene&s,int shot,float film){
 if(shot==3){float k=ramp(21.55f,22.9f,film);V p=hero3P(film)+V{0,-.5f,-1};V see=norm(p-s.cam.eye),side=norm(cross(see,V{0,1,0}));      // on from f1295, full by f1374
  softbox(s,p-see*46.f-side*26.f+V{0,24,0},p,46,{1,.93f,.82f},.95f*k);softbox(s,p+V{38,24,-30},p,34,{1,.82f,.56f},3.6f*k);}
 if(shot==9){float k=ramp(62.5f,63.5f,film);const V p{8,3.4f,26};                                                                      // for the one who crosses in front of her at home
  softbox(s,{-26,36,60},p,40,{1,.88f,.72f},.95f*k);softbox(s,{-30,27,0},p,26,{1,.76f,.46f},3.f*k);}
 if(shot==9){                                                                                                                        // evening light over the tall grass, on the comb front and among the ferns behind it; gone before she lands
  const float off=1-ramp(61.9f,63,film);softbox(s,{-600,1000,1300},{-200,-250,1200},1600,{1,.86f,.64f},.55f*off);softbox(s,{-760,700,1150},{0,170,-20},1000,{1,.84f,.58f},.70f*ramp(58,59.8f,film)*off);softbox(s,{-200,1500,-700},{150,-280,-1900},1500,{1,.90f,.72f},.42f*off);}
 if(shot==4)softbox(s,{-200,1500,-700},{150,-280,-1900},1500,{.93f,1,.90f},.45f);                                                       // sky through the crowns, on ferns and trunks behind the comb
 if(shot==4)softbox(s,{-40,330,430},{0,70,0},300,{1,.93f,.80f},.45f);                                                                 // a gap in the leaves above the lens: lifts limb, leaves and moss in the foreground
}
void mist(Lighting&l,V tint,float m){l.fog=1/lerp(1/90000.f,1/28000.f,m);l.fogColor=mix(l.fogColor,tint,m);l.rays=lerp(1,.5f,m);}
void light(Scene&s,int shot,float film){
 // Forest light: warm sun through the canopy, cool shade. With the comb in the wide picture the air is misty, lit by the sky between the crowns: nothing at arm's
 // length, a quarter at 8 m, so each trunk stands off the one behind it. Over the pond and beside the resting bees it is thin and dark, and glows only where the sun
 // reaches it, so shafts read and the sky does not wash out.
 Lighting&l=s.light;l.sun=yard::sun(shot);l.sunRadius=.012f;l.blown={0,0,0};l.drift=shot==4||shot==5||shot==9?1.5f:0;l.driftY=yard::GROUND-yard::shift(shot).y;l.driftH=260; // a thread of mist at soil level
 l.fog=90000;l.rays=1;l.fogColor={.05f,.07f,.05f};l.exposure=1;
 if(shot<=5){l.sunRGB={4.8f,3.7f,2.4f};l.horizon={.82f,.92f,.95f};l.zenith={.29f,.49f,.84f};l.exposure=1+.22f*ramp(21.6f,23.4f,film)+.13f*ramp(25.6f,28.4f,film)-.17f*ramp(35.5f,38.6f,film);
  if(shot==4)mist(l,V{.150f,.200f,.185f},1-ramp(26.9f,28.8f,film));}   // her eye opens up as she turns from the sunlit limb into the trees
 else if(shot==6){l.sunRGB={3.7f,3.05f,2.2f};l.sunRadius=.0065f;l.horizon={.55f,.66f,.82f};l.zenith={.10f,.24f,.58f};l.fog=80000;l.rays=.15f;l.fogColor={-1,-1,-1};l.exposure=.92f;}   // the same as blossom.cpp, shots 7 and 8
 else{l.sunRGB={5.0f,3.3f,1.7f};l.horizon={.98f,.79f,.60f};l.zenith={.27f,.39f,.65f};l.exposure=1.50f-.12f*ramp(59.5f,61.5f,film)-.28f*ramp(61.7f,63.1f,film);
  mist(l,V{.215f,.175f,.120f},1-ramp(61.9f,63.1f,film));}
}
} // namespace
Cam povLens(int shot,float sec){Scene s;pov(s,shot,sec);return s.cam;}

#if __has_include("meadow.hpp")
void fieldClear(int shot,std::vector<meadow::Clear>&out){              // scene coordinates, 6 mm apart
 V sh=yard::shift(shot);auto run=[&](float a,float b,float r,const std::function<V(float)>&f){V last=f(a);out.push_back({last,r});for(float t=a;t<=b;t+=1/480.f){V p=f(t);if(len(p-last)>=6){out.push_back({p,r});last=p;}}out.push_back({f(b),r});};
 auto sight=[&](float a,float b,float r,const std::function<V(float)>&from,const std::function<V(float)>&to){for(float t=a;t<=b;t+=.125f){V p=from(t),d=to(t)-p;int n=1+int(len(d)/7);for(int i=0;i<=n;i++)out.push_back({p+d*(float(i)/n),r});}};
 if(shot==4||shot==5){run(0,15.2f,yard::KEEP,[&](float T){return path(4,T)-sh;});sight(12.6f,15,26,[&](float T){return path(4,T)-sh;},[&](float){return yard::FLOWER+V{0,8,0}-sh;});}                        // both shots clear the whole flight, so the same plants stand on both sides of the cut
 else if(shot==9)run(0,8,yard::KEEP,[&](float T){return path(9,T);});
 else if(shot==3){run(18,24,16,[](float f){return hero3P(f);});run(18,24,14,[](float f){return cam3(f).eye;});sight(18,24,12,[](float f){return cam3(f).eye;},[](float f){return hero3P(f);});}
 else if(shot==6){run(39,45,16,[](float f){return hero6P(f);});run(39,45,14,[](float f){return cam6(f).eye;});sight(39,45,14,[](float f){return cam6(f).eye;},[](float f){return hero6P(f);});}
}
#endif

// Shot 6 legs, exactly as drawn: free in the air, then solved against the same flower that is in the picture.
LegGround ground6(const Actor&a,float film){LegGround g;if(film>=APPROACH)g=bloomGround(heroBloom(film),a);g.clock=film;return g;}
void hero6Legs(Scene&s,const Actor&a,float film){legsOver(s,a,ground6(a,film));}
std::array<LegPose,6> hero6Pose(const Actor&a,float film){return legPose(a,ground6(a,film));}
void field(Scene&s,const Time&t){
 const int shot=t.shot;const float film=START[std::min(std::max(shot,0),9)]+t.sec;const V sh=yard::shift(shot),centre=yard::FLOWER-sh;
 skyGarden(s,t,centre,yard::GROUND-sh.y);light(s,shot,film);
 const bool home=shot==3||shot==4||shot==9;if(home&&wildwood)wildwood(s,shot,film);
 if(shot!=9){Bloom f=heroBloom(film);f.c=centre;f.lod=shot==6?0:shot==5&&t.sec>7?1:2;if(shot!=3)daisy(s,f);}
 if(shot==3){Actor a=hero3(film);s.cam=cam3(film);Basis h=head(a);V e=h.pt({-1.45f,.25f,.35f});s.cam.focus=dot(mix(e,a.b.p,.35f*ramp(20.4f,21.6f,film))-s.cam.eye,norm(s.cam.aim-s.cam.eye));{LegGround g;const Actor l=pushing(a,film,g);shell(s,a);optics(s,a);legsOver(s,l,g);wings(s,a);}colony(s,shot,film);rig(s,shot,film);motes(s,s.cam.eye,{0,0,0},film,150,26,.10f);}
 else if(shot==6){Actor a=hero6(film);s.cam=cam6(film);V e=mix(head(a).p,a.b.p,.4f);s.cam.focus=dot(e-s.cam.eye,norm(s.cam.aim-s.cam.eye));
  shell(s,a);optics(s,a);hero6Legs(s,a,film);wings(s,a);
  motes(s,s.cam.eye,{0,0,0},film,190,30,.11f);}
 else{Actor a=pov(s,shot,t.sec);insect(s,a);if(home){colony(s,shot,film);rig(s,shot,film);}V e=s.cam.eye;brush(s,shot,shot==5?t.sec+5:t.sec);
  // her gaze on the comb is a camera's: focus on the wax, iris at 3/1000 of that distance, so the far wood melts and comb, limb and near leaves hold. Closed again among the grass.
  const float T=t.sec;float d=shot==4?lerp(len(V{lerp(e.x*.30f,4,ramp(.6f,2.4f,T)),lerp(58,176,ramp(.2f,2.5f,T)),-22}-e),420,ramp(cue::BANK4A-24,cue::BANK4B-24,t.sec)):shot==5?lerp(420,focusTo(centre-e),ramp(6.5f,9,t.sec)):lerp(420,std::max(24.f,e.z+22),ramp(2.6f,4.4f,t.sec));s.cam.focus=d;
  const float wide=shot==4?1-ramp(3.1f,4.85f,T):shot==9?ramp(3.3f,4.4f,T)*(1-ramp(5.35f,5.88f,T)):0;s.cam.aperture=lerp(.022f,std::min(1.6f,.003f*d),wide);
  motes(s,e+sh,sh,film,420,62,.24f);}
}
}
