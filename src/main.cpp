// The Life of a Bee | offline photography. Scene construction runs one exposure ahead
// of OptiX. Every exposure can be rendered in isolation with the same frame id.
#include "bee.hpp"
#include <cstdio>
#include <cstring>
#include <ctime>
#include <vector>
#include <string>
#include <sstream>
#include <chrono>
#include <thread>
#include <condition_variable>
#include <mutex>
#include <stdexcept>
#include <filesystem>
#include <omp.h>
namespace fs=std::filesystem;
namespace snow {
void renderMoment(const Scene&,const Frame&,int,int,int,int,int,const std::string&);
void renderShutter(const Scene&,const Frame&,const Cam&,const Cam&,int,int,int,const std::string&);
}
namespace bee {
using namespace snow;
Cam povLens(int shot,float sec);
constexpr int FPS=60, COUNT=78*FPS;
constexpr int edges[]={0,6,12,18,24,29,39,45,50,56,64,69,74,78};
const char *cuts[]={"cell","first meal","corridor","wings","orientation","meadow","approach","pollen","drink","return","giving","dusk","dawn"};
static_assert(sizeof(cuts)/sizeof(cuts[0])==13);
static int envint(const char* k,int v){const char* s=std::getenv(k);return s?std::atoi(s):v;}
double wall(){using namespace std::chrono;return duration<double>(steady_clock::now().time_since_epoch()).count();}
void insect(Scene&s,const Actor&a){
 if(!a.pov) shell(s,a);
 optics(s,a);
 legs(s,a);
 if(!a.pov) wings(s,a);
}
Time timeAt(int frame){
 if(frame>=COUNT)return {frame,13,(frame-COUNT)/60.f,(frame-COUNT)/360.f,(frame-COUNT)/60.f,6.f};
 int k=0;while(frame>=FPS*edges[k+1])++k;
 float sec=(frame-FPS*edges[k])/float(FPS),dur=edges[k+1]-edges[k];
 return {frame,k,frame/float(FPS),sec/dur,sec,dur};
}
void scout(Scene&s,const Time&t){
 Actor a; a.t=t.sec;a.lod=envint("BEE_LOD",0); a.seed=1;
 int test=t.frame-COUNT;float th=(test%360)*.01745329252f;
 V goal={0,.02f,-.75f};
 s.cam.eye={18*std::sin(th),4.2f,18*std::cos(th)};
 s.cam.aim=goal; s.cam.vfov=30;s.cam.aperture=.065f;
 if(test>=360&&test<450) {s.cam.aim={.83f,.2f,3.7f}; s.cam.eye={5.5f,1.25f,7.9f};s.cam.vfov=27;s.cam.aperture=.028f;a.sip=.85f;}
 if(test>=450&&test<600) {s.cam.aim={0,0,0};s.cam.eye={4,23,6}; s.cam.vfov=44;s.cam.aperture=.02f;a.deploy=1;a.flight=1;a.speed=.008f;a.beats=(test-450)*.075;a.load=.70f;}
 if(test>=600&&test<720){a.pov=true;s.cam.eye={0,.54f,4};s.cam.aim={0,.32f,20};s.cam.vfov=68;s.cam.aperture=.001f;}
 if(test>=720){a.flight=1;a.deploy=1;a.speed=1;a.beats=test*.11;s.cam.eye={12,6,15};s.cam.aim={0,0,0};s.cam.vfov=43;s.cam.aperture=.03f;}
 s.light.sun=norm(V{.68f,.71f,-.5f});s.light.sunRGB={2.5f,2.18f,1.65f};s.light.sunRadius=.13f;
 s.light.horizon={.56f,.66f,.56f};s.light.zenith={.35f,.48f,.74f}; s.light.fog=1.e5f;s.light.exposure=1.f;
 s.ball({0,-2503.15f,0},2500,Mat{{.18f,.23f,.055f},.64f,LEAF,.03f});
 insect(s,a);
}
void fill(Scene&s,const Time&t){
 s.tris.clear();s.balls.clear();s.strands.clear();s.meshes.clear();s.fixed.clear();
 s.light=Lighting{};s.cam=Cam{};
 if(t.shot==13)scout(s,t);
 else if(t.shot<3||t.shot>=10)hive(s,t);
 else if(t.shot==7||t.shot==8)blossom(s,t);
 else field(s,t);
 if(!std::isfinite(len(s.cam.eye)+len(s.cam.aim)+len(s.cam.up)+s.cam.vfov+s.cam.aperture+s.cam.focus+s.light.exposure)||
  len(cross(s.cam.aim-s.cam.eye,s.cam.up))<.00001f || s.cam.vfov<1||s.cam.vfov>160||s.light.exposure<=0)
    throw std::runtime_error("invalid calibrated camera");
 if(s.tris.size()+fixedTris(s)+s.strands.size()+s.balls.size()==0)throw std::runtime_error("empty exposure");
 if(envint("BEE_CHECK",0)){
   int errors=0;
   auto ok=[](V q){return std::isfinite(q.x+q.y+q.z);};
   auto tri=[&](const auto& ts,const char* name){for(auto&q:ts)if(!(ok(q.a)&&ok(q.b)&&ok(q.c)&&ok(q.na)&&ok(q.nb)&&ok(q.nc)&&ok(q.mat.color))){
     if(++errors<=3)std::fprintf(stderr,"bad %d %s #%zu kind %d: pos %g %g %g n %g %g %g rgb %g %g %g\n",t.frame,name,size_t(&q-ts.data()),q.mat.kind,q.a.x,q.a.y,q.a.z,q.na.x,q.na.y,q.na.z,q.mat.color.x,q.mat.color.y,q.mat.color.z);
   }};
   tri(s.tris,"moving");for(const auto& p:s.fixed)tri(p->tris,"fixed");
   for(auto&q:s.balls)if(!(ok(q.p)&&ok(q.mat.color)))++errors;
   for(auto&q:s.strands)if(!(ok(q.p0)&&ok(q.p1)&&ok(q.p2)&&ok(q.p3)&&ok(q.mat.color)))++errors;
   if(errors)throw std::runtime_error("nonfinite geometry: "+std::to_string(errors)+" primitives, frame "+std::to_string(t.frame));
 }
}
struct Moment {Time t;int k,n;bool continuous;};
struct Slot {Scene scene; Time t{}; double prep=0;bool ready=false;};
int run(int argc,char**argv){
 if(argc==2&&std::string(argv[1])=="list"){
  for(int i=0;i<13;++i) std::printf("%d %d %d %s\n",i,edges[i]*60,edges[i+1]*60-1,cuts[i]);
  return 0;
 }
 if(argc!=6)throw std::runtime_error("usage: honey width height spp outdir frame,frame,... or lo:hi (inclusive)");
 int w=std::stoi(argv[1]),h=std::stoi(argv[2]),spp=std::stoi(argv[3]);
 if(w<16||h<16||w>8192||h>8192||spp<1)throw std::runtime_error("invalid render resolution or samples");
 fs::path dir(argv[4]);fs::create_directories(dir);
 std::vector<int> idx;std::istringstream range(argv[5]);std::string word;
 while(std::getline(range,word,',')){int i=std::stoi(word);auto p=word.find(':');int j=p==std::string::npos?i:std::stoi(word.substr(p+1));
   if(i<0||j<i||j>COUNT+1440)throw std::runtime_error("invalid selection");for(int k=i;k<=j;k++)idx.push_back(k);}
 // Integrate camera motion at every path sample on open flights. Near the
 // ledge, take full scene samples instead, so the guard bees and forelegs
 // are literally present at their shutter-time positions. The 4→5 change
 // of origin is a rebase, not a cut in the camera move.
 std::vector<Moment> sequence;
 const bool glide=envint("BEE_GLIDE",0)>0;
 const float shutter=.01f*std::clamp(envint("BEE_OPEN",36),1,100)/FPS;
 if(glide) setenv("BEE_LENS_NEAR","5.8",0);
 for(int id:idx){
   Time t=timeAt(id); bool run=t.shot==4||t.shot==5||t.shot==9;
   bool continuous=glide&&run&&(t.shot!=9||t.t<62.f);
   int n=run&&!continuous?std::clamp(envint("BEE_SHUTTER",1),1,std::min(spp,16)):1;
   for(int k=0;k<n;++k){
    float dt=((k+.5f)/n-.5f)*shutter;
    dt=std::clamp(dt,-t.sec,std::max(0.f,t.len-t.sec-.00001f));
    Time sample=t;sample.t+=dt;sample.sec+=dt;sample.u=sample.sec/t.len;
    sequence.push_back({sample,k,n,continuous});
   }
 }
 std::mutex lock;std::condition_variable cv;Slot q[2];std::exception_ptr fail;
 std::thread producer([&]{
   try{
    omp_set_num_threads(envint("BEE_BUILD_THREADS",6));
    for(size_t i=0;i<sequence.size();++i){
      Slot& v=q[i%2];
      {std::unique_lock<std::mutex> l(lock);cv.wait(l,[&]{return !v.ready||fail;});if(fail)return;}
      v.t=sequence[i].t;double t0=wall();fill(v.scene,v.t);v.prep=wall()-t0;
      {std::lock_guard<std::mutex> l(lock);v.ready=true;}cv.notify_all();
    }
   }catch(...){std::lock_guard<std::mutex> l(lock);fail=std::current_exception();cv.notify_all();}
 });
 try{
   omp_set_num_threads(envint("BEE_RENDER_THREADS",8));
   for(size_t i=0;i<sequence.size();++i){
    Slot& v=q[i%2];{std::unique_lock<std::mutex> l(lock);cv.wait(l,[&]{return v.ready||fail;});if(fail)break;}
    const Time&t=v.t;Scene&s=v.scene;const Cam& c=s.cam;
    std::fprintf(stderr,"shoot %05d shot %d t %.4f | prepare %.3fs | %zu static %zu tris %zu hairs %zu balls | eye %.4f %.4f %.4f aim %.4f %.4f %.4f vfov %.2f focus %.4f iris %.5f exp %.3f\n",t.frame,t.shot,t.t,v.prep,fixedTris(s),s.tris.size(),s.strands.size(),s.balls.size(),c.eye.x,c.eye.y,c.eye.z,c.aim.x,c.aim.y,c.aim.z,c.vfov,c.focus,c.aperture,s.light.exposure);
    Frame f;f.t=t.t;f.index=t.frame;f.shot=t.shot==13?"inspection":cuts[t.shot];f.dt=1.f/60;
    char name[40];std::snprintf(name,sizeof(name),"f_%05d.ppm",t.frame);std::string file=(dir/name).string();
    if(!envint("BEE_DRY",0)){
     const Moment& m=sequence[i];
     if(m.continuous){
       Cam a=povLens(t.shot,t.sec-shutter*.5f),b=povLens(t.shot,t.sec+shutter*.5f);
       if(len((a.eye+b.eye)*.5f-c.eye)>.1f||dot(norm(b.aim-b.eye),norm(c.aim-c.eye))<.994f)
         throw std::runtime_error("discontinuous lens path at "+std::to_string(t.frame));
       renderShutter(s,f,a,b,w,h,spp,file+".part");
     }else renderMoment(s,f,m.k,m.n,w,h,spp,file+".part");
     if(m.k+1==m.n){
      if(fs::file_size(file+".part")<size_t(w)*h*3)throw std::runtime_error("output truncated");
      fs::rename(file+".part",file);
     }
    }
    {std::lock_guard<std::mutex> l(lock);v.ready=false;}cv.notify_all();
   }
 }catch(...){std::lock_guard<std::mutex> l(lock);fail=std::current_exception();cv.notify_all();}
 producer.join();if(fail)std::rethrow_exception(fail);return 0;
}
}
int main(int argc,char**argv){try{return bee::run(argc,argv);}catch(const std::exception&e){std::fprintf(stderr,"Stopped: %s\n",e.what());return 1;}}
