// CPU audit of the landing: the triangles the film really draws, not the joint targets.
// It runs bee::field / bee::blossom for a film second, intercepts legs(), legsOn(), legsOver(), shell(), optics(), daisy() at link time
// (see probe_contact.sh) and tests the emitted leg mesh against the emitted petal mesh. No renderer, meadow or GPU.
//   probe_contact land A B FPS out.csv     legs, body and flower over film seconds A..B; exit 1 if a gate fails
//   probe_contact hits T                   where every leg meets a petal at film second T
//   probe_contact sip  A B FPS             tongue against the drop it drinks
//   probe_contact florets A B FPS          how far exposed floret tips jump between neighbouring moments
// "Depth" is measured along the flower's normal, from the topmost petal (or floret) over a leg vertex down to that vertex.
#include "blossom.hpp"
#include "optics.hpp"
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
using namespace bee;

// ---------------------------------------------------------------- interception
struct Range{size_t a=0,b=0;};
struct Capture{
 bool legs=false,flower=false,mouth=false,onSurface=false;Range leg,body,face;Actor actor;Bloom bloom;std::array<LegPose,6> pose;
}cap;
static bool wantBody=true;
struct Bald{std::vector<Strand>&h;size_t n;Bald(Scene&s):h(s.strands),n(h.size()){}~Bald(){h.erase(h.begin()+n,h.end());}}; // drops hair a part adds; heroInsect indexes the list, so earlier entries stay
#define REAL(name,...) void real_##name(__VA_ARGS__) asm("__real_" SYM_##name)
#define WRAP(name,...) void wrap_##name(__VA_ARGS__) asm("__wrap_" SYM_##name);void wrap_##name(__VA_ARGS__)
REAL(legs,Scene&,const Actor&);REAL(legsOn,Scene&,const Actor&,const FootSurface&);REAL(shell,Scene&,const Actor&);REAL(optics,Scene&,const Actor&);REAL(daisy,Scene&,const Bloom&);
WRAP(legs,Scene&s,const Actor&a){Bald bald(s);cap.leg.a=s.tris.size();real_legs(s,a);cap.leg.b=s.tris.size();cap.actor=a;cap.pose=legPose(a);cap.legs=true;cap.onSurface=false;}
WRAP(legsOn,Scene&s,const Actor&a,const FootSurface&f){Bald bald(s);cap.leg.a=s.tris.size();real_legsOn(s,a,f);cap.leg.b=s.tris.size();cap.actor=a;cap.pose=legPose(a,&f);cap.legs=true;cap.onSurface=true;}
#ifdef SYM_legsOver                                          // newer trees: legs solved clear of the drawn petals
REAL(legsOver,Scene&,const Actor&,const LegGround&);
WRAP(legsOver,Scene&s,const Actor&a,const LegGround&g){Bald bald(s);cap.leg.a=s.tris.size();real_legsOver(s,a,g);cap.leg.b=s.tris.size();cap.actor=a;cap.pose=legPose(a,g);cap.legs=true;cap.onSurface=bool(g.foot);}
#endif
WRAP(shell,Scene&s,const Actor&a){Bald bald(s);cap.body.a=s.tris.size();if(wantBody)real_shell(s,a);cap.body.b=s.tris.size();}
WRAP(optics,Scene&s,const Actor&a){Bald bald(s);cap.face.a=s.tris.size();real_optics(s,a);cap.face.b=s.tris.size();cap.mouth=true;}
WRAP(daisy,Scene&s,const Bloom&b){real_daisy(s,b);cap.bloom=b;cap.flower=true;}
namespace bee{
void wings(Scene&,const Actor&){}                            // thin and blurred, never a contact
void skyGarden(Scene&,const Time&,V,float){}                 // the meadow is not part of this test
void insect(Scene&s,const Actor&a){if(!a.pov)shell(s,a);optics(s,a);legs(s,a);}
}

// ---------------------------------------------------------------- one film moment
static const char*LEG[6]={"L fore","R fore","L mid","R mid","L hind","R hind"};
enum{UPPER,FEMUR,TIBIA,BASI,TOES,PARTS};static const char*PART[PARTS]={"coxa","femur","tibia","basitarsus","toes+claws"};
struct Moment{float film;Scene s;Basis f;std::vector<int> petal,floret;std::vector<uint8_t> leg,part;};
static V into(const Basis&b,V w){w-=b.p;return {dot(w,b.x),dot(w,b.y),dot(w,b.z)};}
static float toBone(V p,V a,V b){V d=b-a;float t=std::min(1.f,std::max(0.f,dot(p-a,d)/std::max(1e-12f,dot(d,d))));return len(p-a-d*t);}
static void joints(const Actor&a,const LegPose&l,V*q){q[0]=a.pt(l.socket);q[1]=a.pt(l.trochanter);q[2]=a.pt(l.knee);q[3]=a.pt(l.ankle);q[4]=a.pt(l.tarsus[0]);q[5]=a.pt(l.toe);}
static bool ray(const Mat&m){return m.kind==PETAL&&m.extra==.70f&&m.spec==.035f;}   // blossom.cpp rayMat: only the white rays use it
static Moment shoot(float film){
 Moment m;m.film=film;cap=Capture{};Time t;t.frame=int(film*60+.5f);t.shot=film<45?6:film<50?7:8;const float from=t.shot==6?39:t.shot==7?45:50,L=t.shot==8?6:t.shot==7?5:6;
 t.t=film;t.sec=film-from;t.len=L;t.u=t.sec/L;if(t.shot==6)field(m.s,t);else blossom(m.s,t);
 if(!cap.legs){std::fprintf(stderr,"no legs were drawn at %.3f\n",film);std::exit(2);}
 if(!cap.flower)cap.bloom=heroBloom(film);
 m.f=bloomFrame(cap.bloom);                                 // tests run in this frame: +Y leaves the flower
 auto insect=[&](size_t i){return (i>=cap.leg.a&&i<cap.leg.b)||(i>=cap.body.a&&i<cap.body.b)||(i>=cap.face.a&&i<cap.face.b);};
 for(size_t i=0;i<m.s.tris.size();i++){const Tri&q=m.s.tris[i];if(insect(i))continue;if(ray(q.mat))m.petal.push_back(int(i));else if(q.mat.kind==PETAL)m.floret.push_back(int(i));}
 if(m.petal.size()<1000){std::fprintf(stderr,"petal material changed: update ray() in the probe\n");std::exit(2);}
 V q[6][6];for(int l=0;l<6;l++)joints(cap.actor,cap.pose[l],q[l]);
 size_t n=cap.leg.b-cap.leg.a;m.leg.resize(n);m.part.resize(n);
#pragma omp parallel for
 for(long i=0;i<long(n);i++){const Tri&t=m.s.tris[cap.leg.a+i];V c=(t.a+t.b+t.c)/3;float best=1e9f;for(int l=0;l<6;l++)for(int p=0;p<5;p++){float d=toBone(c,q[l][p],q[l][p+1]);if(d<best){best=d;m.leg[i]=l;m.part[i]=p;}}}
 for(auto&t:m.s.tris){t.a=into(m.f,t.a);t.b=into(m.f,t.b);t.c=into(m.f,t.c);}
 return m;
}

// ---------------------------------------------------------------- exact queries on the flower
struct Field{ // triangles binned over the flower plane
 const std::vector<Tri>&T;float x0,z0,h=.25f;int nx,nz;std::vector<std::vector<int>> cell;
 Field(const Scene&s,const std::vector<int>&ids,V lo,V hi):T(s.tris){x0=lo.x;z0=lo.z;nx=std::max(1,int((hi.x-lo.x)/h)+1);nz=std::max(1,int((hi.z-lo.z)/h)+1);cell.resize(size_t(nx)*nz);
  for(int i:ids){const Tri&t=T[i];float a=std::min({t.a.x,t.b.x,t.c.x}),b=std::max({t.a.x,t.b.x,t.c.x}),c=std::min({t.a.z,t.b.z,t.c.z}),d=std::max({t.a.z,t.b.z,t.c.z});if(b<lo.x||a>hi.x||d<lo.z||c>hi.z)continue;
   for(int z=cz(c);z<=cz(d);z++)for(int x=cx(a);x<=cx(b);x++)cell[size_t(z)*nx+x].push_back(i);}}
 int cx(float x)const{return std::min(nx-1,std::max(0,int((x-x0)/h)));}int cz(float z)const{return std::min(nz-1,std::max(0,int((z-z0)/h)));}
 bool in(float x,float z)const{return x>=x0&&z>=z0&&x<=x0+nx*h&&z<=z0+nz*h;}
 float top(float x,float z,int*which=nullptr)const{float best=-1e9f;if(!in(x,z))return best;for(int i:cell[size_t(cz(z))*nx+cx(x)]){const Tri&t=T[i];float d=(t.b.z-t.c.z)*(t.a.x-t.c.x)+(t.c.x-t.b.x)*(t.a.z-t.c.z);if(std::fabs(d)<1e-12f)continue;
   float u=((t.b.z-t.c.z)*(x-t.c.x)+(t.c.x-t.b.x)*(z-t.c.z))/d,v=((t.c.z-t.a.z)*(x-t.c.x)+(t.a.x-t.c.x)*(z-t.c.z))/d,w=1-u-v;if(u<-1e-5f||v<-1e-5f||w<-1e-5f)continue;float y=u*t.a.y+v*t.b.y+w*t.c.y;if(y>best){best=y;if(which)*which=i;}}return best;}
};
static bool cut(V a,V b,const Tri&t,float*at=nullptr){ // segment a..b against a triangle
 V e1=t.b-t.a,e2=t.c-t.a,d=b-a,p=cross(d,e2);float det=dot(e1,p);if(std::fabs(det)<1e-14f)return false;float k=1/det;V s=a-t.a;float u=dot(s,p)*k;if(u<0||u>1)return false;V q=cross(s,e1);float v=dot(d,q)*k;if(v<0||u+v>1)return false;float f=dot(e2,q)*k;if(f<0||f>1)return false;if(at)*at=f;return true;}
static bool meet(const Tri&a,const Tri&b){return cut(a.a,a.b,b)||cut(a.b,a.c,b)||cut(a.c,a.a,b)||cut(b.a,b.b,a)||cut(b.b,b.c,a)||cut(b.c,b.a,a);}

static float apart(V p,const Tri&t){ // distance from a point to a triangle
 V ab=t.b-t.a,ac=t.c-t.a,n=cross(ab,ac);float nn=dot(n,n);if(nn>1e-20f){V w=p-t.a;float v=dot(cross(w,ac),n)/nn,u=dot(cross(ab,w),n)/nn;if(v>=0&&u>=0&&u+v<=1)return std::fabs(dot(w,n))/std::sqrt(nn);}
 return std::min({toBone(p,t.a,t.b),toBone(p,t.b,t.c),toBone(p,t.c,t.a)});}
struct Limb{
 int cuts=0;               // leg triangles that really intersect a petal triangle
 int partCuts[PARTS]={};float partDeep[PARTS]={}; // same per segment, and mm below the topmost petal
 float deep=0;V deepAt{};  // worst of the above, flower-local
 int pierced=0;float past=0;V enter{};  // bone line passes through petal sheets; mm of leg beyond the first
 float gap=99;             // lowest clearance of toes and claws over petal or floret; negative = sunk in
 bool onPetal=false;V toe{};
};
struct Report{Limb l[6];int bodyCuts=0;float bodyDeep=0;V bodyAt{};};
static Report audit(const Moment&m){
 Report r;V lo{1e9f,1e9f,1e9f},hi=-lo;auto grow=[&](V p){lo={std::min(lo.x,p.x),std::min(lo.y,p.y),std::min(lo.z,p.z)};hi={std::max(hi.x,p.x),std::max(hi.y,p.y),std::max(hi.z,p.z)};};
 for(size_t i=cap.leg.a;i<cap.leg.b;i++)grow(m.s.tris[i].a);for(size_t i=cap.body.a;i<cap.body.b;i++)grow(m.s.tris[i].a);lo-=V{.5f,.5f,.5f};hi+=V{.5f,.5f,.5f};
 Field rays(m.s,m.petal,lo,hi),disk(m.s,m.floret,lo,hi);
 auto against=[&](const Tri&t){float y0=std::min({t.a.y,t.b.y,t.c.y}),y1=std::max({t.a.y,t.b.y,t.c.y});int x0=rays.cx(std::min({t.a.x,t.b.x,t.c.x})),x1=rays.cx(std::max({t.a.x,t.b.x,t.c.x})),z0=rays.cz(std::min({t.a.z,t.b.z,t.c.z})),z1=rays.cz(std::max({t.a.z,t.b.z,t.c.z}));
  for(int z=z0;z<=z1;z++)for(int x=x0;x<=x1;x++)for(int i:rays.cell[size_t(z)*rays.nx+x]){const Tri&p=m.s.tris[i];if(std::max({p.a.y,p.b.y,p.c.y})<y0||std::min({p.a.y,p.b.y,p.c.y})>y1)continue;if(meet(t,p))return true;}return false;};
 const long n=long(cap.leg.b-cap.leg.a);std::vector<uint8_t> hit(n);std::vector<float> under(n,-1e9f),clear(n,1e9f);
#pragma omp parallel for schedule(dynamic,512)
 for(long i=0;i<n;i++){const Tri&t=m.s.tris[cap.leg.a+i];hit[i]=against(t);float h=rays.top(t.a.x,t.a.z);under[i]=h-t.a.y;if(m.part[i]==TOES)clear[i]=t.a.y-std::max(h,disk.top(t.a.x,t.a.z));}
 for(long i=0;i<n;i++){Limb&l=r.l[m.leg[i]];int p=m.part[i];V v=m.s.tris[cap.leg.a+i].a;l.cuts+=hit[i];l.partCuts[p]+=hit[i];if(under[i]>l.partDeep[p])l.partDeep[p]=under[i];if(under[i]>l.deep){l.deep=under[i];l.deepAt=v;}if(clear[i]<l.gap)l.gap=clear[i];}
 for(int k=0;k<6;k++){Limb&l=r.l[k];const LegPose&q=cap.pose[k];V j[11]={q.socket,q.coxa,q.trochanter,q.knee,q.ankle,q.tarsus[0],q.tarsus[1],q.tarsus[2],q.tarsus[3],q.tarsus[4],q.toe};float total=0,first=-1;
  for(V&v:j)v=into(m.f,cap.actor.pt(v));
  for(int i=0;i<9;i++){V a=j[i],b=j[i+1];float L=len(b-a);std::vector<float> at;int x0=rays.cx(std::min(a.x,b.x)),x1=rays.cx(std::max(a.x,b.x)),z0=rays.cz(std::min(a.z,b.z)),z1=rays.cz(std::max(a.z,b.z));
   for(int z=z0;z<=z1;z++)for(int x=x0;x<=x1;x++)for(int c:rays.cell[size_t(z)*rays.nx+x]){float f;if(cut(a,b,m.s.tris[c],&f))at.push_back(f);}
   std::sort(at.begin(),at.end());float last=-1;for(float f:at){if((f-last)*L<.004f)continue;last=f;l.pierced++;if(first<0){first=total+f*L;l.enter=mix(a,b,f);}}total+=L;}
  if(first>=0)l.past=total-first;l.toe=j[9];float h=rays.top(l.toe.x,l.toe.z);l.onPetal=h>disk.top(l.toe.x,l.toe.z);}
#pragma omp parallel for schedule(dynamic,512)
 for(long i=long(cap.body.a);i<long(cap.body.b);i++){const Tri&t=m.s.tris[i];float d=rays.top(t.a.x,t.a.z)-t.a.y;bool c=against(t);if(c||d>0){
#pragma omp critical
  {r.bodyCuts+=c;if(d>r.bodyDeep){r.bodyDeep=d;r.bodyAt=t.a;}}}}
 return r;
}

// ---------------------------------------------------------------- modes
static std::string pixel(const Moment&m,V p){ // where a flower-local point lands in a 1430 x 804 screenshot
 const Cam&c=m.s.cam;V w=m.f.pt(p)-c.eye,z=norm(c.aim-c.eye),x=norm(cross(z,c.up)),y=cross(x,z);float k=402/std::tan(c.vfov*.00872664626f)/dot(w,z);char b[40];std::snprintf(b,sizeof b,"px %.0f,%.0f",715+dot(w,x)*k,402-dot(w,y)*k);return b;}
static float nearest(const Moment&m,int leg){ // true 3D gap from the toes and claws of one leg to any petal or floret, sideways included; 9 = farther than 0.5 mm
 V lo{1e9f,1e9f,1e9f},hi=-lo;std::vector<V> v;for(size_t i=0;i<m.leg.size();i++)if(m.leg[i]==leg&&m.part[i]==TOES){V p=m.s.tris[cap.leg.a+i].a;v.push_back(p);lo={std::min(lo.x,p.x),0,std::min(lo.z,p.z)};hi={std::max(hi.x,p.x),0,std::max(hi.z,p.z)};}
 const float R=.5f;std::vector<int> all=m.petal;all.insert(all.end(),m.floret.begin(),m.floret.end());Field f(m.s,all,lo-V{R,0,R},hi+V{R,0,R});float best=9;
#pragma omp parallel for schedule(dynamic,64) reduction(min:best)
 for(long i=0;i<long(v.size());i++){V p=v[i];float near=R;for(int z=f.cz(p.z-R);z<=f.cz(p.z+R);z++)for(int x=f.cx(p.x-R);x<=f.cx(p.x+R);x++)for(int c:f.cell[size_t(z)*f.nx+x]){const Tri&t=m.s.tris[c];if(std::min({t.a.y,t.b.y,t.c.y})>p.y+near||std::max({t.a.y,t.b.y,t.c.y})<p.y-near)continue;near=std::min(near,apart(p,t));}if(near<R)best=std::min(best,near);}
 return best;}
static int hits(float film){
 Moment m=shoot(film);Report r=audit(m);std::printf("film %.3f  %zu leg tris, %zu petal tris, %zu floret tris, foot solver %s\n",film,cap.leg.b-cap.leg.a,m.petal.size(),m.floret.size(),cap.onSurface?"on":"OFF (flat ground)");
 for(int k=0;k<6;k++){const Limb&l=r.l[k];std::printf("%-7s toe (%6.2f %6.2f %6.2f) on %-6s clearance %+.3f | bone through %d sheet(s), %.2f mm of leg beyond (%.2f %.2f %.2f, %s) | deepest %.3f mm at (%.2f %.2f %.2f, %s) | nearest surface %.3f mm\n",LEG[k],l.toe.x,l.toe.y,l.toe.z,l.onPetal?"petal":"disk",l.gap,l.pierced,l.past,l.enter.x,l.enter.y,l.enter.z,l.pierced?pixel(m,l.enter).c_str():"-",l.deep,l.deepAt.x,l.deepAt.y,l.deepAt.z,l.deep>0?pixel(m,l.deepAt).c_str():"-",l.gap<.6f?nearest(m,k):9.f);
  for(int p=0;p<PARTS;p++)if(l.partCuts[p]||l.partDeep[p]>0)std::printf("          %-11s %5d intersecting triangles, %.3f mm under\n",PART[p],l.partCuts[p],l.partDeep[p]);}
 V a=into(cap.actor.b,m.f.pt(r.bodyAt));std::printf("body    %d intersecting triangles, %.3f mm under, at %s, bee-local (%.2f %.2f %.2f)\n",r.bodyCuts,r.bodyDeep,r.bodyDeep>0?pixel(m,r.bodyAt).c_str():"-",a.x,a.y,a.z);
 for(int k=0;k<6;k++)std::printf("%-7s knee %s  ankle %s  toe %s\n",LEG[k],pixel(m,into(m.f,cap.actor.pt(cap.pose[k].knee))).c_str(),pixel(m,into(m.f,cap.actor.pt(cap.pose[k].ankle))).c_str(),pixel(m,r.l[k].toe).c_str());return 0;
}
static int land(float A,float B,float fps,const char*csv){
 // Gates, mm. Pads and claws may bed in; nothing else may enter a petal.
 const float TOE_IN=.15f,LIMB_IN=.06f,TOUCH=.05f;
 FILE*o=std::fopen(csv,"w");if(!o){std::perror(csv);return 2;}
 std::fprintf(o,"film,solver,thorax_y,disk_y,disk_rest_y,flight,body_cuts,body_deep");for(int k=0;k<6;k++)for(const char*f:{"cuts","deep","pierced","past","gap","toe_x","toe_y","toe_z"})std::fprintf(o,",%c%d_%s","LR"[k&1],k/2,f);std::fprintf(o,"\n");
 struct Row{float t,body,dip;Report r;};std::vector<Row> rows;const int n=int((B-A)*fps+.5f);
 for(int i=0;i<=n;i++){float t=A+i/fps;Moment m=shoot(t);Row w{t,cap.actor.b.p.y,0,audit(m)};
  Bloom rest=cap.bloom;rest.weight=0;rest.press.clear();float still=bloomFrame(rest).p.y;w.dip=still-m.f.p.y;   // what her weight does, wind removed
  std::fprintf(o,"%.4f,%d,%.4f,%.4f,%.4f,%.3f,%d,%.3f",t,cap.onSurface,w.body,m.f.p.y,still,cap.actor.flight,w.r.bodyCuts,w.r.bodyDeep);
  for(auto&l:w.r.l)std::fprintf(o,",%d,%.3f,%d,%.3f,%.3f,%.3f,%.3f,%.3f",l.cuts,l.deep,l.pierced,l.past,l.gap,l.toe.x,l.toe.y,l.toe.z);std::fprintf(o,"\n");std::fflush(o);rows.push_back(w);}
 std::fclose(o);int bad=0;auto want=[&](bool ok,const std::string&s){std::printf("%s  %s\n",ok?"ok  ":"FAIL",s.c_str());bad+=!ok;};char b[400];
 std::printf("film %.2f to %.2f, %zu moments\n\n%-7s %14s %22s %26s %20s %14s\n",A,B,rows.size(),"leg","bone in petal","longest part beyond","deepest femur/tibia/basi","deepest toes","first touch");
 float touch[6];bool inside[6],through[6];for(int k=0;k<6;k++){inside[k]=rows[0].r.l[k].gap<=TOUCH;float was=rows[0].r.l[k].gap;int in=0;float from=-1,to=-1,past=0,pt=0,limb=0,lt=0,toe=0,tt=0;touch[k]=-1;for(auto&w:rows){const Limb&l=w.r.l[k];if(l.pierced){in++;if(from<0)from=w.t;to=w.t;}if(l.past>past){past=l.past;pt=w.t;}for(int p=FEMUR;p<=BASI;p++)if(l.partDeep[p]>limb){limb=l.partDeep[p];lt=w.t;}if(l.partDeep[TOES]>toe){toe=l.partDeep[TOES];tt=w.t;}if(touch[k]<0&&was>TOUCH&&l.gap<=TOUCH)touch[k]=w.t;was=l.gap;}   // an arrival comes from above; a leg already inside the petal at A is not one
  through[k]=past>1;
  std::printf("%-7s %3d of %3zu     %8.2f mm @%.3f   %10.2f mm @%.3f   %6.2f mm @%.3f   %s\n",LEG[k],in,rows.size(),past,pt,limb,lt,toe,tt,touch[k]<0?(inside[k]?"already in":"never"):std::to_string(touch[k]).substr(0,6).c_str());
  std::snprintf(b,sizeof b,"%s: no more than %.2f mm of leg beyond a petal (%.2f; bone line crosses in %d moments, %.3f to %.3f)",LEG[k],TOE_IN,past,in,from,to);want(past<=TOE_IN,b);
  std::snprintf(b,sizeof b,"%s: femur, tibia, basitarsus stay out of the petals (%.2f mm, limit %.2f)",LEG[k],limb,LIMB_IN);want(limb<=LIMB_IN,b);
  std::snprintf(b,sizeof b,"%s: toes bed in no deeper than %.2f mm (%.2f)",LEG[k],TOE_IN,toe);want(toe<=TOE_IN,b);}
 float bd=0,bt=0;for(auto&w:rows)if(w.r.bodyDeep>bd){bd=w.r.bodyDeep;bt=w.t;}std::snprintf(b,sizeof b,"body stays above the petals (%.2f mm @%.3f)",bd,bt);want(bd<=.02f,b);
 // timing: does the flower answer when the feet arrive?
 float first=1e9f,all=-1;for(int k=0;k<6;k++){float t=touch[k];if(t>=0&&!through[k]){   // a leg that goes over 1 mm through a petal is not landing on it
 first=std::min(first,t);all=std::max(all,t);}}float peak=0,at=0;for(auto&w:rows)if(w.dip>peak){peak=w.dip;at=w.t;}float start=-1;for(auto&w:rows)if(start<0&&w.dip>.03f*peak)start=w.t;
 float still=-1;for(size_t i=1;i<rows.size();i++)if(rows[i].t<start-1.5f/fps&&std::fabs(rows[i].body-rows[i-1].body)>1.f*(rows[i].t-rows[i-1].t))still=rows[i].t;
 std::printf("\nfeet that land without going through: first %.3f, last %.3f | body last moves faster than 1 mm/s before the flower does, at %.3f\nflower starts to sink %.3f, lowest %.3f (%.2f mm)\n",first,all,still,start,at,peak);
 std::snprintf(b,sizeof b,"flower answers within 2 frames of the first foot (%+.3f s)",start-first);want(std::fabs(start-first)<=2/60.f+1e-3f,b);
 std::printf("\nvertical speed on screen, mm per film second\n   film   thorax   flower   lowest foot clearance\n");
 for(size_t i=1;i<rows.size();i++)if(rows[i].t>first-.35f&&rows[i].t<first+.75f&&(i%std::max(1,int(fps/30+.5f)))==0){float dt=rows[i].t-rows[i-1].t,g=99;for(auto&l:rows[i].r.l)g=std::min(g,l.gap);std::printf("%8.3f %+7.2f %+8.2f %+10.3f\n",rows[i].t,(rows[i].body-rows[i-1].body)/dt,-(rows[i].dip-rows[i-1].dip)/dt,g);}
 std::printf(bad?"\n%d FAILED\n":"\nall passed\n",bad);return bad?1:0;
}
static int sip(float A,float B,float fps){
 int n=int((B-A)*fps+.5f),wet=0,due=0;float worst=0,at=0;std::printf("   film  lap    tip off centre  tip below surface  mesh lowest below surface  sip\n");
 for(int i=0;i<=n;i++){float t=A+i/fps;Moment m=shoot(t);V c{};int k=0;float y=-1e9f,edge=0;for(auto&q:m.s.tris)if(q.mat.kind==NECTAR){c+=q.a;k++;y=std::max(y,q.a.y);}if(!k)continue;c=c/float(k);for(auto&q:m.s.tris)if(q.mat.kind==NECTAR)edge=std::max(edge,std::hypot(q.a.x-c.x,q.a.z-c.z));
  std::vector<int> drop;for(size_t j=0;j<m.s.tris.size();j++)if(m.s.tris[j].mat.kind==NECTAR)drop.push_back(int(j));Field liquid(m.s,drop,c-V{1,1,1},c+V{1,1,1});
  V tip=into(m.f,tongueTip(cap.actor));float off=std::hypot(tip.x-c.x,tip.z-c.z),s=liquid.top(tip.x,tip.z);if(s<-1e8f)s=liquid.top(c.x,c.z);float low=1e9f;for(size_t j=cap.face.a;j<cap.face.b;j++){V p=m.s.tris[j].a;if(len(p-tip)<1.2f)low=std::min(low,p.y);}
  float lap=(t-LAP_FROM)/LAP_PERIOD,ph=lap-std::floor(lap);bool on=lap>=0&&lap<LAPS&&ph>.08f&&ph<.45f;if(on){due++;wet+=tip.y<s&&off<edge;if(off>worst){worst=off;at=t;}}
  std::printf("%8.3f %5.2f %10.3f of %.3f %12.3f %18.3f %14.2f%s\n",t,lap,off,edge,s-tip.y,s-low,cap.actor.sip,on?(tip.y<s&&off<edge?"  in":"  MISSES"):"");}
 std::printf("tip is in the drop in %d of %d moments that should drink; worst offset %.3f mm @%.3f\n",wet,due,worst,at);return wet==due?0:1;
}
static int florets(float A,float B,float fps){ // do the florets give way smoothly? Same vertex in two neighbouring moments, flower-local
 std::vector<V> was;std::vector<uint8_t> up;std::printf("   film   fastest exposed floret point, mm per moment   where (flower-local)      points over .3 mm   distance to nearest toe\n");float worst=0,at=0;
 for(int i=0,n=int((B-A)*fps+.5f);i<=n;i++){float t=A+i/fps;Moment m=shoot(t);std::vector<V> now;now.reserve(m.floret.size()*3);for(int k:m.floret){const Tri&q=m.s.tris[k];now.push_back(q.a);now.push_back(q.b);now.push_back(q.c);}
  std::vector<int> all=m.petal;all.insert(all.end(),m.floret.begin(),m.floret.end());Field f(m.s,all,V{-10,-9,-10},V{10,9,10});std::vector<uint8_t> top(now.size());   // exposed: nothing lies more than .1 mm above it, and it is no deeper than .5 mm below the crowns within .4 mm
#pragma omp parallel for schedule(dynamic,4096)
  for(long k=0;k<long(now.size());k++){const V p=now[k];if(!f.in(p.x,p.z)||f.top(p.x,p.z)-p.y>=.1f)continue;float crown=p.y;for(int a=0;a<8;a++){const float g=f.top(p.x+.4f*std::cos(a*.7854f),p.z+.4f*std::sin(a*.7854f));if(g>crown)crown=g;}top[k]=crown-p.y<.5f;}
  if(was.size()==now.size()){float d=0;size_t w=0;int many=0;for(size_t k=0;k<now.size();k++){if(!top[k]&&!up[k])continue;float l=len(now[k]-was[k]);many+=l>.3f;if(l>d){d=l;w=k;}}float toe=1e9f;for(auto&l:cap.pose)toe=std::min(toe,len(into(m.f,cap.actor.pt(l.toe))-now[w]));
   std::printf("%8.3f %18.3f %25s (%6.2f %6.2f %6.2f) %15d %20.2f mm\n",t,d,"",now[w].x,now[w].y,now[w].z,many,toe);if(d>worst){worst=d;at=t;}}
  else if(i)std::printf("%8.3f   floret mesh changed size (%zu to %zu points)\n",t,was.size(),now.size());
  was.swap(now);up.swap(top);}
 std::printf("fastest: %.3f mm in one moment @%.3f\n",worst,at);return 0;
}
int main(int c,char**v){
 setvbuf(stdout,nullptr,_IOLBF,0);
 std::string m=c>1?v[1]:"";auto f=[&](int i,float d){return c>i?std::strtof(v[i],nullptr):d;};
 if(m=="land")return land(f(2,42),f(3,45.4f),f(4,60),c>5?v[5]:"/dev/shm/probe_contact.csv");
 if(m=="florets"){wantBody=false;return florets(f(2,44.2f),f(3,44.6f),f(4,60));}
 if(m=="hits")return hits(f(2,44.4f));if(m=="sip"){wantBody=false;return sip(f(2,50),f(3,54.9f),f(4,20));}
 std::fprintf(stderr,"usage: probe_contact land A B FPS out.csv | hits T | sip A B FPS | florets A B FPS\n");return 2;}
