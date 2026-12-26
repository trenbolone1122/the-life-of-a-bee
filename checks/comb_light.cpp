// Lens and geometry proof only. Uses the production cell generator, materials,
// lights and integrator, with a fixed eye and the moving workers out of view.
#include "hive_comb.hpp"
#include <iostream>
using namespace bee;
int main(int argc,char** argv){
  int w=argc>1?std::atoi(argv[1]):1024;
  for(int id=0;id<3;id++){
    Scene s; comb::Sheet h;
    h.i0=-9; h.i1=9; h.j0=-6; h.j1=6; h.seed=72;
    h.lod=[=](int i,int j){return id==2 ? 1 : std::abs(i)+std::abs(j)<=3?0:1;};
    h.fill=[=](int i,int j){
      if(!id) return comb::EMPTY;
      if(id==1){
        if(j>=2)return comb::HONEY;
        if(j==1)return (i&1)?comb::NECTAR:comb::EMPTY;
        if(!j)return i==-1?comb::POLLEN:i==1?comb::NECTAR:comb::EMPTY;
        if(j==-1)return i&1?comb::LARVA:comb::BROOD;
        return comb::BROOD;
      }
      return comb::nest(comb::centre(i,j),78,52,17);
    };
    comb::sheet(s,h);s.cam.aim={0,0,-.6f};
    s.cam.eye=id==0?V{0,4,24}:id==1?V{6,9,32}:V{9,21,91};
    s.cam.vfov=id==2?29.f:25.f;
    s.cam.aperture=.08f;
    s.light.sun=norm(V{.4f,.5f,-.64f});s.light.sunRGB={2.8f,2.1f,1.45f};
    s.light.horizon={.37f,.34f,.29f};s.light.zenith={.3f,.44f,.66f};s.light.sunRadius=.04f;
    s.ball({-34,27,14},9,{{26,18,10},1,LIGHT,0,1.5f});
    s.ball({22,1,35},16,{{2.4f,2.4f,2.6f},1,LIGHT,0,1.5f});
    s.ball({-14,-17,31},2.5f,{{95,75,42},1,LIGHT,0,1.5f});
    Frame frame;frame.index=id;
    render(s,frame,w,w*9/16,48,std::string(argv[2])+"/f_0000"+std::to_string(id)+".ppm");
  }
}
