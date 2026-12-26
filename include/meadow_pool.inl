// The camera skims this pool at the scale of the bee. Sizes in mm.
// Compiled inside pondLife(), with direct access to its World.
  Rng r(303); for (int i = 0; i < 620; i++) { float a = r.f(0, TAU), q = std::sqrt(r.f()) * 1.12f, x = PX + std::cos(a) * q * PRX, z = PZ + std::sin(a) * q * PRZ, s = r.f(3, 13) * (r.p(.06f) ? 1.8f : 1); V p{x, soil(x, z) + s * .15f, z}; if (p.y + s > WY - 2 && W.air.side(x, z) < 60) continue; Mat m = dull(vary(mix(V{.17f, .15f, .12f}, V{.10f, .12f, .06f}, r.f()), r, .3f), .55f); blob(W.still, {p, norm(V{r.n(), .2f, r.n()}), {0, 1, 0}, norm(V{r.n(), .1f, r.n()})}, s * r.f(.8f, 1.3f), s, s * .6f, m, 5); }

  const V vertical{0,1,0};
  // Shift the scale from the far bank to the small stones under the lens.
  // Keep these streams separate from those placing surface rosettes so the
  // scum line, the flying seed and the camera continue to meet on cue.
  {
    Rng grit(16391);
    for(int i=0;i<12200;i++){
      float x=PX+grit.n()*176.f,z=PZ+grit.n()*286.f;
      if(shore(x,z)>.985f || (noise(x/55,z/45,4131)<.33f&&grit.p(.75f)))continue;
      float y=soil(x,z), R=grit.f(.42f,2.65f);
      if(y>WY-5.f)continue;
      V c=mix({.037f,.026f,.018f},{.188f,.13f,.093f},grit.f());
      if(grit.p(.31f))c=mix(c,V{.075f,.085f,.062f},.68f);
      const Basis stone=along({x,y+.12f*R,z},V{grit.f(-.3f,.3f),1,grit.f(-.3f,.3f)},grit.f(0,TAU));
      blob(W.still,stone,R*.46f,R,R*grit.f(.60f,.97f),dull(c,.42f),3);
    }
    // Slender pondweed growing from the bed, clustered in quiet shallows.
    for(int j=0;j<830;j++){
      float x=PX+grit.f(-.95f,.95f)*PRX,z=PZ+grit.f(-.93f,.93f)*PRZ;
      if(shore(x,z)>.94f||fbm(x*.013f,z*.015f,4161,3)<.55f)continue;
      float y=soil(x,z), H=std::min(grit.f(6,33),WY-y-3.8f);
      if(H<5.f)continue;
      V root{x,y-.5f,z}; float phase=grit.f(0,TAU);
      for(int i=0;i<7;i++){
        Leaf l; l.shape=STRAP;l.style=GRASS_;l.nu=4;l.nv=14;
        l.len=H*grit.f(.60f,.98f);l.width=grit.f(.5f,1.65f);
        l.fold=.16f;l.cup=.10f;l.twist=grit.f(-1.55f,1.35f);l.bend=grit.f(.12f,.72f);
        l.wave=l.width*.05f;l.c0={.018f,.042f,.009f};
        l.c1=vary(mix({.088f,.128f,.029f},{.18f,.186f,.062f},grit.f()),grit,.19f);
        leaf(W.still,sprout(root,phase+GOLD*i,grit.f(.12f,.64f)),l,grit);
      }
    }
  }
  std::vector<std::pair<V,float>> occupied;
  Mat drop; drop.kind=WATER; drop.color={1,1,1}; drop.rough=.01f; drop.spec=.020f; drop.extra=0;

  // The surface is peltate: a navel at the attachment point with the
  // original, two-lobed cleft pointing aft, not a notched flat circle.
  auto pad = [&](float x,float z,float R,float yaw){
    const float age=r.f(), elliptic=r.f(.87f,1.06f), twist=r.f(-.083f,.083f);
    const float sinus=r.f(.043f,.135f), phase=r.f(0,TAU), curl=r.f(.55f,1.48f);
    const int ribs=15+int(r.next()%6);
    const uint32_t seed=r.next(); const float bite=r.f(.14f,.91f);
    const V light=vary(mix({.069f,.165f,.038f},{.16f,.247f,.032f},age),r,.25f);
    const V upper=mix(light,V{.054f,.103f,.056f},r.f(.06f,.44f));
    auto surface=[&](float u,float v){
      float ang=(v*2-1)*(PI-sinus-.035f*(1-u)) + twist*u;
      float a=ang+yaw, b=ang+.24f*phase;
      float scallop=1+.034f*std::sin(3*b)+.018f*std::sin(7*b+phase)+.009f*std::sin(19*b);
      if(age>.5f)scallop-=.074f*std::exp(-std::pow((v-bite)*136.f,2.f));
      float len=R*u*scallop*(1+.10f*std::cos(ang));
      float X=len*std::cos(ang),Z=len*std::sin(ang)*elliptic;
      float plait=std::cos(v*TAU*ribs+std::sin(4*b)*.48f+1.4f*u*std::sin(5*ang));
      float lift=.41f+.26f*smooth(.02f,.22f,u)
               +curl*std::pow(u,6.f)*(.85f+.53f*std::sin(4*a+phase)+.25f*std::cos(9*a))
               +u*(.16f*std::sin(2*a)+.094f*std::cos(15*a)*u+.086f*plait)
               +smooth(.88f,1.f,u)*.095f*std::sin(38*ang+phase);
      return V{x+X*std::cos(yaw)-Z*std::sin(yaw),WY+lift,z+X*std::sin(yaw)+Z*std::cos(yaw)};
    };
    const int N=ribs*13, K=34, stride=N+1;
    std::vector<V> P(stride*(K+1)),Nrm(P.size());
    for(int k=0;k<=K;k++)for(int i=0;i<=N;i++) P[k*stride+i]=surface(float(k)/K,float(i)/N);
    for(int k=0;k<=K;k++)for(int i=0;i<=N;i++){
      V u=P[std::min(K,k+1)*stride+i]-P[std::max(0,k-1)*stride+i];
      V v=P[std::max(1,k)*stride+std::min(N,i+1)]-P[std::max(1,k)*stride+std::max(0,i-1)];
      V n=cross(v,u);
      Nrm[k*stride+i]=k==0||len(n)<1.e-6f?vertical:norm(n);
    }
    for(int k=0;k<K;k++)for(int i=0;i<N;i++){
      int A=k*stride+i,B=A+stride,C=B+1,D=A+1;
      float u=(k+.5f)/K;
      V p=P[A]; float tone=fbm(p.x*.29f,p.z*.29f,seed,4);
      float spot=noise(p.x*.64f,p.z*.64f,seed+2);
      float edge=smooth(.86f,1.f,u);
      V c=mix(upper,light,u*.71f)*(.80f+.38f*tone+.06f*spot);
      c=mix(c,V{.28f,.17f,.05f},smooth(.62f,.82f,tone)*age*.84f);
      c=mix(c,V{.18f,.096f,.021f},smooth(.79f,.91f,spot)*(.25f+.6f*age));
      c=mix(c,V{.217f,.222f,.047f},edge*(.03f+age*.45f));
      c=mix(c,V{.31f,.365f,.102f},.4f*smooth(.13f,0.f,u));
      Mat mat=green(c,.23f+.18f*tone,.17f); mat.spec=.052f;
      W.still.push_back({P[A],P[C],P[B],Nrm[A],Nrm[C],Nrm[B],mat});
      if(k)W.still.push_back({P[A],P[D],P[C],Nrm[A],Nrm[D],Nrm[C],mat});
      // Rolled purple lower margin, also along both sides of the cleft.
      auto turn=[&](V s,V t){
        V down=vertical*-.25f, side=norm(cross(t-s,vertical));
        Mat m=green(mix(c,V{.127f,.034f,.015f},.67f),.44f,.19f);
        W.still.push_back({s,t,t+down,side,side,side,m});
        W.still.push_back({s,t+down,s+down,side,side,side,m});
      };
      if(k==K-1)turn(P[B],P[C]);
      if(!i)turn(P[A],P[B]);if(i==N-1)turn(P[C],P[D]);
    }
    // Low-relief, curving primary veins and paired arcing side branches.
    V lime=mix(light,V{.32f,.39f,.088f},.34f);
    for(int j=0;j<=ribs;j++){
      float c=(j+.17f*std::sin(2.8f*j))/ribs; c=std::clamp(c,.005f,.995f);
      auto arc=[&](float u){return c+.14f/ribs*std::sin(u*4.f+1.75f*j);};
      V q[25];for(int n=0;n<=24;n++){float u=.033f+.917f*n/24.f;q[n]=surface(u,sat(arc(u)));}
      tube(W.still,q,25,7,[&](float t){return .035f+.115f*(1-t)*(R/33.f);},
        [&](float t,float){return mix(lime,light,.65f*t);},green(lime,.43f,.14f));
      for(int b=0;b<7;b++){
        float u=.18f+.104f*b;float sgn=b%2?1.f:-1.f;
        V s[8];for(int n=0;n<8;n++){
          float t=n/7.f,y=u+t*(.166f-.07f*u);
          s[n]=surface(y,sat(arc(y)+sgn*.40f/ribs*t*(.5f+.5f*t)));
        }
        tube(W.still,s,8,5,[](float t){return .04f-.026f*t;},
          [&](float,float){return mix(lime,light,.40f);},green(lime,.44f,.16f));
      }
    }
    const V hub=surface(0,0);
    twine(W.still,hub-V{1.7f,24.f,.9f},hub,.83f,.63f,green({.077f,.129f,.034f}),10,6);
    // Droplets sit on the local, curved blade, including occasional satellite beads.
    for(int j=0,n=int(r.f(6,17));j<n;j++){
      float a=r.f(.08f,.92f), u=std::sqrt(r.f(.025f,.86f)),b=r.f();
      float size=.128f+1.22f*b*b*b;
      V q=surface(u,a); W.beads.push_back({q+vertical*(.74f*size),size,drop});
      if(size>.6f)for(int n=0;n<3;n++){
        float a2=a+.014f*(n+1),u2=std::min(.962f,u+.057f);float s=r.f(.066f,.171f);
        W.beads.push_back({surface(u2,a2)+vertical*(s*.8f),s,drop});
      }
    }
  };
  auto lily = [&](V p,float R){
    Out o; Basis h=along(p,V{r.f(-.13f,.13f),1,r.f(-.12f,.12f)});
    twine(o.t,p-V{.7f,21.f,.6f},p,1.12f,1.48f,green({.1f,.14f,.044f}),12,6);
    float blush=r.f(),roll=r.f(0,TAU);
    for(int layer=-1;layer<4;layer++){
      const int count=layer<0?5:11-layer;
      for(int j=0;j<count;j++){
        float az=roll+layer*GOLD+j*TAU/count+r.f(-.08f,.08f);
        float t=std::max(layer,0)/3.f,el=layer<0?.06f:.19f+.78f*t+r.f(-.085f,.085f);
        V outer=mix({.90f,.768f,.64f},{.675f,.268f,.32f},blush*(1-.77f*t));
        Leaf P=flora::petal(R*(1-t*.44f)*r.f(.92f,1.07f),R*(.38f-.19f*t)*r.f(.91f,1.14f),
           OVATE,{.82f,.52f,.20f},outer);
        if(layer<0){P.c0={.083f,.174f,.033f};P.c1={.219f,.328f,.117f};P.kind=LEAF;P.style=BROAD;}
        P.rim=mix(P.c1,V{.893f,.82f,.755f},layer<0?.07f:.54f);
        P.base=.48f;P.cup=.38f;P.bend=r.f(-.52f,-.14f);P.crease=R*.004f;
        P.creaseF=4;P.nu=13;P.nv=24;P.extra=.62f;P.twist=r.f(-.15f,.15f);P.wave=.11f;
        P.phase=az;P.ragged=.025f;P.lop=r.f(-.053f,.057f);
        leaf(o.t,ray(h,az,el,R*.063f,.24f*layer),P,r);
      }
    }
    blob(o.t,along(p+h.z*1.3f,h.z),R*.1f,R*.19f,R*.19f,dull({.53f,.24f,.025f}),7);
    for(int i=0;i<76;i++){
      float a=i*GOLD,u=std::sqrt((i+.5f)/76.f);V d=flora::around(h,a);
      V base=p+h.z*1.2f+d*(R*.136f*u);
      V tip=base+h.z*(R*r.f(.16f,.24f))+d*(R*.16f*u);
      twine(o.t,base,tip,.19f,.12f,silk({.84f,.43f,.027f}),6,4);
      grain(o.t,along(tip,tip-base),.74f,.205f,.21f,dull({.87f,r.f(.38f,.63f),.035f}),5,8);
    }
    W.still.insert(W.still.end(),o.t.begin(),o.t.end());
  };
  // A flower at the leading edge of the pad colony. The raised stamens
  // arrive in profile, then float past on the left of the flight line.
  {
    const V p{129,WY,3460};
    if(W.air.side(p.x,p.z)>100){
      Rng seq=r;r=Rng(227);
      occupied.emplace_back(p,42.f); pad(p.x,p.z,36.f,.12f);
      lily({98,WY+2.7f,3456},23.4f); r=seq;
    }
  }
  for(int i=0,n=0;i<1800&&n<38;i++){
    float a=r.f(0,TAU),q=r.f(.23f,.91f),x=PX+std::cos(a)*q*PRX,z=PZ+std::sin(a)*q*PRZ,R=r.f(16,43);
    if(shore(x,z)>.92f||W.air.side(x,z)<R+29||fbm(x/160,z/160,71,2)<.46f)continue;
    bool clear=true; V p{x,WY,z}; for(auto& o:occupied)if(len(o.first-p)<(R+o.second)*1.08f)clear=false;
    if(!clear)continue;
    occupied.emplace_back(p,R);
    float angle=r.f(0,TAU);pad(x,z,R,angle);
    if(n++%5==0&&W.air.side(x,z)>119){
      V q=p-V{std::cos(angle),0,std::sin(angle)}*(R*.89f)+vertical*2.65f;
      lily(q,r.f(19,28));
    }
  }
  // Small cupped, glossy duckweed rosettes, with a crease and fine hanging root.
  for(int i=0;i<1600;i++){
    float a=r.f(0,TAU),q=r.f(.26f,1.02f),x=PX+std::cos(a)*q*PRX,z=PZ+std::sin(a)*q*PRZ;
    if(fbm(x/80,z/80,73,3)<.54f)continue;
    V p{x,WY+.33f,z};bool clear=true;for(auto& o:occupied)if(len(o.first-p)<o.second+2)clear=false;
    if(!clear)continue;
    for(int j=0;j<3;j++){
      float b=j*2.1f+9*a+r.f(-.21f,.21f);V d{std::cos(b),0,std::sin(b)};
      Leaf L;L.shape=OVATE;L.style=BROAD;L.len=r.f(1.36f,3.15f);L.width=.67f*L.len;L.base=.68f;
      L.nu=6;L.nv=10;L.c0={.065f,.127f,.013f};L.c1=vary({.209f,.36f,.056f},r,.25f);
      L.wave=.028f;L.phase=b;L.fold=.042f;L.cup=.062f;L.bend=-.13f;L.rough=.25f;
      leaf(W.still,{p,cross(vertical,d),vertical,d},L,r);
    }
    twine(W.still,p,p+V{.43f,-4.2f,.27f},.039f,.012f,green({.224f,.246f,.066f}),5,3);
  }
  for (int i = 0; i < 26; i++) { float a = r.f(0, TAU), q = r.f(.1f, .85f); Leaf P; P.kind = PETAL; P.style = SILK_; P.len = r.f(11, 17); P.width = P.len * .9f; P.shape = HEART; P.base = .3f; P.cup = .3f; P.fold = 0; P.bend = -.5f; P.c0 = {.86f, .72f, .70f}; P.c1 = {.80f, .46f, .50f}; P.nu = 20; P.nv = 28; P.ragged = .058f; P.lop = r.f(-.08f,.08f); P.phase = a; P.crease = .08f; P.wave = .5f; float b = r.f(0, TAU); Out o; leaf(o.t, {{PX + std::cos(a) * q * PRX, WY + .5f, PZ + std::sin(a) * q * PRZ}, V{std::sin(b), 0, -std::cos(b)} * -1.f, {0, 1, 0}, {std::cos(b), 0, std::sin(b)}}, P, r); W.still.insert(W.still.end(), o.t.begin(), o.t.end()); }  // fallen rose petals afloat
