#pragma once
// Action timing of shots 3,4,5,6,9 in FILM seconds. src/field.cpp animates from these values; sound may read or include this file.
// Lens path, side, speed and height come from field_world.hpp: yard::eye(shot, film - start).
#include <cmath>
#include <algorithm>
namespace bee { namespace cue {
constexpr float WINGBEAT=230;                          // real beats per second. Heard slow-motion pitch = WINGBEAT*speed3/6(film)
inline float ramp(float a,float b,float x){x=std::min(1.f,std::max(0.f,(x-a)/(b-a)));return x*x*x*(x*(6*x-15)+10);}
// shot 3, 18-24. Macro profile, launch, slow-motion turn home
constexpr float ANT3=18.55f;                           // antenna flick towards the light
constexpr float SPREAD3A=19.55f, SPREAD3B=20.20f;      // wings start to unfold, full spread
constexpr float BEAT3=20.20f, BEAT3FULL=20.90f;        // first stroke, full stroke amplitude
constexpr float LIFT3=21.10f;                          // last foot leaves the board
constexpr float TUCK3=21.90f;                          // legs tucked
constexpr float TURN3A=21.45f, TURN3B=23.75f;          // small arc to HER left, 180 degrees, ends facing the hive
inline float speed3(float f){return .45f+(.017f-.45f)*ramp(19.7f,20.6f,f)+(.040f-.017f)*ramp(22.2f,23.6f,f);}   // action seconds per screen second
// shot 4, 24-29. First person, flying backwards facing the hive (real time)
constexpr float SWAY4[]={24.0f,25.35f,27.15f,29.15f};  // side-to-side reversals: moves lens-LEFT to 25.35, lens-RIGHT to 27.15, lens-LEFT to 29.15 (banking left)
constexpr float BANK4A=27.00f, BANK4B=29.95f;          // stops looking at the hive, rolls left and swings 180 degrees; finishes inside shot 5
// shot 5, 29-39. Passes: film second, side (+1 = lens left, -1 = lens right), closest distance mm
struct Pass{float film;int side;float mm;};
constexpr Pass PASS5[]={{30.82f,-1,69},{31.81f,+1,62},{33.28f,-1,64}};        // slalom stems
constexpr float BRANCH5=33.78f;                        // branch overhead, 90 mm above the lens
constexpr float POND5A=34.16f, LOW5=35.48f, POND5B=36.33f; // over water, lowest (31 mm above it), over the far bank. No contact
constexpr float CLIMB5A=36.0f, CLIMB5B=38.6f;          // climb starts, tops out at the flowers
// shot 6, 39-45. Slow-motion chase. Touchdown is blossom.hpp TOUCHDOWN = 44.40
constexpr float LEGS6A=41.2f, LEGS6B=43.6f;            // legs unfurl from tucked to reaching
inline float speed6(float f){return .020f+(.05f-.020f)*ramp(43.9f,44.4f,f);}
// shot 9, 56-64. Loaded, lower and slower (real time)
constexpr Pass PASS9[]={{56.54f,+1,72},{57.53f,-1,69},{58.44f,+1,74},{58.97f,-1,92}};
constexpr float HIVE9=59.0f;                           // she rises out of the stems, hive fully in view, 1.35 m away
constexpr float LAND9=63.55f, SETTLE9=63.85f;          // feet touch the ledge on screen, body settles
// Wing phase, identical to what the picture uses. Whole numbers are the same point of the stroke each time (wings.cpp says which).
inline double beatsBetween(float(*speed)(float),double a,double b){double n=0;const double h=1./480;for(double x=a;x<b-1e-9;){double d=std::min(h,b-x);n+=WINGBEAT*speed(float(x+d*.5))*d;x+=d;}return n;}
inline double beats3(float f){return f<=BEAT3?0:beatsBetween(speed3,BEAT3,f);}      // Actor.beats in shot 3, 0 at BEAT3
inline double beatsLeft6(float f){return f>=44.40f?0:beatsBetween(speed6,f,44.40);}  // Actor.beats in shot 6 = heroPerch(44.40).beats - this
}}
