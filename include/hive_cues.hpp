#pragma once
// Action timing of the hive shots, in film seconds. src/hive.cpp animates from these values; the sound mix may read them.
namespace bee { namespace cue {
// shot 0, 0-6, real time
constexpr float BITE0[]={.40f,.90f,1.35f,1.75f,2.15f,2.55f,2.90f};  // mandibles close on the cap
constexpr float CAP0=1.35f, PUSH0=3.30f, FOOT0L=3.75f, FOOT0R=4.15f, HEAD0=4.20f, FREE0=5.20f; // first gap, push starts, forefeet on the rim, lens passes the rim, body stops wriggling
// shot 1, 6-12, .6 speed
constexpr float TOUCH1=6.70f, FEED1A=7.80f, FEED1B=10.90f, PART1=11.20f; // antennae meet, tongue in, tongue out, last antenna tap
// shot 2, 12-18, real time
constexpr float WALK2=15.f, LEFT2A=13.20f, LEFT2B=13.90f, RIGHT2A=14.90f, RIGHT2B=15.60f; // mm/s, turns
constexpr float PASS2[]={13.00f,14.30f,15.50f,16.40f}; constexpr int SIDE2[]={1,-1,1,-1}; // close passes, +1 = lens right
constexpr float GLOW2=13.50f, SLIT2=16.50f, EXIT2=17.60f;               // light first seen, slit dominates, lens through the slit
// shot 10, 64-69, .6 speed
constexpr float STOP10=64.90f, TOUCH10=64.95f, FEED10A=65.50f, FEED10B=67.90f, TURN10=68.15f;
// shot 11, 69-74, .8 speed
constexpr float STEP11[]={69.30f,69.75f,70.25f,70.75f}; constexpr float FLICK11[]={71.15f,71.70f}; constexpr float STILL11=72.60f;
// shot 12, 74-78, .8 speed
constexpr float BITE12[]={74.25f,74.60f,74.95f}; constexpr float CAP12=74.60f, ANT12=75.20f, HEAD12A=75.30f, HEAD12B=76.60f, FOOT12=76.30f;
}}
