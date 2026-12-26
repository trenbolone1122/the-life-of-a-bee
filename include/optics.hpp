#pragma once
#include "bee.hpp"
// Face helpers for staging. World space, actor scale applied. Implemented in optics.cpp.
//
// Lapping: 5 laps per second of Actor.t, full strength at sip >= .9, none below .5. phase = fract(5 t):
// the tip crosses the contact point inwards at .175, is .10 mm past it from .24 to .62, crosses back at .69 and is
// withdrawn .65 mm behind it at .93...95. still=true holds the deepest point. tip and contact lie on the drawn tongue.
//
// POV: lens at actor-local (0,.54,4), looking +Z, vfov 64..74. Antennae enter at the upper left and right edges and
// curve down to tips near NDC (+-.66,+.22). Nothing of the face comes within .3 mm of the lens. The tongue is drawn only when sip > .02.
// Staging cheat: with work > .02 the mandible tips, really behind the lens, rise into the lower frame edge.
namespace bee {
struct Tongue {
  V base,dir,tip,contact;   // mouth end, unit direction of reach, moving tip, steady place for the liquid surface
  float radius,flare,phase; // tip radius, 0 slim..1 hairs spread, lap phase
};
Tongue tongue(const Actor&);
V tongueTip(const Actor&);
V tongueContact(const Actor&);
V mouthPoint(const Actor&); // between the parted mandibles, where a shared droplet hangs. They part fully by sip .15
// Turns the head and sets the reach so the contact point lands on goal, which is in the space of Actor.b. The idle drift of the
// head is cancelled too. w: 0 folded .. 1 drinking.
// It turns her head by w=.50 and unfolds from w=.12 on, so the tongue runs out along its final line; a.sip is set here. Returns the distance left at w=1.
float aimTongue(Actor&,V goal,float w=1);
float sipFor(const Actor&,V world); // sip that puts the contact point at this distance from the mouth. Aim with pitch and yaw
}
