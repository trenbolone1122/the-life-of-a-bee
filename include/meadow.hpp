#pragma once
#include "bee.hpp"
// Outdoor set for shots 3..9. Units mm. Built once per (shot, centre, horizon), then only the near plants move.
// skyGarden(scene, time, centre, horizon) adds the set and sets s.light. It leaves the camera alone and adds no bees.
namespace bee {
namespace meadow {
// Air that must stay empty at all times, wind included. Samples at most 8 mm apart along the bee path, the camera path
// and, where nothing may cross the picture, the line from camera to bee. The densest planting follows these samples.
struct Clear { V p; float r = 16; };
float ground(int shot, V center, float horizon, float x, float z);  // height of the soil
V wind(V p, float t);     // sway in mm of the tip of a 200 mm stem rooted at p.x, p.z; a height h moves (h/200)^1.7 of it
V slalom(float u);        // suggested shot 5 route, relative to (centre.x, horizon, centre.z)
struct Pool { V c; float rx, rz, y; };                 // shoreline is roughly this ellipse, y = still water level
Pool pool(V center, float horizon);                    // shot 5 only
struct Bough { V a, b, c, d; float r; };               // cubic Bezier axis and radius of the branch over the route
Bough bough(V center, float horizon);                  // shot 5 only
}
void fieldClear(int shot, std::vector<meadow::Clear>& out);    // defined by the field director (weak default here)
void blossomClear(int shot, std::vector<meadow::Clear>& out);  // defined by the blossom artist (weak default here)
}
