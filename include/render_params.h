// Shared by render.cpp (host) and device.cu. Artists: only this comment matters to you.
//
// UNITS  mm everywhere: positions, strand radii, Cam.aperture (lens RADIUS), Cam.focus, Lighting.fog. Keep the hero within ~200 mm of the
//   world origin: hairs are 3-5 microns thick and float precision runs out further away. Colours are linear, not sRGB.
//
// Mat = {color, rough, kind, spec, extra}. spec = reflectance facing the surface. extra depends on kind:
//   FUR      strands. color = hair body, rough .2-.4, spec 0, extra = wetness 0-1. Pale setae about {.72,.52,.27}
//   CHITIN   color dark {.018,.012,.008}, amber {.30,.13,.035}; rough .28-.50, spec .045, extra = translucency 0-1 (.15-.35 amber bands, thin legs);
//            below 0 = no translucency, |extra| = strength of a fine relief: each triangle becomes a slight dome, so it moves with the body
//   COMPOUND color {.012,.008,.006}, rough .2-.3, spec .045, extra = facet width mm (0 = .024), used only to calm glints below pixel size.
//            Build the facets; the surface follows your normals
//   WING     ONE sheet, no thickness, either winding. color = light passed {.93,.90,.84}, rough .10-.25, spec .045,
//            extra = film thickness in MICRONS, sets the iridescence (.3-1.2, 0 = .55). Veins: ordinary CHITIN tubes
//   PETAL    ONE sheet. color = reflected + transmitted light together, extra = transmitted share 0-1 (0 = .45, below 0 = none), rough .5, spec .03
//   LEAF     as PETAL (0 = .40), rough .35-.5, spec .04. A real leaf totals about {.13,.26,.045}
//            LEAF and PETAL with leaf space in the normals: extra = share (below 1) + style (1 grass, 2 broad leaf, 3 petal, 4 poppy) + 8 * seed (0-255)
//   NECTAR   drops and honey, normals outward; closed, or just the top surface over a cell. color = white light left after `extra` mm (0 = 2 mm),
//            spec sets refraction: .024 nectar and dew, .039 honey. rough 0-.05
//   POLLEN   grains as balls r .012-.020. color {.80,.42,.05}, rough .6, spec .04, extra = translucency 0-1 (0-.3)
//   WAX      extra > 0: SOLID, light walks inside. extra = scattering distance mm (.3-1.0, higher = more glow). Closed, outward normals, true wall
//            thickness: thin walls come out pale gold, thick rims amber, and a light behind a wall shows through it. One wall = one bounce
//            extra = 0: ONE thin sheet, 45% transmitted. extra < 0: solid as |extra| without the fixed grain, for wax that MOVES.
//            New comb {.86,.62,.26}, old {.45,.24,.07}; rough .35-.5, spec .04
//   BARK, WOOD  grain is locked to the world: still objects only. extra = grain heading (radians about Y, 0 = +X), 10 = upright. rough .7-.9
//   LIGHT    color = radiance. extra 1 = lights and is seen, 1.5 = hidden from the lens but mirrored in drops and glass, 2 = hidden from the lens and from
//            looking through, but still mirrored by the outer face of honey, nectar and drops,
//            0 = glow only. CHITIN, COMPOUND, WAX, WING and hair get highlights from all but 0. Triangles emit from
//            the side their normals face. Prefer a few large ones
//   WATER    as NECTAR with index 1.33: color = white light left after `extra` mm (0 = perfectly clear)
//   GLASS (extra > 1 = index of a solid, else thin pane), ICE, METAL, SKIN, NOSE, EYE, SNOW still work.
//
// MOTION BLUR, any tris, balls or strands except LIGHT: build the object N times at N even moments of the shutter, each at FULL opacity, and add
//   the pose to its materials:   m.spec += 100*N + k;    // pose k = 0..N-1, N <= 32
//   Each sample sees exactly one moment, with matching shadows and reflections, so extra poses cost memory and not trace time. No alpha needed.
//   Wings, veins and hairs that move together must use the same N and k. N = 16 suits beating wings; use at least N samples per pixel.
//
// MOVING CAMERA, still world: declare in namespace snow and call instead of render(). open and close = the camera at the start and end of the shutter:
//   void renderShutter(const Scene&, const Frame&, const Cam& open, const Cam& close, int w, int h, int spp, const std::string& output);
//   The lens glides between the two. One scene build, no extra trace time, and it combines with poses (pose k = the moment (k + .5) / N of the shutter).
//   Things that travel with the lens (the bee we ride on, her antennae): set BEE_LENS_NEAR = mm. Everything the lens sees closer than that is seen from
//   Scene.cam and stays sharp; the ray then goes on from that distance along the gliding lens, with the same focus. Place the near things
//   to suit Scene.cam (the middle of the shutter), keep them wholly inside that distance and the world outside it. Unset or 0 = everything blurs.
// EVERYTHING moving at once: declare in namespace snow and call with i = 0..n-1 in order, scene and camera built at moment i:
//   void renderMoment(const Scene&, const Frame&, int i, int n, int w, int h, int spp, const std::string& output);
//   The linear light is averaged and the picture is written on the last call. spp is the total for the frame. Costs n scene builds.
//
// LIGHTING  sun* = sun disc, horizon/zenith = sky dome (set both near black inside the hive). fog = mm to 63% haze, 0 = none.
//   fogColor = haze radiance, below 0 = from the sky. rays = visible light in the haze from sun and LIGHTs, 1 = physical, needs fog > 0.
#pragma once
#include <optix.h>
#include <vector_types.h>
// type * 3 + class: opaque, see-through, light emitters (never block shadow rays)
enum { ID_TRI = 0, ID_TRI_PASS, ID_TRI_EMIT, ID_BALL, ID_BALL_PASS, ID_BALL_EMIT, ID_CURVE, ID_CURVE_PASS, ID_CURVE_EMIT, ID_COUNT, ID_MESH = ID_COUNT, MAX_MESH = 8, ID_FIXED = ID_MESH + MAX_MESH, MAX_FIXED = 4 };
enum { VIS_OPAQUE = 1, VIS_PASS = 2, VIS_FUR = 4, VIS_EMIT = 8, VIS_ALL = 15 };
enum { MAX_POSE = 32, ID_BITS = 8 };  // instance id = class id | part << ID_BITS
struct GMat { float3 color; float rough; int kind; float spec, extra; };  // same layout as snow::Mat
struct GTri { float3 a, b, c, na, nb, nc; };
struct GMesh { const uint3* index; const float2* uv; const unsigned char* part; const float3 *p, *n; const GMat* mats; float3 offset; unsigned long long color, normal, rough; float2 colorN, normalN, roughN; float bump, wet; };  // texture objects, 0 = none, and their sizes
struct GLight { float3 p, e1, e2, L; float r, pmf, cdf; int prim; };  // r > 0: ball, else triangle
struct Launch {
  OptixTraversableHandle world[MAX_POSE]; int nPose;  // one scene per moment of the shutter
  const int* first;                         // first primitive of each part
  const GTri* tri; const GMat* triMat;
  GMesh mesh[MAX_MESH];
  const GTri* fixedTri[MAX_FIXED]; const GMat* fixedMat[MAX_FIXED];
  const float4* ball; const GMat* ballMat;
  const float4* cp; const GMat* furMat;     // 4 control points per strand, w = radius
  const GLight* light; const int *triLight, *ballLight; int nLight;
  int hasPass;
  int width, height, spp, start; unsigned seed;
  int furBounces, maxDepth, waxSteps; float clampInd, clampDir;
  float fogDist, drift, driftY, driftH, rays; float3 fogColor; int raysEvery;
  float3 eye, right, up, fwd; float tanY, lens, focus;
  float3 dEye, dRight, dUp, dFwd; int moving; float near;  // travel of the lens over the shutter. near = mm in front of it that travel along, seen from the scene's own camera
  float3 nEye, nRight, nUp, nFwd;
  float3 sun, sunT, sunB, sunE, sunL, horizon, zenith, ground; float cosSun, sunPdf, cloud;
  int curveMode, segs; float4* segV; unsigned* segI; int nCurve;  // strands as traced: 0 linear swept segments, 1 cubic
  float4 *hdr, *albedo, *normal;            // running sums, w = samples
};
