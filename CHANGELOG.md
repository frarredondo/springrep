# Changelog

## Unreleased

`offset` can grow a blind bore shut in thin stock and in blocks whose
outer rounds nearly meet, keeping the dimple where its depth exceeds
the linear tolerance.

A rolling-ball fillet can now cross onto a tangent face and back
between two scan points when fitting finds the short contact.

`offset_faces` can move a planar end inward across a hole in a perpendicular
wall, opening the hole into a notch. Both pieces of a split end keep its names.

A straight chamfer or constant-radius fillet along a flat face's outer
edge can now cross a hole in that face. The hole's walls trim the blend.

`fillet_with` accepts `Radius::Piecewise` for circular sections square
to an edge, with the radius varying linearly between points on it. The
points may lie along a straight edge with square ends or around a closed
planar rim with upright walls, including pockets, convex rims and boss
bases. The radius stays constant along each circular arc.

Offsets of polynomial spline surfaces can now use degree six along a
cubic direction that would otherwise need many subdivisions. The fit
keeps the original knot breaks and the same distance tolerance.

A boolean between a loft face and a surface whose intersection with it passes just
past the end of the loft surface's run-on, and back, no longer fails with "intersection
point did not converge": the branch now ends on the run-on's edge.

A floor fillet that runs past the axis of a drafted corner between tangent
plane walls now closes with a patch tangent to the cone and both straight
fillets. This works on the pocket and on the solid used to cut it.

`fillet` and `fillet_with` at the defaults give a different solid than 2.3.1 where two
rounds meet across a sharp edge of the other convexity. The rounds now meet in a miter,
the corner users more commonly expect. Rounding both edges in one call then gives the
same solid as rounding them one after the other. For the swept corner use
`FilletOptions::default().corner_other(CornerOther::Sweep)` with a constant circular fillet.

Fillets and chamfers have `corner_other` and `corner_same` settings, both defaulting
to `Miter`. A swept chamfer corner returns `Error::Unsupported`.

At a short free edge a chamfer now extends to the miter instead of stopping square
at the upright. Fillets and chamfers can now return `Error::Unsupported` where
the miter runs off the shared face or over a hole. The extra corner region is
checked on planes and spheres, including circular edges and unequal wall drafts,
when both strips stay on their faces. This check does not cover a shared cylinder,
cone or torus, or strips running onto another face.
A miter at a cylindrical wall can also refuse if another end
in the same connected group cannot be sewn. Separate groups can still use cutting tools.

`corner_other` also applies at a kink at or below the chain angle, whether one edge
or both were picked. On a short bowed rim the miter can be cut separately from the
round that ends on the toe.

`draft` and `draft_faces` now draft the wall of a full elliptic extrusion
along its axis about a square neutral plane. The two ruled spline faces
follow the ellipse's normal offsets and retain the original wall's names.
