# Changelog

## Unreleased

A profile can have a cusp, a corner where an arc and a line, an ellipse and a line or two arcs are
tangent and run back along each other, when its coordinates are rounded to a few decimals. Rounding
turns the two by a hair, so that they can cross once more beside the corner. The profile was then
refused as crossing itself, or cut there, which gave solids that did not mesh. Two that cross by no
more than the tolerance now meet at the corner alone, and two holes whose cusps touch are joined the
right way round. `Region::offset` and `Region::fillet` take such a corner the right way round too.

`offset` grows a solid with the round about its edge at a cusp, and shrinks one with the round at the
end of a gap that closes to a cusp, as `shell` does. Both were left out without a word. A solid also
grows over such a gap, which was mostly refused. `convex_edges` gives the edge at a cusp, and no
longer at times the one at the end of a gap.

The edge at a cusp or at the end of a gap is filleted and chamfered, and so are the two rims that
meet at a cusp, which were refused. The two that meet at the end of a gap are refused, also where
rounding turns them so that each ended square at the corner.

A fillet at the end of a gap whose ball is wider than the gap's mouth is refused where the ball does
not come to rest on the mouth's rims. Between walls at a small angle it stood out of the mouth, past
where the walls end, and `check` passed it.

A face that narrows to a tip thinner than the tolerance is meshed. It was refused as a boundary that
does not close.
Chamfers on all three edges of a corner beside a cylinder are closed flat where one's
bevel, run on past the corner, would take the whole of another's edge, as on a disc less
a thin slice, or run past its end, as where a wall leaves an arc at a slight kink, or
take the point where the other two's contacts cross, as unequal setbacks can where a
wall leaves an arc at a wide angle. They were refused. No bevel is needed past the flat,
so each stops short of the corner. Corners beside a hole's wall or between two round walls
close too, flat and to a point, and so do concave ones. `Corner::Point` refuses where a
bevel would run past the end of an edge into material that goes on there, as at a boss
lower than its chamfers, which lost a piece of the plate it stands on.

`Corner::Flat` closes a corner whose chamfers are set back by a distance and an angle
where the angle reaches unequally far across them, as where the walls do not stand
square. Such a corner was built to a point without a word, and is refused where no flat
closes it.

A fillet or chamfer along a straight edge that ends on a cone is built wherever
the cone's apex lies. It was refused as ending near the apex, however far off
that was, where the cone narrows ahead of the edge, as along the uprights of a
slot through a disc whose rim is chamfered, and at a shallow cone inside or out.

A fillet or chamfer as large as a round it runs along is built where the round meets the next side at
a slight kink, as a line and an arc do whose ends were rounded to a few decimals. It was refused as
"a blend reaching its circular edge's axis", where a somewhat smaller one was built. The kink can be
up to 4.4e-4 rad beside a round of 1 mm, and wider beside a smaller one.

A fillet along a rim that meets an arc at a slight kink is built where the arc is barely larger than
the ball, or far smaller with the ball rolling outside it. It was refused, as rounds that cross at a
slight kink.

A fillet whose ball is just as wide as the solid at its thickest, as one of radius 1 on the edge of
half a rod of radius 2, or as wide as the pocket it fills, is built however its position rounds. It
was refused as touching neither face where rounding had it miss one by a hair.

Measured volume and area can change for solids with torus faces. When an
edge lies slightly off a ring torus, measurement now accounts for the gap
as it projects the edge onto the face. This addresses part of #1093.

Ray queries on solids with both analytic and spline faces now search the
full spline patches. A ray could miss a fold beyond the triangles used to
start the search.

Spline bounds include corners at knots and both extrema of a cubic
span. Boolean operations measure loop winding relative to a nearby
point and keep distinct parameter charts on coincident surfaces of
revolution when the angle between their generators varies.

STEP export trims spline edges to their own ranges after splitting
them at folds. A nearly edge-on circular extrusion can be written
with the exact half circle its face occupies.

Booleans of a torus and a sphere across its tube and tangent to it, so that the two cross
in a figure of eight, no longer lose that cut. The two sides of each lobe could end just
over the tolerance apart where the lobe turns back, and the cut was dropped: the
intersection came back as the whole sphere and the union as the whole torus, without an
error, or the boolean was refused.

Booleans no longer drop a curve where two faces cross because it ends at no vertex, which could
give a wrong solid without an error. Where rounding alone parted the end from its vertex, or
from the end of the next such curve, the two are joined there, and the vertex takes the gap, at
most 1e-5 mm, as its tolerance. Where the curve ends inside both faces with nothing that near, or
with two vertices that near, the boolean is refused.

Booleans no longer lose a cut between two faces that also touch along an edge lying on both, where
the search for their meetings runs along that edge and comes out as no curve. All else it had found
was dropped with it. Where that was a loop inside both faces, as round a hump that stands through the
other face, the result kept the hump, or came back empty, and `check` passed it. The loop is now cut.
Where the search fails on what may be another cut, the boolean is refused.

`offset_faces` widens a hole until it breaks out through a side or into another hole,
which leaves a notch or one opening. It was refused as a face moved past the face it
meets. The hole may be blind, and may be anywhere in the part, but all of the part must
lie on one side of each plane it opens in: a hole widened under a boss is still refused.

`draft` and `draft_faces` tilt a side into a hole beside it. The result is the part cut
by the tilted plane: the hole's wall is trimmed, and the hole notches the side. It was
refused as an invalid result. Several sides can cut holes together, and with `draft` a
side can lean out below the neutral plane and into a hole above it.

Booleans build solids that touch at a corner or a tip resting on a face: a ball less a box
inside it with a corner on the ball, a ball and a box outside it that meets it at a corner, a
cylinder less a cone whose apex is on its wall. They were refused with "share no edge but
meet: the solid passes through itself", though the solids only touch there. The point is now
held in the face it lies in, as where two balls touch.

`revolve` builds a profile turned whole round a cavity on the axis that touches an end face at
one point, as with the tip of a cone or a ball. It was refused with the same message. A cavity on
the axis that the outline itself goes round is now a void shell of the solid; it was in the
outer shell.

STEP import gives back such a contact, which a file does not write: a solid whose corner or
tip rests on one of its own faces is read as touching itself there, and `check` passes it. It
was listed in `Import::crossed` as passing through itself.

Filleting a rim of many arcs that meet at slight corners, as round the grip of a
knob, is 3 to 35 times faster from 16 arcs up: 72 arcs took about seven seconds and
take 0.4. `check` searched each arc's round against every other's, and fitted the
curves their whole tori meet in, where the rounds themselves lie far apart. Checking
such a solid by itself is faster likewise.

A cut along a flat wall that touches it, as a quarter round along the wall's
edge does, is made where the wall runs into a round at a slight kink, as a line
and an arc do whose ends were rounded to a few decimals. At kinks of about 1e-7
to 1e-3 rad it was often refused, as were a union and an intersection, with an
edge that "would be used by 1 faces". The cut's round and the wall's touch there
but for a small fraction of the tolerance, and their intersection was taken to
cross itself at that point, where its two branches pass each other up to a few
tenths of a micron apart. A boolean refused with them crossing is now tried again
with them passing each other.

A spline's bounding box now takes in an extreme that falls on one of its knots,
as the crown of a symmetric spline through a point there does: rounding could
leave the whole bulge out, and a boolean then found nothing that met it.

Copies of a spline surface or of a rational spline curve share its control points, weights
and knots. Each curve where a boolean crosses two faces holds both their surfaces, and each
piece of an edge its whole curve, so cutting a wall of many turns took memory as the square
of the turns: `section_area` along the axis of a disc twisted 64 times about a path 10 mm long
peaked at 3.1 GB, and at 128 turns ran out. It now peaks at 0.1 GB, and grows with the turns.
An empty intersection or difference with many spline faces is faster, for example of
a spring that is clear of its sleeve. The boolean examines each vertex of an empty
result, and it projected each vertex onto each spline face. With this change, it does
this only for a vertex that is in the box of the face or in the solid.

A fillet or chamfer runs on where both of its edge's faces give way at one vertex
to planes or cylinders tangent to them, as along the top of a block whose end has
its edges rounded, down the crease between two of the rounds. A smaller fillet
already did where each round touched two flat faces and nothing else. Where the
rounds close with a ball at another corner of the end, or where the two faces
fall away or rise along the edge, the blend was refused as ending where more than
one other face meets it. Where the crease in turn runs on into another edge, as
where one wall levels out before the other, the fillet stopped there, leaving a
wrong solid that `check` passes.

A plane cuts every turn of a closely twisted sweep. Where two of the loops it cuts from a wall
ran nearer each other than a 160th of the diagonal of the box searched for them, one was dropped
as the other traced again, without an error: along the axis of a disc twisted 128 times about a
path 10 mm long, `section_area` gave half the area and `split` two unequal halves. Booleans of
other surfaces that meet in closed loops so near each other lost them likewise.

A fillet or chamfer along a wall extruded from a spline is fitted in pieces between the
spline's knots where it would need more than 512 sections fitted whole. Its faces and edges
then have hundreds of knots where they could have thousands, and every later operation on
them is faster. Filleting the rim of a boss between two splines of 10 control points each
took about 20 s and takes 4.

Booleans are faster where an edge runs beside a wall extruded or revolved from a spline, as
the edges of a fillet do. Each sample of the edge that rounding left nearest was searched
about for a crossing. Stretches proved too far from the wall to meet it are now left out.

Booleans no longer trace two faces along an edge where they only touch, as a fillet and the
flat face it runs out into do. The trace followed rounding for thousands of steps and was
dropped. With this the fillet of a boss between two splines takes about 1 s.

A plane cuts a sweep twisted more closely still. A walk along a loop the plane cuts from the wall
stopped where the loop turns back at its ends too sharply to step round, and its other side, or the
whole loop, could be left out. The boolean was then mostly refused, with an edge that "would be used
by 1 faces", and now and then gave a solid without the loops: along the axis of a disc of radius 0.5
turned about a path 1.5 from its centre, from about 0.005 mm a turn down. The two sides of such a
loop now meet at its tips, and the cut is made down to about 0.0002 mm a turn. In some positions, and
finer than that, it can still be refused.

Measuring a closely twisted sweep, or asking which points it holds, no longer slows with its
turns. For a disc twisted 128 times about a path 10 mm long, the first volume took 6 s and placing
4096 points 32 s, 13 s and 1 GB of it on a mesh; they now take 0.03 s and 0.6 s. The side is one
short piece repeated along a screw, so its volume, area and moments come from that piece, a point
is projected onto the turn beside it, and a point is placed by a ray that leaves the side at once
and does not cross every turn.

A plane along the axis of a closely twisted sweep cuts it in time in proportion to its turns. For
a disc twisted 64 times about a path 10 mm long, `section_area` took 120 s and takes 9, and
`boolean::split` took 254 s and takes 17. `check` tested each edge of each piece against every
other piece's face, as all lie on one side surface, and a boolean measured each piece to the last
digit to tell that it is no sliver, which bounds on its areas now show.

A small cut in a solid with many faces is faster, and a small boss on it is also faster. For a plate
with 4,000 faces, the time for one more pocket decreases from 0.28 s to 0.20 s. `check` compares the
box of a face only with the boxes near it, and not with all boxes at the same x (#1200).

Rays on a solid with faces on spline surfaces are ready sooner: those faces are searched by the
boxes of their patches, and no longer meshed as well.

`distance::Nearest` no longer meshes faces on spline surfaces either, but searches their patches
for the point nearest each point asked about. Preparing it for the disc twisted 128 times took
1.2 GB and kept 950 MB; it now takes 2 MB. The distances are the same, to within the tolerance.
Such a face is meshed only where the search of its patches runs on too long.

## 2.7.0

STEP export now rotates non-slit `EDGE_LOOP`s that omit degenerate pole edges to
start immediately after a degenerate edge and orders `SEAM_CURVE` pcurves
consistently forward then reversed, preventing multi-segment meridian seams on
closed surfaces from emitting mid-seam figure-8 sub-loops.

STEP export now trims stored 2-D spline pcurves to their edge's parameter
range when any uncovered endpoint shortfall lies within the edge's tolerance,
and projects and fits a new full-range pcurve when a stored spline pcurve falls
further short instead of writing an under-covering pcurve or omitting it.

Fillets at the foot of a boss or along a pocket's floor meet where a straight side
and an arc, or two arcs, close round them in an inward corner: at any angle where
the walls are upright, and at most angles where they lean alike. A straight side's
fillet could come out again beyond an arc that bends back across it, a bar of
material on the plate that `check` passes, and at most slighter corners the fillet
was refused. Chamfers that fill such a corner beside a straight side are built too.
Where the walls lean differently, a pocket's floor is filled in more cases, a fillet
that would leave an end of one of its pieces standing is refused, and one along edges
with a sharp corner no longer lacks its tip, there or in the far corner of an arc that
bends back across the next side's wall. A round along edges that turn slightly no
longer cuts a shallow groove past the turn.

The rim of a straight side and a spline is rounded where the spline comes back across the
line of the side carried on. It was refused, as the round was cut there short of the rim.

A rim with a slight kink is filleted and chamfered where it also has a sharp corner
between an arc and a line or another arc. Blends that cross past a kink have to be
sewn, and such a corner could only be cut.

Fillets and chamfers meet at a slight inward kink between walls that lean alike. Below
0.05 rad they were refused as meeting at a glancing angle. Between leaning walls kinked by
1e-3 to 1e-2 rad, either way, they were refused where the crease between the two
started beside its corner and not at it. At slighter kinks still, from 1e-7 rad, where
two blends cross often cannot be told: they now end on the plane halfway round, where
their sections are one within the tolerance. The fillets that were built there between
leaning walls took up to ten seconds.

Chamfers of a line and an arc mesh across the slightest kinks, from 1e-7 to 1e-4 rad, on
a rim and along a pocket's floor. Some failed with "face boundaries cross" though `check`
passed them: the crease between the two bevels ended halfway between the two points where
their edges cross, up to 1e-3 mm off, and not at the first of them.

Fillets and chamfers are built along a rim where an arc meets a line or another arc at
an outward kink of about 0.05 to 0.5 rad, as round what two discs have in common. They
were refused, as a blend whose section runs on round its circle under the face it ends
on, or came back through the wall they leave by and took a bite out of the solid that
`check` passes.

A fillet or chamfer along a rim that kinks slightly toward its material, between
walls that lean out, takes the whole corner. Past the end of the rim a wedge as deep as
the blend and up to a few hundredths of a mm wide was left standing, in a solid that
`check` passes.

A fillet can follow the foot of a chamfer from a straight wall onto a round
wall when both supports change together. An inside fillet can taper out
between two cylinders where one continues its support tangentially. A ball
rolling onto a rounded rim follows the trimmed arc and can extend a short
intersection edge to the end of its contact.

Offsetting a body beside a face narrower than the distance, as the riser of a
step lower than it or a narrow shoulder round a shaft, keeps the round about
the edge it belongs to and cuts it off at the face past the narrow one.
`offset`, inward and outward, and `shell_rounded` rolled the round against the
narrow face's rim instead, so the volume came out slightly wrong and nothing
said so; beside a riser leaning out over the lower side the result could reach
outside the body.

A round made with `RimOther::Extend` leaves the face past the rim its own
names, where that face could be named after the fillet, and is refused wherever
another round of the same call runs in past that face, where one that only just
did was cut away. One whose rim lies a hair short of where the ball touches the
face is made, where it could be refused as an invalid result.

A fillet or chamfer of a flat face's rim is mitered where a round bump meets a
straight side at an inward corner. It was refused as running past the rim or over
a hole, as two round bumps were, though what cut it lay beyond the point where the
two contacts cross again, on the far side of the bump's center.

Fillets and chamfers that miter where a cylindrical wall meets another, as along the
top of a bar run off a disc, no longer refuse because of an end elsewhere on them:
on a block's rounded upright, a round post or a hole's wall, at a corner that closes with
a ball, or on a plane that cuts off the whole round of a short arc. Such a miter was only
built where every end could be sewn. It is now cut with a tool of its own beside an end
that needs one, or added where the fillet fills.

Rounds and chamfers of a flat face's rim are built past an inward corner where an arc meets
another arc or a line, as between two overlapping discs, up to the size at which their contacts
on the face all but touch. They were refused where the arcs turn away from each other and the
contacts meet farther on than the angle between them tells, where a blend ran on most of the way
round its circle, and, for chamfers, at a slight kink.

A smooth loft whose sections are not all round in the same places, as from a
square through a circle to a square, carries its sections' points from one to
the next. It carried the arcs' weights as well, which dip between sections that
are unevenly spaced. Such a loft was often refused, for a weight that is not
positive, and one that was built had sides that strayed between the sections
from where the sections' points lead, with a slight crease down the middle of a
wide arc's side. The same holds beside arcs of different angles, with end
conditions, along a path and to an apex, where it holds for round sections
alone too. Ruled lofts, and other sides that are straight or turn by one angle
in every section, are as they were.

STEP contact joining now recognises single-vertex bounded curves whose
endpoints meet within a small fraction of their full length as closed rings,
preventing tolerant closed B-spline rings in multi-edge loops from being
dropped as zero-length stubs.

Edge intersections with an extruded or revolved circle or ellipse now skip
samples where the edge cannot reach the surface (#1129).

STEP export now preserves midpoint-aligned periodic pcurves on tolerant
periodic NURBS faces that are kept on their original surface, shifting loops by
whole periods to stay within one turn instead of dropping their pcurves.

Booleans now skip searches for face intersections in grid cells that cannot
reach the other surface in the region of interest (#1129).

The union, the intersection and the difference now make a correct solid if
there is a thin lens between two curved walls (#1143).

If a cap touches the end of a curved wall, the intersection and the
difference keep the two edges of the thin lens (#1149).

STEP export now fits projected pcurves on locally tolerant curved edges to
their feet on the face's surface within a budget scaled to the edge's local
tolerance (rejecting wrong-sheet local minima) instead of exhausting the
sample limit and dropping the pcurve. STEP surface healing also measures
interior displacement across an adjusted B-spline face's trimmed parameter
bounds rather than along its boundary edges alone (#1113).

Moving or offsetting faces now keeps local vertex and edge tolerances, pcurves,
and face memos on untouched geometry—including unmoved loops and edges on faces
adjacent to a collapse—and validates only the modified neighborhood when the
input solid is already known sound, while eliminating quadratic scans over
untouched faces and edges during slabbing, collapse, and corner splits (#1116).

Boolean vertex pooling and edge deduplication now keep distinct vertices and
edges of the same input shell separate—and never collapse separated tolerant
shells of one input body across expanded tolerances—while continuing to share
exact touching vertices and edges across distinct shells of a multi-solid
input (#1105).

A fillet whose contacts are opposite ends of a diameter now takes the
same semicircle whichever face comes first. Rounding the rim of half a
torus at half the tube radius could leave the wrong solid when the order
of the operands of the intersection was reversed (#1094).

Booleans on the same faces now reuse traces of revolutions and extrusions
of lines, circles, ellipses and non-rational B-splines (#1129).

Boolean sewing now extends open revolution and B-spline surfaces polynomially
when merging adjacent patches and checks that every kept edge of a merged face
lies inside the chosen bounded surface's parameter domain (for spline, ruled,
and open swept or revolved surfaces), trying each distinct surface in the group
that matches every member before leaving the faces separate. Merging overlapping
loft spans after a cut or union previously kept a shorter patch and left
trimmed edges outside its written STEP domain (#1104).

A tolerant STEP read now fits a midway curve, or drops an individual loose
pcurve, when an edge's curve or pcurve stays within the file's stated
uncertainty yet misses too far for a short neighbour edge ending at one of
its vertices. Where a long edge's gap is wide only in the middle while an
endpoint itself stays tight beside a short neighbour edge, the read splits
the edge near that vertex so each piece carries its own local tolerance while
keeping the edge's curve, pcurve choices, and file edge sources. On spline
faces, a tolerant read also keeps a file's pcurve where it starts within the
shared vertex's tolerance of the pcurve before it, rather than projecting
across a turn inside that tolerance (#1088).

Blocks, cylinders, balls and ring tori are now built without a run of the
checker where their frame and sizes already prove them sound (#1129).

Walls extruded from pieces of one spline and merged by `unify` or a boolean
are swept from a curve as long as the merged face, so the body can be cut,
offset and written to STEP again. Such a body was refused, or as a tool could
cut nothing (#1068).

Sweeping a body with free-form faces along a motion whose velocity changes
on the body no longer refuses a spline face as possibly singular, or runs
without end, where its grazing curves fold: the grazing set is read in
parts, each along whichever of the face's two parameters or the instant it
is steepest in, so curves that are born, end or meet during the motion are
followed. Parts end at knots where the face's derivatives jump.
`Motion::Translate` carries a swept body along any curve without turning it,
so every point of it traces a copy of the path; after turns, in
`Motion::Then`, it moves the point they turn about.
Sweeping a body by carving no longer takes the size of its cells from the
body's narrowest edge where that asks for more cells than can be held: a
body with a sliver edge, or one thin all over, is carved in cells sized for
its wider features, its narrower edges are read along the motion, and the
solid has to hold what is read of them. A carve stops at its limit on cells
while they are made.

A rim fillet can now cross a slight inward kink beside a corner round
barely larger than the fillet. It was refused when the extra sweep
allowed for trimming would take the blend past a full turn (#1099).

A rim fillet can also cross a slight outward kink beside a small round.
Where a line grazes the top or bottom circle of a torus, rounding could
put the touch off the circle and leave three faces at one edge (#1099).

Filleting both edges of a narrow face with a ball too large for two
rounds side by side no longer overflows the stack or returns a wrong
solid. Two inside corners become one round, a step's outside round runs
on over its inside one, and a ball that does not fit is refused. One
round over a ridge no longer cuts into what stands at its end, and an
edge picked along the end of the face it replaces is refused rather than
dropped (#1053).

Sweeping a body by carving takes the smooth edges of rounds as they are
built: tangent to within the tolerance directions along surfaces are
told apart by, no longer to rounding, and along an ellipse or a spline
as well as a line or a circle. Edges on ellipses and on splines that
close on themselves now sweep their own sheets there too.

A chamfer or fillet can now follow a rim where two round bumps meet at
an inward corner. The far side of the plate was mistaken for an edge
crossing the miter (#1097).

A fillet beside a pocket, a slot or a post is refused where it would run
straight on past a rim its ball should ride, and no longer puts a roof over
the pocket or cuts under the post (#1049).

Chamfers on a flat face now meet across a slight inward kink where a
round joins a straight side or another round (#1098).

Chamfers that close a corner flat are built where one of the edges there is
too short for the corner's plane to meet it, as beside a slight kink, as long
as the points where their bevels cross on the corner's faces lie on those faces
(#1066).

Three chamfers at a convex corner of two planes and a cylindrical outer
wall can now meet at a point or close flat. The flat cuts the bevels at
the three crossings of their contacts on the faces (#1102).

A short edge of a carved sweep that runs from a swallowtail's tip to a
corner standing within the tolerance off its sheet is drawn on its face
no nearer the sheet than its ends are, so the face's border no longer
turns back across itself there, and a seam round a near miss is taken
where it runs as one edge with no crease.
`sweep::solid` refuses a sweep of a body that is not convex, moved by two
turns at once or along a path, as soon as carving it has failed. It went on to
unite what each face sweeps, which took minutes and built none of the sweeps
known to fail so. A body or a motion carving does not take is still built that
way.

A shallow cylinder cut can be fitted where both parameter lines of
a spline patch run nearly along the cut (#1043).

Imprinting again pairs two rational spline faces of one cylinder written
from different angles, whose parameters follow each other by a Möbius
map, and no longer widens the guard of a projected trim past its ends
where the trim's parameter runs unevenly across the face (#1039).

`boolean::imprint_within` imprints parts modelled separately whose faces meant
to touch lie up to a contact tolerance apart, each a fit of its own. A face
within the tolerance of its mate's surface is laid on it, its edges keeping
their distance from it as local tolerances. The distance is bounded over the
whole face, and a face not shown to lie within the tolerance is refused. Faces
that touch through one another take one surface. A face spanning two faces of
its mate, or staggered from its mate, is first cut along its mate's outline.
`Glue::Off` is refused with a tolerance (#999).

Filleting a straight rim and a circular one that meet at a slight
outward kink takes milliseconds again. The crease follows the crossing
of the offset line and circle even where the two rounds all but
coincide (#1100).

Rounding a leaning rod's foot across a wall and a cylindrical deck
keeps the round's contact with the deck as the radius varies (#1045).

A straight fillet can now miter into a circular rim at one end and
stop on a rounded upright at the other, provided the upright's cut
stops short of the miter (#1101).

Uniting a thin pushed ring with a stepped shaft keeps the seam and
rim of the inner wall separate where they nearly touch (#1041).

Projecting a point onto a NURBS curve of many spans, and asking whether a point
lies on a face's boundary, skip the spans that lie too far away to matter. Rays
cast at a helical spring take about a third of the time (#1070).

Intersecting a torus with a swept spline wall can find their tangent
parallel even when the starting points lie on other branches (#1034).

Short steps along a spline edge on a cylinder, or another surface with an axis,
skip the exact angle test, as those along a line or a conic do. Drilling 36
cross holes in a rod takes about 60% of the work (#1033).

Asking whether a point lies inside a face with many holes looks only at the
loops around it. A drawing of plates full of holes takes about a quarter of the
time (#1070).

Counting crossings to locate a point in a face now skips curved trims and
individual chords too far above or below the point to matter (#1129).

A ray that grazes the outer rim of a torus within the tolerance always
touches it there, so a drawing no longer shows scraps of an edge that lies
behind a ring or a round, on the line of its outline (#1070).

Two spline surfaces meeting along separate curves near a saddle no
longer join those curves where the gap is smallest (#1029).

Intersections of a cylinder and a spline patch start their walks on the
patch in either operand order (#1022).

Fitting a cylinder cut can follow the curved branch when the first
point lies just beyond a saddle on a spline patch (#1026).

Work for a single thread now runs without asking the system how many threads
it offers, which speeds up meshing small bodies (#1129).

Two round bars joined end to end a few nanometres to 0.1 µm out of line,
such as a bent tube with an end run whose plane is rounded, can be meshed.
The chords along the thin crescents between their ends no longer cross
where the edges do not (#1090).

Intersecting a ray with a spline face now queries the surface's Bézier patch
tree directly and reuses the solved surface parameters instead of projecting
each crossing point back onto the surface (#1070).

`overlap` and `meeting` find a solid whole inside another wherever it lies. A
ray out through an edge or a corner of the outer one's mesh was counted twice, so
some were called apart, and some in a void were called held. For the same reason
`swept_contact` could pass over a wall when its ray touched an edge (#1024).

An axial view of a thread is faster. For a solid with one shell, `scene` and
`hidden_lines` omit the search between turns that project to concentric
circles. They keep the cuts for visibility near a second cylindrical wall
or a second shell (#1154).

Drawing a scene stops looking along a line of sight at the first face that
hides the point, so scenes of stacked bodies are drawn sooner (#1070).

Imprinting crosses the edges of each pair of contact faces, where one edge is a
spline, and locates the pieces that may cut a face across where the face's
surface is not analytic, ahead on several threads, from copies of the curves
and frozen copies of the faces, with the same result as on one thread (#982).

Where a cylinder touches the end of a spline patch, a tight cluster of
points no longer makes a cut turn back and lose its end (#1008).

Checking a solid searches where its edges meet a surface of revolution, an
extrusion or a ruled surface on several threads, as it searches spline faces,
with the same result on any number of threads. The check that ends an imprint of
a torus cut into sectors from a spline profile no longer runs those searches one
by one (#982).

Fitting the intersection of two spline patches checks for drift across
the curve where the patches cross at a shallow angle (#1021).

Drawing outlines and evaluating surface derivatives on NURBS and other curved
faces is faster (#1070).

`draw::scene` and `draw::hidden_lines` draw the outline of a cylinder or cone
that runs along the face's seam. A boolean can leave the seam a rounding away
from where the face's angle starts, and an outline exactly there counted as off
the face: a bolt seen from the front had one side of its shank missing.

`draw::scene` and `draw::hidden_lines` draw the outlines of a torus whose tube
reaches its axis or passes it, as they do a ring torus's. They drew none, so a
dome turned from an arc centred just off its axis had no outline at all.

Drawings find where lines, circles and ellipses cross from their equations,
not from their chords. A short stretch of an edge that a curved edge just
covers is no longer drawn as visible, and many concentric rims seen face on
are drawn more than 100 times faster (#1070).

Drawings look for the edges near each edge in a tree of boxes instead of
trying all of them, so a scene of thousands of small parts no longer spends
its time on pairs that lie apart (#1070).

`face_area` and `volume` keep a trim loop closed when a short edge runs
close to a side of a spline patch but ends off it in parameters (#978).

Preparing rays on a body with both analytic and curved faces now meshes only the
curved faces while bounding each analytic face with a single box, and prunes
seed triangles in the plane across the ray before distance checks (#1070).

`face_area` and `volume` close the gap from a spline trim to its vertex
near a fold when the whole step stays within the linear tolerance, even
where it crosses a knot of the surface (#1014).

Intersecting a line or ray with an extruded spline face now skips profile spans
outside the plane or ray range, reuses the profile crossing's surface
parameters, and no longer reports a coplanar ray segment past the profile as
lying on the surface (#1070).

Drawing a scene with repeated congruent bodies now builds ray structures once
per unique shape, prunes visibility queries through a view-space box tree of
bodies, and avoids cloning bodies into a combined solid (#1070).

Drawings look for the crossings of two curves only where the two come near
each other. Many concentric rims are drawn 50 to 200 times faster, and other
long curves at fine tolerances up to 50 times faster (#1070).

Drawing a scene with enough work now runs stroke extraction, face outline
tracing, ray setup, and visibility checks across available threads while keeping
identical output (#1070).

Intersecting a ray with a spline face is faster and allocates less, speeding up
scene drawing and ray casting on curved bodies (#1070).

Drawing scenes with curved spline faces traces and trims their outlines faster
while keeping outline chains deterministic (#1070).

When a tolerant STEP read replaces an edge's curve between two faces,
it no longer uses the old curve's pcurves with the new parameter (#993).

Drawing a scene now looks for the places where its edges and outlines cross on
all available threads where there are many, and skips redundant straight-edge,
chord-tree and ray-traversal work on one thread as well. Plain-block drawings
take about half the time on one thread, and with ten cores a drawing of many
plates, filleted blocks or housings takes between two thirds and a quarter of the
time (#1070).

`draw::scene` and `draw::hidden_lines` draw the outline of a spline face where
it runs along a crease in the face, as on a lofted tube seen square to its plane
of symmetry or a loft over a spline with a corner in it. It was left out (#974).

`boolean::split_faces` cuts chosen faces of a solid where a sheet or another
solid meets them and leaves the solid whole, so a later operation can work on
part of a face. Each piece keeps its face's names, and faces not listed are not
cut. It returns `SplitFaces`: the solid, and the input face each of its faces
comes from (#665).

Face integrals account for a short stretch held to a spline side even
when the end of the trim's parameter table rounds just inside it (#979).

A shallow cut along the edge of a spline patch can continue from
the other patch when the predicted step leaves the first (#1005).

At a tangent end shared by a cylinder and a spline patch, fitting
the intersection keeps closely spaced points on the curved arm
instead of swinging onto the other arm (#1016).
`sweep::solid` sweeps a drum, a cone or a chamfered drum along a slide, a turn
or a screw however close its seam lies to the line the motion grazes it along:
the seam is turned off that line first, and where that sweep is refused the
body is tried as it is drawn. It was refused from about 1e-10 mm to 3e-4 mm
off. A pointed cone whose seam lay within about 0.01 radians of that line, and
a ball grazed near its poles, could lose a sliver of the sweep, or all of it,
without an error. A seam that a notch holds, or that a hole through the drum
keeps from being turned, is slid the hair onto the line instead.

An intersection walk stops at the slit of a spline wall that nearly
closes, even when the slit is narrower than a step (#1017).

Tracing the intersection of a swept spline and a cylinder now keeps
nearby branches separate where they run together in space but in
opposite directions on the spline. A ring torus grazing a spline
along a parallel returns that tangent arc (#874).

A stalled intersection trace no longer jumps to a spline boundary
across a reversal of the intersection tangent (#874).

A spline ending tangentially along a cylinder now keeps the shared
boundary while tracing separate crossings of the same surfaces (#958).

`Region::fillet` now follows both edges at an inside corner beside an
arc. It could round the corner on the wrong side or refuse a fillet
that fits (#1106).

`check` reports an elliptical edge whose image jumps between sides of
a circular extrusion without reaching its outline (#935).

Two polynomial spline faces that cross along a common side with the
same parameter can keep the full side through an isolated tangency (#977).

Tracing from a cusp on a folded spline follows both arms without
skipping a nearby second cusp (#976).

A shallow intersection reaching a spline boundary can now end on its
known tangent vertex instead of missing it after the walk stalls (#967).

Fitting the intersection of two spline patches can follow a curved
boundary where a chord leaves the patches (#960).

Moving a face keeps an unchanged spline edge's image on a neighbouring
nonperiodic face when the rest of its loop is rebuilt (#1011).

Where a cylinder and a spline patch meet at a known saddle, a trace
can end on the crossing instead of changing branches in one step (#1007).

Merging grazing meetings on an edge keeps the adjoining pieces joined,
so a ring touching a splined bore retains its full seam and volume (#930).

Two spline patches can meet tangentially along one patch's boundary
and cross elsewhere even when their knot spans differ (#962).

Tracing a shared line along a spline boundary keeps distinct crossings
apart whichever surface is first (#983).

When the faces around a contact edge cannot be ordered at a thin tip,
the two face fans at its other end can settle the pairing (#964).

Fitting a shallow plane cut across parallel spline rulings follows
the plane's intersection with the rulings (#1001).

A face that returns along a radial edge can keep a spline image
instead of projecting both uses onto one sheet (#1010).

When merging nearby splits on a curve widens a vertex, the Boolean
now checks whether it covers another neighbouring split (#952).

Coincident edges can keep a spline trim that reaches past the last
knot, where replacing it by projection left an open loop (#972).

`Region::fillet_at` rounds one corner by its position, even where the same
two edges meet at more than one corner (#1108).

`sheet::from_piece` makes a sheet of one face from a `sew::Piece`, so a caller
with a surface of its own, such as a B-spline fitted to measured points, can
have a face of it. A loop more than the linear tolerance off the surface is
refused as invalid. `sew::sew` refuses a piece with no loop as invalid too,
where it panicked (#666).

`mesh::tessellate_faces` meshes some of a body's faces, for a viewer zoomed in
on a few faces of a large body. It needs no sheet of them, so it also takes
faces that meet at an edge more than two faces use, and each face has the
triangles `mesh::tessellate` gives it (#937).

Cutting a spline face keeps the two sides distinct beside a pinch,
including where a short edge ends between different faces (#931).

A Boolean cut away from a thin tip keeps its two edges distinct
instead of folding them into one edge with four uses (#951).

Beside a spline fold, a cut can join two images within the vertex's
own tolerance, including on a rational patch (#985).

A nearby sheet whose projection misses an edge no longer counts as
a second image of the edge at a fold (#968).

The fold search can separate long spline strips lying side by side
even when their bounding boxes overlap (#1002).

An edge projected from a spline fold can leave the domain side into
the face, keeping the area and volume of a solid read from STEP (#994).

When projection stalls beside a spline fold, the STEP reader also checks
the file's image on the bounded patch before replacing an edge (#997).

`edit::offset` shrinking a plate past the height of a step keeps the
round centred on the foot of the step and trims it at the new top (#1095).

`edit::offset` can shrink a block with rounded edges and a shallow blind
bore even when the round's slab cannot be built (#902).

`edit::move_faces_by` can translate a through bore into an open notch
where it crosses the outside wall (#907).

A shaft shoulder moved into a coaxial round groove trims the groove
as the cylindrical land disappears (#914).

The search for self-crossings along a spline's boundary can follow the
edge in the surface parameters beside a fold, as on a worm thread (#932).
It also recognizes a separately fitted spline edge that follows the
boundary within tolerance, even with different knots or direction.
Beside a cusp the search follows the two sides of the fold until their
bounds separate even where their parameter boxes are no longer neighbours.

The validity check can prove that a short edge leaves a spline fold
at its endpoint without thousands of nearest-point searches (#950).

Checking for a crossing under a fitted intersection or a polynomial
spline side uses its spans to rule out separated patches near a fold (#965).

`boolean::imprint` proves two copies of one spline profile lie on each other
when the profile has many knots and lies far from the origin, as neighbouring
layers revolved from one profile write it. The rounding allowed for their
control nets grew with the square of the coordinates and passed the tolerance.
They have been refused since 2.6.0 (#924).

`boolean::imprint` proves a revolved or extruded spline face lies on its twin
when the face covers its whole profile. The bands guarding its curved trims
reach past the profile's ends, where the face has no points, and the twin was
refused for not reaching there. Such faces have been refused since 2.6.0 (#924).

A boolean can now cut a flat floor within the tolerance of a hole's rim where
the rim turns back on a shallow bore. The floor's curve on the bore was not cut
where it leaves the bore's face into the hole, and the cut failed with edges
used by one face (#891).

Projection onto a circular extrusion uses its elliptical outline along
the rulings, keeping the two sides of a thin oblique slot end distinct
when cutting a plate (#934, #935).

`boolean::imprint` proves a face of a surface of revolution lies on a spline
surface that writes the same turn as rational quadratic arcs at knots of its
own, as revolved faces are often written in files, either way round. The turn
was written at other knots and the two could not be compared. A spline face
over its whole domain is also proven on its twin: the bands guarding its curved
trims reach past the domain, where it has no points, and were taken as part of
it. Such pairs have been refused since 2.6.0 (#924).

`Region::profiles` now reports a hole left outside every outline, as when
a fillet cuts away the corner that held it. It used to drop the hole
without warning (#1107).

Revolving an arc tangent to the axis now keeps the pole of a horn torus
when placing the sketch away from the origin, including in STEP (#897).

The STEP reader again refuses undefined spline names such as
`UNIFORM_B_SPLINE_SURFACE` as unsupported, as it did before #391. The STEP
name for that surface is `UNIFORM_SURFACE` (#900).

An inward shell of a prolate spheroid now trims the folded ends of its
cavity at the axis beyond the tips' radius of curvature (#912).

Growing a solid past the height of a cylindrical post clips the round
about its original rim where it meets the grown base (#896).

A fillet round the rim of two overlapping discs now runs far enough
past each corner for its contact arcs to meet (#1096).

A variable round can end on a sphere centered at the apex of its
rolling cone, which clips the contact lines (#916).

`draw::scene` and `draw::hidden_lines` cut an edge where the outline of a
curved face beside it ends on it. The outline could stop beside the edge, and
the edge, such as the rim of a coped post, was then drawn hidden or visible
well past the point where it turns away from the viewer (#892).

`draw::scene` and `draw::hidden_lines` also cut an edge or an outline where
it crosses itself in the drawing. The far part of a coped post's rim, which
passes behind the near part, was drawn visible past that crossing (#917).

`draw::scene` and `draw::hidden_lines` cut an edge or an outline each time it
passes over the end of another in the drawing, not just once. A hole's rim seen
edge on, half covered by a disc, was drawn visible under the disc on one of its
two halves, or hidden past it (#893).

`sew::sew` matches circular boundaries whose pieces put their seams
at different angles (#903).

Booleans can retry a failed cylinder crossing without redundant
rational arc joins and with free seams away from the crossing (#911).

`sweep::helix` no longer leaves a vanishingly short edge when a pipe
ends just past a whole turn (#901).

A disk swept along a smooth closed path now shares its seam instead of
leaving coincident end caps, even when the frame returns rotated (#915).

Thickening a surface of revolution keeps its circular parallels exact,
so the ruled rims can be written to STEP (#913).

Meshing a long thread is faster. Each step along a spline edge on a cylinder,
or another surface with an axis, read all of the edge's control points, so the
time grew with the square of the number of turns (#936).

Writing a STEP file works out each pcurve on an open spline face once, not up to
three times, and a finer fit of one keeps the points it has. A threaded rod takes
about a third of the work. The last digits of a fitted pcurve, and of a spline
face's net, which is cut to its pcurves, can change (#1020).

## 2.6.1

A boolean can now cut a pin whose flat floor meets the crease on a lofted
bore's top in a sharp V; it failed with edges used by one face. A curve that
ends on a spline face's crease could be fitted there to the direction of the far
side, and now runs along its own (#868).

Filleting every edge of a convex polyhedron can now round away a face,
including a clipped corner or the top of a tapered block (#883).

`edit::shell` can hollow a nearly complete ball at its flat cut when the
inner sphere lies entirely below the cut and the opening seals (#881).

`edit::offset` can shrink a shallow blind bore even when the remaining web
is too thin to classify the overlapping slabs of the cut (#882).

`edit::offset` shrinking a solid past the depth of a blind bore keeps the
round centered on the bore's original floor edge and clips it at the new
top. A shallow bore could come out too wide (#877).

`loft::loft_developable` accepts equal circles on perpendicular planes
with distinct centers on their common line less than a diameter apart.
This includes the oloid (#888).

`measure::volume` keeps more digits for a thin pipe swept along a helix.
Evaluating the derivatives across a tiny section far from the origin could
lose enough precision to shift the volume by several parts per million (#878).

`edit::offset` can grow a Meissner body, opening the poles of its spindle
patches into arcs on the new spherical corners (#887).

## 2.6.0

`step::write`, `step::write_with` and `step::write_faces` write an arena of
sheets, whose shells are in no solid, as one part's surface model: a
`SHELL_BASED_SURFACE_MODEL` under a `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`, an
`OPEN_SHELL` for each sheet with a boundary and a `CLOSED_SHELL` for each
without. `step::write_assembly` and `step::write_assembly_with` write a part of
sheets the same way, its colour styling the surface model. Any sheet was refused
before. An arena of solids and sheets is still refused, and `step::read` reads
solids alone, as before (#775).

`Brep::set_face_names` is public. It replaces the names of one face, given by
its id, so faces that carry the same names, or none, can be named apart.
`Brep::rename_faces` can't do that, since its closure sees a name and not the
face (#770).

`step::Import` has `edge_sources` and `vertex_sources` beside `face_sources`:
the `EDGE_CURVE`s each edge was read from, each a `step::EdgeSource` with its
id and whether the edge runs against it, from its `edge_end` to its
`edge_start`, and the `VERTEX_POINT`s each vertex was read from. An edge or
vertex the read joins from the two sides of a contact lists both, the kept one
first, and both halves of an edge it splits list it. An edge or vertex the read
makes, such as a seam or a pole, has none. Like `face_sources`, the ids name
instances in the file read only: the same solid written again may number them
otherwise.
`Import::body_copy` copies one body into a `step::BodyCopy` that gives, by the
copy's ids, the import's id of each face, edge and vertex it copies, so each of
the import's tables by id reads through it (#772).

`step::Body` has `material`, a `step::Material` with an `id` and a `name`: the
material of the product whose shape holds the solid. It is read from a
representation named `material name` of a property of the product's definition
or of its shape. The descriptive item's name is the `id` and its description the
`name`; where one of the two is empty, both are the other (#562).

`step::read` reads a face that is the whole of a ring torus, or of a profile
turned a whole turn that closes on itself or has both ends on the axis, when the
file bounds it by a vertex loop alone. It gives the face the seams the kernel
makes for it. Such a face was refused as one without bounds before (#800).

`sweep::solid` carves a sweep it cannot build from the faces the body's own
faces and edges sweep: cells say which of them form the wall where, and the
faces are built on their exact sheets and held against every cell. A body that
is not convex, such as a slotted rod or a block with a hole through it, moved
by two turns at once, gives a solid in some seconds; such a sweep was refused
before, or ran for minutes. Such a body is carved first where parts of its
sweep would have to be united, so the faces of a sweep that was built before
may be split at other places. A refusal says why neither way gave a solid.

`sweep::solid` measures a body once where it asks, face by face and instant by
instant, whether the motion keeps a face in its own surface. It boxed the
whole body anew for each face at each instant, which on a body of a thousand
spline faces was most of the time its sweep took to start.

`sweep::solid` finds where a spline face grazes its sweep far sooner where the
face slides nearly along itself, as a worm thread turned about its axis does.
The search for the face's grazing curves as a graph runs along both of its
parameters side by side and takes the first proved, bounds the rate to the
second order in the motion, and halves a box along the motion where that is
what loosens the bound. A hob thread that took three minutes to search takes
under two seconds. The search also reads the motion's twist once for each
stretch of instants its boxes share and measures each polynomial once a box,
which more than halves the time of a search that opens millions of boxes. An
extruded spline face keeps its exact grazing curves wherever they are a graph
along its rulings, as before, however soon the other graph is proved.

A face turned from a spline whose parameter runs into the thousands, as one
parametrised by its length in mm does, is boxed whole. Its box held only its
edges, so a STEP read refused a void inside such a shell as lying outside it,
and a difference refused or dropped one (#802).

`sweep::solid` sweeps a body with a torus, sphere, spline or extruded spline face
along `Motion::Along` an open spline path. It refused every such sweep before,
naming a motion along a path whose velocity has no bound. A torus standing so
that it grazes along one whole meridian for the whole motion is still refused.

`sweep::solid` sweeps a right prism whose motion only turns it about lines
along its axis, at one rate that is not zero, and slides it across the axis, as
the prism over the flat region its outline passes through, whether the outline
is convex or not. A plus-shaped cutter turning in mesh with a wheel gave a
solid that passed through itself; a square on a planet carrier took seven
seconds and now takes a tenth of one.

`sweep::solid` fits the face an edge sweeps exactly along the edge where the
edge's curve is a spline, rational or not, or the crossing of two surfaces: the
face keeps the curve's own knots and weights. Such a sweep could fail with a
swept surface's fit not reaching its tolerance.

`sweep::solid` sweeps a ball along a motion that turns the way its center moves,
read in the ball itself, by more than its axis can stay clear of: the motion is
cut into stretches and the ball is swept over each with its axis along the way
the center moves there. Such a sweep was refused before, naming a sphere whose
grazing circle runs over a pole.

`sweep::solid` reads each grazing curve of a spline face on its own where the
face has several that run the same way, as a thread's flank that winds more
than once round the motion's axis has. They were read as one curve that jumped
from one to the other, and the sweep failed with a swept surface's fit not
reaching its tolerance. A curve is also carried on smoothly past where its face
holds it, where the surface fitted to its sweep reaches past the face, and a
grazing curve that crosses a sharp corner of a face is traced across it.

`step::read` reads a ball with a hole in its side, such as a flat cut or a bite
taken out by another ball, when the file marks a pole with a vertex loop. It is
the whole sphere less its holes. It was read as a cap closing on that pole
before, and refused (#804).

`measure::face_volume` gives a face's share of its solid's volume about a
point the caller chooses: the signed volume of the cone from that point over
the face. Over a closed shell the shares sum to its volume, whatever the point
(#811).

`boolean::imprint` imprints two faces that lie on each other wherever either
covers the other, though neither lies wholly on the other's surface, as spline
patches cut from one surface with staggered windows. They were refused before
(#807).

`boolean::imprint` tries the pairs of faces that may lie on each other, and
checks the parts it returns, on as many threads as the machine offers, with the
same result on any number. It ran on the calling thread alone before (#809).

`step::read` heals edges on surfaces of revolution several times faster, with
the same result. A projection onto such a surface sampled its whole curve again
for each point, and placed every sample on the surface to find the nearest. The
samples are now read once for all the points a healed edge projects onto its two
faces, and only those that may be the nearest are placed on the surface. A
21-solid assembly of sectors cut from revolved spline profiles reads in 4.6 s
instead of 21 s, and in 46 CPU seconds instead of 274 (#810).

`draw::scene` and `draw::hidden_lines` draw the outlines of ruled and spline
faces from any view, and of a face turned about an axis seen off that axis and
off square to it. They drew none before. A ruling along which the line of sight
grazes a ruled face is drawn as a line, and its piece gives that line as its
`curve`. The other new outlines give none, as a ring torus's seen obliquely
does. They fail with `Error::Numerical` on a ruled face whose ends share no one
parameter, as a line ruled to a circle, and on a turned face seen so whose
meridian can't be cut at its knots, as past a spline's end. Both were drawn
before, without an outline. `ctx::draw::scene` can cancel the search for a
spline face's outline, which fails with `Error::Numerical` where its finest
pieces leave a point of it unresolved (#773).

`sheet::along_curve` sweeps an open or closed run of named segments along a
curve, as `sweep::along_curve_with` sweeps a profile and under its rules for the
sketch, frame, twist and scale, and returns the walls as a sheet without caps.
The run is checked and named as in `sheet::extrude`, and each face fronts along
its segment's tangent crossed with the sketch normal, carried along the path. On
a straight untwisted path square to the sketch it is `sheet::extrude` (#771).

`sheet::loft` lofts a sheet between runs of 3D spans, as `sheet::fill` takes
them, ruled or smooth as `loft::loft` builds its sides. The runs are all open or
all closed, pair span to span from their first span, and span `i` gives face `i`,
named `side`. Each span is followed as given, nothing is turned, and each face
fronts along its run's direction crossed with the direction across the runs.
Runs of different counts are refused as unsupported (#771).

`loft::loft_with` takes `EndCondition::Tangent`, an end whose sides leave the
section along the faces beside it. Its `TangentEnd` holds one list of surfaces
for each loop of the section's profile, in the profile's order, with one surface
for each segment of the loop: a plane, cylinder, cone or sphere. Along a
segment the sides leave square to it in its surface's tangent plane, and at a
vertex along the line where the two surfaces meet, so a loft from a face of a
solid, given the surfaces of the faces across that face's edges, continues them
with no crease. That the sides leave within the angular tolerance of each
surface's tangent plane is proved over every knot span, not only checked at
points. A tangent end beside any other surface is refused as unsupported (#774).

## 2.5.0

`boolean::imprint` takes `Glue::Partial` and `Glue::Full`, the caller's promise
that the parts share no material, which skips the test for it. `Glue::Partial`
gives the contacts `Glue::Off` gives. `Glue::Full` gives only those where two
faces lie on each other whole, and cuts no face. A false promise is not detected,
but faces of two parts that share material lying on the same stretch of a third
are still an error (#454).

Chamfers follow the intersection of two cylinders or cones across a seam.
Fillets and chamfers can run past short spline spans, but not past a corner
where a closed spline meets itself (#734, #736, #731, #716).

Fillets can cross both ends of an earlier round, meet across the flats of
a double-D rim, and fill a groove where a straight wall meets a round post
(#755, #717, #753).

`move_faces_by` can move an end inward into a bore that splits the end in
two. `offset_faces` can move a spline wall with a rounded rim (#726, #721).

Booleans find both rays of intersection of two transverse cones that
share an apex (#728).

Nearest-point searches on spline surfaces use fewer temporary arrays when
bounding the distance and subdividing patches (#690).

Growing a shallow blind bore until its floor rises past the rim keeps the
round centred on the original rim and trims it at the raised floor (#687,
#686).

Growing a blind bore shut on a supporting plane no longer requests slabs
of unrelated corner rounds (#685).

## 2.4.0

`boolean::imprint` cuts the faces of separate parts where they lie on each
other, keeping each part a solid of its own, and `ctx::boolean::imprint` is its
twin under a context. It returns `Imprinted`: one arena per part, the input face
each output face comes from, and each `Contact` with its paired edges, so the
two faces of a contact share curves and end points. `Glue::Off` is the only mode,
and refuses parts that share material. Planar, cylindrical, conical, spherical
and toroidal contacts, and swept and spline faces that lie on each other, are
imprinted.

`loft_with` takes `EndCondition::Natural`, a natural cubic end with no tangent
given, and `LoftOptions::parameters`, the parameter of each section along the
loft, strictly increasing.

`fillet_with` builds `RimOther::Extend`, which runs a round's face on past a rim
and limits it to the side of the face beyond, and `FilletOptions::keep`,
`Fallback::Refuse` and `Law::Cubic`. `chamfer_with` builds `Corner::Point`,
`Corner::Flat` and `Measure::AlongFace`. These returned
`Error::Unsupported` in 2.3.1.

A fillet can continue down the tangent crease of two earlier rounds, and a
straight fillet or chamfer that ends on a spline wall is trimmed on that wall.

`offset` can grow a blind bore shut in thin stock and in blocks whose
outer rounds nearly meet, keeping the dimple where its depth exceeds
the linear tolerance.

A rolling-ball fillet can now cross onto a tangent face and back
between two scan points when fitting finds the short contact.

Chamfers and fillets that share a face can now meet across a concave edge
between walls that are not both planes, such as a block's side against a
cylinder's wall. The two blends meet along the curve where their surfaces
cross, where both reach that edge at one point. Where they reach it at
different points the call returns `Error::Unsupported`.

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
