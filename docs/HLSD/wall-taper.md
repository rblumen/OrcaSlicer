# Wall Taper — High Level Design

## Purpose and scope

A volume modifier that sets a different wall count from its part changes the
walls in one step at its outline. With the Default transition, the modifier
gets full wall loops of its own around its outline, including inside the part,
so there are walls between the modifier and the rest of the part. The result is
a sudden change in stiffness and a seam at the edge of the reinforced area.

The Tapered wall (no inner loops) transition, the tapered wall for short,
removes those wall loops and grades the change instead. The modifier shares the
walls of its part. Inside the modifier the walls have the modifier's count. Outside it, they return to the part's count linearly
over a taper along the part's surface. The outer wall and the innermost wall stay
continuous across the taper, and walls end one at a time inside the wall. A zone can thicken the walls, or thin them, down to none.

Two options, set on the modifier, control it:

| Option | Meaning |
| --- | --- |
| `wall_thickness_transition` | Default (full modifier loop) (`default`) or Tapered wall (no inner loops) (`taper`), for the change from the part's `wall_loops` to the modifier's. |
| `wall_transition_taper_ratio` | rho: mm of taper per mm of wall thickness changed, 20 by default. 0 keeps the hard step. |

The transition is a region option, but it acts only on a modifier that sets it
itself. It is not inherited from the process, the object, a layer range or an
enclosing modifier, and it does nothing on a part. The settings tab shows the
options only when a mesh modifier is selected.

Painted modifiers are not zone sources: a painted modifier shares its host's
mesh, so its zone would be the whole part. Slicing ignores the transition on a
painted modifier: it gets no taper key and slices like Default, and validation does
not check it.

The top and bottom shells of a modifier taper the same way, by default whenever
its walls do; see [Shell Taper](shell-taper.md).

## The zone and the taper

The zone of a modifier is the part of the part's surface that lies inside the
modifier mesh. A face the modifier shares with the part from inside belongs to
the zone; a face it rests on from outside does not. The signed distance d from
the zone's boundary, measured along the part's surface, is negative inside the
zone. The wall thickness field (`WallThicknessField`) is

    t(d) = w * (N1 - dN * clamp(d / L_t, 0, 1)),    dN = N1 - N0,    L_t = |dN| * rho * w

w is the bead width, N0 the part's wall count and N1 the modifier's.

The taper lies outside the zone, whether the zone thickens or thins. Where zones
and tapers overlap, the thicker result wins: the thickest over the zones that
thicken at a point, else the thinnest over those that thin. Each zone carries
the N0 of the part it lies on, so a modifier spanning several parts gets one
zone per part, each tapering to that part's count.

## Why geodesic distance

The taper follows the surface because the wall it grades lies on the surface.
Distance in XY on each layer would restart on every layer and would not see a
zone on the face above or below, so a taper could not turn a corner or reach a
top face from a side face. Euclidean distance in 3D cuts through the material:
on a thin plate a zone on one face would reach the opposite face. Geodesic
distance along the part's surface does neither, and its iso-lines continue
across edges onto the next face, so each layer's slice crosses the taper where
the surface does.

`SurfaceZoneDistance` computes it with the heat method on the part's surface,
remeshed around the zone's boundary: short edges at the boundary, growing to
longer ones where the distance is read, and only as far as the taper reaches. It
saturates beyond the taper. Where the solve does not reach, such as a second
closed surface of the part with no boundary of its own, the straight-line
distance to the boundary stands in. Whether a point is in the zone is decided by winding
numbers, so the part and modifier meshes have to be closed and consistently
oriented. The distance is accurate to a few percent; it is smoothed where
distances arriving by two routes meet, such as behind the corner of a hole.

The field is built once per object and then only queried, from any number of
threads.

## The solid the distance is measured on

The walls a zone tapers run around the outline of the regions that share them,
which is not always the part's surface: a negative volume cuts a hole whose walls
are on its own surface, a modifier with walls of its own takes what lies inside it
from the shared walls and gets walls of its own, and the walls of a modifier with
walls of its own that a tapered modifier is nested in run around that modifier. So
the distance is measured on the solid of the shared walls, one per part and
volume whose walls are shared (`group_solid()` in `WallBand.cpp`): the part, clipped
to that volume and the modifiers it is nested in, less the volumes that take
from it, each less what inside it keeps the shared walls. `taper_solid()` reads
them off the volume regions as slicing assigns the slices
(`slices_to_regions()`): a negative volume or a later part clips all before
it, and a modifier takes what lies inside it from the regions it has a region
over. Only volumes whose boxes reach the part and the zones' reach are taken, so
with nothing within reach the solid is the part's own mesh and the taper is
exactly that of the part. The [shell taper](shell-taper.md) measures on the
solid of the shell it tapers the same way (`cut_solid()`).

The solid is built with CGAL's corefinement booleans. A mesh that does not bound a
volume as it is, such as an open mesh, one with flipped faces or unwelded
triangles, is first repaired as Fix Model does (`repair_mesh()`), and shells
crossing each other, which the repair leaves apart, are united, as slicing unites
them. Faces meant to be flush with the part's, such as the ends of a hole through
it, are a hair off them once the meshes are transformed in single precision, and
the exact boolean would leave a skin of the part across them; so the volumes are
grown by 5 µm along their normals first, far below what the slices or the
distance's lookup can tell.

Where a cut keeps a piece of the solid's surface apart from the zone's boundary,
the solve does not reach it. There the straight-line distance would carry the taper
through the material across the cut, so the piece gets the wall count of its side
of the boundary instead. Only a piece on a shell of the part that the boundary does
not reach at all keeps the straight-line distance, as without cuts.

If the solid cannot be built, because a mesh cannot be made to bound a volume, the
boolean fails, the volumes that make it up differ between height ranges, or a
painted modifier, which has no mesh of its own, takes from the shared walls, the
distance is measured on the part's own mesh. The walls around the volumes cut from
it then keep the part's wall count, also inside the zone, and a warning reports
such volumes within reach of the taper, by bounding boxes.

## The region merge

A modifier region with a tapered wall must share the walls of its part, or
the stock code would wall its outline. `decide_tapers()` in `PrintApply.cpp`
decides which regions do, and keys their `PrintRegion` with a `TaperKey` holding
the wall counts of the region the modifier modifies and of the walls it shares.
The key keeps two modifiers with the same
config over parents with different wall counts in separate regions, and through
`wall_group_loops()` makes `Layer::is_perimeter_compatible()` group the
modifier with its part, so that `Layer::make_perimeters()` runs one wall
generator over their merged islands and splits the fill area back per region
afterwards. A region with walls of its own that is nested in a keyed one and has
the shared walls' count is kept apart from them by the key as well.

The merge is the reason the other wall settings of the modifier, except Only one
wall on top surfaces and its threshold, must match the part's: regions whose wall
settings differ cannot share walls. A modifier that cannot share the walls of a
part in every height range, from and to the same wall counts, is not keyed there
at all. Its regions are then those of a modifier
with the Default transition, which walls its own outline with its own count, and
a slicing warning says why.

The key is set only where the transition is active: with the Arachne wall
generator and outside spiral vase mode (`wall_taper_active()`). Elsewhere the
modifier keeps the Default transition, and its region is the stock one, so a
project with the options off slices exactly as before. The keys are verified on
every `Print::apply()`, as they depend on more than the region's own config, and
a change of a key alone regenerates the walls.

## The wall band

On each layer, the band of an island is the region within the local wall
thickness t of its contour, measured inward along the contour normals
(`build_wall_band()`). Its inner edge is the wall/infill boundary. The contour is
sampled every w/4; each sample is mapped to the part's surface at the layer's
height, offset slightly outward along its normal so that on a thin wall the
right face is found. Where t is below the thinnest wall the region allows, t is
taken as 0, which is where a taper to no walls ends.

Where the walls of opposite sides would leave a slit narrower than about a bead, as in
a narrow rib, the slit belongs to the band too: infill does not fit in it, and stock Arachne
widens its walls or adds one there. Only tips sharper than Arachne's transition angle count,
so the corners of wide islands stay, and beside a contour without walls the infill stays.

`PerimeterGenerator::process_arachne()` swaps the band in for the island only
where the field changes the thickness, so the stock wall path is untouched
elsewhere. The infill gets the island minus the band.

A zone acts only on the islands of the regions that share the walls it tapers,
in each height range (`WallTaperRegion`), including painted copies of them.
Islands of other parts, and of modifiers with walls of their own, keep their own
wall count where they lie within its reach.

## Why Arachne on a band

A fixed wall count can only step. Arachne fills an arbitrary region with
variable-width beads and decides itself where a bead ends, so a band whose
width tapers gives a wall whose bead count tapers. Arachne treats both edges of
the band as outer walls, so the bead along the outer contour and the bead along
the band's inner edge run unbroken, and beads drop only in the interior of the
wall. The band call raises Arachne's wall count cap so it never cuts the band
short, sets the distribution count to 1 so only the middle bead flexes, and
raises the transition angle above the taper's slope, atan(1 / rho), so that each
drop is one bead at a time even on a steep taper.

Arachne numbers the band's beads from both edges. `wall_band_paths()`
renumbers them by their depth from the outer wall, as stock walls are numbered,
so wall order, seams and speeds behave as for stock walls.

Drop stations are shifted by delta = rho * w / 4 along the surface on alternate
layers (a brick bond), so bead ends do not stack vertically.

## Only one wall on top surfaces

The option wins over the taper, but only on the top surface: the part is
reinforced through its height, and its top shows one wall. The band is laid as
usual, so beside the top surface, and on every layer without one, its walls are
those with the option off. The top surface is the one stock finds, in the area
inside the outer wall (`area_inside_outer_wall()`), which reaches the outline
where a zone has no walls: one wall is a maximum. `cut_band_over_top()` cuts the
inner walls over it with the stock clip, at every Top surface expansion, as laying
new walls around the top surface, as stock does without the expansion, would
change the band beside it. Walls are numbered before they are cut and keep their
numbers, and the outer wall is never cut. What the cut walls leave next to the top
surface goes to the infill with it, as the clip pulls walls back and drops the
ones that mostly run over it.

The topmost layer is all top surface, so there the thickness is capped at one
wall before the band is built. It changes the stock single wall only where a zone
has no walls.

The modifier may set the option or Min width of top surfaces differently from its
part without losing the shared walls. `TaperKey` holds the part's values, which
the regions are grouped by as by the wall count, and for a band the top surface is
found for each region that sets the option, with that region's threshold, and
limited to its slices. The taper lies outside the zone, so it follows the part's
setting. On a topmost layer whose regions differ, the band is cut like on any
other layer instead of capped.

Height ranges may differ in the two settings as well: the taper spans them, and
each range has its own value.

With Interface shells stock counts what lies under another region as top surface.
The regions of a band share their walls, so there only what nothing covers counts.

## Constraints

- **Off by default.** The transition is Default unless set, and nothing is
  keyed or built without a modifier set to a tapered wall, so existing projects
  and profiles slice unchanged.
- **Arachne only.** With the Classic wall generator a modifier set to a tapered wall
  uses the Default transition, and `Print::validate()` warns once per object.
- **No spiral vase mode.** A tapered wall modifier is an error there, also when only a height range of its object turns spiral vase mode on.
- **Consistent settings.** A modifier whose tapered wall settings, part wall
  count or wall compatibility differ between the object's height ranges falls
  back to Default, with a warning. A taper that reaches a range the modifier is
  not in stops there if the part has another wall count or extra walls in it.
- **Only one wall on first layer** keeps its one wall.
- **Extra walls.** Alternate extra wall (with sparse infill) and Extra perimeters
  on overhangs (with Detect overhang walls), on the modifier or its part, make the
  modifier fall back to Default, with a warning. Supporting them would mean
  skipping the taper only on the layers where the option acts.
- **Per-part gradients.** A modifier whose part is kept apart by a per-part
  mixed-filament gradient falls back to Default, with a warning.
- **Closed meshes.** Zone membership uses winding numbers; a zone narrower than
  about the fine edge of the remesh may be missed.

The warnings are raised by `Print::validate()` for configuration errors and the
Classic generator, and by `active_step_add_warning()` in
`PrintObject::make_perimeters()` for the rest, and the GUI shows them as
notifications.
