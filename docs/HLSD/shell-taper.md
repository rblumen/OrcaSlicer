# Shell Taper — High Level Design

## Purpose and scope

A volume modifier that sets a different top or bottom shell from its part changes
the shell in one step at its outline: under a top surface inside the modifier
there are the modifier's solid layers, and just outside it the part's. Around a
reinforced area, such as a bore, the step is a seam through the solid layers and
a sudden change in stiffness.

The Tapered shell transition grades the change instead. Inside the modifier the
shell is the modifier's. Outside it, it returns to the part's over a taper along
the part's surface, one layer at a time. It is the shell counterpart of the
[wall taper](wall-taper.md), and reuses its zone and distance.

Four options, set on the modifier, control it:

| Option | Meaning |
| --- | --- |
| `top_shell_transition` | Match walls (`match_walls`), Default (step at modifier edge) (`default`) or Tapered shell (`taper`), for the change from the part's top shell to the modifier's. |
| `top_shell_transition_taper_ratio` | rho_s: mm of taper per mm of shell depth changed, 20 by default. 0 keeps the step. |
| `bottom_shell_transition` | The same for the bottom shell. |
| `bottom_shell_transition_taper_ratio` | The same for the bottom shell. |

Top and bottom are separate, as the other top and bottom shell options are.
Match walls, the default, tapers the shell when the modifier's own
`wall_thickness_transition` is Tapered wall, with the wall taper's ratio
`wall_transition_taper_ratio`, so a user who reinforces with a tapered wall gets
tapered shells with one setting. It follows the setting, not whether the wall
taper takes effect: the shell taper does not need the walls to share a wall
generator, so it also works with the Classic wall generator, and a wall taper
that falls back to Default leaves the shell taper as set.

As for the wall taper, the transition acts only on a mesh modifier that sets it
itself; it does nothing on a part, a layer range or a painted modifier, and the
settings tab shows it only for a mesh modifier.

## The rule and the taper

The stock projection puts the layer k layers below a top surface (above a bottom
surface), at a Z distance dz from it, in the shell where k < n or dz < T, n being
the shell layer count and T the minimum shell thickness. A zone, the part's
surface inside the modifier as for the wall taper, changes the rule from the
part's (n0, T0) to the modifier's (n1, T1). Over the taper both terms return to
the part's linearly in the geodesic distance d from the zone's boundary:

    n(d) = n1 - (n1 - n0) * t,    T(d) = T1 - (T1 - T0) * t,    t = clamp(d / L_s, 0, 1)
    L_s  = |D1 - D0| * rho_s

D is the shell's depth at the object's nominal layer height. Where n and T move in
opposite directions, the rule of the thinner end also holds, so the shell never
dips below both ends mid-taper. Interpolating the rule rather than a depth keeps
the shell exactly the stock one inside the zone and beyond the taper, whatever
the layer heights. Where zones overlap the thicker shell wins, as for walls. The
details are at the top of `ShellDepthField.hpp`.

## The solid the distance is measured on

As for walls, the distance is measured on the solid of what the zone tapers,
here the shell: the part less the volumes that take from the regions sharing
that shell (`cut_solid()` in `WallBand.cpp`, with the rules, the mesh repair and
the booleans described in [the wall taper's](wall-taper.md#the-solid-the-distance-is-measured-on)).
The regions sharing the shell are those the zone applies to
(`ShellTaperProfile::regions`), so the volumes that take from it are negative
volumes, later parts and modifiers with a shell of their own, each less what
inside it keeps the shared shell. A modifier that only has walls of its own
shares the shell and is not cut, nor is one with a tapered shell, which grades
the shell across its outline (`shell_solid_regions()`). So the taper runs around a hole rather
than straight across it, and the floor of a pocket cut by a negative volume
inside the zone has the zone's shell. Unlike for walls, the part is
not clipped to the modifier whose shell is tapered back to: its outline is no
surface of the shell, and the levels are already kept to the regions with that
shell.

One distance serves both profiles of a zone. Where the top and bottom shells
are shared by different regions, and so are measured on different solids, the
zone is split into one per side. The solid is built separately from the wall
taper's: the regions, and so the volumes cut, generally differ, and the shell's
reach is longer.

If the solid cannot be built, the distance is measured on the part's own mesh,
where it runs straight across the volumes cut from it and does not reach the
faces they make, and a warning reports such volumes within reach of the taper,
by bounding boxes.

## Projection

`ShellDepthField` holds one `SurfaceZoneDistance` per zone, with a top and a
bottom profile. Before the shell projection, `make_shell_levels()` thresholds it
per layer into `LayerShellLevels`: the reach, where some zone decides the shell,
and for each k the area where the rule puts the layer k layers away in the shell.
They are contours, by marching squares, of samples on a 0.5 mm grid.

Both stock projections take the levels. `discover_vertical_shells()` and
`discover_horizontal_shells()` project a surface by the stock rule outside the
reach, and inside it by the level of each k. Inside the reach, the surfaces of
every region are projected, so the shell of a zone carries on below a modifier
shorter than it, except with Interface shells, which keep each region's shells
to itself.

Where no modifier tapers a shell, no field is built, the levels are empty, and
both projections run their stock code.

The lowest top shell layer over sparse infill is an internal bridge, and
`bridge_over_infill()` extends a bridge until it rests on the sparse infill lines
below. So the printed edge of that layer follows the infill grid, up to about
one infill cell beyond where the taper ends it. A short top taper on a coarse
infill can be smaller than one cell. The layers above it, and the bottom shell,
end where the levels put them.

## Regions

A modifier whose shell differs from its part's would build its own shell in its
own region, with the step at its outline. `decide_shell_tapers()` keys the
modifier's region with the shell of the region it modifies (`TaperKey`), and
`PrintRegion::shell_default_counts()` gives that shell, so the stock rule outside
every reach builds it. `shell_projection_counts()` uses it only on a side whose
taper changes something: a modifier with the same shell as its part needs
nothing and is not keyed, and one whose shell differs but is as deep at the
nominal layer height keeps its own, as with the Default transition. With
Interface shells every region keeps its own outside the reach, since a
modifier's own top and bottom faces inside the part lie there.

A modifier nested in another one has a region over each, keyed to different
shells, and gets a zone for each: one tapering back to the outer modifier's
shell, one to the part's. Each zone acts only on the regions of its part whose
shell is the one it returns to, the modifier's regions keyed to it among them,
in each height range (`ShellTaperProfile::regions`), including painted copies
of them. The zones applying to the same regions are thresholded together, and
their levels are left out of every other region's surfaces, which keep their
own shell or take that of the zones applying to them, such as another part's,
or a height range where the part has another shell.

## Constraints

- **Off unless asked for.** Nothing is keyed or built without a modifier set to
  Tapered shell, or set to Match walls with a tapered wall, that changes the
  shell, so existing projects and profiles slice unchanged. Projects saved
  without the options load as Match walls.
- **No spiral vase mode.** A modifier with a tapered shell is an error there.
- **Consistent settings.** A modifier whose shell, or its part's, differs between
  the object's height ranges keeps the step on that side, with a warning, as does
  one whose taper ratio is 0. The top and bottom fall back independently.
