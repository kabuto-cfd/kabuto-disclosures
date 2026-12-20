---
title: "Choosing the number of boundary layers place by place so that the layers fill a set share of a narrow gap"
number: KC-DISC-0002
author: Kabuto CFD
date: 2026-12-20
licence: CC BY 4.0
---

# Choosing the number of boundary layers place by place so that the layers fill a set share of a narrow gap

**Kabuto CFD, technical disclosure KC-DISC-0002**

This document is published so that the method it describes is available to everyone. It describes how to
choose the number of boundary layers (prism layers, inflation layers) of a volume mesh for computational
fluid dynamics separately for each wall, each part of a wall or each point of a wall, from the width of the
gap the wall faces, so that the layers of the two walls of a narrow gap together fill a set share of it; and
what was measured that gives the share. Any person skilled in meshing can apply it from this text alone.

## 1. Field

Volume meshing for flow simulation: unstructured meshes with layers of thin cells grown from walls
(prisms, or polyhedra stacked in columns) and a core of tetrahedra, polyhedra or other cells filling the
rest of the domain. Internal flows with narrow passages: the gaps between cooling fins, between plates,
between a roller and a wall, in a heat exchanger's core, in a clearance.

## 2. The problem

### 2.1 What goes wrong

A gap of width `d` between two walls is commonly meshed with the layers the rest of the model has: a first
layer of height `h1`, a growth ratio `r` and a number of layers `n`, the same everywhere, giving a total
height `H(n) = h1 (r^n − 1)/(r − 1)` on each wall. When `2 H(n)` is a small part of `d`, the middle of the
gap is left to a few core cells (Figure 1a).

In laminar flow this gave wrong answers on meshes that pass every usual check. Between two plates 3 mm apart
(air, a gap Reynolds number of about 300, walls at a fixed temperature, a developed inlet profile), with
three layers a side (0.40 mm) and three or four core polyhedra between them, the heat transferred was 19 %
and the pressure loss 12 % above the exact solution (plane Poiseuille flow, the Graetz problem). The mesh
had no bad cell by any measure, the heat balance closed, and a second mesh with the surface and the core at
0.7 of the size gave the same wrong answer within 0.5 %. On a plate-fin heat sink with the same gaps the
thermal resistance was 14 % below a reference on hexahedra.

The error is made by the bounded second-order convection schemes of a finite-volume solver in the core
cells: their faces are crossed by the flow at all angles, and what the scheme does at those faces acts as a
diffusion across the gap. It is made in the momentum equation (pressure loss, a flattened velocity profile)
and separately in the energy equation (heat). The layer cells do not make it: their faces lie along the flow
and across the gap. Central differencing on the same mesh removed the error in the simple channel, but is not
a scheme one can rely on in general.

### 2.2 What cures it, and what does not

With nothing changed but the number of layers (Figure 3):

| layers a side | share of the gap the layers fill, `2H/d` | heat against exact | pressure loss against exact |
|---|---|---|---|
| 2 | 0.15 | +32 % | +21 % |
| 3 | 0.27 | +19 % | +12 % |
| 4 | 0.41 | +9 % | +4 % |
| 5 | 0.60 | +2 % | −1 % |
| 6 | 0.80 | +1 % | −0.3 % |

Two layers are worse than three: the harm is in the part of the gap left to the core. Making the core finer
does little: four times the cells (the surface and the core at half the size, three layers) took the heat's
error from 19 to 15 %. Five layers have 30 % more cells than three.

So the layers have to fill most of the gap. But the number of layers that does this for the gaps is not the
number the rest of the model needs, and one number for the whole mesh makes every wall pay for the gaps: on
the heat sink in its duct, six layers everywhere for three made 558 000 cells of 368 000.

![Figure 1](figs/0002-fig1-gap-section.svg)

**Figure 1.** Section through a gap of width `d` between two walls (grey), with layers (blue) on both walls
and the core (orange) between the layer tops. (a) The number of layers of the whole mesh: the layers fill a
quarter of the gap. (b) The number chosen for this gap: the layers fill 0.6 of it and the core keeps a row
of cells.

## 3. The method

### 3.1 Quantities

- `s`: the share of a gap the two walls' layers are to fill together. From section 2.2, `s = 0.6` or more
  for laminar flow; any value between about 0.5 and 0.8 is in the sense of this method.
- `n0`: the base number of layers, the one the model would have without this method (set by the user, or
  from the boundary layer's thickness).
- `d(p)`: at a point `p` of a wall with layers, the distance from `p` to the first wall met along the
  direction in which the layers grow (a ray cast from `p` against the surface, for example with a
  bounding-volume tree), or the distance to the nearest point of another wall.
- `t(p)`: the most the layers may be high at `p`, by whatever limit the mesher has: a fixed share of `d(p)`
  (for example 0.4 `d`), or the room rule of KC-DISC-0001 (`(d − R)/2`, with `R` the room kept for a row of
  core cells).
- `D`: the largest distance treated as a gap, so that open space is not taken for one: a length given by
  the user, a multiple of `H(n0)` (for example 10), or the model's smallest passage times a factor.

### 3.2 The number of layers at a point

At each point `p` of a wall with layers:

1. If `d(p) > D`, or `2 H(n0) ≥ s·d(p)`: `n(p) = n0`.
2. Otherwise the height wanted is `T(p) = min( s·d(p)/2, t(p) )` and

   `n(p) = the smallest n ≥ n0 with H(n) ≥ T(p)`, not above a largest number `nmax`.

   In closed form `n = ceil( log(1 + T (r − 1)/h1) / log r )`.
3. The layers at `p` are built with `n(p)` layers of the first height `h1` and ratio `r`, and limited to
   `t(p)` as always (scaled down, or their upper cells merged).

Each wall is treated on its own: the number at `p` depends on the distance `d(p)` and on nothing else of
the facing wall. The two walls of a gap are not paired, their faces are not matched, nothing is projected
from one onto the other, and the two need not get the same number. The core always remains between the two
layer tops (by `t(p)`).

A worked example: `d = 3 mm`, `h1 = 0.1 mm`, `r = 1.3`, `n0 = 3` (`H` = 0.40 mm, the layers fill 0.27).
`s = 0.6` asks for `T` = 0.9 mm: `n = 5` (`H` = 0.904 mm). As a table for `s = 0.6`:

| `d / h1` | 10 | 20 | 30 | 50 | 100 |
|---|---|---|---|---|---|
| `n` at `r = 1.2` | 3 | 5 | 6 | 8 | 11 |
| `n` at `r = 1.3` | 3 | 4 | 5 | 7 | 9 |

### 3.3 The number by wall or by part of a wall

Instead of a number at every point, one number for each named surface (a patch, a face of the CAD model, a
part) or for each connected set of wall points with `d(p) ≤ D`:

- from a statistic of `d(p)` over the set (its median or mean by area, a low percentile, its smallest
  value), put into 3.2; or
- given by the user for that surface (a list "surface: number"), the method then being the user's own use
  of the table above; or
- proposed by a tool that measures `d(p)` on the input surface before any mesh is made, reports for each
  surface the share `2 H(n0)/d` its layers would fill, and proposes the number of 3.2 with these
  measurements as its reasons; the proposal is applied by the user or, in a variant, by the tool itself.

### 3.4 Where the number changes

Along a wall the number may change from one column of layer cells to the next: where a gap opens into a
wide space, where a surface with one number meets a surface with another, at the end of a fin (Figure 2).

![Figure 2](figs/0002-fig2-count-by-place.svg)

**Figure 2.** A wall (below) facing another across a gap that opens into a wide space. The number of layers
`n(p)` is 5 in the gap and the base number 3 outside it, and goes down by one layer from one column to the
next. The facing wall has its own layers by its own number.

- **A limit on the step.** `n(p)` is smoothed so that neighbouring wall points differ by at most one layer
  (or by `k` layers), taking the larger number in the gap and stepping down outside it over as many columns
  as it needs. The same with a limit per length (one layer per so many first heights or surface edges).
- **What stands at a step.** A column with one layer more than its neighbour has its top cell beside the
  neighbour's first core cell: that top cell's side face is a face between a layer cell and a core cell, as
  the outermost side faces of layers are wherever layers end. With columns of prisms, the core's surface to
  fill then has a step of one layer's height, closed by the side faces (quadrilaterals, or split into
  triangles). With polyhedral layers made as the dual of prisms, the same holds for the dual columns.
- **Without a step in the top surface.** Alternatively the layers' total height is made to vary smoothly
  (`T(p)` smoothed with a limit on its gradient) and only the number of cells a column is cut into changes.
  Between two neighbouring columns with different numbers, a side face of the column with fewer cells is then
  shared by two cells of the column with more, which a polyhedral mesh allows directly and a prism mesh
  allows by a transition cell.
- **Merging instead of dropping.** A mesher that already builds every column with one number and merges the
  upper cells of columns without room gets the same result by building all columns with the largest number
  wanted anywhere and merging, in each column, the cells above its own `n(p)`.

### 3.5 The first height and the ratio

Shared by all walls (above), or per surface: a surface in a gap may keep the first height the wall treatment
needs and take a larger ratio instead of more layers (`r` from `H(n0; r) = T`), or both. For laminar gaps
the first height may itself be set from the gap (`h1 = d/30`, say) with the base ratio and number.

## 4. Variants

- **One wall with layers.** When the facing boundary carries no layers (a symmetry plane, a wall left
  without layers), the wall takes `T = min(s·d, t)`.
- **The share from the flow.** `s` is used only where the flow in the gap is laminar: from a Reynolds number
  of the gap `U d / ν` below about 2000, with `U` given by the user or taken from the flow rate and the
  passage's area; elsewhere `n = n0`. Or `s` is a user's setting per surface, whatever the flow.
- **Together with the size of the core.** Where the gap is refined (a few core cells asked for across it),
  the method is applied first and the core's size in the gap is then set from the room left, `d − 2T`.
- **Together with KC-DISC-0001.** `t(p) = (d − R)/2` keeps a row of core cells; `s` then says how much of
  the rest the layers must take, and where `s·d/2 > t` the layers simply end at `t`.
- **No more than fits.** When `H(n)` for the number asked exceeds `t(p)`, the number is lowered to the
  smallest one that reaches `t(p)`: more layers than fit gave the same answer as that number and a few
  highly skewed faces.
- **Next to a boundary without layers that closes the gap** (an inlet, an outlet, a symmetry plane across
  the passage), a mesher may keep that boundary's own points away from the layered walls by more than the
  gap allows and thin the layers there. To keep the number of 3.2 up to that boundary: that boundary's
  points within the layers' height are placed on the layer levels (its strip beside each wall is
  triangulated or cut so that its edges are the sides of the layer cells), or its clearance from the walls is
  lowered in gaps to the room left between the two layer tops.
- **Kinds of mesh.** Prisms and a tetrahedral core, polyhedral layers and a polyhedral core made as the dual
  of those, hexahedral-dominant or octree cores with layers, two dimensions (quadrilateral layers, a core of
  triangles or polygons), layers on both sides of a wall without thickness.

## 5. What was measured

Steady laminar air, constant properties but for a perfect-gas density (the temperature rises by half a
kelvin), solved with the open-source finite-volume code OpenFOAM (version 14), second-order bounded
convection (linear-upwind with a limited gradient for the momentum, a limited linear scheme for the energy),
polyhedral meshes with polyhedral layers.

- Two plates 3 mm apart, 60 mm long, a developed parabolic profile at the inlet at a mean speed of
  1.6 m/s, walls 1 K above the inlet. Reference: plane Poiseuille flow for the pressure, the Graetz problem
  (marched numerically) for the heat. Hexahedra with 24 cells across the gap are within 0.04 % (heat) and
  0.4 % (pressure). The polyhedral meshes: the table of section 2.2 (first layer 0.1 mm, ratio 1.3, surface
  0.6 mm, core 2 mm).
- Which equation: with central differences for the momentum alone the pressure came right (−0.6 %) and the
  heat stayed 15.6 % over; for the energy alone the heat came down to +2.2 % and the pressure stayed 9.1 %
  over.
- A plate-fin heat sink (five fins 1.5 mm thick and 24 mm high, 3 mm gaps, 40 mm long) in a duct, heated
  from its base, solved with the heat conduction in the fins. With three layers a side the thermal
  resistance was 14 % below the same case on hexahedra; with six layers everywhere (the layers filling 0.8
  of the gaps) within 1 %, at four combinations of duct speed (0.5 to 2 m/s) and fin conductivity (15 and
  200 W/mK).

![Figure 3](figs/0002-fig3-error-vs-share.svg)

**Figure 3.** Between the two plates: the difference from the exact solution against the share of the gap
the two walls' layers fill, with the number of layers a side.

These measurements are of one gap width, one Reynolds number and one first height. They give `s = 0.6` as a
value to start from, not a law; turbulent flow was not measured.
