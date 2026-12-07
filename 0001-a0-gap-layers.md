---
title: "Ending boundary layers in a narrow gap so that one row of volume elements fits between them"
number: KC-DISC-0001
author: Kabuto CFD
date: 2026-12-08
licence: CC BY 4.0
---

# Ending boundary layers in a narrow gap so that one row of volume elements fits between them

**Kabuto CFD, technical disclosure KC-DISC-0001**

This document is published so that the method it describes is available to everyone. It describes a rule
for the height of the boundary layers (prism layers, inflation layers) grown from the two walls of a narrow
gap in a volume mesh for computational fluid dynamics. Any person skilled in meshing can apply it from this
text alone.

## 1. Field

Volume meshing for flow simulation: unstructured meshes with layers of thin cells grown from walls
(prisms, or polyhedra stacked in columns) and a core of tetrahedra, polyhedra or other cells filling the
rest of the domain.

## 2. The problem

Where two walls face each other across a gap of width `d` (two plates, a fin and its neighbour, a wheel in
its arch, a radiator's passages, the clearance of a rotor), the layers wanted on each wall, of total height
`H`, do not fit when `d < 2H`. A common rule caps the layers of each side at a fixed share of the distance to
the opposite wall, for example 0.4 `d`, which leaves 0.2 `d` between the two layer tops.

The space left between the tops has to be filled by the core mesh, whose elements have a local size `h` set
by the surface size near the gap. Meshers commonly ask for a few elements across a narrow gap, for example
`h ≈ d/3`. Then the space left (0.2 `d` = 0.6 `h`) is thinner than one element: the core mesher has to put
flat tetrahedra there, and the cells made from them are flat or warped. Such cells give faces with high
non-orthogonality, faces that cannot be decomposed into tetrahedra, and cells that stop a flow solver.
The fixed share does not look at the element size at all, so the problem appears wherever the gap is
narrow compared with the layers.

Figure 1(a) shows it in a section through the gap.

![Figure 1](figs/0001-fig1-gap-section.svg)

**Figure 1.** Section through a gap of width `d` between two walls (grey), with layers (blue) on both walls
and the core elements (orange) between the layer tops. The surface elements are `h = d/3` long.
(a) Each side's layers are capped at 0.4 `d`: the room left is 0.2 `d`, thinner than an element, and the
core elements are flat. (b) Each side's layers end so that a room of `c·h` is left (here `c = 1`): one row of
well-shaped core elements fits.

## 3. The rule

At each point `p` of a wall from which layers grow:

1. Measure `d(p)`, the distance from `p` to the opposite wall along the direction in which the layers grow
   (a ray cast from `p` against the surface, for example with a bounding-volume tree), or the distance to the
   nearest point of another wall, whichever the mesher uses for its layer limits.
2. Take `h(p)`, the local size the core elements will have next to the layer top at `p`: the target surface
   size at `p`, or the value of the volume size field there.
3. Choose the room `R(p) = c · h(p)` to be left between the two layer tops, with `c` a constant near 1.
   For a regular tetrahedron of edge `h` the height is about 0.82 `h`, so `c` between 0.8 and 1.2 leaves one
   row; `c = n` (or a little less) leaves `n` rows.
4. Allow the layers at `p` a total height of at most

   `t(p) = min( H, (d(p) − R(p)) / 2 )`.

   Optionally also keep a fixed cap such as `t(p) ≤ 0.4 d(p)` as a safety for points whose rays do not meet
   each other.
5. Build the layers at `p` within `t(p)` in any of the usual ways (section 4.2).

Each wall is treated alike and on its own: no pairing of the facing walls, no matching of opposite faces,
no element or structure that spans the gap. The rule is a continuous function of `d` and `h`, so it needs
no special case at the ends of a gap, at corners or between curved walls: where the gap widens, the
layers grow smoothly back to their full height `H` (Figure 2, left).

![Figure 2](figs/0001-fig2-height-vs-gap.svg)

**Figure 2.** Layer height per side (left) and room left between the layer tops in units of the local
element size (right), against the gap width, for a total layer height `H`, first layer 0.05 `H` and a local
element size `h = min(0.5 H, d/3)`. With the fixed share (dashed) the room is 0.6 `h` over the whole range of
narrow gaps; with the rule of section 3 (`c = 1`) it is one element. Below `d = 2 h1 + c·h` (grey) the first
layers alone fill the gap (section 4.3).

### 3.1 A worked example

`d = 3h`, `H` larger than `d/2`. Fixed share 0.4 `d`: 1.2 `h` of layers on each side, 0.6 `h` of room.
The rule with `c = 1`: `h` of layers on each side, `h` of room. The layers lose 0.2 `h` on each side
(17 %), the core gains a row of elements of the right shape.

## 4. Variants

### 4.1 Splitting the gap between the sides

- Equal split (above), when both walls carry the same layers.
- When the walls carry different layers (total heights `H1`, `H2`, or first layers `h1a`, `h1b`), split
  `d − R` in proportion to the wanted heights: `t1 = (d − R)·H1/(H1 + H2)`, each still capped at its own `H`;
  what one side cannot use goes to the other.
- When only one wall carries layers (the other is a wall without layers, an interface between zones, a
  symmetry plane), that wall may use `min(H, d − R)`.
- Between a wall and a boundary of another zone that will also carry layers, the same split as between two
  walls.

### 4.2 Building the layers within `t`

When `t < H`, any of these:

- (a) all layers scaled down by `t/H`;
- (b) the first layer and the number of layers kept, the growth ratio lowered until the total is `t`;
- (c) the first layer kept, the number of layers lowered (the top layers dropped);
- (d) the first layer kept and the layers above it merged into fewer, thicker cells, so that the cells next
  to the wall keep the height a wall function or a low-Reynolds model was set up for.

### 4.3 When the gap is too narrow for the first layers and the room

When `d < 2 h1 + c·h`, either

- lower the local element size in the gap, `h ≤ (d − 2 h1)/c`, down to a smallest size allowed (the surface
  is then remeshed finer there), or
- treat the gap as closed: join the two walls, or fill the gap as solid, or leave it out of the fluid, when
  `d` is below a threshold such as the first layer height.

Combined with the first variant, the size field and the layer rule are chosen together, so that
`2 h1 + c·h ≤ d` holds wherever the gap is meshed.

### 4.4 Smoothing and checking

- `t(p)` may be smoothed over neighbouring wall points with a limit on its gradient (as layer heights
  usually are), taking the smaller value where two neighbours disagree, so that the room never drops
  below `R`.
- After the layers are built, the distance between the actual layer tops may be measured again
  (top against top), and the layers shortened once more where the tops come closer than `R`.
- `h` may be read from the size field after the gap refinement of 4.3, so that the room follows the
  element size that will really be used.

### 4.5 Kinds of core and of meshes

The rule does not depend on how the core is filled: tetrahedra from a Delaunay or advancing-front mesher,
polyhedra made from tetrahedra (the dual of a tetrahedral mesh), hexahedral-dominant or octree cores
(with `h` the local cell size of the core). The same rule applies in two dimensions, with layers of
quadrilaterals and a core of triangles or polygons, and to layers grown from both sides of a wall without
thickness (a baffle) where it comes close to another wall.

## 5. What it is expected to give

- Fewer flat and warped core cells in narrow gaps: fewer faces with high non-orthogonality, fewer faces
  without a tetrahedral decomposition, fewer cells whose face-area tensor is singular.
- Layers a little lower in narrow gaps than with a fixed share (Figure 2, left), and the same layers
  elsewhere.
- About the same number of cells.

These are the aims of the rule; this disclosure does not report measurements.

## 6. Keywords

boundary layer mesh, prism layers, inflation layers, narrow gap, proximity, layer height limit, layer
collapse, core mesh, tetrahedral mesh, polyhedral mesh, dual mesh, size field, gap refinement, CFD meshing
