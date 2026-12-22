---
title: "Raising the accuracy of the convection scheme only in the core cells of narrow gaps, chosen from the mesh"
number: KC-DISC-0003
author: Kabuto CFD
date: 2026-12-22
licence: CC BY 4.0
---

# Raising the accuracy of the convection scheme only in the core cells of narrow gaps, chosen from the mesh

**Kabuto CFD, technical disclosure KC-DISC-0003**

This document is published so that the method it describes is available to everyone. It describes how to find,
from a volume mesh alone and before any flow is solved, the faces of the cells between the boundary layers of
a narrow gap, and to discretise convection at those faces with a more accurate scheme than in the rest of the
domain; how the choice is handed to a solver; and what was measured, including where the method falls short.
Any person skilled in flow simulation can apply it from this text alone. It belongs with KC-DISC-0002, which
treats the same error by adding layers.

## 1. Field

Finite-volume (and finite-element, and lattice or other cell-based) simulation of flow and heat transfer on
unstructured meshes: polyhedra, tetrahedra, prisms, hexahedral-dominant and cut-cell meshes, with layers of thin
cells at the walls. Internal flows with narrow passages: between cooling fins, between plates, in a heat
exchanger's core, in a clearance.

## 2. The problem

A gap of width `d` is often meshed with a few layers on each wall and a few core cells between them. In
laminar flow the usual bounded second-order convection schemes then act in those core cells as a diffusion
across the gap, since the flow crosses their faces at all angles. The heat transferred and the pressure loss come
out too large on a mesh that passes every usual check (KC-DISC-0002, section 2).

Between two plates 3 mm apart, three layers a side filling 0.27 of the gap (section 5), the heat was 16.9 % and
the pressure loss 9.2 % above the exact solution. With central differences for the energy equation at every
face the heat was 2.2 % over. But central differences everywhere are no remedy in a real model: on a heat sink
in a duct the run with central differences for the energy in all of the air stopped, twice.

Two things were found that make a remedy confined to the gaps possible:

- **The whole error is made in the core cells of the gap.** Central differences at the faces that touch a core cell
  (53 % of the faces) gave the same heat as central differences at every face, to 0.01 percentage points. The
  faces between two layer cells need nothing: the flow runs along them.
- **Confined to the gaps' core, the more accurate scheme runs.** The heat sink's run that stopped with central
  differences everywhere settled with them in the gaps' core alone.

![Figure 1](figs/0003-fig1-marked-faces.svg)

**Figure 1.** Section through a gap between two walls (grey) that opens into a wide space at both ends; the flow
is from the left. Layer cells (blue) keep the scheme of the whole model. The core cells of the gap (orange) get the
more accurate scheme at their faces. A band where the gap opens (white, dashed) and, in a variant, the gap's first
part (hatched) keep the scheme of the whole model.

## 3. The method

### 3.1 Finding the gap

For each face of a wall (or each point of the wall's surface), the width `d` of the gap it faces, by any of:

- a ray from the face's centre along its normal into the fluid, to the first wall face that faces back (its normal
  within, say, 25 degrees of opposite);
- the nearest wall face that faces back, searched for along that normal in steps;
- the distance to the nearest wall in the opposite direction, from a wall-distance field and its gradient, or from
  the two nearest walls of a cell (their distances add up to `d`);
- the layer columns of the mesh: from a column's top through the core cells to the top of a facing column.

The wall face is in a gap when `d` is at most a length `D`: given by the user, or a multiple of the layers' height,
or found from the count of core cells between the two layer tops (at most, say, 2 to 8), or from the share of the
gap the layers fill (`2H/d` below, say, 0.6: above it the layers carry the solution and nothing need be done).

### 3.2 Choosing the cells and the faces

1. A core cell (no layer cell; where the mesh does not say which cells are layers, a cell that is not much thinner
   across the gap than along it) is in the gap when its centre lies between a wall face of 3.1 and the
   facing wall.
2. Cells within a band of a core cell that is in no gap are taken out: where the gap opens. The band is a length of
   about half a gap width, or one or two cells.
3. A face is chosen when both its cells are in the gap, or one is and the other is a layer cell.
4. Faces of poor cells are taken out: those of a cell with a face above, say, 60 degrees of non-orthogonality, and
   in the same way by skewness, by the ratio of neighbouring volumes, or by any other measure of quality.
5. In a variant the cells near an inlet or an outlet that closes the gap are taken out too, or the gap's first
   part along the flow (section 3.4).

All of this needs the mesh alone and is done once, before the solution starts; on a moving mesh, whenever the mesh
has moved enough.

### 3.3 The schemes

At the chosen faces the convected quantity is interpolated with a more accurate scheme, elsewhere with the scheme
the model has. Which equations get it is chosen equation by equation: the energy equation alone (it repairs the
heat), the momentum equations alone (it repairs the pressure loss and the velocity profile), both, or also a
species' or another scalar's equation. The more accurate scheme may be

- central differences (linear interpolation);
- a linear-upwind scheme, or another of second order, where the model has a bounded one;
- a limited central scheme with a weak limiter;
- a scheme of higher order;
- a mix with a weight `w` between the two schemes: `w` the same at all chosen faces, or rising from 0 to 1 over the
  band of 3.2, or a function of the share `2H/d`, of the number of core cells across the gap, of the angle between
  the flow and the face, of the cell's Péclet number (from the flow as it goes on), or of the face's quality;
- the more accurate scheme from a set iteration on, or with `w` rising over the iterations, from a solution
  that the model's own scheme has brought near.

The opposite is within the same method: a more robust scheme at chosen faces where the model has an accurate one.

### 3.4 The gap's first part

Where a gap begins, the layer of warm (or slowed) fluid at the walls is thinner than a core cell, and the middle
of the gap is still at the inlet's temperature. There central differences swing: core cells came out colder
than anything in the problem (section 5).

**Why cells become colder than the inlet.** Central differences give a face the mean of its two cells. Take a core cell at
the inlet's temperature, 300 K, from which the flow passes into a neighbour that has been warmed to 310 K. What leaves is fluid
at 300 K; the scheme lets it leave at 305 K. The cell loses more heat than the fluid carries, and its own balance
closes only when its temperature has fallen below 300 K. In the cell's equation the neighbour downstream has got a coefficient of the wrong
sign: the cell is no longer a weighted mean of what surrounds it. Conduction between the cells makes up for it
where the cell Péclet number (speed times cell size over thermal diffusivity) is 2 or less; in the core
between the plates of section 5 it is about 30. Upwind differences let the fluid leave at 300 K and never do this; their price is the false
diffusion of section 2.

It takes a steep step between neighbouring cells as well as a large Péclet number. That is why the cold cells stand in the
gap's first part: there the warm layer is thinner than a core cell and the step from one core cell to the next is
large. Further on the temperature varies smoothly across the gap, the mean of two cells is then close to the truth, and nothing swings
although the Péclet number is the same.

**It is no sink of heat, and the change of scheme at the edge of the chosen faces does not cause it.** Every face has one
flux, taken from the cell on one side and given to the cell on the other, whichever scheme computed it; what the cold cell
lost too much its warmer neighbour has gained, and the sum over the domain is untouched. Nearly the same number of cells is too cold when
every face has central differences and no scheme changes anywhere (section 5).

So, where the field itself matters and not only the heat transferred,

- the scheme is left as it is over a first length `Le` of the gap along the flow. `Le` is a length given by the user, a
  number of gap widths (3 to 7), or taken from the growth of the thermal or viscous layer: the
  distance after which its thickness, of the order of `(a x / U)^(1/2)` with `a` the diffusivity and `U` the
  speed, reaches the size of a core cell. The flow's direction is given by the user or taken from a first solution;
- or the more accurate scheme is used for the momentum over the whole gap and for the energy behind `Le` only;
- or the gap's first part gets more layers (KC-DISC-0002) and the rest the more accurate scheme;
- or the energy equation's result is held within the bounds of the inlet's and the walls' temperatures there.

### 3.5 Handing the choice to the solver

- as a named set of faces (a face zone) or of cells in the mesh's files, written by the mesher or by a separate
  program that reads the mesh;
- as a field on the faces or cells with the weight `w`, which a scheme that blends two others reads at run time;
- as a mark or register inside a solver that finds the gaps itself, or as a function supplied by the user;
- in a solver without a blend by face, as a source term: the difference between the two schemes' fluxes at the
  chosen faces, added explicitly (deferred correction) to the equation discretised with the model's scheme.

Two checks show that the handing over works: with no face chosen the result is the model scheme's to every digit, and
with every face chosen it is that of the more accurate scheme everywhere.

A tool may measure `2H/d` in each gap, report the gaps where the core will carry the solution, and propose either
this method or the number of layers of KC-DISC-0002, with the expected error as the reason.

## 4. Together with KC-DISC-0002

Layers that fill 0.6 or more of the gap remove the cause and need no change of scheme; they cost cells. This method
costs none. They combine: layers where the gap begins or where the temperature field matters, the scheme elsewhere; or
as many layers as a budget of cells allows, and the scheme in the gaps still short of the share.

## 5. What was measured

Steady laminar air, constant properties but for a perfect-gas density, solved with the open-source finite-volume
code OpenFOAM (version 14), whose blended scheme reads a weight at every face. Polyhedral meshes with polyhedral
layers, three layers a side (first 0.1 mm, ratio 1.3), 3 mm gaps. The model's schemes: linear-upwind for the
momentum, a limited linear scheme for the energy.

**Two plates**, 60 mm long, a developed profile at the inlet at a mean speed of 1.6 m/s, walls 1 K above the inlet;
against the exact solution. "Beyond" counts the cells more than 1 % of the temperature difference below the inlet's
temperature, of 29 580.

| in the gap's core | heat | pressure loss | cells beyond | farthest |
|---|---|---|---|---|
| the model's schemes | +16.9 % | +9.2 % | 0 | 0.4 % |
| energy central | +2.2 % | +9.1 % | 322 | 11 % |
| energy and momentum central | +0.2 % | −0.9 % | 297 | 9.5 % |
| energy linear-upwind | +9.3 % | +9.1 % | not counted | |
| energy central behind the first 10 mm, momentum in the whole gap | +2.7 % | −0.9 % | 0 | 0.4 % |
| the same behind 15 mm / 20 mm | +4.3 / +5.8 % | −0.9 % | 0 | 0.4 % |
| energy half central, half the model's scheme | +12.9 % | +9.1 % | 0 | 0.7 % |
| *energy central at every face* | +2.2 % | +9.1 % | 326 | 11 % |

Where the cold comes from was looked at apart, with the energy equation alone on the same mesh and the exact parabolic flow
given. It gave the same picture: 317 cells too cold with central differences at the core's faces and 323 with them at every
face, the farthest 11 % of the difference below the inlet, nine tenths of them between 1 and 14 mm behind the inlet; none with upwind
differences. In every one of these cells the faces where the flow leaves together take out more heat than the leaving fluid holds;
nine of ten such faces lead to a warmer neighbour. The faces where the flow enters (six parts in seven) and conduction (one in seven) bring
the same amount back. The heat put in and the heat carried off agree to rounding, with and without the change of scheme.

**A plate-fin heat sink** (five fins 1.5 mm thick, 24 mm high and 40 mm long) in a duct at 1 m/s, a gap Reynolds number
of about 560, heated from its base, with the conduction in the fins; 368 000 cells. Thermal resistance against the same case on
hexahedra.

| in the gaps' core | resistance | settled, heat balanced | cells beyond | farthest |
|---|---|---|---|---|
| the model's schemes | −13.7 % | yes | 0 | 0.6 % |
| energy central | −1.2 % | yes | 1 005 (0.27 %) | 19 % (3.9 K) |
| energy and momentum central | +0.5 % | yes | 891 (0.24 %) | 16 % (3.5 K) |
| energy central behind the first 15 mm, momentum in the whole gap | −5.9 % | yes | 0 | 0.7 % |
| energy linear-upwind | −7.8 % | yes | 0 | 0.7 % |
| energy with a nearly switched-off limiter, momentum central | −7.6 % | no: 4.3 % too much heat carried off | 0 | 0.7 % |
| *energy central in all of the air* | | no: stopped, twice | | |
| *for comparison: six layers on the fins, the model's schemes, 1.19 times the cells* | −1.0 % | yes | not counted | |

![Figure 2](figs/0003-fig2-error-and-cold-cells.svg)

**Figure 2.** The heat sink: the error of the thermal resistance and the number of cells colder than the inlet by
more than 1 % of the temperature difference, for the schemes in the gaps' core.

![Figure 3](figs/0003-fig3-heat-sink-views.png)

**Figure 3.** The heat sink with central differences for energy and momentum in the gaps' core: the temperature above that of the
air that enters, each cell in the colour of its own value. (a) Oblique view with streamlines; the solid blue cells are those counted in the
table. (b) From above, (c) from the side along the middle of a gap, (d) from the front. The cold cells stand in the middle of the gaps'
first part and are gone further on, on the same mesh and with the same scheme.

![Figure 4](figs/0003-fig4-three-schemes.png)

**Figure 4.** The same cut, 10 mm behind the fins' fronts, for three ways: (a) with the model's schemes the false diffusion has already warmed
the middle of the gaps, and the fins are cooled too well; (b) with central differences in the gaps' core the middle is still at the inlet's
temperature, as it should be, and single cells swing below it; (c) with the energy equation left as it is over the first 15 mm no cell
swings, and part of the false diffusion is back.

**What this says.** The mean heat transfer of a coarse mesh is repaired at no cost in cells. The price is paid in the gaps'
first part: there the gain and the cells that are too cold come from the same cells, and every way tried to remove
the cold cells gave a part of the gain back. Where the temperature field in the gap is wanted, layers are the
better remedy; where the heat transferred or the pressure loss is wanted, this one serves, and the cold cells should
be counted and reported with the result.

These measurements are of one gap width, laminar flow, air and one shape each. Turbulent flow, liquids and other solvers
were not measured.

## 6. What was known

Blending central and upwind differences by the cell's Péclet number (hybrid differencing) is in the textbooks, and so is
the swing of central differences at a large Péclet number. Blending them place by place by the kind of flow is common in detached-eddy simulation. OpenFOAM has had, since 2018, a
scheme that blends two others by a field and a function that computes such a field from the quality of the mesh, made to
fall back to the robust scheme at poor cells. Marking the cells near two approaching walls is known from the simulation of
valves and pumps, and replacing the solution in a passage a few cells wide by a formula for channels from
Cartesian-mesh programs. That the error of a narrow gap comes from the convection scheme in its core, and that central differences
remove it between two plates, is in KC-DISC-0002.

## 7. In plain words

A note to keep the idea at hand; the exact statements are in sections 2 to 5.

- **Why a cell comes out colder than the air that enters.** The temperature changes there faster than the mesh can follow, and the
  scheme is asked for more than it can do. Central differences draw a straight line from one cell to the next. Where
  the temperature climbs within a cell or two, and the flow carries heat much faster than conduction evens it out, the
  straight line is wrong and the cell swings past the true value.
- **It takes both.** A smooth temperature on the same coarse mesh, in the same fast flow, is no trouble. So only two or three cells
  in a thousand are too cold, nearly all of them where the warm layer is still thin.
- **No heat is lost.** What one cell has too little, its neighbour has too much; the sum is right. It is an error of place and not
  of amount, and so the heat transferred can be good while single cells are not.
- **There are three ways out, and each has its price.** Smaller cells along the flow: some fifteen times smaller here, which hardly
  anybody can afford. An upwind scheme: no cell swings, but the temperature is smeared and the heat transfer comes out too large. Or
  the swing is accepted where only the heat counts, and the cold cells are counted and reported.
