# Stacking faults and layers

`faults` calculates a phase as layers that follow each other with given probabilities and shifts. For layers that lie on
each other at random see [`turbostratic`](phases.md#layers-without-order).

- [Input](#input)
- [Number and order of the layers](#number-and-order-of-the-layers)
- [Parameters](#parameters)
- [Marks of the reflections](#marks-of-the-reflections)
- [Size and orientation of the layers](#size-and-orientation-of-the-layers)
- [Make layers from a structure](#make-layers-from-a-structure)
- [Draw a stack, a rod or a plane](#draw-a-stack-a-rod-or-a-plane)

## Input

```toml
symmetry = ["x,y,z"]                    # that of a single layer
faults = { layers = [{ name = "A", atoms = ["C1"] }], transitions = [
  { from = "A", to = "A", shift = [0.333, 0.667, 1], spread = [0.01, 0.004] },
  { from = "A", to = "A", shift = [0.667, 0.333, 1], probability = 0.1 },
], count = { mean = 40 } }
```

The layers lie in the plane of a and b, the cell is that of one layer spacing, and the transition without a `probability`
takes the rest.

Data may be angles, times of flight or energies; the FAULTS program takes angles alone. Such a phase has a curve and no
reflections, so what acts by reflection (texture of other planes, extinction, size or strain by direction, extraction) is
refused beside it.

## Number and order of the layers

| `count` | meaning |
|---|---|
| `{ mean = n }` | a mean number of layers |
| `"infinite"` | without end |
| `{ exactly = n }` | More than about a hundred layers are slow, and a number that would take minutes is refused. |
| `{ layers = ["A", "B", "A"] }` | A single stack in this order, whatever the probabilities. |
| `{ transitions = [1, 1, 2] }` | The same by the numbers of the transitions, where more than one leads from a layer to the next. |

The time of a single stack grows as the square of its length: with a cell of one atom and six threads a step of a fit takes
1 s for 400 layers, 3 s for 800 and 15 s for 1600; one of more than a minute is refused.

## Parameters

`<phase>/stacking_2_probability`, `…_x`, `…_y`, `…_z`, `…_spread`, `…_spread_normal` and `<phase>/layers`, the mean, can be
refined.

`spread` is the mean square deviation (Å²) of the shift from its value, of every layer on its own: along any direction in
the plane, and normal to it. Six numbers in its place are U11, U22, U33, U23, U13 and U12 of a deviation that differs with
the direction, as those of an atom in a CIF, with the parameters `<phase>/stacking_2_spread_11` to `…_12`; they are the
Fats-Waller terms of the FAULTS program, and one below 0 along a direction is reported and counts as 0 there.

## Marks of the reflections

The marks under the pattern are those of the cell of a layer. The intensities do not depend on them.

- `average = { cycle = [1, 1, 1], group = "R -3 m" }` in `faults` marks the reflections of the crystal of transitions that
  repeat for ever, whose cell follows the refined one.
- `average = { cell = [2.5, 2.5, 6.1, 90, 90, 120], group = "R -3 m" }` marks those of any other.

## Size and orientation of the layers

**Widths.** `width = [120, 80]` in `faults` gives the layers mean widths (Å, weighted by volume) along a and in their plane
normal to it, which widens the rods in the plane of the layers; `<phase>/layer_width_a` and `…_b` can be refined. The size
along the normal is `count`. The correlation falls as exp(−2r/W) with the distance r, and a rod between the two directions
has a width between theirs. The picture of a plane [below](#draw-a-stack-a-rod-or-a-plane) has the widths; the list along a
rod has the intensity integrated across it, which they do not change. From a pattern made by the sum over the pairs of
atoms, with widths of 45 and 80 Å, they come back within 2 %.

**Texture.** `texture = { axis = "spindle", march = 0.8 }` in `faults` is for layers that lie flat (`march` below 1) or stand
upright (above 1), as the plates of a clay do: a March-Dollase density of the normals of the layers about the
`"scattering_vector"`, that of a flat plate and the one without an `axis`, or about the `"spindle"` of a capillary. Every
point of a rod has the density of its own angle to the normal, and `<phase>/layer_march` can be refined. Neither FullProf
nor its FAULTS has this.

## Make layers from a structure

`braggfit stack-layers project.json phase Mn --save new.json` makes such layers from a structure without faults. Over MCP this
is `stack_layers`, and in the window the button Make layers of Tools, Conventional cell.

- Each plane of Mn along c becomes a layer with the atoms nearest to it, and one Mn of it is its origin; a label in place of
  the element takes the planes of that atom alone.
- Layers with the same atoms are of one kind. Where such layers are not always followed in the same way they are written as
  A1, A2 and so on.
- The phase then has the cell of one layer (c divided by their number) without symmetry, and layers that follow each other
  as in the crystal, with its reflections as marks. Its curve stays the same within the accuracy of the calculation for
  layers, and the probability of a fault is then yours to add.
- Atoms start fixed at the values of the structure.
- Phases with moments, modulation, Le Bail or own intensities are refused, and restraints or ties on the atoms have to be
  taken away first.
- Another stacking direction comes to c with [`braggfit axes`](symmetry-and-cells.md#take-a-phase-to-other-axes).

## Draw a stack, a rod or a plane

The window has all of these under the layers of the phase, an AI client the tool `layers`.

**An order.** `braggfit layers draw faulted.toml --layers 60 --seed 2 --hold "11-20: A"` draws an order with these
probabilities, the same for the same seed, and prints the `count` that puts it into the input; a held piece keeps its order,
and the layers around it follow the probabilities given that.

**A rod.** `braggfit layers rod faulted.toml 1 0 --from 0 --to 3 --out rod.txt` writes |F|² per layer along h k l with l of any
value.

**A plane.** `braggfit layers image faulted.toml --plane h0l --to 3 --out plane.png` draws a plane of reciprocal space (`h0l`,
`0kl`, `hhl`, `h-hl`) as electron diffraction shows it.

- The spots have the width `--width` (FWHM, Å⁻¹), and `--brightness` and `--decades` set the grey, 0 decades for a linear
  scale.
- The picture has the scattering factors of the pattern, one scattering and a flat Ewald sphere, so the places and shapes of
  spots and streaks can be compared with a measured one and their strengths cannot.
- An infinite stack is calculated there as stacks of 100 layers on average (`--layers`).

**A structure.** `braggfit layers structure faulted.toml --layers 60 --seed 2 --out stack.cif` writes a stack as a crystal of
symmetry P 1 with every atom of its layers, for a program that takes structures.

- `--cycle 1,2` writes the crystal of transitions that repeat for ever instead (here ABAB…), in its smallest cell.
- With `.vesta` or `.fst` at the end of the name it is a drawing, of `--cells 3 3 2` cells.
- A single stack is repeated with its whole length as the third axis, so the reflections of that crystal are points of the
  rods of the stack.
- A structure has at most 20 000 atoms.
