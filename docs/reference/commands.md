# Commands and files

- [The commands at a glance](#the-commands-at-a-glance)
- [Examples](#examples)
- [Exit codes](#exit-codes)
- [Saved projects](#saved-projects)
- [Curves as tables](#curves-as-tables)
- [Curves of every iteration](#curves-of-every-iteration)
- [Server for an AI client](#server-for-an-ai-client)
- [Programs on top of BraggFit](#programs-on-top-of-braggfit)

`braggfit help` lists all commands, `braggfit help rietveld` the options of one.

## The commands at a glance

```sh
cargo build --release
scripts/fetch-nist-660c.sh
braggfit=target/release/braggfit
$braggfit params   examples/lab6.toml
$braggfit calc     examples/lab6.toml --out calc.xy --data data.xy
$braggfit simulate examples/lab6.toml --out made.xye   # data with the noise of counting for the model
$braggfit rietveld examples/lab6.toml --calc fit.xy --data used.xy
$braggfit lebail   examples/lab6-lebail.toml
$braggfit rietveld examples/lab6.toml --save lab6.h5   # a saved project is an input like a .toml
$braggfit sequence lab6.h5 run/*.xye --table run.csv   # one model against file after file
$braggfit peaks    data.toml --table peaks.txt   # places, widths and heights of the peaks, no structure needed
$braggfit index    data.toml   # the cells that explain those places
$braggfit propagation cold.toml   # the propagation vector of the peaks that no phase explains
$braggfit cell     "3.988 3.988 3.988 60 60 60"   # the usual cells of a lattice, from any of its cells
$braggfit axes     lab6.h5 LaB6 "1 0 1; 0 1 0; -1 0 0" --save turned.h5   # a phase on other axes of its lattice
$braggfit search   examples/search.toml --save solved.h5   # positions of the atoms from the intensities
$braggfit rietveld solved.h5 --stages examples/search-stages.toml   # and their refinement
$braggfit search   examples/moments.toml --save solved.h5   # magnetic moments, with oriented crystals
scripts/validate-nist-660c.sh   # certified lattice parameter on all 20 specimens
scripts/validate-4b-sim.sh <dir>  # simulated 4B patterns (local data)
scripts/validate-reference.sh <dir>  # physics terms against independent tables (local data)
python3 -I scripts/validate-public.py <dir> [set …]  # published real patterns (local data)
```

## Examples

`examples/lab6-4b-sim.toml` is a synchrotron pattern of a line detector. Its data are too long for the repository; write them first
with `braggfit simulate examples/lab6-4b-truth.toml --from 5 --to 70 --step 0.003 --counts 50000 --out examples/lab6.xye`, and
`braggfit rietveld examples/lab6-4b-sim.toml` finds the values of the first file again. The other examples have their data here or from
`scripts/fetch-nist-660c.sh`.

## Exit codes

| Code | Meaning |
|---|---|
| 0 | converged; of a sequence: every file accepted; of a search: the best solution found more than once |
| 2 | any other refinement status |
| 1 | an error |

A converged fit also ends with 2 and `NOT A SOLUTION` when the peaks leave more than half of the misfit of the bare background: the
cell, the zero or the structure is wrong. `unexplained` prints that share.

## Saved projects

**`.h5`.** A project saved as `.h5` is also its result, a NeXus-style HDF5 file that silx, h5py and any other HDF5 reader open:

- an entry for each pattern with the axis, observed, σ, calculated, background, difference and one curve per phase (`data`), and the
  reflections of each phase;
- an entry `refinement` with the values, esds, units, covariance, R values and whether the fit converged.

All this belongs to the current snapshot and is written for others: BraggFit opens only the group `/project`, which has the whole history.
`braggfit sequence … --table run.csv` makes `run-sequence.h5` beside the table.

**`.json`.** A name ending in `.json` gives the project alone as text: the data, the CIF texts and the whole history.

**Versions.** Files of both kinds stay readable. A project has a format version, and one from a newer version is refused. The
intensities of a Le Bail fit are saved with it, so that a reopened project shows its curves; a file from before version 29 does not
have them.

**Saving** replaces the old file only when the new one is complete.

## Curves as tables

The numbers of the curves are a table. `--out calc.itx` of `calc`, `--calc` of a refinement, and Export > "Curves of …" (`export` of
`curves`) write them as Igor Text if the name ends in `.itx`, and with tabs and a line of titles, as KaleidaGraph and spreadsheets
open it, with `--out calc.tsv`.

## Curves of every iteration

`braggfit rietveld … --cycles fit.xy` writes the calculated pattern at the start and after every iteration as the refinement runs:
`fit-0.xy`, `fit-1.xy` and so on, over all stages.

`braggfit sequence … --cycles fit.xy` does it for each file, `fit-2-0.xy` being the start of the second and `fit-0-0.xy` that of the stages
before the files.

**Window:** Export, "Iterations of …" writes those of the last refinement as one table with a column for each. Tick "keep those of
every file" in Series to export those of a file afterwards. **AI client:** `export` with the kind `cycles`, and for a series give
`run_sequence` `cycles`.

## Server for an AI client

`braggfit mcp [input] --folder DIR [--export DIR]` serves a project to an AI client over stdio; `--http PORT` serves it on localhost with
the token in `BRAGGFIT_MCP_TOKEN`, or a random one printed on stderr. For the server in the window see
[the window](window.md#an-ai-client-at-work).

## Programs on top of BraggFit

A program on top of `braggfit::project` sends `Command`s, which serde reads and writes, to `Project::execute`. `Refine`, `Sequence`
and `Search` start a job with progress and cancel, one at a time; every result names the snapshot it belongs to.
