# Series of files and pattern operations

One model against file after file, the picture of a series, and sums, conversions and integrals of patterns. The
[guide](../guide.md) has a worked series.

- [Refine a series](#refine-a-series)
- [Values such as the temperature](#values-such-as-the-temperature)
- [Table and summary](#table-and-summary)
- [Warnings](#warnings)
- [Patterns side by side](#patterns-side-by-side)
- [Combine patterns](#combine-patterns)
- [Operations on one pattern](#operations-on-one-pattern)

## Refine a series

`braggfit sequence` refines the stages of the input first, then each file from the last accepted result, or from the input
with `--start initial`. A file is accepted if its fit converged on a solution. One that is not, or cannot be read, is
recorded, and the next one starts from the one before. The files are cut to the range of the input's data.

**Frames.** Every frame of an NXazint1d file counts as a file; `--frames 3`, `--frames "2 to 9"` or
`--frames "1 to 500 by 10"` picks some.

**Several patterns.** Of a joint refinement several patterns can change together, each with its own instrument and
corrections: with `--pattern edge --pattern far` the first half of the files belongs to `edge` and the second, in the same
order, to `far`. A pattern that is not named keeps its data. In the window, Series has a button for the files of each
further pattern. An AI client gives them to `run_sequence` in `others`.

## Values such as the temperature

What an NXazint1d file says of each frame, such as `sample/temperature (K)`, becomes a column of the table, and Series in
the window can plot against it. The values of a further pattern have its name before them, as in
`far/sample/temperature (K)`.

What the files do not say, such as the temperature of a `.xye` file, can be given with its name and unit, one value for
each file in their order. It is a column of the table, and the parameters can be plotted against it.

- Window: paste it under "X axis".
- AI client: `x_axis` in `run_sequence`.
- Command line: `--x-name temperature --x-unit K --x-values "300 290 280"`.

**A list of files.** A text file can name the data files with their temperatures, one in each line:

- `run_1.xye T=5K`, or `run_1.xye 5`, as a number alone is a temperature in K; `run_1.xye P=2GPa` names another quantity.
- The files are looked for beside the list. A name with blanks stands in quotes, and what follows `#` or `!` is a remark.
- For several patterns together a line names a file of each.

`braggfit sequence lab6.h5 --list run.txt` takes such a list, as "List…" in Series and `list` in `run_sequence` do.

## Table and summary

The table is CSV and is written file by file. "Save table…" and `export` with the kind `series` write the table of a
sequence that was run without one.

At the end comes a summary of every refined quantity over the accepted files, with the shares of the phases and the
volumes of the refined cells: lowest, highest, the mean weighted by the esds, and the slope of the straight line against
the file number, the values given for the files, or `--against "sample/temperature (K)"`.

- Chi2 near 1 means that the values scatter as their esds say, as a constant or as a line.
- Without esds, as for Rwp, every file counts the same and the esd comes from the scatter.
- Series shows the summary above the plot, `job_status` has it in `summary` (`against`), and it is the group `summary` of
  the HDF5 file.

A click on a file in Series shows its curves and its result, with its own refined values; the present model stays as it
is. `plot` and `get_result` do the same with `job` and `file`. The data file is read again, and refused if it has changed.

## Warnings

Accepted does not mean that the model still fits: a refinement also converges on a phase that has changed. An accepted
file gets a warning if its Rwp is more than 1.5 times (`--rwp-factor`) the lowest one so far in the series, and if a
parameter is at its bound. The table has both, `starts here` marks where the Rwp begins to be too high, and the last line
of the output counts the files with a warning. The exit code does not change.

## Patterns side by side

"Side by side" in the lower part "Series" shows the files of a series together, before or after they are refined: as lines
one behind the other, as a surface, or from above with the intensity as colour.

- A drag turns the first two. In the third the pattern under the pointer is named below, a dragged range is enlarged, and
  a double click shows all again.
- The patterns stand in their order or by a value they have, such as the temperature.
- Those with other points are brought to the points of the first one for the picture alone.

An AI client has `plot_series`, which also writes these formats to a file.

## Combine patterns

"Combine" below Side by side writes the sum, the mean or the difference (the first less the second) of these patterns as a
new data file, each multiplied by a factor first if you give them.
`braggfit combine difference sample.xye can.xye --factors 1,0.8 --out less.xye` and the tool `combine_patterns` do the same.

- **Monitor counts** can stand in place of factors, "by monitor" or `--monitors 1000,1200`: all patterns are then scaled
  to the mean of these counts, or to the one of `--monitor-to 1000`. The counts are taken as exact.
- **Uncertainties** are carried along; a file without them is taken as counts.
- **Format.** A new file named `.h5` is an NXazint1d file: it keeps the wavelength, the corrections and values such as the
  temperature that the NXazint1d files have (of a sum or mean the mean value, of a difference that of the first), and
  leaves out what they do not agree on, with a note. Any other name gives text (`.xye`), which holds the points alone.

Combine only what was measured alike: a measured background is better refined with a factor of its own than taken off.

## Operations on one pattern

These make other data of one pattern, the one shown or a file. In the window it is Tools, Pattern operations, which draws
them before they are written; an AI client has `change_pattern`. They are for other programs, for a look or for a table: a
refinement is better given the data as measured, with a zero shift and a background of its own.

A file that does not say how it is laid out is read with `--as` by all of these; see
[Files that do not say their layout](data.md#files-that-do-not-say-their-layout). An example is
`braggfit pattern adjust many.dat --as columns:1,3 --factor 2 --out third.xye`.

### Slope

`braggfit pattern derivative sample.xye --points 7 --out slope.xye` gives at each point the slope of a parabola fitted to the
points around it, three or more. It is not taken over a gap.

### Another axis

`braggfit pattern convert sample.xye --from angle:1.5406 --to Q --out q.xye` writes the same points over 2θ at another
wavelength, times of flight, energies, d, Q, 1/d or sin θ/λ. A project knows its own axis, with its zero shift.

### Efficiency of a detector

It comes from a sample that scatters evenly, each point by the smoothed curve:
`braggfit pattern efficiency flat.xye --smooth polynomial:101 --out efficiency.xye`. Any text file of places and efficiencies
then corrects a pattern: `braggfit pattern correct sample.xye --efficiency efficiency.xye --out corrected.xye`.

### Shift, range, background, factor and steps

`braggfit pattern adjust sample.xye --shift 0.02 --background 15 --step 0.02 --out even.xye` does what is asked for in this
order:

1. Places times `--stretch` and plus `--shift` (one number, or z1,z2,z3 of z1 + z2 cos θ + z3 sin θ).
2. The range `--from` `--to`.
3. `--smooth`.
4. The background off (`--background 15`, found in so many parts, or the points of `--background-file`).
5. Values times `--factor` and plus `--offset`.
6. Equal steps, each new point the mean over its step.

It also says what share of the area is above the background, which is that of the crystals if all below it is of what is
amorphous.

### Area between two places

`braggfit pattern integrate sample.xye --from 20 --to 24 --ends 5`, or `integrate_pattern`, gives the area with and without a
straight background, through the means of a few points at each limit, and the height, the centroid and the width of what
stands above it.
