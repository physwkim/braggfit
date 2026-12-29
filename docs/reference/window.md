# The window and the AI client

The [user guide](../guide.md) goes through a first refinement in the window with pictures. This page has the details.

- [System libraries](#system-libraries)
- [Layout](#layout)
- [A new refinement](#a-new-refinement)
- [Points of the background and broad peaks](#points-of-the-background-and-broad-peaks)
- [The plot and its picture](#the-plot-and-its-picture)
- [Undo and history](#undo-and-history)
- [An AI client at work](#an-ai-client-at-work)
- [After a crash](#after-a-crash)

## System libraries

`braggfit-gui [input]` needs system libraries that a desktop has and a bare server lacks. On Debian and Ubuntu they are

- `libxkbcommon0`, `libxkbcommon-x11-0`, `libwayland-client0`, `libwayland-egl1`, `libx11-6`, `libx11-xcb1`, `libxcb1`, `libxcursor1`,
  `libxi6`, `libfontconfig1`, `libdbus-1-3`,
- `libvulkan1` or `libegl1` with the driver of the graphics card,
- `xdg-desktop-portal` with the part for the desktop, for the file dialogs.

The command line needs none of them.

## Layout

`braggfit-gui [input]` opens the project in a window. The steps of a refinement are on the left (Ctrl+1 to Ctrl+7), the parameters of the
chosen one on the right, and Result, History and Series open below the plot (Ctrl+J).

- **Steps.** The box of a step refines those of its parameters that a first refinement takes, or fixes them; every parameter is in
  exactly one step, and the MCP tools list and free them by the same steps (`group`).
- **Corrections.** "Add correction" lists the corrections by what they are for; the pointer over one, or over the name of a field, shows
  what it does, and over its title the name that `set_model` and a project file have for it.

## A new refinement

"New…" (Ctrl+N; over MCP `new_project`) starts a refinement from data files and CIF files, without an input file. Several data files are
one joint refinement; a run of patterns against temperature or time belongs in [Series](series.md).

**Instrument.** The values are kept with "Save instrument…" in a named JSON file and chosen again next time. "From file…" also reads
[instrument files of GSAS-II, GSAS and FullProf](import-export.md#instrument-files). "X-ray tube" (`tube`, such as `Cu`) enters the Kα1
and Kα2 lines of a tube.

**Unknown values.** A value that is not known stays empty (`null` in the file): the form names it, and does not create the refinement as
long as the calculation needs it.

## Points of the background and broad peaks

**By hand.** "background points" above the curves places points of the background: a click makes one, dragging moves it, Shift+click
removes it. The first two take the place of the polynomial. New points are fixed; their heights are the parameters
`pattern/background/point1`, …, which step 3 refines, and a point placed later leaves the refined heights of the others alone. Over MCP
they are the part `points` of the background in `set_model`.

**Found in the data.** "Find points" there replaces them by points found in the data that are shown: the range is divided into 15 parts,
or as many as the field beside it says, and each gives the mean of its lowest stretch, unless that lies within a peak. `find_background`
does the same over MCP and `find_points = 15` under `[background]` of an input file.

**Broad peaks.** "broad peak" beside it adds one where glass or a sample holder scatters: drag from one foot of it to the other. Its
position, area and widths are then parameters too, and the widths take two numbers, "8 12", where the sides differ.

## The plot and its picture

**Axis.** "plot axis" beside "√ scale" draws the pattern over d, Q or 1/d instead of the axis it was measured on, and so do both
pictures; `plot` takes `over`: `measured`, `d`, `q` or `s`. Only the drawing changes: ranges, regions, peaks and points of the background
stay on the measured axis. d comes from Bragg's law with the first wavelength, without zero and displacement, or from the calibration of
the detector for times and energies.

**Picture.** Export > "Plot image…" writes the pattern, range and scale on the screen in the format of the name's ending:

| Ending | Made of |
|---|---|
| `.png`, `.bmp` | pixels |
| `.svg` | lines and text |
| `.eps` | lines, for a text |
| `.ps` | the same on an A4 page to print |

The tools `plot` and `export` (kind `plot`) draw the same picture from the same numbers. Regions that are left out of the fit are shaded
in it. The numbers themselves are under [curves as tables](commands.md#curves-as-tables).

**Comparison.** "Overlay" beside a line of History lays the calculated curve of that snapshot, and its difference, under those that are
shown. `plot` does the same with `against`.

## Undo and history

Undo and Redo (Ctrl+Z, Ctrl+Shift+Z; over MCP `undo` and `redo`) take back and bring back all that one call or one click changed. They
only add snapshots: nothing leaves the history, and it still works after saving and opening the project. What New or an input file makes
is the start, which Undo does not go behind.

The intensities of a Le Bail fit belong to the snapshot it made: they are saved, and undo comes back to them. A change of the model starts
without them. Refined scales, atoms and whatever else only the intensities determine are held during the fit, which says so, and are
refined again by the Rietveld fit after it.

## An AI client at work

"AI client" in the menu Tools switches on the same server as [`braggfit mcp`](commands.md#server-for-an-ai-client) for the project in the
window, and shows the address and the token.

- **What it does.** While the server is on, a line below the menus says what the AI does, with "Stop" for a job of its own, and a click on
  it lists its last calls.
- **What it changed** since the last action of the person is counted there and marked "AI" in the lists; "Undo AI changes" goes back to
  how the person left it.
- **"Read only"** refuses every tool that changes or writes something.
- **Pointing.** An AI sees what is on the screen by `view_state`, and `point_at` marks a parameter or a range of a pattern with a few
  words, without moving the view: "Go there" does that.

## After a crash

If the window ends without being closed, by a fault of its own or because the display is gone, it leaves what was not saved in
`recovered/` of its settings folder (`~/.config/braggfit`), and the next window offers to open it. A process that is killed cannot do that.
