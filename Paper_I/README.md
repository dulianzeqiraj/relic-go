# RELIC-GO, Paper I: is it modern seawater?

This folder holds the MATLAB code of one paper:

- **Paper I** (D. Zeqiraj). *Is it modern seawater? Marker identities and a sodium sign rule for chloride in coastal
  aquifers, with application to the Fushë-Kuqe aquifer, Albania.* Is the salt in a well part of the present
  circulation, or is it older?

The companion paper, **Paper II** (A. Beqiraj and D. Zeqiraj, *How long can relic seawater feed a coastal well?*),
has a folder of its own. The two papers share the transport library, the synthetic section and the Fushë-Kuqe
pipeline, so each folder holds its own full copy of what its paper needs and runs without the other. Several
experiments serve both papers; their comments name each statement by its paper and its number there (for example
"Theorem 1 of Paper I").

This folder is the folder `Paper_I/` of the repository https://github.com/dulianzeqiraj/relic-go, which the paper
cites as Zeqiraj (2026b); the folder `Paper_II/` next to it holds the code of Paper II. The data workbook of the
aquifer is part of this folder (`data/`), so that the folder runs on its own.

The paper proves its statements for the discrete transport model itself, checks every one of them to round-off on
a synthetic section, and then applies them to the Fushë-Kuqe aquifer on the Adriatic coast of Albania. The folder
has the MATLAB code (it runs in MATLAB and in GNU Octave), the values read from the published maps, every result
file that the paper quotes, its figures, and the script that runs every computation in order.

**What is new.** The usual way to ask whether coastal chloride is relic or modern is to fit one history of the
aquifer and read the answer off it. Paper I does the opposite: from one operator-contrast identity it derives what
*every* history allowed by the transport model must satisfy. The identity says, for any flow, which way a marker
must deviate from chloride: conservative marine ratios are blind to the origin, the heavy chlorine isotope deviates
only where chloride moves by molecular diffusion, and for sodium under non-linear exchange a deficit records rising
chloride and an excess falling chloride in any dimension and for any history of the flow, under an explicit
condition on the fresh end-member. The flow erases the initial shape of a relic, which bounds its part in a later sample from both
sides, and a decision theorem states which panel of markers separates given origins. None of these needs the
history to be known, and each is checked against the model to machine precision.

## Layout

| folder | what it holds |
|---|---|
| `experiments/relic_go/` | the code of Paper I, the results of the synthetic test (`res/`), the figures (`figs/`) and `run_all.m`, which runs everything in order. Start here; its own `README.md` lists every file |
| `experiments/relic_go/res_fk/` | the Fushë-Kuqe application: hydrochemistry and map values, the calibrated ensembles, the field runs (`rg_exp_fk*.m`), the figure data, and the results (`*.json`) |
| `data/` | the data workbook of the aquifer, `Fushe_Kuqe_All_Data.xlsx`, which every field computation reads, and its sources (`README.txt`) |
| `chloride_fk/` | the areal chloride model of the companion chloride study and its variable-density section (`matlab/`), its prior draws and resample (`results/`), and the shoreline that `matlab/fkcl_geo.m` builds from the coordinates of the workbook (`derived/`) |

## Requirements

- GNU Octave 8 or MATLAB.
- `xvfb-run` (Linux), to draw the figures with Octave on a machine without a display.
- ImageMagick (`convert`), optional (Linux and macOS): it shrinks the two animations; without it, and on Windows,
  they are written at full size.

## Reproduce the results

In GNU Octave or MATLAB, from this folder:

```
cd experiments/relic_go
run_all
```

`run_all` runs the 66 jobs of Paper I in dependency order, four processes at a time with one thread each: the plan
of the aquifer from the coordinates of the workbook, the synthetic test, the hydrochemistry and the map values, the
calibrated ensembles of the areal model, the sections, the field runs, the collection of every number, the figures,
and the values that the text of the paper derives from the results (`rg_text_values.m`). Each job writes its
console output to `out/run_<job>.log`, and `run_all.log` records when each job started and ended. The jobs take
314 minutes of computing in all; with two processes at a time the run takes about 158 minutes with Octave 8, and
the longest chain of jobs (62 minutes) bounds it from below. `run_all(0)` runs the same jobs one after the
other in the open session, on any system. On Windows, type the two lines above in the command window of MATLAB
or GNU Octave, not in a Windows cmd window; each job then runs from a batch file, `out/run_<job>.bat`, in a
minimised window, and its log is written as on Linux. The run overwrites the result files in `res/`, `res_fk/` and `figs/`;
compare them with the versions in this folder to see that the numbers come back.

The areal model is calibrated on the 20 000 prior draws of the chloride study
(`chloride_fk/results/calib_prior_draws.csv`), and its 2000 members are the resample of that study
(`chloride_fk/results/post_idx.csv`). The sections are cut for members at percentiles of the area of the deep
wedge; several members often share that area, and `experiments/relic_go/res_fk/members.json` records which one was
taken. The code checks that each listed member has the area of its percentile.

Every number that the paper quotes is read from the result files of this folder.

## Data and permission

The workbook `Fushe_Kuqe_All_Data.xlsx` is the property of the Albanian Geological Survey and of A. Beqiraj,
who gave permission to redistribute it with these papers. Its water-chemistry sheets are compiled from
Cenameri, S. and Beqiraj, A. (2016), Bulletin of the Geological Society of Greece 50(2), 665–670,
[doi:10.12681/bgsg.11772](https://doi.org/10.12681/bgsg.11772). Please cite that paper, and Paper I, if you use the
data, and contact the owners for any use beyond reproducing these results.

The well positions, the maps of total dissolved solids and of water types, and the chloride profile of 1999 were
read from published maps. The scanned maps are not included; the values read from them are listed in
`experiments/relic_go/res_fk/rg_maps_data.m`, which writes them to `res_fk/fk_maps.json`.

## License

The code is released under the MIT License (`LICENSE`). The data remain the property of their owners, as above.
