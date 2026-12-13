# RELIC-GO: relic seawater in coastal aquifers

This repository holds the MATLAB code and the data of two papers on the origin and the persistence of chloride in
coastal aquifers, with application to the Fushë-Kuqe aquifer on the Adriatic coast of Albania. The code runs in
MATLAB and in GNU Octave. Each paper has a folder of its own:

| folder | paper | the paper cites it as |
|---|---|---|
| [`Paper_I/`](Paper_I) | D. Zeqiraj. *Is it modern seawater? Marker identities and a sodium sign rule for chloride in coastal aquifers, with application to the Fushë-Kuqe aquifer, Albania.* | Zeqiraj (2026b), folder `Paper_I` |
| [`Paper_II/`](Paper_II) | A. Beqiraj and D. Zeqiraj. *How long can relic seawater feed a coastal well? Survival caps, clay release and border certificates, with application to the Fushë-Kuqe aquifer, Albania.* | Zeqiraj (2026), folder `Paper_II` |

## What is new

- **Paper I** asks whether the salt in a well is part of the present circulation or older. Instead of fitting one
  history of the aquifer, it derives from one operator-contrast identity what *every* history allowed by the
  transport model must satisfy: conservative marine ratios are blind to the origin, the heavy chlorine isotope
  deviates only where chloride moves by molecular diffusion, and under non-linear exchange a sodium deficit records
  rising chloride and an excess falling chloride, for any flow and in any dimension, under an explicit condition on
  the fresh end-member.
- **Paper II** asks how long relic seawater can feed a well. It bounds what every history can deliver: a survival
  cap on the part of a sample that a relic of a given age can still supply, a flux bound on what a clay layer can
  release, and a certificate from the border of a set that says when salt must already have been in place, without
  a flow model.

Every statement of both papers is checked against the model to machine precision on a synthetic section.

## Two folders, each complete

The two papers share the transport library, the synthetic section and the Fushë-Kuqe pipeline. Each folder holds
its own full copy of what its paper needs, the data workbook included (`data/Fushe_Kuqe_All_Data.xlsx`), so each
folder can be downloaded alone and runs without the other. The experiments differ: `Paper_I/` holds those of the
marker identities and the sodium sign rule, `Paper_II/` those of the survival caps, the clay release and the
certificates.

## Reproduce the results

In the command window of MATLAB or GNU Octave (on Windows as well; not in a Windows cmd window):

```
cd Paper_I/experiments/relic_go
run_all
```

and the same in `Paper_II/experiments/relic_go` for Paper II. `run_all` reads the workbook, builds the plan of the
aquifer from its coordinates and runs every computation of the paper in order; the `README.md` of each folder
lists the jobs, the requirements and the running times.

## Data and permission

The workbook `Fushe_Kuqe_All_Data.xlsx` is the property of the Albanian Geological Survey and of A. Beqiraj,
who gave permission to redistribute it with these papers. Its water-chemistry sheets are compiled from
Cenameri, S. and Beqiraj, A. (2016), Bulletin of the Geological Society of Greece 50(2), 665–670,
[doi:10.12681/bgsg.11772](https://doi.org/10.12681/bgsg.11772). Please cite that paper, and the paper that you
use, if you use the data, and contact the owners for any use beyond reproducing these results.

## License

The code is released under the MIT License (`LICENSE`). The data remain the property of their owners, as above.
