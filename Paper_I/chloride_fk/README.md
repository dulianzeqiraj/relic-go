# Areal chloride model of the Fushë-Kuqe aquifer

This folder holds the part of the companion chloride study that RELIC-GO uses: the areal chloride model of the
coastal sector, its variable-density section A–A′, the reader of the data workbook, and the random inputs of its
calibration. The study itself is *From sparse hydrochemistry to decision-relevant information: probabilistic
chloride mapping and goal-oriented monitoring design for seawater intrusion in the Fushë-Kuqe coastal aquifer,
Albania* (D. Zeqiraj, in preparation), the companion of Zeqiraj (2026), *J. Hydrol.* 680, 136559.

The code runs in MATLAB and in GNU Octave 8; `experiments/relic_go/rg_setup.m` puts `matlab/` on the path.

## Files

| file | what it does |
|---|---|
| `matlab/fkcl_config.m` | constants, calibration targets and paths |
| `matlab/fkcl_read_data.m`, `fkcl_readcell.m`, `fkcl_xlsx.m`, `fkcl_readnum.m` | the workbook and the CSV files. `fkcl_xlsx` reads a sheet of the workbook directly from its XML, so that GNU Octave, which has no `readcell`, reads the same cells as MATLAB |
| `matlab/fkcl_geo.m` | from the coordinates of the workbook to the plan of the model: the polygon (Gauss–Krüger zone 4, Krasovsky ellipsoid) to latitude and longitude on WGS 84 (transverse Mercator series and the seven-parameter shift of Pulkovo 1942), the GLOBE land mask back to the plan, and from them the origin, the shoreline of every row, the shoreline polyline and the places |
| `matlab/fkcl_hydrochem.m` | seawater, the fresh end member and the analysed wells: mixing fractions, ion deltas, base-exchange index |
| `matlab/fkcl_model_init.m`, `fkcl_model_run.m`, `fkcl_solve_phi.m` | the areal model: grid, conductivity, cover, sea contact, and one forward run |
| `matlab/fkcl_prior.m`, `fkcl_member.m` | the prior of the parameters, and one member of a set of draws |
| `matlab/fkcl_summaries.m`, `fkcl_loglik.m` | the summaries of a run and their likelihood against the documented facts |
| `matlab/fkcl_quantile.m` | quantiles |
| `matlab/fkcl_section.m`, `fkcl_vd_*.m` | the steady variable-density section A–A′ for one member |
| `results/calib_prior_draws.csv` | the 20 000 prior draws of the calibration (`fkcl_prior(m, n, 'stored')` reads the first n) |
| `results/post_idx.csv` | the 2000 members of the posterior: a systematic resample of the calibration weights, as draws (1-based) |
| `derived/globe_land_grid.csv`, `globe_land_crop.csv` | the cells of the GLOBE land mask (30 arc seconds) that cover the region, the input of `fkcl_geo` |
| `derived/origin.csv`, `shoreline_rows.csv`, `shoreline_polyline.csv`, `places.csv` | written by `fkcl_geo` from the workbook and the land mask |

## The model in brief

* **From the coordinates.** The 3411 vertices of the polygon and the 180 wells of the workbook are in Gauss–Krüger
  coordinates (zone 4, Pulkovo 1942). The origin of the plan is the south-west corner of the polygon; the
  shoreline of each 0.25 km row is the easternmost sea point of the GLOBE mask west of the aquifer, brought to the
  plan through WGS 84. `fkcl_geo` writes these files again; with GNU Octave 8.4 they come back byte for byte
  (another contouring routine may list the segments of the polyline in another order).
* **Sea contact.** Only rows whose western edge lies within 5 km of the GLOBE shoreline drain to the Adriatic:
  92 cells (23 km) north of y = 29.5 km. The southern western margin is inland.
* **Areal model.** Strack single potential with recharge, φ = 0 at the shoreline through a Robin link over the
  shoreline gap; a sharp interface with a dispersive transition zone of half-width w; chloride averaged over three
  40 m screens (top, mid-thickness, base). Sector y ≥ 24 km, 3545 cells of 0.25 km.
* **Calibration.** Importance weighting of 20 000 prior draws against four documented facts; the central analysis
  (well 340) is held out.
* **Section.** Steady variable-density flow and transport in the equivalent-freshwater-head form, from the
  shoreline to the inland margin, with the inflow, the geometry and the conductivity of the areal model along the
  row of the section.

A short example, from the repository root:

```matlab
addpath('chloride_fk/matlab')
C = fkcl_config();
fkcl_geo(C);                                % shoreline, origin and places from the coordinates of the workbook
m = fkcl_model_init(C, fkcl_read_data(C));  % areal model
P = fkcl_prior(m, 20000, 'stored');         % the draws of the study
o = fkcl_model_run(m, fkcl_member(P, 1));   % one forward run
R = fkcl_section(m, fkcl_member(P, 8283));  % section of the median member, a few minutes
```

## Data

The workbook `data/Fushe_Kuqe_All_Data.xlsx` belongs to the Albanian Geological Survey and A. Beqiraj and is
redistributed with their permission; the chemistry sheets come from Cenameri and Beqiraj (2016), *Bull. Geol.
Soc. Greece* 50(2), 665-670. The column labelled piezometric level is read as the DRASTIC depth to the top of the
confined aquifer. The four analysed wells have no coordinates in the workbook; they enter the calibration as band
averages.

The land mask is a crop of the GLOBE 30-arc-second land mask (Hastings and Dunbar, 1999, *Global Land
One-kilometer Base Elevation (GLOBE) Digital Elevation Model, Documentation, Volume 1.0*, NOAA National
Geophysical Data Center, Boulder), which is in the public domain.

## License

MIT, as the rest of the repository.
