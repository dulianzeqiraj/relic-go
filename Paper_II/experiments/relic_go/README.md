# RELIC-GO, Paper II: how long can relic seawater feed a coastal well?

MATLAB code of Paper II (its title is in the README at the root of this folder): the synthetic verification of every
statement of the paper and its application to the Fushë-Kuqe aquifer. Each statement below is named by its number
in Paper II. Some experiments also compute statements of the companion Paper I in the same run; their comments name
those by "Paper I".

**The question.** Chloride in a coastal well can be modern seawater, which belongs to the present circulation (the
wedge, seawater drawn in by pumping), or relic seawater from an earlier marine stage. The two call for opposite
decisions, and a chloride value cannot tell them apart.

**The innovation.** Bounds on how long relic seawater can keep supplying a coastal well and on what a layer of clay
can release, which hold for every admissible history, together with certificates of a relic that need no flow
model. They belong to a theory of bounds and identities for the origin of chloride that does not reconstruct one
history: it derives what every admissible history must satisfy, in the discrete variable-density transport model
itself, so that every statement can be checked to round-off.

1. *Exact labels* (Proposition 1). Two labels carried by the realised flow split the chloride of any sample into a
   relic part and a modern part; adjoint weights give both parts for every initial relic field.
2. *Survival cap* (Theorem 1). Along a given flow, the relic part that any relic of a given age can still supply to
   a sample is bounded, and so is the age of a relic that supplies a given part; the cap decays in the end at the
   rate of the slowest flushing mode.
3. *Robust cap* (Theorem 2 and Corollary 1). The survival cap for any sequence of flows from a family, by dynamic
   programming over the step matrices; its decay rate is an eigenvalue of a monotone operator and bounds the joint
   spectral radius of the family. The bound of a family is not that of its slowest member. A corollary bounds the
   salt left behind by a shore that moved.
4. *Diffusion-limited release* (Proposition 3). A relic in a layer of low permeability supplies at most the
   half-space flux, which turns an observed concentration into an upper limit on the flow of the layer that receives
   it, and gives the chlorine-isotope signature of the released chloride.
5. *Rise between two sections* (Corollary 2). The rise of the relic concentration along a layer, between two wells
   on one line of flow, limits the flow of that layer: the limit is the release of the faces by diffusion plus the
   salt that the water of the stretch held at the start of the count, and the second term cannot be dropped. The
   chloride that remains in the releasing layer becomes isotopically heavy by a relation that contains neither
   thickness, nor diffusion coefficient, nor time.
6. *A certificate without a flow model* (Theorem 3). Salt that is more concentrated than everything that has
   surrounded it since a given time was there at that time (discrete maximum principle on a set of cells).
7. *Salt held against the flow* (Proposition 4). A comparison principle that contains Theorem 3: salt that enters a
   set through its border stays below a comparison vector times the largest value met on the border. For a
   stationary flow the smallest such vector is the return fraction, which one solve gives. In closed form it is the
   product of the return ratios of the slices, the smaller roots of one quadratic per cell, and for layered flow
   with upwind advection it is (1 + Δx/d_L)^(−j), which tends to exp(−x/d_L): salt is held against a flow over a
   few dispersion lengths only. A ledger of a cut shows that a profile which thins out more slowly marks a store
   that is being emptied, or a supply within it.

Proposition 2 gives the order to which the statements for a frozen flow hold in the coupled model.

## Files

| file | what it does |
|---|---|
| `rg_setup.m`, `rg_par.m` | paths and the parameters shared by the experiments; the grid of the sections is that of the chloride study (`../../chloride_fk/matlab`) |
| `lib/vdt_ops.m`, `vdt_flux.m`, `vdt_res.m`, `vdt_step.m`, `vdt_march.m` | the variable-density section: flow operators and face fluxes, the transport residual with its Jacobians, one implicit step by Newton's method on the bordered system, and the march over a pumping history |
| `lib/rg_sec_cfg.m`, `rg_sec_grid.m`, `rg_sec_natural.m`, `rg_sec_base.m` | the synthetic section: parameters, grid with the slow zone and the well field, natural steady state, and the quarterly pumping schedule up to the sample |
| `lib/rg_base.m`, `rg_frozen.m`, `rg_history.m`, `rg_pumped.m`, `rg_age_nl.m` | synthetic section, the step operator along a realised flow, coupled histories with exact labels and adjoint weights |
| `lib/rg_principal.m`, `rg_aged.m` | slowest flushing mode (right and left vectors); survival weights by powers of the step operator (Theorem 1) |
| `lib/rg_slab.m` | series solution of the release of a layer with fresh faces, and the half-space flux (Proposition 3) |
| `lib/rg_aqsection.m` | the synthetic section with a 16 m layer of very low permeability between two gravel layers |
| `lib/rg_cut.m` | slices of a section along the flow: the water that each cell passes seaward and landward, the return ratios of Proposition 4 and their running maxima, the return fraction of the cells landward of a cut, and the transfers of the ledger |
| `lib/rg_marker.m`, `rg_moldiff.m`, `rg_gt.m`, `rg_exchange.m`, `rg_hilbert.m`, `rg_birkhoff.m`, `rg_knap.m`, `rg_lp.m` | markers, molecular diffusion, sodium exchange, the projective metric, the knapsack bound and two linear programmes: the field runs use them for sodium and the survival caps, and the shared experiments for the statements of Paper I that they compute in the same run |
| `lib/rg_json.m`, `rg_omap.m`, `rg_fk_section.m` | writing of the result files, ordered maps for them, and one field section (below) |
| `rg_exp_truth.m` | structure of the operators (Lemma 1), labels, three histories with the same chloride, the markers along them, relic strengths 0.02 to 1 in the coupled model (Proposition 2); writes `out/rg_truth.mat` |
| `rg_exp_survival.m` | slowest mode, survival cap against the age (Theorem 1), the later sample, checks with the coupled model; writes `out/rg_survival.mat` |
| `rg_exp_aquitard.m` | a relic in a layer of very low permeability: one-dimensional check and the section with a 16 m layer (Proposition 3); writes `out/rg_aquitard.mat` |
| `rg_exp_robust.m` | Theorems 2 and 3 and Corollary 1: envelopes of a family of five natural flows, their eigenvalues, the bounds of the joint spectral radius, random and periodic sequences, a shore that moves, and the certificate on sets of cells; writes `out/rg_robust.mat` |
| `rg_exp_decide.m` | Corollary 2 on the section with a layer, with the store of the stretch empty and full at the emplacement; the residual isotope signature of Proposition 3(d); the same run gives Theorem 4 of Paper I; writes `out/rg_decide.mat` |
| `rg_exp_tail.m` | Proposition 4 on the natural flow of the section: return ratios and return fraction, the product of the running maxima as comparison vector, the closed form of layered flow, the ledger of the cuts along 1000 years of a draining relic, the certificates against those of Theorem 3, and a family of five flows with random sequences; writes `out/rg_tail.mat` |
| `rg_fk_export.m`, `lib/rg_fk_section.m`, `rg_exp_fk.m` | field site: section A–A′ of the chloride study for the members of its posterior at the 5th, 50th and 95th percentile of the deep-wedge area, solved by `fkcl_section` (`../../chloride_fk/matlab`); structure, survival caps, the later sample, coupled flushing, pumping; writes `out/rg_fk_<member>.mat` |
| `rg_collect.m` | every number of Paper II; writes `res/relic_go.json` (synthetic test) and `res_fk/relic_go_fk.json` (field site) |
| `rg_figs.m` | the figures of Paper II (table below): 190 mm wide, Arial 10 pt (axis titles 11 pt, panel labels 12 pt), vector PDF with embedded fonts and PNG at 300 dpi in `figs/`, PNG at 600 dpi in `figs/hires/`; every number drawn is printed to `figs/log_figs.txt` |
| `rg_text_values.m` | the values that the text derives from the results with a formula: distances on the map, dispersion lengths, decay times and lengths, the rule of the moving shore, the release of clay layers and its fall in 25 years, a limit of the synthetic test; writes `res/text_values.json`, `res_fk/text_values.json` |
| `run_all.m` | runs every computation of Paper II in dependency order, from the synthetic test to the figures (65 jobs) |
| `out/log_*.txt`, `out/run_<job>.log` | logs of the runs (not kept; `run_all.m` writes them again) |

## Figures

| figure of the paper | file in `figs/` | drawn by |
|---|---|---|
| Fig. 1 | `rg_fig3_survival` | `rg_figs.m` |
| Fig. 2 | `rg_fig5_layer` | `rg_figs.m` |
| Fig. 3 | `rg_fig7_robust` | `rg_figs.m` |
| Fig. 4 | `rg_fig8_tail` | `rg_figs.m` |
| Fig. 5 | `rg_fig9_between` | `rg_figs.m` |
| Fig. 6 | `rg_fig11_fk_site` | `res_fk/rg_figs_fk.m` |
| Fig. 7 | `rg_fig14_fk_age` | `res_fk/rg_figs_fk.m` |
| Fig. 8 | `rg_fig15_fk_boundary` | `res_fk/rg_figs_fk.m` |

The files keep the numbers of the code of both papers, so that the two folders draw the same figure under the same
name. `rg_figs(k)` draws the figures whose file numbers are in `k`; `rg_figs` draws them all.

## Run

GNU Octave 8 or MATLAB, from this folder (times on one core of a 4-core machine):

```
octave --no-gui --eval "addpath(pwd); rg_exp_truth"                # 11 min
octave --no-gui --eval "addpath(pwd); rg_exp_survival"             # 5 min
octave --no-gui --eval "addpath(pwd); rg_exp_aquitard"             # 5 min
octave --no-gui --eval "addpath(pwd); rg_exp_robust"               # 14 min
octave --no-gui --eval "addpath(pwd); rg_exp_decide"               # 2 min
octave --no-gui --eval "addpath(pwd); rg_exp_tail"                 # 20 s
octave --no-gui --eval "addpath(pwd); rg_fk_export"                # field site: the three sections, 8 min
octave --no-gui --eval "addpath(pwd); rg_exp_fk('p50')"            # also 'p05' and 'p95'; 8 to 18 min each
octave --no-gui --eval "addpath(pwd); rg_collect"
xvfb-run -a octave --no-gui --eval "addpath(pwd); rg_figs([3 5 7 8 9])"   # the figures of the synthetic test
```

The field computations need `res_fk/hydrochem.json` and `res_fk/fk_maps.json` (`rg_fk_chem`, `rg_maps_data`), and
some of them need others before them; `run_all` (below) knows the order.

## The synthetic test

A vertical section of 5 km by 80 m (1000 cells) with a slow zone, a well field that pumps from 1965 and a sample in
mid-2001. The truth is a relic of 30% seawater left in the slow zone 300 years before 1965, at an inflow of
0.86 m²/d.

- Structure (Lemma 1): no positive off-diagonal entry, row and column sums equal to the boundary flows to 3 × 10⁻¹³.
- Labels: the sample of 0.0540 of seawater (1074 mg/L) is 0.0238 relic and 0.0303 modern; the labels add up to the
  chloride to 4 × 10⁻¹⁴. Two other histories, seawater only and relic only, give the same chloride.
- Survival (Theorem 1): the slowest mode has an e-folding time of 92 y. A relic that supplies the relic part of the
  truth is at most 620 y old (475 y in the slow zone); its true age is 300 y.
- Relic strength (Proposition 2): the frozen-flow weights give the relic part within −0.4% to +9.4% for relics of
  2% to 100% of seawater. The difference of a run with the relic and a run without it underestimates the relic part
  by 20% to 29% at every strength: its ratio to the relic part settles near 0.72 as the relic weakens, and not at
  one.
- Layer of low permeability (Proposition 3): the release stays below the half-space flux; the cap of the water that
  leaves the gravel follows the plug-flow closed form within 0.5% to 4.5% from 100 y on and exceeds its half-space
  form by up to 8%, because dispersion smooths the plug-flow peak; the mass-balance bound holds in every year.
- Flows that change (Theorem 2): for five inflows between 0.8 and 1.5 m²/d the envelopes have the yearly factors
  0.996662 and 0.997200 (e-folding times of 299 and 357 y, about three times that of the slowest flow); the joint
  spectral radius lies between 0.991421 and 0.996662. The family bounds the age of the relic of the truth by a
  longer time than any single flow does. For a shore that moved at 2.5 m/y the bound of Corollary 1 is 0.049, and
  relics emplaced behind the moving shore reached at most 67% of their bound.
- Certificate (Theorem 3): the inequality held on 178 sets around the wells, where no certificate can be issued
  because the wedge passes the border; in the clay layer it certifies 0.950 of the 0.993 of seawater at the centre
  100 y after the emplacement.
- Rise between two sections (Corollary 2): the relic gained between two sections 1000 m apart reaches at most 95%
  of the bound when the relic lies in the layer only and 99% when the whole section was filled with it. The flow
  limit with the stored term is never below the true flow (smallest ratio 2.2). The release term alone falls to
  0.09 of the true flow in the second run and stays below it for 58 years: a stretch that drains its own salt
  shows a rise between two sections without any release. The residual isotope signature agrees with the
  one-dimensional solution to 5 × 10⁻⁴ per mil from two time constants on, and with the published profile of the
  Tournemire argillite for ratios of the diffusion coefficients between 1.0016 and 1.0022.
- Salt held against the flow (Proposition 4): landward of the circulation of the wedge (720 cells) the return
  ratios lie between 0.030 and 0.161, with the median 1/(1 + Δx/d_L) = 0.0909 for columns of 100 m and a
  dispersion length of 10 m. The two forms of the return fraction agree to 5 × 10⁻¹⁵, and it falls from 0.091
  beside the cut to 10⁻³⁸ at the inland boundary. The product of the running maxima satisfies the comparison
  inequality in every row; in the layered part the return fraction equals the closed form to within 0.7%. Along
  1000 years of a draining relic no label exceeded its bound, the ledger of the cuts closed to 2 × 10⁻¹³, and the
  seaward transfer of the modern label fell from slice to slice by the factor of the proposition, while that of
  the relic exceeded it up to eleven times. Theorem 3 certifies nothing for the wells, because the border carried
  up to 0.30 of seawater; with the return fraction, 0.055 of the 0.070 that the wells hold after 50 years is
  certified as salt that was landward of the cut (true part 0.070). For a family of five flows the bound held in
  20 random sequences of 500 yearly steps.

## Field site

The paper applies the theory to the Fushë-Kuqe aquifer (Albania): section A–A′ with members of the posterior of
the chloride study, the thin gravel layer of a profile of 1999, and wells read from maps. The areal chloride model,
its prior draws and its resample are in `../../chloride_fk`; the run starts from the coordinates of the workbook
(`fkcl_geo.m`: the shoreline, the origin and the places). The first runs on the three sections are
`rg_fk_export.m`, `lib/rg_fk_section.m` and `rg_exp_fk.m`. Every later run is in `res_fk/`:

| file | what it does |
|---|---|
| `res_fk/rg_fk_chem.m` | hydrochemistry of the workbook: seawater and fresh end members, the wells; writes `hydrochem.json` |
| `res_fk/rg_maps_data.m` | the values read from the maps: wells, classes of total dissolved solids, water types, the profile of 1999, the shore; writes `fk_maps.json` |
| `res_fk/fk_obs.m` | the observed values (hydrochemistry, exchange, maps) that the runs compare with |
| `res_fk/fk_ens.m`, `fk_areal.m`, `fk_members.m`, `fk_secin.m`, `fk_cell.m`, `fk_ncdf.m`, `fk_saverage.m` | the calibrated ensemble of the areal model with the sea boundary at the lagoon shore or at the open coast, its members at the mapped wells, and the inputs of a section for one member |
| `res_fk/rg_ens_open.m` | the calibration with the sea boundary at the open coast, against that at the lagoon shore; writes `ens_open.json`, and the three open-coast sections |
| `res_fk/rg_ens_depth.m` | the 2000 members at the mapped wells and depths, at well 340 moved to the open-coast distance, and at the P wells moved by up to 1 km; writes `ens_depth.json`, `ens_far.json`, `ens_shift.json` |
| `res_fk/rg_ens_sections.m` | 25 sections from each calibration, spread over the deep-wedge area; writes `ens_sections.json` |
| `res_fk/members.json` | which members the sections were cut for (several members often share an area), and the uniform number of the resample |
| `res_fk/rg_exp_fk2.m`, `rg_exp_fk2rob.m`, `rg_exp_fk2flush.m`, `rg_exp_fk3flushq.m` | families of flows on the three sections, and natural flushing by the coupled model against the frozen cap |
| `res_fk/rg_exp_fk3shore.m` | the coupled run with a shore that advances seaward |
| `res_fk/rg_exp_fk3open.m`, `rg_exp_fk3coast.m`, `rg_exp_fk3draw.m`, `rg_exp_fk3drawo.m` | the open coast, the coastal wells 503 and 341, and the drawdown of the pumping |
| `res_fk/rg_exp_fk3grid.m`, `rg_exp_fk3gridc.m` | the finer grid |
| `res_fk/rg_exp_fk3forget.m`, `rg_exp_fk3secens.m`, `rg_exp_fk3tail.m` | forgetting on the sections, the ensembles of 25 sections, and the decay against the flow on them |
| `res_fk/rg_exp_profile.m`, `rg_exp_profile_pump.m` | the thin layer of the profile of 1999, with and without pumping |
| `res_fk/rg_exp_fkshift.m` | the natural state of the sections against the distance from the shore |
| `res_fk/rg_exp_fkwellpump.m`, `rg_exp_fkwellpair.m` | pumping alone at the wells of the profile of 1999, and the pair test of the inland wells |
| `res_fk/rg_exp_fktail.m` | salt held against the natural flow on the three sections |
| `res_fk/rg_exp_fkdisp.m` | the sections at the percentiles 5, 50 and 95 of both boundaries recomputed with longitudinal dispersivities of 10, 50, 100 and 300 m: return fractions of Proposition 4, toe of the wedge, largest age of a relic at well 340, slowest flushing mode and mean age of the water |
| `res_fk/rg_exp_fkclay2.m` | the release of the clay for the time since the stretch of the 1999 profile emerged, and with a vertical flow through the clay (its Péclet number) |
| `res_fk/rg_fk_params.m` | the parameters of the sections, the prior and the posterior of their calibration and the effective sample sizes, for the table of parameters |
| `res_fk/rg_exp_fkpumpcap.m` | the survival cap of Step 2 with the 36 years of abstraction that preceded the sample |
| `res_fk/rg_fig_data.m`, `rg_fig_data8.m`, `rg_figs_fk.m` | the arrays of the field figures and the closed forms that need no run (`fk_fig.json`, `fk_fig8.json`), and the field figures |
| `res_fk/*.json` | the results that the field sections of the paper quote |

To repeat every computation, from this folder in GNU Octave or MATLAB:

```
run_all          % 65 jobs, four processes at a time; logs in out/ and run_all.log
run_all(0)       % the same jobs one after the other in this session
```

The workbook `../../data/Fushe_Kuqe_All_Data.xlsx`, part of this folder, is the property of the
Albanian Geological Survey and of A. Beqiraj, who gave permission to redistribute it with these papers.

## Limits

- The statements hold for the discrete model with the properties (A1) to (A4) of the paper, which upwind two-point
  schemes have. They say nothing about the discretisation error.
- Theorem 1 holds for a flow that does not depend on the relic. It gives the leading term for weak relics
  (Proposition 2); a dense relic in the mobile part changes the flow, and the coupled model has to be run.
- Theorem 2 covers flows that change within a family of step matrices in a fixed geometry; a changing sea level or a
  moving shore alters the geometry and enters only through Corollary 1. The corollary counts salt that the sea
  emplaced where it stood, not the wedge that reached inland of a past shore. The envelopes are conservative, and the
  bound depends on the range that is granted to the family.
- Theorem 3 needs the record of chloride on a closed border of the set.
- Proposition 4 needs the flow on the set for every step of the record. Its closed forms hold for slices that are
  linked to their neighbours only, and the layered form for upwind advection. On a grid the return fraction is
  larger than in the continuum, because the columns add numerical dispersion: bounds computed on a grid are on the
  safe side.
- The closed form of the age bound in Theorem 1(d) holds when the relic can be at least one step old; the caps are
  computed directly, because the asymptote is approached late.
- The plug-flow form of Proposition 3(c) is a statement about a model and not a bound for a dispersive layer; the
  mass-balance form holds for any mixing.
- Proposition 2 assumes that the operators of the realised history depend Lipschitz continuously on the strength of
  the relic. This is not proved; the two orders are tested numerically.
- The novelty statement rests on a search of indexed abstracts.

## Verification of the references

Every reference of the paper with a DOI was checked on Crossref (the records are in `res/refs_relic.json`). Journal
articles could not be read in full while the paper was written. The statements that rest on abstracts, records or
search summaries are to be checked against the full texts before submission: the sentences of Kumanova et al.
(2014) on the age and the origin of the brackish water; the ratios of the diffusion coefficients of the chlorine
isotopes of Desaulniers et al. (1986), Eggenkamp et al. (1994), Groen et al. (2000) and Eggenkamp and Coleman
(2009); the profile of Le Gal La Salle et al. (2013); the diffusion coefficients of Barone et al. (1990) and Kuang
et al. (2015); the dates and rates of the shoreline history of Uncu (2011), Mathers et al. (1999) and Balla (2015);
the radiocarbon ages of Jacks et al. (2013); and the readings of Eftimi et al. (2023) and Raço et al. (2022).
