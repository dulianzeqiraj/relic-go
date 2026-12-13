# RELIC-GO, Paper I: is it modern seawater?

MATLAB code of Paper I (its title is in the README at the root of this folder): the synthetic verification of every
statement of the paper and its application to the Fushë-Kuqe aquifer. Each statement below is named by its number
in Paper I. Some experiments also compute statements of the companion Paper II in the same run; their comments
name those by "Paper II".

**The question.** Chloride in a coastal well can be modern seawater, which belongs to the present circulation (the
wedge, seawater drawn in by pumping), or relic seawater from an earlier marine stage. The two call for opposite
decisions, and a chloride value cannot tell them apart.

**The innovation.** One operator-contrast identity from which the rules for reading the markers of the origin of
chloride follow, each with the exact condition under which it holds, among them a sign rule for sodium under
non-linear exchange in any dimension and for any flow history. It belongs to a theory of bounds and identities for
the origin of chloride that does not reconstruct one history: it derives what every admissible history must
satisfy, in the discrete variable-density transport model itself, so that every statement can be checked to
round-off.

1. *Exact labels* (Proposition 1). Two labels carried by the realised flow split the chloride of any sample into a
   relic part and a modern part; adjoint weights give both parts for every initial relic field.
2. *One operator-contrast identity* (Theorem 1) for the deviation of any marker from chloride, with its corollaries:
   conservative markers of marine signature are blind to the origin for every flow; a retarded cation shows a deficit
   where chloride has risen and an excess where it has fallen; the heavy chlorine isotope deviates only where
   chloride moves by molecular diffusion; a decaying marker is a clock.
3. *Exchange as it is* (Theorem 2 and Proposition 2). For sodium that exchanges by a non-linear isotherm the marched
   deviation equals a secant identity with positive weights. A deficit records chloride that rose and an excess
   chloride that fell, in any dimension and for any history of the flow, under two hypotheses on the isotherm; for
   the isotherm of Gaines and Thomas the second one is an explicit condition on the fresh end-member.
4. *Forgetting* (Theorem 3). The ratio of what two samples receive from a relic lies in a sharp interval that
   shrinks with the age (projective metric of Hilbert, contraction theorem of Birkhoff), so the relic part of a
   later sample is bounded from both sides without knowledge of the relic field.
5. *Sharp identified sets* (Proposition 3). The values that the data admit for any linear quantity of the relic form
   an interval whose ends are attained by threshold fields (continuous knapsack).
6. *Which measurements decide* (Theorem 4). For given candidate origins the shares that a panel of markers admits
   form a polytope; the precision that detects a share has a closed form; the smallest deciding panel is a
   set-covering problem.

## Files

| file | what it does |
|---|---|
| `rg_setup.m`, `rg_par.m` | paths and the parameters shared by the experiments; the grid of the sections is that of the chloride study (`../../chloride_fk/matlab`) |
| `lib/vdt_ops.m`, `vdt_flux.m`, `vdt_res.m`, `vdt_step.m`, `vdt_march.m` | the variable-density section: flow operators and face fluxes, the transport residual with its Jacobians, one implicit step by Newton's method on the bordered system, and the march over a pumping history |
| `lib/rg_sec_cfg.m`, `rg_sec_grid.m`, `rg_sec_natural.m`, `rg_sec_base.m` | the synthetic section: parameters, grid with the slow zone and the well field, natural steady state, and the quarterly pumping schedule up to the sample |
| `lib/rg_base.m`, `rg_frozen.m`, `rg_history.m`, `rg_pumped.m`, `rg_age_nl.m` | synthetic section, the step operator along a realised flow, coupled histories with exact labels and adjoint weights |
| `lib/rg_marker.m`, `rg_moldiff.m` | a non-conservative marker along a history and the identity of Theorem 1; the molecular-diffusion part of the operator |
| `lib/rg_principal.m`, `rg_aged.m` | slowest flushing mode (right and left vectors); survival weights by powers of the step operator |
| `lib/rg_hilbert.m`, `rg_birkhoff.m` | projective distance of Hilbert, projective diameter and contraction coefficient of Birkhoff |
| `lib/rg_knap.m` | sharp bound of a linear target over bounded fields that reproduce one datum (Proposition 3) |
| `lib/rg_gt.m`, `rg_exchange.m`, `rg_cap.m` | the isotherm of Gaines and Thomas for sodium against the lumped divalent cations; sodium along a realised history by Newton's method, the secant identity of Theorem 2 with its adjoint weights and the bound by the falls of Corollary 5(b); the bound of Corollary 5(a) for every flow |
| `lib/rg_mcx_eq.m` | exchange of Na, K, Ca and Mg in equilibrium (Gaines and Thomas, the constants of the PHREEQC database), by Newton's method on the log of the free sodium in every cell |
| `lib/rg_lp.m` | sharp bounds of the share of a group of origins over the polytope of Theorem 4 (two linear programmes) |
| `lib/rg_slab.m`, `rg_aqsection.m`, `rg_cut.m` | the release of a layer with fresh faces (series solution), the synthetic section with a layer of very low permeability, and the slices of a section along the flow; `rg_exp_decide.m`, `rg_collect.m` and the field runs call them |
| `lib/rg_json.m`, `rg_omap.m`, `rg_fk_section.m` | writing of the result files, ordered maps for them, and one field section (below) |
| `rg_exp_truth.m` | structure of the operators (Lemma 1), labels, three histories with the same chloride, the markers along them, relic strengths 0.02 to 1 in the coupled model; writes `out/rg_truth.mat` |
| `rg_exp_survival.m` | slowest mode, forgetting (Theorem 3), the later sample, checks with the coupled model; the same run gives the survival cap of Paper II; writes `out/rg_survival.mat` |
| `rg_exp_family.m` | the inflow is not known: a family of 14 inflows and the identified set of the relic share (Proposition 3); writes `out/rg_family.mat` |
| `rg_exp_exchange.m` | Theorem 2 and Proposition 2: hypotheses of the isotherm, the secant identity along four histories, the sign rule on monotone histories (frozen and coupled), the budget, the long flushing, and a fresh water for which the second hypothesis fails; writes `out/rg_exchange.mat` |
| `rg_exp_chord.m` | the linear model of Corollary 2 with retardation factors fitted to the isotherm (1 plus its chord slope between fresh water and seawater), along the four histories of Table 3; writes `res_fk/syn_chord.json` |
| `rg_exp_capsyn.m` | the two bounds of Corollary 5 along the four histories of Table 3: the bound for every flow in every cell after every step (`lib/rg_cap.m`), and the bound by the falls of the equilibrium loading in the sample; writes `res_fk/syn_cap.json` |
| `rg_exp_decide.m` | Theorem 4: random polytopes, the closed form of the precision, the smallest deciding panel; the same run gives Corollary 2 and Proposition 3(d) of Paper II on the section with a layer; writes `out/rg_decide.mat` |
| `rg_fk_export.m`, `lib/rg_fk_section.m`, `rg_exp_fk.m` | field site: section A–A′ of the chloride study for the members of its posterior at the 5th, 50th and 95th percentile of the deep-wedge area, solved by `fkcl_section` (`../../chloride_fk/matlab`); structure, survival caps, the later sample, coupled flushing, pumping; writes `out/rg_fk_<member>.mat` |
| `rg_collect.m` | every number of Paper I; writes `res/relic_go.json` (synthetic test) and `res_fk/relic_go_fk.json` (field site) |
| `rg_figs.m` | the figures of Paper I (table below): 190 mm wide, Arial 10 pt (axis titles 11 pt, panel labels 12 pt), vector PDF with embedded fonts and PNG at 300 dpi in `figs/`, PNG at 600 dpi in `figs/hires/`; every number drawn is printed to `figs/log_figs.txt` |
| `rg_text_values.m` | the values that the text derives from the results with a formula: distances on the map, the fall in 25 years of the release of clay layers, the contraction of Birkhoff in the synthetic test; writes `res/text_values.json`, `res_fk/text_values.json` |
| `run_all.m` | runs every computation of Paper I in dependency order, from the synthetic test to the figures (66 jobs) |
| `out/log_*.txt`, `out/run_<job>.log` | logs of the runs (not kept; `run_all.m` writes them again) |

## Figures

| figure of the paper | file in `figs/` | drawn by |
|---|---|---|
| Fig. 1 | `rg_fig1_labels` | `rg_figs.m` |
| Fig. 2 | `rg_fig2_markers` | `rg_figs.m` |
| Fig. 3 | `rg_fig6_exchange` | `rg_figs.m` |
| Fig. 4 | `rg_fig4_identified` | `rg_figs.m` |
| Fig. 5 | `rg_fig10_decide` | `rg_figs.m` |
| Fig. 6 | `rg_fig11_fk_site` | `res_fk/rg_figs_fk.m` |
| Fig. 7 | `rg_fig12_fk_wedge` | `res_fk/rg_figs_fk.m` |
| Fig. 8 | `rg_fig13_fk_sodium` | `res_fk/rg_figs_fk.m` |
| Fig. 9 | `rg_fig16_fk_2035` | `res_fk/rg_figs_fk.m` |
| not in the paper | `rg_fig17_fk_aquifer`, `rg_anim_fk_2035_q100.gif`, `rg_anim_fk_2035_q20.gif` | `res_fk/rg_figs_fk.m` |

The files keep the numbers of the code of both papers, so that the two folders draw the same figure under the same
name. `rg_figs(k)` draws the figures whose file numbers are in `k`; `rg_figs` draws them all.

## Run

GNU Octave 8 or MATLAB, from this folder (times on one core of a 4-core machine):

```
octave --no-gui --eval "addpath(pwd); rg_exp_truth"                # 11 min
octave --no-gui --eval "addpath(pwd); rg_exp_survival"             # 5 min
octave --no-gui --eval "addpath(pwd); rg_exp_family(1, 3)"         # parts 1, 2 and 3 side by side, 4 min each
octave --no-gui --eval "addpath(pwd); rg_exp_family('collect')"
octave --no-gui --eval "addpath(pwd); rg_exp_exchange"             # 6 min
octave --no-gui --eval "addpath(pwd); rg_exp_chord"                # 1 min
octave --no-gui --eval "addpath(pwd); rg_exp_capsyn"               # 2 min
octave --no-gui --eval "addpath(pwd); rg_exp_decide"               # 2 min
octave --no-gui --eval "addpath(pwd); rg_fk_export"                # field site: the three sections, 8 min
octave --no-gui --eval "addpath(pwd); rg_exp_fk('p50')"            # also 'p05' and 'p95'; 8 to 18 min each
octave --no-gui --eval "addpath(pwd); rg_collect"
xvfb-run -a octave --no-gui --eval "addpath(pwd); rg_figs([1 2 4 6 10])"   # the figures of the synthetic test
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
- Markers: the identity of Theorem 1 reproduces the marched deviation to round-off. The conservative marker is blind
  in all three histories; the retarded marker deviates by −0.914, +0.293 and +1.835 of the chloride. In the truth
  the excess is the sum of +0.980 from the flushing before 1965 and −0.687 from the pumping period: a sample whose
  chloride is 56% modern seawater has an excess.
- Forgetting (Theorem 3): the slowest mode has an e-folding time of 92 y. The sharp interval of the ratio of the
  later to the earlier sample shrinks from [0.065, 9 × 10⁴] at age zero to [0.46, 0.95] at 300 y and
  [0.493, 0.515] at 1000 y; 2000 random relics never leave it.
- Identified set (Proposition 3): with the inflow unknown (14 inflows), the relic share is at most about 0.97 for a
  relic at least 300 y old (between 0.91 and 0.98, the shares of the last inflow that admits the age and of the next
  one), about 0.65 (0.49 to 0.66) for 500 y and below 0.18 for 1000 y. The lower end is zero throughout.
- Non-linear exchange (Theorem 2): the secant identity reproduces the marched sodium deviation to a relative
  2 × 10⁻¹³ along four histories; every adjoint weight is positive. The constant retardation factor overstates the
  deviation by factors of 2.6 and 9.2 and gives the wrong sign for the truth, where +0.192 from the ageing steps and
  −0.207 from the pumping steps sum to −0.016. On monotone histories the sign holds in every cell, with the frozen
  and with the coupled flow. For a soft sodium-rich fresh water the condition of Proposition 2 fails and sodium is
  in excess in 178 of the 1000 cells although chloride rises everywhere.
- Decisions (Theorem 4): in 2000 random cases the polytope was never empty and contained the true shares; the
  closed form of the precision agreed with the linear programme to 5 × 10⁻¹⁶; the greedy rule found a smallest
  deciding panel in 276 of 282 tables.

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
| `res_fk/rg_exp_fk2.m`, `rg_exp_fk2rob.m` | families of flows on the three sections |
| `res_fk/rg_exp_fkcap.m` | the bounds of Corollary 5 for pumping histories that stop between 1970 and 1995 or continue to 2001, from each band of the median and the low-intrusion member; writes `fkcap_p50.json`, `fkcap_p05.json` |
| `res_fk/rg_exp_fk3open.m`, `rg_exp_fk3coast.m`, `rg_exp_fk3draw.m`, `rg_exp_fk3drawo.m` | the open coast, the coastal wells 503 and 341, and the drawdown of the pumping |
| `res_fk/rg_exp_fk3grid.m`, `rg_exp_fk3gridc.m` | the finer grid |
| `res_fk/rg_exp_fk3forget.m`, `rg_exp_fk3secens.m`, `rg_exp_fk3tail.m` | forgetting on the sections, the ensembles of 25 sections, and the decay against the flow on them |
| `res_fk/rg_exp_profile.m`, `rg_exp_profile_pump.m`, `rg_exp_profile2035.m` | the thin layer of the profile of 1999, with and without pumping; `rg_exp_profile2035.m` carries it from 1965 to 2035 with the pumping kept, stopped in 1999, or with the salt of the map of 1999 as a relic; writes `profile2035.json` |
| `res_fk/rg_fk_rev.m` | the four complete analyses of the workbook (ion balance, seawater share, deviations of every ion from mixing), the sodium of the fresh end member at which the sign at well 340 turns, the dispersion of the grid of the sections, and the sections of the two ensembles whose transmissivity lies in the documented range; writes `fk_rev.json` |
| `res_fk/rg_exp_mcx.m` | a column of 2000 m with Na, K, Ca and Mg on the exchanger, against sodium against the lumped cations, under rising, falling and reversed chloride, and the change of sodium when the total of the cations falls in one cell; writes `fk_mcx.json` |
| `res_fk/rg_fk_aquifer.m` | the aquifer as built from the workbook (polygon, wells, conductivity, shoreline, sea contact) and the share of the 2000 members whose screens hold more than 250 mg/L of chloride; writes `fk_aquifer.json` |
| `res_fk/rg_exp_fkwells.m`, `rg_exp_fkshift.m` | the natural state of the sections at the mapped wells, and against the distance from the shore |
| `res_fk/rg_exp_fkwellpump.m`, `rg_exp_fkwellpair.m` | pumping alone at the wells of the profile of 1999, and the pair test of the inland wells |
| `res_fk/rg_fig_data.m`, `rg_figs_fk.m` | the arrays of the field figures (`fk_fig.json`), the field figures and the two animations of the profile from 1965 to 2035 (`figs/rg_anim_fk_2035_q100.gif`, `rg_anim_fk_2035_q20.gif`) |
| `res_fk/*.json` | the results that the field sections of the paper quote |

To repeat every computation, from this folder in GNU Octave or MATLAB:

```
run_all          % 66 jobs, four processes at a time; logs in out/ and run_all.log
run_all(0)       % the same jobs one after the other in this session
```

The workbook `../../data/Fushe_Kuqe_All_Data.xlsx`, part of this folder, is the property of the
Albanian Geological Survey and of A. Beqiraj, who gave permission to redistribute it with these papers.

## Limits

- The statements hold for the discrete model with the properties (A1) to (A4) of the paper, which upwind two-point
  schemes have. They say nothing about the discretisation error.
- Theorem 3 and Proposition 3 hold for a flow that does not depend on the relic. They give the leading term for weak
  relics; a dense relic in the mobile part changes the flow, and the coupled model has to be run.
- Theorem 2 covers one exchanging pair with the transport of chloride and a water whose composition follows the
  mixing; the sign rule needs the two hypotheses (E1) and (E2), and (E2) fails for a soft sodium-rich fresh water.
- Corollary 2, the sign rule for a retarded cation, is the linear case of Theorem 2. Mechanical dispersion is taken
  as non-fractionating for the chlorine isotopes.
- Theorem 4 takes the signature intervals of the origins as given.
- The novelty statement rests on a search of indexed abstracts.

## Verification of the references

Every reference of the paper with a DOI was checked on Crossref (the records are in `res/refs_relic.json`). Journal
articles could not be read in full while the paper was written. The statements that rest on abstracts, records or
search summaries are to be checked against the full texts before submission: the sentences of Kumanova et al.
(2014) on the age and the origin of the brackish water; the ratios of the diffusion coefficients of the chlorine
isotopes of Desaulniers et al. (1986), Eggenkamp et al. (1994), Groen et al. (2000) and Eggenkamp and Coleman
(2009); the reproducibility of the chlorine-isotope measurement of Godon et al. (2004); the dates and rates of the
shoreline history of Uncu (2011), Mathers et al. (1999) and Balla (2015); the radiocarbon ages of Jacks et al.
(2013); and the readings of Eftimi et al. (2023) and Raço et al. (2022).
