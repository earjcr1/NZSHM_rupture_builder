# Modified OpenSHA earthquake rupture set generator

This workflow builds an earthquake rupture set from an OpenSHA fault model's subsections. An ongoing rupture may continue to another fault subsection if the static stress change from the rupture so far favours slip there, and if continuing does not involve a U-turn or a complete change of focal mechanism. Each rupture gets a probability P calculated from data-based passing probabilities applied to its steps, gaps and bends, times a penalty for jumping far for its length. The rupture set is then thinned using those metrics: starting from the most probable rupture first, a rupture is left out when one already kept can stand for it at a cost of at most `MAX_DROP_COST` (1e-6). The cost is its probability times how unlike the two are. The output is an NZSHM22-style rupture-set folder, which the Gibbs sampler of rupture rates (`NZSHM_IFM_Gibbs`) reads as its `DATA_DIR`.

## Predecessors, and why this method

A fault-system inversion, as in UCERF3 (Field et al., 2014; Page et al., 2014) and the 2022 New Zealand National Seismic Hazard Model (NZSHM22; Gerstenberger et al., 2022, 2024), gives each rupture in a rupture set an annual rate. The rupture set decides which multifault ruptures can have a rate at all.
- **UCERF3** used binary plausibility filters: jumps of at most 5 km, azimuth changes of at most 60° at a jump and 560° in total, a cumulative rake change of at most 180°, and a Coulomb filter at each jump. Faults connected only at their closest pair of subsections.
- **Milner et al. (2022)**, whose workflow NZSHM22 adopted, replaced the azimuth rules with Coulomb measures, allowed jumps of up to 15 km and capped the cumulative jump distance (about 21 km). One connection per pair of faults is chosen before any rupture is built.

The workflow here is a variant of Milner et al.'s, differing in three main ways:
- **No connection points fixed in advance.** At each switch, the crossing to each neighbouring fault is the one the stress favours most, given the rupture built so far.
- **One stress test, on the whole rupture so far.** The landing subsection must be loaded by the entire rupture up to the switch. A second model, without the last subsection, removes jumps that only work right at the tip. The test pools every patch of the landing subsection and every friction from 0 to 1, so no single friction coefficient has to be chosen.
- **Turns as geometry, mechanism as the Kagan angle.** Each switch is bounded by turn limits on the rupture's path and by the Kagan angle (the rotation between double couples) against every subsection so far. Azimuth sums are not used: they grow with mapping detail.

### Comparison to OpenSHA settings for the NZSHM22 411k set

As of 2026-12-28, with the notebook's current settings. The 411k set's zip does not record its builder settings. Those below come from nzshm-runzi's `coulomb_rupture_sets_full.json`, last edited 52 minutes before the set was created. It sets a 15 km maximum jump, a 6 km adaptive distance (as in Milner et al., 2022), thinning factor 0, at least 2 subsections per fault section and per rupture, and the fault model. Everything else is the default of `NZSHM22_CoulombRuptureSetBuilder` in nzshm-opensha `b2754a2`, the jar used here. With these settings the jar reproduces a 2022 build of the set (OpenSHA 1.5.2) rupture for rupture: the same 411,270 ruptures in the same order, magnitudes the same to 1e-13. The same in both: the fault model (`fault_sections.geojson` is byte-identical to the 411k zip's), 2 km stiffness patches, at least 2 subsections per fault section, single-strand ruptures without splays, and jumps and junctions as OpenSHA defines them.

| | OpenSHA, as used for the 411k set | This builder |
|---|---|---|
| Where faults connect | One connection per pair of fault sections, fixed before any rupture is built: the pair that passes the connection filters as a two-fault rupture, then the best by ΔCFF within 2 km of the closest passing one. | No choice in advance: every crossing that passes the checks, given the rupture so far and its direction, with room for `MIN_PER_FAULT` subsections ahead, is a candidate, and least jumping from each start decides which landings are kept (see the rules). The same two faults can connect at different points in different ruptures. |
| Reach of a single jump | 15 km, in 3D. Over 6 km only from subsections with no shorter connection (adaptive). | Up to the jump budget, `TOTAL_JUMP_KM` (100 km), between the fault traces. From a dip-slip or oblique subsection, also the dip-slip cap: the jump's dip-slip part, (1 − w) times the closest 3D approach of the two subsections, at most `DS_MAX_3D_KM` (15 km), so 15 km at rake ±90 and 30 km at ±135. |
| Total jump | ∏ exp(−R / 3 km) ≥ 0.001 over the jumps, about 20.7 km, each R the 3D distance between the subsections' surfaces. | At most `TOTAL_JUMP_KM` (100 km), each jump the closest approach of the two subsections' surface traces in map view. |
| Stress at a switch | No single test; see the path filters. ΔCFF at μ = 0.5, summed over patch pairs, each capped at the receiving patch's self-stiffness. | The median ΔCFF pooled over the landing subsection's patches × friction 0–1 (evenly weighted, or tapered from `FRICTION_TAPER_FROM`), from 1 m of slip on the rupture so far (model 1) and without its last subsection (model 2): both above `DCFF_MIN_MPA` (0 MPa). Optionally (`STRESS_SLIP = 'area'`), from each model's average slip by NZSHM22's scaling instead of 1 m. No patch-pair cap. Sources beyond 150 km left out. |
| Coulomb path filters | For at least one starting fault: relative Coulomb probability ≥ 0.01 at every added subsection, and Coulomb favourability ratio ≥ 0.5 (N = 2), multiplied along the path. | None. |
| Net rupture Coulomb | More than 75% of subsection-pair interactions in the rupture positive. | None. |
| Slip rates | Relative slip-rate probability ≥ 0.05. | Not used. |
| Direction and mechanism | Cumulative rake change at most 360°. No turn or Kagan rule. | Turn at most `MAX_TURN_DEG` (135°) and Kagan angle at most `MAX_KAGAN_DEG` (90°), both against every subsection so far. At a jump, the jump vector (between the subsections' upper-edge ends) within `MAX_JUMP_PATH_DEG` (90°) of the pre-jump direction and 90° of the post-jump direction. |
| Indirect paths | Rejected where an earlier departure and the landing are the two ends of OpenSHA's fixed A–C connection, unless the jumps via B add up to less. Mostly catches triple junctions. | No landing on a subsection that other ruptures from the same start reach with less total jump both on the traces and in 3D, by landing on it or by landing earlier on its fault section and walking on. Every route compared is one the builder itself builds (least jumping from each start; see the rules). |
| Short runs on a fault | At least 2, except where a shorter run is the only way to connect. | At least `MIN_PER_FAULT` (2) subsections, or all of a smaller fault section, without exception. |
| Junctions | No mapping tolerance. | Where the departure and landing upper-edge ends are within `MAPPING_TOL_KM` (150 m), the jump-vector tests are skipped. A jump counts 0 km where the traces come within 150 m. |
| Thinning | None (thinning factor 0): every rupture that passes the filters is kept. | By cost (`MAX_DROP_COST`, x = 1e-6), with P from observed steps, gaps and bends rather than stresses, times a jump-to-length penalty h(x) fitted to observed ruptures (`JUMP_TO_LENGTH_PENALTY`). In order of P, a rupture is left out when a more probable kept rupture has P × (1 − J) ≤ x with it (J their area-weighted Jaccard similarity), or when P ≤ x. See Thinning. |
| Size | 411,270 ruptures, 226,511 of them M8 or more (largest M 8.54). | 455,165 ruptures built (100 km budget, dip-slip cap 15 km, paths not written at P 1e-8), 323,608 of them with P above 1e-7. The thinning by cost keeps 132,182, 14,753 of them M8 or more (largest M 8.40). |

### The kept set against the 411k set, in OpenSHA's report

OpenSHA's rupture-set report (`MAKE_REPORT`, the run folder's `report/`) draws the benchmark's kept set (red; x = 1e-6, see [The thinning by cost](#the-thinning-by-cost)) against the 411k set (blue), each as a fraction of its own ruptures:
- Length is on-fault, without the jumps.
- The report finds each rupture's jumps itself (OpenSHA's `RuptureConnectionSearch`): between consecutive fault sections, the least 3D distance between their subsections, on OpenSHA's grid. Build counts a jump on the traces, from the departing subsection to the landing one. So the report's jumps are mostly shorter than Build's; its largest is 69.3 km, Build's 69.5 km.
- The 411k set stops at 15 km a jump.
- The rake and azimuth changes are summed along each rupture. UCERF3's filters allowed 180° and 560°. The kept set's medians are 45° and 155°, and its largest values 340° and 566°.
- The Biasi and Wesnousky (2016, 2017) probability is OpenSHA's version: the passing probabilities of the jumps it finds, multiplied. It is not Build's P, which fits its own q to their data from steps, gaps and bends on the traces. The first bin holds everything at or below 1e-5, zeros included. The kept set's median is 0.022.
- The slip-rate difference is between a rupture's fastest and slowest fault sections. The kept set's median is 2.3 mm/yr.

| | |
|---|---|
| ![OpenSHA report: rupture length histogram, the benchmark's kept set against the 411k set](figures/report_hist_length.png) | ![OpenSHA report: rupture magnitude histogram, the benchmark's kept set against the 411k set](figures/report_hist_magnitude.png) |
| ![OpenSHA report: maximum jump distance histogram, the benchmark's kept set against the 411k set](figures/report_hist_max_jump.png) | ![OpenSHA report: cumulative jump distance histogram, the benchmark's kept set against the 411k set](figures/report_hist_cum_jump.png) |
| ![OpenSHA report: cumulative rake change histogram, the benchmark's kept set against the 411k set](figures/report_hist_cum_rake.png) | ![OpenSHA report: cumulative azimuth change histogram, the benchmark's kept set against the 411k set](figures/report_hist_cum_azimuth.png) |
| ![OpenSHA report: Biasi and Wesnousky (2016, 2017) probability histogram, the benchmark's kept set against the 411k set](figures/report_hist_bw_prob.png) | ![OpenSHA report: maximum slip rate difference histogram, the benchmark's kept set against the 411k set](figures/report_hist_max_slip_rate_diff.png) |

## The rules

The knob names are those of the notebook (`rupture_builder.ipynb`), with its current values.

- **Shape.** A rupture is a single strand (no forks). It has at least `MIN_PER_FAULT` (2) subsections on each fault section, or all of a smaller one, and at least 2 in all. It switches fault only at a jump or a junction, as OpenSHA defines them, and never returns to a fault it has left.
- **Mapping tolerance.** Fault surfaces, subsection edges or traces closer than `MAPPING_TOL_KM` (150 m) are taken as continuous. Distances are exact closest approaches between OpenSHA's subsection surfaces or their traces (`exact_geometry.py`), not OpenSHA's 1 km grid, which reads up to ~0.7 km long.
- **No indirect paths: least jumping from each start** (hardcoded: with `NO_INDIRECT` under `CONNECTION = 'bestpair'` and the empirical P, the notebook passes Build's `-Dfromstart` with `-Dfsorder` set by `LEAST_JUMPING_BY` ('trace_or_3d'), recorded as `FROM_START` in `settings.json`). A rupture may not land on a subsection that other routes from its start reach with less jumping, both on the traces and in 3D.
  - No connection points are chosen in advance. From each start subsection, in each direction, Build searches best-first. Every crossing that passes the checks below is a candidate: the jump tests, the turn and Kagan rules against the whole rupture, the stress test, room on the landing for `MIN_PER_FAULT` subsections (or all of a smaller fault section), the budget and the dip-slip cap.
  - A route's jumping is measured two ways. One is its total jump on the traces, as the budget and P count it. The other is its total 3D jump, each jump the exact closest approach of its two subsections' surfaces (`exact3_all.csv`, cached; `-Dfsexact`). Each is 0 within `MAPPING_TOL_KM` (150 m).
  - Each measure has a least at every subsection: the least with which a kept rupture from the same start reaches it, by landing on it or by landing earlier on its fault section and walking on. Each least comes from its own search, best-first by that measure alone, which keeps a landing only where it is at most the least there so far. Arrivals are taken in order of the measure, and the first to reach a subsection sets its least.
  - A third search, best-first by the total jump on the traces, writes the ruptures. It keeps a landing where the route's total trace jump is at most the trace least there, or its total 3D jump is at most the 3D least there. A measure whose search never reached the subsection does not keep it. Every rupture that either measure alone would keep is therefore kept, along with routes that mix the two.
  - Exact ties are kept.
  - Landings only: a rupture's steps along a fault section after a landing are not compared with other routes, so no rule cuts a rupture short part-way along a section. A jump stays allowed where the walk it would replace is refused, by the stress test or another rule.
  - Every route compared is one Build itself builds, with all its checks, so no unbuilt route counts against a rupture.
  - `LEAST_JUMPING_BY = 'trace'` keeps landings by the trace measure alone, in one search per start. On the whole model, the benchmark builds all of its 342,445 ruptures and 112,720 more.
  - At the benchmark's settings, the trace search took 3,458,227 arrivals from its queues and the 3D search 3,371,078. The writing search took 6,495,445 and kept 769,229 of them: 315,333 by the trace jump and 453,896 by the 3D jump alone.
- **Growth along a fault** is free: every end point is allowed.
- **Cumulative jump distance.** At most `TOTAL_JUMP_KM` (100 km; about 21 km in Milner et al., 2022). A jump's distance is the closest approach of the departing and landing subsections' surface traces in map view, and 0 within `MAPPING_TOL_KM`. That is how Biasi & Wesnousky and Rodriguez Padilla et al. measured the steps and gaps behind P (see The probability). For a dipping fault, it is more than OpenSHA's 3D distance between the surfaces. There is no separate limit on a single jump.
- **Candidate landings at a switch** (`JUMP_POINTS = 'upper_edge_ends'`). Any subsection on another fault within the budget, on the traces, can qualify. The jump is measured from the departure point, the leading end of the last subsection's upper edge, to a landing point, one of the two ends of the landing subsection's upper edge. The rupture then runs along the landing subsection away from that end. Every section's upper depth is 0, so the upper edges are the fault traces. Each landing point is refused if any of these fail:
  - the jump vector is within `MAX_JUMP_PATH_DEG` (90°) of the pre-jump direction, so the rupture does not jump backwards;
  - the jump vector is within 90° of the post-jump direction, so the rupture does not land and double back;
  - the post-jump direction is within `MAX_TURN_DEG` (135°) of the pre-jump one.

  A landing subsection with both its landing points refused is not a candidate. The directions run along the upper edges. Where the two points are within `MAPPING_TOL_KM`, only the last test applies, because the vector's direction is then mapping noise.
- **Against the whole rupture so far.** The landing's direction of travel must be within `MAX_TURN_DEG` of every subsection's so far. Its Kagan angle (from strike, dip and rake) must be within `MAX_KAGAN_DEG` (90°) of every subsection's.
- **The stress test** (`'cff'`). The source is 1 m of slip on every subsection of the rupture so far (model 1), and the same without the last subsection (model 2). A switch right after a rupture's first subsection therefore fails.
  - ΔCFF = Δτ − μΔσ is computed on every 2 km patch of the landing subsection, at each μ from 0 to 1 (step 0.01). Δτ is the shear stress change in the landing's rake, and Δσ the normal stress change, positive in compression.
  - Each model's score is the median over the patches × frictions pooled. Every friction counts evenly (`FRICTION_TAPER_FROM = None`), or, with a taper, fully up to `FRICTION_TAPER_FROM` (0.8 where used) and then less, falling linearly to 0 at 1.
  - The switch passes if both scores are above `DCFF_MIN_MPA` (0 MPa). In words: more than about half the landing's patch and friction combinations are loaded, in both models.
  - The scores only decide which crossings pass; P does not use them.
  - **The slip** (`STRESS_SLIP`). `'unit'` (the default): 1 m, as above. `'area'`: each model's sources slip by the average slip of a rupture of their area, D = 0.0746 √A m (A in km²), from NZSHM22's scaling M = log10 A + 4.2 with μ = 30 GPa, the export's. Model 1 slips by the rupture so far's, model 2 by its own (one subsection smaller). The areas are the export's, written to the run folder as `section_areas.csv`. `DCFF_MIN_MPA` is then in MPa of that slip, so a larger rupture loads its surroundings more, and farther. With a threshold above 0, a landing in a weakly loaded lobe (a jump across strike, say) needs a larger rupture behind it. At 0 the pass or fail is the same as with 1 m.

### Stiffness
As OpenSHA's rupture builder computes it, except for the cap and the patches' orientation:
- 2 km × 2 km patches fill each subsection surface. An Okada (1992) half-space with λ = μ = 30 GPa. Each source slips in its own rake, and shear is resolved in the receiver's rake.
- **No patch-pair cap.** OpenSHA caps each patch-pair ΔCFF at the receiving patch's self-stiffness, to tame the stresses next to patch edges where surfaces meet. The medians here barely move with a few near-field pairs: on the NZSHM22 fault model, leaving the cap out changed no rupture. Without it, the stored stresses are raw sums, free of friction, so every friction of the sweep is exact.
- **Patches oriented to grid north.** OpenSHA projects every patch into one UTM zone (59) but orients each by its geographic strike, with no correction for grid convergence. This turned patches by up to ~6° in NZ, and the same pair of faults got stresses differing by tens of percent depending on where it lay. Here each patch gets its grid strike, and the spread is under 1% (`scripts/checks/principles.py`, part 2a). OpenSHA's own Coulomb filters likely carry the same error.
- **Patches dip along DipDir.** OpenSHA gives each patch the strike of its trace, in the order of the trace's points, and dips it to that direction's right; only the patch centre follows `DipDir`. The fault model's traces run either way round (its `DipDir`, dips and rakes are the CFM's), so OpenSHA would mirror the patches of 1,142 dipping subsections in 292 fault sections about their centres. Their stresses, given and received, would be those of a fault dipping the other way (40–57% off on synthetic pairs). Stiff turns such patches by 180°, keeping centre, size, dip and rake (the rake counts from `DipDir` − 90, the CFM's convention). OpenSHA's own Coulomb filters likely carry the same error.
- Only sources within 150 km (centroids) of the receiver are included. Those beyond move a score by at most ~0.007 MPa.

## Thinning

The build gives 455,165 ruptures at the 100 km budget, with paths at or below P 1e-8 not written (see Build's pruning). Most are near-copies of others (the same faults with a subsection more or less at an end), and most are improbable. The thinning keeps the ruptures whose probability no near-copy carries, by a probability P that Build computes in its walk (`ruptures_all_relp.bin`).

### The probability

`PROBABILITY = 'empirical'`: passing probabilities taken from observed ruptures, with no stress model. Every step of the walk passes with

q = exp(−w (1 − g) d/λ_SS − (1 − w) (1 − g) d/λ_DS − g d/λ_GAP − A/λ_BEND).

A step is each subsection boundary the rupture crosses, along a fault as well as between faults. The terms:
- **w** is the departing subsection's strike-slip share: |cos rake| / (|cos rake| + |sin rake|), the slip vector's strike-slip component over the sum of its two components (`STRIKE_SLIP_SHARE = 'component'`). An oblique subsection blends the strike-slip and dip-slip rates. The fault model's oblique rakes give w = 0.267 (rakes 70 and 110), 0.5 (135) and 0.733 (20 and 160).
- **d** is the jump distance in km on the fault traces: the closest approach of the departing and landing subsections' surface traces in map view, as the observations were measured (0 along a fault, and within `MAPPING_TOL_KM`). The candidates and the budget take the same distance.
- **g** is the jump's gap share: cos² of the angle between the departing direction of travel and the jump path (from the leading trace end to the landing's trailing one, in map view), 0 at 90° or more. A jump straight ahead, between faults end to end, is a gap (g = 1). One sideways or back, between overlapping faults, is a step (g = 0). A jump's gap share takes λ_GAP whatever the mechanism, and its step share λ_SS or λ_DS by the strike-slip share. There are no dip-slip gap data, so for dip-slip gaps λ_GAP is a choice, not a fit.
- **A** is the turn between consecutive subsections in degrees, whatever the mechanism. λ_BEND is fitted to strike-slip bends, so for dip-slip bends it is a choice, not a fit.
- **Bends within the mapping error** (`BEND_TOL = 'mapping'`; with `None` every turn is charged). With `'mapping'`, a turn too small to tell from mapping error is not charged. A subsection's direction is its chord, and moving one end by `MAPPING_TOL_KM` (150 m) across it turns it by atan(0.15 km / L). So a turn between subsections with chords L1 and L2 passes free when A ≤ atan(0.15/L1) + atan(0.15/L2): about 2° for two of the median 8.8 km, and up to 18° for the shortest (0.93 km). Along a fault, that is when the shared end lies within 150 m of the straight line between the far ends, the same tolerance a gap gets. A larger turn is charged whole, as a jump of more than 150 m is. It applies at every subsection boundary, along a fault, at a junction or at a jump, and leaves the turn limits as they are. On the fault model, a third of the turns along faults are within it, holding 2.5% of their summed angle. That includes the 315 boundaries where the trace runs straight through both subsections, whose turns (at most 0.006°) are numerical only. Build takes the chords at mid-depth, each the trace's chord shifted down-dip, which frees the same turns as the traces would.
- **The dip-slip cap** (`DS_MAX_3D_KM`, 15 km; `None`, off). It stands in for the dip-slip jump data that are missing beyond about 12 km. λ_DS is fitted to Biasi & Wesnousky's (2016) dip-slip steps, which pass up to about 12 km, and there are no dip-slip gaps at all (λ_GAP is strike-slip data). So λ_DS's long tail is poorly constrained, and dip-slip gaps borrow strike-slip data. The empirical P splits a jump's distance by the departing subsection's strike-slip share w, so (1 − w) of it is the jump's dip-slip part, its steps and gaps alike. A jump whose dip-slip part, (1 − w) times the closest 3D approach of its two subsections, is over the cap is left out before any other check. Every other jump keeps its q exactly as without the cap: the dip-slip survival function is cut at the cap and blended as before. At 15 km, departures with rake ±90 reach 15 km, 70/110 20.5 km, ±135 30 km, 20/160 56 km, and 180 any distance. The distance is 3D so that faults dipping towards each other are judged by how close they come at depth. It is near.csv's, and the exact one (`scripts/exact_dist3.py`, `ds_cap_exact_dist3.csv` in the run folder) where near.csv's cannot decide. near.csv's distance is OpenSHA's and never reads short. On its 1 km grid it reads up to √2 km long, but beyond 5 subsection lengths OpenSHA keeps a quick estimate, from one surface's perimeter to the other's corners and middle, that can read a few km long (up to 3.0 km near the cap). Build's `-Ddscap`, `-Ddscapexact`.

Mechanism changes are left to `MAX_KAGAN_DEG`, the total jump to `TOTAL_JUMP_KM`, and stopping to the inversion. A path's P is the product of its steps' q. A rupture's P is the highest over the paths by which Build reaches it. That path's exposures (X_SS = Σ w (1 − g) d, X_DS = Σ (1 − w) (1 − g) d, X_GAP = Σ g d, X_BEND = Σ A and X_BEND_SS = Σ w A) are written to `ruptures_all_pexp.bin`, so its P at any length scales follows from them.

**The length scales** (`scripts/calibration/empirical_posterior.py`). Each is fitted as q = exp(−x/λ) to features passed and stopped, in Biasi & Wesnousky's convention (each data set with its own offset). Its prior is the fit's Jeffreys prior (`LENGTH_SCALE_PRIOR = 'jeffreys'`): the square root of the Fisher information in κ = 1/λ of the features observed. At large λ it falls as κ^−½, where a prior flat in ln λ (`'log_uniform'`) falls as κ^−1, so it thins the posteriors' upper tails, most where there are few stops. It lowers each length scale's mean q at every distance or turn, most at long ones: at 75 km, gaps ×0.36, dip-slip steps ×0.59 and strike-slip steps ×0.85. Small features are nearly all breached, and they lie near the mapping's resolution. So λ_SS and λ_GAP each take an even mix of two posteriors: one from features of 1 km or more, and one from all. λ_BEND takes the bends Biasi & Wesnousky analysed themselves, those of 5° or more.

| Length scale | Data | λ (90%) | Flat in ln λ |
|---|---|---|---|
| λ_SS | Biasi & Wesnousky (2016)'s strike-slip steps, pooled with Rodriguez Padilla et al. (2024)'s strike-slip step-overs | 3.10 km (2.40–4.22) | 3.11 km (2.41–4.26) |
| λ_GAP | Rodriguez Padilla et al. (2024)'s strike-slip gaps; charged for every mechanism's gaps | 4.44 km (2.64–9.24) | 4.85 km (2.78–11.1) |
| λ_DS | Biasi & Wesnousky (2016)'s normal and reverse steps, pooled; charged for dip-slip steps (apart, normal gives 5.50 km and reverse 10.2 km, but reverse rests on two stops) | 7.05 km (4.61–12.3) | 7.51 km (4.80–13.7) |
| λ_BEND | Biasi & Wesnousky (2017)'s strike-slip bends of 5° or more (140 passed, 51 stopped) | 26.9° (22.4–32.9) | 27.1° (22.5–33.2) |

An exponential fits: a stretched exponential is barely better. Build averages each path's P over the four posteriors exactly (`prob_posterior.csv` in the run folder). At long jumps the average rests on the posteriors' upper tails: for 50 km of strike-slip steps, it is 19 times the P at the median λ.

Where the data and Build's geometry differ:
- Both measure surface traces in map view. Biasi & Wesnousky measure a step at right angles to the trace. Rodriguez Padilla et al. measure their step-overs nearly across the step (median 75° to the trace) and their gaps end to end. Build's d is the traces' closest approach, so for an offset jump it is the diagonal, split between step and gap by g.
- Bends are counted as Biasi & Wesnousky count them. They fit straight lines of at least 5–7 km to the traces and count every bend between them, so an out-and-back counts as two bends. Their 2021 paper charges the curve at every ~7 km subsection boundary of UCERF3. Build likewise charges every turn between its subsections (3.8–12 km long, median 8.8 km). Rodriguez Padilla et al. measure an out-and-back double bend (median 0.8 km long, far below a subsection) as one angle, so their bends are not used.
- Build also charges turns under 5°, which make up about 13% of the bend exposure. The data have no stopping bends under 5°, and Biasi & Wesnousky's own curve extrapolates smoothly to 0° there.
- The two data sets share some earthquakes, so some steps are counted twice.

The [appendix](#appendix-the-empirical-probability-in-figures) draws each situation's q and each length scale's curve.

### The thinning by cost

`scripts/cost_cut.py`, the notebook's step 4 (`MAX_DROP_COST`, x = 1e-6).
- **Build's pruning.** With `BUILD_PRUNE_P` (1e-8), Build does not write a path once its P is at or below it (`-Dpfloor`), but still follows it, since such a path may be the first to reach a subsection and so set its least jumping. Each step only adds to a path's exposures, and P falls with each of them, so P only falls along a path, and every rupture above the floor is built exactly as without the pruning, with the same P and exposures. Where a rupture's path with the least total jump is at or below the floor, the same path walked the other way is stored instead; the total jump is the same. The differential tests check this case by case against the same Build without pruning. In the benchmark, 1,811,423 paths were not written, all in the writing search (the two searches for the least jumping write nothing). `BUILD_PRUNE_P` must be at most `BUILD_P_FLOOR` and every x; the notebook checks this before the build.
- **The build's P floor.** Before the thinning, the ruptures with Build's P at or below `BUILD_P_FLOOR` (1e-7) are set aside (`scripts/floor_build.py`). This is exact for any x at or above the floor: h ≤ 1, and the thinning leaves out every rupture with P h ≤ x, so none set aside could be kept or stand in for one. It saves memory in the thinning and the checkup, which need about 270 bytes per rupture they read; in the benchmark it passes 323,608 of the 455,165 to the thinning. `build_floor.json` records the counts, `build_floor_index.npy` each kept rupture's index in the full build, and `build_full/` holds the full build if `KEEP_FULL_BUILD`. Build's P is a set's, the highest over the paths that build it, while the path it writes is the one with the least total jump, so a prefix of that path can be below the floor while the rupture is above it; the checkup's prefix closure looks such prefixes up in `build_full/`, or reports them as not looked for when the full build is not kept.
- **The jump-to-length penalty h(x).** First, each rupture's P is multiplied by h(x), and P means that product from then on: in the order, the floor and the costs. Build's P is unchanged. x = R / L, the rupture's total jump (on the traces, as the budget counts it) over its on-fault length (its subsections' summed lengths). P charges each km jumped but not how far a rupture jumps for its size, so without h a short rupture could reach a fault as far away as the budget allows. h is fitted to Biasi and Wesnousky's (2016) ruptures with a gap or step crossed (34 strike-slip, 22 dip-slip; `scripts/calibration/bw2016_events.csv`), x for them the gaps and steps crossed over the rupture length less its gaps. Per mechanism, a lognormal in x: h = min(1, 2 S(x)), S the fit's predictive exceedance (Student t, n − 1 degrees of freedom). So h is 1 up to their median ratio (strike-slip 0.049, dip-slip 0.18) and then falls: at x = 1, 0.015 (strike-slip) and 0.11 (dip-slip); at 6, 2.6e-4 and 2.6e-3. A rupture blends the two in logs by its strike-slip share, the mean w of its subsections. The fit is written to the run folder as `jump_to_length_fit.json` (`scripts/calibration/jump_to_length.py`). Rodriguez Padilla et al.'s (2024) ruptures are not used: their surface gaps on single continuous faults (Yushu, Denali) are not jumps between a fault model's faults.
- **The cost.** Two ruptures' similarity J is their area-weighted Jaccard similarity: the area of the subsections they share over the area of those either has. Areas are as for M. 1 − J is a distance (the Marczewski–Steinhaus metric). Leaving a rupture out, with another to stand for it, costs P × (1 − J): the probability it holds, times how far it moves. This is the deletion cost of scenario reduction (Dupačová et al., 2003).
- **The rule.** In order of P (with h), most probable first, a rupture is left out when a rupture already kept would stand for it at a cost of at most x. That is when J ≥ 1 − x/P: 0.8 at P = 5x, 0.9 at 10x and 0.99 at 100x. A rupture with P ≤ x is also left out, since whatever stands for it costs at most x. One knob thus sets both the edge and the floor, and every rupture left out costs at most x. A probable rupture's near-copies are left out only when very close to it; a rare one's are merged more widely.
- **Why greedy.** A rupture's fate depends only on the ruptures before it, which are at least as probable. So a family of near-copies always keeps its most probable member, and no rupture is left out for one that was itself left out.
- **The order.** Ties in P go by total jump R in cells of 212 m (√2 × `MAPPING_TOL_KM`), the lower first, then by a hash of the subsections. The kept set does not depend on the order in which the build wrote its ruptures.
- **Exact.** Any rupture within the edge of one of area A has an area within [t A, A / t], with t = 1 − x/P. It also holds at least one subsection of any subset of that rupture's with more than (1 − t) A between them (the prefix filter of an exact similarity join). The candidates found this way are checked exactly.
- **Its run.** On 7 threads, for the benchmark's 323,608 ruptures above the floor: 3 seconds at x = 1e-6 (4 at 1e-7, 2 at 1e-5), within a second for the floor. Memory is about 270 bytes per rupture read (about 0.09 GB).
- **Its checks.** The checkup refits h from B&W's ruptures and recomputes it for every rupture with its own code. It recomputes the order and every stand-in's J. For 200 kept ruptures, it brute-forces the largest J to any rupture kept before them.

**The benchmark**, `j100_c0_t135_k90_m2_e150_bestpair_pejbs15_or3d_dc1e-06_1798411168`, was built 2026-12-28 (commit `0d0fa8b`) with the notebook's current settings: the 100 km budget, least jumping from each start by the trace or the 3D jump, the dip-slip cap at 15 km, the Jeffreys prior, turns within the mapping error not charged, Build's paths at or below P 1e-8 not written, the floor at 1e-7 and x = 1e-6. P here is Build's P times h(x). The run does not keep the full build (`KEEP_FULL_BUILD` False).
- **Built.** 455,165 ruptures in 20 seconds, 9 of them the walk's three searches per start. The whole notebook took 20 minutes, 16 of them the checkup. Build's ΣP is 6,212.3.
  - The cap left out 241,452 of the 316,284 candidate landings before any other check, 102,902 of them from subsections with rake ±90 (most candidates lie far off: a jump may reach 100 km). The exact 3D distance was at hand for 48,711 that near.csv put over the cap, and brought 158 of them within it.
  - Of the 74,832 candidate crossings' exact 3D distances, 492 are within 150 m and count 0; 252 of those are more than 150 m apart on the traces.
  - The three searches ran 22,483,353 stress tests, and each of the 13,324,750 that passed queued an arrival. The trace search dropped 3,252,157 of its 3,458,227, and the 3D search 3,166,227 of its 3,371,078. The writing search dropped 5,726,216 of its 6,495,445, 2,455 of them at subsections that neither least search reached.
  - 502,954 ruptures were written, 455,165 of them distinct (the others found again from another start). 323,608 have P above the floor of 1e-7 (ΣP 6,212.3); with h, their ΣP is 5,888.4.
- **Kept.** 132,182 (40.8% of those above the floor), holding 99.98% of their ΣP.
- **Left out.** Above the floor, 112,941 with P ≤ 1e-6 (ΣP 0.03), and 78,485 with a more probable kept rupture within their edge (ΣP 1.11; median J to it 0.849). Below the floor, 131,557 (Build's ΣP 0.003). Those at or below the pruning's 1e-8 were never written.
- **Cost.** The summed cost of everything the thinning leaves out is 0.087, 0.0015% of ΣP; with the ruptures below the floor, at most 0.090, besides those never written. This bounds the Kantorovich distance between the build (with h) and the kept set, in units of P × Jaccard distance.
- **By P:** every rupture with P > 1e-3 is kept (62,493), 95.9% from 1e-4 to 1e-3, 58.8% from 1e-5 to 1e-4 and 3.4% from 1e-6 to 1e-5.
- **By total jump:** 11,661 of the 11,728 with no jump are kept, and 37,578 of 41,235 up to 10 km. The median is 13.3 km. Per 5 km from 25 to 70 km, 10,821, 5,399, 2,977, 1,142, 349, 114, 26, 4 and 2 are kept; none has more than 70 km (the largest 69.5 km). 329 have more jump than fault, at most 2.49 times.
- **Long single jumps** (each as Build counts it, the traces' closest approach, and counted in each kept rupture that takes it):
  - Over 40 km, 20 steps (gap share below 0.5, side by side) and 566 gaps. Over 50 km, no step and 73 gaps. Over 60 km, one gap; none over 70 km.
  - The cap is on the 3D distance, so a jump between dip-slip faults that dip towards each other can be longer on the traces. The longest step, Irishman Creek to Hutt Peel (reverse, both dipping 45°), is 49.3 km on the traces and 15.3 km in 3D; (1 − w) times that is 11.2 km.
  - The longest gap, Chancet to Palliser–Kaiwhata (69.5 km), departs from rake 180, which the cap does not limit.
  - At 1e-5, 1 step and 17 gaps are over 40 km, and none over 50 km. The longest step is Tuakana 7 to Volkner 3 (normal, both dipping 50°): 40.3 km on the traces and 13.0 km in 3D. The longest gap is Alpine: Jacksons to Kaniere to Hohonu: South, 45.6 km.
  - At 1e-7, 4 steps and 694 gaps are over 50 km, and 7 gaps over 75 km (the longest, Wairau to Maimai, 96.3 km).
- **Long ruptures:** 14,753 are M8 or more. 2,180 are 500 km long or more, 213 of them 600 km or more. The longest, 721 km, is also the largest, M 8.40.
- **Against the NZSHM22 411k set:** a few more at M5–6 (637 against 525), and more from M5.5 to M7.4 (at most 2.4 times per 0.1 bin, at M6.5). It has fewer from M7.5 on (14,753 against 226,511 at M8 or more). The largest kept magnitude is 8.40; the ruptures above the floor reach 8.48 and the 411k set 8.54.
- **Against least jumping by the trace alone** (`LEAST_JUMPING_BY = 'trace'`, the benchmark of 2026-12-27, run `..._dc1e-06_1798367058`, commit `d8b31e9`). It kept 121,612, 13,049 of them M8 or more, with a median total jump of 12.6 km.
  - 121,536 kept ruptures are in both.
  - 10,646 are kept only here (median M 7.58, 134 km, 4 faults, total jump 20.1 km; 1,708 of them M8 or more). 10,617 of these are not among its ruptures above the floor.
  - 76 are kept only there. Here each has a rupture kept before it standing for it.
  - At 1e-7, 18,951 are kept only here and 121 only there; at 1e-5, 4,862 and 50.
- **The comparisons** (`max_drop_cost_1e-07/` and `max_drop_cost_1e-05/`):
  - At 1e-7, 183,077 are kept: 27,329 of them M8 or more (largest 8.42), median total jump 17.6 km, the largest 96.3 km, the longest 758 km. The cost is 0.011 (0.0002%).
  - At 1e-5, 88,560 are kept: 6,106 of them M8 or more (largest 8.36), median total jump 9.9 km, the largest 51.5 km, the longest 652 km. The cost is 0.68 (0.011%).

The figure shows the benchmark's kept set (x = 1e-6) against the 323,608 ruptures above the floor and the NZSHM22 411k set. The run folder's `mfd_max_drop_costs.png` adds the thinnings at 1e-7 and 1e-5.

![Ruptures per magnitude bin: the 100 km build's ruptures above the P floor, after the thinning by cost at MAX_DROP_COST 1e-6, and the NZSHM22 411k set](figures/mfd_final.png)

Example ruptures from the kept set (the run folder's `examples.png`, `scripts/plot_examples.py`): the one with the most faults (13, from Alpine: Caswell to Hope: Conway, 64 subsections), the one with the most subsections (71, on five Caswell High fault sections), ruptures at the 99th, 90th, 75th and 50th percentiles of faults per rupture (9, 6, 4 and 3), and a random three-fault and two-fault rupture (`EXAMPLE_SEED`). Numbers give the order of travel, red arrows the fault switches (between subsection centres), and the brackets below each map the subsections on each fault.

![Eight example ruptures from the benchmark's kept set on the fault map: the most faults, the most subsections, the 99th, 90th, 75th and 50th percentiles of faults per rupture, and a random three-fault and two-fault rupture](figures/examples.png)

## Running it

Open `rupture_builder.ipynb`, set the knobs in its first code cell, and run all cells. The steps:
1. Geometry, candidate pairs and exact contacts.
2. Stiffness, only for receivers not yet computed.
3. The build (`scripts/java/Build.java`; paths at or below `BUILD_PRUNE_P` not written): `ruptures_all.bin`, with each rupture's P (`ruptures_all_relp.bin`) and exposures (`ruptures_all_pexp.bin`). About 20 seconds at 100 km on 7 threads (455,165 ruptures; the walk, three searches per start, 9 s). Its table of the ruptures built starts at 2^`SEEN_LOG2` slots (28), so that it does not double, holding both copies, near the end.
4. The thinning by cost (`scripts/cost_cut.py`; first the build's P floor, `BUILD_P_FLOOR`, `scripts/floor_build.py`; each P then times h(x), `JUMP_TO_LENGTH_PENALTY`): `ruptures.bin`, the final set. A few seconds. Also, for comparison, at each of `COMPARE_DROP_COSTS` (1e-7 and 1e-5), in subfolders. Before the floor, the whole build is summarised by P for step 5's figure (`p_hist.npz`; about a second at 100 km).
5. The rupture list and summaries: ruptures per magnitude against the 411k set (`scripts/plot_mfd.py`), per km of total jump (`scripts/plot_jump_hist.py`), and jumps per km of single jump distance (`scripts/plot_single_jump_hist.py`; every jump of every rupture, as Build measures it, so a rupture with three jumps adds three), each beside the thinnings at `COMPARE_DROP_COSTS`. Also the whole build by P, with what each of those thinnings keeps and leaves out and its cost (`scripts/plot_p_hist.py`), and by the cost of leaving each rupture out (`scripts/plot_cost_hist.py`; a kept rupture's is P (1 − J) to the most similar rupture kept before it, so each x leaves out exactly those that cost at most x; about 6 seconds at 100 km on 7 threads for x from 1e-6 to 1e-4, a minute more with 1e-7). And maps of the final set's extreme ruptures (`scripts/plot_rupture_maps.py`), each set from ruptures that share no fault: the six lowest P, with P split into its factors; the three largest gaps and three largest steps; and the three largest total jumps, then the six largest with no single jump over half the total. Each jump is drawn between the trace ends that Build's jump tests use, the departing subsection's leading end and the landing's trailing one, and labelled with its distance as Build counts it, the closest approach of the two traces.
6. The rupture set as OpenSHA files: `rupture_set.zip`, also unzipped as `rupture_set/`. It is laid out as an NZSHM22 rupture-set folder, the Gibbs sampler's `DATA_DIR`.
7. Optionally, OpenSHA's rupture-set report (`MAKE_REPORT`), compared with the 411k set (`REPORT_COMPARE`).
8. The checkup (`scripts/checks/checkup.py`). It checks every rupture's shape, re-derives the rules independently of Build at every switch of a sample (and, for a sample of starts, reruns the search from each start), and checks the thinning. About 16 minutes at 100 km after the floor (3 under `LEAST_JUMPING_BY = 'trace'`), most of it the reference's three searches from each sampled start.

Requirements:
- the NZSHM22 OpenSHA jar (`JAR`) and a Java JDK (20 here);
- Python with numpy, numba, pandas and matplotlib, and nbclient to run the notebook from a script;
- memory: Build runs with `-Xmx16g`, enough at 100 km with `SEEN_LOG2` 28 (the benchmark's heap peaked at most 13.9 GB). The thinning and the checkup need about 270 bytes per rupture they read: 0.09 GB for the 323,608 above the floor at 100 km;
- disk: about 0.15 GB for the 100 km run folder after the floor, the two COMPARE_DROP_COSTS subfolders included. The full build is a little larger while Build runs, and stays in `build_full/` with `KEEP_FULL_BUILD`.

**Caches.** Steps 1 and 2 are cached in `WORK_DIR/caches/` (`scripts/caches.py`), in folders named after hashes of the fault-sections file and of the code that makes them: `geometry_fs-<hash>_near<km>_code-<hash>` and `stiffness_fs-<hash>_r<km>_code-<hash>`. Under `LEAST_JUMPING_BY = 'trace_or_3d'`, there is also `exact3_<the geometry cache's label>_exactcode-<hash>`, every near.csv pair's exact 3D distance (`scripts/exact_all3.py`, about 3 minutes on 7 processes, made on first use). A stale cache is thus never read. Each folder's `cache.json` says what made it, and each run's `settings.json` names the caches it used.

**Outputs.** Each run writes a new folder in `WORK_DIR`, named after its knobs and start time, e.g. `j100_c0_t135_k90_m2_e150_bestpair_pejbs15_or3d_dc1e-06_1798...`. The parts, in order: the budget; the stress threshold, then `tp` and the friction taper's start if there is one and `sa` under `STRESS_SLIP = 'area'`; the turn and Kagan limits; `MIN_PER_FAULT`; `MAPPING_TOL_KM` in metres; the connection; `pe`, the empirical P, `pej` with `LENGTH_SCALE_PRIOR = 'jeffreys'`, then `b` with `BEND_TOL = 'mapping'` and `s` and the cap with `DS_MAX_3D_KM` (e.g. `pejbs15`); `or3d` with `LEAST_JUMPING_BY = 'trace_or_3d'`; `dc`, `MAX_DROP_COST`. The folder contains:
- `settings.json` (knobs, fixed rules, git commit) and `build.log`, which also counts the switches the Kagan and turn limits reject;
- the build's outputs:
  - `ruptures_all.bin`, the build's set (after the P floor, the ruptures above it): per rupture, its length, then its subsections in order of travel (big-endian int16);
  - `ruptures_all_relp.bin`: each rupture's P (big-endian double);
  - `ruptures_all_pexp.bin`: its best path's X_SS, X_DS, X_BEND, X_GAP and X_BEND_SS (five big-endian doubles);
  - `prob_posterior.csv`: the length scales' posterior that Build read, and with `STRESS_SLIP = 'area'` `section_areas.csv`, the subsection areas;
  - with `BUILD_P_FLOOR`: `build_floor.json` (the floor, the counts and ΣP built and kept), `build_floor_index.npy` (each kept rupture's index in the full build) and, with `KEEP_FULL_BUILD`, `build_full/` (the full build's three files);
- the thinning's outputs:
  - `ruptures.bin`, the final set (in the same format), and `ruptures.csv`;
  - `thinning.npz` (`method` 'greedy_cost'):
    - `kept`, the kept rows of `ruptures_all.bin`;
    - `cut` (x), `P_sum` (of P h), `P_kept`;
    - `jl_fit` (the h(x) fit read; empty for none), `P_sum_build` (Build's P summed) and `n_h` (the count with h < 1 − 1e-9);
    - `n_low`, the count with P ≤ x;
    - `order`, each rupture's place in the order (−1 for those with P ≤ x);
    - `pruned`, the other rows left out, each with its `stand_in` and `J` to it;
  - `jump_to_length_fit.json`: the h(x) fit the thinning read;
  - `scalars_all.npz`: per built rupture, the total jump `R_m` (on the traces), `M`, on-fault length and faults;
  - `thinning.log`;
- `max_drop_cost_1e-07/` and `max_drop_cost_1e-05/`: the thinning by cost at `COMPARE_DROP_COSTS`, each with its own `ruptures.bin`, `thinning.npz` and `thinning.log`, beside links to the build's files;
- `counts.png`, `mfd_max_drop_costs.png`, `mfd_final.png` (the final set alone against the 411k set: the figure above), `jump_hist_max_drop_costs.png`, `jump_hist_single_max_drop_costs.png` and `examples.png`;
- `p_hist_max_drop_costs.png`, the whole build by P and what each thinning leaves out, with `p_hist.npz` (the whole build's histogram of log10 P and its sums of P, all and below the floor);
- `cost_hist_max_drop_costs.png`, the whole build by the cost of leaving each rupture out in each thinning, with `cost_hist.npz` (its histograms and sums, and each thinning's kept ruptures in its order with their largest J to one kept before);
- `lowest_p.png`, `largest_jumps.png` and `largest_total_jumps.png`, maps of the final set's extreme ruptures;
- `rupture_set.zip`, `rupture_set/` and `export.log`;
- with `MAKE_REPORT`: `report/` (open `report/index.html`) and `report.log`;
- `checkup_report.txt` and `checkup.json`.

## Code and checks

- **Code.** Java sources are in `scripts/java/` (compiled to `scripts/classes/`) and run against the NZSHM22 OpenSHA jar. Python helpers are in `scripts/`, and the probability's calibration in `scripts/calibration/`. The maps' coastline, `data/nz_coastline.txt`, is LINZ's NZ Coastlines (Topo 1:250k), simplified, from the LINZ Data Service under CC BY 4.0. Build's speed-ups are exact, and each can be switched off with a `-D` flag for comparison.
- **Checks** are in `scripts/checks/`; `CHECKS.md` says what each does and when to run it:
  - the checkup, after every build;
  - differential tests against an independent reference builder in plain Python;
  - mutation tests, which check that a deliberately broken Build fails a differential case;
  - an audit of the approximations (far sources, margins);
  - the principles suite: shared inputs and conventions, invariance of the stresses, the geometry caches and Build, known answers, and spec against code;
  - `the_works.py`, which runs them all.

## Against published observations

Not yet done for the current set. A rupture set lists what is possible, not how often it happens: its ruptures are not event frequencies until an inversion assigns rates. What the set is to be compared against:
- **Jumps.** Biasi and Wesnousky (2016) found strike-slip ruptures crossing steps of at most ~5 km, with none crossing 6 km. Dip-slip ruptures crossed up to ~12 km.
- **Turns at switches.** Biasi and Wesnousky (2017): 95% of strike-slip ruptures' largest interior bends are below 28°, and dip-slip bends reach ~50°. Rodriguez Padilla et al. (2024): the largest breached bends are 47° (single) and 42° (double). So the 135° limit is a backstop, and P decides below it. Kaikōura 2016 had such connections (77° between Hundalee and Jordan in this fault model).
- **Curvature.** Biasi and Wesnousky (2017) divide the sum of absolute bends by the rupture's length. Strike-slip ruptures have a median of 0.5°/km and a 95th percentile of 1.5°/km; those with dip-slip faults, 1.6 and 5.6°/km. They measured between the longest straight sections that fit a rupture, so values measured on 5–7 km subsections will lean high. On the benchmark's kept set, with each rupture classed by its subsections' rakes and weighted by P (times h), Build's bend exposure per km (the turns it charges, those within the mapping error left out) is 0.24°/km at the median and 1.09 at the 95th percentile for strike-slip ruptures, and 0.47 and 1.67 for dip-slip ones. Both are straighter than theirs. Single-fault ruptures hold 65% of the kept set's P, so the comparison waits on the inversion's rates. The ruptures Build offers are less curved than theirs too (by count, over the 271,330 with P above 1e-7: strike-slip median 0.67°/km, dip-slip 1.02 and 95th percentile 2.05), as the fault model's traces are smoother than mapped surface ruptures.
- **Mechanisms.** Biasi and Wesnousky (2017) found only 2 of 42 strike-slip ruptures continuing onto reverse faults; Kaikōura and Darfield did.
- **Rates.** Simulated catalogues show little link between Coulomb compatibility and the rate at which ruptures pass through a jump, once jump distance is accounted for (Milner and Field, 2024). NSHM23 therefore limits rates through jumps in the inversion, with F = e^(−d/3 km) (Shaw and Dieterich, 2007). Here P chooses which ruptures are kept but sets no rate.

## References

- Biasi, G. P., and S. G. Wesnousky (2016). Steps and gaps in ground ruptures: empirical bounds on rupture propagation. *BSSA* 106(3).
- Biasi, G. P., and S. G. Wesnousky (2017). Bends and ends of surface ruptures. *BSSA* 107(6).
- Dupačová, J., N. Gröwe-Kuska, and W. Römisch (2003). Scenario reduction in stochastic programming: an approach using probability metrics. *Mathematical Programming* 95(3).
- Field, E. H., et al. (2014). Uniform California Earthquake Rupture Forecast, Version 3 (UCERF3): the time-independent model. *BSSA* 104(3).
- Gerstenberger, M. C., et al. (2022). The seismicity rate model for the 2022 New Zealand National Seismic Hazard Model. GNS Science Report 2022/47.
- Gerstenberger, M. C., et al. (2024). The seismicity rate model for the 2022 Aotearoa New Zealand National Seismic Hazard Model. *BSSA* 114(1).
- Milner, K. R., B. E. Shaw, and E. H. Field (2022). Enumerating plausible multifault ruptures in complex fault systems with physical constraints. *BSSA* 112(4).
- Milner, K. R., and E. H. Field (2024). A comprehensive fault-system inversion approach: methods and application to NSHM23. *BSSA* 114(1).
- Okada, Y. (1992). Internal deformation due to shear and tensile faults in a half-space. *BSSA* 82(2).
- Page, M. T., E. H. Field, K. R. Milner, and P. M. Powers (2014). The UCERF3 grand inversion: solving for the long-term rate of ruptures in a fault system. *BSSA* 104(3).
- Rodriguez Padilla, A. M., M. E. Oskin, E. E. Brodsky, K. Dascher-Cousineau, V. Herrera, and S. White (2024). The influence of fault geometrical complexity on surface rupture length. *GRL* 51, e2024GL109957.
- Shaw, B. E., and J. H. Dieterich (2007). Probabilities for jumping fault segment stepovers. *GRL* 34.

## Appendix: the empirical probability in figures

Drawn by `python scripts/calibration/plot_p_geometry.py figures --prior jeffreys` from the posteriors in `scripts/calibration/empirical_posterior.py`, with the benchmark's Jeffreys prior. Without `--prior` it draws them with the prior flat in ln λ: [p_geometry.png](figures/p_geometry.png) and [p_curves.png](figures/p_curves.png). Both mark the benchmark's dip-slip cap in dark red (`--ds-cap`, default 15 km, as `DS_MAX_3D_KM`; 0 for none). Re-run it when the data or the model change.

**What each geometry is charged.** Nine situations in map view. Each shows its step's q, its mean P over the posteriors with the 90% range, and the data behind its length scale. The distances and angles are examples. The dip-slip step (6) and the oblique fault (7) give the cap's reach: a jump is left out where (1 − w) d_3D, its dip-slip part over the closest 3D approach of the two subsections, is over 15 km, so 15 km at rake ±90 and 30 km at w = 0.5. A gap (1) from a dip-slip subsection is capped the same way.

![Map-view sketches of nine fault geometries (gap, step-over, offset jump, bend, junction, dip-slip step, oblique fault, change of mechanism, a whole rupture), each with its passing probability and the data it comes from](figures/p_geometry_jeffreys.png)

**Each length scale's curve.** The passing probability q against distance or turn: the mean over the posterior, its 90% band, and the features fitted (passed above, stopped below; where a posterior is a 50/50 mix, its halves dashed and dotted). The dip-slip step and gap panels mark the cap, at 15 km of dip-slip part: beyond it a rake ±90 departure's jumps are left out, and every jump within it keeps the q drawn. Their x is the trace distance, which can be longer than the 3D distance the cap is on, where faults dip towards each other. The cap acts on each jump, not on the summed exposure in the tails panel. The other two panels show the mean P on a log scale, for long jumps and for many bends.

![The passing curves for strike-slip steps, strike-slip gaps, dip-slip steps and bends, each with its 90% band and the features it was fitted to, and the long tails on a log scale](figures/p_curves_jeffreys.png)

**The jump-to-length penalty.** h(x) against the ratio of total jump to on-fault length, for strike-slip and dip-slip ruptures, with the Biasi and Wesnousky ruptures it is fitted to (each at twice the share of their class with that ratio or more, capped at 1, as h is). Drawn by `python scripts/calibration/plot_jump_to_length.py figures`.

![The jump-to-length penalty h(x) for strike-slip and dip-slip ruptures against the ratio of total jump to on-fault length, with Biasi and Wesnousky's ruptures](figures/jump_to_length_h.png)
