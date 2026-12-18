# Earthquake rupture set generator for Aotearoa New Zealand

This workflow builds a rupture set (every multifault rupture an earthquake rate model may use) from an OpenSHA fault model's subsections, in one pass. A rupture may continue from one fault to another where the stress change from the rupture so far favours slip on the next fault, and where its path does not turn too sharply. Each rupture gets a probability P from the rates at which observed surface ruptures pass steps, gaps and bends, and the set is thinned by it. Ruptures whose total jump exceeds their on-fault length are left out first (`MAX_JUMP_TO_LENGTH`, 1). Then, taken most probable first, a rupture is left out when one already kept can stand for it at a cost of at most `MAX_DROP_COST` (1e-5). The cost is its probability times how unlike the two are. The output is an NZSHM22-style rupture-set folder, which the Gibbs sampler of rupture rates (`NZSHM_IFM_Gibbs`) reads as its `DATA_DIR`.

## Predecessors, and why this method

A fault-system inversion, as in UCERF3 (Field et al., 2014; Page et al., 2014) and the 2022 New Zealand National Seismic Hazard Model (NZSHM22; Gerstenberger et al., 2022, 2024), gives each rupture in a rupture set an annual rate. The rupture set decides which multifault ruptures can have a rate at all.
- **UCERF3** used binary plausibility filters: jumps of at most 5 km, azimuth changes of at most 60° at a jump and 560° in total, a cumulative rake change of at most 180°, and a Coulomb filter at each jump. Faults connected only at their closest pair of subsections.
- **Milner et al. (2022)**, whose workflow NZSHM22 adopted, replaced the azimuth rules with Coulomb measures, allowed jumps of up to 15 km and capped the cumulative jump distance (about 21 km). One connection per pair of faults is chosen before any rupture is built.

The workflow here is a variant of Milner et al.'s, differing in three main ways:
- **No connection points fixed in advance.** At each switch, the crossing to each neighbouring fault is the one the stress favours most, given the rupture built so far.
- **One stress test, on the whole rupture so far.** The landing subsection must be loaded by the entire rupture up to the switch. A second model, without the last subsection, removes jumps that only work right at the tip. The test pools every patch of the landing subsection and every friction from 0 to 1, so no single friction coefficient has to be chosen.
- **Turns as geometry, mechanism as the Kagan angle.** Each switch is bounded by turn limits on the rupture's path and by the Kagan angle (the rotation between double couples) against every subsection so far. Azimuth sums are not used: they grow with mapping detail.

### Against OpenSHA's settings for the NZSHM22 387k set

As of 2026-12-18, with the notebook's current settings. The 387k set's zip does not record its builder settings. Those below come from nzshm-runzi's `coulomb_rupture_sets_full.json`, last edited 90 minutes before the set was created. It sets a 15 km maximum jump, a 5 km adaptive distance, thinning factor 0, at least 2 subsections per fault section and per rupture, and the fault model. Everything else is the default of `NZSHM22_CoulombRuptureSetBuilder` in nzshm-opensha `b2754a2`, the jar used here. The same in both: the fault model (`fault_sections.geojson` is byte-identical to the 387k zip's), 2 km stiffness patches, at least 2 subsections per fault section, single-strand ruptures without splays, and jumps and junctions as OpenSHA defines them.

| | This builder | OpenSHA, as used for the 387k set |
|---|---|---|
| Where faults connect | `bestpair`: on entering a fault, for each neighbouring fault, the departure and landing with the highest model 1 ΔCFF among those that pass, given the rupture so far and its direction. The same two faults can connect at different points in different ruptures. | One connection per pair of fault sections, fixed before any rupture is built: the pair that passes the connection filters as a two-fault rupture, then the best by ΔCFF within 2 km of the closest passing one. |
| Reach of a single jump | Up to the jump budget, `TOTAL_JUMP_KM` (75 km). | 15 km. Over 5 km only from subsections with no shorter connection (adaptive). |
| Total jump | At most `TOTAL_JUMP_KM` (75 km). | ∏ exp(−R / 3 km) ≥ 0.001 over the jumps, about 20.7 km. |
| Stress at a switch | The median ΔCFF pooled over the landing subsection's patches × friction 0–1, from 1 m of slip on the rupture so far (model 1) and without its last subsection (model 2): both above `DCFF_MIN_MPA` (0 MPa). No patch-pair cap. Sources beyond 150 km left out. | No single test; see the path filters. ΔCFF at μ = 0.5, summed over patch pairs, each capped at the receiving patch's self-stiffness. |
| Coulomb path filters | None. | For at least one starting fault: relative Coulomb probability ≥ 0.01 at every added subsection, and Coulomb favourability ratio ≥ 0.5 (N = 2), multiplied along the path. |
| Net rupture Coulomb | None. | More than 75% of subsection-pair interactions in the rupture positive. |
| Slip rates | Not used. | Relative slip-rate probability ≥ 0.05. |
| Direction and mechanism | Turn at most `MAX_TURN_DEG` (135°) and Kagan angle at most `MAX_KAGAN_DEG` (90°), both against every subsection so far. | Cumulative rake change at most 360°. No turn or Kagan rule. |
| Indirect paths | No landing on a fault section that touches any earlier one but the one it is leaving. No detour where an earlier fault had a shorter planned crossing to the landing fault (see the rules). | Rejected where an earlier departure and the landing are the two ends of OpenSHA's fixed A–C connection, unless the jumps via B add up to less. Mostly catches triple junctions. |
| Short runs on a fault | At least `MIN_PER_FAULT` (2) subsections, or all of a smaller fault section, without exception. | At least 2, except where a shorter run is the only way to connect. |
| Junctions | Edges within `MAPPING_TOL_KM` (150 m) are continuous: the jump counts 0 km and the path turn tests are skipped. | No mapping tolerance. |
| Thinning | First, ruptures whose total jump exceeds their on-fault length are left out (`MAX_JUMP_TO_LENGTH`, 1). Then by cost (`MAX_DROP_COST`, x = 1e-5), with P from observed steps, gaps and bends rather than stresses. In order of P, a rupture is left out when a more probable kept rupture has P × (1 − J) ≤ x with it (J their area-weighted Jaccard similarity), or when P ≤ x. See Thinning. | None (thinning factor 0): every rupture that passes the filters is kept. |
| Size | 30,541,363 ruptures built (75 km budget). After the jump-to-length filter, the thinning by cost keeps 228,008, 5,672 of them M8 or more (largest M 8.28). | 386,568 ruptures, 218,884 of them M8 or more (largest M 8.54). |

## The rules

The knob names are those of the notebook (`rupture_builder.ipynb`), with its current values.

- **Shape.** A rupture is a single strand (no forks). It has at least `MIN_PER_FAULT` (2) subsections on each fault section, or all of a smaller one, and at least 2 in all. It switches fault only at a jump or a junction, as OpenSHA defines them, and never returns to a fault it has left.
- **Mapping tolerance.** Fault surfaces or subsection edges closer than `MAPPING_TOL_KM` (150 m) are taken as continuous. Distances are exact closest approaches between OpenSHA's subsection surfaces (`exact_geometry.py`), not OpenSHA's 1 km grid, which reads up to ~0.7 km long.
- **No indirect paths.** No two non-consecutive faults of a rupture may touch. Nor may a rupture detour. On entering each fault, bestpair plans a crossing to each neighbouring fault. A landing on fault C is refused when a fault the rupture left earlier had a planned crossing to C shorter than the jumps actually taken from there to C. The direct route is one the builder itself would have allowed, so a detour is still allowed where the direct crossing fails the stress test. There is no parameter, and the rule applies under `bestpair` only.
- **Growth along a fault** is free: every end point is allowed.
- **Cumulative jump distance.** At most `TOTAL_JUMP_KM` (75 km; about 21 km in Milner et al., 2022). A jump distance is OpenSHA's 3D distance between the departing and landing subsections' surfaces, and 0 at a junction. There is no separate limit on a single jump. The budget is a rule of convenience: the thinned set should not depend on it much (see Thinning).
- **Candidate landings at a switch.** Any subsection on another fault within the budget qualifies, entered in either direction, if three turn tests pass:
  - the jump path turns less than `MAX_TURN_DEG` (135°) from the pre-jump direction (the path runs from the last subsection's leading-edge midpoint to the landing's trailing-edge midpoint, at mid-depth);
  - the jump path is within 90° of the post-jump direction, so the rupture does not land and double back;
  - the post-jump direction turns less than `MAX_TURN_DEG` from the pre-jump one.

  At a junction, only the last test applies.
- **Against the whole rupture so far.** The landing's direction of travel must be within `MAX_TURN_DEG` of every subsection's so far. Its Kagan angle (from strike, dip and rake) must be within `MAX_KAGAN_DEG` (90°) of every subsection's.
- **The stress test** (`'cff'`). The source is 1 m of slip on every subsection of the rupture so far (model 1), and the same without the last subsection (model 2). A switch right after a rupture's first subsection therefore fails.
  - ΔCFF = Δτ − μΔσ is computed on every 2 km patch of the landing subsection, at each μ from 0 to 1 (step 0.01). Δτ is the shear stress change in the landing's rake, and Δσ the normal stress change, positive in compression.
  - Each model's score is the median over the patches × frictions pooled.
  - The switch passes if both scores are above `DCFF_MIN_MPA` (0 MPa). In words: more than about half the landing's patch and friction combinations are loaded, in both models.
  - The scores only choose the connections; P does not use them. `Build.java`'s header describes two other tests, kept for comparison.
- **One crossing per neighbouring fault** (`CONNECTION = 'bestpair'`). On entering a fault, for each neighbouring fault, only the departure and landing that pass the stress test with the highest model 1 score are kept. All crossings within reach are compared, whether or not they fit what is left of the rupture's budget; the budget then applies to the one chosen. The choice thus does not depend on how much of the budget a rupture has used, but it does depend on `TOTAL_JUMP_KM`. Alternatives for comparison: `'closest'`, `'beststress'` and `'all'`.

### Stiffness
As OpenSHA's rupture builder computes it, except for the cap and the patches' orientation:
- 2 km × 2 km patches fill each subsection surface. An Okada (1992) half-space with λ = μ = 30 GPa. Each source slips in its own rake, and shear is resolved in the receiver's rake.
- **No patch-pair cap.** OpenSHA caps each patch-pair ΔCFF at the receiving patch's self-stiffness, to tame the stresses next to patch edges where surfaces meet. The medians here barely move with a few near-field pairs: on the 387k fault model, leaving the cap out changed no rupture. Without it, the stored stresses are raw sums, free of friction, so every friction of the sweep is exact.
- **Patches oriented to grid north.** OpenSHA projects every patch into one UTM zone (59) but orients each by its geographic strike, with no correction for grid convergence. This turned patches by up to ~6° in NZ, and the same pair of faults got stresses differing by tens of percent depending on where it lay. Each patch now gets its grid strike, and the spread is under 1% (`scripts/checks/audit.py`, part E). OpenSHA's own Coulomb filters likely carry the same error.
- Only sources within 150 km (centroids) of the receiver are included. Those beyond move a score by at most ~0.007 MPa.

## Thinning

The build gives 30.5 million ruptures at the 75 km budget. Most are near-copies of others (the same faults with a subsection more or less at an end), and most are improbable. The thinning keeps the ruptures whose probability no near-copy carries, by a probability P that Build computes in its walk (`ruptures_all_relp.bin`).

### The probability

`PROBABILITY = 'empirical'`: passing probabilities taken from observed ruptures, with no stress model. Every step of the walk passes with

q = exp(−w (1 − g) d/λ_SS − w g d/λ_GAP − (1 − w) d/λ_DS − A/λ_BEND).

A step is each subsection boundary the rupture crosses, along a fault as well as between faults. The terms:
- **w** = cos²(rake) of the departing subsection, its strike-slip share. An oblique subsection blends the strike-slip and dip-slip rates.
- **d** is the jump distance in km, as the budget counts it (0 along a fault and at a junction).
- **g** is the jump's gap share: cos² of the angle between the departing direction of travel and the jump path, 0 at 90° or more. A jump straight ahead, between faults end to end, is a gap (g = 1). One sideways or back, between overlapping faults, is a step (g = 0). Dip-slip jumps take λ_DS on their whole distance, since there are no dip-slip gap data.
- **A** is the turn between consecutive subsections in degrees, whatever the mechanism. λ_BEND is fitted to strike-slip bends, so for dip-slip bends it is a choice, not a fit.

Mechanism changes are left to `MAX_KAGAN_DEG`, the total jump to `TOTAL_JUMP_KM`, and stopping to the inversion. A path's P is the product of its steps' q. A rupture's P is the highest over the paths by which Build reaches it. That path's exposures (X_SS = Σ w (1 − g) d, X_GAP = Σ w g d, X_DS = Σ (1 − w) d, X_BEND = Σ A) are written to `ruptures_all_pexp.bin`, so its P at any length scales follows from them.

**The length scales** (`scripts/calibration/empirical_posterior.py`). Each is fitted as q = exp(−x/λ) to features passed and stopped, in Biasi & Wesnousky's convention (each data set with its own offset), with a flat prior on ln λ. Small features are nearly all breached, and they lie near the mapping's resolution. So λ_SS, λ_GAP and λ_BEND each take an even mix of two posteriors: one from features of 1 km (bends: 5°) or more, and one from all.

| Length scale | Data | λ (90%) |
|---|---|---|
| λ_SS | Biasi & Wesnousky (2016)'s strike-slip steps, pooled with Rodriguez Padilla et al. (2024)'s strike-slip step-overs | 3.11 km (2.41–4.26) |
| λ_GAP | Rodriguez Padilla et al. (2024)'s strike-slip gaps | 4.85 km (2.78–11.1) |
| λ_DS | Biasi & Wesnousky (2016)'s normal and reverse steps, pooled | 7.51 km (4.80–13.7) |
| λ_BEND | Biasi & Wesnousky (2017)'s strike-slip bends, pooled with Rodriguez Padilla et al. (2024)'s (a double bend as one angle) | 24.8° (21.8–28.4) |

An exponential fits: a stretched exponential is barely better. Build averages each path's P over the four posteriors exactly (`prob_posterior.csv` in the run folder). At long jumps the average rests on the posteriors' upper tails: for 50 km of strike-slip steps, it is 19 times the P at the median λ.

Where the data and Build's geometry differ:
- The data are surface traces in map view. Build's d is the 3D distance between subsection surfaces.
- Build charges every turn, however small, and both turns of an out-and-back double bend, which the data count once. So it over-penalises wiggly traces.
- The two data sets share some earthquakes, so some steps and bends are counted twice.

The [appendix](#appendix-the-empirical-probability-in-figures) draws each situation's q and each length scale's curve.

### The thinning by cost

`scripts/cost_cut.py`, the notebook's step 4 (`MAX_JUMP_TO_LENGTH`, 1; `MAX_DROP_COST`, x = 1e-5).
- **The jump-to-length filter.** First, a rupture whose total jump is more than `MAX_JUMP_TO_LENGTH` times its on-fault length (the summed lengths of its subsections) is left out, as a candidate and as a stand-in. The build's set keeps it. The filter stops a short rupture reaching a distant fault by one long jump: P charges each km jumped, but not how far a rupture jumps for its length.
- **The cost.** Two ruptures' similarity J is their area-weighted Jaccard similarity: the area of the subsections they share over the area of those either has. Areas are as for M. 1 − J is a distance (the Marczewski–Steinhaus metric). Leaving a rupture out, with another to stand for it, costs P × (1 − J): the probability it holds, times how far it moves. This is the deletion cost of scenario reduction (Dupačová et al., 2003).
- **The rule.** Of the ruptures that pass the filter, in order of P, most probable first, a rupture is left out when a rupture already kept would stand for it at a cost of at most x. That is when J ≥ 1 − x/P: 0.8 at P = 5x, 0.9 at 10x and 0.99 at 100x. A rupture with P ≤ x is also left out, since whatever stands for it costs at most x. One knob thus sets both the edge and the floor, and every rupture left out costs at most x. A probable rupture's near-copies are left out only when very close to it; a rare one's are merged more widely.
- **Why greedy.** A rupture's fate depends only on the ruptures before it, which are at least as probable. So a family of near-copies always keeps its most probable member, and no rupture is left out for one that was itself left out.
- **The order.** Ties in P go by total jump R in cells of 212 m (√2 × `MAPPING_TOL_KM`), the lower first, then by a hash of the subsections. The kept set does not depend on the order in which the build wrote its ruptures.
- **Exact.** Any rupture within the edge of one of area A has an area within [t A, A / t], with t = 1 − x/P. It also holds at least one subsection of any subset of that rupture's with more than (1 − t) A between them (the prefix filter of an exact similarity join). The candidates found this way are checked exactly.
- **Its run.** About a minute and 7.6 GB at its peak, for the 75 km build on 7 threads.
- **Its checks.** The checkup recomputes the filter, the order and every stand-in's J. For 200 kept ruptures, it brute-forces the largest J to any rupture kept before them.

**Budget invariance.** The jump budget is a rule of convenience, and the thinned set should not depend on it much. From 70 to 75 km the build grows from 19.1 to 30.5 million ruptures, and the kept set from 225,970 to 228,008 (+0.9%). 99.7% of the 70 km set is in the 75 km one, and 98.8% the other way. Both keep 5,672 ruptures of M8 or more.

**The benchmark**, `j75wn_c0_t135_k90_m2_e150_bestpair_pe_dc1e-05_1797483777` (built 2026-12-17, thinned 2026-12-18).
- **Kept.** Of the 30,541,363 ruptures it keeps 228,008 (0.75%), holding 98.89% of their ΣP.
- **Left out by the filter.** 92,969 ruptures (ΣP 21.9, 0.40%). 52,720 of them have P > 1e-5, the largest 0.29.
- **Left out by the cost.** Of those that pass the filter: 29,553,026 with P ≤ 1e-5 (ΣP 5.3), and 667,360 with a more probable kept rupture within their edge (ΣP 33.2; median J to it 0.74).
- **Cost.** The summed cost of everything the thinning by cost leaves out is 10.2, 0.19% of the ΣP that passes the filter. This bounds the Kantorovich distance between the ruptures that pass the filter and the kept set, in units of P × Jaccard distance.
- **By P:** of the ruptures that pass the filter, every one with P > 0.01 is kept (30,260), 98.8% from 1e-3 to 1e-2, 63.7% from 1e-4 to 1e-3 and 2.7% from 1e-5 to 1e-4.
- **By total jump:** 9,216 of the 9,330 with no jump are kept, and 28,413 of 36,449 up to 10 km. The median is 29.2 km.
- **Against the NZSHM22 387k set:** about as many at M5–6 (553 against 525), and more from M6 up to M7.7 (at most 4.8 times per 0.1 bin, at M7.3). From M7.7 on it has fewer (5,672 against 218,884 at M8 or more). The largest kept magnitude is 8.28; the build reaches 8.67 and the 387k set 8.54.

The figures also show the thinning at x = 1e-4 and 1e-6 (`max_drop_cost_1e-04/` and `max_drop_cost_1e-06/` in the run folder).

![Ruptures per magnitude bin: the 75 km build before thinning, after the jump-to-length filter and the thinning by cost at MAX_DROP_COST 1e-6, 1e-5 and 1e-4, and the NZSHM22 387k set](figures/mfd_max_drop_costs.png)

![Ruptures per km of total jump: the 75 km build before thinning and after the jump-to-length filter and the thinning by cost at MAX_DROP_COST 1e-6, 1e-5 and 1e-4, and the fraction kept](figures/jump_hist_max_drop_costs.png)

## Running it

Open `rupture_builder.ipynb`, set the knobs in its first code cell, and run all cells. The steps:
1. Geometry, candidate pairs and exact contacts.
2. Stiffness, only for receivers not yet computed.
3. The build (`scripts/java/Build.java`): `ruptures_all.bin`, with each rupture's P (`ruptures_all_relp.bin`) and exposures (`ruptures_all_pexp.bin`). About 1.7 hours at 75 km on 7 threads.
4. The jump-to-length filter and the thinning by cost (`scripts/cost_cut.py`): `ruptures.bin`, the final set. About a minute. With `MAX_DROP_COST` `None`, the earlier Jaccard thinning runs instead (`scripts/thinning.py`, about an hour).
5. With `MAX_DROP_COST` `None` only: that thinning's sampling by P (`scripts/sampling.py`, `SAMPLE_RUNS`).
6. The rupture list and summaries: ruptures per magnitude against the 387k set (`scripts/plot_mfd.py`) and per km of total jump (`scripts/plot_jump_hist.py`).
7. The rupture set as OpenSHA files: `rupture_set.zip`, also unzipped as `rupture_set/`. It is laid out as an NZSHM22 rupture-set folder, the Gibbs sampler's `DATA_DIR`.
8. Optionally, OpenSHA's rupture-set report (`MAKE_REPORT`), compared with the 387k set (`REPORT_COMPARE`).
9. The checkup (`scripts/checks/checkup.py`). It checks every rupture's shape, re-derives the rules independently of Build at every switch of a sample, and checks the thinning. About 3 minutes at 75 km.

Requirements:
- the NZSHM22 OpenSHA jar (`JAR`) and a Java JDK (20 here);
- Python with numpy, numba, pandas and matplotlib, and nbclient to run the notebook from a script;
- memory: Build runs with `-Xmx16g`. The thinning needs about 270 bytes per built rupture (7.6 GB at 75 km), so on a 24 GB machine a build of more than about 80 million ruptures will not thin;
- disk: about 4.7 GB for the 75 km run folder.

**Caches.** Steps 1 and 2 are cached in `WORK_DIR/caches/` (`scripts/caches.py`), in folders named after hashes of the fault-sections file and of the code that makes them: `geometry_fs-<hash>_near<km>_code-<hash>` and `stiffness_fs-<hash>_r<km>_code-<hash>`. A stale cache is thus never read. Each folder's `cache.json` says what made it, and each run's `settings.json` names the two it used.

**Outputs.** Each run writes a new folder in `WORK_DIR`, named after its knobs and start time, e.g. `j75wn_c0_t135_k90_m2_e150_bestpair_pe_dc1e-05_1797...`. The parts, in order: the budget; `wn` (no width rule); the stress threshold; the turn and Kagan limits; `MIN_PER_FAULT`; `MAPPING_TOL_KM` in metres; the connection; `pe`, the empirical P; `dc`, `MAX_DROP_COST`. The folder contains:
- `settings.json` (knobs, fixed rules, git commit) and `build.log`, which also counts the switches the Kagan and turn limits reject;
- the build's outputs:
  - `ruptures_all.bin`, the build's set: per rupture, its length, then its subsections in order of travel (big-endian int16);
  - `ruptures_all_relp.bin`: each rupture's P (big-endian double);
  - `ruptures_all_pexp.bin`: its best path's X_SS, X_DS, X_BEND and X_GAP (four big-endian doubles);
  - `prob_posterior.csv`: the length scales' posterior that Build read;
- the thinning's outputs:
  - `ruptures.bin`, the final set (in the same format), and `ruptures.csv`;
  - `thinning.npz` (`method` 'greedy_cost'):
    - `kept`, the kept rows of `ruptures_all.bin`;
    - `cut` (x), `P_sum`, `P_kept`;
    - `max_jump_ratio` (`MAX_JUMP_TO_LENGTH`; 0 for none), `n_over_ratio` and `P_over_ratio` (the count the filter left out, and the sum of their P);
    - `n_low`, the count passing the filter with P ≤ x;
    - `order`, each rupture's place in the order (−1 for those the filter or P ≤ x left out);
    - `pruned`, the other rows left out, each with its `stand_in` and `J` to it;
  - `scalars_all.npz`: per built rupture, the total jump `R_m`, `M`, on-fault length and faults;
  - `thinning.log`;
- `counts.png`, `mfd.png`, `jump_hist.png` and `examples.png`;
- `rupture_set.zip`, `rupture_set/` and `export.log`;
- with `MAKE_REPORT`: `report/` (open `report/index.html`) and `report.log`;
- `checkup_report.txt` and `checkup.json`.

## Code and checks

- **Code.** Java sources are in `scripts/java/` (compiled to `scripts/classes/`) and run against the NZSHM22 OpenSHA jar. Python helpers are in `scripts/`, and the probability's calibration in `scripts/calibration/`. Build's speed-ups are exact, and each can be switched off with a `-D` flag for comparison.
- **Checks** are in `scripts/checks/`; `CHECKS.md` says what each does and when to run it:
  - the checkup, after every build;
  - differential tests against an independent reference builder in plain Python;
  - mutation tests, which check that a deliberately broken Build fails a differential case;
  - an audit of the approximations and of consistency;
  - `the_works.py`, which runs them all.

## Against published observations

Not yet done for the current set. A rupture set lists what is possible, not how often it happens: its ruptures are not event frequencies until an inversion assigns rates. What the set is to be compared against:
- **Jumps.** Biasi and Wesnousky (2016) found strike-slip ruptures crossing steps of at most ~5 km, with none crossing 6 km. Dip-slip ruptures crossed up to ~12 km.
- **Turns at switches.** Biasi and Wesnousky (2017): 95% of strike-slip ruptures' largest interior bends are below 28°, and dip-slip bends reach ~50°. Rodriguez Padilla et al. (2024): the largest breached bends are 47° (single) and 42° (double). So the 135° limit is a backstop, and P decides below it. Kaikōura 2016 had such connections (77° between Hundalee and Jordan in this fault model).
- **Curvature.** Biasi and Wesnousky (2017) divide the sum of absolute bends by the rupture's length. Strike-slip ruptures have a median of 0.5°/km and a 95th percentile of 1.5°/km; those with dip-slip faults, 1.6 and 5.6°/km. They measured between the longest straight sections that fit a rupture, so values measured on 5–7 km subsections will lean high.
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

Drawn by `python scripts/calibration/plot_p_geometry.py figures` from the posteriors in `scripts/calibration/empirical_posterior.py`. Re-run it when the data or the model change.

**What each geometry is charged.** Nine situations in map view. Each shows its step's q, its mean P over the posteriors with the 90% range, and the data behind its length scale. The distances and angles are examples.

![Map-view sketches of nine fault geometries (gap, step-over, offset jump, bend, junction, dip-slip step, oblique fault, change of mechanism, a whole rupture), each with its passing probability and the data it comes from](figures/p_geometry.png)

**Each length scale's curve.** The passing probability q against distance or turn: the mean over the posterior, its 90% band, and the features fitted (passed above, stopped below; where a posterior is a 50/50 mix, its halves dashed and dotted). The other two panels show the mean P on a log scale, for long jumps and for many bends.

![The passing curves for strike-slip steps, strike-slip gaps, dip-slip steps and bends, each with its 90% band and the features it was fitted to, and the long tails on a log scale](figures/p_curves.png)
