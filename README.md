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

### Comparison to OpenSHA settings for the NZSHM22 387k set

As of 2026-12-18, with the notebook's current settings. The 387k set's zip does not record its builder settings. Those below come from nzshm-runzi's `coulomb_rupture_sets_full.json`, last edited 90 minutes before the set was created. It sets a 15 km maximum jump, a 5 km adaptive distance, thinning factor 0, at least 2 subsections per fault section and per rupture, and the fault model. Everything else is the default of `NZSHM22_CoulombRuptureSetBuilder` in nzshm-opensha `b2754a2`, the jar used here. The same in both: the fault model (`fault_sections.geojson` is byte-identical to the 387k zip's), 2 km stiffness patches, at least 2 subsections per fault section, single-strand ruptures without splays, and jumps and junctions as OpenSHA defines them.

| | This builder | OpenSHA, as used for the 387k set |
|---|---|---|
| Where faults connect | `bestpair`: on entering a fault, for each neighbouring fault, the departure and landing with the highest model 1 ΔCFF among those that pass, given the rupture so far and its direction. The same two faults can connect at different points in different ruptures. | One connection per pair of fault sections, fixed before any rupture is built: the pair that passes the connection filters as a two-fault rupture, then the best by ΔCFF within 2 km of the closest passing one. |
| Reach of a single jump | Up to the jump budget, `TOTAL_JUMP_KM` (100 km), between the fault traces. | 15 km, in 3D. Over 5 km only from subsections with no shorter connection (adaptive). |
| Total jump | At most `TOTAL_JUMP_KM` (100 km), each jump the closest approach of the two subsections' surface traces in map view. | ∏ exp(−R / 3 km) ≥ 0.001 over the jumps, about 20.7 km, each R the 3D distance between the subsections' surfaces. |
| Stress at a switch | The median ΔCFF pooled over the landing subsection's patches × friction 0–1, from 1 m of slip on the rupture so far (model 1) and without its last subsection (model 2): both above `DCFF_MIN_MPA` (0 MPa). No patch-pair cap. Sources beyond 150 km left out. | No single test; see the path filters. ΔCFF at μ = 0.5, summed over patch pairs, each capped at the receiving patch's self-stiffness. |
| Coulomb path filters | None. | For at least one starting fault: relative Coulomb probability ≥ 0.01 at every added subsection, and Coulomb favourability ratio ≥ 0.5 (N = 2), multiplied along the path. |
| Net rupture Coulomb | None. | More than 75% of subsection-pair interactions in the rupture positive. |
| Slip rates | Not used. | Relative slip-rate probability ≥ 0.05. |
| Direction and mechanism | Turn at most `MAX_TURN_DEG` (135°) and Kagan angle at most `MAX_KAGAN_DEG` (90°), both against every subsection so far. At a jump, the jump vector (between the subsections' upper-edge ends) within `MAX_JUMP_PATH_DEG` (90°) of the pre-jump direction and 90° of the post-jump direction. | Cumulative rake change at most 360°. No turn or Kagan rule. |
| Indirect paths | No landing on a fault section that touches any earlier one but the one it is leaving. No detour where an earlier fault had a shorter planned crossing to the landing fault (see the rules). | Rejected where an earlier departure and the landing are the two ends of OpenSHA's fixed A–C connection, unless the jumps via B add up to less. Mostly catches triple junctions. |
| Short runs on a fault | At least `MIN_PER_FAULT` (2) subsections, or all of a smaller fault section, without exception. | At least 2, except where a shorter run is the only way to connect. |
| Junctions | Where the departure and landing upper-edge ends are within `MAPPING_TOL_KM` (150 m), the jump-vector tests are skipped. A jump counts 0 km where the traces come within 150 m. | No mapping tolerance. |
| Thinning | By cost (`MAX_DROP_COST`, x = 1e-6), with P from observed steps, gaps and bends rather than stresses, times a jump-to-length penalty h(x) fitted to observed ruptures (`JUMP_TO_LENGTH_PENALTY`). In order of P, a rupture is left out when a more probable kept rupture has P × (1 − J) ≤ x with it (J their area-weighted Jaccard similarity), or when P ≤ x. See Thinning. | None (thinning factor 0): every rupture that passes the filters is kept. |
| Size | 83,904,488 ruptures built (100 km budget), 5,650,385 of them with P above 1e-7. The thinning by cost keeps 220,921, 16,907 of them M8 or more (largest M 8.37). | 386,568 ruptures, 218,884 of them M8 or more (largest M 8.54). |

## The rules

The knob names are those of the notebook (`rupture_builder.ipynb`), with its current values.

- **Shape.** A rupture is a single strand (no forks). It has at least `MIN_PER_FAULT` (2) subsections on each fault section, or all of a smaller one, and at least 2 in all. It switches fault only at a jump or a junction, as OpenSHA defines them, and never returns to a fault it has left.
- **Mapping tolerance.** Fault surfaces, subsection edges or traces closer than `MAPPING_TOL_KM` (150 m) are taken as continuous. Distances are exact closest approaches between OpenSHA's subsection surfaces or their traces (`exact_geometry.py`), not OpenSHA's 1 km grid, which reads up to ~0.7 km long.
- **No indirect paths.** No two non-consecutive faults of a rupture may touch. Nor may a rupture detour. On entering each fault, bestpair plans a crossing to each neighbouring fault. A landing on fault C is refused when a fault the rupture left earlier had a planned crossing to C shorter than the jumps actually taken from there to C. The direct route is one the builder itself would have allowed, so a detour is still allowed where the direct crossing fails the stress test. There is no parameter, and the rule applies under `bestpair` only.
- **Growth along a fault** is free: every end point is allowed.
- **Cumulative jump distance.** At most `TOTAL_JUMP_KM` (100 km since 2026-12-20, 75 km before; about 21 km in Milner et al., 2022). A jump's distance is the closest approach of the departing and landing subsections' surface traces in map view, and 0 within `MAPPING_TOL_KM`. That is how Biasi & Wesnousky and Rodriguez Padilla et al. measured the steps and gaps behind P (see The probability). For a dipping fault, it is more than OpenSHA's 3D distance between the surfaces. Until 2026-12-18 the budget used that 3D distance, with 0 at a junction; a junction whose traces are apart is now charged their distance. There is no separate limit on a single jump. The budget is a rule of convenience: the thinned set should not depend on it much (see Thinning).
- **Candidate landings at a switch** (`JUMP_POINTS = 'upper_edge_ends'`, since 2026-12-20). Any subsection on another fault within the budget, on the traces, can qualify. The jump is measured from the departure point, the leading end of the last subsection's upper edge, to a landing point, one of the two ends of the landing subsection's upper edge. The rupture then runs along the landing subsection away from that end. Every section's upper depth is 0, so the upper edges are the fault traces. Each landing point is refused if any of these fail:
  - the jump vector is within `MAX_JUMP_PATH_DEG` (90°) of the pre-jump direction, so the rupture does not jump backwards;
  - the jump vector is within 90° of the post-jump direction, so the rupture does not land and double back;
  - the post-jump direction is within `MAX_TURN_DEG` (135°) of the pre-jump one.

  A landing subsection with both its landing points refused is not a candidate. The directions run along the upper edges. Where the two points are within `MAPPING_TOL_KM`, only the last test applies, because the vector's direction is then mapping noise. Until 2026-12-20, the jump path ran between the edges' midpoints at mid-depth and was held to `MAX_TURN_DEG` (135°), and the vector tests were skipped where the two edges (top to bottom) came within `MAPPING_TOL_KM` in 3D. Which subsections are within reach is unchanged, and so is a jump's distance for the budget and P: the closest approach of the two traces (see above).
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

The build gives 83.9 million ruptures at the 100 km budget (9.9 million at 75 km). Most are near-copies of others (the same faults with a subsection more or less at an end), and most are improbable. The thinning keeps the ruptures whose probability no near-copy carries, by a probability P that Build computes in its walk (`ruptures_all_relp.bin`).

### The probability

`PROBABILITY = 'empirical'`: passing probabilities taken from observed ruptures, with no stress model. Every step of the walk passes with

q = exp(−w (1 − g) d/λ_SS − (1 − w) (1 − g) d/λ_DS − g d/λ_GAP − A/λ_BEND).

A step is each subsection boundary the rupture crosses, along a fault as well as between faults. The terms:
- **w** = cos²(rake) of the departing subsection, its strike-slip share. An oblique subsection blends the strike-slip and dip-slip rates.
- **d** is the jump distance in km on the fault traces: the closest approach of the departing and landing subsections' surface traces in map view, as the observations were measured (0 along a fault, and within `MAPPING_TOL_KM`). The candidates and the budget take the same distance. Until 2026-12-18 all three took OpenSHA's 3D distance, 0 at a junction; for dipping faults that is shorter than the traces' separation.
- **g** is the jump's gap share: cos² of the angle between the departing direction of travel and the jump path (from the leading trace end to the landing's trailing one, in map view), 0 at 90° or more. A jump straight ahead, between faults end to end, is a gap (g = 1). One sideways or back, between overlapping faults, is a step (g = 0). A jump's gap share takes λ_GAP whatever the mechanism, and its step share λ_SS or λ_DS by the strike-slip share. There are no dip-slip gap data, so for dip-slip gaps λ_GAP is a choice, not a fit. Until 2026-12-19 dip-slip jumps took λ_DS on their whole distance, gap or step.
- **A** is the turn between consecutive subsections in degrees, whatever the mechanism. λ_BEND is fitted to strike-slip bends, so for dip-slip bends it is a choice, not a fit.

**Dip-slip bends** are charged like strike-slip ones (from 2026-12-17; before, only w A). `PROB_EMPIRICAL`'s `DS_BEND_CHARGED` (1) can mix in a model in which only a turn's strike-slip share is charged (w A/λ_BEND, so dip-slip bends pass). The mix is one choice for the whole model, so P averages over it exactly, as over the length scales: with weight c the bend factor is c f(Σ A) + (1 − c) f(Σ w A). An even mix was tried on 2026-12-18 and set aside: at x = 1e-5 it kept 631,880 ruptures, 3.6 times as many as every bend charged did then (174,929, with the gap rule before 2026-12-19), mostly multi-fault dip-slip ruptures (M8 or more: 25,619).

Mechanism changes are left to `MAX_KAGAN_DEG`, the total jump to `TOTAL_JUMP_KM`, and stopping to the inversion. A path's P is the product of its steps' q. A rupture's P is the highest over the paths by which Build reaches it. That path's exposures (X_SS = Σ w (1 − g) d, X_DS = Σ (1 − w) (1 − g) d, X_GAP = Σ g d, X_BEND = Σ A and, from 2026-12-18 late, X_BEND_SS = Σ w A; until 2026-12-19, X_DS = Σ (1 − w) d and X_GAP = Σ w g d) are written to `ruptures_all_pexp.bin`, so its P at any length scales follows from them.

**The length scales** (`scripts/calibration/empirical_posterior.py`). Each is fitted as q = exp(−x/λ) to features passed and stopped, in Biasi & Wesnousky's convention (each data set with its own offset), with a flat prior on ln λ. Small features are nearly all breached, and they lie near the mapping's resolution. So λ_SS and λ_GAP each take an even mix of two posteriors: one from features of 1 km or more, and one from all. λ_BEND takes the bends Biasi & Wesnousky analysed themselves, those of 5° or more.

| Length scale | Data | λ (90%) |
|---|---|---|
| λ_SS | Biasi & Wesnousky (2016)'s strike-slip steps, pooled with Rodriguez Padilla et al. (2024)'s strike-slip step-overs | 3.11 km (2.41–4.26) |
| λ_GAP | Rodriguez Padilla et al. (2024)'s strike-slip gaps; charged for every mechanism's gaps | 4.85 km (2.78–11.1) |
| λ_DS | Biasi & Wesnousky (2016)'s normal and reverse steps, pooled; charged for dip-slip steps (apart, normal gives 6.04 km and reverse 12.9 km, but reverse rests on two stops) | 7.51 km (4.80–13.7) |
| λ_BEND | Biasi & Wesnousky (2017)'s strike-slip bends of 5° or more (140 passed, 51 stopped) | 27.1° (22.5–33.2) |

An exponential fits: a stretched exponential is barely better. Build averages each path's P over the four posteriors exactly (`prob_posterior.csv` in the run folder). At long jumps the average rests on the posteriors' upper tails: for 50 km of strike-slip steps, it is 19 times the P at the median λ.

Where the data and Build's geometry differ:
- Both measure surface traces in map view. Biasi & Wesnousky measure a step at right angles to the trace. Rodriguez Padilla et al. measure their step-overs nearly across the step (median 75° to the trace) and their gaps end to end. Build's d is the traces' closest approach, so for an offset jump it is the diagonal, split between step and gap by g.
- Bends are counted as Biasi & Wesnousky count them. They fit straight lines of at least 5–7 km to the traces and count every bend between them, so an out-and-back counts as two bends. Their 2021 paper charges the curve at every ~7 km subsection boundary of UCERF3. Build likewise charges every turn between its subsections (3.8–12 km long, median 8.8 km). Rodriguez Padilla et al. measure an out-and-back double bend (median 0.8 km long, far below a subsection) as one angle, so their bends are not used (until 2026-12-18 they were pooled in: λ_BEND 24.8°).
- Build also charges turns under 5°, which make up about 13% of the bend exposure. The data have no stopping bends under 5°, and Biasi & Wesnousky's own curve extrapolates smoothly to 0° there.
- The two data sets share some earthquakes, so some steps are counted twice.

The [appendix](#appendix-the-empirical-probability-in-figures) draws each situation's q and each length scale's curve.

### The thinning by cost

`scripts/cost_cut.py`, the notebook's step 4 (`MAX_DROP_COST`, x = 1e-6 since 2026-12-20; 1e-5 before). x = 1e-6 was chosen in part because the longest rupture it keeps, 676 km, matches the mapped surface rupture of the 1905 Tsetserleg and Bulnay earthquakes together (Choi et al., 2018), the longest crustal rupture known. That total is the surface breaks on four faults, 59 km of them secondary strands, in two events 14 days apart; the longest single strand, the Bulnay fault's, is 388 km.
- **The build's P floor (2026-12-20).** Before the thinning, the ruptures with Build's P at or below `BUILD_P_FLOOR` (1e-7) are set aside (`scripts/floor_build.py`). This is exact for any x at or above the floor: h ≤ 1, and the thinning leaves out every rupture with P h ≤ x, so none set aside could be kept or stand in for one. It is there for memory: the thinning and the checkup need about 270 bytes per rupture they read, so the 100 km build's 83.9 million (about 23 GB) do not fit on a 24 GB machine, while its 5.65 million above 1e-7 do. On the 75 km benchmark, the floored set gave the same kept set and the same ruptures left out at 1e-5. `build_floor.json` records the counts, `build_floor_index.npy` each kept rupture's index in the full build, and `build_full/` holds the full build if `KEEP_FULL_BUILD`. The checkup's prefix closure allows for it: Build's P is a set's, the highest over the paths that build it, while the path it writes is the one with the least total jump, so a prefix of that path can be below the floor while the rupture is above it (in the benchmark's checkup, one prefix of the 1,000 ruptures sampled). Such a prefix is looked up in `build_full/`.
- **The jump-to-length penalty h(x) (2026-12-19).** First, each rupture's P is multiplied by h(x), and P means that product from then on: in the order, the floor and the costs. Build's P is unchanged. x = R / L, the rupture's total jump (on the traces, as the budget counts it) over its on-fault length (its subsections' summed lengths). P charges each km jumped but not how far a rupture jumps for its size, so without h a short rupture could reach a fault as far away as the budget allows: in the 75 km benchmark's thinning without it (x = 1e-5), 2,809 of the 3,978 kept ruptures with 70–75 km of total jump had more jump than fault, up to 10 times. h is fitted to Biasi and Wesnousky's (2016) ruptures with a gap or step crossed (34 strike-slip, 22 dip-slip; `scripts/calibration/bw2016_events.csv`), x for them the gaps and steps crossed over the rupture length less its gaps. Per mechanism, a lognormal in x: h = min(1, 2 S(x)), S the fit's predictive exceedance (Student t, n − 1 degrees of freedom). So h is 1 up to their median ratio (strike-slip 0.049, dip-slip 0.18) and then falls: at x = 1, 0.015 (strike-slip) and 0.11 (dip-slip); at 6, 2.6e-4 and 2.6e-3. A rupture blends the two in logs by its strike-slip share, the mean cos²(rake) of its subsections. The fit is written to the run folder as `jump_to_length_fit.json` (`scripts/calibration/jump_to_length.py`). Rodriguez Padilla et al.'s (2024) ruptures are not used: their surface gaps on single continuous faults (Yushu, Denali) are not jumps between a fault model's faults. Two other forms were tried on the benchmark and not taken: h conditioned on length too (B&W's ratios fall with length, so it cut long ruptures with ordinary jumps: 54,717 kept, 1,888 of them M8 or more), and P beyond the data charged at the length scales' medians rather than their posterior means (it ignores length, so short ruptures with 45–55 km gaps stayed).
- **The jump-to-length cap, retired (2026-12-19).** From 2026-12-14 the thinning left out a rupture whose total jump was more than its on-fault length (`MAX_JUMP_TO_LENGTH`, 1). It is now a fixed rule, `None`, kept as the fallback (a number turns it back on). B&W's ruptures give a fixed ratio no support: their total jumps are 1–28 km at every length from 4 to 420 km, so the ratio falls with length; none exceeds 1 (the largest, Edgecumbe 1987, 0.81). h(x) is more severe above a ratio of 1 and graded below it.
- **The cost.** Two ruptures' similarity J is their area-weighted Jaccard similarity: the area of the subsections they share over the area of those either has. Areas are as for M. 1 − J is a distance (the Marczewski–Steinhaus metric). Leaving a rupture out, with another to stand for it, costs P × (1 − J): the probability it holds, times how far it moves. This is the deletion cost of scenario reduction (Dupačová et al., 2003).
- **The rule.** In order of P (with h), most probable first (of the ruptures that pass the cap, if one is set), a rupture is left out when a rupture already kept would stand for it at a cost of at most x. That is when J ≥ 1 − x/P: 0.8 at P = 5x, 0.9 at 10x and 0.99 at 100x. A rupture with P ≤ x is also left out, since whatever stands for it costs at most x. One knob thus sets both the edge and the floor, and every rupture left out costs at most x. A probable rupture's near-copies are left out only when very close to it; a rare one's are merged more widely.
- **Why greedy.** A rupture's fate depends only on the ruptures before it, which are at least as probable. So a family of near-copies always keeps its most probable member, and no rupture is left out for one that was itself left out.
- **The order.** Ties in P go by total jump R in cells of 212 m (√2 × `MAPPING_TOL_KM`), the lower first, then by a hash of the subsections. The kept set does not depend on the order in which the build wrote its ruptures.
- **Exact.** Any rupture within the edge of one of area A has an area within [t A, A / t], with t = 1 − x/P. It also holds at least one subsection of any subset of that rupture's with more than (1 − t) A between them (the prefix filter of an exact similarity join). The candidates found this way are checked exactly.
- **Its run.** On 7 threads, for the 100 km build's 5.65 million ruptures above the floor: 17 seconds at x = 1e-6 (13 at 1e-5, 47 at 1e-7), after 24 seconds for the floor. Memory is about 270 bytes per rupture read (about 1.5 GB).
- **Its checks.** The checkup refits h from B&W's ruptures and recomputes it for every rupture with its own code. It recomputes the cap (if one is set), the order and every stand-in's J. For 200 kept ruptures, it brute-forces the largest J to any rupture kept before them.

**Budget invariance.** The jump budget is a rule of convenience, and the thinned set should not depend on it much. With h(x), it hardly does. The 100 km build was cut to budgets of 75 and 90 km (its ruptures with no more total jump than that), and each was thinned at x from 1e-5 to 1e-6 (2026-12-20):

| x | 75 km | 90 km | 100 km | 75 → 100 km | Kept 650 km long or more (100 km) | Longest kept (100 km) |
|---|---|---|---|---|---|---|
| 1e-5 | 90,428 | 90,431 | 90,431 | +3 | 0 | 577 km |
| 7e-6 | 103,225 | 103,231 | 103,231 | +6 | 0 | 597 km |
| 5e-6 | 117,099 | 117,114 | 117,114 | +15 | 0 | 612 km |
| 3e-6 | 142,052 | 142,129 | 142,132 | +80 | 0 | 639 km |
| 2e-6 | 166,408 | 166,601 | 166,614 | +206 (0.12%) | 1 | 655 km |
| 1e-6 | 219,913 | 220,842 | 220,921 | +1,008 (0.46%) | 5 | 676 km |

- **Nested.** Each smaller budget's kept set is within the larger one's. Before h (with the 3D jump distances), 70 → 75 km alone added 2.2% at 1e-5 and 7.6% at 1e-6.
- **Beyond 75 km.** Of the ruptures with P h > x, the share with more than 75 km of total jump is 0.2% at 1e-5, 1.0% at 5e-6, 3.8% at 2e-6 and 8.1% at 1e-6. That is about half what extrapolating from the 75 km build gave, since the decay steepens past 75 km.
- **So the budget no longer sets x.** Every x from 1e-6 to 1e-5 changes by at most 0.5% from 75 to 100 km. A strict 0.1% would ask for x of at least about 3e-6.
- **The cut is not quite the 75 km build.** Of their ruptures with P > 1e-7 (about 2.57 million), 16,683 are only in the build, 9,789 only in the cut, and 2,125 differ in P. The cause is not traced; the landings may depend on the reach, `REACH_KM`, which follows the budget. At 1e-5 the build's kept set holds the cut's (90,428 within 90,436).

The work is in `dev/budget100/` (not in the repository).

**The benchmark**, `j100_c0_t135_k90_m2_e150_bestpair_pe_dc1e-05_1797675902`. It was built 2026-12-19 to 12-20 at the 100 km budget, then floored and thinned at x = 1e-6 on 12-20; its name keeps the `dc1e-05` it was built with. P here is Build's P times h(x). The run keeps the full build in `build_full/`.
- **Built.** 83,904,488 ruptures in 6.2 hours, with Build's ΣP 5,111.0. 5,650,385 have P above the floor of 1e-7 (ΣP 5,110.7); with h, their ΣP is 4,826.7.
- **Kept.** 220,921 (3.91% of those above the floor), holding 99.90% of their ΣP.
- **Left out.** Above the floor, 4,803,400 with P ≤ 1e-6 (ΣP 0.68), and 626,064 with a more probable kept rupture within their edge (ΣP 3.96; median J to it 0.76). Below the floor, 78,254,103 (Build's ΣP 0.29).
- **Cost.** The summed cost of everything the thinning leaves out is 1.12, 0.023% of ΣP; with the ruptures below the floor, at most 1.41. This bounds the Kantorovich distance between the build (with h) and the kept set, in units of P × Jaccard distance.
- **By P:** every rupture with P > 1e-3 is kept (47,242), 96.9% from 1e-4 to 1e-3, 53.5% from 1e-5 to 1e-4 and 2.4% from 1e-6 to 1e-5.
- **By total jump:** all 9,103 with no jump are kept, and 21,273 of 22,653 up to 10 km. The median is 28.7 km. Per 5 km from 50 to 100 km, 9,892, 6,435, 4,207, 2,408, 1,308, 569, 247, 146, 48 and 31 are kept, 1,041 with more than 75 km. 10,531 have more jump than fault, at most 6.07 times.
- **Long ruptures:** 16,907 are M8 or more. 84 are 600 km long or more, 5 of them 650 km or more; the longest, 676 km, is also the largest (M 8.37).
- **Against the NZSHM22 387k set:** a few more at M5–6 (567 against 525), and more from M5.5 up to M7.6 (at most 3.3 times per 0.1 bin, at M7.3–7.4). From M7.7 on it has fewer (16,907 against 218,884 at M8 or more). The largest kept magnitude is 8.37; the ruptures above the floor reach 8.47 and the 387k set 8.54.
- **Against the 75 km benchmark before** (`j75_c0_t135_k90_m2_e150_bestpair_pe_dc1e-05_1797637279`, 220,588 kept at 1e-6): 219,778 ruptures (as subsection sets) are in both, 1,143 only in the new one and 810 only in the old. The 1,008 that the budget test gained from 75 to 100 km are the new reach. The rest come from the small differences between the 75 km build and the 100 km build cut to 75 km (above). At 1e-5 the 75 km benchmark keeps 90,436, against 90,431 here.
- **The comparisons** (`max_drop_cost_1e-07/` and `max_drop_cost_1e-05/`):
  - At 1e-7, 589,846 are kept: 64,199 of them M8 or more (largest 8.41), median total jump 43.4 km, 43,776 with more than 75 km, the longest 728 km. The cost is 0.26 (0.005%).
  - At 1e-5, 90,431 are kept: 4,507 of them M8 or more (largest 8.31), median total jump 16.2 km, 3 with more than 75 km, the longest 577 km. The cost is 3.81 (0.079%).

The figures show the benchmark (x = 1e-6) beside the thinnings at 1e-7 and 1e-5, against the 5.65 million ruptures above the floor.

![Ruptures per magnitude bin: the 100 km build's ruptures above the P floor, after the thinning by cost at MAX_DROP_COST 1e-7, 1e-6 and 1e-5, and the NZSHM22 387k set](figures/mfd_max_drop_costs.png)

![Ruptures per km of total jump: the 100 km build's ruptures above the P floor and after the thinning by cost at MAX_DROP_COST 1e-7, 1e-6 and 1e-5, and the fraction kept](figures/jump_hist_max_drop_costs.png)

**The 75 km benchmark before** (2026-12-19, x = 1e-5) kept 90,436 of 9,882,309 ruptures, 99.71% of their ΣP: 4,507 of them M8 or more (largest 8.31), median total jump 16.2 km. Against it, the rules before:
- **Without h(x)** (`without_jump_to_length_penalty/`): 165,475 kept. h removes 12 at M5–6 (−2%), 9,600 at M6–7 (−33%), 64,827 at M7–8 (−49%) and 600 at M8 or more (−12%). Per 10 km of total jump the kept set shrinks by 0.5% under 10 km, 7% at 10–20 km, 29% at 20–30 km, 60% at 30–40 km, 83% at 40–50 km and 96–99.7% from 50 km; the median total jump falls from 29.2 to 16.2 km. Ruptures with more jump than fault fall from 18,476 (at most 10.25 times) to 1,499 (at most 3.59). 1,424 of the kept ruptures were not kept without h: with its P lowered, a rupture needs a closer stand-in (its edge J ≥ 1 − x/P tightens), or its stand-in fell below it. At x = 1e-6, 220,588 are kept with h against 425,749 without; at 1e-4, 41,411 against 60,724.
- **With the jump-to-length cap** (`MAX_JUMP_TO_LENGTH` 1, retired; without h): 148,249 kept. The cap left out 74,362 ruptures (ΣP 11.9) before the thinning; against the kept set without it (and without h), that is 22 fewer at M5–6, 7,648 at M6–7 (−27%) and 9,556 at M7–8 (−7%), none at M8 or more, and per 5 km from 50 to 75 km, 5,875, 4,179, 3,005, 2,116 and 1,347.
- **Against the gap rule before** (a dip-slip jump charged λ_DS on its whole distance; `..._1797586386`, 2026-12-18; both without h or the cap): 197,857 kept, 5,239 of them M8 or more (largest 8.31); median total jump 33.1 km; per 5 km from 50 to 75 km, 12,532, 10,656, 9,045, 7,809 and 6,201. Against the set without h (165,475), the new rule cuts the long jumps most: per 10 km of total jump, the kept set shrinks by 0–6% under 30 km, 14% at 30–40 km, 25% at 40–50 km and 36–39% from 50 km. At 70–75 km, most of the ruptures it drops are on the Taupō Rift's normal faults, whose end-to-end gaps had been charged λ_DS.
- **The longest jumps.** Without h, of the 3,978 kept ruptures with 70–75 km of total jump, 81% of the jump km is gap and 17% dip-slip step. 2,031 of them are two-fault ruptures that make the whole 70–75 km in one jump. Their P, around 1e-4, comes from the upper tails of the length scales' posteriors: at 70 km the posterior-mean f is 8.8e-4 for a gap and 1.4e-3 for a dip-slip step, against 5.4e-7 and 9.0e-5 at the median λ. At the median λs, only 205 of the 3,978 would pass x = 1e-5. The data reach 15.4 km for gaps (Rodriguez Padilla et al.'s largest breached) and 12 km for dip-slip steps (Biasi and Wesnousky's largest passed). With h, 12 are kept, on 47 to 145 km of fault (M7.2–7.8); 3 have more jump than fault, at most 1.52 times.

## Running it

Open `rupture_builder.ipynb`, set the knobs in its first code cell, and run all cells. The steps:
1. Geometry, candidate pairs and exact contacts.
2. Stiffness, only for receivers not yet computed.
3. The build (`scripts/java/Build.java`): `ruptures_all.bin`, with each rupture's P (`ruptures_all_relp.bin`) and exposures (`ruptures_all_pexp.bin`). About 6.2 hours at 100 km on 7 threads (83.9 million ruptures; 35–40 minutes at 75 km). Its table of the ruptures built starts at 2^`SEEN_LOG2` slots (28, from 2026-12-20), so that it does not double, holding both copies, near the end.
4. The thinning by cost (`scripts/cost_cut.py`; first the build's P floor, `BUILD_P_FLOOR`, `scripts/floor_build.py`; each P then times h(x), `JUMP_TO_LENGTH_PENALTY`, and the jump-to-length cap applied if `MAX_JUMP_TO_LENGTH` is set): `ruptures.bin`, the final set. About a minute. Also, for comparison, at each of `COMPARE_DROP_COSTS` (1e-7 and 1e-5), in subfolders. With `MAX_DROP_COST` `None`, the earlier Jaccard thinning runs instead (`scripts/thinning.py`, about an hour).
5. With `MAX_DROP_COST` `None` only: that thinning's sampling by P (`scripts/sampling.py`, `SAMPLE_RUNS`).
6. The rupture list and summaries: ruptures per magnitude against the 387k set (`scripts/plot_mfd.py`) and per km of total jump (`scripts/plot_jump_hist.py`), each beside the thinnings at `COMPARE_DROP_COSTS`.
7. The rupture set as OpenSHA files: `rupture_set.zip`, also unzipped as `rupture_set/`. It is laid out as an NZSHM22 rupture-set folder, the Gibbs sampler's `DATA_DIR`.
8. Optionally, OpenSHA's rupture-set report (`MAKE_REPORT`), compared with the 387k set (`REPORT_COMPARE`).
9. The checkup (`scripts/checks/checkup.py`). It checks every rupture's shape, re-derives the rules independently of Build at every switch of a sample, and checks the thinning. About 80 seconds at 100 km, after the floor.

Requirements:
- the NZSHM22 OpenSHA jar (`JAR`) and a Java JDK (20 here);
- Python with numpy, numba, pandas and matplotlib, and nbclient to run the notebook from a script;
- memory: Build runs with `-Xmx16g`, enough at 100 km with `SEEN_LOG2` 28 (its log's estimate of the peak, 18.3 GB, is an upper bound). The thinning and the checkup need about 270 bytes per rupture they read: 1.5 GB for the 5.65 million above the floor at 100 km. Without the floor, a build of more than about 80 million ruptures would not thin on a 24 GB machine;
- disk: about 0.9 GB for the 100 km run folder after the floor, the two COMPARE_DROP_COSTS subfolders included. The full build takes 13 GB while Build runs, and stays in `build_full/` with `KEEP_FULL_BUILD`.

**Caches.** Steps 1 and 2 are cached in `WORK_DIR/caches/` (`scripts/caches.py`), in folders named after hashes of the fault-sections file and of the code that makes them: `geometry_fs-<hash>_near<km>_code-<hash>` and `stiffness_fs-<hash>_r<km>_code-<hash>`. A stale cache is thus never read. Each folder's `cache.json` says what made it, and each run's `settings.json` names the two it used.

**Outputs.** Each run writes a new folder in `WORK_DIR`, named after its knobs and start time, e.g. `j100_c0_t135_k90_m2_e150_bestpair_pe_dc1e-06_1797...`. The parts, in order: the budget; the stress threshold; the turn and Kagan limits; `MIN_PER_FAULT`; `MAPPING_TOL_KM` in metres; the connection; `pe`, the empirical P; `dc`, `MAX_DROP_COST`. The folder contains:
- `settings.json` (knobs, fixed rules, git commit) and `build.log`, which also counts the switches the Kagan and turn limits reject;
- the build's outputs:
  - `ruptures_all.bin`, the build's set (after the P floor, the ruptures above it): per rupture, its length, then its subsections in order of travel (big-endian int16);
  - `ruptures_all_relp.bin`: each rupture's P (big-endian double);
  - `ruptures_all_pexp.bin`: its best path's X_SS, X_DS, X_BEND, X_GAP and X_BEND_SS (five big-endian doubles; four before 2026-12-18 late);
  - `prob_posterior.csv`: the length scales' posterior that Build read;
  - with `BUILD_P_FLOOR`: `build_floor.json` (the floor, the counts and ΣP built and kept), `build_floor_index.npy` (each kept rupture's index in the full build) and, with `KEEP_FULL_BUILD`, `build_full/` (the full build's three files);
- the thinning's outputs:
  - `ruptures.bin`, the final set (in the same format), and `ruptures.csv`;
  - `thinning.npz` (`method` 'greedy_cost'):
    - `kept`, the kept rows of `ruptures_all.bin`;
    - `cut` (x), `P_sum` (of P h), `P_kept`;
    - `jl_fit` (the h(x) fit read; empty for none), `P_sum_build` (Build's P summed) and `n_h` (the count with h < 1 − 1e-9);
    - `max_jump_ratio` (`MAX_JUMP_TO_LENGTH`; 0 for none), `n_over_ratio` and `P_over_ratio` (the count the cap left out, and the sum of their P);
    - `n_low`, the count passing the filter with P ≤ x;
    - `order`, each rupture's place in the order (−1 for those the filter or P ≤ x left out);
    - `pruned`, the other rows left out, each with its `stand_in` and `J` to it;
  - `jump_to_length_fit.json`: the h(x) fit the thinning read;
  - `scalars_all.npz`: per built rupture, the total jump `R_m` (on the traces), `M`, on-fault length and faults;
  - `thinning.log`;
- `max_drop_cost_1e-07/` and `max_drop_cost_1e-05/`: the thinning by cost at `COMPARE_DROP_COSTS`, each with its own `ruptures.bin`, `thinning.npz` and `thinning.log`, beside links to the build's files;
- `counts.png`, `mfd_max_drop_costs.png`, `jump_hist_max_drop_costs.png` and `examples.png`;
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
- **Curvature.** Biasi and Wesnousky (2017) divide the sum of absolute bends by the rupture's length. Strike-slip ruptures have a median of 0.5°/km and a 95th percentile of 1.5°/km; those with dip-slip faults, 1.6 and 5.6°/km. They measured between the longest straight sections that fit a rupture, so values measured on 5–7 km subsections will lean high. On the benchmark's kept set, with each rupture classed by its subsections' rakes and weighted by P, Build's bend exposure per km is 0.26°/km at the median and 1.08 at the 95th percentile for strike-slip ruptures, and 0.48 and 1.85 for dip-slip ones. Both are straighter than theirs. Single-fault ruptures hold 71% of the kept set's P, so the comparison waits on the inversion's rates. The ruptures Build offers are less curved than theirs too (by count, strike-slip median 0.69°/km, dip-slip 1.32 and 95th percentile 2.29), as the fault model's traces are smoother than mapped surface ruptures.
- **Mechanisms.** Biasi and Wesnousky (2017) found only 2 of 42 strike-slip ruptures continuing onto reverse faults; Kaikōura and Darfield did.
- **Rates.** Simulated catalogues show little link between Coulomb compatibility and the rate at which ruptures pass through a jump, once jump distance is accounted for (Milner and Field, 2024). NSHM23 therefore limits rates through jumps in the inversion, with F = e^(−d/3 km) (Shaw and Dieterich, 2007). Here P chooses which ruptures are kept but sets no rate.

## References

- Biasi, G. P., and S. G. Wesnousky (2016). Steps and gaps in ground ruptures: empirical bounds on rupture propagation. *BSSA* 106(3).
- Biasi, G. P., and S. G. Wesnousky (2017). Bends and ends of surface ruptures. *BSSA* 107(6).
- Choi, J.-H., Y. Klinger, M. Ferry, J.-F. Ritz, R. Kurtz, M. Rizza, L. Bollinger, B. Davaasambuu, N. Tsend-Ayush, and S. Demberel (2018). Geologic inheritance and earthquake rupture processes: the 1905 M ≥ 8 Tsetserleg-Bulnay strike-slip earthquake sequence, Mongolia. *JGR Solid Earth* 123(2).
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

**The jump-to-length penalty.** h(x) against the ratio of total jump to on-fault length, for strike-slip and dip-slip ruptures, with the Biasi and Wesnousky ruptures it is fitted to (each at twice the share of their class with that ratio or more, capped at 1, as h is). Drawn by `python scripts/calibration/plot_jump_to_length.py figures`.

![The jump-to-length penalty h(x) for strike-slip and dip-slip ruptures against the ratio of total jump to on-fault length, with Biasi and Wesnousky's ruptures and the retired ratio cap at 1](figures/jump_to_length_h.png)
