# Earthquake rupture set generator for Aotearoa New Zealand

This workflow builds a rupture set (every multifault rupture an earthquake rate model may use) from an OpenSHA fault model's subsections, in one pass. A rupture may continue from one fault to another where the stress change from the rupture so far favours slip on the next fault, and where its path does not turn too sharply. Each rupture gets a probability P from the rates at which observed surface ruptures pass steps, gaps and bends, times a penalty for jumping far for its length, and the set is thinned by it. Taken most probable first, a rupture is left out when one already kept can stand for it at a cost of at most `MAX_DROP_COST` (1e-5). The cost is its probability times how unlike the two are. The output is an NZSHM22-style rupture-set folder, which the Gibbs sampler of rupture rates (`NZSHM_IFM_Gibbs`) reads as its `DATA_DIR`.

## Predecessors, and why this method

A fault-system inversion, as in UCERF3 (Field et al., 2014; Page et al., 2014) and the 2022 New Zealand National Seismic Hazard Model (NZSHM22; Gerstenberger et al., 2022, 2024), gives each rupture in a rupture set an annual rate. The rupture set decides which multifault ruptures can have a rate at all.
- **UCERF3** used binary plausibility filters: jumps of at most 5 km, azimuth changes of at most 60° at a jump and 560° in total, a cumulative rake change of at most 180°, and a Coulomb filter at each jump. Faults connected only at their closest pair of subsections.
- **Milner et al. (2022)**, whose workflow NZSHM22 adopted, replaced the azimuth rules with Coulomb measures, allowed jumps of up to 15 km and capped the cumulative jump distance (about 21 km). One connection per pair of faults is chosen before any rupture is built.

The workflow here is a variant of Milner et al.'s, differing in three main ways:
- **No connection points fixed in advance.** At each switch, the crossing to each neighbouring fault is the one the stress favours most, given the rupture built so far.
- **One stress test, on the whole rupture so far.** The landing subsection must be loaded by the entire rupture up to the switch. A second model, without the last subsection, removes jumps that only work right at the tip. The test pools every patch of the landing subsection and every friction from 0 to 1, so no single friction coefficient has to be chosen.
- **Turns as geometry, mechanism as the Kagan angle.** Each switch is bounded by turn limits on the rupture's path and by the Kagan angle (the rotation between double couples) against every subsection so far. Azimuth sums are not used: they grow with mapping detail.

### Comparison to OpenSHA settings for the NZSHM22 387k set

As of 2026-12-21, with the notebook's current settings. The 387k set's zip does not record its builder settings. Those below come from nzshm-runzi's `coulomb_rupture_sets_full.json`, last edited 90 minutes before the set was created. It sets a 15 km maximum jump, a 5 km adaptive distance, thinning factor 0, at least 2 subsections per fault section and per rupture, and the fault model. Everything else is the default of `NZSHM22_CoulombRuptureSetBuilder` in nzshm-opensha `b2754a2`, the jar used here. The same in both: the fault model (`fault_sections.geojson` is byte-identical to the 387k zip's), 2 km stiffness patches, at least 2 subsections per fault section, single-strand ruptures without splays, and jumps and junctions as OpenSHA defines them.

| | OpenSHA, as used for the 387k set | This builder |
|---|---|---|
| Where faults connect | One connection per pair of fault sections, fixed before any rupture is built: the pair that passes the connection filters as a two-fault rupture, then the best by ΔCFF within 2 km of the closest passing one. | `bestpair`: on entering a fault, for each neighbouring fault, the departure and landing with the highest model 1 ΔCFF among those that pass, given the rupture so far and its direction. The same two faults can connect at different points in different ruptures. |
| Reach of a single jump | 15 km, in 3D. Over 5 km only from subsections with no shorter connection (adaptive). | Up to the jump budget, `TOTAL_JUMP_KM` (100 km), between the fault traces. |
| Total jump | ∏ exp(−R / 3 km) ≥ 0.001 over the jumps, about 20.7 km, each R the 3D distance between the subsections' surfaces. | At most `TOTAL_JUMP_KM` (100 km), each jump the closest approach of the two subsections' surface traces in map view. |
| Stress at a switch | No single test; see the path filters. ΔCFF at μ = 0.5, summed over patch pairs, each capped at the receiving patch's self-stiffness. | The median ΔCFF pooled over the landing subsection's patches × friction 0–1 (evenly weighted, or tapered from `FRICTION_TAPER_FROM`), from 1 m of slip on the rupture so far (model 1) and without its last subsection (model 2): both above `DCFF_MIN_MPA` (0 MPa). Optionally (`STRESS_SLIP = 'area'`), from each model's average slip by NZSHM22's scaling instead of 1 m. No patch-pair cap. Sources beyond 150 km left out. |
| Coulomb path filters | For at least one starting fault: relative Coulomb probability ≥ 0.01 at every added subsection, and Coulomb favourability ratio ≥ 0.5 (N = 2), multiplied along the path. | None. |
| Net rupture Coulomb | More than 75% of subsection-pair interactions in the rupture positive. | None. |
| Slip rates | Relative slip-rate probability ≥ 0.05. | Not used. |
| Direction and mechanism | Cumulative rake change at most 360°. No turn or Kagan rule. | Turn at most `MAX_TURN_DEG` (135°) and Kagan angle at most `MAX_KAGAN_DEG` (90°), both against every subsection so far. At a jump, the jump vector (between the subsections' upper-edge ends) within `MAX_JUMP_PATH_DEG` (90°) of the pre-jump direction and 90° of the post-jump direction. |
| Indirect paths | Rejected where an earlier departure and the landing are the two ends of OpenSHA's fixed A–C connection, unless the jumps via B add up to less. Mostly catches triple junctions. | No landing on a fault section that touches any earlier one but the one it is leaving. No detour where an earlier fault had a shorter planned crossing to the landing fault (see the rules). |
| Short runs on a fault | At least 2, except where a shorter run is the only way to connect. | At least `MIN_PER_FAULT` (2) subsections, or all of a smaller fault section, without exception. |
| Junctions | No mapping tolerance. | Where the departure and landing upper-edge ends are within `MAPPING_TOL_KM` (150 m), the jump-vector tests are skipped. A jump counts 0 km where the traces come within 150 m. |
| Thinning | None (thinning factor 0): every rupture that passes the filters is kept. | By cost (`MAX_DROP_COST`, x = 1e-5), with P from observed steps, gaps and bends rather than stresses, times a jump-to-length penalty h(x) fitted to observed ruptures (`JUMP_TO_LENGTH_PENALTY`). In order of P, a rupture is left out when a more probable kept rupture has P × (1 − J) ≤ x with it (J their area-weighted Jaccard similarity), or when P ≤ x. See Thinning. |
| Size | 386,568 ruptures, 218,884 of them M8 or more (largest M 8.54). | 10,366,815 ruptures built (100 km budget, paths cut at P 1e-8), 4,066,954 of them with P above 1e-7. The thinning by cost keeps 77,848, 4,069 of them M8 or more (largest M 8.30). |

## The rules

The knob names are those of the notebook (`rupture_builder.ipynb`), with its current values.

- **Shape.** A rupture is a single strand (no forks). It has at least `MIN_PER_FAULT` (2) subsections on each fault section, or all of a smaller one, and at least 2 in all. It switches fault only at a jump or a junction, as OpenSHA defines them, and never returns to a fault it has left.
- **Mapping tolerance.** Fault surfaces, subsection edges or traces closer than `MAPPING_TOL_KM` (150 m) are taken as continuous. Distances are exact closest approaches between OpenSHA's subsection surfaces or their traces (`exact_geometry.py`), not OpenSHA's 1 km grid, which reads up to ~0.7 km long.
- **No indirect paths.** No two non-consecutive faults of a rupture may touch. Nor may a rupture detour. On entering each fault, bestpair plans a crossing to each neighbouring fault. A landing on fault C is refused when a fault the rupture left earlier had a planned crossing to C shorter than the jumps actually taken from there to C. The direct route is one the builder itself would have allowed, so a detour is still allowed where the direct crossing fails the stress test. There is no parameter, and the rule applies under `bestpair` only.
- **Growth along a fault** is free: every end point is allowed.
- **Cumulative jump distance.** At most `TOTAL_JUMP_KM` (100 km; about 21 km in Milner et al., 2022). A jump's distance is the closest approach of the departing and landing subsections' surface traces in map view, and 0 within `MAPPING_TOL_KM`. That is how Biasi & Wesnousky and Rodriguez Padilla et al. measured the steps and gaps behind P (see The probability). For a dipping fault, it is more than OpenSHA's 3D distance between the surfaces. There is no separate limit on a single jump.
- **Candidate landings at a switch** (`JUMP_POINTS = 'upper_edge_ends'`, since 2026-12-20). Any subsection on another fault within the budget, on the traces, can qualify. The jump is measured from the departure point, the leading end of the last subsection's upper edge, to a landing point, one of the two ends of the landing subsection's upper edge. The rupture then runs along the landing subsection away from that end. Every section's upper depth is 0, so the upper edges are the fault traces. Each landing point is refused if any of these fail:
  - the jump vector is within `MAX_JUMP_PATH_DEG` (90°) of the pre-jump direction, so the rupture does not jump backwards;
  - the jump vector is within 90° of the post-jump direction, so the rupture does not land and double back;
  - the post-jump direction is within `MAX_TURN_DEG` (135°) of the pre-jump one.

  A landing subsection with both its landing points refused is not a candidate. The directions run along the upper edges. Where the two points are within `MAPPING_TOL_KM`, only the last test applies, because the vector's direction is then mapping noise. The rule before 2026-12-20 (`JUMP_POINTS = 'edge_midpoints'`) took the jump path between the edges' midpoints at mid-depth, held to `MAX_TURN_DEG` (135°).
- **Against the whole rupture so far.** The landing's direction of travel must be within `MAX_TURN_DEG` of every subsection's so far. Its Kagan angle (from strike, dip and rake) must be within `MAX_KAGAN_DEG` (90°) of every subsection's.
- **The stress test** (`'cff'`). The source is 1 m of slip on every subsection of the rupture so far (model 1), and the same without the last subsection (model 2). A switch right after a rupture's first subsection therefore fails.
  - ΔCFF = Δτ − μΔσ is computed on every 2 km patch of the landing subsection, at each μ from 0 to 1 (step 0.01). Δτ is the shear stress change in the landing's rake, and Δσ the normal stress change, positive in compression.
  - Each model's score is the median over the patches × frictions pooled. Every friction counts evenly (`FRICTION_TAPER_FROM = None`), or, with a taper, fully up to `FRICTION_TAPER_FROM` (0.8 where used) and then less, falling linearly to 0 at 1.
  - The switch passes if both scores are above `DCFF_MIN_MPA` (0 MPa). In words: more than about half the landing's patch and friction combinations are loaded, in both models.
  - The scores only choose the connections; P does not use them.
  - **The slip** (`STRESS_SLIP`, 2026-12-21). `'unit'` (the default): 1 m, as above. `'area'`: each model's sources slip by the average slip of a rupture of their area, D = 0.0746 √A m (A in km²), from NZSHM22's scaling M = log10 A + 4.2 with μ = 30 GPa, the export's. Model 1 slips by the rupture so far's, model 2 by its own (one subsection smaller). The areas are the export's, written to the run folder as `section_areas.csv`. `DCFF_MIN_MPA` and the ranking below are then in MPa of that slip, so a larger rupture loads its surroundings more, and farther. With a threshold above 0, a landing in a weakly loaded lobe (a jump across strike, say) needs a larger rupture behind it. At 0 the pass or fail is the same as with 1 m, and only the ranking across departure points changes.
- **One crossing per neighbouring fault** (`CONNECTION = 'bestpair'`). On entering a fault, for each neighbouring fault, only the departure and landing that pass the stress test with the highest model 1 score are kept. Under `STRESS_SLIP = 'area'` each departure point's score uses the slip of the rupture up to it, so later departures score with a larger slip. All crossings within reach are compared, whether or not they fit what is left of the rupture's budget; the budget then applies to the one chosen. The choice thus does not depend on how much of the budget a rupture has used, but it does depend on `TOTAL_JUMP_KM`.

### Stiffness
As OpenSHA's rupture builder computes it, except for the cap and the patches' orientation:
- 2 km × 2 km patches fill each subsection surface. An Okada (1992) half-space with λ = μ = 30 GPa. Each source slips in its own rake, and shear is resolved in the receiver's rake.
- **No patch-pair cap.** OpenSHA caps each patch-pair ΔCFF at the receiving patch's self-stiffness, to tame the stresses next to patch edges where surfaces meet. The medians here barely move with a few near-field pairs: on the 387k fault model, leaving the cap out changed no rupture. Without it, the stored stresses are raw sums, free of friction, so every friction of the sweep is exact.
- **Patches oriented to grid north.** OpenSHA projects every patch into one UTM zone (59) but orients each by its geographic strike, with no correction for grid convergence. This turned patches by up to ~6° in NZ, and the same pair of faults got stresses differing by tens of percent depending on where it lay. Each patch now gets its grid strike, and the spread is under 1% (`scripts/checks/principles.py`, part 2a). OpenSHA's own Coulomb filters likely carry the same error.
- **Patches dip along DipDir** (2026-12-21). OpenSHA gives each patch the strike of its trace, in the order of the trace's points, and dips it to that direction's right; only the patch centre follows `DipDir`. The fault model's traces run either way round (its `DipDir`, dips and rakes are the CFM's), so the patches of 1,142 dipping subsections in 292 fault sections were mirrored about their centres. Their stresses, given and received, were those of a fault dipping the other way (40–57% off on synthetic pairs). Stiff now turns such patches by 180°, keeping centre, size, dip and rake (the rake counts from `DipDir` − 90, the CFM's convention). Runs before this used the mirrored patches (stiffness cache `code-ad956c13`). OpenSHA's own Coulomb filters likely carry the same error.
- Only sources within 150 km (centroids) of the receiver are included. Those beyond move a score by at most ~0.007 MPa.

## Thinning

The build gives 10.4 million ruptures at the 100 km budget, with its paths cut at P 1e-8 (see Build's pruning). Most are near-copies of others (the same faults with a subsection more or less at an end), and most are improbable. The thinning keeps the ruptures whose probability no near-copy carries, by a probability P that Build computes in its walk (`ruptures_all_relp.bin`).

### The probability

`PROBABILITY = 'empirical'`: passing probabilities taken from observed ruptures, with no stress model. Every step of the walk passes with

q = exp(−w (1 − g) d/λ_SS − (1 − w) (1 − g) d/λ_DS − g d/λ_GAP − A/λ_BEND).

A step is each subsection boundary the rupture crosses, along a fault as well as between faults. The terms:
- **w** = cos²(rake) of the departing subsection, its strike-slip share. An oblique subsection blends the strike-slip and dip-slip rates.
- **d** is the jump distance in km on the fault traces: the closest approach of the departing and landing subsections' surface traces in map view, as the observations were measured (0 along a fault, and within `MAPPING_TOL_KM`). The candidates and the budget take the same distance.
- **g** is the jump's gap share: cos² of the angle between the departing direction of travel and the jump path (from the leading trace end to the landing's trailing one, in map view), 0 at 90° or more. A jump straight ahead, between faults end to end, is a gap (g = 1). One sideways or back, between overlapping faults, is a step (g = 0). A jump's gap share takes λ_GAP whatever the mechanism, and its step share λ_SS or λ_DS by the strike-slip share. There are no dip-slip gap data, so for dip-slip gaps λ_GAP is a choice, not a fit.
- **A** is the turn between consecutive subsections in degrees, whatever the mechanism. λ_BEND is fitted to strike-slip bends, so for dip-slip bends it is a choice, not a fit.
- **Bends within the mapping error** (`BEND_TOL`, from 2026-12-21; `None` in the benchmark, every turn charged). With `'mapping'`, a turn too small to tell from mapping error is not charged. A subsection's direction is its chord, and moving one end by `MAPPING_TOL_KM` (150 m) across it turns it by atan(0.15 km / L). So a turn between subsections with chords L1 and L2 passes free when A ≤ atan(0.15/L1) + atan(0.15/L2): about 2° for two of the median 8.8 km, and up to 18° for the shortest (0.93 km). Along a fault, that is when the shared end lies within 150 m of the straight line between the far ends, the same tolerance a gap gets. A larger turn is charged whole, as a jump of more than 150 m is. It applies at every subsection boundary, along a fault, at a junction or at a jump, and leaves the turn limits as they are. On the fault model, a third of the turns along faults are within it, holding 2.5% of their summed angle. That includes the 315 boundaries where the trace runs straight through both subsections, whose turns (at most 0.006°) are numerical only. Build takes the chords at mid-depth, each the trace's chord shifted down-dip, which frees the same turns as the traces would.

Mechanism changes are left to `MAX_KAGAN_DEG`, the total jump to `TOTAL_JUMP_KM`, and stopping to the inversion. A path's P is the product of its steps' q. A rupture's P is the highest over the paths by which Build reaches it. That path's exposures (X_SS = Σ w (1 − g) d, X_DS = Σ (1 − w) (1 − g) d, X_GAP = Σ g d, X_BEND = Σ A and X_BEND_SS = Σ w A) are written to `ruptures_all_pexp.bin`, so its P at any length scales follows from them.

**The length scales** (`scripts/calibration/empirical_posterior.py`). Each is fitted as q = exp(−x/λ) to features passed and stopped, in Biasi & Wesnousky's convention (each data set with its own offset). Its prior is the fit's Jeffreys prior (`LENGTH_SCALE_PRIOR = 'jeffreys'`, from 2026-12-21, the benchmark's): the square root of the Fisher information in κ = 1/λ of the features observed. At large λ it falls as κ^−½, where a prior flat in ln λ (`'log_uniform'`, used before) falls as κ^−1, so it thins the posteriors' upper tails, most where there are few stops. It lowers each length scale's mean q at every distance or turn, most at long ones: at 75 km, gaps ×0.36, dip-slip steps ×0.59 and strike-slip steps ×0.85. Small features are nearly all breached, and they lie near the mapping's resolution. So λ_SS and λ_GAP each take an even mix of two posteriors: one from features of 1 km or more, and one from all. λ_BEND takes the bends Biasi & Wesnousky analysed themselves, those of 5° or more.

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

`scripts/cost_cut.py`, the notebook's step 4 (`MAX_DROP_COST`, x = 1e-5).
- **Build's pruning (2026-12-21).** With `BUILD_PRUNE_P` (1e-8), Build neither writes nor extends a path once its P is at or below it (`-Dpfloor`). Each step only adds to a path's exposures, and P falls with each of them, so P only falls along a path. Every rupture above the floor is therefore built exactly as without the pruning, with the same P and exposures, since the walk of one path never depends on another's. Where a rupture's path with the least total jump was cut, the same path walked the other way is stored instead; the total jump is the same. The differential tests check this case by case against the same Build without pruning (7 cases). The pruning is there for memory: with Stiff's patches along DipDir, the 100 km build was heading for about 165 million ruptures, 1.9 times the 2026-12-20 benchmark's, past the 134 million that Build's table holds at `SEEN_LOG2` 28 (doubling it would need about 28 GB). In the 2026-12-20 benchmark (unpruned, with the mirrored patches), 71.3 of the 83.9 million ruptures (ΣP 0.047 of 5,111) were at or below 1e-8. In the benchmark, 4,959,183 paths were cut, and the build has 10.4 million ruptures (15.2 million with the prior flat in ln λ, run `..._1797817638`). It must be at most `BUILD_P_FLOOR` and every x; the notebook checks this before the build.
- **The build's P floor (2026-12-20).** Before the thinning, the ruptures with Build's P at or below `BUILD_P_FLOOR` (1e-7) are set aside (`scripts/floor_build.py`). This is exact for any x at or above the floor: h ≤ 1, and the thinning leaves out every rupture with P h ≤ x, so none set aside could be kept or stand in for one. It is there for memory: the thinning and the checkup need about 270 bytes per rupture they read, so the unpruned 100 km build's 83.9 million (the 2026-12-20 benchmark's; about 23 GB) did not fit on a 24 GB machine, while its 5.65 million above 1e-7 did. With Build's pruning, the benchmark's 10.4 million would fit (about 2.8 GB); the floor passes 4.07 million to the thinning. `build_floor.json` records the counts, `build_floor_index.npy` each kept rupture's index in the full build, and `build_full/` holds the full build if `KEEP_FULL_BUILD`. Build's P is a set's, the highest over the paths that build it, while the path it writes is the one with the least total jump, so a prefix of that path can be below the floor while the rupture is above it; the checkup's prefix closure looks such prefixes up in `build_full/`, or reports them as not looked for when the full build is not kept.
- **The jump-to-length penalty h(x).** First, each rupture's P is multiplied by h(x), and P means that product from then on: in the order, the floor and the costs. Build's P is unchanged. x = R / L, the rupture's total jump (on the traces, as the budget counts it) over its on-fault length (its subsections' summed lengths). P charges each km jumped but not how far a rupture jumps for its size, so without h a short rupture could reach a fault as far away as the budget allows. h is fitted to Biasi and Wesnousky's (2016) ruptures with a gap or step crossed (34 strike-slip, 22 dip-slip; `scripts/calibration/bw2016_events.csv`), x for them the gaps and steps crossed over the rupture length less its gaps. Per mechanism, a lognormal in x: h = min(1, 2 S(x)), S the fit's predictive exceedance (Student t, n − 1 degrees of freedom). So h is 1 up to their median ratio (strike-slip 0.049, dip-slip 0.18) and then falls: at x = 1, 0.015 (strike-slip) and 0.11 (dip-slip); at 6, 2.6e-4 and 2.6e-3. A rupture blends the two in logs by its strike-slip share, the mean cos²(rake) of its subsections. The fit is written to the run folder as `jump_to_length_fit.json` (`scripts/calibration/jump_to_length.py`). Rodriguez Padilla et al.'s (2024) ruptures are not used: their surface gaps on single continuous faults (Yushu, Denali) are not jumps between a fault model's faults.
- **The cost.** Two ruptures' similarity J is their area-weighted Jaccard similarity: the area of the subsections they share over the area of those either has. Areas are as for M. 1 − J is a distance (the Marczewski–Steinhaus metric). Leaving a rupture out, with another to stand for it, costs P × (1 − J): the probability it holds, times how far it moves. This is the deletion cost of scenario reduction (Dupačová et al., 2003).
- **The rule.** In order of P (with h), most probable first, a rupture is left out when a rupture already kept would stand for it at a cost of at most x. That is when J ≥ 1 − x/P: 0.8 at P = 5x, 0.9 at 10x and 0.99 at 100x. A rupture with P ≤ x is also left out, since whatever stands for it costs at most x. One knob thus sets both the edge and the floor, and every rupture left out costs at most x. A probable rupture's near-copies are left out only when very close to it; a rare one's are merged more widely.
- **Why greedy.** A rupture's fate depends only on the ruptures before it, which are at least as probable. So a family of near-copies always keeps its most probable member, and no rupture is left out for one that was itself left out.
- **The order.** Ties in P go by total jump R in cells of 212 m (√2 × `MAPPING_TOL_KM`), the lower first, then by a hash of the subsections. The kept set does not depend on the order in which the build wrote its ruptures.
- **Exact.** Any rupture within the edge of one of area A has an area within [t A, A / t], with t = 1 − x/P. It also holds at least one subsection of any subset of that rupture's with more than (1 − t) A between them (the prefix filter of an exact similarity join). The candidates found this way are checked exactly.
- **Its run.** On 7 threads, for the 100 km build's 4.07 million ruptures above the floor: 10 seconds at x = 1e-5 (12 at 1e-6, 9 at 1e-4), after 1 second for the floor. Memory is about 270 bytes per rupture read (about 1.1 GB).
- **Its checks.** The checkup refits h from B&W's ruptures and recomputes it for every rupture with its own code. It recomputes the order and every stand-in's J. For 200 kept ruptures, it brute-forces the largest J to any rupture kept before them.

**The benchmark**, `j100_c0_t135_k90_m2_e150_bestpair_pej_dc1e-05_1797831445`. It was built 2026-12-21 (commit `471403e`) at the 100 km budget, with the length scales' Jeffreys prior, Stiff's patches along DipDir (stiffness cache `code-0beacef2`), the jump tests at the upper edges' ends and Build's paths cut at P 1e-8, then floored and thinned at x = 1e-5. The same evening it replaced, as the user chose, the same run with the prior flat in ln λ (`j100_c0_t135_k90_m2_e150_bestpair_pe_dc1e-06_1797817638`, rethinned at 1e-5). x = 1e-5, in place of 1e-6, was the user's choice from earlier that evening: at 1e-6 the set still held very long jumps across strike, such as Central Wedge to Te Anau (96 km), which the stress test passes on unclamping that neither the friction taper nor a small threshold removes; at 1e-5 far fewer remain (see Long single jumps). P here is Build's P times h(x). The run does not keep the full build (`KEEP_FULL_BUILD` False).
- **Built.** 10,366,815 ruptures in 7 minutes, nearly all of it the walk (the whole notebook took 11), with Build's ΣP 4,961.3. 4,066,954 have P above the floor of 1e-7 (ΣP 4,961.1); with h, their ΣP is 4,735.7.
- **Kept.** 77,848 (1.91% of those above the floor), holding 99.76% of their ΣP.
- **Left out.** Above the floor, 3,835,397 with P ≤ 1e-5 (ΣP 1.65), and 153,709 with a more probable kept rupture within their edge (ΣP 9.80; median J to it 0.775). Below the floor, 6,299,861 (Build's ΣP 0.21). Those the pruning cut, each with P ≤ 1e-8, were never built.
- **Cost.** The summed cost of everything the thinning leaves out is 2.67, 0.056% of ΣP; with the ruptures below the floor, at most 2.88, besides those never built (in the 2026-12-20 benchmark, all those at or below 1e-8 summed to 0.047). This bounds the Kantorovich distance between the build (with h) and the kept set, in units of P × Jaccard distance.
- **By P:** every rupture with P > 1e-2 is kept (19,616), 97.0% from 1e-3 to 1e-2, 59.8% from 1e-4 to 1e-3 and 3.4% from 1e-5 to 1e-4.
- **By total jump:** 9,057 of the 9,091 with no jump are kept, and 18,138 of 23,336 up to 10 km. The median is 14.1 km. Per 5 km from 50 to 75 km, 103, 22, 21, 5 and 1 are kept; none has more than 75 km. 826 have more jump than fault, at most 2.58 times.
- **Long single jumps** (each as Build counts it, the traces' closest approach): 93 steps (gap share below 0.5, side by side) and 36 gaps over 50 km are kept, none over 75 km. At 1e-6, 1,774 steps and 3,160 gaps over 50 km, 79 and 39 over 75 km; at 1e-4, none over 50 km.
- **Long ruptures:** 4,069 are M8 or more. 103 are 500 km long or more, none 600 km. The longest, 575 km, and the largest (572 km) are both M 8.30.
- **Against the NZSHM22 387k set:** a few more at M5–6 (562 against 525), and more from M5.5 to M6.9 (at most 1.5 times per 0.1 bin, at M6.3–6.7) and at M7.2–7.4. It has fewer at M6.9–7.2 and from M7.4 on (4,069 against 218,884 at M8 or more). The largest kept magnitude is 8.30; the ruptures above the floor reach 8.46 and the 387k set 8.54.
- **Against the benchmark with the prior flat in ln λ** (`..._1797817638` at 1e-5; 89,772 kept). The Jeffreys prior lowers every P, and Build's rules do not depend on P but for the pruning, so this build is that one's less the ruptures that fall below the floors: every rupture above this one's P floor is above that one's (4.07 of its 6.29 million). 75,901 kept ruptures are in both, 1,947 only in this one and 13,871 only in that one. That one kept 4,944 at M8 or more (largest 8.31, the longest 577 km), with a median total jump of 16.2 km and 2 ruptures over 75 km of it; its single jumps over 50 km were 195 steps and 294 gaps, one of each over 75 km.
- **The comparisons** (`max_drop_cost_1e-06/` and `max_drop_cost_1e-04/`):
  - At 1e-6, 175,049 are kept: 14,024 of them M8 or more (largest 8.36), median total jump 23.8 km, 155 with more than 75 km, the longest 655 km. The cost is 0.74 (0.016%).
  - At 1e-4, 37,688 are kept: 1,022 of them M8 or more (largest 8.24), median total jump 8.0 km, none with more than 75 km, the longest 506 km. The cost is 9.72 (0.205%).

The figures show the benchmark (x = 1e-5) beside the thinnings at 1e-6 and 1e-4, against the 4.07 million ruptures above the floor.

![Ruptures per magnitude bin: the 100 km build's ruptures above the P floor, after the thinning by cost at MAX_DROP_COST 1e-6, 1e-5 and 1e-4, and the NZSHM22 387k set](figures/mfd_max_drop_costs.png)

![Ruptures per km of total jump: the 100 km build's ruptures above the P floor and after the thinning by cost at MAX_DROP_COST 1e-6, 1e-5 and 1e-4, and the fraction kept](figures/jump_hist_max_drop_costs.png)

## Running it

Open `rupture_builder.ipynb`, set the knobs in its first code cell, and run all cells. The steps:
1. Geometry, candidate pairs and exact contacts.
2. Stiffness, only for receivers not yet computed.
3. The build (`scripts/java/Build.java`; pruned at `BUILD_PRUNE_P`, from 2026-12-21): `ruptures_all.bin`, with each rupture's P (`ruptures_all_relp.bin`) and exposures (`ruptures_all_pexp.bin`). About 7 minutes at 100 km on 7 threads (10.4 million ruptures), nearly all of it the walk. Its table of the ruptures built starts at 2^`SEEN_LOG2` slots (28, from 2026-12-20), so that it does not double, holding both copies, near the end.
4. The thinning by cost (`scripts/cost_cut.py`; first the build's P floor, `BUILD_P_FLOOR`, `scripts/floor_build.py`; each P then times h(x), `JUMP_TO_LENGTH_PENALTY`): `ruptures.bin`, the final set. About a minute. Also, for comparison, at each of `COMPARE_DROP_COSTS` (1e-6 and 1e-4), in subfolders. Before the floor, the whole build is summarised by P for step 5's figure (`p_hist.npz`; about 25 seconds at 100 km).
5. The rupture list and summaries: ruptures per magnitude against the 387k set (`scripts/plot_mfd.py`) and per km of total jump (`scripts/plot_jump_hist.py`), each beside the thinnings at `COMPARE_DROP_COSTS`. Also the whole build by P, with what each of those thinnings keeps and leaves out and its cost (`scripts/plot_p_hist.py`), and by the cost of leaving each rupture out (`scripts/plot_cost_hist.py`; a kept rupture's is P (1 − J) to the most similar rupture kept before it, so each x leaves out exactly those that cost at most x; about 20 seconds at 100 km on 7 threads for x from 1e-6 to 1e-4, a minute more with 1e-7). And maps of the final set's extreme ruptures (`scripts/plot_rupture_maps.py`), each set from ruptures that share no fault: the six lowest P, with P split into its factors; the three largest gaps and three largest steps; and the three largest total jumps, then the six largest with no single jump over half the total. Each jump is drawn between the trace ends that Build's jump tests use, the departing subsection's leading end and the landing's trailing one, and labelled with its distance as Build counts it, the closest approach of the two traces.
6. The rupture set as OpenSHA files: `rupture_set.zip`, also unzipped as `rupture_set/`. It is laid out as an NZSHM22 rupture-set folder, the Gibbs sampler's `DATA_DIR`.
7. Optionally, OpenSHA's rupture-set report (`MAKE_REPORT`), compared with the 387k set (`REPORT_COMPARE`).
8. The checkup (`scripts/checks/checkup.py`). It checks every rupture's shape, re-derives the rules independently of Build at every switch of a sample, and checks the thinning. About 70 seconds at 100 km, after the floor.

Requirements:
- the NZSHM22 OpenSHA jar (`JAR`) and a Java JDK (20 here);
- Python with numpy, numba, pandas and matplotlib, and nbclient to run the notebook from a script;
- memory: Build runs with `-Xmx16g`, enough at 100 km with `SEEN_LOG2` 28 (its log's estimate of the peak, 13.8 GB, is an upper bound). The thinning and the checkup need about 270 bytes per rupture they read: 1.1 GB for the 4.07 million above the floor at 100 km. Without the floor, a build of more than about 80 million ruptures would not thin on a 24 GB machine;
- disk: about 0.6 GB for the 100 km run folder after the floor, the two COMPARE_DROP_COSTS subfolders included. The full build takes about 2 GB while Build runs (pruned at 1e-8; the unpruned 2026-12-20 benchmark's took 13 GB), and stays in `build_full/` with `KEEP_FULL_BUILD`.

**Caches.** Steps 1 and 2 are cached in `WORK_DIR/caches/` (`scripts/caches.py`), in folders named after hashes of the fault-sections file and of the code that makes them: `geometry_fs-<hash>_near<km>_code-<hash>` and `stiffness_fs-<hash>_r<km>_code-<hash>`. A stale cache is thus never read. Each folder's `cache.json` says what made it, and each run's `settings.json` names the two it used.

**Outputs.** Each run writes a new folder in `WORK_DIR`, named after its knobs and start time, e.g. `j100_c0_t135_k90_m2_e150_bestpair_pej_dc1e-05_1797...`. The parts, in order: the budget; the stress threshold, then `tp` and the friction taper's start if there is one and `sa` under `STRESS_SLIP = 'area'` (from 2026-12-21); the turn and Kagan limits; `MIN_PER_FAULT`; `MAPPING_TOL_KM` in metres; the connection; `pe`, the empirical P, `pej` with `LENGTH_SCALE_PRIOR = 'jeffreys'`, then `b` with `BEND_TOL = 'mapping'`; `dc`, `MAX_DROP_COST`. The folder contains:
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
- `max_drop_cost_1e-06/` and `max_drop_cost_1e-04/`: the thinning by cost at `COMPARE_DROP_COSTS`, each with its own `ruptures.bin`, `thinning.npz` and `thinning.log`, beside links to the build's files;
- `counts.png`, `mfd_max_drop_costs.png`, `jump_hist_max_drop_costs.png` and `examples.png`;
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
- **Curvature.** Biasi and Wesnousky (2017) divide the sum of absolute bends by the rupture's length. Strike-slip ruptures have a median of 0.5°/km and a 95th percentile of 1.5°/km; those with dip-slip faults, 1.6 and 5.6°/km. They measured between the longest straight sections that fit a rupture, so values measured on 5–7 km subsections will lean high. On the benchmark's kept set, with each rupture classed by its subsections' rakes and weighted by P (times h), Build's bend exposure per km is 0.24°/km at the median and 1.02 at the 95th percentile for strike-slip ruptures, and 0.46 and 1.82 for dip-slip ones. Both are straighter than theirs. Single-fault ruptures hold 76% of the kept set's P, so the comparison waits on the inversion's rates. The ruptures Build offers are less curved than theirs too (by count, over the 4,066,954 with P above 1e-7: strike-slip median 0.64°/km, dip-slip 1.10 and 95th percentile 2.01), as the fault model's traces are smoother than mapped surface ruptures.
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

Drawn by `python scripts/calibration/plot_p_geometry.py figures --prior jeffreys` from the posteriors in `scripts/calibration/empirical_posterior.py`, with the benchmark's Jeffreys prior. Without `--prior` it draws them with the prior flat in ln λ, used before 2026-12-21: [p_geometry.png](figures/p_geometry.png) and [p_curves.png](figures/p_curves.png). Re-run it when the data or the model change.

**What each geometry is charged.** Nine situations in map view. Each shows its step's q, its mean P over the posteriors with the 90% range, and the data behind its length scale. The distances and angles are examples.

![Map-view sketches of nine fault geometries (gap, step-over, offset jump, bend, junction, dip-slip step, oblique fault, change of mechanism, a whole rupture), each with its passing probability and the data it comes from](figures/p_geometry_jeffreys.png)

**Each length scale's curve.** The passing probability q against distance or turn: the mean over the posterior, its 90% band, and the features fitted (passed above, stopped below; where a posterior is a 50/50 mix, its halves dashed and dotted). The other two panels show the mean P on a log scale, for long jumps and for many bends.

![The passing curves for strike-slip steps, strike-slip gaps, dip-slip steps and bends, each with its 90% band and the features it was fitted to, and the long tails on a log scale](figures/p_curves_jeffreys.png)

**The jump-to-length penalty.** h(x) against the ratio of total jump to on-fault length, for strike-slip and dip-slip ruptures, with the Biasi and Wesnousky ruptures it is fitted to (each at twice the share of their class with that ratio or more, capped at 1, as h is). Drawn by `python scripts/calibration/plot_jump_to_length.py figures`.

![The jump-to-length penalty h(x) for strike-slip and dip-slip ruptures against the ratio of total jump to on-fault length, with Biasi and Wesnousky's ruptures](figures/jump_to_length_h.png)
