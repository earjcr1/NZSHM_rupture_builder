# Stress-and-turns multifault rupture set generator

This workflow builds a rupture set (every multifault rupture an earthquake rate model may use) from an OpenSHA fault model's subsections, in one pass. A rupture may continue from one fault to another where the stress change from the rupture so far favours slip on the next fault, and where its path does not turn too sharply. The set is then thinned by jump weight: each rupture weighs exp(−R / 3 km), R its total jump distance, and the ruptures of shortest total jump are kept, as many as the set's summed weight. The output is an NZSHM22-style rupture-set folder, which the Gibbs sampler of rupture rates (`NZSHM_IFM_Gibbs`) reads as its `DATA_DIR`.

## Predecessors, and why this method

A fault-system inversion, as in UCERF3 (Field et al., 2014; Page et al., 2014) and the 2022 New Zealand National Seismic Hazard Model (NZSHM22; Gerstenberger et al., 2022, 2024), gives each rupture in a rupture set an annual rate. The rupture set comes first: it decides which multifault ruptures can have a rate at all.
- **UCERF3** (Milner et al., 2013) built its set with binary plausibility filters: jumps of at most 5 km, azimuth changes of at most 60° at a jump and 560° in total, a cumulative rake change of at most 180°, and a Coulomb filter at each jump. Faults connected only at their closest pair of subsections, fixed in advance.
- **Milner et al. (2022)**, whose rules NZSHM22 adopted, replaced the azimuth rules with Coulomb measures (a favourability ratio, a relative Coulomb probability against alternative branches, and the fraction of positive interactions), allowed jumps of up to 15 km, and capped the cumulative jump distance (about 21 km). Connections between faults are still chosen before ruptures are built, one per pair of faults.

Stress-and-turns differs in three ways:
- **No connection points fixed in advance.** At each switch, the crossing to each neighbouring fault is the one the stress favours most, given the rupture built so far. The same two faults may connect at different points in different ruptures.
- **One stress test, on the whole rupture so far.** The landing subsection must be loaded by the entire rupture up to the switch, not only by its nearest subsection. A second, shorter model, without the last subsection, removes jumps that only work right at the tip. The test pools every patch of the landing subsection and every friction value from 0 to 1, so no single friction coefficient has to be chosen.
- **Turns as geometry, mechanism as the Kagan angle.** Each switch is bounded by turn limits on the rupture's path and by the Kagan angle (the rotation between double couples) against every subsection so far. Azimuth sums are not used: they grow with mapping detail.

## The rules

These are the rules as of 2026-12-11. The knob names are those of the notebook (`rupture_builder.ipynb`); the runs so far use a 50 or 70 km total jump budget, `WIDTH_RULE` `'single'` or `None`, and the `'cff_01'` stress test at a 0 MPa threshold.

- **Shape.** A rupture is a single strand (no forks), with at least `MIN_PER_FAULT` (2) subsections on each fault section (parent). It switches fault only at a jump or a junction, as defined in OpenSHA, and never returns to a fault it has left.
- **Mapping tolerance.** Two fault surfaces, or two subsection edges, closer than `MAPPING_TOL_KM` (150 m) are taken as continuous: the gap is mapping error. Distances are exact closest approaches between OpenSHA's subsection surfaces (`exact_geometry.py`), not OpenSHA's 1 km grid, which reads up to ~0.7 km long. The one tolerance serves both of the next two rules.
- **No indirect paths.** No two non-consecutive faults of a rupture may touch (closer than `MAPPING_TOL_KM`). A rupture may not leave a fault and later land on one touching it, when it could have continued directly.
- **Growth along a fault** is free: every end point is allowed.
- **Cumulative jump distance.** The sum of a rupture's jump distances is at most `TOTAL_JUMP_KM` (50 km since 2026-12-10; 21 km before, after Milner et al., 2022). A jump distance is OpenSHA's 3D distance between the departing and landing subsections' surfaces. There is no separate limit on a single jump: it can use the whole budget. A jump at a junction counts 0: there the departing subsection's leading edge is within `MAPPING_TOL_KM` of the landing subsection's trailing edge, so the gap is mapping noise.
- **The width rule** (`WIDTH_RULE`, 2026-12-11), from each subsection's down-dip width, (LowDepth − UpDepth)/sin(dip), as OpenSHA computes it. Widths on this fault model run from 3.6 to 40.1 km (median 21 km) and are the same along each fault. It replaces the length rule of 2026-12-08 to 12-10 (total jump at most the on-fault length), which grew with rupture length; in nature the total step-over distance does not (Biasi & Wesnousky 2016: summed steps up to ~16 km whatever the length).
  - `'total'` (Build's default when a widths file is given without a mode; no free parameter): after the walk, a rupture is removed when its total jump distance (its smallest, over the paths that build it) exceeds its own length-weighted mean width, its area over its length. A property of the complete rupture, so the set need not be prefix-closed: a rupture can pass while a shorter part of it, narrower on average, does not. No rupture can pass with a total jump past the widest subsection, so Build caps the walk there (40.1 km), and a `TOTAL_JUMP_KM` above that no longer changes the set. Applied after the fact to the 50 km `'cff_01'` set, it kept about 35k of the 360k ruptures the Jaccard thinning (retired 2026-12-11) kept (19k at M ≥ 7.5), and the ruptures with total jump up to 50 km numbered 1.01 times those up to 30 km (5.3 times without it).
  - `'single'`: during the walk, a jump that adds distance may be no longer than the width of the subsection it departs from (a junction is not checked), applied like the budget to the crossing bestpair chose; `TOTAL_JUMP_KM` bounds the total. Applied after the fact to the same set, this removes the longest single jumps (median largest jump 19.9 → 15.8 km) but leaves the budget in control: the ruptures with total jump up to 50 km numbered 3.6 times those up to 30 km, since the growth comes from adding up many moderate jumps.
  - `None` (2026-12-11): no width rule; only `TOTAL_JUMP_KM` bounds jump distances, each jump and the total, before the thinning. The set is then larger than under `'single'` at the same budget, by the ruptures with a jump longer than the width of the subsection it leaves.
  - Build's arguments 26-27 are the widths file (widths and trace lengths, written to the run folder as `section_widths.csv`) and the mode. Run folders are named `j<TOTAL_JUMP_KM>w_` under `'total'`, `j<TOTAL_JUMP_KM>ws_` under `'single'` and `j<TOTAL_JUMP_KM>wn_` under `None`; under `None`, Build's argument 26 is `none` and no `section_widths.csv` is written.
- **Candidate landings at a fault switch.** Any subsection on another fault within the reach, `DIST_KM` (100 km, fixed since 2026-12-10; before, the rupture's remaining jump budget), entered in either direction along its fault, if:
  - the jump path turns less than `MAX_TURN_DEG` (135°) from the pre-jump direction. The jump path runs from the last subsection's leading-edge midpoint to the landing subsection's trailing-edge midpoint, both at mid-depth. The pre-jump direction is the last subsection's along-strike vector, oriented in the direction of travel;
  - the jump path is within 90° of the post-jump direction (no pivot: the rupture does not land and then double back);
  - the post-jump direction turns less than `MAX_TURN_DEG` from the pre-jump direction. The post-jump direction is the landing subsection's along-strike vector, oriented the way the rupture continues.

  The two jump-path tests are skipped at a junction, where the path's direction is mapping noise. The post-jump direction test still applies.
- **Checked against the whole rupture so far.** The landing subsection's propagation direction must be within `MAX_TURN_DEG` of every subsection's so far, each in its own direction of travel. Its Kagan angle (from strike, dip and rake) must be within `MAX_KAGAN_DEG` (90°) of every subsection's so far.
- **The stress test at each switch** (`'cff_01'`, hardwired in the notebook since 2026-12-11). The source is 1 m of slip on every subsection of the rupture so far (model 1), and the same without the last subsection (model 2). A switch right after a rupture's first subsection therefore fails, because model 2 has no source.
  - ΔCFF = Δτ − μΔσ (Δτ the shear stress change in the landing subsection's rake, Δσ the normal stress change, clamping positive) on every 2 km patch of the landing subsection. At each friction μ from 0 to 1.0 (step 0.01), take the median over the patches in each model; the score is the best over μ of the smaller of the two models' medians.
  - The switch passes if the score is above `DCFF_MIN_MPA` (strictly, since 2026-12-11; at 0 MPa no set on the three test regions changed). At 0 MPa: at some single friction in 0–1, the median over the landing's patches is positive (more than about half of them loaded) in both models. The same friction must serve both models, so a switch cannot pass on shear with the last subsection and on unclamping without it. An effective friction above 1 is implausible at fault scale. There is no taper.
  - Build and the checks keep three other tests, retired from the notebook on 2026-12-11 (described in `Build.java`'s header): `'cff'` (the median pooled over patches × friction), `'shear_or_unclamping'` (the larger of the median shear and the median unclamping) and `'cff_01_C'` (`'cff_01'` with each model's sources slipping by its average slip instead of 1 m).
  - **The receiver** (`LANDING_RECEIVER`, no longer a notebook knob since 2026-12-10: always `'subsection'`). `'subsection'`: the landing subsection alone. `'minimum'` (2026-12-08; still in Build and the checks): the landing fault's first `MIN_PER_FAULT` subsections in the direction of travel (fewer where the fault ends), their patches pooled into one median, as if one receiver. Those are the subsections the rupture must break on that fault anyway. A landing's score then depends on which way the rupture continues: `'bestpair'` ranks a landing by its better passing direction and keeps only the directions that pass. On the 387k model (`TOTAL_JUMP_KM` 21, cff with a 0 MPa threshold, `MAX_KAGAN_DEG` 90), `'minimum'` closes the gap at Alpine subsection 40 (from 0.06× to 0.9× its neighbours' ruptures). It also nearly doubles the set (266k → 490k), mostly in long ruptures: it favours end-to-end crossings at junctions, which cost nothing toward `TOTAL_JUMP_KM`.
- **One crossing per neighbouring fault, chosen by stress** (`CONNECTION = 'bestpair'`). On entering a fault, only one departure point and landing are kept for each neighbouring fault: those with the highest score, the lower of the two models' scores. Every departure point ahead and every candidate landing within the reach are considered, whether or not the jump fits the rupture's remaining jump budget; the budget then applies to the crossing chosen (Build's `-Dselectall=true`, hardwired in the notebook since 2026-12-10). The choice therefore does not depend on `TOTAL_JUMP_KM`, and a larger budget keeps every rupture of a smaller one. A fault whose best crossing is beyond the budget gets no crossing, rather than its best one within the budget. Where faults connect emerges from the stress, rupture by rupture. Alternatives for comparison: `'closest'`, `'beststress'` and `'all'`.

### Stiffness
As OpenSHA's rupture builder computes it, except for the cap:
- 2 km × 2 km patches filling each subsection surface (FILL_OVERLAP).
- Okada (1992) half-space with λ = μ = 30 GPa (Poisson's ratio 0.25).
- Each source slips in its own rake; shear is resolved in the receiver's rake; σ is positive in compression.
- Stored as raw sums: each receiving patch's shear and normal stress change from 1 m of slip on every patch of the source subsection. ΔCFF = Δτ − μ Δσ follows exactly at any friction (step 0.01).
- **No patch-pair cap** (since 2026-12-08). OpenSHA caps each patch-to-patch ΔCFF at ±1× the receiving patch's self-stiffness, at each friction value, to tame the singular stresses next to uniform-slip patch edges where surfaces meet. Here the scores are medians over patches, which a few near-field patch pairs barely move. On the 387k fault model, leaving the cap out changed no rupture under either stress test, at thresholds of 0 and 0.1 MPa, though it moved some scores by up to 0.25 MPa. Without it, the stored stresses are free of friction, so each friction of the sweep is computed exactly.
- Only sources within `SOURCE_RADIUS_KM` (150 km, centroids) of the receiver are included. Sources beyond it move a score by at most ~0.007 MPa (`scripts/checks/audit.py`).

## Thinning

At a 50 km budget the build gives millions of ruptures (5.9 million with `WIDTH_RULE` `'single'`, 39 million at 70 km), almost all with long total jumps. The thinning (`scripts/thinning.py`, 2026-12-11) keeps the ruptures of shortest total jump, as many as the set's summed jump weight. It replaced the Jaccard thinning of 2026-12-10 to 12-11, which cut near-duplicate ruptures (area-weighted Jaccard similarity above 0.794) to one each, lowest total jump first, and kept 360k of the 10.5M ruptures of a 50 km length-rule set.
- **Weight.** Each rupture's total jump R (as Build counts it: a junction jump 0) gives it P = exp(−R / r0), r0 = 3 km (Milner et al., 2022; the same e^(−d/3 km) that NSHM23 applies to rates through jumps, Shaw and Dieterich, 2007). `thinning.py --r0` changes r0.
- **Count.** N = round(ΣP) over the whole set.
- **Cut.** The ruptures sorted by P, highest first (R lowest first): the first N are kept, and any others whose P equals the N-th's (the same R, to the metre). The kept set is every rupture with R ≤ R_cut, the N-th smallest R, so it does not depend on the order in which the build wrote its ruptures. Single-fault ruptures (R = 0, P = 1) are always kept, since N is at least their number.
- **Properties.** No free parameter besides r0. A rupture of long total jump adds only exp(−R / r0) to N, so the kept set hardly changes with `TOTAL_JUMP_KM` once the budget is well past R_cut: from 50 to 70 km under `'single'`, 33 million more ruptures added 0.13 to ΣP. The thinning does not group near-copies: two kept ruptures can differ by a subsection.

With `'cff_01'`, 0 MPa and `WIDTH_RULE` `'single'`, the 50 km set (run `j50ws_c01_0_t135_k90_m2_e150_bestpair_1796960726`, 5,930,516 ruptures) and the 70 km set (`j70ws_…_1796966898`, 38,895,071) give the same cut and the same kept ruptures: ΣP = 23,665.2 and 23,665.3, N = 23,665, R_cut = 3.626 km, 65 ruptures at R_cut, 23,675 kept (10,835 of them with R = 0). Since R_cut is about the narrowest subsection's down-dip width (3.603 km), `'single'` blocks almost no jump of a kept rupture: a set built with `WIDTH_RULE` `None` should keep nearly the same ruptures, with N a little larger.

In effect the thinning is a cut at a total jump of about 3.6 km. Against the NZSHM22 387k set, the kept set matches up to about M6.4 and falls further below from M6.5 up: about 1,000-1,700 ruptures per 0.1 bin from M6.7 to M7.9 (1/10 of the 387k set's at M7.5-8.0), and none above M8.3.

![Ruptures per magnitude bin: the 50 km 'single' cff_01 set thinned by jump weight, against the NZSHM22 387k set](figures/mfd_j50ws_thinned.png)

## Running it

Open `rupture_builder.ipynb`, set the knobs in its first code cell, and run all cells. The notebook steps:
1. Geometry, candidate pairs and exact contacts.
2. Stiffness (only for receivers not yet computed).
3. The build (`scripts/java/Build.java`): `ruptures_all.bin`. With `'cff_01'` and `'single'`: about 5 minutes at 50 km (5.9 million ruptures), 28 minutes at 70 km (39 million).
4. The thinning (`scripts/thinning.py`): `ruptures.bin`. 6 s at 50 km, 38 s at 70 km (`'single'`); memory about the size of `ruptures_all.bin` plus 40 bytes per rupture.
5. The rupture list and summaries, including ruptures per magnitude against the NZSHM22 387k set (`scripts/plot_mfd.py`).
6. The rupture set as OpenSHA files: `rupture_set.zip`, also unzipped in `rupture_set/`, laid out as an NZSHM22 rupture-set folder. That folder is the Gibbs sampler's `DATA_DIR`.
7. Optionally, OpenSHA's rupture-set report (`MAKE_REPORT`), compared with the NZSHM22 387k set (`REPORT_COMPARE`).
8. The checkup (`scripts/checks/checkup.py`): every rupture's shape, the rules re-derived independently of Build at every switch of a sample, and the thinning (`checkup_report.txt`). About 14 minutes at 50 km (`'single'`).

Requirements:
- the NZSHM22 OpenSHA jar (`JAR`) and a Java JDK (20 used here);
- Python with numpy, numba, pandas and matplotlib;
- memory: Build runs with `-Xmx16g`; `ruptures_all.bin` takes about 107 bytes per rupture (0.54 GB at 50 km `'single'`, 4.2 GB at 70 km), and the thinning needs that plus 40 bytes per rupture, so on a 24 GB machine a build of more than about 120-150 million ruptures will not thin;
- disk: the run folder is 0.8 GB at 50 km `'single'`, 5.5 GB at 70 km.

**Caches.** Steps 1 and 2 are cached in labeled folders in `WORK_DIR/caches/`, each named after what shapes it (`scripts/caches.py`):
- `geometry_fs-<fault sections>_near<km>_code-<code>`;
- `stiffness_fs-<fault sections>_r<SOURCE_RADIUS_KM>_code-<code>`.

`<fault sections>` and `<code>` are hashes of the fault-sections file and of the code that makes the cache (comments aside). Any change to them gives a new folder, so the knobs can change without redoing the caches, and a stale cache is never read. Each folder's `cache.json` says what made it, and each run's `settings.json` names the two caches it used.

**Outputs.** Each run writes into a new folder in `WORK_DIR`, named after its knobs and start time (e.g. `j50ws_c01_0_t135_k90_m2_e150_bestpair_1796960726`; after the budget `w` for the width rule 'total', `ws` for 'single', `wn` for none; `c01_` for the cff_01 test, followed by the threshold). It contains:
- `settings.json` (knobs, fixed rules, run settings, git commit), `build.log` and, under `'total'` or `'single'`, `section_widths.csv` (the width rule's down-dip widths);
- `ruptures_all.bin`, the build's set, each rupture's subsections in order of travel (per rupture: its length, then its subsections; big-endian int16);
- from the thinning: `ruptures.bin` (the kept ruptures, in the same format and order) and `ruptures.csv`; `thinning.npz` (`kept`: the kept ruptures' rows in `ruptures_all.bin`; `r0_km`, `P_sum`, `N`, `R_cut_m`); `scalars_all.npz` (per rupture of `ruptures_all.bin`: total jump `R_m` in metres, `M`, on-fault length, faults); `thinning.log`;
- `counts.png`, `mfd.png`, `jump_hist.png` (ruptures per 1 km of total jump, before and after thinning, and the fraction kept; `scripts/plot_jump_hist.py`) and `examples.png`;
- `rupture_set.zip` and `rupture_set/`, with `export.log`;
- with `MAKE_REPORT`: `report.log` and `report/` (open `report/index.html`), and for a large set `rupture_set_sample.zip` and `scalars.log`;
- `checkup_report.txt`.

## Code and checks

- **Code.**
  - Java sources in `scripts/java/` (compiled to `scripts/classes/`), run against the NZSHM22 OpenSHA jar.
  - Python helpers in `scripts/` (`exact_geometry.py`, `kagan_pairs.py`, `section_areas.py`, `thinning.py`, `plot_mfd.py`, `plot_examples.py`).
  - Set aside (2026-12-08), not in the notebook: `Build.java` can replace the total jump distance with a floor on the
    product of stress-based jump probabilities, P = min(1, slip so far × stress kick / 3 MPa) per jump, a junction P = 1
    (Build's arguments 20-24: `stress`, P_MIN, the stress drop, a section-areas file from `scripts/section_areas.py`, and
    `coulomb` or `stress_test` for the score). Without those arguments Build applies the total jump distance as before.
    The differential and mutation tests cover it.
  - Speed-ups in `Build.java` (2026-12-10), on by default and exact (the same ruptures and counts; each can be switched off
    with a `-D` flag for comparison): `fastc01` for `'cff_01'` (the
    patches above the threshold counted at every friction in one pass, so a median is needed only at a tie or for a
    landing that could become bestpair's best); `cachesums` (each landing's source sums kept and extended one
    subsection at a time, in the same order of addition); and `fastsign`, `lazybest`, `fastmedian` for the retired `'cff'`. Together about 8 times faster on the 50 km `'cff_01'` build.
- **Checks** in `scripts/checks/`; `CHECKS.md` says what each does and when to run it:
  - the checkup, after every build;
  - the differential tests against an independent reference builder in plain Python (selectall and cff_01 included since 2026-12-10, the width rule since 2026-12-11);
  - mutation tests, which check that a deliberately broken Build fails a differential case;
  - an audit of the approximations (far sources) and of consistency;
  - `the_works.py`, which runs them all.

## Against published observations

On the 21 km benchmark set (265,688 ruptures, `TOTAL_JUMP_KM` 21, `STRESS_TEST` cff (the pooled test, since retired), `DCFF_MIN_MPA` 0, `MAX_KAGAN_DEG` 90, no thinning), compared with the published numbers (2026-12-08); not yet redone for the 50 km thinned set. A rupture set lists what is possible, not how often it happens: these are not event frequencies until an inversion assigns rates.

**Jumps.**
- The set's median jump is 1.3 km, and 41% of switches are at contacts.
- Of all switches, 29% are over 5 km and 11% over 10 km. Among strike-slip to strike-slip switches, 19% are over 6 km.
- Biasi and Wesnousky (2016) found strike-slip ruptures crossing steps of at most ~5 km, with none crossing 6 km. Dip-slip ruptures crossed up to ~12 km.
- The 21 km total matches Milner et al.'s (2022) cumulative jump filter (20.7 km). Single jumps may be longer than NZSHM22's 15 km.

**Turns at switches.**
- The set's median turn at a switch is 13°. Of all switches, 19.5% turn more than 28°, 4.2% more than 47°, and 0.3% more than 90°.
- Biasi and Wesnousky (2017): 95% of strike-slip ruptures' largest interior bends are below 28°, and dip-slip bends reach ~50°.
- Rodriguez Padilla et al. (2024): the largest breached bends are 47° (single) and 42° (double).
- So the 135° limit is a backstop. Between 28° and 90° the stress test decides, as Milner et al. (2022) argue it should when the faults' rakes differ. Kaikōura 2016 (77° between Hundalee and Jordan in this fault model) shows that such connections occur.

**Curvature** (the sum of absolute bends divided by length).
- Strike-slip multifault ruptures: median 0.68°/km, 95th percentile 1.58°/km, against Biasi and Wesnousky's (2017) 0.5 and 1.5°/km.
- Ruptures with dip-slip faults: 1.1 and 2.2°/km, against their 1.6 and 5.6°/km.

**Mechanisms and rake.**
- 87% of switches connect like mechanisms. Biasi and Wesnousky (2017) found only 2 of 42 strike-slip ruptures continuing onto reverse faults; in this set, 30% of multifault ruptures with strike-slip faults also contain reverse ones (as Kaikōura and Darfield did).
- Only 0.01% of ruptures exceed NZSHM22's cumulative rake change limit of 360°: the Kagan limit does that job.

**What a rate model should add.**
- Simulated catalogues show little link between Coulomb compatibility and the rate at which ruptures pass through a jump, once jump distance is accounted for (Milner and Field, 2024).
- NSHM23 therefore limits rates through jumps in the inversion, with F = e^(−d/3 km) (Shaw and Dieterich, 2007), rather than removing more ruptures from the set.
- The thinning keeps as many ruptures as their summed e^(−R/3 km) weight, the shortest total jumps first (see Thinning).
- Biasi and Wesnousky's (2021) passing probabilities (step × bend) for this set's switches have a median of 0.36, and 28% are below 0.05. A rate model using this set should consider a comparable penalty on jumps.

## References

- Biasi, G. P., and S. G. Wesnousky (2016). Steps and gaps in ground ruptures: empirical bounds on rupture propagation. *BSSA* 106(3).
- Biasi, G. P., and S. G. Wesnousky (2017). Bends and ends of surface ruptures. *BSSA* 107(6).
- Biasi, G. P., and S. G. Wesnousky (2021). Rupture passing probabilities at fault bends and steps, with application to rupture length probabilities for earthquake early warning. *BSSA* 111(4).
- Field, E. H., et al. (2014). Uniform California Earthquake Rupture Forecast, Version 3 (UCERF3): the time-independent model. *BSSA* 104(3).
- Gerstenberger, M. C., et al. (2022). The seismicity rate model for the 2022 New Zealand National Seismic Hazard Model. GNS Science Report 2022/47.
- Gerstenberger, M. C., et al. (2024). The seismicity rate model for the 2022 Aotearoa New Zealand National Seismic Hazard Model. *BSSA* 114(1).
- Milner, K. R., et al. (2013). Appendix T: Defining the inversion rupture set via plausibility filters. USGS Open-File Report 2013-1165.
- Milner, K. R., B. E. Shaw, and E. H. Field (2022). Enumerating plausible multifault ruptures in complex fault systems with physical constraints. *BSSA* 112(4).
- Milner, K. R., and E. H. Field (2024). A comprehensive fault-system inversion approach: methods and application to NSHM23. *BSSA* 114(1).
- Okada, Y. (1992). Internal deformation due to shear and tensile faults in a half-space. *BSSA* 82(2).
- Page, M. T., E. H. Field, K. R. Milner, and P. M. Powers (2014). The UCERF3 grand inversion: solving for the long-term rate of ruptures in a fault system. *BSSA* 104(3).
- Rodriguez Padilla, A. M., M. E. Oskin, E. E. Brodsky, K. Dascher-Cousineau, V. Herrera, and S. White (2024). The influence of fault geometrical complexity on surface rupture length. *GRL* 51, e2024GL109957.
- Shaw, B. E., and J. H. Dieterich (2007). Probabilities for jumping fault segment stepovers. *GRL* 34.
