# Earthquake rupture set generator for Aotearoa New Zealand

This workflow builds a rupture set (every multifault rupture an earthquake rate model may use) from an OpenSHA fault model's subsections, in one pass. A rupture may continue from one fault to another where the stress change from the rupture so far favours slip on the next fault, and where its path does not turn too sharply. The set is then thinned by jump weight: each rupture weighs exp(−R / 3 km), R its total jump distance, and the ruptures of shortest total jump are kept, as many as the set's summed weight. The output is an NZSHM22-style rupture-set folder, which the Gibbs sampler of rupture rates (`NZSHM_IFM_Gibbs`) reads as its `DATA_DIR`.

## Predecessors, and why this method

A fault-system inversion, as in UCERF3 (Field et al., 2014; Page et al., 2014) and the 2022 New Zealand National Seismic Hazard Model (NZSHM22; Gerstenberger et al., 2022, 2024), gives each rupture in a rupture set an annual rate. The rupture set comes first: it decides which multifault ruptures can have a rate at all.
- **UCERF3** built its set with binary plausibility filters: jumps of at most 5 km, azimuth changes of at most 60° at a jump and 560° in total, a cumulative rake change of at most 180°, and a Coulomb filter at each jump. Faults connected only at their closest pair of subsections, fixed in advance.
- **Milner et al. (2022)**, whose workflow NZSHM22 adopted, replaced the azimuth rules with Coulomb measures (a favourability ratio, a relative Coulomb probability against alternative branches, and the fraction of positive interactions), allowed jumps of up to 15 km, and capped the cumulative jump distance (about 21 km). Connections between faults are chosen before ruptures are built, one per pair of faults.

The workflow here is a variant of the Milner et al. (2022) OpenSHA approach, differing in three main ways:
- **No connection points fixed in advance.** At each switch, the crossing to each neighbouring fault is the one the stress favours most, given the rupture built so far. The same two faults may connect at different points in different ruptures.
- **One stress test, on the whole rupture so far.** The landing subsection must be loaded by the entire rupture up to the switch, not only by its nearest subsection. A second, shorter model, without the last subsection, removes jumps that only work right at the tip. The test pools every patch of the landing subsection and every friction value from 0 to 1, so no single friction coefficient has to be chosen.
- **Turns as geometry, mechanism as the Kagan angle.** Each switch is bounded by turn limits on the rupture's path and by the Kagan angle (the rotation between double couples) against every subsection so far. Azimuth sums are not used: they grow with mapping detail.

### Against OpenSHA's settings for the NZSHM22 387k set

As of 2026-12-14, with the notebook's current settings. The 387k set's zip does not record its builder settings. Those below come from nzshm-runzi's `coulomb_rupture_sets_full.json`, which sets a 15 km maximum jump, a 5 km adaptive distance, thinning factor 0, at least 2 subsections per fault section and per rupture, and the fault model (CFM 1.0A without the TVZ faults, depths scaled). It was last edited 90 minutes before the set was created. Everything it does not set is the default of `NZSHM22_CoulombRuptureSetBuilder` in nzshm-opensha `b2754a2`, the jar used here.

The same in both: the fault model (`fault_sections.geojson` is byte-identical to the 387k zip's), 2 km stiffness patches, at least 2 subsections per fault section, single-strand ruptures without splays, and jumps and junctions as OpenSHA defines them.

| | This builder | OpenSHA, as used for the 387k set |
|---|---|---|
| Where faults connect | `bestpair`: on entering a fault, for each neighbouring fault, the departure and landing with the highest model 1 ΔCFF among those that pass, given the rupture so far and its direction. The same two faults can connect at different points in different ruptures, and the starting point affects which ruptures exist. | One connection per pair of fault sections, fixed for the whole model before any rupture is built: the pair that passes the connection filters as a two-fault rupture, then the best by ΔCFF within 2 km of the closest passing one (more crossings allowed within 5 km). The same crossing whatever the rupture so far or its direction. |
| Reach of a single jump | Candidate landings within the jump budget, `TOTAL_JUMP_KM` (70 km; since 2026-12-14, before which the reach was a separate 100 km); a jump is limited only by the total. | 15 km. Jumps over 5 km only from subsections with no shorter connection (adaptive strategy). |
| Total jump | At most `TOTAL_JUMP_KM` (70 km). | ∏ exp(−R / 3 km) ≥ 0.001 over the jumps, about 20.7 km in total. |
| Stress at a switch | The median ΔCFF pooled over the landing subsection's patches × friction 0–1 (step 0.01), from 1 m of slip on the rupture so far (model 1) and without its last subsection (model 2): both above `DCFF_MIN_MPA` (0 MPa). | No single test; see the path filters. |
| Stress quantity | Medians over patches and a range of friction. No patch-pair cap. Sources beyond 150 km left out. | ΔCFF at one friction (μ = 0.5), summed over every patch pair. Each patch pair capped at 1× the receiving patch's self-stiffness. |
| Coulomb path filters | None. The relative Coulomb probability weights the thinning instead (see Thinning). | For at least one starting fault, both: relative Coulomb probability ≥ 0.01, at every added subsection, with each alternative jump landing on the most favourable subsection of its fault within 15 km; and the Coulomb favourability ratio ≥ 0.5 (N = 2), at each added subsection the total ΔCFF divided by the absolute sum of the two largest source interactions, multiplied along the path. |
| Net rupture Coulomb | None. | More than 75% of subsection-pair interactions in the whole rupture positive. |
| Slip rates | Not used. | Relative slip-rate probability ≥ 0.05. |
| Direction and mechanism | Turn at most `MAX_TURN_DEG` (135°) at each switch and Kagan angle at most `MAX_KAGAN_DEG` (90°), both against every subsection so far. | Cumulative rake change at most 360°. No turn or Kagan rule. |
| Indirect paths | A rupture may not land on a fault section that touches (within `MAPPING_TOL_KM`) any earlier fault section but the one it is leaving, anywhere along either. Nor may it detour: a landing on C is refused when a fault the rupture left earlier had, in its bestpair plan, a crossing to C that it could have taken and that is shorter than the jumps taken from that fault. This holds anywhere on C, so it can't be avoided by landing one subsection over. | Rejected where an earlier departure subsection on A and the landing subsection on C are exactly the two ends of OpenSHA's fixed A–C connection (up to 15 km), unless the jumps between them via B add up to less than the direct one (never where the direct one is 0 km). Mostly catches triple junctions; ignores A and C touching elsewhere. |
| Short runs on a fault | At least `MIN_PER_FAULT` (2) subsections, or all of a smaller fault section, without exception. | At least 2, except where a shorter run is the only way to connect (several in a row allowed). |
| Junctions | Edges within `MAPPING_TOL_KM` (150 m) are continuous: the jump counts 0 km and the path turn tests are skipped. | No mapping tolerance. |
| Thinning | By relative Coulomb probability (2026-12-14; before then, P = exp(−R / 3 km) on the total jump R). Wherever Build allows a switch, the options are continuing to the next subsection, if it passes the stress test, and bestpair's planned jumps from that subsection. A step's P is its option's model 1 ΔCFF median divided by the best option's. Continuing that fails the test scores 0. Steps with no switch allowed, and continuing along the rupture's first fault section, score 1. A path's P is the product over its steps, and a rupture's P the highest over every path by which Build reaches its subsections (Build computes it in its walk). The N = round(ΣP) ruptures of highest P are kept, ties kept, after leaving out those whose total jump exceeds their on-fault length (`MAX_JUMP_TO_LENGTH`, 1 by default). Unlike OpenSHA's, it is a weight, not a cut-off; it keeps model 2's check, and it uses medians over patches and friction rather than sums at μ = 0.5. | None (thinning factor 0): every rupture that passes the filters is kept. Its relative Coulomb probability is a pass/fail filter at 0.01 (see Coulomb path filters), scored with OpenSHA's own connections and the most favourable landing subsection, from any starting fault. |
| Size | 3.67 million ruptures before thinning (50 km budget, `'cff'` at 0 MPa), built before the detour rule. On that set the relative Coulomb thinning keeps 138,316 (the better of the two orders), 17,305 of them M8 or more. | 386,568 ruptures. |

## The rules

These are the rules as of 2026-12-11. The knob names are those of the notebook (`rupture_builder.ipynb`); the example run below uses a 50 km total jump budget and the `'cff_01'` stress test at a 0 MPa threshold.

- **Shape.** A rupture is a single strand (no forks), with at least `MIN_PER_FAULT` (2) subsections on each fault section (parent), or all of a smaller one, and at least 2 in all. (`MIN_PER_FAULT` 1 also works; a switch still needs 2 subsections behind it, since model 2 drops the last.) It switches fault only at a jump or a junction, as defined in OpenSHA, and never returns to a fault it has left.
- **Mapping tolerance.** Two fault surfaces, or two subsection edges, closer than `MAPPING_TOL_KM` (150 m) are taken as continuous: the gap is mapping error. Distances are exact closest approaches between OpenSHA's subsection surfaces (`exact_geometry.py`), not OpenSHA's 1 km grid, which reads up to ~0.7 km long. The one tolerance serves both of the next two rules.
- **No indirect paths.** No two non-consecutive faults of a rupture may touch (closer than `MAPPING_TOL_KM`). A rupture may not leave a fault and later land on one touching it, when it could have continued directly. Nor may it detour. On entering each fault, bestpair plans a crossing to each neighbouring fault. A landing on fault C is refused when a fault the rupture left earlier had a planned crossing to C shorter than the jumps actually taken from there to C, including the one being taken. Jumps are measured as the total counts them, 0 at a junction; a crossing with two planned directions counts its shorter one. The direct route is one the builder itself would have allowed, so a detour is still allowed when the direct crossing fails the stress test. There is no parameter. The rule needs bestpair's plans, so it applies under `bestpair` only.
- **Growth along a fault** is free: every end point is allowed.
- **Cumulative jump distance.** The sum of a rupture's jump distances is at most `TOTAL_JUMP_KM` (70 km in the notebook since 2026-12-14; 50 km from 2026-12-10; 21 km before, after Milner et al., 2022). A jump distance is OpenSHA's 3D distance between the departing and landing subsections' surfaces. There is no separate limit on a single jump: it can use the whole budget. A jump at a junction counts 0: there the departing subsection's leading edge is within `MAPPING_TOL_KM` of the landing subsection's trailing edge, so the gap is mapping noise.
- **Candidate landings at a fault switch.** Any subsection on another fault within the reach, which is the jump budget `TOTAL_JUMP_KM` (since 2026-12-14, the user's choice; from 2026-12-10 a separate `DIST_KM`, 100 km), entered in either direction along its fault, if:
  - the jump path turns less than `MAX_TURN_DEG` (135°) from the pre-jump direction. The jump path runs from the last subsection's leading-edge midpoint to the landing subsection's trailing-edge midpoint, both at mid-depth. The pre-jump direction is the last subsection's along-strike vector, oriented in the direction of travel;
  - the jump path is within 90° of the post-jump direction (no pivot: the rupture does not land and then double back);
  - the post-jump direction turns less than `MAX_TURN_DEG` from the pre-jump direction. The post-jump direction is the landing subsection's along-strike vector, oriented the way the rupture continues.

  The two jump-path tests are skipped at a junction, where the path's direction is mapping noise. The post-jump direction test still applies.
- **Checked against the whole rupture so far.** The landing subsection's propagation direction must be within `MAX_TURN_DEG` of every subsection's so far, each in its own direction of travel. Its Kagan angle (from strike, dip and rake) must be within `MAX_KAGAN_DEG` (90°) of every subsection's so far.
- **The stress test at each switch** (`'cff_01'`, hardwired in the notebook since 2026-12-11). The source is 1 m of slip on every subsection of the rupture so far (model 1), and the same without the last subsection (model 2). A switch right after a rupture's first subsection therefore fails, because model 2 has no source.
  - ΔCFF = Δτ − μΔσ (Δτ the shear stress change in the landing subsection's rake, Δσ the normal stress change, clamping positive) on every 2 km patch of the landing subsection. At each friction μ from 0 to 1.0 (step 0.01), take the median over the patches in each model; the score is the best over μ of the smaller of the two models' medians.
  - The switch passes if the score is above `DCFF_MIN_MPA` (strictly, since 2026-12-11; at 0 MPa no set on the three test regions changed). At 0 MPa: at some single friction in 0–1, the median over the landing's patches is positive (more than about half of them loaded) in both models. The same friction must serve both models, so a switch cannot pass on shear with the last subsection and on unclamping without it. An effective friction above 1 is implausible at fault scale.
  - Build and the checks keep two other tests (described in `Build.java`'s header): `'cff'` (the median pooled over patches × friction; the notebook's test again since 2026-12-14) and `'shear_or_unclamping'` (the larger of the median shear and the median unclamping). `'cff_01_C'` (`'cff_01'` with each model's sources slipping by its average slip instead of 1 m) was removed on 2026-12-14.
- **One crossing per neighbouring fault, chosen by stress** (`CONNECTION = 'bestpair'`). On entering a fault, only one departure point and landing are kept for each neighbouring fault: of those that pass the stress test, the one with the highest model 1 `'cff'` score, the median pooled over the landing's patches × friction 0–1 from 1 m of slip on the rupture so far. Since 2026-12-14 this score ranks whatever the stress test, and model 2 only passes or fails a landing; before, the ranking was the lower of the two models' scores under the run's own test. Every departure point ahead and every candidate landing within the reach are considered, whether or not the jump fits what is left of the rupture's jump budget; the budget then applies to the crossing chosen (Build's `-Dselectall=true`, hardwired in the notebook since 2026-12-10). The choice therefore does not depend on how much of the budget the rupture has used. A fault whose best crossing is beyond what is left gets no crossing, rather than its best one within it. Since the reach is the budget itself (2026-12-14), a crossing no rupture of the run could take never wins a fault's plan; but the choice now depends on `TOTAL_JUMP_KM`, so a larger budget no longer keeps every rupture of a smaller one (with a fixed 100 km reach, 2026-12-10 to 12-14, it did, up to 100 km). Where faults connect emerges from the stress, rupture by rupture. Alternatives for comparison: `'closest'`, `'beststress'` and `'all'`.

### Stiffness
As OpenSHA's rupture builder computes it, except for the cap:
- 2 km × 2 km patches filling each subsection surface (FILL_OVERLAP).
- Okada (1992) half-space with λ = μ = 30 GPa (Poisson's ratio 0.25).
- Each source slips in its own rake; shear is resolved in the receiver's rake; σ is positive in compression.
- Stored as raw sums: each receiving patch's shear and normal stress change from 1 m of slip on every patch of the source subsection. ΔCFF = Δτ − μ Δσ follows exactly at any friction (step 0.01).
- **No patch-pair cap** (since 2026-12-08). OpenSHA caps each patch-to-patch ΔCFF at ±1× the receiving patch's self-stiffness, at each friction value, to tame the singular stresses next to uniform-slip patch edges where surfaces meet. Here the scores are medians over patches, which a few near-field patch pairs barely move. On the 387k fault model, leaving the cap out changed no rupture under either stress test, at thresholds of 0 and 0.1 MPa, though it moved some scores by up to 0.25 MPa. Without it, the stored stresses are free of friction, so each friction of the sweep is computed exactly.
- Only sources within 150 km (centroids) of the receiver are included. Sources beyond it move a score by at most ~0.007 MPa (`scripts/checks/audit.py`).

## Thinning

The build gives millions of ruptures (3.7 million at a 50 km budget under `'cff'` at 0 MPa). The thinning keeps the most probable of them, as many as their summed probability. Since 2026-12-14 the probability is a relative Coulomb probability, which Build computes in its walk (`ruptures_all_relp.bin`; then `scripts/thinning.py`), after OpenSHA's RelativeCoulombProb (Milner et al., 2022). From 2026-12-11 to 12-14 it was the jump weight exp(−R / 3 km), R the total jump (below), and before that the Jaccard thinning (2026-12-10 to 12-11), which cut near-duplicate ruptures to one each.
- **Steps.** A path is scored at every step along it, as Build takes it, from the rupture so far. Where Build allows a switch (at least `MIN_PER_FAULT`, or all of a smaller section, on the current fault; two subsections in all), the options are:
  - continuing to the next subsection along the fault, where it passes the stress test;
  - bestpair's planned jumps from this subsection, those Build would take here (the whole-rupture checks, the detour rule and the jump budget).

  Each option is scored by model 1's pooled dCFF median, the score bestpair ranks by. The step's P is the score of the option taken over the best option's. Continuing that fails the stress test, or a switch that is not a planned option here, gives P = 0. Where Build allows no switch, P = 1. Continuing along the rupture's first fault section is also P = 1 (the user's choice: OpenSHA adds its nucleation cluster whole; the switch leaving it is scored).
- **Rupture.** A path's P is the product over its steps. A rupture (a set of subsections) can be reached by several paths, from either end or by different starts; its P is the highest over all of them. Build keeps each set's best P beside its stored path (the smallest total jump), whichever path that is, and writes it as `ruptures_all_relp.bin`, one big-endian double per rupture of `ruptures_all.bin`. A path with P = 0 skips the scoring of its later steps (exact: its P stays 0).
- **Jump-to-length filter** (2026-12-14; the notebook's `MAX_JUMP_TO_LENGTH`, 1 by default; `None` or 0 turns it off; `thinning.py --max-jump-ratio`). First, a rupture whose total jump R (as Build counts it, a junction jump 0) is more than `MAX_JUMP_TO_LENGTH` times its on-fault length (the summed lengths of its subsections) is left out of the thinning. The count and cut below are over the ruptures that pass; `ruptures_all.bin` keeps them all. It stops a short rupture from reaching a distant fault through one long jump, as Motatapu (1231) to Alpine: George to Jacksons does at 70 km: a 70.0 km jump for 38.6 km of fault, P 0.22. On the 70 km build (`j70wn_c0_t135_k90_m2_e150_bestpair_1797238724`, 16,212,131 ruptures), the filter at 1 leaves out 60,384 (0.4%; their ΣP 3,002). It keeps 221,238 instead of 224,242: 3,639 fewer and 635 that the lower cut lets in (P_cut 0.2068 instead of 0.2072). Most of the change is at M6-7 (14,722 kept instead of 16,522).
- **Count and cut.** N = round(ΣP) over the ruptures that pass the filter; every one of them with P at least the N-th highest is kept, so the kept set does not depend on the order in which the build wrote its ruptures.
- **Properties.** No free parameter. Unlike the jump weight, a long jump costs nothing in itself: a rupture loses probability where a better-stressed option was passed over, wherever that is. The thinning does not group near-copies.
- **Cost.** Little: a step's options are the plan Build already made on entering the fault (each landing's score kept with it) and one more stress test for continuing. The thinning itself then takes a minute or two. Before Build computed it, `relative_p.py` scored each rupture after the build (12-14, retired the same day; about an hour per order of travel on all cores for 3.7 million ruptures, and only the stored order and its reverse).

On the 50 km `'cff'` build (`j50wn_c0_t135_k90_m2_e150_bestpair_1797205355`, 3,666,174 ruptures, built before the detour rule; scored by `relative_p.py`, without it, the better of the stored and reversed orders): ΣP = 138,313.3, P_cut 0.244, 138,316 kept. P = 0 for 199,167 (5.4%). The reversed order is buildable for 165,136 ruptures and higher for 71,836. By magnitude: M5-6 543 kept of 574, M6-7 15,674 of 57,911, M7-8 104,794 of 2,004,572, M8-9 17,305 of 1,603,117. The kept ruptures' median total jump is 28 km (19,041 at 45 km or more); 8,910 of the 9,304 ruptures with R = 0 are kept.

The jump-weight thinning (2026-12-11 to 12-14, retired; its runs are checked with the code of their own commit):
- **Weight.** Each rupture's total jump R (as Build counts it: a junction jump 0) gives it P = exp(−R / r0), r0 = 3 km (Milner et al., 2022; the same e^(−d/3 km) that NSHM23 applies to rates through jumps, Shaw and Dieterich, 2007). `thinning.py --r0` changes r0.
- **Cut.** As above: the kept set is every rupture with R ≤ R_cut, the N-th smallest R. Single-fault ruptures (R = 0, P = 1) are always kept.
- **Properties.** A rupture of long total jump adds only exp(−R / r0) to N, so the kept set hardly changes with `TOTAL_JUMP_KM` once the budget is well past R_cut: in earlier builds, going from 50 to 70 km added 33 million ruptures and 0.13 to ΣP, and kept the same ruptures.

Its example run, `j50wn_c01_0_t135_k90_m2_e150_bestpair_1796976058` (`TOTAL_JUMP_KM` 50, `'cff_01'` at 0 MPa), has 10,533,883 ruptures: ΣP = 24,550.9, N = 24,551, R_cut = 3.848 km, 26 ruptures at R_cut, 24,555 kept (10,835 of them with R = 0). By magnitude: M5-6 553 kept of 582, M6-7 6,755 of 62,741, M7-8 14,733 of 4,183,429, M8-9 2,514 of 6,287,131.

In effect the thinning is a cut at a total jump of about 3.8 km. Against the NZSHM22 387k set, the kept set matches up to about M6.4 (0.9-1.1 times per 0.1 bin) and falls further below from M6.5 up: 1,000-1,750 ruptures per bin from M6.7 to M7.9, 0.2 times the 387k set's at M7.0-7.4, 0.1 at M7.6, 0.03 at M8.0, and none above M8.3 (the 387k set reaches M8.5).

![Ruptures per magnitude bin: the 50 km cff_01 example run thinned by jump weight, against the NZSHM22 387k set](figures/mfd_j50wn_thinned.png)

## Running it

Open `rupture_builder.ipynb`, set the knobs in its first code cell, and run all cells. The notebook steps:
1. Geometry, candidate pairs and exact contacts.
2. Stiffness (only for receivers not yet computed).
3. The build (`scripts/java/Build.java`): `ruptures_all.bin`, and each rupture's relative Coulomb probability, `ruptures_all_relp.bin`. About 9 minutes for the 50 km example (10.5 million ruptures).
4. The thinning (`scripts/thinning.py`, from Build's P; bestpair only): `ruptures.bin`. 8 s for the 50 km example (38 s for 39 million ruptures); memory about the size of `ruptures_all.bin` plus 40 bytes per rupture.
5. The rupture list and summaries, including ruptures per magnitude against the NZSHM22 387k set (`scripts/plot_mfd.py`).
6. The rupture set as OpenSHA files: `rupture_set.zip`, also unzipped in `rupture_set/`, laid out as an NZSHM22 rupture-set folder. That folder is the Gibbs sampler's `DATA_DIR`.
7. Optionally, OpenSHA's rupture-set report (`MAKE_REPORT`), compared with the NZSHM22 387k set (`REPORT_COMPARE`).
8. The checkup (`scripts/checks/checkup.py`): every rupture's shape, the rules re-derived independently of Build at every switch of a sample, and the thinning (`checkup_report.txt`). About 5 minutes on all cores.

Requirements:
- the NZSHM22 OpenSHA jar (`JAR`) and a Java JDK (20 used here);
- Python with numpy, numba, pandas and matplotlib;
- memory: Build runs with `-Xmx16g`; `ruptures_all.bin` takes about 90-110 bytes per rupture (0.93 GB for the 50 km example), and the thinning needs that plus 40 bytes per rupture, so on a 24 GB machine a build of more than about 120-150 million ruptures will not thin;
- disk: the run folder is about 1.1 GB for the 50 km example.

**Caches.** Steps 1 and 2 are cached in labeled folders in `WORK_DIR/caches/`, each named after what shapes it (`scripts/caches.py`):
- `geometry_fs-<fault sections>_near<km>_code-<code>`;
- `stiffness_fs-<fault sections>_r<source radius, km>_code-<code>`.

`<fault sections>` and `<code>` are hashes of the fault-sections file and of the code that makes the cache (comments aside). Any change to them gives a new folder, so the knobs can change without redoing the caches, and a stale cache is never read. Each folder's `cache.json` says what made it, and each run's `settings.json` names the two caches it used.

**Outputs.** Each run writes into a new folder in `WORK_DIR`, named after its knobs and start time (e.g. `j50wn_c01_0_t135_k90_m2_e150_bestpair_1796976058`: the budget; `wn`, no width rule; `c01_` for the cff_01 test, followed by the threshold; then the turn and Kagan limits, `MIN_PER_FAULT`, `MAPPING_TOL_KM` in metres and the connection). It contains:
- `settings.json` (knobs, fixed rules, run settings, git commit) and `build.log`;
- `ruptures_all.bin`, the build's set, each rupture's subsections in order of travel (per rupture: its length, then its subsections; big-endian int16);
- `ruptures_all_relp.bin`, each rupture's relative Coulomb probability (big-endian double, in the order of `ruptures_all.bin`; bestpair only);
- from the thinning: `ruptures.bin` (the kept ruptures, in the same format and order) and `ruptures.csv`; `thinning.npz` (`kept`: the kept ruptures' rows in `ruptures_all.bin`; `source`, `P_sum`, `N`, `P_cut`, `log10_P_cut`, `max_jump_ratio` (0: none), `n_over_ratio`); `scalars_all.npz` (per rupture of `ruptures_all.bin`: total jump `R_m` in metres, `M`, on-fault length, faults); `thinning.log`;
- `counts.png`, `mfd.png`, `jump_hist.png` (ruptures per 1 km of total jump, before and after thinning, and the fraction kept; `scripts/plot_jump_hist.py`) and `examples.png`;
- `rupture_set.zip` and `rupture_set/`, with `export.log`;
- with `MAKE_REPORT`: `report.log` and `report/` (open `report/index.html`), and for a large set `rupture_set_sample.zip` and `scalars.log`;
- `checkup_report.txt`.

## Code and checks

- **Code.**
  - Java sources in `scripts/java/` (compiled to `scripts/classes/`), run against the NZSHM22 OpenSHA jar.
  - Python helpers in `scripts/` (`exact_geometry.py`, `kagan_pairs.py`, `section_areas.py`, `thinning.py`, `plot_mfd.py`, `plot_examples.py`).
  - Removed on 2026-12-14: the stress-based jump limit (a floor on the product of P = min(1, slip so far × stress kick /
    3 MPa) per jump, set aside on 2026-12-08). Build's arguments 20-24 are now placeholders (`distance 0 0 none coulomb`).
  - Speed-ups in `Build.java` (2026-12-10), on by default and exact (the same ruptures and counts; each can be switched off
    with a `-D` flag for comparison): `fastc01` for `'cff_01'` (the
    patches above the threshold counted at every friction in one pass, so a median is needed only at a tie or for a
    landing that could become bestpair's best); `cachesums` (each landing's source sums kept and extended one
    subsection at a time, in the same order of addition); and `fastsign`, `lazybest`, `fastmedian` for the retired `'cff'`. Together about 8 times faster on the 50 km `'cff_01'` build.
- **Checks** in `scripts/checks/`; `CHECKS.md` says what each does and when to run it:
  - the checkup, after every build;
  - the differential tests against an independent reference builder in plain Python (selectall and cff_01 included since 2026-12-10);
  - mutation tests, which check that a deliberately broken Build fails a differential case;
  - an audit of the approximations (far sources) and of consistency;
  - `the_works.py`, which runs them all.

## Against published observations

(Written for the jump-weight thinning of 2026-12-11 to 12-14, not yet redone for the relative Coulomb thinning.) On the example run, `j50wn_c01_0_t135_k90_m2_e150_bestpair_1796976058` (2026-12-11): its thinned set, the 24,555 ruptures exported for the Gibbs sampler (18,198 multifault, 48,204 switches), and for contrast a random 200,000 of the build's 10,533,883 ruptures before thinning. A rupture set lists what is possible, not how often it happens: these are not event frequencies until an inversion assigns rates.

Definitions. A switch is a step from one fault section to another. Its jump is the 3D distance between the two subsections' surfaces, 0 at a junction, as Build counts it; it is at a contact when within `MAPPING_TOL_KM` (150 m). Its turn is the horizontal angle between the departing and landing subsections' strike directions, each oriented the way the rupture travels. Mechanisms are from rake: strike-slip within 45° of 0° or 180°, reverse 45° to 135°, normal −135° to −45°.

**Jumps.**
- Thinned set: 65% of switches are at contacts, and the median jump is 0. 28% of jumps are over 1 km, 14% over 2 km and 7% over 3 km. None is over 3.85 km, since no single jump can exceed the thinning's cut on the total, R_cut = 3.848 km. Among strike-slip to strike-slip switches, 4% are over 3 km and none over 5 km.
- Before thinning: 41% at contacts, 36% over 5 km and 18% over 10 km; among strike-slip to strike-slip switches, 27% over 6 km. The median rupture's largest jump is 18 km.
- Biasi and Wesnousky (2016) found strike-slip ruptures crossing steps of at most ~5 km, with none crossing 6 km. Dip-slip ruptures crossed up to ~12 km. The thinned set is within both.
- The cut on the total, 3.8 km, is far below Milner et al.'s (2022) cumulative jump filter (20.7 km) and NZSHM22's 15 km single-jump limit.

**Turns at switches.**
- Thinned set: median 14°; 19% of switches turn more than 28°, 5.1% more than 47°, and 1.0% more than 90° (largest 134°). Before thinning: median 13°; 19%, 4.5% and 0.3%. The thinning, which keys on jump distance, leaves the turns much as they were.
- Biasi and Wesnousky (2017): 95% of strike-slip ruptures' largest interior bends are below 28°, and dip-slip bends reach ~50°.
- Rodriguez Padilla et al. (2024): the largest breached bends are 47° (single) and 42° (double).
- So the 135° limit is a backstop. Between 28° and 90° the stress test decides, as Milner et al. (2022) argue it should when the faults' rakes differ. Kaikōura 2016 had such connections (77° between Hundalee and Jordan in this fault model).
- Kaikōura shows what the thinning gives up. In this fault model the closest Hundalee and Jordan subsections are 15.3 km apart. The build's set has 4,406 ruptures joining the two (the shortest total jump 15.34 km: Hundalee > Jordan, M7.4-7.5; with The Humps, 19.3 km), and the stress test passes the connection. The thinned set has none: a total jump of 15.3 km weighs e^(−15.3/3) = 0.006 and lies far past R_cut.

**Curvature** (Biasi and Wesnousky, 2017: the sum of absolute bends, here between consecutive subsections within faults and at switches, divided by the rupture's length).
- Strike-slip multifault ruptures (thinned set): median 0.62°/km, 95th percentile 1.97°/km, against Biasi and Wesnousky's 0.5 and 1.5°/km.
- Multifault ruptures with dip-slip faults: 0.95 and 2.2°/km, against their 1.6 and 5.6°/km.
- Biasi and Wesnousky measured bends between the longest straight sections that fit a rupture; bends between 5-7 km subsections add small misalignments, so these values lean high.

**Mechanisms and rake.**
- 85% of switches connect like mechanisms (88% before thinning). Biasi and Wesnousky (2017) found only 2 of 42 strike-slip ruptures continuing onto reverse faults; in the thinned set, 31% of multifault ruptures with strike-slip faults also contain reverse ones (49% before thinning), as Kaikōura and Darfield did.
- No thinned rupture exceeds NZSHM22's cumulative rake change limit of 360° (median 45° among multifault ruptures); before thinning, 2.6% do. The Kagan limit and the thinning do that job.

**What a rate model should add.**
- Simulated catalogues show little link between Coulomb compatibility and the rate at which ruptures pass through a jump, once jump distance is accounted for (Milner and Field, 2024).
- NSHM23 therefore limits rates through jumps in the inversion, with F = e^(−d/3 km) (Shaw and Dieterich, 2007), rather than removing more ruptures from the set.
- The jump-weight thinning kept as many ruptures as their summed e^(−R/3 km) weight, the shortest total jumps first; the relative Coulomb thinning since 2026-12-14 does not weigh distance itself (see Thinning).
- Biasi and Wesnousky's (2021) passing probabilities (their Table 2, step penalty × bend penalty, interpolated) for the thinned set's switches have a median of 0.58, and 5% are below 0.05 (before thinning: 0.26 and 37%). The remaining penalties come mostly from bends, since no jump is over 3.85 km. A rate model using this set should consider a comparable penalty at switches.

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
