# Checks of the rupture builder

Everything here reads the caches and runs; nothing changes a run except that each check writes its report into the
run folder. Run them from this folder (`scripts/checks/`) with the notebook's Python.

## When to run what

| When | Run | Time |
|---|---|---|
| After every build | `checkup.py RUN_DIR` (the notebook's last step, with `--fs-starts 50`) | ~1 min on a subset; ~10 on the whole model at 100 km, all cores, most of it the thinning's checks |
| After changing `Build.java`, `Stiff.java`, the geometry code or a rule | `the_works.py RUN_DIR` on a fresh run | ~1.5 h on the whole model at 100 km (the differential ~23 min, the mutation runs ~1 h, the checkup from every start ~25 min) |
| Quick look after a small change | `the_works.py RUN_DIR --quick` | ~3 min on a subset; on the whole model, the checkup's ~5 more |
| After changing an approximation (`SOURCE_RADIUS_KM`, the friction grid) or the stiffness cache | `audit.py RUN_DIR` | ~10 min |
| After changing the geometry code, `Stiff.java`, the fault sections or a convention | `principles.py RUN_DIR` | ~5 min (`--skip-build`: ~3) |

`RUN_DIR` must be a run made with labeled caches (since 2026-12-07): its `settings.json` names the caches it read, and
the checks read the same ones.

The checkup's sample (2026-12-14): it writes `checkup.json` in the run folder: a fingerprint of the code that makes
or re-derives the rules (`Build.java`, `reference_build.py`, `common.py`, `checkup.py`, `thinning.py`, `sampling.py`,
`cost_cut.py`, `section_areas.py`; comments aside, as the caches' code labels; Geom and Stiff through the cache labels), the rule
settings (`settings.json`'s knobs and fixed rules, the subset, the caches), the sample and the flags. A later checkup with
the same fingerprint and settings as an earlier full one that flagged nothing samples 300 ruptures for part 3, not 1,000;
any change to the code or a rule setting brings back the full sample. The report says which, and why.

## What each check does

**`checkup.py RUN_DIR`: did this run follow the rules?** Read-only and independent of `Build.java`: the rules are
re-derived from the caches in `common.py` and `reference_build.py`.
1. The run: `settings.json` against the build log's own statement of its rules (including the jump limit, the jump
   distances (on the fault traces since 2026-12-18), the taper, selectall and, in older runs, the width rule); the build
   finished; the rupture count matches.
2. Every rupture's shape: one-way contiguous runs along each fault, no fault twice, `MIN_PER_FAULT`, no duplicates,
   and (2026-12-22) no two non-consecutive faults whose own subsections touch (within the mapping tolerance in 3D,
   `contacts.csv`). Under least jumping the build no longer refuses them, the touching rule being deprecated, so this
   check would catch any it built. One
   pass per rupture (numba), so a 20-million-rupture build fits in memory; after a thinning, on both `ruptures_all.bin`
   (the build's set) and `ruptures.bin` (the thinned set). And (2026-12-31) coverage: every subsection of the subset is in
   some rupture of each, else flagged (a subsection in none has no slip rate the inversion can fit; Raukumara 25 was in
   none under the walk check before its 1 km exemption, and the checkup then flagged nothing).
3. On a sample of multi-fault ruptures (since 2026-12-14: 1,000, or 300 where an earlier checkup in the same `WORK_DIR`
   checked 1,000 with the same code and the same rule settings and flagged nothing; `--sample N` sets it), every rule at every switch: a candidate landing, the checks against the rupture so far,
   the stress test in both models (the pooled dCFF median with the taper; under `STRESS_TEST = 'shear_or_unclamping'`
   the larger of the median shear and the median unclamping; under `'cff_01'` the best over friction 0..1 of the smaller
   model's median dCFF at that friction), bestpair's choice (by model 1's pooled dCFF median, whatever the test, since
   2026-12-14), the jump limit (the total jump distance: on the fault traces since 2026-12-18, trace_dist.csv, 0 within
   the mapping tolerance; before, 3D and 0 at a junction, as the run's build.log says), and in runs from 2026-12-11 to
   12-18 the width rule (under `'single'`, each jump within the departure subsection's down-dip width; under `'total'`,
   the rupture's total jump within its own mean width; retired 2026-12-18). And prefix closure (under the width rule
   `'total'`, only for prefixes within their own mean width). Under least jumping from each start (`FROM_START`,
   2026-12-27), there are no plans, so bestpair's choice is not checked: each landing needs room, and the rupture must
   be one that the reference's own search from its first subsection and direction keeps (`fs_search`, exact ties kept;
   under `'pareto'`, 2026-12-31, its one search by P with the fronts). Under the walk check (`WALK_CHECK`, 2026-12-30),
   every step along a fault section of the sampled rupture passes the turn and Kagan checks against the rupture so far
   and the stress test (model 1 or both, as settings.json says; not between centroids within 1 km), and under landings
   from a jump only (`JUMP_ONLY_LANDINGS` in settings.json) a crossing within the mapping tolerance on the traces is a
   walk: no landing room, the walk check's stress test (2027-01-01: one within it in 3D only is a landing).
   Conversely, every rupture that search keeps with P above the run's floor must be in the build's set, for each start
   sampled. That search (pure Python; one pass per start under `'pareto'`, three under `'trace_or_3d'`, four with the most P; about 15 CPU-seconds
   a start on the whole model without the most P, about ten times that with it) is most of the checkup's time: `--fs-starts N` (2026-12-29) runs it only for the sampled ruptures of N of
   the sample's start subsections, chosen by the seed, the rest of the sample checked against every other rule. The
   notebook's checkup passes `--fs-starts 50`; the_works' checkup, none: every start of the sample (about 700 of them).
   The report's last line gives each part's time. A run built with the length rule (retired 2026-12-11), with `JUMP_LIMIT = 'stress'` or `'cff_01_C'` (removed 2026-12-14), or a bestpair or beststress run ranked the old way (before 2026-12-14: no `ranking:` line in its build.log) is refused: check it with the code of its own commit. After a thinning, the sample is of the build's set.
4. Margins: how close the stress scores come to the threshold, in MPa; the odds that Build's 64-bit dedupe dropped a
   rupture.
5. The exported rupture set, `rupture_set/` (what the Gibbs sampler reads): the files an NZSHM22 rupture set has;
   `indices.csv` the same ruptures as `ruptures.bin`, in order of travel; the build's own fault sections; average slips
   as the Gibbs workflow checks them (`10^(1.5 M + 9.05) / (3e10 A)`, to 1e-9). The same for `rupture_set_jaccard/`
   against `ruptures_jaccard.bin` (the Jaccard thinning's set, exported since 2026-12-16), when the run has them.
6. The thinning (runs with `thinning.npz`: since 2026-12-18 from `scripts/cost_cut.py`, method 'greedy_cost' (or, that
   morning, the one-shot 'cost_cut'); or from `scripts/thinning.py`, with since 2026-12-16 `sampling.npz` from
   `scripts/sampling.py`), from Build's P (`ruptures_all_relp.bin`: the
   relative Coulomb P, or the conserved P under `PROBABILITY` 'conserved'; the build log must state the conserved P's
   parameters as settings.json records them; with parameter nodes, the run folder's `prob_nodes.csv` must hold
   settings.json's NODES, `ruptures_all_pnodes.bin` one float per node per rupture, and the nodes' weighted mean of its
   values Build's P to 1e-5). The jump-to-length filter (`MAX_JUMP_TO_LENGTH`; `thinning.npz` `max_jump_ratio`; 0 or
   absent: none, as on the afternoon of 2026-12-18 and since the evening of 2026-12-19) recomputed from `scalars_all.npz` (R_m ≤ ratio × length_km × 1000),
   its count against `n_over_ratio` and, under the thinning by cost, the sum of its P against `P_over_ratio`. The
   jump-to-length penalty h(x) (`JUMP_TO_LENGTH_PENALTY`, 2026-12-19; `thinning.npz` `jl_fit`, the fit the thinning
   read; empty or absent: none): the fit refitted from Biasi & Wesnousky's ruptures (`scripts/calibration/bw2016_events.csv`:
   per class, the mean and root-mean-square deviation of ln x over those with a jump; n, mu and sigma to 1e-9), and h
   recomputed here for every rupture, by the checkup's own code (x from `scalars_all.npz`; the strike-slip share, the
   mean strike-slip share over the subsections, from the fault sections (|cos| / (|cos| + |sin|) of the rake from
   2026-12-22, settings.json's STRIKE_SLIP_SHARE; cos² before); the Student t's survival function, doubled, capped at
   1 and blended in logs): the count with h < 1 − 1e-9 against `n_h`, the sum of P h against `P_sum` (to 1e-9) and of
   Build's P against `P_sum_build`. The thinning's checks below then take P h as P, so an h other than the recorded
   one breaks the order and the counts (tested 2026-12-19: a thinning with the strike-slip median ratio 10% higher,
   recording the true fit, is flagged three ways). The
   thinning by cost (`MAX_DROP_COST`, 2026-12-18): of the build's ruptures passing the filter, those with P ≤ x left out
   (their count against `n_low`) and those with P > x kept or left out (`pruned`), each once; P kept against `P_kept`;
   the order (`order`, over the ruptures passing the filter with P > x; −1 for the rest) recomputed: P never rising, then the
   total jump's cell (`cell_m`, round(√2 × `MAPPING_TOL_KM` × 1000) m) never falling, then the hash of the sorted
   subsections never falling; every left-out rupture's stand-in kept and before it in the order, its J recomputed from
   the subsection areas (to 1e-9) and P (1 − J) ≤ x; for 200 kept ruptures (100 of them with P ≥ 100 x, edges 0.99 or
   more), the largest J to any rupture kept before them recomputed by brute force (a plain pass over every rupture, no
   area window or prefix filter): P (1 − J) > x (J within 1e-12 of the edge left unjudged). The one-shot cost cut (`COST_CUT`, 2026-12-18 morning): of the
   ruptures passing the filter, those with P ≤ x cut (their count against `n_low`) and those with P > x kept or cut for
   a near-copy (`near`), each once; P kept against `P_kept`; for 200 kept and 200 cut ones, the largest area-weighted J
   to any other rupture passing the filter recomputed by brute force (a plain pass over every rupture, no area window
   or prefix filter), below t = 1 − x / P for the kept and at or above it for the cut (J within 1e-12 of t left
   unjudged); for 200 cut ones (half of them flagged), the largest J to a kept rupture against `orphan`. Or the Jaccard
   thinning by P (2026-12-15): the
   candidates (passing the filter; P > 0, or, before 2026-12-16, all of them under `zero_p` 'last') kept or pruned, each once; the decision order a
   permutation of them, P never rising and, at equal P, the 0.212 km R cell never falling (the centrality order inside
   a tie group is not rechecked); every stand-in kept and decided before the rupture it stands in for; on up to 20,000
   pruned ruptures, J to the stand-in recomputed from the subsection areas (above 0.794, so magnitudes within 0.1); on
   200 kept ruptures, no other kept rupture a neighbour (brute force over the kept set). With the sampling
   (`SAMPLE_RUNS`; `sampling.npz`, or before the split of 2026-12-16 `thinning.npz` method 'sample') those checks apply
   to the Jaccard thinning's kept set (`thinning.npz` `kept`; `greedy_kept` under 'sample'), `ruptures_jaccard.bin` its
   rows (when the run has it; a run with `sampling.npz` must), and then the sampling: each one's
   chance 1 − (1 − P)^K recomputed (K `runs`; P capped at 1; to 1e-12), its uniform draw recomputed in plain Python from
   its subsections and the seed on up to 20,000 of them (exactly), the kept set exactly those with draw below chance, the
   weights 1 / chance, the expected count; the kept count within 5 sd of its expected value and the draws uniform
   (Kolmogorov-Smirnov at 0.1%). A run thinned by the count cut (`THINNING` 'count', 2026-12-14 to 12-16, retired) is
   flagged: check it with the code of commit f42d480. `ruptures.bin` the final set's rows of `ruptures_all.bin`. The
   P of 50 sampled ruptures (20 with the small sample) recomputed (to the bit for the relative P,
   within 1e-9 for the conserved P; with parameter nodes, each node's log10 P within 1e-6) by the
   reference builder's own walk kept within each rupture's subsections (`Reference.pmax_of`: the highest P over every
   path that builds it; only paths that can build it are walked: from an end of a fault's run, landing only at a run's
   end, leaving a fault only once its run is covered; each step's options still judged against the whole fault model);
   thinning.py's total jumps (`scalars_all.npz`) against the reference's at part 3's sampled ruptures; M against
   log10(area) + 4.2, and the on-fault length (`length_km`) against the summed subsection lengths, on 20,000 ruptures.
   (thinning.py's neighbour search itself was checked against brute force on the Wellington ruptures of the 70 km
   build, 2026-12-15: see its header.) A run thinned by a retired thinning (Jaccard by total jump, 2026-12-10 to 12-11;
   jump distance, 12-11 to 12-14; `relative_p.py`, 12-14) is flagged:
   check it with the code of its own commit. Parts 3 and 6 spread their samples over `--threads` processes (default:
   every core).

**`survey.py RUN_DIR`: retired 2026-12-31** (the user's choice, with least jumping by `'trace_or_3d'`). From 2026-12-29
it ranked the odd-looking decisions of that rule's writing search for a person to judge, from Build's records of them
(`-Dsurvey`, which Build keeps). The Pareto rule with landings from a jump makes no such records. The file is in the git
history.

**`differential.py GEOMETRY_CACHE --stiff STIFFNESS_CACHE`: does Build do what the reference does?** A second, plain
Python builder (`reference_build.py`) is run beside Build on five small regions, at the notebook's rules. Each case
must give the same ruptures and the same internal counts (starts, emitted, jump tests, passed), each rupture stored by
a path with its highest P (2026-12-31; within 1e-6 of it, `PATH_P_TOL`, as Build tabulates ln f; before, by a path with
its smallest total jump), and each rupture's P within 1e-6 of the reference's (Build tabulates ln f over the
length scales' posterior, the reference sums it outright), its exposures (`_pexp.bin`) giving that P by the
reference's own f. The rules' own counts are compared too: the dip-slip cap's candidates left out (and the rake-90 ones
among them), the walk check's (steps, turn or Kagan stops, steps without receivers, stress stops, steps not
stress-tested), the walks followed across junctions, and the Pareto search's arrivals taken and refused. A case pruned
at a floor is also compared with the same Build unpruned (`prune_exact`): its ruptures must be exactly those above the
floor, with their P and exposures to the bit. A case whose floor cuts nothing fails ("pruning: nothing at or below the
floor"), as its pruning would test nothing.

The rules the cases reach (each in the README): the empirical P over the calibration's posterior (every mechanism's
steps, gaps and bends, the gap share from the trace ends, the strike-slip share by component); bends within the mapping
error free; the dip-slip cap, by near.csv's 3D distance or exact_dist3.py's exact one where near.csv's cannot decide;
the jumps on the fault traces; the budget and the reach on the traces or in 3D (the exact 3D distances,
`exact3_all.csv`); least jumping from each start by the Pareto rule (one search per start, best-first by P at the
landing, ties by the trace total, then the 3D total, then the order queued; a landing refused where a route on its
subsection's front has at least its P, no more trace jump and no more 3D jump, and is better on one; the fronts set at
a landing and along the walk on from it, a route weakly dominated by one already there not added, one added removing
those it weakly dominates; a route at or below the floor neither written nor followed); landing room; the walk check
(model 1, or both models, model 1 alone from a one-subsection rupture; a step between centroids within 1 km,
`WC_NEAR_KM`, not stress-tested); landings from a jump only (a crossing within the mapping tolerance on the traces or in
3D a walk: never compared, without landing room, stress-tested as a walk step); the cff stress test on the landing
subsection from 1 m of slip; the jump points on the upper edges; the turn and Kagan checks against every subsection so
far. The reference does each the same way (`fs_search` with `fs_order='pareto'`, `walk_step_ok`, `walk_stress`,
`jump_land`, `fits` with the 3D total, `fs_crossings`).

The 32 cases (`LIVE` in `differential.py`, the benchmark's settings: budget and reach 100 km, turn 135°, no Kagan limit
(180°, off: 2027-01-01), threshold 0, minper 2, floor 1e-7 (the notebook's P floor), cap 15 km, the walk check on model 1):
- the benchmark's settings on Wellington (on model 1, and both models), the West Coast (Alpine dips, dense trace
  systems), the lower North Island, Kaikoura (budget 50 km, floor 1e-4: Papatea -> Fidget and Leader: South -> Central)
  and Raukumara (floor 1e-4; `subset_raukumara.txt`, the 15 fault sections within 30 km of Raukumara 25, whose two
  0.93 km subsections' 2 km patches overlap each other's centres);
- on Wellington, the benchmark's settings with one or a few of the notebook's numbers moved: the threshold (0.01, 0.1
  MPa), minper (1, 3), the turn limit (110°, 90°, 100° with a 60° jump-path limit), the jump-path limit (135°; 45° with
  a 1 km mapping tolerance), the Kagan limit, hidden and off in the benchmark (60°, 90°), the budget (8, 1.5 km), the reach below the budget (21 and 21,
  8 and 30 km), the mapping tolerance (0), the floor (0.01), the cap (3 km; and 22.85 and 16.75 km, where near.csv's
  distance and the exact one lie either side of the cap by more than √2 km, Wharekauhau and Aotea - Evans Bay, which
  catch a Build that trusts OpenSHA's quick estimates near the cap), and both models in the walk check;
- Kaikoura at a 10 km budget and 21 km reach, and with both models; the lower North Island at 21 km, with an 8 km cap,
  and with both models; the West Coast at 21 km with minper 3, and with both models; Raukumara with minper 1.

Cases where a floor of 1e-8 cut nothing (12 of them: small budgets and reaches, thresholds above 0) run without one.
`--quick`: Wellington only.

Thinned 2026-12-31 (the user's choice), from 285 cases to these 32. The cases of the settings retired then went: the
relative and conserved P and their plan-based connections (closest, beststress, all, bestpair's plans), least jumping
by plans with direct crossings and the closest crossing, the touching and detour rules, the trace and trace-or-3D
orders with pooled minima and the most P, the free walk, the budget on the traces alone, 'minimum' receivers, 'area'
slip, cff_01 and shear-or-unclamping, edge midpoints, running lengths, no global checks, the friction taper, the cos²
share, dip-slip bends partly charged, an empirical P without the posterior, bends within the mapping error charged, no
cap, and the survey's records. The other rules' variations were carried over to the notebook's settings as above. The
notebook now refuses the retired settings (its asserts); Build and the reference keep their code. Their cases, and this
file's account of them and of their runs, are in the git history (before this thinning). (2027-01-01, with `LIVE`'s floor at the benchmark's 1e-7 and the most probable path stored: 32 of 32 agree,
1,371 s.)

**`mutation.py GEOMETRY_CACHE --stiff STIFFNESS_CACHE`: would the differential tests catch a bug?** Build is broken on
purpose in 106 ways, one at a time, and each broken copy must fail at least one of the differential's 32 cases. A
mutant that survives marks a rule the tests don't reach. The mutants: the search from each start (where crossings
start, the room on a landing, the budget, the whole-rupture checks, the stress results' cache, the landing's exposures,
the faults marked, the touching rule); the budget and the reach on the traces or in 3D; the exact 3D distances; the
bends within the mapping error; the dip-slip cap; the Coulomb test (its two models, the friction step, the fast median,
the sign test); the path kept for a set (the most probable, matched in the best-path pass by its total jump and P); the jump points, turn limits and global checks;
the duplicates; the jumps on the traces; the empirical P (the strike-slip share, bends and turns, the dip-slip and gap
exposures, the gap share, the length scales, the table, the stored exposures); the walk check; landings from a jump;
and the Pareto rule (its comparisons, its order, its fronts, its floor). `--only TEXT`: those whose names contain it.
Each mutant's text must occur once in Build.java.

Thinned 2026-12-31 (the user's choice), with the differential, from 318 mutants to 125 (those of the retired settings
went), then to 118 after a run on the 32 cases that stopped after 22 results: 7 left out and 6 moved. The 7 change
only the retired searches' code, which no case reaches: the trace order's queue and its floored path ending its walk
or being written (3; they survived), and the floor in trace_or_3d's writing and least searches (4). The 6 moved from
the plan-based search (explore2), which `-Dfromstart` never runs, to the from-start search's jump crossing and walk
step: the bend tolerance not at a switch, a jump's strike-slip share the landing's, no bend charged along a fault, the
first fault section's bends free, no turn charged on a jump, no gap share. Left out earlier as equivalent (each built
the same 1,637,310 rupture sets, P's and counts as Build on the whole model at the benchmark's settings, pruned at 1e-8;
the reasons are beside them in `mutation.py`): the walk step checked against the rupture without its last subsection,
its receivers the other way, the start's walk setting no labels, a walk's 3D jump not counted, the fault walked onto
not marked, and ties refused. The account of the runs before the thinning is in the git history. With the most probable
path stored (2026-12-31 late), the two mutants of the smallest-total-jump rule (the first path to arrive, the largest
total jump), whose code the empirical P no longer runs, were replaced by three of the new rule (the first path to
arrive, the smallest total jump, the path matched by its total jump alone), and the exposures mutant moved to the
empirical P's own branch: 119. Their run on the 32 cases (2027-01-01) caught 106. The 13 survivors are equivalent under the notebook's fixed rules and were left out, their reasons beside them in `mutation.py`; with each, the whole model at the differential's benchmark settings built the same rupture sets, P's and counts as without (`dev/surv/full_mut13.py`). They were: near.csv's distance alone, and the exact distance read only near the cap, for the dip-slip cap (near.csv is exact since the geometry cache code-ed31ac61); model 2 dropping the first subsection (the prefix cache serves model 2's sums, so the mutant as written changes nothing); the junction's departing edge and the jump path from the trailing edge (the mid-depth edges' branch, while JUMP_POINTS is 'upper_edge_ends'); a junction counted 0 on the traces, and the candidate radius by the 3D distance or exclusive (with every upper depth 0 a junction's trace ends are within the tolerance, and under 'trace_or_3d' a pair is a candidate exactly when its 3D distance is within the radius); and the five of the dip-slip bends as a mixture (DS_BEND_CHARGED is 1). Now 106, all caught.

When you add a rule to Build, add a mutant for it here and a differential case that catches it. A rule that acts only
at rare geometry needs a region that has it: Kaikoura (2026-12-08) for landings with both directions open, Raukumara
(2026-12-31) for subsections shorter than the stiffness patches.

**`test_geometry.py FAULT_SECTIONS GEOMETRY_CACHE`: is the geometry right?** The exact-distance primitives against brute
force; OpenSHA's edges and grid distances against the exact surfaces; Geom.java's distance pre-filter is safe; every
Kagan angle against an independent calculation; and (2026-12-18) the traces: traces.csv's ends against the geojson's,
their direction against geom2.csv's, trace_dist.csv against chords on the sphere (every pair within 15 km and 20,000
more), and never closer than the exact 3D contact.

**`determinism.py RUN_DIR`: retired 2026-12-10** (the user's choice; no longer in `the_works.py`). It rebuilt a run at 1, 2
and 7 threads and required the same set and counters; at 50 km that is several hours of single-threaded building. It
passed on every run it was used on (2026-12-07 to 12-08). The file was removed 2026-12-28 (it is in the git history).

**`audit.py RUN_DIR`: are the approximations and the rules what we think?** Where the checkup asks whether Build followed
the rules, the audit asks whether the rules hold up.
- A. Far sources: Stiff leaves out sources beyond `SOURCE_RADIUS_KM`. For a sample of switches whose rupture reaches
  beyond it, Stiff is rerun with every source (2,000 km) and the switch rescored: how far the scores move, and whether a
  decision flips. Also checks Stiff reproduces the cached pairs exactly.
- (B, the cap's friction grid, and `StiffCapProbe.java` went with the patch-pair cap on 2026-12-08.)
- D. Margins: how many decisions lie close enough to the threshold for A to flip them.
- (C, consistency, and E, position, moved to `principles.py` on 2026-12-21.)

**`principles.py RUN_DIR [--skip-build] [--keep DIR]`: do the inputs mean what each reader assumes, and do the results
depend only on what they should?** (2026-12-21; takes in the audit's old parts C and E.) Writes
`RUN_DIR/principles_report.txt`. Five parts:
1. Shared inputs and conventions: an inventory of every file Build reads (writer, frame, units; a reader not in it, or
   a file missing, is flagged); Stiff's constants as the cache states them; the run's settings; coverage (stiffness for
   every candidate landing, a Kagan angle for every pair); the frames (traces.csv against Geom2's frame recomputed;
   the frame's lengths, turns and jump angles against the sphere; true against grid north; UTM's scale; how far
   kagan_pairs.py's local frames differ); the fault model's conventions (the right-hand rule, one dip and rake per
   section, ordering, OpenSHA's dip and rake against the geojson's, upper depths).
2. Invariance of the stresses, on synthetic faults: a. position (the audit's E); b. four pairs turned, mirrored,
   re-described and given left-hand traces (the receiver's stresses must not change); c. reciprocity (Betti).
3. Invariance of the geometry caches and of Build: the Kaikoura subset with its own caches, relabelled, moved 4° west
   and turned 50°, each through the whole pipeline (Geom to Build, both jump-point rules); and the run's caches.
4. Known answers: the antiplane solution beside and below a long strike-slip fault; plane strain (two edge
   dislocations) at the end of a 200 km deep one; a thrust's continuation along strike loaded.
5. Spec against code: Build's friction-grid guards, README.md's statement of Stiff's constants; decisions near fixed
   thresholds (edge gaps, contacts, trace distances, Kagan angles, Build's jump tests within 10° of a limit, and the
   reversal symmetry of the jump tests).

It found, on its first run (2026-12-21), that OpenSHA's stiffness patches ignore DipDir: `SubSectStiffnessCalculator.
buildPatch` gives each patch the strike of the surface along the trace, in the order of its points, and dips it to
that direction's right (only the patch centre honours DipDir). The NZ fault model's traces run either way round
(DipDir as the CFM gives it), so 1,142 dipping subsections in 292 fault sections had patches mirrored about their
centres (2b: a left-hand trace changed the stresses by 40-57%). Stiff now turns them (`Stiff.java`, 2026-12-21; a new
stiffness cache, `code-0beacef2`). Other notes: OpenSHA's sphere-and-ellipsoid placement moves a turned pair's stresses
by up to 2.5%; OpenSHA's 3D distance depends on a pair's order (up to 343 m); a rupture's P can change many-fold when
a small change lets the walk build it the other way round.

**`the_works.py RUN_DIR [--quick]`: all of the above** (principles too, since 2026-12-21), with one summary in `RUN_DIR/the_works_report.txt`. It compiles
`Build.java` afresh into a temporary folder for the differential part (`scripts/classes` is only as
fresh as the notebook's last compile; on 2026-12-08 a stale copy there made the works test the morning's Build).

## Reading the reports

Each report starts with its verdict, then any FLAG lines (something to act on), then NOTE lines (worth knowing, no
action needed), then the detail. Each script exits with status 1 if it flags anything, so `the_works.py` shows it as
FAILED.

## Last results

**2027-01-02, the walk-rule benchmark `j100_c0_t135_k180_m2_e150_bestpair_pejbs15_par_wc1_jl_b3d_dc1e-06_1798799943`**
(the Kagan limit off, hidden at 180°; a crossing within the mapping tolerance in 3D only a landing, walks on the traces
only; otherwise as `..._1798712813`; x = 1e-6: 1,212,878 built, 240,436 kept).
- The notebook's checkup flagged nothing (2,716 s: the thinning's checks 2,330 s, the switches 369 s), coverage included.
- Build's heap pools' peaks summed to 1.9 GB, of 17.2 GB; the walk took 8 s; 9,093,602 routes were cut at the floor;
  53,822 ruptures were found again by a more probable path.
- Against the Kagan-180 run `..._1798779748` (the same but for 3D-only contacts as walks; 1,239,137 built): 1,212,784
  of its ruptures above the floor are built here too, 94 only here. At 1e-6, 240,425 kept in both, 3,483 only there
  (ΣP 9.56, 556 M8+), 11 only here.
- Before it, on the same code: the differential's 32 cases agree (1,295 s; the walk mutant now makes a 3D-only contact a
  walk again, 105 mutants). The mutation tests are to be rerun.

**2027-01-01, the benchmark with the P floor derived and the most probable path stored, `j100_c0_t135_k90_m2_e150_bestpair_pejbs15_par_wc1_jl_b3d_dc1e-06_1798712813`**
(the P floor the lowest cutoff, 1e-7, Build pruning there; `SEEN_LOG2` retired; each rupture stored by its most probable
path, so its total jump, which h(x) takes, is that path's; otherwise as `..._1798664729`; x = 1e-6: 778,481 built,
204,806 kept).
- Against `..._1798664729` (Build pruned at 1e-8, the ruptures up to 1e-7 set aside after it, the least-jump path stored;
  `dev/floor/cmp_floor.py`, via the intermediate run `..._1798710882`, the floor derived and the least-jump path stored):
  the same 778,481 ruptures above 1e-7 with the same P (no relative difference over 1e-12), and the same kept sets at
  1e-7, 1e-6 and 1e-5 (321,585, 204,806 and 123,406). The floor alone stored 2,601 ruptures walked the other way and
  one by another path (76,162 m of total jump, not 76,099); with the most probable path stored, 45,557 are stored the
  other way round from `..._1798710882` and 2 by another path, both 63 m longer in total jump (P 1.68e-7, kept at no
  cutoff). Every rupture's stored total jump now equals its exposures' X_SS + X_DS + X_GAP (within 0.5 m).
- The notebook's checkup flagged nothing (530 s), coverage included.
- Build's heap pools' peaks summed to 1.7 GB, of 17.2 GB (9.4 GB with the floor at 1e-8 and `SEEN_LOG2` 28); the walk
  took 5 s; 3,533,758 routes were cut at the floor; 46,643 ruptures were found again by a more probable path.
- Before it: the differential's 32 cases, with `LIVE`'s floor at 1e-7 and the reference's stored path the most probable,
  agree (1,371 s).
- After it, the mutation tests' 119 mutants on the 32 cases: 106 caught, 13 survived (29,642 s; 209 to 4,972 s a mutant,
  a survivor facing all 32 cases). All 13 are equivalent under the fixed rules (see the mutation tests above) and were left
  out: 106 mutants, all caught.

**2026-12-31, the Pareto benchmark `j100_c0_t135_k90_m2_e150_bestpair_pejbs15_par_wc1_jl_b3d_dc1e-06_1798664729`**
(the Pareto rule from each start, landings from a jump only, the walk check on model 1; the budget and reach on the
traces or in 3D; x = 1e-6: 1,197,635 built, 204,806 kept).
- The notebook's checkup flagged nothing (595 s: the thinning's checks 518 s, the switches 59 s), coverage included:
  every subsection is in some rupture of both sets. Its fs search ran on 58 starts of 50 of the sample's 586 start
  subsections (`--fs-starts 50`), for 78 sampled ruptures.
- No survey: the Pareto rule and landings from a jump make no records.
- Build's heap pools' peaks summed to 9.4 GB, of 17.2 GB; the walk took 12 s.
- The run before it on the same rules (`..._1798658995`, before the walk check's 1 km exemption) had Raukumara 25 in no
  rupture: the walk check's 74 stress stops were all there. Its checkup flagged nothing, so the coverage check was added.
- Before it, on the same code: the differential's cases as in What each check does; the mutation tests as there.

**2026-12-30, the most-P benchmark `j100_c0_t135_k90_m2_e150_bestpair_pejbs15_or3dpm_b3d_dc1e-06_1798591505`**
(least jumping from each start by the trace or the 3D jump, with pooled minima and the most P, the P search's routes
pooled into the leasts; the budget and reach on the traces or in 3D; x = 1e-6: 656,087 built, 164,540 kept).
- The notebook's checkup flagged nothing (1033 s: the thinning's checks 687 s, the switches 329 s). Its fs search ran
  on 59 starts of 50 of the sample's 616 start subsections (`--fs-starts 50`), for 87 sampled ruptures.
- The survey: the records are consistent with the run (78 s). A 7,902,548 of the 8,430,359 kept arrivals, 1,897 of the
  161,367 with P above the floor (see A; 3,521 of those have less jumping than a least there); B 86,759 (5,157 by less
  than 10 m); B2 2,802,837, none above the floor; C 10,952 detours over 10 km (the most 51.1 km); D 115,576 of the 158,183 kept multi-fault ruptures are
  one-way. The reverse ways of the 10 most probable fail the Coulomb test (3) and least jumping (7).
- Build's heap pools' peaks summed to 22.8 GB, of 17.2 GB: at the limit. 8,212,444 of the writing search's 8,430,359
  kept arrivals have P at or below the pruning's 1e-8 (followed, never written).
- Before it, on the same code: the differential's 23 cases of the pooled minima, the most P and the survey records agree (1,694 s); the mutation tests as in What each check does.

**2026-12-29, the pooled-minima benchmark `j100_c0_t135_k90_m2_e150_bestpair_pejbs15_or3dp_b3d_dc1e-06_1798540773`**
(least jumping from each start by the trace or the 3D jump with pooled minima, the budget and reach on the traces or in
3D, x = 1e-6: 403,529 built, 132,092 kept).
- The notebook's checkup flagged nothing (270 s: the thinning's checks 219 s, the switches 34 s). Its fs search ran on
  56 starts of 50 of the sample's 637 start subsections (`--fs-starts 50`), for 71 sampled ruptures.
- The survey: the records are consistent with the run (28 s). A 2,604; B 6,333 (338 by less than 10 m); B2 1,684, none
  above the floor; C 4,434 detours over 10 km (the most 41.1 km); D 94,418 of the 125,735 kept multi-fault ruptures are
  one-way. The reverse ways of the 10 most probable fail the Coulomb test (3) and least jumping (7).
- Before it, on the pooled code:
  - the differential's 9 pooled cases and every 'from each start' case with pooled minima (32) agree;
  - the 3 survey cases agree, with Build's records consistent with its output;
  - the survey's rebuilt paths equal Build's on 5,603 of 5,603 ruptures.

**2026-12-29, `the_works.py` on the own-minima run `j100_c0_t135_k90_m2_e150_bestpair_pejbs15_or3d_b3d_dc1e-06_1798531774`**
(the budget and reach on the traces or in 3D, commit 03e7f4c), without the full mutation run and the checkup: 111 min.
- Geometry 6/6 (24 s).
- Differential: 230 of 230 cases agree (96 min).
- Audit A, far sources: 0 of 783 sampled far-reaching switches flipped. The audit's bound: at most ~246 of the run's
  344,498 switch decisions (0.07%) would change with every source included. Stiff reproduced all 49,001 cached pairs
  it recomputed.
- Principles FAILED: part 3 could not run. `exact_all3.py` reads Geom's reach from `geom.log`, which part 3's pipeline
  did not write. Fixed: `principles.py` now writes it. Rerun: nothing flagged (193 s).

**2026-12-28, the trace-or-3D benchmark `j100_c0_t135_k90_m2_e150_bestpair_pejbs15_or3d_dc1e-06_1798411168`** (least
jumping from each start by the trace or the 3D jump, x = 1e-6: 455,165 built, 132,182 kept; commit 0d0fa8b): the
notebook's checkup flagged nothing (973 s); the differential's 9 trace-or-3D cases and D's 9 agree; the mutation runs
above (the trace-or-3D 14, D's 15 on 18 cases, the five moved from stale): all caught. Then `the_works.py` without
the full mutation run and the checkup (commit 1e952f9): 85 min in all.
- Geometry 6/6; differential 221 of 221 cases agree (74 min).
- Audit A, far sources: FLAG, 1 of 760 sampled far-reaching switches flipped, a switch at the threshold landing on
  Needles (subsection 1295): 2.07e-04 MPa from the sources within 150 km, -8.36e-05 with the 2 beyond. Scores move by
  median 4.1e-04, at most 4.8e-03 MPa (mean +7.1e-04), as on 2026-12-27; the audit's bound: at most ~326 of the run's
  344,481 switch decisions (0.09%) would change with every source included. Stiff reproduced all 47,430 cached pairs it
  recomputed. Audit D: 0.35% of switches lie within the largest far-source shift of the threshold.
- Principles: nothing flagged (160 s); the inventory has the exact-3D cache's `exact3_all.csv`.

**2026-12-27/28, the D benchmark `j100_c0_t135_k90_m2_e150_bestpair_pejbs15_dc1e-06_1798367058`** (least jumping from
each start, x = 1e-6: 342,445 built, 121,612 kept; commit 49cc443): D's mutants on D's 9 cases, then `the_works.py`
without the full mutation run and the checkup (the notebook's checkup had flagged nothing): 98 min in all.
- Geometry 6/6; differential 212 of 212 cases agree (67 min); D's mutants 14 of 15 caught, the survivor equivalent
  (see the mutation runs above); its replacement caught (2026-12-28).
- Audit A, far sources: FLAG, 8 of 812 sampled far-reaching switches flipped, all at one landing, White Creek
  subsection 4 (2302), whose score from the sources within 150 km is 3.05e-04 MPa; long ruptures with 4 to 19 sources
  beyond 150 km take it to between -9.6e-05 and -5.3e-04 MPa. Scores move by median 4.1e-04, at most 4.8e-03 MPa (mean
  +7.7e-04), as on 2026-12-08; the audit's bound: at most ~794 of the run's 309,543 switch decisions (0.26%) would
  change with every source included. Stiff reproduced all 49,501 cached pairs it recomputed. Audit D: 0.33% of switches
  lie within the largest far-source shift of the threshold.
- Principles: FLAG 1a, the dip-slip cap's `ds_cap_exact_dist3.csv` missing from the inventory since the cap
  (2026-12-22). Added (2026-12-28) and rerun: nothing flagged.

**2026-12-08, `the_works.py` on `j21_c0_t135_k90_m2_e150_bestpair_1796679880`** (the benchmark's knobs rebuilt with the
patch-pair cap removed: a new stiffness cache, `stiffness_fs-9c746980_r150_code-f1ed5b2a`; 265,688 ruptures, the same set
as with the cap): 48 min, every part passed except one audit flag.
- Geometry 5/5; differential 45/45 cases agree; mutation 27/27 caught; checkup nothing flagged; determinism: 1, 2 and 7
  threads give the run's set and counters exactly (535-553 ruptures stored in the other direction).
- Audit A, far sources: FLAG, 1 of 805 sampled far-reaching switches flipped, a switch at the threshold (score 1.05e-05 ->
  -8.90e-06 MPa with every source beyond 150 km). Scores move by median 3.4e-04, at most 4.4e-03 MPa (mean +6.1e-04), so
  at most ~0.16% of the run's 1,130,890 switch decisions would change with every source included (2026-12-07: 0 of 816,
  bound ~0.12%). The approximation is as small as before; the flag is a switch sampled at 0 MPa. Stiff reproduced all
  45,179 cached pairs it recomputed.
- Audit C, consistency: all pass, including the new checks that Stiff stores raw sums with no cap and that the stiffness
  cache and README.md say so. Audit D: 0.55% of switches lie within the largest far-source shift of the threshold.
- Also on 2026-12-08: builds on the new cache give exactly the sets of the scratch builds made without the cap (cff 265,688;
  shear-or-unclamping 636,654), and with the cap and without it every set is the same, at thresholds of 0 and 0.1 MPa.

**2026-12-07, `the_works.py` on `j21_c0_t135_k90_m2_e150_bestpair_1796636585`** (the user's benchmark: TOTAL_JUMP_KM 21,
DCFF_MIN_MPA 0, MAX_KAGAN_DEG 90, taper from 0.8; 265,688 ruptures): all passed in 32 min.
- Geometry 5/5; differential 37/37 cases agree; mutation 21/21 caught; checkup nothing flagged; determinism: 1, 2 and 7
  threads give the run's set and counters exactly (about 500 ruptures, 0.2%, stored in the other direction).
- Audit A, far sources: adding every source beyond 150 km moves a switch's score by median 3e-4, at most 6.8e-3 MPa,
  usually upward (mean +7e-4). No decision flipped among 816 sampled far-reaching switches, so at most ~0.12% of the run's
  switch decisions would change with every source included. Stiff reproduced all 45,613 cached pairs it recomputed bit
  for bit.
- Audit B, the cap's friction grid: `StiffCapProbe` on every receiver of the stiffness cache (2,325 receivers, 762,786
  pairs, ~23 min): Stiff's every-4th-friction test catches every pair the cap binds on (911, the cache's own count); none
  missed. The probe's output is kept beside the cache (`cap_probe_all_receivers.csv`), and the audit reads it from there;
  rerun the probe if `Stiff.java` or the fault sections change (a new stiffness cache).
- Audit C, consistency: all checks pass. Note: the junction test's edge gaps (closest approach of two edges, top to
  bottom) run continuously through MAPPING_TOL_KM = 150 m (..., 134, 146, 147 | 158, 164, ... m): 242 junction edge pairs at
  120 m, 255 at 150 m, 281 at 188 m. Trace ends that should meet do separate cleanly (8-114 m, then 230 m), which is what
  150 m was chosen on; the edges, with depth, do not.
- Found and fixed along the way: Build accepted a friction sweep beyond the stored grid (`FRICTION_MAX` > 1.0 would have
  read the next patch's values for capped pairs) and silently ignored a taper at or above `FRICTION_MAX`; it now stops with
  an error for both. The checkup did not exit nonzero when it flagged something; it does now.

**Speed (2026-12-07).** Build on the full set with these knobs, 7 threads: 5.7 s without the taper, 11.3 s with it; the
weighted median now uses one weighted quickselect and one pass instead of two selects: 8.6 s (walk 7 s -> 5 s). Build is
not the bottleneck of a run: the export (~15 s), the full-set scalars (~12 s) and the report (~1 min) are. In the checks,
the reference's weighted median dominated the checkup (half its time, a stable argsort); the plain sort gives identical
results and is 1.7x faster.
