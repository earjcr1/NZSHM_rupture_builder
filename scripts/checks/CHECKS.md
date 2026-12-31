# Checks of the rupture builder

Everything here reads the caches and runs; nothing changes a run except that each check writes its report into the
run folder. Run them from this folder (`scripts/checks/`) with the notebook's Python.

## When to run what

| When | Run | Time |
|---|---|---|
| After every build | `checkup.py RUN_DIR` (the notebook's last step, with `--fs-starts 50`) | ~1 min on a subset; ~10 on the whole model at 100 km, all cores, most of it the thinning's checks |
| After a build with least jumping by `'trace_or_3d'` and junction crossings compared as landings (none since 2026-12-31) | `survey.py RUN_DIR` | ~30 s on the whole model at 100 km |
| After changing `Build.java`, `Stiff.java`, the geometry code or a rule | `the_works.py RUN_DIR` on a fresh run | ~3 h on the whole model at 100 km (the differential ~1.6 h, the mutation runs ~1 h, the checkup from every start ~25 min) |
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
   from a jump only (`JUMP_ONLY_LANDINGS` in settings.json) a crossing within the mapping tolerance on the traces or in
   3D is a walk: no landing room, the walk check's stress test.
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

**`survey.py RUN_DIR`: which decisions look odd?** (2026-12-29, the user's.) The checkup and the differential ask
whether Build followed the rules; the survey asks where the rules themselves give results that look odd, for a person
to judge (the Wairau 2 case of 2026-12-29 was found only by comparing the 100 and 150 km runs). "Odd" has no exact
test, so the survey ranks candidates and draws them; it flags nothing about the rules. It reads Build's record of its
writing search's decisions under least jumping from each start by `'trace_or_3d'` (`-Dsurvey=FILE`; the notebook
writes `survey_records.bin.gz` in the run folder): per start and direction, each arrival kept (its departure, landing,
trace and 3D totals, the two leasts there, its P, and under the most P the most P there), each refused within
`MAPPING_TOL_KM` of a least or where no search reached the landing, and each rupture written (the arrival walked and
how far). Records version 2 (2026-12-30) hold each arrival's P as a double and the most P at its landing; version 1
is still read. Runs without the file (before 2026-12-29, or another least-jumping order) are not surveyed: since
2026-12-31 that is every notebook run, as the Pareto rule and landings from a jump only make no records.
0. The records against the run: the ruptures they rebuild (each the chain of arrivals back to its start, each section
   walked from its landing to the next departure) are the build's, by set, stored ends and length, for every rupture of
   `ruptures_all.bin` and `ruptures.bin`; the log's emitted, unique and kept-arrival counts and its survey line; each
   arrival kept meets a criterion (under the most P, its P at least the most P there, relative tolerance 1e-12, is
   one) and each refused meets none. A failure here exits 1 (the only failure).
A. Beaten: an arrival kept although other arrivals kept from the same start at the same landing have less jumping
   both on the traces and in 3D (under the most P, and more P): one arrival beats it on every count (since 2026-12-30,
   the user's; until then each count could be met by a different arrival, which under the most P, with many routes
   kept at a landing, counted 7,943,807 of the benchmark's 8,430,359 kept arrivals). The report also counts those with
   P above the floor: under the most P most beaten arrivals are routes below it, kept against leasts that the writing
   search's own routes undercut. The leasts come from the least searches (and under the most P the P search), whose drops depend on the path (the stress
   test reads the rupture so far), so a least can miss a route the writing search finds; the count of arrivals kept with
   less jumping than the least there says how often. Ranked by the summed P of the kept ruptures written through the
   arrival.
B. Refused within the mapping error: an arrival refused by less than `MAPPING_TOL_KM` over a least on its better
   criterion (a decision the traces' mapping error could flip); and B2, apart, arrivals refused where no search reached
   the landing. Ranked by the arrival's P at its landing. (Under the most P, an arrival refused for P alone is not
   recorded: the most P has no margin like the mapping error's.)
C. Detours: a kept rupture whose total jumping is well above that of another rupture built between the same two end
   subsections (the excess: the smaller of its trace and 3D differences). Ranked by the excess.
D. One way: a kept multi-fault rupture built from one end only. Most are (the stress test and least jumping are
   directional, and Build keeps each set once, by its least-jumping path): the share, and for the `--reasons` (10) most
   probable the reference's reason for not building the reverse (`checkup.check_switches` on the reversed rupture: the
   first rule it breaks; none would mean the reference's search from that end keeps it: cut at the P floor, or a
   discrepancy with Build).
`survey_report.txt` (the counts and the top `--top` cases of each), `survey.json`, and maps: `survey_A.png`,
`survey_B.png`, `survey_B2.png`, `survey_C.png` (the top `--maps` cases of each; the case in vermilion, what it is
measured against in black and blue) and `survey_sample.png` (`--sample` random others of each). Cases a person has
looked at and accepted go in `survey_accepted.json` beside the script, by check and key (A, B: start, direction,
landing, trace and 3D totals in metres; C: first and last subsection, length, totals; D: first, last, length): they are
marked and not counted as new. The differential's 'survey records' cases check the records against Build's own
ruptures on small regions (`-Dsurvey` with `survey.validate`).

**`differential.py GEOMETRY_CACHE --stiff STIFFNESS_CACHE`: does Build do what the reference does?** A second, plain
Python builder (`reference_build.py`) is run beside Build on three small regions (Wellington, lower North Island, Kaikoura) over 165
settings, each knob and fixed rule moved in turn (selectall and cff_01 since 2026-12-10; the cases of the stress jump
limit and cff_01_C removed with them on 2026-12-14; the width rule's, 2026-12-11 to 12-18, then run without it at the same
larger radii, 30-50 km, where the trace distances depart most from the 3D ones). Since 2026-12-18 both builders measure
every jump on the fault traces (trace_dist.csv): the candidates' radius, the total jump (and with it the detour rule) and
the empirical P. The running-length rules (2026-12-19; `--runlen` in the reference) have 12 cases: 9 of `DIST_KM`
'RUNNING_LENGTH' (Build's distKm 'running_length': no jump farther in 3D than the length the rupture has travelled since
its last jump of more than the mapping tolerance), under every connection and on all three regions, and 3 of
'RUNNING_LENGTH_TOTAL' ('running_length_total': than its whole length so far). Build's log counts the landings it leaves
out, which shows the rule binding (118 to 1,058,758 per bestpair case). Pruning at a P floor (2026-12-21, Build's
`-Dpfloor`, the notebook's `BUILD_PRUNE_P`; `pfloor` in the reference) has 7 cases, on all three regions, with floors that
cut a quarter to two thirds of each region's ruptures. Each is compared with the reference pruned alike (the counts
include the paths cut). It is also compared with the same Build unpruned (`prune_exact`): the ruptures must be exactly
those above the floor, with their P and exposures to the bit. The paths stored differ only by reversal (checked
2026-12-21: 61, 244 and 47 reversed in three cases, none otherwise), so the total jump is unchanged. Each case must give the
same ruptures and the same internal counts (starts, emitted, jump tests, passed), and each
rupture must be stored by a path with its smallest total jump. Under bestpair (since 2026-12-14) each rupture's relative
Coulomb probability (`ruptures_all_relp.bin`) must equal the reference's exactly: the reference scores every path it
walks (its own plans, `whole_ok`, `detour_ok`, `fits` and `pooled_median`) and keeps each set's highest. The conserved
probability (`PROBABILITY` 'conserved', Build's args 28-31, 2026-12-15; 9 cases, 2 with selectall): each rupture's P within 1e-9 of the
reference's, and 0 exactly where the reference's is 0 (the reference computes the P axes, margins, slip and shares
with the same operations, but Java's and Python's sin, cos, exp, log10 and pow may differ in the last bit). Parameter
nodes (2026-12-15, Build's arg 30 a csv; 4 cases, with 4 test nodes spread past the posterior and weights that do not
sum to 1): each rupture's P (the nodes' weighted mean) within 1e-9, and its best path's log10 P at each node
(`_pnodes.bin`, float32) within 1e-6. The empirical probability (`PROBABILITY` 'empirical', Build's args 28-32,
2026-12-16; the gap share and λ_GAP since 2026-12-17; the jumps on the fault traces since 2026-12-18 (trace_dist.csv
and the gap share from traces.csv's ends, read by each from the geometry cache; the reference keeps the 3D jumps for
older runs, `--jumps-3d`); dip-slip bends as a mixture since 2026-12-18 late (the weight on their being charged, Build's arg after the length scales, `dsb`: 0.3, 0 and 0.5; a fifth exposure, X_BEND_SS); 13 cases: Wellington, lower North Island and Kaikoura, with one
test value per length scale, all different, or the calibration's posterior): each rupture's P within 1e-9 (one value each) or 1e-6 (the posterior: Build tabulates
ln f, the reference sums it outright), its exposures (`_pexp.bin`) giving that P by the reference's own f, and with one
value each the reference's best path's exposures within 1e-9 (X_BEND_SS only where it enters P, a weight on dip-slip bends
charged below 1: at 1, a rupture walked either way over a junction has one P and two values of it, and the last bit of
X_BEND, which Java and Python may round apart, picks the path). Bends within the mapping error (`BEND_TOL` 'mapping',
Build's `-Dbendtol=mapping`, the reference's `--bend-tol mapping`, 2026-12-21): a turn A between consecutive subsections s
and j is not charged when A <= atan(TOL/L_s) + atan(TOL/L_j), L a subsection's chord; 5 cases, on all three regions, with
one value per length scale and with the posterior, dip-slip bends at 0.3 with edge midpoints, and pruned at a P floor
(2026-12-21: these 5 and 3 earlier cases, 8 of 8 agree). The dip-slip cap (`DS_MAX_3D_KM`, Build's `-Ddscap` and
`-Ddscapexact`, the reference's `--ds-cap`, `--ds-exact`; this rule 2026-12-22): a candidate left out before 'bestpair'
chooses when its dip-slip part, (1 - w) times the closest 3D approach of its two subsections, is over the cap (near.csv's
distance, or exact_dist3.py's exact one wherever it gives it, required within (1 - w) sqrt 2 km over the cap); every
other's q as without the cap (Build's and the reference's counts of those left out, and of them the rake-90 ones,
compared); 7 cases, on all three regions, at caps of 3 to 15 km, with one value per length scale and with the posterior,
pruned (prune_exact too), with free bends, dip-slip bends at 0.3, edge midpoints and the cos^2 share (2026-12-22: 42 of
42 empirical cases agree; without the cap Build's output on one thread is byte-identical to the commit before it, on
Wellington, lower North Island with dip-slip bends at 0.3 and Kaikoura at 100 km). exact_dist3.py checks near.csv
against every exact distance it writes: 0 to sqrt 2 km longer where OpenSHA calculated it in full, 0 to E where OpenSHA
may have kept its quick estimate (from 5 subsection lengths: one surface's perimeter to the other's corners and middle;
E = h_i + h_j + 0.5 km, h a quarter of the trace length plus half the down-dip width), which reads up to 3.0 km longer
(2026-12-22: Hanmer and Leader North near 30 km, found when the band assumed sqrt 2 everywhere). The cap's first rule
(2026-12-22 morning: beyond it a jump passed as strike-slip at w times its q, a sixth exposure X_CAP) is gone; the
checkup flags a run made under it. The strike-slip share (`STRIKE_SLIP_SHARE`, Build's
`-Dwshare`, the reference's `--w-share`, 2026-12-22): 'component', the default, w = |cos| / (|cos| + |sin|) of the
departing subsection's rake, in every empirical case but 2 run under 'cos2', cos^2 (the rule before: Wellington with the
posterior; Kaikoura with the posterior and the cap at 15 km) (2026-12-22: 42 of 42 empirical cases agree; under
`-Dwshare=cos2` Build's output on one thread is byte-identical to the commit before it, on Wellington, lower North Island
with dip-slip bends at 0.3, Kaikoura and Kaikoura with the cap at 15 km). The cap at 22.85 and 16.75 km (2026-12-22
pm): two Wellington cases where near.csv's distance and the exact one lie either side of the cap by more than sqrt 2
km (Wharekauhau and Aotea - Evans Bay: 24.41 km on OpenSHA's grid, 22.72 exact), which catch the mutant that trusts
OpenSHA's quick estimates within sqrt 2 km of the cap (2 of 2 agree; the 7 cap mutants then 7 of 7 caught, 1803 s).
exact_dist3.py allows near.csv to read up to 5 m short (Grampian and Stonewall: 2.1 m short at 32.45 km). Least
jumping (Build's `-Dleastjump`, the reference's `leastjump`, 2026-12-22; hardcoded in the notebook, recorded as
`LEAST_JUMPING` in `settings.json`): on entering a fault its
walks (crossings whose traces come within tol) are planned first, and no jump to a subsection their coverage (with
their walk routes') reaches; the planned jumps are then accepted in order of distance, each dropped where the coverage
so far reaches its landing with less jumping; the detour rule works per subsection, at landings only. The walk routes
are walked at plan time, each crossing checked as the build would against the rupture and the route so far, the stress
test included (2026-12-22 pm; before, found once, before the build). Build's and the reference's counts of planned
walks, jump landings left out, planned jumps dropped, and route crossings checked and refused compared; 12 cases, on all
four subsets (the West Coast from 2026-12-22 eve, its trace systems dense; its two cases with the posterior, the P
without it 4e-8 apart there on precision), under each probability, with the posterior, the cap, free bends and pruning, selectall with an 8 km
budget, minper 3 with a 110 deg turn limit, and without the global checks (2026-12-22: 10 of 10 agree, and again with
the routes checked at plan time; 2026-12-23, the touching rule off, 12 of 12; without the
rule Build's output on one thread is byte-identical to the commit before it, on Wellington with the posterior and
the cap, Kaikoura at 100 km and lower North Island). Landing room and direct crossings (Build's `-Dlandroom` and
`-Dljdirect`, the reference's `land_room` and `ljdirect`, 2026-12-22 late; hardcoded in the notebook, recorded as
`LANDING_ROOM` and `DIRECT_CROSSINGS` in `settings.json`): a plan's landing directions need room for min(minper, size)
subsections; the detour rule's coverage also takes every crossing that passes in a plan, after its planned jumps, by
distance, each skipped where the coverage so far reaches its landing with less jumping, with its walk routes. Build's
and the reference's counts of direct crossings compared; 10 cases: room alone, and with minper 3; direct crossings
without room and with it; under each probability; with the posterior, the cap and free bends; minper 3 with a 110 deg
turn limit; on all four subsets, Kaikoura at 100 km with pruning (2026-12-23: 10 of 10 agree; without the two flags
Build's output on one thread is byte-identical to the commit before it, on Wellington, Kaikoura and lower North
Island, with least jumping and without). Plus closest (Build's `-Dplusclosest`, the reference's `plus_closest`, 2026-12-23;
hardcoded in the notebook with the empirical P, recorded as `PLUS_CLOSEST`): a plan also keeps, per neighbouring fault, the
closest crossing that passes, where it is not bestpair's. Build's and the reference's counts of closest crossings
compared; 6 cases: with least jumping, room and direct crossings on all four subsets (Kaikoura at 100 km with pruning),
with minper 3, and with room alone, without least jumping (2026-12-23: 6 of 6 agree, and the 22 least-jumping and room
cases with them; without the flag Build's output on one thread is byte-identical to the commit before it, on
Wellington, Kaikoura and lower North Island, with least jumping, room and direct crossings and without). Least jumping
from each start (Build's `-Dfromstart` with `-Dfsorder=trace`, the reference's `from_start`, 2026-12-27; hardcoded in
the notebook with the empirical P, recorded as `FROM_START`). It replaces least jumping's plans, direct crossings, the
closest crossing and the detour rule, and the touching rule is off. There are no plans. From each start subsection and
direction, a best-first search takes every crossing that passes. It keeps a landing only where no kept rupture from that
start reaches its subsection with less total jump on the traces, by landing there or by landing earlier on its fault and
walking on. Exact ties are kept, and paths at or below the P floor are followed but not written. Build's and the
reference's counts of arrivals taken from the queues and dropped are compared. 9 cases:
- on Wellington: room alone; with the posterior, the cap, free bends, pruning at 0.01, minper 1 and a 0.01 MPa
  threshold; selectall with an 8 km budget and a 90° Kagan limit; minper 3 with a 110° turn limit; without the global
  checks;
- the benchmark's settings (the posterior, the cap at 15 km, free bends, pruning at 1e-8, selectall, 100 km) on
  Wellington, the West Coast and lower North Island;
- Kaikoura with the posterior, the cap, free bends, pruning at 1e-4, selectall and a 50 km budget.

(2026-12-27: 9 of 9 agree.) Before that, Build was run against the prototype (`dev/trace_sys/proto_d/`, outside the
repo) on the three subsets, under each of the three route orders: identical sets, P within 1.6e-7, and equal least
total jumps and tests. The prototype was run against a brute force on Wellington, which enumerates every path and then
applies the least-jump rule: identical. `--quick`: Wellington only.

**Least jumping from each start, trace or 3D** (2026-12-28, the user's; Build's `-Dfsorder=trace_or_3d`, the notebook's
`LEAST_JUMPING_BY`): a landing is kept where the route's total trace jump is at most the least there, or its total exact
3D jump (0 within the mapping tolerance) at most the least there, each least from its own search from the start (the
'trace' search, and the same by the 3D jump alone; a criterion counts only where its search reached the landing); a third
search writes. The reference (`fs_search`, `_fs_pass`) does the same three searches, reading the exact distances
(`exact_all3.py`'s, from the cache beside the geometry cache, `caches.exact3_file`) itself. Every search's arrivals and
drops, and the writing search's kept by each criterion and dropped where neither search reached, are compared. D's 9
cases again under it (2026-12-28: 9 of 9 agree, after a fix to the reference: its exact 3D list was not filtered with
its other candidate lists by the dip-slip cap; D's own 9 still agree).

**The jump budget and the reach on the traces or in 3D** (2026-12-29, the user's; Build's `-Dbudgetby=trace_or_3d`, the
notebook's `JUMP_BUDGET_BY`, under least jumping by 'trace_or_3d'): a crossing is refused only where the rupture's total
jump would exceed the budget both on the traces and in 3D (the exact distances, 0 within the mapping tolerance, as the 3D
search counts them), and a landing is a candidate within the reach on the traces or in 3D (the exact distance). The
reference (`fits` with the 3D total, `fs_crossings`; its candidate lists) does the same, and the checkup's switch checks
keep the 3D total beside the trace total. 9 cases (`budgetby='trace_or_3d'`): Wellington with the reach binding (15 and 8
km, no budget) and the budget binding (8 and 12 km), the west coast at 30 km (Alpine dips), and the benchmark's settings
on Wellington, the west coast, the lower North Island and Kaikoura. Since 2026-12-29 the geometry cache lists its pairs by
exact 3D distance (`exact_all3.py`, from OpenSHA's list out to the reach plus the most OpenSHA's estimate reads long), so
`test_geometry.py` part 3 also checks that near.csv's distances are `exact3_all.csv`'s, within 2 m of `contacts.csv`'s,
that Geom's reach covered every pair within the cache's reach, and that no pair is further apart in 3D than on the
traces (in metres, as Build rounds them; every subsection reaches the surface). So the rule is in effect a budget and a
reach in 3D, and the mutant 'the 3D total alone' is equivalent.

**Pooled minima** (2026-12-29, the user's; Build's `-Dfspool`, the notebook's `LEAST_JUMPING_MINIMA = 'pooled'`, under
least jumping by 'trace_or_3d'): each least is the smallest over the routes the searches follow (each search records
both totals of every route it follows), and a least that no route the writing search follows attains is counted. 9
cases (the trace-or-3D cases with pooling, and the benchmark's settings on Wellington, the west coast, the lower North
Island and Kaikoura), and every 'from each start' case with pooled minima.

**The most P** (2026-12-30, the user's; Build's `-Dfspmax`, the notebook's `LEAST_JUMPING_MAX_P`, under pooled
minima): a third search from each start, after the two least searches and before the writing one, best-first by the
route's P at its landing, drops an arrival whose P is below the most P at its landing so far (by landing on it, or
earlier on its fault section and walking on), and writes nothing. The most P at a subsection is pooled over the routes
the trace, 3D and P searches follow, and the writing search also keeps an arrival whose P is at least it (relative
tolerance 1e-12). The P search's routes count toward the leasts too: it records both totals of every route it follows,
pooled into the leasts before the writing search, so a landing is refused only where routes from the start reach it
with less jumping on the traces, less in 3D and more P. (Without that pooling, the first version, the survey's A
counted 1,325,402 of the whole model's 1,808,895 kept arrivals, 557,131 of them below a least. With it, the arrivals
that one other kept there beats on all three counts fell from 401 to 3 on Wellington, 2,894 to 1,157 on the lower
North Island and 19 to 5 on the west coast, and from 29,536 to 9,858 of those above the pruning P on the whole model.)
The reference (`fs_search`'s 'most_p' pass, `fs_pmax`) does the same, with P from its own exact posterior (Build's is
interpolated in a table, to about 1e-7 relative), so a near-tie in P could split the two: none has in the cases. Its
counts (the P search's arrivals and drops, the subsections where the other searches raised the most P, those where
the P search's totals were below both other searches', the arrivals kept by P alone, the most P no followed route
attains) are compared. 9 cases (copies of the pooled ones with `fspmax`), and 2 survey-record cases (Wellington, the
lower North Island at the benchmark's settings): all 11 agree, as do the 9 pooled cases and the other 3 survey-record cases (23 cases in 1,694 s, on the final code).

**The writing search at the floor** (2026-12-30): under `'trace_or_3d'` the writing search neither writes nor follows a
route at or below `-Dpfloor` (the least and P searches still follow theirs), and under `'pareto'` the one search does
the same, which is exact there: a route at or below the floor cannot dominate one above it. 41 cases of least jumping
from each start: all agree (4,354 s).

**The walk check and landings from a jump** (2026-12-30, the user's; Build's `-Dwalkcheck`, the notebook's
`WALK_CHECK`, and `-Djumpland`, hardcoded in the notebook since 2026-12-31): every step along a fault section passes the
turn and Kagan checks against every subsection so far and the stress test on the next subsection (model 1, or both
models; model 1 alone from a one-subsection rupture). A step between subsections whose centroids lie within 1 km
(`WC_NEAR_KM`, half the stiffness's 2 km patch; the reference's `wc_near_steps`) is not stress-tested (2026-12-31). A
crossing within the mapping tolerance on the traces or in 3D is a walk: never compared, without landing room, and
stress-tested as a walk step. The reference (`walk_step_ok`, `walk_stress`, `jump_land`) does the same, and the walk
check's counts (steps, turn or Kagan stops, steps without receivers, stress stops, steps not stress-tested) and the
walks followed across junctions are compared. 14 cases: each alone and both together, with and without the most P,
under `'trace'` and `'trace_or_3d'`, and at the benchmark's settings on Wellington, the west coast, the lower North
Island and Kaikoura: all agree (12 in 2,432 s, 2 before them).

**The Pareto rule** (2026-12-30/31, the user's; Build's `-Dfsorder=pareto`, the notebook's `LEAST_JUMPING_BY`): one
search per start, best-first by P at the landing (ties by the trace total, then the 3D total, then the order queued). A
landing is refused where a route on its subsection's front has at least its P, no more trace jump and no more 3D jump,
and is better on one. The fronts hold the routes not dominated, set at a landing and along the walk on from it; a route
weakly dominated by one already there is not added, and one added removes those it weakly dominates. A route at or
below the floor is neither written nor followed. The reference (`fs_search`, `fs_order='pareto'`) does the same, and
Pareto's counts (arrivals taken, refused) are compared. 14 cases: the trace-or-3D cases' variations under Pareto, with
the walk check and landings from a jump, and the notebook's configuration at the benchmark's settings on Wellington,
the west coast, the lower North Island and Kaikoura: all agree (1,562 s).

**Raukumara** (2026-12-31; `scripts/subsets/subset_raukumara.txt`, the 15 fault sections within 30 km of Raukumara 25,
whose two 0.93 km subsections' 2 km patches overlap each other's centres): 4 cases, the walk check on model 1 with
landings from a jump under `'trace_or_3d'` and `'pareto'`, both models under `'pareto'`, and minper 1, thr 0.01. Each
steps between the two (the walk check's count of steps not stress-tested) and writes Raukumara 25. The three at the
benchmark's settings are pruned at 1e-4, not 1e-8, so that the floor cuts something there (at 1e-8 the meta-check
"pruning: nothing at or below the floor" failed them). All 4 agree, as do the other 28 walk-check, landing and Pareto
cases on the final code.

**`mutation.py GEOMETRY_CACHE --stiff STIFFNESS_CACHE`: would the differential tests catch a bug?** Build is broken on
purpose in 318 ways (the empirical P's strike-slip share, gaps (every mechanism's, 2026-12-19), bends (every mechanism's), the mixture of dip-slip bends (its strike-slip exposure, weights, branch, stored exposures and argument), turns, exposures, length scales,
table and stored exposures, and its gap share's angle, power, sign, direction, path and weight; (2026-12-18) the jumps
on the traces: the candidates' jumps 3D and 0 at a junction (as before), a junction counted 0 although its traces are
apart, the radius by the 3D distance or exclusive, the mapping tolerance not applied, the distance truncated, the trace
ends swapped, the gap share's path to the wrong trace end or from the mid-depth edges; the conserved P's margin, slip, area, options, shares and budget; its parameter nodes' weights,
normalisation, pairing, factors and stored path; an off-by-one, a flipped edge, a rule switched off, the taper's weights shifted, the fast sign test one friction value short, the landing's receivers run the wrong way, selectall's budget skipped, cff_01 without the shared friction, the fast cff_01 test's counts and ties off by one, the cached source sums, bestpair ranked by the old score or by model 2, an undecided comparison ranked by the test's own score, ...), one at a time, and each broken copy must fail at least one differential case. A mutant that survives marks a rule the tests don't reach. (Last full run 2026-12-18, on 69 cases: 129 of 132 caught, ~51 minutes. The three survivors are the relative P's (`PROBABILITY` 'relative', no longer the default): the options compared at a switch include jumps to faults already in the rupture, jumps the whole-rupture checks refuse, or jumps the detour rule refuses. Run against all 114 differential cases they still survive, and there is no record of their being caught before (a targeted run on 2026-12-15 left them surviving too). They change only the best option's score that the relative P divides by; a case with such an option scoring highest at some switch is still to be found. Targeted runs on 2026-12-19, on 72 cases, of the empirical-P mutants (`--only 'Empirical P'`): the 27 then (the five for the mixture of dip-slip bends among them), 27 caught, ~21 minutes; and, with every mechanism's gaps charged LAM_GAP, the 29 (two new for the gap rule), 29 caught, 1288 s; and, on 81 cases
(the 9 running-length ones added), the 11 running-length mutants of the first rule (the whole length so far), 11 caught,
1747 s; and, on 84 cases, the 15 of both rules (`--only 'Running length'`: the rule off, the length without the departing
subsection or with the landing one, the jump on the traces, the two rules swapped, the stretch never restarted, restarted
at a junction too, or restarted without the landing subsection, the whole length on the current fault only, the plan
measuring every departure at the fault's entry, the rule applied after bestpair's choice, beststress and closest/all
without it, the lengths from the wrong column, the candidates' reach not the budget), 15 caught, 2012 s. And on 2026-12-21, on 111 cases, the 6 for the bends within the mapping error
(`--only 'Bend tolerance'`: the tolerance ignored, the departing subsection's term alone, subtracted from every turn
rather than a threshold, doubled (each of the four ends 150 m off), not applied at a switch, not along a fault), 6
caught, 2286 s (1841 s of it the references). A
mutant may now be several edits (a list), for a bug that moves a rule from one place to another. Before: 2026-12-14, on 54 cases, 80 of 81 caught; the survivor broke a code path that had become unreachable, and was retargeted to the cached-sums path and then caught on its own (by the 'minimum' landing case). Two mutants that cannot change a result on real stress values were taken out earlier, with the reason in mutation.py.)
Least jumping (2026-12-22): its 26 mutants on its 10 cases, 17 caught; the 9 survivors also survived the two West
Coast cases, and on the whole model (the benchmark's settings, the touching rule then on) each built the same rupture
sets as Build, so none made a difference there (to be checked again with the touching rule off). The touching rule's
deprecation under least jumping (2026-12-22 late): its 2 mutants (the rule applied again; the old lookup) caught.
Landing room and direct crossings (2026-12-23): their 10 mutants on their 10 cases, 7 caught (893 s). Survivors: a
plan's scores without room while its candidates still need it, which cannot change a result under LANDING_RECEIVER
'subsection' (both landing directions share one receiver, and no case runs 'minimum' with room); direct crossings'
ties skipped; and directions failing the whole-rupture checks counted, through the score they share with the other
direction. The last two need geometry the cases lack.
Plus closest (2026-12-23): its 8 mutants on its 6 cases, 6 caught (504 s). Survivors: ties in jump distance going to
the last crossing, and directions failing the jump tests kept in the closest crossing's entry; on the whole model (the
benchmark's settings) each built the same 2,987,220 rupture sets as Build, so neither makes a difference there.
Least jumping from each start (2026-12-27): its 15 mutants on its 9 cases, 14 caught (1212 s). The survivor, path[1]'s
fault left marked after each arrival (`q=1` to `q=2` in `fsSearch`'s reset), is equivalent: path[1] is always on the
start's fault, which stays marked through the start's search, since no crossing from a lone first subsection passes the
stress test (`passes()` fails it, there being no second model; 0 of the benchmark's 342,445 ruptures jump straight
after their first). On the whole model with the benchmark's settings it built the same 342,445 ruptures as Build, with
the same P and exposures and the same counts (2026-12-28, `dev/mut_fs/whole_model.sh`). It was replaced by the bug it
aimed at, the landing's fault left marked after its arrival (the reset stopping one short): caught, by the first
case (224 s).
Trace or 3D (2026-12-28): 14 mutants (each criterion never met, met where its search did not reach, its ties; the 3D
search's order, drop key, least key and walk on; the least searches writing; the minima's reset; the 3D jump summed; the
tolerance), on its 9 cases: all 14 caught (13 in 2359 s, the tolerance's in 584 s). The three D mutants on lines this
rule changed were moved to their new text, and D's 15 mutants rerun on all 18 cases of least jumping from each start
(D's 9 and these 9): all caught (1220 s).
Four older mutants had stopped matching Build.java, their lines changed by later rules; moved to the current text
(2026-12-28), the bend tolerance's along a fault split in two, its line now in both walks (the walk with plans and the
walk from each start). The five, on 9 cases chosen for their rules (`dev/stale_mut/mut_stale.py`): all caught (344 s):
the touching rule under least jumping by 'least jumping', the walk with plans' by 'empirical, bends within the mapping
error free', the walk from each start's by its from-each-start case with free bends, bestpair's worst pair and the
detour plan's pop by 'empirical, bends within the mapping error free'. Every mutant's text now occurs once (259).
Budget and reach on the traces or in 3D (2026-12-29): 6 new mutants (the budget on the traces alone, both totals needed,
the 3D total before this jump, the 3D total alone; the reach on the traces alone, the swapped pair's near.csv distance)
and the four moved to the lines this rule changed (from each start without the budget, without the whole-rupture checks;
the radius by the 3D distance, the radius exclusive), on the rule's 9 cases and 4 others (`dev/adopt_eb/mut_eb.py`): 8
of 10 caught. Survivors: the 3D total alone, equivalent (no pair further apart in 3D than on the traces, now checked by
`test_geometry.py`), replaced by the 3D total with this jump's trace distance: caught by the cumjump 8 case (22 s); the
radius exclusive, equivalent under this rule (a pair at the reach on the traces is within it in 3D) and still caught in
trace mode by 'lower NI conserved (dist 21, …)', as before (26 s). Every mutant's text occurs once (265).
Most P (2026-12-30): 18 new mutants (the P search's routes not pooled into the leasts, its trace or its 3D totals not, its totals set at the landing only, a subsection only it reached not reset; no arrival dropped in it, its ties dropped, its order by the trace or by the least P first, it writing ruptures, it run before the 3D search; the bar from the P search alone, set at the landing only; the writing search not keeping by P, keeping only above the most, within 1e-3 of it; the most P not reset between starts; a landing only the P search reached counted as unreached), 2 moved to the lines it changed, and 5 stale since 3829a59 (the survey's records, the pooled reset) moved to the current text. With the rest of least jumping from each start, 53 mutants on its 50 cases (`dev/pmaxdef/run_mut.py`): 51 caught (11,734 s). Survivors: 'a landing only the P search reached counted as unreached' is equivalent (`-Dfspmax` needs `-Dfspool`, and every subsection the P search reaches enters the pooled leasts, so the least trace jump is set wherever the most P is); replaced by 'the drops at landings no search reached not counted', caught by 'lower NI benchmark settings: from each start, trace or 3D (…)' (510 s; that count is 0 in the pooled cases on Wellington and the west coast). 'Ties dropped in the P search': no arrival in the P search ties bitwise with the most P at its landing on Wellington, the west coast or the lower North Island at three settings each (`dev/pmaxdef/tie_hunt.py`), so the tie rule decides nothing there; left out. Every mutant's text occurs once (289).
Pareto, the walk check and landings from a jump (2026-12-31): 34 new mutants (the writing search's exact pruning: crossings at or below the floor queued, walks on past it, the floor cutting the least searches' walks or crossings; the walk check: the step not checked, without its turn and Kagan checks or its stress test, model 2 under 'model1', both models from a one-subsection rupture, the rupture it is checked against, its receivers, the 1 km exemption off or inverted; landings from a jump: a walk across a junction compared, a walk only within the tolerance on the traces or on both, its room, its stress test, the start's walk, its 3D jump, its fault marked and unmarked; Pareto: no arrival refused, ties refused, P, the trace or the 3D total not compared, the trace order, the fronts set at the landing only, a route with less P held, the fronts not reset between starts, the totals swapped, walks not cut and crossings queued at the floor), and 2 moved to the lines Pareto changed. With the 3 old pruning mutants their prefix took in, 39 on the 32 walk check, landing and Pareto cases (`dev/pareto/run_mut.py`): 30 caught (10,198 s). Survivors: the 3 old pruning mutants are on the plan walk, which least jumping from each start never runs; caught by 'empirical, pruned at 0.01' (`dev/pareto/run_mut2.py`, 24 s). The other 6 each built the same 1,637,310 rupture sets, P's and counts as Build on the whole model at the benchmark's settings (pruned at 1e-8; `dev/pareto/full_mut_bench.py`): the step checked against the rupture without its last subsection (that subsection is the step's neighbour, which shares its mechanism, and no neighbours turn more than 66.2 deg, Grampian, under every turn limit used), replaced by the step checked against the first subsection only, which changes 1,273 sets on the whole model and is caught by 'walk check model1: benchmark settings' (132 s); the step's receivers the other way (both directions share one receiver under 'subsection'); the start's walk setting no labels (they are on the start's own section, which no route returns to); a walk's 3D jump not counted (it is 0: no pair is further apart in 3D than on the traces); the fault walked onto not marked (no case has a later fault crossing back to it); and ties refused (no bitwise ties in the cases). These five are left out. Every mutant's text occurs once (318).
When you add a rule to Build, add a mutant for it here and a differential case that catches it. A rule that acts only
at rare geometry needs a region that has it: Kaikoura was added (2026-12-08) because Papatea -> Fidget and Leader:
South -> Central are the only landings in the 387k set with both directions open and different receivers under
LANDING_RECEIVER 'minimum'; without them four landing mutants survived.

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
