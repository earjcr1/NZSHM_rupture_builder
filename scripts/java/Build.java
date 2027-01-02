// All-at-once rupture build (2026-12-07, the user's rules). A rupture is a single strand: contiguous runs of subsections
// on fault sections (parents), joined by fault switches. It starts at any subsection in either direction, grows freely
// along its fault, and at any subsection may switch to a candidate landing subsection j (with a continuation direction)
// on a fault it has not visited: within DIST km (15 by default) on the fault traces (2026-12-18; before, OpenSHA's 3D
// surface distance, near.csv; see JUMP DISTANCES); the jump vector
// less than MAXPATH from the pre-jump direction, and less than 90 deg from the post-jump direction (no pivot); post-jump
// direction less than MAXTURN from the pre-jump direction (JUMP POINTS, below: since 2026-12-20, the user's rule, the
// vector from the departing subsection's leading upper-edge end to the landing's trailing upper-edge end, the directions
// along the upper edges, MAXPATH 90, both vector tests skipped where the two ends come within TOL km; before, the leading
// edge midpoint -> landing trailing edge midpoint at mid-depth, MAXPATH = MAXTURN, both vector tests skipped at a junction,
// where the leading and trailing edges (each top to bottom) come within TOL km of each other (exact, edge_gaps.csv)); a
// landing subsection with both its ends refused is no candidate; and the Coulomb test: pooled median over receiver patches x friction 0..muMax (1.0 in the notebook; optionally tapered) of the dCFF
// from 1 m slip on every subsection so far > THR MPa (0.1 by default), and also without the last subsection (a jump right after a
// rupture's first subsection therefore fails: option 1, the user's choice). At least 2 subsections. (-Dslip=area, 2026-12-21:
// each model's sources slip by the average slip of a rupture of their area in place of 1 m; STRESS SLIP below.)
// JUMP DISTANCES (2026-12-18, the user's choice): a jump's distance, for the candidates (DIST), the total jump
// (totalJumpKm) and the empirical probability, is its distance on the fault traces: the closest approach of the departing
// and landing subsections' surface traces in map view (trace_dist.csv, exact_geometry.py), 0 within TOL, as Biasi &
// Wesnousky and Rodriguez Padilla et al. measured steps and gaps. The junction and touching tests and the turn tests stay
// in 3D (edge_gaps.csv, contacts.csv; the edge midpoints at mid-depth), and 'closest' still picks the pair closest in 3D
// (near.csv). Before, all were 3D (near.csv's OpenSHA surface distance), and a junction counted 0 toward the total: it now
// counts its traces' distance, 0 only where they meet. The traces' distance is never shorter than the 3D one (the surfaces
// hold the traces), so near.csv (3D, to NEAR_KM) holds every pair within DIST on the traces while DIST < NEAR_KM - 1.
// RUNNING LENGTH (2026-12-19, the user's rule; distKm 'running_length', the notebook's DIST_KM 'RUNNING_LENGTH'; revised
// that evening): no jump farther, in 3D (near.csv), than the length of fault the rupture has travelled since its last jump:
// the summed trace lengths (geom.csv lenkm) of its subsections from the landing of its last jump of more than TOL on the
// traces (one that counts toward the total: a junction within TOL does not end the stretch) to the departing subsection,
// included; before its first such jump, from its start. distKm 'running_length_total' (the rule of that afternoon): against
// the whole rupture's length so far. A landing beyond it is left out before 'bestpair' (and 'beststress') choose a fault's
// landing, as if it were not a candidate at that departure; the candidates' reach DIST is then the total budget
// (totalJumpKm, required).
// MINPER (2026-12-07, the user's choice, default 2): at least that many subsections in every fault cluster (all of a
// smaller fault): no switch, and no rupture recorded, until the current cluster has it.
// CONNECTION 'closest' (2026-12-07, the user's choice; the notebook's default is now 'bestpair'): one connection per pair of faults and direction of
// travel on the departing fault: the closest subsection pair (OpenSHA 3D distance) that passes the turn tests, exact ties
// all kept; the Coulomb test still applies to it in each rupture's context. CONNECTION 'all': every passing landing.
// CONNECTION 'bestpair' (option 1, 2026-12-07, the user's choice): on entering a fault, per neighbouring fault, only the departure
// point and landing with the highest model 1 pooled median (the 'cff' score) over every departure point ahead, among the
// landings that pass the stress test (both models). Since 2026-12-14 (the user's choice): ranked by model 1 alone (model 2
// is only a check; before, by min(model 1, model 2)), and by the 'cff' score whatever the stress test ('cff_01' and
// 'shear_or_unclamping' only pass or fail a landing; before, each ranked by its own score).
// MAXKAGAN (2026-12-07, the user's choice 90): a switch only between subsections whose double couples differ by at most
// this Kagan angle (kagan.csv; within a fault the angle is 0, one mechanism per fault section).
// NOINDIRECT (2026-12-07, the user's request): no two non-consecutive faults of a rupture may touch (exact surface distance <= TOL,
// contacts.csv): a rupture may not leave a fault and later land on one touching it, when it could have continued directly.
// And no detour (2026-12-14, the user's choice; no free parameter; under 'bestpair' only): a landing on j is refused when
// some fault the rupture has left had, in the plan made on entering it, a crossing to j's fault shorter than the jumps
// taken from that fault's departure to j, this one included (as the total counts them: 0 at a junction). The crossing's
// distance: the shortest of its planned directions that pass the whole-rupture checks (direction, Kagan, no indirect paths). A direct route bestpair would have allowed, shorter: no detour.
// LEAST JUMPING (2026-12-22, the user's choice; -Dleastjump, under 'bestpair'): a rupture may not land on a subsection with
// more jumping than another route would need to reach it, walking along traces within TOL of one another included; the
// detour rule then works per subsection (LEASTJUMP below).
// THE TOUCHING RULE DEPRECATED (2026-12-22, the user's choice): under least jumping, non-consecutive faults may touch.
// The rule counted a contact anywhere along two fault sections (3D, within TOL) as a free direct route, without the
// build's checks; per subsection it would refuse nothing at the benchmark's settings, the other rules already keeping a
// rupture's non-consecutive faults' subsections apart. Checkup flags any rupture whose own subsections touch.
// LANDING ROOM (2026-12-22, the user's choice; -Dlandroom, 'bestpair'): a plan chooses only landings with room for
// min(MINPER, size) subsections ahead; before, a landing that ends its rupture could be a fault pair's one crossing.
// DIRECT CROSSINGS (2026-12-22, the user's choice; -Dljdirect, under least jumping): the detour rule counts every
// crossing from a fault the rupture has left that passes there (the whole-rupture checks, the stress test, room), not
// only the one per neighbouring fault its plan chose: a rupture may not jump two strands over and one back when one
// jump would have reached the same subsection with less jumping.
// PLUS CLOSEST (2026-12-23, the user's choice; -Dplusclosest, 'bestpair' with the empirical P): a plan also keeps, per
// neighbouring fault, the closest crossing that passes (the same tests as bestpair's choice), beside bestpair's most
// stress-compatible one. Under least jumping, bestpair's is then dropped wherever the closest reaches its landing with
// less jumping.
// LEAST JUMPING FROM EACH START (2026-12-23, prototyped; the benchmark's from 2026-12-27, the user's choice: option D of
// docs/PLANNING_ALTERNATIVES.md; -Dfromstart, 'bestpair' with the empirical P and no indirect paths): no plans, so no
// bestpair choice of one landing per neighbouring fault, no plus closest, no detour rule and no touching rule. From
// each start subsection and direction, every crossing that passes the build's checks (the jump tests, turn and Kagan
// against the whole rupture, the stress test, room on the landing, the budget, the dip-slip cap) is a candidate, and a
// landing is kept only where no kept rupture from the same start reaches its subsection with less jumping (on the
// traces, as the total counts it; -Dfsorder): by landing on it, or by landing earlier on its fault section and walking
// on. Landings only; exact ties kept. Replaces -Dleastjump, -Dljdirect and -Dplusclosest (FROMSTART below).
// (2026-12-28, -Dfsorder=trace_or_3d, the user's) or kept where its total 3D jump (exact, 0 within the tolerance) is at
// most the least 3D jump there (FSORDER below).
// RELATIVE COULOMB PROBABILITY (2026-12-14, the user's definition; under 'bestpair'): computed in the walk, for the
// thinning. At every step where a switch is allowed (as for a jump: the cluster has its minimum, two subsections in all),
// the options are continuing to the next subsection along the fault, where it passes the stress test, and the jumps this
// fault's plan takes from here (those the walk takes: unvisited fault, the whole-rupture checks, the detour rule, the
// budget), each scored by model 1's pooled dCFF median (continuing: the next subsection's; a jump: its plan's score). The
// step's P: the option taken's score over the best option's; continuing that fails the test: 0. Elsewhere, and continuing
// along the rupture's first fault section, 1. A path's P: the product over its steps; a rupture's (a set of subsections):
// the highest over the paths that build it (its stored order, its reverse and any other the walk takes). Written beside
// the output, one big-endian double per rupture in its order (OUT with .bin replaced by _relp.bin). Paths whose P is
// already 0 skip the options' scores (their extensions are 0 too).
// CONSERVED PROBABILITY (2026-12-15, the user's request to try it; arg 28 'conserved', default 'relative' above; args 29-31:
// the section areas file (section_areas.py: id,area_km2), M0 (MPa), the prestress dsig (MPa)). Written in place of
// the relative P (the same _relp.bin), at the same steps, over the same options. Each option's passing probability
// q = 1 - exp(-v slip / (M0 + dsig margin)) (0 where v slip <= 0): v its model 1 pooled dCFF median per metre of slip (the
// score above), slip the rupture so far's average slip from its area (10^(1.5 M + 9.05) / (3e10 A), M = log10 A + 4.2),
// margin how much less the departing subsection's prestress drives the receiver along its slip than it drives the departing
// subsection itself: the prestress a single compression along the departing subsection's P axis, P = (n - u)/sqrt(2) (n its
// normal, u its slip vector), with (sigma1 - sigma3)/2 = 1, so the shear it resolves on a plane (normal n', slip u') along
// u' is -2 (P.n')(P.u'), 1 on the departing subsection's own plane: margin = 1 + 2 (P.n')(P.u'), 0 to 2 (0 along a fault:
// one mechanism per fault section). (Phi 0, no sigma2, and friction 0, sigma1 on the P axis: the user's choice 2026-12-15;
// phi 0.1 and mu 0.6 until then. The bends fit as well, AIC 610.5 against 609.6, and nothing is left to choose.)
// A landing fault is one option, whichever direction the rupture takes
// on it; continuing along the fault another, scored 1 on the rupture's first fault section, and 0 where it fails the
// stress test. The options share the chance of going on, 1 - prod(1 - q), in proportion to q; stopping is free (the
// inversion sets how far a rupture runs along a fault). Where the walk has no jump option, continuing counts 1 (0 where it
// fails the test off the first fault section), as for the relative P. Calibrated 2026-12-15 on Biasi & Wesnousky's steps
// and bends: M0 0.87 MPa (steps, margin 0); dsig 8.75 MPa (strike-slip bends: 7.5 MPa with sigma1 at friction 0.6's optimal
// angle, whose strike-slip margins are sqrt(1 + 0.6^2) times these, so the strike-slip q are unchanged).
// PARAMETER NODES (2026-12-15, the user's request to propagate the uncertainty of M0 and dsig): arg 30 a csv of
// node,M0_MPa,dsig_MPa,weight (nodes 0, 1, ...; weights > 0, normalised to sum 1) in place of args 30-31. Each path then
// carries one P per node (the same walk, each node's own q at every step), and its P is their weighted mean; a rupture's P
// (the _relp.bin) the highest mean over the paths that build it. With more than one node, that path's P at each node is
// written beside it (OUT with .bin replaced by _pnodes.bin: per rupture, in its order, one big-endian float per node,
// log10 P, -Infinity for 0); among paths of equal mean, the larger node vector (as written, node 0 first) is kept. One
// node (args 30-31, or a file of one row) gives the P above, to the bit.
// EMPIRICAL PROBABILITY (2026-12-16, the user's choice: passing probabilities from Biasi & Wesnousky's (and Rodriguez
// Padilla et al.'s) observations by curves fitted to them, no stress model; arg 28 'empirical', arg 29 the length scales'
// posterior, a csv of param,lambda,weight (param lam_ss_km, lam_ds_km, lam_bend_deg or lam_gap_km; scripts/calibration/
// empirical_posterior.py), or args 29-32 LAM_SS (km), LAM_DS (km), LAM_BEND (deg), LAM_GAP (km), one value each). Written
// in place of the relative P (the same _relp.bin). Every step of the walk, each subsection boundary the rupture crosses,
// passes with
//   q = exp(-w (1 - g) d/LAM_SS - g d/LAM_GAP - (1 - w) (1 - g) d/LAM_DS - A/LAM_BEND),
// w the departing subsection's strike-slip share (mech.csv's rake; -Dwshare, 2026-12-22: 'component', the user's choice,
// |cos rake| / (|cos rake| + |sin rake|), the slip vector's strike-slip component over the sum of its two components;
// 'cos2', cos^2(rake), before), d the jump distance in km on the fault
// traces (2026-12-18, the user's choice, as Biasi & Wesnousky and Rodriguez Padilla et al. measured their steps and gaps:
// trace_dist.csv's closest approach of the two subsections' surface traces in map view, 0 within TOL; 0 along a fault: as
// the total jump counts it (JUMP DISTANCES); before, near.csv's 3D distance, 0 at a junction), g the jump's gap share (2026-12-17, the user's choice: strike-slip steps and
// gaps apart, blended by angle): cos^2 of the angle between the departing subsection's direction of travel and the jump
// path, in map view, from its leading trace end to the landing's trailing trace end (traces.csv; 2026-12-18; before, from
// edge midpoint to edge midpoint at mid-depth, the candidate test's path), 0 at 90 deg or more (a jump straight ahead,
// between faults end to end, a gap; sideways or back, between overlapping faults, a step); A the turn (degrees) between the departing subsection's direction of travel and the next
// one's, charged whatever the mechanism (2026-12-17, the user's choice: dip-slip bends as strike-slip ones; before, w A,
// dip-slip bends passing, as B&W 2017 find no trend with angle for them); with -Dbendtol=mapping (2026-12-21) 0 where the
// turn is within the mapping error, atan(TOL / L) of each subsection's chord L (see BENDTOL). DS BENDS (2026-12-18 late, the user's choice: 50/50
// between the two): an optional argument after the length scales (arg 30 after a posterior, arg 33 after four values; 1 when
// absent) is the weight EBC on dip-slip bends charged; the rest is on their passing, the bend term then w A (the departing
// subsection's w). One choice for the whole model, so a path's P is its mean over it too: f_BEND(X_BEND) is replaced by
// EBC f_BEND(X_BEND) + (1 - EBC) f_BEND(X_BEND_SS), X_BEND_SS = sum w A (the same lambda draw in both). An oblique subsection's decay rates per km are
// its shares' weighted means of the strike-slip and dip-slip rates (2026-12-16, the user's choice, in place of mixing the
// two q). A jump's gap share is charged LAM_GAP whatever the mechanism (2026-12-19, the user's choice; before, a dip-slip
// jump was charged LAM_DS whole, gap or step, as there are no dip-slip gap data), its step share LAM_SS and LAM_DS by the
// strike-slip and dip-slip shares (dip-slip: normal and reverse pooled, B&W's reverse steps have two stops, 2026-12-18,
// the user's choice). So a step along a fault is charged
// its bend, a jump its distance and its turn; along the rupture's first fault section too. A path's P is the product over its steps
// (stopping is not modelled: the inversion sets how far a rupture runs): exp(-X_SS/LAM_SS - X_DS/LAM_DS -
// X_BEND/LAM_BEND - X_GAP/LAM_GAP), its exposures X_SS = sum w (1 - g) d, X_DS = sum (1 - w) (1 - g) d, X_BEND = sum A,
// X_GAP = sum g d (summed in path order; before 2026-12-19, X_DS = sum (1 - w) d and X_GAP = sum w g d). With the posterior, a path's P is its mean over the four independent length scales,
// f_SS(X_SS) f_DS(X_DS) f_BEND(X_BEND) f_GAP(X_GAP), f(X) = sum over the posterior's rows of weight exp(-X/lambda) (exact;
// ln f tabulated at 0.01 km and 0.1 deg to 400 km and 7200 deg, linear between, the sum itself beyond). A rupture's P is
// the highest over the paths that build it; that path's exposures are written beside it (OUT with .bin replaced by
// _pexp.bin: per rupture, in its order, five big-endian doubles X_SS km, X_DS km, X_BEND deg, X_GAP km, X_BEND_SS deg
// (X_BEND_SS since 2026-12-18 late; four before; with 3D
// distances and the mid-depth gap share until 2026-12-18; three, without X_GAP, from 2026-12-16 to 12-17, when gaps were charged as steps and X_BEND was sum w A; at equal P the smaller exposures, X_SS first), from
// which its P at any length scales follows. The connection rules (stress test, ranking, budget) are unchanged; the
// scores are not used.
// DIP-SLIP CAP (2026-12-21, the user's option DS_MAX_3D_KM; -Ddscap KM, -Ddscapexact CSV; this rule 2026-12-22, the
// user's choice): a hard cap standing in for the dip-slip data that are missing beyond ~12 km (B&W's dip-slip steps pass
// to ~12 km; there are no dip-slip gaps at all, LAM_GAP being strike-slip data). The empirical P splits a jump's distance
// by the departing subsection's strike-slip share w; (1 - w) of it is the jump's dip-slip part, its steps and gaps alike.
// A jump whose dip-slip part, (1 - w) times the closest 3D approach of its two subsections, is over the cap cannot
// happen: the candidate is left out before 'bestpair' chooses a fault's landing. Every other keeps its q, exactly as
// without the cap: the dip-slip survival function is cut at the cap and blended as before. A pure dip-slip departure
// (w 0, rake +-90) reaches the cap, w 0.5 twice it, w 1 any distance. (The first rule, 2026-12-22 morning: beyond the
// cap a jump passed as strike-slip, q times w, with a sixth exposure X_CAP.) The 3D distance (the user's choice: faults
// dipping towards each other come closer at depth) is near.csv's (OpenSHA's: never shorter than the exact one; on its
// 1 km grid at most sqrt(2) km longer, but OpenSHA's quick estimate, kept from 5 subsection lengths, up to a few km), and
// the exact one wherever exact_dist3.py's csv (-Ddscapexact: i,j,grid_km,exact_km) gives it and (1 - w) near.csv's is over
// the cap: there, every pair near.csv could put either side of it. Within (1 - w) sqrt(2) km over the cap it is required.
// Only candidates are left out, so P, its exposures and -Dpfloor are as without the cap. -Ddscap 0 (the default): off
// -Ddscapall (2027-01-02, the user's test, CAP_STRIKE_SLIP): the cap on every jump's whole closest 3D approach, whatever
// the departing subsection's mechanism (strike-slip and oblique included), in place of its dip-slip part: (1 - w) taken
// as 1 throughout. With -Ddscap only
// TOL (2026-12-07, the user's choice 0.15 km): one mapping tolerance for both the junction test and NOINDIRECT: closer than this,
// two surfaces or edges are taken as continuous (exact distances from exact_geometry.py, not OpenSHA's 1 km grid).
// CONNECTION 'beststress' (option 4): at each jump, per landing fault, only the subsection with the highest model 1 pooled
// median among those that pass (ranked as under 'bestpair') (both continuation directions that pass the turn tests);
// departures from any subsection.
// RULE (2026-12-08, the user's request; arg 19): 'cff' (default) the Coulomb test above; 'shear_or_unclamping': each model
// passes if the median over the landing subsection's patches of the shear stress change (in its rake) OR the median of the
// unclamping (the normal stress change, tension positive) is > THR MPa (thrMPa, the threshold under either test); a switch needs both
// models to pass, as before. Friction plays no part in the test. A model's score is max(median shear, median unclamping);
// 'bestpair' and 'beststress' rank by model 1's pooled dCFF median, as under 'cff' (2026-12-14; before, by this score).
// RULE 'cff_01' (2026-12-10, the user's request): dCFF at the most favourable friction of the sweep (0..FRICTION_MAX,
// step 0.01: 0..1), the same friction for both models. Per friction, the median over the landing's patches of dCFF =
// tau - mu sigma (raw, MPa), per model; a landing passes if at some friction both models' medians are > THR. No taper (an existence test over friction, not a typical value). At mu 0 a positive median shear change passes
// however strongly the landing is clamped; at mu 1 unclamping must at least offset a negative shear change. One friction
// for both models: a landing that passes on shear alone with the last subsection and only through unclamping without it
// (or the reverse) fails. Where 'cff' asks whether the landing is loaded at a typical friction (the median over patches
// x frictions pooled), 'cff_01' asks whether it is at some friction. 'bestpair' and 'beststress' rank by model 1's pooled
// dCFF median, as under 'cff' (2026-12-14, the user's choice; before, by the highest over the frictions of min(model 1,
// model 2)).
// RULE 'cff_01_C' (2026-12-11: 'cff_01' with each model's sources slipping by its average slip from its area, instead of
// 1 m): removed 2026-12-14 (the user's choice).
// JUMP_LIMIT 'stress' (2026-12-08, set aside the same day; a floor on the product of stress-based jump probabilities in place
// of the total jump distance): removed 2026-12-14 (the user's choice). Arg 20 must be 'distance'; args 21, 22 and 24 are
// placeholders, kept so the later arguments keep their positions.
// LANDING_RECEIVER (2026-12-08, the user's request; arg 25): 'subsection' (default) the stress test's receiver is the
// landing subsection alone; 'minimum': the first MINPER subsections of the landing fault in the direction of travel
// (fewer where the fault, or the subset, ends first), their patches pooled into one median, as if one receiver. A landing's
// score then depends on its continuation direction: 'bestpair' and 'beststress' rank a landing by the higher of its
// directions' scores (those that pass) and keep only the directions that pass; a jump test still counts once per landing.
// WIDTH_RULE (2026-12-11 to 12-18, retired by the user; args 26-27 are placeholders since, 'none total'): 'total' removed a
// rupture whose smallest total jump exceeded its length-weighted mean down-dip width; 'single' bounded each jump by the
// departing subsection's width.
// Stiffness (2026-12-08): every pair is stored as raw (sum tau, sum sigma) per receiver patch, with no patch-pair cap (see
// Stiff.java); a cache with capped pairs (made before 2026-12-08) is refused.
import java.io.*; import java.util.*; import java.util.concurrent.*; import java.util.concurrent.atomic.*;
public class Build {
  static int n, NM = 101, NMU = 81; /* NM: stored friction grid 0..1.0; NMU: values used (81: 0..0.8, 101: 0..1.0) */ static int[] parent, prevS, nextS; static double[][] C, Sx, Ex;
  static double THR_IN = 0.1;   // the threshold as given; THR, one double above it, is what every test compares with (>= THR)
  static double MAXTURN = 135, THR = 0.1, DIST = 15; static String CONNECTION = "closest"; static int MINPER = 2; static int[] parentSize; static double MAXKAGAN = 180; static boolean GLOBAL = true; static double TOL = 0.15;   // km: mapping tolerance
  static Set<Long> touching = new HashSet<>();   // fault-section pairs within TOL km (contacts.csv)
  static Set<Long> junction = new HashSet<>();   // edge pairs within TOL km (edge_gaps.csv): key ((i*n + j)*4 + ei*2 + ej)
  static boolean NOINDIRECT = true;
  static int RULE = 0;   // 0: pooled dCFF median; 1: shear or unclamping; 2: cff_01 (dCFF at the most favourable friction)
  static int[] WT = null; static long WSUM;   // friction taper: integer weight of each friction value m (hundredths), and their sum; null: no taper
  static final ThreadLocal<int[]> WBUF = ThreadLocal.withInitial(() -> new int[400*101]);
  static boolean LANDMIN = false;   // LANDING_RECEIVER 'minimum'
  static final boolean SELECTALL = Boolean.getBoolean("selectall");
  // JUMP POINTS (2026-12-20, the user's rule; -Djumppoints, the notebook's JUMP_POINTS): 'upper_edge_ends' (the notebook's
  // since 2026-12-20), the jump tests on the subsections' upper edges, the fault traces (every section's upper depth is 0;
  // traces.csv, map view): the departure point the departing subsection's leading upper-edge end, the landing points the
  // landing subsection's two upper-edge ends (each with its continuation direction, away from it along the subsection), the
  // directions along the upper edges (first trace point to last, or back); 'edge_midpoints' (before; the default here, for
  // older runs), the edge midpoints at mid-depth and the directions between them (geom2.csv), path tests skipped at a
  // junction (edges within TOL, edge_gaps.csv). -Dmaxpath: the largest angle between the jump vector and the pre-jump
  // direction (default 90 under 'upper_edge_ends', the user's; MAXTURN under 'edge_midpoints', as before)
  static final String JUMPPTS = System.getProperty("jumppoints", "edge_midpoints");
  // STRESS SLIP (2026-12-21, the user's request; -Dslip, default 'unit'): 'unit' 1 m of slip on every source subsection (as
  // since 2026-12-07); 'area' each model's sources slip by the average slip of a rupture of their area (-Dareas: a csv of
  // id,area_km2 from section_areas.py, the export's areas): D = KSLIP sqrt(A) m, from M = log10 A + 4.2 (A in km2) and
  // M0 = mu D A, mu 3e10 Pa (NZSHM22's scaling, the export's; the slip of the removed 'cff_01_C', 2026-12-11 to 12-14, and
  // nothing else of it). Model 1's sources are the rupture so far, model 2's the same without its last subsection, each
  // with its own area (summed in path order). The receivers' summed stresses are scaled (sums), so everything after is in
  // MPa of that slip: the stress test against THR, at every friction (tapered or not), and the score 'bestpair' and
  // 'beststress' rank by (model 1's pooled median), so a departure farther along a fault ranks with the larger slip of the
  // longer rupture so far. Not with the conserved probability (its own slip would apply twice).
  static final String SLIP = System.getProperty("slip", "unit");
  // -Dpfloor (2026-12-21, the user's choice: 1e-8 at the 100 km budget, whose build no longer fit in memory once Stiff's
  // patches dipped along DipDir): a path is neither written nor extended once its P is at or below this. The empirical P
  // only: each step adds to the exposures (w (1 - g) d, (1 - w) (1 - g) d, A, g d, w A, all >= 0) and P falls with each,
  // so P only falls along a path; every rupture above the floor is then built, with its P, exactly as without, since the
  // walk of a path never depends on another's. 0 (the default): off
  static final double PFLOOR = Double.parseDouble(System.getProperty("pfloor", "0"));
  // -Ddscap, -Ddscapexact (2026-12-21; this rule 2026-12-22): the dip-slip cap (DIP-SLIP CAP above), km (0: off), and
  // the exact 3D distances where near.csv's could not decide
  static final double DSCAP = Double.parseDouble(System.getProperty("dscap", "0"));
  static final String DSEXACT = System.getProperty("dscapexact");
  // -Ddscapall (2027-01-02, the user's test): the cap on every jump's whole 3D distance, whatever the mechanism (DIP-SLIP CAP above)
  static final boolean DSCAPALL = Boolean.getBoolean("dscapall");
  // -Dleastjump (2026-12-22, the user's choice, "least jumping"; part of no indirect paths, under 'bestpair'): a rupture may
  // not land on a subsection with more jumping than another route would need to reach it. A walk is a crossing whose traces come within
  // TOL in map view (candM 0). A walk route from a landing on j in direction e walks j's fault from j, crossing onto other
  // faults by walks, each walked on from its landing, as the build would: no fault section twice, at least min(MINPER,
  // size) subsections on a fault section before leaving it, each landing's receivers with stiffness (RUNOK), and the
  // the running-length rule, the whole-rupture checks against the rupture and the route so far (a landing's fault touching no
  // earlier fault but the one it leaves, except under least jumping; under GLOBAL, its direction within MAXTURN of every subsection's and its Kagan
  // angle within MAXKAGAN of every fault section's), the detour rule against the faults the rupture has left, and the
  // stress test with the rupture and the route so far as its sources: each crossing as the plan of the fault it leaves
  // would test it, were the rupture to walk there (2026-12-22; that morning, the routes were found once, before the build,
  // with no stress test after their first crossing, which refused jumps whose walk the stress test forbids, as from
  // Alpine: George to Jacksons onto Jacksons to Kaniere). The routes are walked on entering a fault (its plan), from each
  // planned landing, its departure's part of the fault walked first. A landing covers its subsection and every one beyond it, in its direction, to its fault section's
  // end, where it has room (min(MINPER, size) subsections ahead); a route, every landing of it. On entering a fault (its
  // plan) the walks are planned first; their coverage, with their routes', reaches at 0 jumping, and no jump is planned
  // to a subsection it covers. Then the planned jumps, by distance: each dropped where the coverage so far (the walks', the
  // shorter jumps') reaches its landing with less jumping; else its coverage, and its routes', added at its distance. The
  // plan's coverage is then the detour rule's, per subsection: a landing (a crossing onto another fault section, a walk
  // included) on a subsection that a fault the rupture has left covered with less jumping than it has taken since leaving
  // that fault is refused. Landings only (the user's choice): the steps along a fault section after a landing are not
  // checked, so a rupture may walk on into subsections reached more cheaply from elsewhere (the T-junction: F, a jump to
  // G's far end, then all of G). Before the build: each subsection's walks (LJW), and the landings with routes (LJHAS: a
  // walk leaves the landing's fault section, after min(MINPER, size) subsections, for a landing with room; every route
  // starts so); trace systems (the fault sections joined by walks, within the subset) for the log.
  static final boolean LEASTJUMP = Boolean.getBoolean("leastjump");
  // -Dlandroom (2026-12-22, the user's choice; 'bestpair'): a plan's landing directions need room (ljRoom: min(MINPER, size)
  // subsections from the landing in its direction, in the subset), in scoreDirs and the plan's candidates alike. Before, a
  // landing without room (no rupture is written from it: its fault ends before the minimum) could be chosen as the one
  // crossing to its fault, and no other crossing to that fault was planned (Moumahaki - Okaia 4 to Ridge Road - Okaia 2)
  static final boolean LANDROOM = Boolean.getBoolean("landroom");
  // -Dljdirect (2026-12-22, the user's choice; under -Dleastjump): direct crossings counted. A plan's coverage for the
  // detour rule also takes every crossing from its fault that passes in the plan (a direction that passes the whole-rupture
  // checks and the stress test, with room), not only bestpair's one per neighbouring fault: after the planned jumps
  // (ljAccept), by distance, each skipped where the coverage so far reaches its landing with less jumping (ties: none
  // skipped), else its coverage and its routes' added at its distance (ljDirect), as a planned jump's. For the detour rule
  // only: the plan (its jumps, those dropped) is as without, so the direct crossing that refuses a detour may itself be
  // unbuilt where bestpair chose another crossing to its fault
  static final boolean LJDIRECT = Boolean.getBoolean("ljdirect");
  // -Dplusclosest (2026-12-23, the user's choice, hardcoded in the notebook; 'bestpair', the empirical P): a plan also keeps, per neighbouring fault, the closest
  // crossing that passes (smallest jump distance; ties: the first departure, then the candidates' order; under least
  // jumping, jumps only: the walks are 0 km already), as a second planned jump where it is not bestpair's own (sw[14])
  static final boolean PLUSCLOSEST = Boolean.getBoolean("plusclosest");
  // -Dfromstart (2026-12-23, the user's choice to try: PLANNING_ALTERNATIVES.md's option D, by distance; 'bestpair', the
  // empirical P, no indirect paths): no plans. From each start subsection and direction, every crossing that passes the
  // build's checks (the jump tests, turn and Kagan against the whole rupture, the stress test, room on the landing, the
  // budget, the dip-slip cap, the running length) is a candidate, and a landing (a crossing onto another fault section, a
  // walk included) is kept only where no kept rupture from the same start reaches its subsection with less jumping (on the
  // traces, as the total counts it): by landing on it, or by landing earlier on its fault section and walking on to it.
  // Landings only: the steps along a fault section after a landing are not checked. Ties (exact metres) are kept. A
  // best-first search by the jumping so far (fsSearch): the first arrivals at a subsection set its least jumping, and a
  // later arrival with more is dropped with everything that would grow from it; exact, as whatever has less jumping is
  // taken first. Replaces least jumping and its routes, direct crossings and plus closest; the touching rule is off.
  // Under -Dpfloor a path at or below the floor is not written but still followed (it may set a least jumping), so every
  // rupture above the floor is built as without it (the whole model: 8 s without the floor; pruned there, a path below it
  // would refuse nothing, and 13,066 more ruptures above 1e-8 were written, 16 of them above 1e-5). Under 'trace_or_3d'
  // (2026-12-30) the writing search sets no least and no most P (the other searches do), so there the floor cuts a path
  // and all its extensions (a crossing at or below it is not queued, a walk stops at it), as without -Dfromstart: exact,
  // as P only falls along a path
  static final boolean FROMSTART = Boolean.getBoolean("fromstart");
  // -Dfsorder (2026-12-27, the user's route order): how -Dfromstart compares the routes from a start to a landing
  // subsection. 'trace' (the default; 2026-12-23's, the user's choice 2026-12-27 for the benchmark): the least total jump
  // on the traces alone (as the budget and P count it). Parked (2026-12-27, the user's): 'trace_3d_length', the trace
  // jump, then the least total 3D jump (each crossing's exact closest approach of its two subsections, -Dfsexact's, 0
  // within TOL as on the traces: the user's choice), then the least on-fault distance (the along-strike lengths of the
  // subsections from the start to the subsection, LENM); 'trace_3d', the first two. (All three equal to a Python
  // prototype on three regions, 2026-12-27: dev/trace_sys/proto_d/test_fs2.py.) The key
  // never falls along a route, so the search stays exact; ties in all of it are kept. (The user first chose 3D first, then
  // the trace: 3D reads about 0 between planes that meet at depth however far apart their traces, and P is charged on the
  // traces, so the route preferred could be the less probable)
  // 'trace_or_3d' (2026-12-28, the user's): a landing L is kept where the route's total trace jump from the start is at
  // most the least there, OR its total 3D jump (-Dfsexact's exact closest approaches, 0 within TOL: the user's) is at most
  // the least there. Each least comes from its own search from the start ('trace', and the same by the 3D jump alone),
  // as the least over the very routes this rule keeps would be circular (two sets can each satisfy it); the third search
  // writes. So it keeps every rupture 'trace' keeps, every one the 3D search keeps, and routes that meet one criterion
  // at some landings and the other at the rest. A criterion counts only where its search reached L. Ties kept.
  static final String FSORDER = System.getProperty("fsorder", "trace");
  static final String FSEXACT = System.getProperty("fsexact");
  static final boolean FS3D = !FSORDER.equals("trace"), FSLEN = FSORDER.equals("trace_3d_length"), FSEITHER = FSORDER.equals("trace_or_3d");
  // 'pareto' (2026-12-30, the user's): one search from each start, best-first by P at the landing (ties: the smaller trace
  // total, then the smaller 3D total), an arrival at a landing L refused where one route followed before reaches L (by
  // landing on it, or landing earlier on its fault section and walking on) with at least its P, no more trace jump and no
  // more 3D jump (exact, 0 within TOL), and better on one of them. Exact: P only falls along a route, so every route that
  // could refuse it is followed first; and the P floor too (a route at or below it can refuse none above it), so the
  // search cuts there (a crossing at or below it not queued, a walk stopped at it). Each subsection keeps the front of the
  // routes that reached it (paAdd; a label another holds dropped). Needs -Dfsexact. PA_ARR, PA_DROP: its arrivals, refused
  static final boolean FSPARETO = FSORDER.equals("pareto");
  static final AtomicLong PA_ARR = new AtomicLong(), PA_DROP = new AtomicLong();
  // -Dfspool (2026-12-29, the user's: pooled minima): under 'trace_or_3d', each least over the routes EITHER search follows
  // from the start: the least trace jump to a subsection over both searches' routes, and likewise the least 3D jump (each
  // search records both totals of every route it follows; its own drops still by its own total). So a route one search
  // finds counts against the other's criterion: at Wairau 2, from Alpine 92, the 3D least was a 96.8 km detour (the 3D
  // search kept only the route via Flaxmore at Wairau 10, which cannot go on), while the trace search's route there is 9.4
  // km in 3D. The leasts can only fall, so the writing search keeps the same ruptures or fewer. Without it (2026-12-28 to
  // 12-29), each least from its own search
  static final boolean FSPOOL = Boolean.getBoolean("fspool");
  // -Dfspmax (2026-12-30, the user's: the most P), with -Dfspool: least jumping from each start also keeps a landing whose P
  // (Build's, at the landing) is the most of any route from the start to it that the searches follow. A fourth search per
  // start (pass 3, after the trace and 3D searches, before the writing search), best-first by P at the landing, drops an
  // arrival only where a route it followed before reached the landing with more P (landing on it, or landing earlier on
  // its fault section and walking on, as the least searches); each subsection's most P (pmAll) is pooled over the routes
  // the trace, 3D and P searches follow. The writing search keeps an arrival where its trace or 3D total is at most the
  // least there or its P is at least the most P there (relative tolerance 1e-12). The P search also records both totals of
  // every route it follows, and they are pooled into the leasts with the trace and 3D searches' (2026-12-30, the user's: a
  // route any of the three searches follows counts against every criterion). So a landing is refused only where routes
  // the three searches follow reach it with less jumping on the traces, less in 3D and more P: a route with less jumping
  // cannot stop the most probable route to a landing. Without that pooling (the first version, run 1798586533), the leasts
  // came from the trace and 3D searches alone; beyond a landing kept for its P, the writing search then kept arrivals
  // that other kept routes beat both ways and in P (1,325,402 of 1,808,895 kept arrivals). With it, a least can fall below its
  // value without the most P, so the most P no longer only adds. It compares routes to a landing, from one start, by their
  // P there: not whole ruptures, and h(x) plays no part. PM_*: the P search's arrivals and drops, the subsections where the
  // other searches' routes raised its most P, those where its routes lowered the trace or the 3D least below both other
  // searches' (PM_LT_T, PM_LT_X), the writing search's arrivals kept by P alone, and the most P that no route the writing
  // search follows attains
  static final boolean FSPMAX = Boolean.getBoolean("fspmax");
  static final AtomicLong PM_ARR = new AtomicLong(), PM_DROP = new AtomicLong(), PM_POOL = new AtomicLong(), PM_KEPTP = new AtomicLong(), PM_UNB = new AtomicLong(), PM_LT_T = new AtomicLong(), PM_LT_X = new AtomicLong();
  // -Dwalkcheck (2026-12-30, the user's; prototyped 2026-12-29 in dev/walkfirst): every step along a fault section passes
  // the turn and Kagan checks against every subsection so far (globalOK) and the stress test on the next subsection's
  // receivers, as a landing does: 'model1' (model 1 alone) or 'both' (both models; model 1 alone from a one-subsection
  // rupture, which has no model 2); 'off' (the default) the walk free. With -Dfromstart. WC_*: the steps checked, those
  // stopped by the turn or Kagan checks, without receivers (no stiffness), by the stress test
  static final String WALKCHECK = System.getProperty("walkcheck", "off");
  static final boolean WCHK = !WALKCHECK.equals("off");
  static final AtomicLong WC_STEPS = new AtomicLong(), WC_TURN = new AtomicLong(), WC_NOSTIFF = new AtomicLong(), WC_STRESS = new AtomicLong(), WC_NEAR = new AtomicLong();
  // (2026-12-31) -Dwalkcheck: a step along a fault section between subsections whose centroids lie within WC_NEAR_KM of each
  // other skips the stress test (the turn and Kagan checks still apply): the stiffness's 2 km FILL_OVERLAP patches (Stiff.java,
  // OpenSHA's) then overlap each other's centres, and the score is the stress drop inside the source's patch (Raukumara 25's
  // 0.93 km subsections: -75.9 MPa per m of slip either way, so that the fault section could not rupture at all). wcNear[s]:
  // the step between s and s + 1 (the same fault section).
  static final double WC_NEAR_KM = 1.0;
  static boolean[] wcNear;
  // -Djumpland (2026-12-30, the user's: landings are landings from a jump): a crossing within the tolerance on the traces
  // (a junction) is a walk (2027-01-01, the user's: not one within it in 3D only, where faults meet at depth: that is a
  // jump, a landing compared, with room and the landing's stress test, its 3D distance still 0; before, a walk too): followed at once (after the departure's other crossings are queued), never compared
  // by least jumping or the most P, and without landing room (MIN_PER_FAULT and no return still hold); its stress test the
  // walk's under -Dwalkcheck, else a landing's. The leasts and the most P are then set along the start's own walk too.
  // With -Dfromstart; not with -Dsurvey. JL_WALKS: the walks across junctions followed
  static final boolean JUMPLAND = Boolean.getBoolean("jumpland");
  static final AtomicLong JL_WALKS = new AtomicLong();
  // -Dsurvey=FILE (2026-12-29, the user's: the survey of odd decisions, scripts/checks/survey.py): under -Dfsorder=
  // trace_or_3d, the writing search's decisions, gzipped; the build itself unchanged. A header (int 0x53525631, int
  // version 2, int the subsections, int SVNEAR: TOL in metres), then per start (start subsection x direction) a block:
  // short the start, byte its direction, int its records, int its ruptures written; the records in the order popped
  // (45 bytes each): int id (from 1: an arrival kept, the id its crossings and the ruptures written from it name; -1: an
  // arrival refused within SVNEAR of a least, or where no search reached its landing), int the id it crossed from (0:
  // the start's own section), short the departure subsection, short the landing, byte the direction there, int its trace
  // and 3D totals (metres), int the two leasts there (-1: not reached), double its P at the landing, double the most P
  // there (-Dfspmax; -1: not reached, or without it); then the ruptures
  // written (6 bytes each): int the arrival walked (0: the start's section), short the subsections walked on its section,
  // the landing (or the start) included. A rupture: the chain of arrivals back to the start, each section walked from its
  // landing to the next departure
  static final String SURVEY = System.getProperty("survey");
  static DataOutputStream SVOUT; static long SVNEAR;
  static final AtomicLong SVSTARTS = new AtomicLong(), SVKEPT = new AtomicLong(), SVNEARN = new AtomicLong(), SVEMITS = new AtomicLong();
  static int[][][] candX;           // -Dfromstart, orders with 3D: candX[s][d][q/3], cand[s][d]'s entry q's exact 3D distance (metres, 0 within TOL)
  static Map<Long, Integer> EXM;    // -Dfsexact's exact 3D distance per pair (key min << 32 | max), metres (Math.round; not 0 within TOL)
  // -Dbudgetby (2026-12-29, the user's): 'trace_or_3d', the jump budget and the candidates' reach on the traces OR in 3D.
  // A crossing is refused only where the rupture's total jump would exceed the budget (CUMJUMP_M) both on the traces and
  // in 3D (each jump its two subsections' exact closest approach, -Dfsexact's, 0 within TOL: the 3D total the 3D least
  // jumping counts), and a landing is a candidate within DIST on the traces or in 3D (-Dfsexact's exact distance). Under
  // -Dfromstart with -Dfsorder=trace_or_3d only (the 3D jump is tracked there). 'trace' (the default; the rule from
  // 2026-12-18 to 12-29): both on the traces alone
  static final String BUDGETBY = System.getProperty("budgetby", "trace");
  static final boolean BUDGET3D = BUDGETBY.equals("trace_or_3d");
  static int[] LJSYS; static int[][] LJMEM;   // per fault section (tpar): its trace system (-1 outside the subset); per system, its fault sections (tpar, ascending)
  static int[][] LJW; static boolean[] LJHAS;   // LJW[x*2+e]: the walks from x in direction e (the indices q of cand[x][e] with candM 0); LJHAS[j*2+e]: the landing (j, e) has routes (see -Dleastjump above)
  static final double DSBAND = Math.sqrt(2);   // km: near.csv's 3D distance reads at most this much longer than the exact one
  // -Dbendtol (2026-12-21, the user's request): 'mapping', a turn within the mapping error is not charged in the empirical
  // P. A subsection's direction of travel is its chord (Sx to Ex), and a TOL offset of one end turns it by atan(TOL / its
  // length), so a turn A between s and j passes free when A <= atan(TOL / L_s) + atan(TOL / L_j); a larger turn is
  // charged whole, as a jump of more than TOL is. Every subsection boundary: along a fault, at a junction or a jump. The
  // turn limits are unchanged. 'none' (the default): every turn charged
  static final String BENDTOL = System.getProperty("bendtol", "none");
  static final boolean BENDMAP = BENDTOL.equals("mapping");
  static double[] BHALF;   // -Dbendtol=mapping: per subsection, atan(TOL / its chord length), degrees
  static final boolean SLIPAREA = SLIP.equals("area");
  static final double KSLIP = 0.07462403795227798;   // m per sqrt(km2): 10^(1.5 x 4.2 + 9.05) / (3e10 x 1e6)
  static final boolean UPPER = JUMPPTS.equals("upper_edge_ends");
  static double MAXPATH;
  // speed-up (2026-12-09), on by default and exact (the same decisions and scores): -Dfastsign=false to switch off
  static final boolean FASTSIGN = !"false".equals(System.getProperty("fastsign"));
  // speed-up (2026-12-09), on by default and exact: bestpair/beststress compute a passing landing's full score only when it
  // beats the best so far for its landing fault (decided by aboveTest); -Dlazybest=false to switch off
  static final boolean LAZYBEST = !"false".equals(System.getProperty("lazybest"));
  // speed-up (2026-12-09), on by default and exact: the pooled median (RULE 0) without building the pool (fmedian);
  // -Dfastmedian=false to switch off
  static final boolean FASTMEDIAN = !"false".equals(System.getProperty("fastmedian"));
  // speed-up (2026-12-10), on by default and exact: cff_01's (RULE 2) pass/fail from counts per friction (passFast);
  // -Dfastc01=false to switch off
  static final boolean FASTC01 = !"false".equals(System.getProperty("fastc01"));
  // speed-up (2026-12-10), on by default and exact: each receiver's source sums kept and extended (Walker.recvSums);
  // -Dcachesums=false to switch off
  static final boolean CACHESUMS = !"false".equals(System.getProperty("cachesums"));
  static long[] WPRE;   // WPRE[k]: the friction weights of values 0..k-1 (1 each without a taper)   // experimental (2026-12-08): bestpair/beststress choose among every candidate, then the budget prunes
  static int[][][] RUN; static boolean[][] RUNOK; static int RECV_MAX = 1;   // RUN[j][e]: the receivers scored for a landing on j continuing in direction e (one shared array when just j); RUNOK: all have stiffness
  static long CUMJUMP_M = Long.MAX_VALUE;   // the most a rupture may jump in total, metres (the sum of its jumps' distances on the traces, 2026-12-18); no limit by default (-Dbudgetby=trace_or_3d: over it only where its 3D total is too)
  static int[][][] candM;           // candM[s][d][q/3]: the jump distance of cand[s][d]'s entry q on the traces (trace_dist.csv, metres; 0 within TOL; 2026-12-18; before, near.csv's 3D, 0 at a junction)
  // RUNNING LENGTH (2026-12-19, the user's rule; distKm 'running_length'): a rupture may jump no farther, in 3D (near.csv's
  // distance between the two subsections' surfaces), than its along-strike length so far: the summed trace lengths of its
  // subsections (geom.csv's lenkm), the departing one included. A landing beyond it is not a candidate at that departure
  // (left out before bestpair and beststress choose a fault's landing). The candidates' reach (DIST) is then the total budget.
  static int RUNLEN = 0;             // 0: off; 1: since the last jump (distKm 'running_length'); 2: the whole rupture ('running_length_total')
  static int[] LENM;                // RUNLEN: each subsection's length along strike, metres (geom.csv's lenkm, rounded)
  static int[][][] cand3;           // RUNLEN: cand3[s][d][q/3], the 3D distance of cand[s][d]'s entry q (near.csv, metres)
  static Map<Long, Integer> TRM;    // the traces' distance per pair of subsections (both ways), metres, 0 within TOL
  static double[][] U;                 // unit forward (increasing index) travel vector of each subsection
  static int[] tpar; static boolean[][] TOUCH;   // tpar: each subsection's fault section, 0..; TOUCH: the touching set as a table
  static int[] pidx; static float[][] KP;   // fault section index; Kagan angle between fault sections (one mechanism each)
  static int[][] srcPos;            // srcPos[j] -> sparse: for receiver j, arrays below
  static int[][] recSrc; static float[][][] recDat; static int[] recL;
  static int[][][] cand;            // cand[s][d] -> flattened (j, e, kind) triples; d: 0 = +1, 1 = -1; kind: 1 short path, 2 path tested
  static boolean[] inSubset;
  static boolean PCONS = false; static double[] PM0 = {0.87}, PDSIG = {8.75}, PW = {1.0};   // the conserved probability (arg 28): its parameter nodes and their weights
  static int PK = 1; static String PNODES = null;   // the number of parameter nodes; their file (null: args 30-31, one node)
  static double[] AREA;                 // each subsection's area, km2 (the conserved probability's slip; -Dslip=area's)
  static double[][] PA, PN, PSV;        // per subsection: its P axis (the conserved probability's prestress), normal and slip vector
  static boolean PEMP = false; static String PPOST = null;   // the empirical probability (arg 28), and its posterior file (null: one value each, args 29-31)
  static final int NE = 4;              // the empirical probability's length scales: SS km, DS km, BEND deg, GAP km
  static final int NX = 5;              // its exposures: X_SS km, X_DS km, X_BEND deg, X_GAP km, X_BEND_SS deg (sum w A; 2026-12-18 late)
  static double EBC = 1.0;              // the weight on dip-slip bends charged (DS BENDS; 2026-12-18 late); 1 - EBC on their passing
  static double[][] ELAM = new double[NE][], ELW = new double[NE][];   // per length scale: the posterior's lambdas and ln weights (one row of ln weight 0 without a posterior)
  static double[][] ETAB = new double[NE][]; static final double[] EH = {0.01, 0.01, 0.1, 0.01}, EXMAX = {400, 400, 7200, 400};   // ln f tabulated, its spacing and range
  static final String[] EPAR = {"lam_ss_km", "lam_ds_km", "lam_bend_deg", "lam_gap_km"};
  static double[] WSS;                  // the empirical probability: each subsection's strike-slip share (-Dwshare)
  static final String WSHARE = System.getProperty("wshare", "component");   // (2026-12-22) 'component' or 'cos2' (before)
  static double[][] TS, TE;             // the empirical probability: each subsection's trace ends, first and last (traces.csv: km east, north)
  static double[][][] candG;        // the empirical probability: per candidate (as candM), the jump's gap share
  static AtomicLong nTests = new AtomicLong(), nPass = new AtomicLong(), nEmit = new AtomicLong(), nImproved = new AtomicLong();
  static long maxEmit; static long deadline;

  static double[] sub(double[] a, double[] b) { return new double[]{a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
  static double ang(double[] a, double[] b) { double na = Math.sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]), nb = Math.sqrt(b[0]*b[0]+b[1]*b[1]+b[2]*b[2]);
    double c = (a[0]*b[0]+a[1]*b[1]+a[2]*b[2])/(na*nb); return Math.toDegrees(Math.acos(Math.max(-1, Math.min(1, c)))); }
  static double norm(double[] a) { return Math.sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]); }
  static double[] travel(int s, int d) { double[] v = sub(Ex[s], Sx[s]); if (d==1) { v[0]=-v[0]; v[1]=-v[1]; v[2]=-v[2]; } return v; }
  static double[] lead(int s, int d) { return d==0 ? Ex[s] : Sx[s]; }
  static double[] trail(int s, int d) { return d==0 ? Sx[s] : Ex[s]; }
  // JUMP POINTS 'upper_edge_ends' (2026-12-20): the upper edges' ends (the trace ends, z 0) and directions along them
  static double[] upLead(int s, int d) { double[] p = d==0 ? TE[s] : TS[s]; return new double[]{p[0], p[1], 0}; }
  static double[] upTrail(int j, int e) { double[] p = e==0 ? TS[j] : TE[j]; return new double[]{p[0], p[1], 0}; }
  static double[] upTravel(int s, int d) { double[] v = {TE[s][0]-TS[s][0], TE[s][1]-TS[s][1], 0}; if (d==1) { v[0]=-v[0]; v[1]=-v[1]; } return v; }

  public static void main(String[] a) throws Exception {
    // args: dir subset|all maxRuptures threads minutes out.bin|none muMax distKm thrMPa maxTurnDeg [closest|all|beststress|bestpair] [minPerFault] [maxKaganDeg] [global 1|0] [noindirect 1|0] [tolKm] [stiffDir] [totalJumpKm] [taperFrom] [cff|shear_or_unclamping|cff_01] [distance 0 0 none coulomb] [subsection|minimum] [widths.csv|none] [total|single] [relative|conserved areas.csv (M0 dsig | nodes.csv)|empirical (lamSS lamDS lamBend lamGap | posterior.csv) [dsBendCharged]]
    // (args 20-24 are placeholders since 2026-12-14, JUMP_LIMIT 'stress' and 'cff_01_C' removed: distance 0 0 none coulomb)
    // taperFrom: the friction from which each value's weight in the pooled median falls linearly to 0 at muMax (0 or absent: no taper)
    // distKm: the farthest single jump (candidate landings); totalJumpKm: the most a rupture may jump in total (0 or absent: no limit); both on the fault traces (2026-12-18), or on the traces or in 3D (-Dbudgetby=trace_or_3d, 2026-12-29)
    // distKm 'running_length' (2026-12-19 evening): each jump's 3D distance <= the length travelled since the rupture's last jump; 'running_length_total' (that afternoon): <= its whole length so far (RUNNING LENGTH, above); the candidates within totalJumpKm
    // dir: the geometry cache (geom2, near, contacts, edge_gaps, kagan, mech); stiffDir: the stiffness cache (stiff_*.bin; default dir)
    String dir = a[0]; String subsetFile = a[1]; maxEmit = Long.parseLong(a[2]); int nth = Integer.parseInt(a[3]);
    deadline = System.currentTimeMillis() + (long)(Double.parseDouble(a[4])*60000); String outFile = a[5];
    // strictly above the threshold passes (2026-12-11): THR = nextUp(THR_IN), so v >= THR is exactly v > THR_IN, in every test
    if (a[7].equalsIgnoreCase("running_length")) RUNLEN = 1; else if (a[7].equalsIgnoreCase("running_length_total")) RUNLEN = 2; else DIST = Double.parseDouble(a[7]); THR_IN = Double.parseDouble(a[8]); THR = Math.nextUp(THR_IN); MAXTURN = Double.parseDouble(a[9]);
    if (!UPPER && !JUMPPTS.equals("edge_midpoints")) throw new IllegalArgumentException("-Djumppoints must be upper_edge_ends or edge_midpoints: "+JUMPPTS);
    if (!SLIPAREA && !SLIP.equals("unit")) throw new IllegalArgumentException("-Dslip must be unit or area: "+SLIP);
    MAXPATH = System.getProperty("maxpath") != null ? Double.parseDouble(System.getProperty("maxpath")) : (UPPER ? 90 : MAXTURN);
    if (a.length > 10) CONNECTION = a[10]; if (a.length > 11) MINPER = Integer.parseInt(a[11]); if (a.length > 12) MAXKAGAN = Double.parseDouble(a[12]); if (a.length > 13) GLOBAL = !a[13].equals("0"); if (a.length > 14) NOINDIRECT = !a[14].equals("0"); if (a.length > 15) TOL = Double.parseDouble(a[15]); String stiffDir = a.length > 16 ? a[16] : dir; if (a.length > 17 && Double.parseDouble(a[17]) > 0) CUMJUMP_M = Math.round(Double.parseDouble(a[17])*1000);
    if (RUNLEN > 0) { if (CUMJUMP_M == Long.MAX_VALUE) throw new IllegalArgumentException("distKm running_length needs a total jump limit (arg 17 > 0): the candidates' reach");
      DIST = CUMJUMP_M / 1000.0; }
    if (a.length > 20 && !a[20].equals("distance")) throw new IllegalArgumentException("jump limit must be distance (JUMP_LIMIT 'stress' was removed on 2026-12-14): "+a[20]);
    if (a.length > 25) { if (a[25].equals("minimum")) LANDMIN = true; else if (!a[25].equals("subsection"))
      throw new IllegalArgumentException("landing receiver must be subsection or minimum: "+a[25]); }
    if (a.length > 26 && !a[26].equals("none")) throw new IllegalArgumentException("the width rule was retired on 2026-12-18 (args 26-27: none total): "+a[26]);
    if (SLIPAREA) { String af = System.getProperty("areas");   // (the conserved probability, which would apply its own slip again, is refused below)
      if (af == null) throw new IllegalArgumentException("-Dslip=area needs -Dareas: a csv of id,area_km2 (section_areas.py)");
      AREA = readColumn(af, "areas", 1); }
    if (a.length > 28) { if (a[28].equals("conserved")) PCONS = true; else if (a[28].equals("empirical")) PEMP = true; else if (!a[28].equals("relative"))
        throw new IllegalArgumentException("probability must be relative, conserved or empirical: "+a[28]);
      if (PEMP) { if (a.length < 30 || (a.length < 33 && !a[29].endsWith(".csv")))
          throw new IllegalArgumentException("empirical probability: arg 29 (the posterior, a .csv of param,lambda,weight) or args 29-32 (lamSS km, lamDS km, lamBend deg, lamGap km)");
        if (!CONNECTION.equals("bestpair")) throw new IllegalArgumentException("the empirical probability needs CONNECTION bestpair");
        if (a[29].endsWith(".csv")) { PPOST = a[29]; readPosterior(a[29]); }
        else for (int p=0;p<NE;p++) { double l = Double.parseDouble(a[29+p]);
          if (!(l > 0) || Double.isInfinite(l)) throw new IllegalArgumentException("empirical probability: the length scales must be > 0: "+a[29+p]);
          ELAM[p] = new double[]{l}; ELW[p] = new double[]{0.0}; }
        int ia = a[29].endsWith(".csv") ? 30 : 33;   // DS BENDS: the weight on dip-slip bends charged (absent: 1)
        if (a.length > ia) { EBC = Double.parseDouble(a[ia]);
          if (!(EBC >= 0 && EBC <= 1)) throw new IllegalArgumentException("empirical probability: the weight on dip-slip bends charged must be in [0, 1]: "+a[ia]); } }
      if (PCONS) { if (a.length < 31 || (a.length < 32 && !a[30].endsWith(".csv")))
          throw new IllegalArgumentException("conserved probability: args 29-31 (areas file, M0, dsig) or 29-30 (areas file, nodes file .csv)");
        if (!CONNECTION.equals("bestpair")) throw new IllegalArgumentException("the conserved probability needs CONNECTION bestpair");
        if (SLIPAREA) throw new IllegalArgumentException("-Dslip=area with the conserved probability is not supported (its own slip would apply twice)");
        AREA = readColumn(a[29], "areas", 1);
        if (a[30].endsWith(".csv")) { PNODES = a[30]; PM0 = readColumn(a[30], "nodes", 1); PDSIG = readColumn(a[30], "nodes", 2);
          double[] w = readColumn(a[30], "nodes", 3); PK = w.length; double sw = 0;
          if (PK == 0) throw new IllegalArgumentException("nodes: no rows in "+a[30]);
          for (int k=0;k<PK;k++) { if (!(w[k] > 0) || !(PM0[k] > 0) || !(PDSIG[k] >= 0)) throw new IllegalArgumentException("nodes: row "+k+" of "+a[30]+": M0 and the weight must be > 0, dsig >= 0"); sw += w[k]; }
          PW = new double[PK]; for (int k=0;k<PK;k++) PW[k] = w[k] / sw; }
        else { PM0 = new double[]{Double.parseDouble(a[30])}; PDSIG = new double[]{Double.parseDouble(a[31])}; } } }
    System.out.println("connection: "+CONNECTION+"; at least "+MINPER+" subsections per fault (or all of a smaller fault); Kagan angle at a switch <= "+MAXKAGAN+(GLOBAL ? "; direction and Kagan checked against every subsection so far" : "")+(NOINDIRECT ? (FROMSTART ? "; no indirect paths (least jumping from each start; the touching rule and the detour rule off)" : LEASTJUMP ? "; no indirect paths (least jumping; the touching rule off, deprecated)" : "; no indirect paths (non-consecutive faults may not touch"+(CONNECTION.equals("bestpair") ? "; no detour: no landing on a fault that an earlier fault's plan crossed to directly in less jump distance" : "")+")") : "")+"; mapping tolerance "+TOL+" km (junctions, touching)"
        +(SELECTALL ? "; selectall: bestpair and beststress choose each fault's landing among all candidates, the jump budget then applied" : ""));
    System.out.println("single jump <= "+DIST+" km"+(CUMJUMP_M < Long.MAX_VALUE ? "; total jump distance <= "+(CUMJUMP_M/1000.0)+" km" : "; no total jump limit")
        +(BUDGET3D ? "; both on the traces or in 3D (-Dbudgetby=trace_or_3d: a landing a candidate within the reach on the traces or in 3D, a crossing refused only where the total jump would exceed the budget both on the traces and in 3D)" : ""));
    if (RUNLEN == 2) System.out.println("running length: a jump's 3D distance (near.csv) <= the rupture's along-strike length so far (its subsections' trace lengths, geom.csv lenkm, the departing one included); landings beyond it left out before a fault's landing is chosen");
    if (RUNLEN == 1) System.out.println("running length: a jump's 3D distance (near.csv) <= the along-strike length the rupture has travelled since its last jump (its subsections' trace lengths, geom.csv lenkm, from the landing of its last jump of more than the mapping tolerance on the traces, junctions within it not ending the stretch, to the departing subsection, included; from its start before its first such jump); landings beyond it left out before a fault's landing is chosen");
    System.out.println("jump distances on the fault traces (trace_dist.csv: the closest approach of the two traces in map view, 0 within the mapping tolerance): the candidates, the total jump and the empirical probability"+(BUDGET3D ? " (the candidates and the total jump also in 3D: -Dbudgetby=trace_or_3d)" : "")+"; the junction and touching tests in 3D"
        +(UPPER ? "" : ", and the turn tests"));
    if (UPPER) System.out.println("jump tests on the upper edges (the fault traces, map view; 2026-12-20): the jump vector from the departing subsection's leading upper-edge end to the landing subsection's trailing one (either end, with its continuation direction) within "+MAXPATH+" deg of the pre-jump direction and within 90 deg of the post-jump direction (both skipped where the two ends are within the mapping tolerance); the post-jump direction within "+MAXTURN+" deg of the pre-jump direction; the directions along the upper edges");
    else System.out.println("jump tests at mid-depth: the jump path from the departing subsection's leading-edge midpoint to the landing's trailing one within "+MAXPATH+" deg of the pre-jump direction and within 90 deg of the post-jump direction (both skipped at a junction: edges within the mapping tolerance); the post-jump direction within "+MAXTURN+" deg of the pre-jump direction");
    NMU = (int)Math.round(Double.parseDouble(a[6])*100) + 1;
    if (NMU > NM || NMU < 2) throw new IllegalArgumentException("muMax must be in 0.01..1.0 (the friction grid: 0..1.0, step 0.01): "+a[6]);
    if (a.length > 18 && Double.parseDouble(a[18]) > 0 && Math.round(Double.parseDouble(a[18])*100) >= NMU-1)
      throw new IllegalArgumentException("taperFrom ("+a[18]+") must be below muMax ("+a[6]+"), or 0 for no taper");
    System.out.print("friction sweep 0.."+a[6]+" ("+NMU+" values)");
    if (a.length > 18 && Double.parseDouble(a[18]) > 0 && Math.round(Double.parseDouble(a[18])*100) < NMU-1) {   // weights in units of 0.01: M-T up to T, then M-m
      int M = NMU-1, T0 = (int)Math.round(Double.parseDouble(a[18])*100); WT = new int[NMU]; WSUM = 0;
      for (int m=0;m<NMU;m++) { WT[m] = m <= T0 ? M-T0 : M-m; WSUM += WT[m]; }
      System.out.println("; weighted median: full weight up to "+(T0/100.0)+", then tapering linearly to 0 at "+a[6]); }
    else System.out.println();
    WPRE = new long[NMU+1]; for (int m=0;m<NMU;m++) WPRE[m+1] = WPRE[m] + (WT == null ? 1 : WT[m]);
    if (a.length > 19) { if (a[19].equals("shear_or_unclamping")) RULE = 1; else if (a[19].equals("cff_01")) RULE = 2;
      else if (!a[19].equals("cff")) throw new IllegalArgumentException("rule must be cff, shear_or_unclamping or cff_01 ('cff_01_C' was removed on 2026-12-14): "+a[19]); }
    if (RULE == 1) {
      System.out.println("stress test: median shear change or median unclamping > "+THR_IN+" MPa over the landing subsection's patches, in both models (friction not used)"); }
    else if (RULE == 2) {
      System.out.println("stress test: cff_01: at some friction 0.."+((NMU-1)/100.0)+" (step 0.01), the same in both models, the median dCFF over the landing subsection's patches > "+THR_IN+" MPa (no taper)"); }
    else System.out.println("stress test: pooled median dCFF > "+THR_IN+" MPa in both models");
    if (SLIPAREA) System.out.println("stress slip: each model's sources slip by the average slip of a rupture of their area, D = "+KSLIP+" sqrt(A km2) m (M = log10 A + 4.2, mu 3e10 Pa; areas "
        +System.getProperty("areas")+"): model 1 the rupture so far, model 2 without its last subsection; the stress test's threshold and the ranking in MPa of that slip");
    if (CONNECTION.equals("bestpair") || CONNECTION.equals("beststress"))   // (2026-12-14: checkup tells runs ranked this way by this line)
      System.out.println("ranking: model 1's pooled median dCFF over the landing's patches x friction 0.."+((NMU-1)/100.0)+(WT != null ? " (weighted)" : "")+", whatever the stress test");
    if (LANDMIN) System.out.println("landing receivers: the first "+MINPER+" subsections of the landing fault in the direction of travel (fewer where it ends), pooled");
    // geometry
    List<String[]> G = new ArrayList<>();
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/geom2.csv"))) { br.readLine(); String l; while ((l=br.readLine())!=null) G.add(l.split(",")); }
    n = G.size(); parent = new int[n]; C = new double[n][]; Sx = new double[n][]; Ex = new double[n][]; prevS = new int[n]; nextS = new int[n];
    for (String[] t : G) { int i = Integer.parseInt(t[0]); parent[i] = Integer.parseInt(t[1]);
      C[i] = new double[]{Double.parseDouble(t[3]),Double.parseDouble(t[4]),Double.parseDouble(t[5])};
      Sx[i] = new double[]{Double.parseDouble(t[6]),Double.parseDouble(t[7]),Double.parseDouble(t[8])};
      Ex[i] = new double[]{Double.parseDouble(t[9]),Double.parseDouble(t[10]),Double.parseDouble(t[11])}; }
    for (int i=0;i<n;i++) { prevS[i] = (i>0 && parent[i-1]==parent[i]) ? i-1 : -1; nextS[i] = (i<n-1 && parent[i+1]==parent[i]) ? i+1 : -1; }
    wcNear = new boolean[n];   // (-Dwalkcheck: the steps along a fault section not stress-tested)
    for (int i=0;i<n;i++) if (nextS[i] >= 0) { double dx = C[i][0]-C[i+1][0], dy = C[i][1]-C[i+1][1], dz = C[i][2]-C[i+1][2];
      wcNear[i] = Math.sqrt(dx*dx+dy*dy+dz*dz) < WC_NEAR_KM; }
    parentSize = new int[n]; { Map<Integer,Integer> ps = new HashMap<>(); for (int i=0;i<n;i++) ps.merge(parent[i],1,Integer::sum);
      for (int i=0;i<n;i++) parentSize[i] = ps.get(parent[i]); }
    inSubset = new boolean[n]; Arrays.fill(inSubset, true);
    if (!subsetFile.equals("all")) { Arrays.fill(inSubset, false); Set<Integer> ps = new HashSet<>();
      for (String l : java.nio.file.Files.readAllLines(new File(subsetFile).toPath())) if (!l.isBlank()) ps.add(Integer.parseInt(l.trim()));
      for (int i=0;i<n;i++) inSubset[i] = ps.contains(parent[i]); }
    loadTraces(dir);
    if (RUNLEN > 0 || FROMSTART) { LENM = new int[n]; int rows = 0;   // geom.csv: id,parent,"name",cx,cy,cz,fx,fy,npatch,lenkm,dip,rake (the name quoted: lenkm counted from the end)
      try (BufferedReader br = new BufferedReader(new FileReader(dir+"/geom.csv"))) { String h = br.readLine(); String[] hc = h.split(",");
        if (!hc[hc.length-3].equals("lenkm")) throw new IllegalStateException("geom.csv: lenkm is not the third column from the end: "+h); String l;
        while ((l=br.readLine())!=null) { if (l.isBlank()) continue; String[] t = l.split(","); int i = Integer.parseInt(t[0]);
          if (i != rows) throw new IllegalStateException("geom.csv out of order at "+t[0]); LENM[i] = (int)Math.round(Double.parseDouble(t[t.length-3])*1000); rows++; } }
      if (rows != n) throw new IllegalStateException("geom.csv: "+rows+" rows for "+n+" subsections"); }
    // candidate switches: near.csv's pairs (in its order) within DIST on the traces (2026-12-18), or (-Dbudgetby=trace_or_3d,
    // 2026-12-29) on the traces or in 3D (-Dfsexact's exact distance); dm the 3D distance ('closest' ranks by it)
    if (!WALKCHECK.equals("off") && !WALKCHECK.equals("both") && !WALKCHECK.equals("model1")) throw new IllegalArgumentException("-Dwalkcheck: off, both or model1");
    if ((WCHK || JUMPLAND) && !FROMSTART) throw new IllegalArgumentException("-Dwalkcheck and -Djumpland: with -Dfromstart");
    if (JUMPLAND && SURVEY != null) throw new IllegalArgumentException("-Djumpland: not with -Dsurvey (its records cannot show a walk across a junction)");
    if (WCHK) System.out.println("walk check (-Dwalkcheck="+WALKCHECK+"): every step along a fault section passes the turn and Kagan checks against every subsection so far and the stress test on the next subsection ("+(WALKCHECK.equals("both") ? "both models; model 1 alone from a one-subsection rupture" : "model 1")+"; not a step between subsections whose centroids lie within "+WC_NEAR_KM+" km, half the stiffness's 2 km patch)");
    if (JUMPLAND) System.out.println("landings from a jump (-Djumpland): a crossing within "+Math.round(TOL*1000)+" m on the traces is a walk (not one within it in 3D only: a landing), never compared, without landing room ("+(WCHK ? "the walk's stress test" : "a landing's stress test")+")");
    if (!BUDGET3D && !BUDGETBY.equals("trace")) throw new IllegalArgumentException("-Dbudgetby must be trace or trace_or_3d: "+BUDGETBY);
    if (BUDGET3D && !(FROMSTART && (FSEITHER || FSPARETO) && FSEXACT != null)) throw new IllegalArgumentException("-Dbudgetby=trace_or_3d: with -Dfromstart, -Dfsorder=trace_or_3d or pareto, and -Dfsexact (only there is the 3D jump tracked)");
    if (FROMSTART && FSPARETO && FSEXACT == null) throw new IllegalArgumentException("-Dfsorder=pareto: with -Dfsexact (the 3D jump)");
    if (FROMSTART && FS3D && FSEXACT != null) EXM = readFsExact();
    List<List<int[]>> nb = new ArrayList<>(); for (int i=0;i<n;i++) nb.add(new ArrayList<>());
    long distM = Math.round(DIST*1000), n3only = 0;
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/near.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(",");
        int i=Integer.parseInt(t[0]), j=Integer.parseInt(t[1]);
        if (traceM(i, j) > distM) { if (!BUDGET3D || exactM(i, j) > distM) continue; n3only++; }   // (beyond the reach on the traces: within it in 3D?)
        int dm = (int)Math.round(Double.parseDouble(t[2])*1000);   // metres
        nb.get(i).add(new int[]{j, dm}); nb.get(j).add(new int[]{i, dm}); } }
    if (BUDGET3D) System.out.println("candidates within "+DIST+" km on the traces or in 3D (-Dbudgetby=trace_or_3d): "+n3only+" near.csv pairs within it in 3D only");
    // exact contacts (exact_geometry.py): touching fault sections, and junction edge pairs, within TOL
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/contacts.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(","); if (Double.parseDouble(t[2]) > TOL) continue;
        int i=Integer.parseInt(t[0]), j=Integer.parseInt(t[1]); touching.add((long)parent[i]*1000003L+parent[j]); touching.add((long)parent[j]*1000003L+parent[i]); } }
    { Map<Integer,Integer> pk = new HashMap<>(); tpar = new int[n];   // speed-up (2026-12-10, exact): touching as a table over fault sections
      for (int i=0;i<n;i++) { Integer k = pk.get(parent[i]); if (k == null) { k = pk.size(); pk.put(parent[i], k); } tpar[i] = k; }
      int P = pk.size(); TOUCH = new boolean[P][P];
      for (int i=0;i<n;i++) for (int j=0;j<n;j++) if (touching.contains((long)parent[i]*1000003L+parent[j])) TOUCH[tpar[i]][tpar[j]] = true; }
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/edge_gaps.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(","); if (Double.parseDouble(t[4]) > TOL) continue;
        int i=Integer.parseInt(t[0]), ei=Integer.parseInt(t[1]), j=Integer.parseInt(t[2]), ej=Integer.parseInt(t[3]);
        junction.add(((long)i*n+j)*4 + ei*2 + ej); junction.add(((long)j*n+i)*4 + ej*2 + ei); } }
    System.out.println("within the mapping tolerance: "+touching.size()/2+" touching fault-section pairs; "+junction.size()/2+" junction edge pairs");
    Map<Long, Double> kag = new HashMap<>();             // Kagan angle per pair (kagan.csv, kagan_pairs.py)
    if (MAXKAGAN < 180) try (BufferedReader br = new BufferedReader(new FileReader(dir+"/kagan.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(","); int i=Integer.parseInt(t[0]), j=Integer.parseInt(t[1]); double k=Double.parseDouble(t[2]);
        kag.put((long)i*n+j, k); kag.put((long)j*n+i, k); } }
    long kagOut = 0;
    long turnOut = 0, turnPath = 0, turnDir = 0, turnPivot = 0;   // (2026-12-17) landings left out by the turn tests, by test (one may fail several)
    cand = new int[n][2][];
    long[] kinds = new long[8]; long nCand = 0, nearLimit = 0;
    for (int s=0;s<n;s++) for (int d=0; d<2; d++) {
      List<Integer> fl = new ArrayList<>(); double[] v = UPPER ? upTravel(s,d) : travel(s,d);
      for (int[] jj : nb.get(s)) { int j = jj[0]; if (!inSubset[j] || !inSubset[s]) continue;
        if (MAXKAGAN < 180) { Double kv = kag.get((long)s*n+j);   // every near.csv pair has one: missing means an incomplete cache
          if (kv == null) throw new IllegalStateException("kagan.csv has no angle for subsections "+s+" and "+j+": the geometry cache is incomplete");
          if (kv > MAXKAGAN) { kagOut++; continue; } }
        for (int e=0;e<2;e++) {
          double[] vj = UPPER ? upTravel(j,e) : travel(j,e);    // the post-jump direction
          double[] ed = UPPER ? sub(upTrail(j,e), upLead(s,d)) : sub(trail(j,e), lead(s,d));   // the jump vector (upper-edge ends; before, the edge path at mid-depth)
          double aD = ang(v, vj);                               // post-jump direction vs pre-jump direction
          boolean shortPath = UPPER ? norm(ed) <= TOL           // the two ends within TOL: the vector's direction is mapping noise, path tests skipped
              : junction.contains(((long)s*n+j)*4 + (d==0 ? 1 : 0)*2 + (e==0 ? 0 : 1));   // leading edge of s, trailing edge of j within TOL: a junction, path tests skipped
          double aE = shortPath ? 0 : ang(v, ed);               // jump vector vs pre-jump direction
          double aF = shortPath ? 0 : ang(ed, vj);              // pivot: jump vector vs post-jump direction
          boolean pathOK = aE < MAXPATH, dirOK = aD < MAXTURN, nopivot = aF < 90;
          if (Math.abs(aD-MAXTURN)<10 || (!shortPath && (Math.abs(aE-MAXPATH)<10 || Math.abs(aF-90)<10))) nearLimit++;
          if (pathOK && dirOK && nopivot) { fl.add(j); fl.add(e); int kind = shortPath ? 1 : 2; fl.add(kind); fl.add(jj[1]); kinds[kind]++; nCand++; }
          else { turnOut++; if (!pathOK) turnPath++; if (!dirOK) turnDir++; if (!nopivot) turnPivot++; }
        } }
      cand[s][d] = fl.stream().mapToInt(Integer::intValue).toArray();
    }
    // one connection per (departing fault, direction, landing fault): the closest passing pair, exact ties kept
    Map<Long, Integer> best = new HashMap<>();
    for (int s=0;s<n;s++) for (int d=0;d<2;d++) { int[] cl = cand[s][d]; for (int q=0;q<cl.length;q+=4) {
      long key = ((long)parent[s]*2 + d)*1000003L + parent[cl[q]]; best.merge(key, cl[q+3], Math::min); } }
    long kept = 0, all = 0;
    candM = new int[n][2][]; if (RUNLEN > 0 || DSCAP > 0) cand3 = new int[n][2][];
    for (int s=0;s<n;s++) for (int d=0;d<2;d++) { int[] cl = cand[s][d]; List<Integer> f2 = new ArrayList<>(), m2 = new ArrayList<>(), c2 = new ArrayList<>();
      for (int q=0;q<cl.length;q+=4) { all++; long key = ((long)parent[s]*2 + d)*1000003L + parent[cl[q]];
        if (!CONNECTION.equals("closest") || cl[q+3] == best.get(key)) { f2.add(cl[q]); f2.add(cl[q+1]); f2.add(cl[q+2]); m2.add(traceM(s, cl[q])); c2.add(cl[q+3]); kept++; } }   // the jump on the traces (2026-12-18; 0 within TOL; before, 3D, 0 at a junction); and in 3D (RUNLEN)
      cand[s][d] = f2.stream().mapToInt(Integer::intValue).toArray(); candM[s][d] = m2.stream().mapToInt(Integer::intValue).toArray();
      if (RUNLEN > 0 || DSCAP > 0) cand3[s][d] = c2.stream().mapToInt(Integer::intValue).toArray(); }
    System.out.printf("connections kept: %d of %d candidate landings (%d fault pairs x directions)%n", kept, all, best.size());
    if (PEMP) setupGapShares();
    System.out.println("candidate pairs (x direction) left out by the Kagan limit: "+kagOut);
    System.out.printf("candidate landings (subsection x direction, landing x direction) left out by the turn limits, of the pairs within the Kagan limit: %d (jump path %.0f deg or more from the direction of travel %d, post-jump direction %.0f deg or more from it %d, pivot of 90 deg or more %d; one landing may fail several)%n",
        turnOut, MAXPATH, turnPath, MAXTURN, turnDir, turnPivot);
    System.out.printf("candidate landings (subsection x direction): %d; jump path tested %d, at a junction ("+(UPPER ? "upper-edge ends" : "edges")+" within %.0f m: path tests skipped) %d; within 10 deg of a limit (tested) %d%n",
        nCand, kinds[2], TOL*1000, kinds[1], nearLimit);
    // unit travel vectors, and Kagan angles between fault sections (GLOBAL checks)
    U = new double[n][]; for (int i=0;i<n;i++) { double[] v = sub(Ex[i], Sx[i]); double nv = norm(v); U[i] = new double[]{v[0]/nv, v[1]/nv, v[2]/nv}; }
    if (GLOBAL && MAXKAGAN < 180) setupKagan(dir);
    if (SLIPAREA && AREA.length != n) throw new IllegalStateException("areas: "+AREA.length+" rows for "+n+" subsections");
    if (PCONS) { if (AREA.length != n) throw new IllegalStateException("areas: "+AREA.length+" rows for "+n+" subsections");
      setupPrestress(dir);
      if (PNODES == null) System.out.println("probability: conserved: each option's q = 1 - exp(-score x slip / (M0 + dsig x margin)), M0 "+PM0[0]+" MPa, dsig "+PDSIG[0]
          +" MPa, margin 1 + 2 (P.n)(P.u) (P the departing subsection's P axis; n, u the receiver's normal and slip vector); the options share 1 - prod(1 - q) in proportion to q");
      else { System.out.println("probability: conserved: each option's q = 1 - exp(-score x slip / (M0 + dsig x margin)), at "+PK+" parameter nodes ("+new File(PNODES).getName()
          +"), a path's P the nodes' weighted mean, margin 1 + 2 (P.n)(P.u) (P the departing subsection's P axis; n, u the receiver's normal and slip vector); the options share 1 - prod(1 - q) in proportion to q");
        StringBuilder sb = new StringBuilder("parameter nodes (M0 MPa, dsig MPa, weight):");
        for (int k=0;k<PK;k++) sb.append(String.format(" (%s, %s, %.6g)", PM0[k], PDSIG[k], PW[k])); System.out.println(sb); } }
    if (PEMP) { setupEmpirical(dir);
      String f = "each step's q = exp(-w (1 - g) d/lamSS - g d/lamGap - (1 - w) (1 - g) d/lamDS - A/lamBend), w = "+(WSHARE.equals("cos2") ? "cos^2(rake)" : "|cos(rake)| / (|cos(rake)| + |sin(rake)|)")+" of the departing subsection, d the jump distance on the fault traces (km; their closest approach in map view, 0 within the mapping tolerance; 0 along a fault), g its gap share (cos^2 of the angle between the direction of travel and the path from the leading trace end to the landing's trailing one, 0 from 90 deg), A the turn between the directions of travel (deg); every subsection boundary, the first fault section's included; a path's P the product, exp(-X_SS/lamSS - X_DS/lamDS - X_BEND/lamBend - X_GAP/lamGap)"
          + (EBC < 1 ? String.format("; dip-slip bends charged with weight %s and passing with weight %s: exp(-X_BEND/lamBend) replaced by the weighted mean of it and exp(-X_BEND_SS/lamBend), X_BEND_SS = sum w A", EBC, 1 - EBC) : "");
      if (PPOST == null) System.out.println("probability: empirical: "+f+"; lamSS "+ELAM[0][0]+" km, lamDS "+ELAM[1][0]+" km, lamBend "+ELAM[2][0]+" deg, lamGap "+ELAM[3][0]+" km");
      else System.out.println("probability: empirical: "+f+"; its mean over the length scales' posterior ("+new File(PPOST).getName()+": "
          +ELAM[0].length+", "+ELAM[1].length+", "+ELAM[2].length+", "+ELAM[3].length+" rows; medians "+String.format("%.4g km, %.4g km, %.4g deg, %.4g km", emedian(0), emedian(1), emedian(2), emedian(3))+")"); }
    if (DSCAPALL && DSCAP == 0) throw new IllegalArgumentException("-Ddscapall: only with -Ddscap, the cap it applies to every jump");
    if (DSCAP != 0) setupDsCap();   // (after the gap shares and the rakes' w, setupEmpirical's; before any plan)
    if (!BENDMAP && !BENDTOL.equals("none")) throw new IllegalArgumentException("-Dbendtol "+BENDTOL+": 'none' or 'mapping'");
    if (BENDMAP && !(PEMP && CONNECTION.equals("bestpair")))
      throw new IllegalArgumentException("-Dbendtol=mapping: only with the empirical probability ('bestpair'), which charges the turns");
    if (BENDMAP) { BHALF = new double[n]; for (int i=0;i<n;i++) BHALF[i] = Math.toDegrees(Math.atan(TOL / norm(sub(Ex[i], Sx[i]))));
      double[] h = BHALF.clone(); Arrays.sort(h);
      System.out.printf("bends within the mapping tolerance (-Dbendtol=mapping): a turn A between subsections s and j not charged when A <= atan(TOL/L_s) + atan(TOL/L_j), L a subsection's chord (its direction of travel), TOL %.0f m; atan(TOL/L) median %.3f deg, largest %.3f deg%n",
          TOL*1000, h[n/2], h[n-1]); }
    if (!(PFLOOR >= 0 && PFLOOR < 1)) throw new IllegalArgumentException("-Dpfloor "+PFLOOR+": from 0 (off) to below 1");
    if (PFLOOR > 0 && !(PEMP && CONNECTION.equals("bestpair")))
      throw new IllegalArgumentException("-Dpfloor: only with the empirical probability ('bestpair'), whose P only falls along a path");
    if (LANDROOM && !CONNECTION.equals("bestpair")) throw new IllegalArgumentException("-Dlandroom: under 'bestpair'");
    if (LJDIRECT && !LEASTJUMP) throw new IllegalArgumentException("-Dljdirect: with -Dleastjump");
    if (PLUSCLOSEST && !(PEMP && CONNECTION.equals("bestpair"))) throw new IllegalArgumentException("-Dplusclosest: under 'bestpair', with the empirical probability");
    if (PLUSCLOSEST) System.out.println("plus closest (-Dplusclosest=true): each plan also keeps, per neighbouring fault, the closest crossing that passes");
    if (FROMSTART && !(PEMP && CONNECTION.equals("bestpair") && NOINDIRECT)) throw new IllegalArgumentException("-Dfromstart: under 'bestpair', with the empirical probability and no indirect paths");
    if (FROMSTART && (LEASTJUMP || LJDIRECT || PLUSCLOSEST)) throw new IllegalArgumentException("-Dfromstart replaces -Dleastjump, -Dljdirect and -Dplusclosest");
    if (FROMSTART && !(FSORDER.equals("trace_3d_length") || FSORDER.equals("trace_3d") || FSORDER.equals("trace") || FSEITHER || FSPARETO)) throw new IllegalArgumentException("-Dfsorder "+FSORDER+": trace, trace_or_3d, pareto, trace_3d_length or trace_3d");
    if (FSPARETO && (FSPOOL || FSPMAX)) throw new IllegalArgumentException("-Dfsorder=pareto: not with -Dfspool or -Dfspmax (trace_or_3d's)");
    if (FROMSTART && FS3D && FSEXACT == null) throw new IllegalArgumentException("-Dfromstart with -Dfsorder="+FSORDER+" needs -Dfsexact: the exact 3D distances of every near.csv pair");
    if (FSPOOL && !(FROMSTART && FSEITHER)) throw new IllegalArgumentException("-Dfspool: with -Dfromstart and -Dfsorder=trace_or_3d (the two searches it pools)");
    if (SURVEY != null && !(FROMSTART && FSEITHER)) throw new IllegalArgumentException("-Dsurvey: with -Dfromstart and -Dfsorder=trace_or_3d (the writing search's decisions)");
    if (FSPMAX && !FSPOOL) throw new IllegalArgumentException("-Dfspmax: with -Dfspool");
    if (FSPMAX) System.out.println("the most P (-Dfspmax): a landing also kept where its P is at least the most of any route from the start to it that the trace, 3D and P searches follow (a fourth search, best-first by P); the P search's routes count toward the leasts too");
    if (FROMSTART && FSPARETO) System.out.println("least jumping from each start (pareto): one search, best-first by P at the landing; a landing refused where one route from the same start reaches its subsection (landing on it, or earlier on its fault section and walking on) with at least its P, no more total jump on the traces and no more in 3D (exact, 0 within TOL), and better on one");
    else if (FROMSTART && !FSEITHER) System.out.println("least jumping from each start: routes to a landing compared by "+"the total jump on the traces"+(FS3D ? ", then the total 3D jump (exact, 0 within TOL)" : "")+(FSLEN ? ", then the on-fault distance" : "")+" (-Dfsorder="+FSORDER+")");
    if (FROMSTART && FSEITHER) System.out.println("least jumping from each start: a landing kept where its total jump on the traces is at most the least there, or its total 3D jump (exact, 0 within TOL) at most the least there, "+(FSPOOL ? (FSPMAX ? "each least over the routes the trace, 3D and P searches from the start follow" : "each least over the routes either of two searches from the start follows")+" (-Dfspool: pooled minima; each search's drops by its own total)" : "each least from its own search from the start")+(FSPMAX ? " (-Dfsorder=trace_or_3d: four searches per start under -Dfspmax, the trace, 3D and P searches, then the writing search)" : " (-Dfsorder=trace_or_3d: three searches per start, the third writing)"));
    if (FROMSTART) System.out.println("least jumping from each start (-Dfromstart=true): no plans; every crossing that passes is a candidate, and a landing is kept only where no kept rupture from the same start reaches its subsection " + (FSPARETO ? "with at least its P and no more jumping, better on one (pareto, below)" : "with less jumping") + " (landing on it, or earlier on its fault section and walking on)");
    if (LANDROOM && !FROMSTART) System.out.println("landing room (-Dlandroom=true): a plan chooses only landing directions with room (min("+MINPER+", the fault section's size) subsections ahead, in the subset)");
    if (FROMSTART) System.out.println("landing room: every crossing needs room on its landing (min("+MINPER+", the fault section's size) subsections ahead, in the subset), as under -Dlandroom" + (JUMPLAND ? "; under -Djumpland every jump (a walk across a junction needs none)" : ""));
    if (LJDIRECT) System.out.println("direct crossings (-Dljdirect=true): the detour rule counts every crossing that passes in the plan of a fault the rupture has left (with room), not only the plan's own, each as a planned jump's coverage");
    if (PFLOOR > 0 && FROMSTART && FSPARETO) System.out.println("pruning: a path is neither written nor extended once its P is at or below "+PFLOOR+" (-Dpfloor; under -Dfsorder=pareto exact: a route at or below it refuses none above it)");
    else if (PFLOOR > 0 && FROMSTART && FSEITHER) System.out.println("pruning: a path is not written once its P is at or below "+PFLOOR+" (-Dpfloor); under -Dfromstart it is still followed by the searches that set the leasts and the most P (it may set one), and neither written nor extended by the writing search");
    else if (PFLOOR > 0 && FROMSTART) System.out.println("pruning: a path is not written once its P is at or below "+PFLOOR+" (-Dpfloor), but still followed under -Dfromstart: it may set a least jumping");
    else if (PFLOOR > 0) System.out.println("pruning: a path is neither written nor extended once its P is at or below "+PFLOOR
        +" (-Dpfloor; P only falls along a path, so every rupture above it is built as without)");
    // stiffness
    loadStiff(stiffDir);
    RUN = new int[n][2][]; RUNOK = new boolean[n][2]; long runShort = 0, runNoStiff = 0;
    for (int j=0;j<n;j++) { int[] one = {j};
      for (int e=0;e<2;e++) { int[] r = one;
        if (LANDMIN) { int k = Math.min(MINPER, parentSize[j]); List<Integer> rl = new ArrayList<>(); int x = j;
          while (rl.size() < k) { rl.add(x); x = e==0 ? nextS[x] : prevS[x]; if (x < 0 || !inSubset[x]) break; }
          if (rl.size() > 1) r = rl.stream().mapToInt(Integer::intValue).toArray();
          if (inSubset[j] && rl.size() < k) runShort++; }
        RUN[j][e] = r; RECV_MAX = Math.max(RECV_MAX, r.length);
        boolean ok = true; for (int x : r) if (recL[x] == 0) ok = false; RUNOK[j][e] = ok;
        if (LANDMIN && inSubset[j] && recL[j] > 0 && !ok) runNoStiff++; } }
    if (LANDMIN) System.out.println("landing receivers: "+runShort+" landings (subsection x direction) with fewer than the minimum ahead; "
        +runNoStiff+" with a receiver lacking stiffness (not scored)");
    if (LEASTJUMP) ljSetup();
    if (FROMSTART && FS3D) setupFsExact();
    // build
    ConcurrentHashMap<String, Boolean> dummy = null;
    // each set of subsections is stored once, by the path that builds it with the smallest total jump distance (2026-12-09:
    // the first path to arrive depended on the order of exploration and on thread timing); with the empirical P
    // (2026-12-31, the user's choice), by the path with the highest P, at equal P the smaller exposures (X_SS first), the
    // path whose P and exposures the set gets: its total jump, which h(x) takes, is then that path's, and does not depend
    // on -Dpfloor (the least-jump path could be one cut at the floor). Paths are written to a temporary file when their set
    // is new or improves on its best so far, then one pass keeps each set's best.
    // the table's starting size, 2^seenlog2 slots (default 2^24; it doubles when half full, holding both copies while it
    // copies): -Dseenlog2=28 sizes it once for ~130M ruptures, so a 100 km budget's build needs no doubling (2026-12-19)
    int seenLog2 = Integer.getInteger("seenlog2", 24);
    if (seenLog2 < 10 || seenLog2 > 30) throw new IllegalArgumentException("seenlog2 "+seenLog2+": from 10 to 30");
    LongMin seen = new LongMin(1<<seenLog2, PCONS ? PK : 1, PEMP ? NX : 0);
    File tmp = outFile.equals("none") ? null : new File(outFile+".paths.tmp");
    DataOutputStream out = tmp == null ? null : new DataOutputStream(new BufferedOutputStream(new FileOutputStream(tmp), 1<<20));
    if (SURVEY != null) { SVNEAR = Math.round(TOL*1000);   // (-Dsurvey: its header)
      SVOUT = new DataOutputStream(new BufferedOutputStream(new java.util.zip.GZIPOutputStream(new FileOutputStream(SURVEY), 1<<16), 1<<20));
      SVOUT.writeInt(0x53525631); SVOUT.writeInt(2); SVOUT.writeInt(n); SVOUT.writeInt((int) SVNEAR); }
    AtomicInteger nextStart = new AtomicInteger(); long t0 = System.currentTimeMillis();
    AtomicLong nUnique = new AtomicLong();
    ExecutorService ex = Executors.newFixedThreadPool(nth); List<Future<?>> fs = new ArrayList<>();
    List<Walker> walkers = Collections.synchronizedList(new ArrayList<>());   // (their switch counters, summed below)
    for (int th=0; th<nth; th++) fs.add(ex.submit(() -> {
      Walker w = new Walker(seen, out, nUnique); walkers.add(w);
      int k; while ((k = nextStart.getAndIncrement()) < 2*n) { int s0 = k/2, d0 = k%2; if (!inSubset[s0]) continue;
        if (System.currentTimeMillis() > deadline || nEmit.get() > maxEmit) break;
        w.start(s0, d0); }
      return null; }));
    // a worker's failure (e.g. out of memory) ends the run with an error: without the exit the pool's other threads
    // keep the JVM alive after main has thrown, and the caller waits forever (found 2026-12-08)
    try { for (Future<?> f : fs) f.get(); }
    catch (ExecutionException e) { System.err.println("a worker failed: "+e.getCause()); e.getCause().printStackTrace(); System.exit(1); }
    ex.shutdown();
    if (SVOUT != null) { SVOUT.close();
      System.out.printf("survey records (-Dsurvey, %s): %d starts, %d arrivals kept, %d refused within %d m of a least or where %s search reached the landing, %d ruptures written%n",
          SURVEY, SVSTARTS.get(), SVKEPT.get(), SVNEARN.get(), SVNEAR, FSPMAX ? "no" : "neither", SVEMITS.get()); }
    long nPaths = 0, nKept = 0, pZero = 0; double pSum = 0;
    if (out != null) { out.close();
      boolean relp = CONNECTION.equals("bestpair");
      String pFile = (outFile.endsWith(".bin") ? outFile.substring(0, outFile.length()-4) : outFile) + "_relp.bin";
      String nFile = (outFile.endsWith(".bin") ? outFile.substring(0, outFile.length()-4) : outFile) + "_pnodes.bin";
      String xFile = (outFile.endsWith(".bin") ? outFile.substring(0, outFile.length()-4) : outFile) + "_pexp.bin";
      boolean nodes = relp && PCONS && PK > 1; float[] fb = new float[PK]; double[] nSum = new double[PK];
      boolean expo = relp && PEMP; double[] xb = new double[NX]; double pMed = 0; double[] xMax = new double[NX];
      try (DataInputStream in = new DataInputStream(new BufferedInputStream(new FileInputStream(tmp), 1<<20));
           DataOutputStream fin = new DataOutputStream(new BufferedOutputStream(new FileOutputStream(outFile), 1<<20));
           DataOutputStream pout = relp ? new DataOutputStream(new BufferedOutputStream(new FileOutputStream(pFile), 1<<20)) : null;
           DataOutputStream nout = nodes ? new DataOutputStream(new BufferedOutputStream(new FileOutputStream(nFile), 1<<20)) : null;
           DataOutputStream xout = expo ? new DataOutputStream(new BufferedOutputStream(new FileOutputStream(xFile), 1<<20)) : null) {
        short[] buf = new short[4096];
        // the posterior's medians, once (2026-12-21: recomputed for every rupture before, ~5,000 exp() each over the
        // posterior's rows: most of the 100 km build's 6.2 hours was this pass)
        final double[] em = new double[NE]; if (expo) for (int k=0;k<NE;k++) em[k] = emedian(k);
        while (true) { long key; try { key = in.readLong(); } catch (EOFException e) { break; }
          long cm = in.readLong(); double pq = in.readDouble(); int L = in.readShort(); for (int q=0;q<L;q++) buf[q] = in.readShort(); nPaths++;
          if (seen.take(key, cm, pq)) {
            nKept++; fin.writeShort(L); for (int q=0;q<L;q++) fin.writeShort(buf[q]);
            if (pout != null) { double pr = seen.pOf(key); pout.writeDouble(pr); pSum += pr; if (pr == 0) pZero++; }
            if (nout != null) { seen.nodesOf(key, fb); for (int k=0;k<PK;k++) { nout.writeFloat(fb[k]); nSum[k] += Math.pow(10, fb[k]); } }
            if (xout != null) { seen.exposuresOf(key, xb); for (int k=0;k<NX;k++) { xout.writeDouble(xb[k]); xMax[k] = Math.max(xMax[k], xb[k]); }
              pMed += Math.exp(-xb[0]/em[0] - xb[1]/em[1] - xb[3]/em[3])
                * (EBC * Math.exp(-xb[2]/em[2]) + (1 - EBC) * Math.exp(-xb[4]/em[2])); } } } }
      if (relp) System.out.printf("%s P: sum %.4f over %d ruptures, %d with P = 0 (%s)%n", PCONS ? (nodes ? "conserved (the nodes' weighted mean)" : "conserved") : PEMP ? (PPOST != null ? "empirical (the posterior mean)" : "empirical") : "relative Coulomb", pSum, nKept, pZero, pFile);
      if (expo) System.out.printf("empirical P at the posterior medians (lamSS %.4g km, lamDS %.4g km, lamBend %.4g deg, lamGap %.4g km): sum %.4f; the largest exposures X_SS %.2f km, X_DS %.2f km, X_BEND %.1f deg, X_GAP %.2f km, X_BEND_SS %.1f deg (%s)%n",
          emedian(0), emedian(1), emedian(2), emedian(3), pMed, xMax[0], xMax[1], xMax[2], xMax[3], xMax[4], new File(xFile).getName());
      if (nodes) { StringBuilder sb = new StringBuilder("conserved P at each node (from the float log10 values, "+new File(nFile).getName()+"): sums");
        for (int k=0;k<PK;k++) sb.append(String.format(" %.4f", nSum[k])); System.out.println(sb); }
      if (!tmp.delete()) System.err.println("could not delete "+tmp);
      if (nKept != nUnique.get()) throw new IllegalStateException("best-path pass kept "+nKept+" of "+nUnique.get()+" ruptures"); }
    System.out.printf("starts done %d/%d; emitted %d, unique %d; jump tests %d, passed %d; %.0f s%n", Math.min(nextStart.get(),2*n), 2*n,
        nEmit.get(), nUnique.get(), nTests.get(), nPass.get(), (System.currentTimeMillis()-t0)/1000.0);
    System.out.println("best paths: "+nImproved.get()+" ruptures found again by a path with "+(CONNECTION.equals("bestpair") && PEMP ? "more P (or as much and smaller exposures; the path stored is the one that gives the set its P)" : "a smaller total jump")+(out != null ? " ("+nPaths+" paths written, "+nKept+" kept)" : ""));
    if (CONNECTION.equals("bestpair")) { long[] sw = new long[15]; synchronized (walkers) { for (Walker w : walkers) for (int k=0;k<15;k++) sw[k] += w.sw[k]; }
      if (RUNLEN > 0) System.out.printf("running length: %d landing subsections left out at a departure (a rupture so far x a departure subsection x a landing subsection) as farther in 3D than the rupture's length %s%n", sw[7], RUNLEN == 1 ? "since its last jump" : "so far");
      System.out.printf("switch options in the walk ('bestpair' plans: a rupture so far x a departure subsection x a landing subsection and direction, within the setup's limits): %d considered, %d passed; rejected against the rupture so far by the turn limit (some subsection's direction) %d, the Kagan limit (some fault section's) %d, both %d; an earlier fault touched (no indirect paths) %d; the detour rule (where the others pass) %d. Each rejection stops every rupture that would grow through it%n",
          sw[0], sw[6], sw[2], sw[3], sw[4], sw[1], sw[5]);
      if (LEASTJUMP) System.out.printf("least jumping: %d planned walks (a fault entered x a walk that passes, per direction with room); %d jump landings left out at a departure (a planned walk reaches them); %d planned jumps dropped (the plan's walks or shorter jumps reach their landing with less jumping); %d route crossings checked (a walk from a route's fault onto a landing with stiffness), %d of them refused (against the rupture and the route so far: the running length, the whole-rupture checks, the detour rule or the stress test)%n", sw[9], sw[8], sw[10], sw[11], sw[12]);
      if (PLUSCLOSEST) System.out.printf("plus closest: %d closest crossings planned beside bestpair's (a fault entered x a neighbouring fault whose closest passing crossing is not bestpair's)%n", sw[14]);
      if (LJDIRECT) System.out.printf("direct crossings: %d counted for the detour rule (a fault entered x a crossing that passes there, with room, that its plan did not take and that its coverage did not already reach with as little jumping)%n", sw[13]); }
    if (FROMSTART && FSPARETO) System.out.printf("least jumping from each start (pareto): %d arrivals taken from the queues, %d of them refused (one route reached the landing with at least its P and no more jumping, better on one)%n", PA_ARR.get(), PA_DROP.get());
    else if (FROMSTART && !FSEITHER) { long ar = 0, dr = 0; synchronized (walkers) { for (Walker w : walkers) { ar += w.fsArr; dr += w.fsDrop; } }
      System.out.printf("least jumping from each start: %d arrivals taken from the queues, %d of them dropped (a kept rupture from the start reached the landing with less jumping)%n", ar, dr); }
    if (FROMSTART && FSEITHER) { long[] ar = new long[3], dr = new long[3]; long kt = 0, k3 = 0, du = 0;
      synchronized (walkers) { for (Walker w : walkers) { for (int k=0;k<3;k++) { ar[k] += w.fsArrP[k]; dr[k] += w.fsDropP[k]; } kt += w.fsKeptT; k3 += w.fsKept3; du += w.fsDropU; } }
      System.out.printf("least jumping from each start (trace_or_3d): the least trace jump's search %d arrivals, %d dropped; the least 3D jump's search %d arrivals, %d dropped; the writing search %d arrivals, %d dropped (%d of them where %s search reached the landing), %d kept by the trace jump, %d by the 3D jump alone%n",
        ar[0], dr[0], ar[1], dr[1], ar[2], dr[2], du, FSPMAX ? "no" : "neither", kt, k3);
      if (FSPOOL) { long pt = 0, px = 0, ut = 0, ux = 0; synchronized (walkers) { for (Walker w : walkers) { pt += w.fsPoolT; px += w.fsPoolX; ut += w.fsUnbT; ux += w.fsUnbX; } }
        System.out.printf("pooled minima (-Dfspool): the least trace jump lowered by the %s search's routes at %d subsections, the least 3D jump by the %s search's at %d (over every start); leasts that no route the writing search follows attains: %d on the traces, %d in 3D%n", FSPMAX ? "3D or P" : "3D", pt, FSPMAX ? "trace or P" : "trace", px, ut, ux); }
      if (FSPMAX) System.out.printf("the most P (-Dfspmax): the P search %d arrivals, %d dropped; its most P raised by the trace or 3D search's routes at %d subsections, and its routes lowered the least trace jump below both other searches' at %d subsections and the least 3D jump at %d (over every start); the writing search kept %d arrivals by P alone; most P that no route the writing search follows attains: %d%n",
          PM_ARR.get(), PM_DROP.get(), PM_POOL.get(), PM_LT_T.get(), PM_LT_X.get(), PM_KEPTP.get(), PM_UNB.get()); }
    if (WCHK) System.out.printf("walk check: %d steps checked, %d stopped by the turn or Kagan checks, %d without receivers, %d by the stress test; %d not stress-tested (centroids within %s km)%n", WC_STEPS.get(), WC_TURN.get(), WC_NOSTIFF.get(), WC_STRESS.get(), WC_NEAR.get(), WC_NEAR_KM);
    if (JUMPLAND) System.out.printf("landings from a jump: %d walks across junctions followed%n", JL_WALKS.get());
    if (PFLOOR > 0) { long pr = 0; synchronized (walkers) { for (Walker w : walkers) pr += w.pruned; }
      System.out.printf("pruned at P <= %s: %d paths cut there, %s%n", PFLOOR, pr, FROMSTART && !FSEITHER && !FSPARETO ? "not written (still followed: -Dfromstart)" : "neither written nor extended"); }
    long peak = 0;   // (2026-12-15) the heap's use: each pool's peak, summed (an upper bound on the whole heap's peak)
    for (java.lang.management.MemoryPoolMXBean b : java.lang.management.ManagementFactory.getMemoryPoolMXBeans())
      if (b.getType() == java.lang.management.MemoryType.HEAP) peak += b.getPeakUsage().getUsed();
    System.out.printf("heap: peak at most %.1f GB of %.1f GB%n", peak/1e9, Runtime.getRuntime().maxMemory()/1e9);
  }

  // -Dfsexact (i,j,grid_km,exact_km: every near.csv pair's exact 3D distance, exact_all3.py; in the geometry cache since
  // 2026-12-29), metres (Math.round), per pair
  static Map<Long, Integer> readFsExact() throws IOException {
    Map<Long, Integer> ex = new HashMap<>();
    try (BufferedReader br = new BufferedReader(new FileReader(FSEXACT))) { String h = br.readLine();
      if (h == null || !h.trim().equals("i,j,grid_km,exact_km")) throw new IllegalArgumentException(FSEXACT+": the header must be i,j,grid_km,exact_km");
      String l; while ((l = br.readLine()) != null) { if (l.isBlank()) continue; String[] t = l.split(",");
        int i = Integer.parseInt(t[0]), j = Integer.parseInt(t[1]); int m = (int)Math.round(Double.parseDouble(t[3])*1000);
        ex.put((long)Math.min(i, j) << 32 | Math.max(i, j), m); } }
    return ex; }
  static int exactM(int i, int j) { Integer m = EXM.get((long)Math.min(i, j) << 32 | Math.max(i, j));
    if (m == null) throw new IllegalStateException(FSEXACT+" has no exact 3D distance for subsections "+i+" and "+j+": made for another geometry?");
    return m; }
  // -Dfromstart's 3D key: every candidate's exact 3D distance (EXM), metres, 0 within TOL
  static void setupFsExact() throws IOException {
    candX = new int[n][2][]; long nc = 0, n0 = 0, nt0 = 0; int tolm = (int)Math.round(TOL*1000);
    for (int s=0;s<n;s++) for (int d=0;d<2;d++) { int[] cl = cand[s][d]; if (cl == null) continue; candX[s][d] = new int[cl.length/3];
      for (int q=0;q<cl.length;q+=3) { int j = cl[q], m = exactM(s, j);
        int v = m <= tolm ? 0 : m; candX[s][d][q/3] = v; nc++; if (v == 0) { n0++; if (candM[s][d][q/3] > 0) nt0++; } } }
    System.out.printf("exact 3D distances (-Dfsexact): %d candidate entries, %d of them within %.0f m in 3D (counted 0), %d of those farther apart on the traces%n", nc, n0, TOL*1000, nt0); }
  static void setupKagan(String dir) throws IOException {
    double[][] mech = new double[n][]; try (BufferedReader br = new BufferedReader(new FileReader(dir+"/mech.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(","); mech[Integer.parseInt(t[0])] = new double[]{Double.parseDouble(t[1]),Double.parseDouble(t[2]),Double.parseDouble(t[3])}; } }
    Map<Integer,Integer> pi = new HashMap<>(); Map<Integer,Integer> first = new HashMap<>(); pidx = new int[n]; List<double[][]> ax = new ArrayList<>(); int nonUniform = 0;
    for (int i=0;i<n;i++) { Integer k = pi.get(parent[i]);
      if (k == null) { k = ax.size(); pi.put(parent[i], k); first.put(parent[i], i); ax.add(axes(mech[i])); }
      else if (!Arrays.equals(mech[i], mech[first.get(parent[i])])) nonUniform++;
      pidx[i] = k; }
    if (nonUniform > 0) System.out.println("WARNING: "+nonUniform+" subsections differ in mechanism from their fault section's first; its first used");
    int P = ax.size(); KP = new float[P][P];
    for (int x=0;x<P;x++) for (int y=x;y<P;y++) { float k = (float)kagan(ax.get(x), ax.get(y)); KP[x][y] = k; KP[y][x] = k; }
    System.out.println("Kagan angles between "+P+" fault sections computed"); }
  // the conserved probability's prestress (2026-12-15): per subsection, from its own strike, dip and rake (mech.csv), its
  // normal n and slip vector u (Aki & Richards, as axes) and its P axis (n - u)/sqrt(2), along which a single compression
  // drives it
  // the empirical probability (2026-12-16): each subsection's strike-slip share from its rake (mech.csv): -Dwshare
  // 'component' |cos| / (|cos| + |sin|) (2026-12-22), 'cos2' cos^2 (before)
  static void setupEmpirical(String dir) throws IOException {
    WSS = new double[n]; Arrays.fill(WSS, Double.NaN);
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/mech.csv"))) { br.readLine(); String l;
      if (!WSHARE.equals("component") && !WSHARE.equals("cos2")) throw new IllegalArgumentException("-Dwshare "+WSHARE+": component or cos2");
      while ((l=br.readLine())!=null) { String[] t=l.split(","); double r = Math.toRadians(Double.parseDouble(t[3])), c = Math.cos(r);
        WSS[Integer.parseInt(t[0])] = WSHARE.equals("cos2") ? c*c : Math.abs(c) / (Math.abs(c) + Math.abs(Math.sin(r))); } }
    for (int i=0;i<n;i++) if (Double.isNaN(WSS[i])) throw new IllegalStateException("mech.csv has no mechanism for subsection "+i); }
  // the jumps on the fault traces (2026-12-18): each subsection's trace ends (traces.csv), and per pair the closest
  // approach of their traces (trace_dist.csv, metres; 0 within TOL)
  // LEASTJUMP: the trace systems, each subsection's walks and the landings with routes (see -Dleastjump above)
  static int ljFind(int[] up, int a) { while (up[a] != a) a = up[a]; return a; }
  static void ljSetup() {
    if (!NOINDIRECT || !CONNECTION.equals("bestpair")) throw new IllegalArgumentException("-Dleastjump: with no indirect paths, under 'bestpair'");
    long t0 = System.currentTimeMillis(); int P = TOUCH.length; int[] up = new int[P]; for (int i=0;i<P;i++) up[i] = i;
    boolean[] inS = new boolean[P];
    for (int i=0;i<n;i++) if (inSubset[i]) inS[tpar[i]] = true;
    for (Map.Entry<Long,Integer> en : TRM.entrySet()) { if (en.getValue() != 0) continue;   // traces within TOL: one system (the subset's subsections only)
      int i = (int)(en.getKey() / n), j = (int)(en.getKey() % n); if (!inSubset[i] || !inSubset[j]) continue;
      int a = ljFind(up, tpar[i]), b = ljFind(up, tpar[j]); if (a != b) up[Math.max(a, b)] = Math.min(a, b); }
    LJSYS = new int[P]; Arrays.fill(LJSYS, -1); Map<Integer,Integer> sid = new HashMap<>(); List<List<Integer>> mem = new ArrayList<>();
    for (int t=0;t<P;t++) { if (!inS[t]) continue; int r = ljFind(up, t); Integer s = sid.get(r);
      if (s == null) { s = mem.size(); sid.put(r, s); mem.add(new ArrayList<>()); }
      LJSYS[t] = s; mem.get(s).add(t); }
    LJMEM = new int[mem.size()][]; int multi = 0, big = 0, nf = 0;
    for (int s=0;s<mem.size();s++) { LJMEM[s] = mem.get(s).stream().mapToInt(Integer::intValue).toArray(); nf += LJMEM[s].length;
      if (LJMEM[s].length > 1) multi++; big = Math.max(big, LJMEM[s].length); }
    LJW = new int[2*n][]; LJHAS = new boolean[2*n]; long nw = 0, nl = 0, nh = 0;
    for (int x=0;x<n;x++) for (int e=0;e<2;e++) { int[] c = cand[x][e]; if (c == null) continue; int[] w = new int[c.length/3]; int k = 0;
      for (int q=0;q<c.length;q+=3) if (candM[x][e][q/3] == 0) w[k++] = q;   // a walk: the traces within TOL
      LJW[x*2+e] = Arrays.copyOf(w, k); nw += k; }
    for (int j=0;j<n;j++) for (int e=0;e<2;e++) { if (!inSubset[j] || recL[j] == 0) continue; nl++;
      for (int x = j, c = 1; x >= 0 && inSubset[x] && !LJHAS[j*2+e]; c++, x = e==0 ? nextS[x] : prevS[x]) {
        if (c < Math.min(MINPER, parentSize[x]) || LJW[x*2+e] == null) continue;
        for (int q : LJW[x*2+e]) { int b = cand[x][e][q], eb = cand[x][e][q+1]; if (recL[b] > 0 && RUNOK[b][eb] && ljRoom(b, eb)) { LJHAS[j*2+e] = true; break; } } }
      if (LJHAS[j*2+e]) nh++; }
    System.out.printf("least jumping (-Dleastjump=true, part of no indirect paths): no landing on a subsection with more jumping than another route would need to reach it (walks: traces within %.0f m; the detour rule per subsection, at landings; each walk route checked as the build would check it, against the rupture and the route so far, the stress test included); %d trace systems of the %d fault sections in the subset, %d of more than one fault section (the largest %d); %d walks (a subsection x direction x landing); %d of the %d landings (subsection x direction) with routes, %.1f s%n",
        TOL*1000, mem.size(), nf, multi, big, nw, nh, nl, (System.currentTimeMillis()-t0)/1000.0); }
  // room on a landing: min(MINPER, its fault section's size) subsections from j in direction e, in the subset
  static boolean ljRoom(int j, int e) { int k = Math.min(MINPER, parentSize[j]), x = j;
    for (int c=1;c<k;c++) { x = e==0 ? nextS[x] : prevS[x]; if (x < 0 || !inSubset[x]) return false; } return true; }
  // coverage (a plan's, per ParentID): entries b<<32 | eb<<31 | dm, each reaching b and every subsection beyond it in direction
  // eb to its fault section's end with dm metres of jumping. ljPut skips an entry another holds (as cheap, from as far back)
  static void ljPut(Map<Integer, long[]> D, int b, int eb, long dm) {
    long[] a = D.get(parent[b]);
    if (a != null) for (long x : a) { int b2 = (int)(x >>> 32), e2 = (int)(x >>> 31 & 1);
      if (e2 == eb && (x & 0x7FFFFFFFL) <= dm && (eb == 0 ? b2 <= b : b2 >= b)) return; }
    long v = (long)b << 32 | (long)eb << 31 | dm;
    if (a == null) a = new long[]{v}; else { a = Arrays.copyOf(a, a.length+1); a[a.length-1] = v; }
    D.put(parent[b], a); }
  // the least jumping by which coverage D reaches subsection g (Long.MAX_VALUE: not reached)
  static long ljD(Map<Integer, long[]> D, int g) {
    long[] a = D.get(parent[g]); long m = Long.MAX_VALUE; if (a == null) return m;
    for (long x : a) { int b = (int)(x >>> 32), eb = (int)(x >>> 31 & 1); if (eb == 0 ? b <= g : g <= b) m = Math.min(m, x & 0x7FFFFFFFL); }
    return m; }
  static void loadTraces(String dir) throws IOException {
    TS = new double[n][]; TE = new double[n][];
    if (!new File(dir+"/traces.csv").exists()) throw new IllegalStateException(dir+" has no traces.csv: a geometry cache from before 2026-12-18");
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/traces.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(","); int i = Integer.parseInt(t[0]);
        TS[i] = new double[]{Double.parseDouble(t[1]), Double.parseDouble(t[2])}; TE[i] = new double[]{Double.parseDouble(t[3]), Double.parseDouble(t[4])}; } }
    for (int i=0;i<n;i++) if (TS[i] == null) throw new IllegalStateException("traces.csv has no trace for subsection "+i);
    TRM = new HashMap<>();
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/trace_dist.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(","); double km = Double.parseDouble(t[2]);
        int i=Integer.parseInt(t[0]), j=Integer.parseInt(t[1]); int m = km <= TOL ? 0 : (int)Math.round(km*1000); TRM.put((long)i*n+j, m); TRM.put((long)j*n+i, m); } } }
  static int traceM(int s, int j) { Integer m = TRM.get((long)s*n+j);
    if (m == null) throw new IllegalStateException("trace_dist.csv has no distance for subsections "+s+" and "+j+": the geometry cache is incomplete");
    return m; }
  // the empirical probability (2026-12-18): per candidate (s, d, its q-th landing j, e), the jump's gap share from the trace
  // ends (0 for a jump of 0)
  static void setupGapShares() {
    candG = new double[n][2][]; long nz = 0, nTol = 0;
    for (int s=0;s<n;s++) for (int d=0;d<2;d++) { int[] cl = cand[s][d]; int k = cl.length/3; candG[s][d] = new double[k];
      for (int q=0;q<cl.length;q+=3) { int j = cl[q], e = cl[q+1], m = candM[s][d][q/3];
        candG[s][d][q/3] = m > 0 ? gapShare(s, d, j, e) : 0; if (m > 0) nz++; else nTol++; } }
    System.out.println("candidate landings on the fault traces: "+nz+" apart, "+nTol+" within the mapping tolerance (0)"); }
  // -Ddscap (DIP-SLIP CAP above; this rule 2026-12-22): the candidates whose dip-slip part, (1 - w) times their closest
  // 3D approach, is over the cap left out
  static void setupDsCap() throws IOException {
    if (!(DSCAP > 0) || Double.isInfinite(DSCAP)) throw new IllegalArgumentException("-Ddscap "+DSCAP+": a distance in km > 0 (0: off)");
    if (!(PEMP && CONNECTION.equals("bestpair"))) throw new IllegalArgumentException("-Ddscap: only with the empirical probability ('bestpair'), whose dip-slip part it caps");
    if (DSEXACT == null) throw new IllegalArgumentException("-Ddscap needs -Ddscapexact: exact_dist3.py's exact 3D distances near the cap");
    Map<Long, Double> ex = new HashMap<>();
    try (BufferedReader br = new BufferedReader(new FileReader(DSEXACT))) { String h = br.readLine();
      if (h == null || !h.trim().equals("i,j,grid_km,exact_km")) throw new IllegalArgumentException(DSEXACT+": the header must be i,j,grid_km,exact_km");
      String l; while ((l = br.readLine()) != null) { if (l.isBlank()) continue; String[] t = l.split(",");
        int i = Integer.parseInt(t[0]), j = Integer.parseInt(t[1]); double x = Double.parseDouble(t[3]);
        ex.put((long)i*n+j, x); ex.put((long)j*n+i, x); } }
    long left = 0, left90 = 0, exact = 0, exactIn = 0, all = 0;
    for (int s=0;s<n;s++) { double v = DSCAPALL ? 1 : 1 - WSS[s];   // the departing subsection's dip-slip share (-Ddscapall: 1, the whole jump)
      for (int d=0;d<2;d++) { int[] cl = cand[s][d]; int k = cl.length/3;
        int[] f2 = new int[cl.length], m2 = new int[k], c32 = new int[k]; double[] g2 = new double[k]; int kk = 0;
        for (int q=0;q<cl.length;q+=3) { int j = cl[q]; all++;
          double grid = cand3[s][d][q/3] / 1000.0, d3 = grid;
          if (v * grid > DSCAP) { Double x = ex.get((long)s*n+j);
            if (x != null) { d3 = x; exact++; if (v * d3 <= DSCAP) exactIn++; }
            else if (v * (grid - DSBAND) <= DSCAP) throw new IllegalStateException(DSEXACT+" has no exact distance for subsections "+s+" and "+j+" (near.csv "+grid+" km): made for another cap, share or geometry?"); }
          if (v * d3 > DSCAP) { left++; if (WSS[s] < 1e-12) left90++; continue; }
          f2[3*kk] = cl[q]; f2[3*kk+1] = cl[q+1]; f2[3*kk+2] = cl[q+2]; m2[kk] = candM[s][d][q/3]; c32[kk] = cand3[s][d][q/3]; g2[kk] = candG[s][d][q/3]; kk++; }
        cand[s][d] = Arrays.copyOf(f2, 3*kk); candM[s][d] = Arrays.copyOf(m2, kk); cand3[s][d] = Arrays.copyOf(c32, kk);
        candG[s][d] = Arrays.copyOf(g2, kk); } }
    if (DSCAPALL) System.out.printf("dip-slip cap (-Ddscap=%s) on every jump (-Ddscapall): the closest 3D approach of its two subsections (steps and gaps alike), whatever the departing subsection's mechanism, at most %s km: candidates over it left out before a fault's landing is chosen, every other's q as without the cap; of %d candidate landings, %d left out (%d of them rake +-90, w 0); exact 3D distances (%s) for the %d over it by near.csv's, %d of them within it%n",
        DSCAP, DSCAP, all, left, left90, new File(DSEXACT).getName(), exact, exactIn);
    else System.out.printf("dip-slip cap (-Ddscap=%s): a jump's dip-slip part, (1 - w) times the closest 3D approach of its two subsections (steps and gaps alike), at most %s km: candidates over it left out before a fault's landing is chosen, every other's q as without the cap; of %d candidate landings, %d left out (%d of them rake +-90, w 0); exact 3D distances (%s) for the %d over it by near.csv's, %d of them within it%n",
        DSCAP, DSCAP, all, left, left90, new File(DSEXACT).getName(), exact, exactIn); }
  // the turn (degrees) from s's direction of travel (d) to j's (e): travel() and ang() as the candidate tests compute them
  static double turn(int s, int d, int j, int e) { return ang(travel(s, d), travel(j, e)); }
  // the turn the empirical P charges from s to j (-Dbendtol=mapping, 2026-12-21: 0 within the mapping error)
  static double bendA(double A, int s, int j) { return BENDMAP && A <= BHALF[s] + BHALF[j] ? 0 : A; }
  // a jump's gap share (2026-12-17): cos^2 of the angle between s's direction of travel (d) and the jump path, 0 at 90
  // deg or more (and for a path of length 0); since 2026-12-18 in map view on the traces: s's trace from its first point
  // to its last (d 0) or back (d 1), the path from its leading trace end to j's trailing one (e); before, the edge
  // midpoints at mid-depth (the candidate test's path)
  static double gapShare(int s, int d, int j, int e) { double[] ls = d==0 ? TE[s] : TS[s], fs = d==0 ? TS[s] : TE[s], tj = e==0 ? TS[j] : TE[j];
    double[] v = {ls[0]-fs[0], ls[1]-fs[1]}, p = {tj[0]-ls[0], tj[1]-ls[1]};
    double nv = Math.hypot(v[0], v[1]), np = Math.hypot(p[0], p[1]); if (!(nv > 0) || !(np > 0)) return 0;
    double c = (v[0]*p[0] + v[1]*p[1]) / (nv * np); return c > 0 ? c * c : 0; }
  // the empirical probability's posterior (2026-12-16): rows param,lambda,weight (lambda > 0, weight > 0, per param
  // normalised here), each of EPAR present; then ln f tabulated
  static void readPosterior(String f) throws IOException {
    List<List<double[]>> rows = new ArrayList<>(); for (int p=0;p<NE;p++) rows.add(new ArrayList<>());
    List<String> al = java.nio.file.Files.readAllLines(new File(f).toPath());
    if (al.isEmpty() || !al.get(0).trim().equals("param,lambda,weight")) throw new IllegalArgumentException(f+": the header must be param,lambda,weight");
    for (String l : al.subList(1, al.size())) { if (l.isBlank()) continue; String[] t = l.split(","); int p = Arrays.asList(EPAR).indexOf(t[0].trim());
      if (p < 0) throw new IllegalArgumentException(f+": unknown param "+t[0]);
      double lam = Double.parseDouble(t[1]), w = Double.parseDouble(t[2]);
      if (!(lam > 0) || !(w > 0) || Double.isInfinite(lam) || Double.isInfinite(w)) throw new IllegalArgumentException(f+": lambda and weight must be > 0 and finite: "+l);
      rows.get(p).add(new double[]{lam, w}); }
    for (int p=0;p<NE;p++) { List<double[]> r = rows.get(p); if (r.isEmpty()) throw new IllegalArgumentException(f+": no rows for "+EPAR[p]);
      double sw = 0; for (double[] x : r) sw += x[1];
      ELAM[p] = new double[r.size()]; ELW[p] = new double[r.size()];
      for (int k=0;k<r.size();k++) { ELAM[p][k] = r.get(k)[0]; ELW[p][k] = Math.log(r.get(k)[1] / sw); }
      int N = (int)Math.round(EXMAX[p] / EH[p]) + 1; double[] T = ETAB[p] = new double[N]; final int pp = p;
      java.util.stream.IntStream.range(0, N).parallel().forEach(i -> T[i] = lnfSum(pp, i * EH[pp])); } }   // (each entry on its own: the same in any order)
  // ln f_p(X): ln of the posterior mean of exp(-X/lambda), summed over the rows (log-sum-exp, in row order)
  static double lnfSum(int p, double X) { double[] L = ELAM[p], W = ELW[p]; double m = Double.NEGATIVE_INFINITY;
    for (int k=0;k<L.length;k++) m = Math.max(m, W[k] - X/L[k]);
    double sm = 0; for (int k=0;k<L.length;k++) sm += Math.exp(W[k] - X/L[k] - m); return m + Math.log(sm); }
  // ln f_p(X): one length scale, -X/lambda; the posterior, the table (linear between its points) up to EXMAX, the sum beyond
  static double lnf(int p, double X) {
    if (PPOST == null) return -X / ELAM[p][0];
    double[] T = ETAB[p]; if (X > EXMAX[p]) return lnfSum(p, X);
    double u = X / EH[p]; int i = (int)u; if (i >= T.length - 1) i = T.length - 2; double fr = u - i;
    return T[i] + fr * (T[i+1] - T[i]); }
  // a path's P from its exposures x[o..o+NX); DS BENDS (EBC < 1): the bend factor the weighted mean of f_BEND(X_BEND) and
  // f_BEND(X_BEND_SS), in logs (log-sum-exp); with EBC 1, as before, to the bit
  static double pOfX(double[] x, int o) { double b = lnf(2, x[o+2]);
    if (EBC < 1) { double b2 = lnf(2, x[o+4]), m = Math.max(b, b2); b = m + Math.log(EBC * Math.exp(b - m) + (1 - EBC) * Math.exp(b2 - m)); }
    return Math.exp(lnf(0, x[o]) + lnf(1, x[o+1]) + b + lnf(3, x[o+3])); }
  // the posterior's median lambda of length scale p (the first row whose cumulative weight reaches 0.5; rows in file order)
  static double emedian(int p) { double c = 0; for (int k=0;k<ELAM[p].length;k++) { c += Math.exp(ELW[p][k]); if (c >= 0.5) return ELAM[p][k]; } return ELAM[p][ELAM[p].length-1]; }
  static void setupPrestress(String dir) throws IOException {
    PA = new double[n][]; PN = new double[n][]; PSV = new double[n][];
    double r2 = Math.sqrt(0.5);
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/mech.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(","); int i = Integer.parseInt(t[0]);
        double[][] nu = planeOf(Double.parseDouble(t[1]), Double.parseDouble(t[2]), Double.parseDouble(t[3])); PN[i] = nu[0]; PSV[i] = nu[1];
        PA[i] = new double[]{r2*(nu[0][0] - nu[1][0]), r2*(nu[0][1] - nu[1][1]), r2*(nu[0][2] - nu[1][2])}; } }
    for (int i=0;i<n;i++) if (PA[i] == null) throw new IllegalStateException("mech.csv has no mechanism for subsection "+i); }
  static double[][] planeOf(double strike, double dip, double rake) {
    double f = Math.toRadians(strike), d = Math.toRadians(dip), l = Math.toRadians(rake);
    double[] nn = {-Math.sin(d)*Math.sin(f), Math.sin(d)*Math.cos(f), -Math.cos(d)};
    double[] u = {Math.cos(l)*Math.cos(f)+Math.sin(l)*Math.cos(d)*Math.sin(f), Math.cos(l)*Math.sin(f)-Math.sin(l)*Math.cos(d)*Math.cos(f), -Math.sin(l)*Math.sin(d)};
    return new double[][]{nn, u}; }
  // how much less a compression along s's P axis drives j along its slip than it drives s, units of (sigma1 - sigma3)/2:
  // 1 + 2 (P.n)(P.u), n and u j's normal and slip vector
  static double margin(int s, int j) { double[] P = PA[s], nn = PN[j], u = PSV[j];
    return 1 + 2*(P[0]*nn[0] + P[1]*nn[1] + P[2]*nn[2])*(P[0]*u[0] + P[1]*u[1] + P[2]*u[2]); }
  // the average slip (m) of a rupture of area A km2: 10^(1.5 M + 9.05) / (3e10 A), M = log10 A + 4.2 (NZSHM22's scaling)
  static double slipOf(double A) { return Math.pow(10, 1.5*(Math.log10(A) + 4.2) + 9.05) / (3e10 * A * 1e6); }
  // an option's passing probability from its score v (MPa per metre of slip), the slip so far and its margin
  static double qOf(double v, double slip, double mg, int k) { double S = v*slip; if (!(S > 0)) return 0; return 1 - Math.exp(-S/(PM0[k] + PDSIG[k]*mg)); }
  static double[][] axes(double[] m) {      // T, P, B axes (north, east, down) from strike, dip, rake (Aki & Richards)
    double phi = Math.toRadians(m[0]), dl = Math.toRadians(m[1]), lam = Math.toRadians(m[2]);
    double[] nn = {-Math.sin(dl)*Math.sin(phi), Math.sin(dl)*Math.cos(phi), -Math.cos(dl)};
    double[] u = {Math.cos(lam)*Math.cos(phi)+Math.cos(dl)*Math.sin(lam)*Math.sin(phi), Math.cos(lam)*Math.sin(phi)-Math.cos(dl)*Math.sin(lam)*Math.cos(phi), -Math.sin(lam)*Math.sin(dl)};
    double r = Math.sqrt(0.5); double[] T = new double[3], Pp = new double[3];
    for (int k=0;k<3;k++) { T[k] = (nn[k]+u[k])*r; Pp[k] = (nn[k]-u[k])*r; }
    double[] B = {T[1]*Pp[2]-T[2]*Pp[1], T[2]*Pp[0]-T[0]*Pp[2], T[0]*Pp[1]-T[1]*Pp[0]};
    return new double[][]{T, Pp, B}; }
  static double kagan(double[][] A, double[][] B) {   // smallest rotation over the double couple's four-fold symmetry
    double best = 180; int[][] sym = {{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
    for (int[] sg : sym) { double tr = 0;   // trace of B^T S A = sum_k sg[k] (B_k . A_k)
      for (int k=0;k<3;k++) tr += sg[k]*(B[k][0]*A[k][0]+B[k][1]*A[k][1]+B[k][2]*A[k][2]);
      best = Math.min(best, Math.toDegrees(Math.acos(Math.max(-1, Math.min(1, (tr-1)/2))))); }
    return best; }
  static void loadStiff(String dir) throws IOException {
    List<int[]> hdr = new ArrayList<>(); Map<Integer, List<Object[]>> per = new HashMap<>(); long cnt = 0;
    for (File f : new File(dir).listFiles((d,nm) -> nm.startsWith("stiff_") && nm.endsWith(".bin"))) {
      try (DataInputStream in = new DataInputStream(new BufferedInputStream(new FileInputStream(f), 1<<20))) {
        while (true) { int j, i, L; boolean cap;
          try { j = in.readInt(); } catch (EOFException e) { break; }
          i = in.readInt(); L = in.readInt(); cap = in.readByte()==1;
          if (cap) throw new IllegalStateException("the stiffness cache "+dir+" has patch pairs stored capped (made before 2026-12-08, "
              +"when Stiff applied OpenSHA's cap): build a new one (the notebook's step 2)");
          float[] v = new float[2*L]; for (int q=0;q<v.length;q++) v[q] = in.readFloat();
          if (!inSubset[j] || !inSubset[i]) continue;
          per.computeIfAbsent(j, x -> new ArrayList<>()).add(new Object[]{i, v, L}); cnt++; } } }
    recSrc = new int[n][]; recDat = new float[n][][]; recL = new int[n]; srcPos = new int[n][];
    for (Map.Entry<Integer, List<Object[]>> e : per.entrySet()) { int j = e.getKey(); List<Object[]> L = e.getValue();
      recSrc[j] = new int[L.size()]; recDat[j] = new float[L.size()][];
      srcPos[j] = new int[n]; Arrays.fill(srcPos[j], -1);
      for (int q=0;q<L.size();q++) { Object[] o = L.get(q); recSrc[j][q]=(Integer)o[0]; recDat[j][q]=(float[])o[1]; recL[j]=(Integer)o[2]; srcPos[j][(Integer)o[0]] = q; } }
    System.out.println("stiffness pairs loaded: "+cnt);
  }

  // the sums over the sources of each receiver patch's (tau, sigma), receivers' patches one after another; returns the patch count
  static int accumulate(int[] run, int[] src, int ns, double[] T, double[] S) {
    int o = 0;
    for (int j : run) { int L = recL[j]; Arrays.fill(T,o,o+L,0); Arrays.fill(S,o,o+L,0);
      for (int q=0;q<ns;q++) { int p = srcPos[j][src[q]]; if (p < 0) continue; float[] v = recDat[j][p];
        for (int l=0;l<L;l++) { T[o+l]+=v[l]; S[o+l]+=v[L+l]; } }
      o += L; }
    return o; }
  // the section areas file (section_areas.py: id,area_km2 rows in id order, a header first)
  static double[] readColumn(String f, String what, int col) throws IOException {   // column col of a csv of id,... (one header line), ids 0, 1, ...
    List<String> al = java.nio.file.Files.readAllLines(new File(f).toPath()); List<Double> av = new ArrayList<>();
    for (String l : al.subList(1, al.size())) if (!l.isBlank()) { String[] t = l.split(","); if (Integer.parseInt(t[0]) != av.size()) throw new IllegalStateException(what+" out of order at "+t[0]); av.add(Double.parseDouble(t[col])); }
    return av.stream().mapToDouble(Double::doubleValue).toArray(); }
  static double medianOf(int L, double[] T, double[] S, double[] pool) {
    if (FASTMEDIAN) return fmedian(L, T, S, pool);
    int N = L*NMU;
    for (int l=0;l<L;l++) for (int m=0;m<NMU;m++) pool[l*NMU+m] = T[l] - 0.01*m*S[l];
    return WT == null ? median(pool, N) : wmedian(pool, N, L);
  }
  // the stress test's score for one model from the summed (tau, sigma) of L receiver patches (after accumulate; the
  // receivers' patches pooled as one receiver's): >= THR passes (RULE 0: the pooled dCFF median; RULE 1: the larger of the
  // two medians)
  static double scoreOf(int L, double[] T, double[] S, double[] pool) {
    if (RULE == 0) return medianOf(L, T, S, pool);
    for (int l=0;l<L;l++) pool[l] = T[l];                 // shear
    double sh = median(pool, L);
    for (int l=0;l<L;l++) pool[l] = -S[l];                // unclamping (sigma + in compression)
    double un = median(pool, L);
    return Math.max(sh, un); }
  // the score, or where it is not needed only whether it reaches THR: FASTSIGN (RULE 0) first weighs the values
  // T - 0.01 m S below THR, per patch a run of m's (the values are monotone in m, evaluated exactly as medianOf does), against
  // half the total: more than half below, the median is below (FAIL); less, it is not (any value >= THR, or the score itself
  // if needValue); exactly half (the median then halfway between two values), the full median decides. One median at most.
  static final double FAIL = -Double.MAX_VALUE;
  static double gate(int L, double[] T, double[] S, double[] pool, boolean needValue) {
    if (RULE == 0 && FASTSIGN) { int sg = signTest(L, T, S); if (sg < 0) return FAIL; if (sg > 0 && !needValue) return Double.MAX_VALUE; }
    return scoreOf(L, T, S, pool); }
  static double val(double t, double s, int m) { return t - 0.01*m*s; }   // as medianOf's T[l] - 0.01*m*S[l]
  static int signTest(int L, double[] T, double[] S) {
    final int K = NMU; long Wb = 0;
    for (int l=0;l<L;l++) { double t = T[l], s = S[l];
      if (s == 0) { if (t < THR) Wb += WPRE[K]; continue; }
      double mf = (t - THR) / (0.01 * s); int m = (int)Math.floor(Math.max(-1, Math.min(K, mf))) + 1; if (m < 0) m = 0; if (m > K) m = K;
      if (s > 0) {   // non-increasing in m: below THR from m on
        while (m > 0 && val(t, s, m-1) < THR) m--;
        while (m < K && !(val(t, s, m) < THR)) m++;
        Wb += WPRE[K] - WPRE[m]; }
      else {         // non-decreasing: below THR up to m
        while (m > 0 && !(val(t, s, m-1) < THR)) m--;
        while (m < K && val(t, s, m) < THR) m++;
        Wb += WPRE[m]; } }
    long W = (long)L * WPRE[K];
    return 2*Wb < W ? 1 : (2*Wb > W ? -1 : 0); }
  // is the score (RULE 0, the pooled median) above x? Like signTest, with the weight of the values <= x: less than half,
  // the median is above x (+1); more, it is not (-1); exactly half, undecided (0: the full median decides)
  static int aboveTest(int L, double[] T, double[] S, double x) {
    long[] r = new long[2]; countLE(L, T, S, x, r); long W = (long)L * WPRE[NMU];
    return 2*r[0] < W ? 1 : (2*r[0] > W ? -1 : 0); }
  // FASTMEDIAN: the pooled (weighted) median of the values T[l] - 0.01 m S[l] (weights WT[m], or 1), as wmedian or median
  // computes it, without the pool: each patch's values are monotone in m, so the weight and count of the values <= x is one
  // pass over the patches (bnd). Bisect on the value until few values remain between the bounds, select among those
  // (wselect, the target less the weight below), then the next value above when the weight up to it is exactly half.
  static int bnd(double t, double s, double x) {   // s > 0: the values are <= x for m >= bnd; s < 0: for m < bnd
    final int K = NMU; double mf = (t - x) / (0.01 * s); int m = (int)Math.floor(Math.max(-1, Math.min(K, mf))) + 1; if (m < 0) m = 0; if (m > K) m = K;
    if (s > 0) { while (m > 0 && val(t, s, m-1) <= x) m--; while (m < K && !(val(t, s, m) <= x)) m++; }
    else       { while (m > 0 && !(val(t, s, m-1) <= x)) m--; while (m < K && val(t, s, m) <= x) m++; }
    return m; }
  static void countLE(int L, double[] T, double[] S, double x, long[] r) {   // r[0]: the weight of the values <= x, r[1]: their count
    final int K = NMU; long w = 0, c = 0;
    for (int l=0;l<L;l++) { double t = T[l], s = S[l];
      if (s == 0) { if (t <= x) { w += WPRE[K]; c += K; } continue; }
      int m = bnd(t, s, x); if (s > 0) { w += WPRE[K] - WPRE[m]; c += K - m; } else { w += WPRE[m]; c += m; } }
    r[0] = w; r[1] = c; }
  static double fmedian(int L, double[] T, double[] S, double[] pool) {
    final int K = NMU; long W = (long)L * WPRE[K]; long[] r = new long[2];
    double mn = Double.POSITIVE_INFINITY, mx = Double.NEGATIVE_INFINITY;
    for (int l=0;l<L;l++) { double v0 = val(T[l], S[l], 0), v1 = val(T[l], S[l], K-1);
      mn = Math.min(mn, Math.min(v0, v1)); mx = Math.max(mx, Math.max(v0, v1)); }
    double a = Math.nextDown(mn), b = mx; long wa = 0, na = 0, nb = (long)L * K;   // the median's lo in (a, b]
    final long CAP = 4L*L + 32;
    while (nb - na > CAP) { double x = 0.5*a + 0.5*b; if (!(x > a && x < b)) break;
      countLE(L, T, S, x, r); if (2*r[0] >= W) { b = x; nb = r[1]; } else { a = x; wa = r[0]; na = r[1]; } }
    int[] w = WBUF.get(); if (w.length < L*K) { w = new int[L*K]; WBUF.set(w); }
    int k = 0;   // the values in (a, b] with weight
    for (int l=0;l<L;l++) { double t = T[l], s = S[l]; int m0, m1;
      if (s == 0) { if (a < t && t <= b) { m0 = 0; m1 = K; } else continue; }
      else if (s > 0) { m0 = bnd(t, s, b); m1 = bnd(t, s, a); }
      else { m0 = bnd(t, s, a); m1 = bnd(t, s, b); }
      for (int m=m0;m<m1;m++) { int wm = WT == null ? 1 : WT[m]; if (wm == 0) continue; pool[k] = val(t, s, m); w[k] = wm; k++; } }
    double lo = wselect(pool, w, k, W - 2*wa);
    countLE(L, T, S, lo, r); if (2*r[0] > W) return 0.5*(lo+lo);
    double nxt = Double.POSITIVE_INFINITY;   // the smallest value above lo with weight
    for (int l=0;l<L;l++) { double t = T[l], s = S[l];
      if (s == 0) { if (t > lo && WPRE[K] > 0) nxt = Math.min(nxt, t); continue; }
      int m = bnd(t, s, lo);
      if (s > 0) { for (int q=m-1;q>=0;q--) if (WT == null || WT[q] > 0) { nxt = Math.min(nxt, val(t, s, q)); break; } }
      else { for (int q=m;q<K;q++) if (WT == null || WT[q] > 0) { nxt = Math.min(nxt, val(t, s, q)); break; } } }
    return 0.5*(lo+nxt); }
  // (undecided: the pooled dCFF median itself, the ranking score under every test; scoreOf here, the test's own score,
  // ranked ties wrongly under 'cff_01' and 'shear_or_unclamping' until 2026-12-14)
  static boolean above(int L, double[] T, double[] S, double[] pool, double x) {
    int sg = aboveTest(L, T, S, x); if (sg != 0) return sg > 0; return medianOf(L, T, S, pool) > x; }
  // weighted median (friction taper): halfway between the smallest value whose cumulative weight (of values <= it) reaches
  // half the total and the smallest that exceeds it; with equal weights, the ordinary median
  static double wmedian(double[] a, int N, int L) {
    int[] w = WBUF.get(); if (w.length < N) { w = new int[N]; WBUF.set(w); }
    for (int l=0;l<L;l++) System.arraycopy(WT, 0, w, l*NMU, NMU);
    long W = (long)L * WSUM;
    double lo = wselect(a, w, N, W);                     // the smallest value whose cumulative weight reaches half
    long cw = 0; double nxt = Double.POSITIVE_INFINITY;  // the weight up to lo, and the next value above it with weight
    for (int k=0;k<N;k++) { double v = a[k]; if (v <= lo) cw += w[k]; else if (w[k] > 0 && v < nxt) nxt = v; }
    double hi = 2*cw > W ? lo : nxt;                     // the smallest value whose cumulative weight exceeds half
    return 0.5*(lo+hi); }
  static double wselect(double[] a, int[] w, int N, long W) {   // three-way quickselect on (value, weight)
    int lo = 0, hi = N-1; long acc = 0;                         // acc: weight of the values below a[lo..hi]
    while (true) { double piv = a[(lo+hi)>>>1]; int lt = lo, i = lo, gt = hi;
      while (i <= gt) { if (a[i] < piv) { swap(a, w, lt++, i++); } else if (a[i] > piv) { swap(a, w, i, gt--); } else i++; }
      long wl = 0, we = 0; for (int k=lo;k<lt;k++) wl += w[k]; for (int k=lt;k<=gt;k++) we += w[k];
      if (2*(acc+wl) >= W) hi = lt-1;
      else if (2*(acc+wl+we) >= W) return piv;
      else { acc += wl+we; lo = gt+1; } } }
  static void swap(double[] a, int[] w, int i, int j) { double t = a[i]; a[i] = a[j]; a[j] = t; int u = w[i]; w[i] = w[j]; w[j] = u; }
  static double median(double[] a, int N) { double hi = select(a, 0, N-1, N/2); if (N%2==1) return hi;
    double lo = -Double.MAX_VALUE; for (int x=0;x<N/2;x++) lo = Math.max(lo, a[x]); return 0.5*(lo+hi); }
  static double select(double[] a, int lo, int hi, int k) { while (lo < hi) { double piv = a[(lo+hi)>>>1]; int i = lo, j = hi;
      while (i <= j) { while (a[i] < piv) i++; while (a[j] > piv) j--; if (i <= j) { double t=a[i]; a[i]=a[j]; a[j]=t; i++; j--; } }
      if (k <= j) hi = j; else if (k >= i) lo = i; else return a[k]; } return a[k]; }

  // -Dfromstart: a queued arrival: its jumping so far (metres), its place in the queue's order of arrival, the rupture
  // (subsections, directions, the jumping when each was pushed) and its exposures at the landing
  static final class Arr { final long cum, k3, kl, seq; final int[] path; final byte[] dirs; final long[] cumAt; final double[] x; final int par; final double pk;   // (pk: the route's P at its landing)   // (cum, k3, kl: the route's key, -Dfsorder; par: -Dsurvey's id of the arrival it crossed from)
    Arr(long cum, long k3, long kl, long seq, int[] path, byte[] dirs, long[] cumAt, double[] x, int par, double pk) { this.cum = cum; this.k3 = k3; this.kl = kl; this.seq = seq; this.path = path; this.dirs = dirs; this.cumAt = cumAt; this.x = x; this.par = par; this.pk = pk; } }
  // -Dfromstart: is the key (at, a3, al) smaller than (bt, b3, bl)? (the trace jump, the 3D jump, the on-fault distance)
  static boolean fsLess(long at, long a3, long al, long bt, long b3, long bl) { return at != bt ? at < bt : a3 != b3 ? a3 < b3 : al < bl; }
  // -Dfromstart: the queues' orders: by the key (the trace jump, the 3D jump, the on-fault distance), then arrival; and
  // (trace_or_3d's pass 1) by the 3D jump, then the trace jump, then arrival
  static final Comparator<Arr> FS_BYKEY = (a, b) -> a.cum != b.cum ? Long.compare(a.cum, b.cum) : a.k3 != b.k3 ? Long.compare(a.k3, b.k3)
      : a.kl != b.kl ? Long.compare(a.kl, b.kl) : Long.compare(a.seq, b.seq);
  static final Comparator<Arr> FS_BY3D = (a, b) -> a.k3 != b.k3 ? Long.compare(a.k3, b.k3) : a.cum != b.cum ? Long.compare(a.cum, b.cum) : Long.compare(a.seq, b.seq);
  // (-Dfspmax's search) by P at the landing, the most first, then the trace jump, the 3D jump, arrival
  static final Comparator<Arr> FS_BYP = (a, b) -> a.pk != b.pk ? Double.compare(b.pk, a.pk) : a.cum != b.cum ? Long.compare(a.cum, b.cum) : a.k3 != b.k3 ? Long.compare(a.k3, b.k3) : Long.compare(a.seq, b.seq);
  static class Walker {
    int[] path = new int[4096], pdir = new int[4096]; int len; long cumM; boolean[] visitedParent = new boolean[200000]; int[] srcBuf = new int[4096];   // cumM: the rupture's jump distance so far, metres
    double[] T = new double[400*RECV_MAX], S = new double[400*RECV_MAX], pool = new double[400*RECV_MAX*101];
    double[] T2 = new double[400*RECV_MAX], S2 = new double[400*RECV_MAX];   // model 2's sums
    // the receivers' summed (tau, sigma) from path[0..ns); under -Dslip=area times the average slip of a rupture of their
    // area, KSLIP sqrt(aAt[ns-1]) (the caches keep the sums from 1 m)
    int sums(int[] run, int ns, double[] T, double[] S) {
      int o;
      if (!CACHESUMS) o = accumulate(run, path, ns, T, S);
      else { o = 0; for (int j : run) o += recvSums(j, ns, T, S, o); }
      if (SLIPAREA && ns > 0) { double D = KSLIP * Math.sqrt(aAt[ns-1]); for (int l=0;l<o;l++) { T[l] *= D; S[l] *= D; } }
      return o; }
    // CACHESUMS (2026-12-10, exact): each receiver's sums over the sources path[0..n) kept between tests, at n (cur) and at
    // n-1 (prev), and extended by the new sources only: accumulate's additions in accumulate's order, so the same sums to
    // the bit. Valid while path[0..n) is unchanged since: push stamps every position it writes (pid), and with n <= len
    // the stamp at n-1 is unchanged only if no position before it was rewritten (that pops below it, then pushes it again)
    long[] pid = new long[4096]; long pidCtr = 0;
    long[] cumAt = new long[4096];   // the rupture's jump distance so far when each path position was pushed (NOINDIRECT's detour rule)
    long[] lenAt = new long[4096];   // RUNLEN: the along-strike length of path[0..q], metres (LENM summed in path order)
    long[] segAt = new long[4096];   // RUNLEN 1: the length of path[..q] since its last jump of more than TOL (from that jump's landing), metres
    // RUNLEN: may cand[s][d]'s entry q be taken from the rupture path[0..len) (s = path[len-1])? Its 3D distance not
    // farther than the rupture's length since its last jump (RUNLEN 1) or so far (2)
    boolean reachOK(int s, int d, int q) { return RUNLEN == 0 || cand3[s][d][q/3] <= (RUNLEN == 1 ? segAt[len-1] : lenAt[len-1]); }   // (q: the entry's index in cand[s][d])
    double[] pAt = new double[4096];  // P of path[0..q] (bestpair; relative, or the conserved nodes' weighted mean): set by the walk after each push
    double[] pK = new double[4096*PK];   // the conserved probability: path[0..q]'s P at each parameter node, pK[q*PK + k]
    double[] fcK = new double[PK]; float[] fv = new float[PK];   // continuing's factor at each node (used at once); a path's log10 P per node (emit)
    double[] xAt = new double[4096*NX];   // the empirical probability: path[0..q]'s exposures X_SS, X_DS, X_BEND, X_GAP, X_BEND_SS at xAt[NX q..NX q+NX)
    // the empirical probability: path[0..len-1]'s exposures and P from path[0..len-2]'s and the step from s, dm metres on
    // the traces (0 along a fault, within TOL), turning A degrees, gap share g
    void expStep(int s, long dm, double A, double g) { int o = (len-1)*NX, b = (len-2)*NX; double dk = dm / 1000.0, w = WSS[s];
      xAt[o] = xAt[b] + w * (1 - g) * dk; xAt[o+1] = xAt[b+1] + (1 - w) * (1 - g) * dk; xAt[o+2] = xAt[b+2] + A; xAt[o+3] = xAt[b+3] + g * dk;
      xAt[o+4] = xAt[b+4] + w * A;
      pAt[len-1] = pOfX(xAt, o); }
    final boolean relp = CONNECTION.equals("bestpair");
    double[] aAt = new double[4096];  // the conserved probability and -Dslip=area: the area of path[0..q], km2, summed in path order
    int[] optJ = new int[256]; double[] optF = new double[256*PK];   // the conserved probability at a step: each landing option's subsection and factor (optF[q*PK + k], node k)
    double[] optV = new double[256], optMg = new double[256];          // each landing option's score and margin
    // the conserved probability: path[0..to]'s P at each node, path[0..from]'s times f[fo + k] (f null: times 1), and their mean
    void setP(int to, int from, double[] f, int fo) {
      double m = 0;
      for (int k=0;k<PK;k++) { double x = f == null ? pK[from*PK+k] : pK[from*PK+k] * f[fo+k]; pK[to*PK+k] = x; m += PW[k]*x; }
      pAt[to] = m; }
    // a jump to j: path[0..len-1]'s P from path[0..len-2]'s and j's factor among the options (0 where not one, or not scored)
    void jumpP(boolean scored, int j, int nOpt, int[] oj, double[] of) {
      int qi = -1; if (scored) for (int q=0;q<nOpt;q++) if (oj[q] == j) qi = q;
      if (qi < 0) { for (int k=0;k<PK;k++) pK[(len-1)*PK+k] = 0; pAt[len-1] = 0; }
      else setP(len-1, len-2, of, qi*PK); }
    void push(int x) { path[len] = x; pid[len] = ++pidCtr; cumAt[len] = cumM; if (RUNLEN > 0) { lenAt[len] = (len > 0 ? lenAt[len-1] : 0) + LENM[x];
        segAt[len] = (len > 0 && !(parent[x] != parent[path[len-1]] && cumM > cumAt[len-1]) ? segAt[len-1] : 0) + LENM[x]; } /* a jump counted in the total (> TOL on the traces: cumM grew) starts a new stretch */ if (AREA != null) aAt[len] = (len > 0 ? aAt[len-1] : 0) + AREA[x]; len++; }
    double[][] cT = new double[n][], cS = new double[n][], qT = new double[n][], qS = new double[n][];
    int[] cN = new int[n]; long[] cI = new long[n], qI = new long[n]; boolean[] qOK = new boolean[n];
    int recvSums(int j, int ns, double[] T, double[] S, int o) {
      int L = recL[j]; double[] ct = cT[j], cs = cS[j];
      if (ct == null) { ct = cT[j] = new double[L]; cs = cS[j] = new double[L]; qT[j] = new double[L]; qS[j] = new double[L]; cN[j] = 0; cI[j] = 0; }
      int k = cN[j];
      if (k == ns && (k == 0 || pid[k-1] == cI[j])) { System.arraycopy(ct, 0, T, o, L); System.arraycopy(cs, 0, S, o, L); return L; }
      if (qOK[j] && ns == k-1 && (ns == 0 || pid[ns-1] == qI[j])) { System.arraycopy(qT[j], 0, T, o, L); System.arraycopy(qS[j], 0, S, o, L); return L; }
      if (!(k <= ns && (k == 0 || pid[k-1] == cI[j]))) { Arrays.fill(ct, 0); Arrays.fill(cs, 0); k = 0; qOK[j] = false; }
      int[] sp = srcPos[j]; float[][] rd = recDat[j];
      for (int q=k;q<ns;q++) {
        if (q == ns-1) { System.arraycopy(ct, 0, qT[j], 0, L); System.arraycopy(cs, 0, qS[j], 0, L); qI[j] = q > 0 ? pid[q-1] : 0; qOK[j] = true; }
        int p = sp[path[q]]; if (p < 0) continue; float[] v = rd[p];
        for (int l=0;l<L;l++) { ct[l]+=v[l]; cs[l]+=v[L+l]; } }
      cN[j] = ns; cI[j] = ns > 0 ? pid[ns-1] : 0;
      System.arraycopy(ct, 0, T, o, L); System.arraycopy(cs, 0, S, o, L); return L; }
    // the stress test of a landing with receivers r after path[0..plen) (passes), and the score 'bestpair' and 'beststress'
    // rank by: model 1's pooled dCFF median over patches x friction 0..muMax (the 'cff' score), whatever the stress test
    // (2026-12-14, the user's choice: model 2 only a check, and the 'cff' score ranks under 'cff_01' and 'shear_or_unclamping'
    // too; before, min(model 1, model 2) of the test's own score). FAIL where the landing fails; else the score (needValue;
    // under 'cff' >= THR, under the other tests possibly lower), or MAX_VALUE. ok(v): passes
    double test(int[] r, int plen, boolean needValue) {
      if (!passes(r, plen)) return FAIL;
      return needValue ? medianOf(sums(r, plen, T, S), T, S, pool) : Double.MAX_VALUE; }
    static boolean ok(double v) { return v > FAIL; }   // (NaN, not scored: fails)
    // both models pass the stress test (RULE 0 'cff', 1 'shear_or_unclamping': each model's score >= THR; RULE 2: cff_01)
    boolean passes(int[] r, int plen) {
      if (RULE == 2) return FASTC01 ? passFast(r, plen) : passBest(r, plen);
      int L1 = sums(r, plen, T, S);
      if (!(gate(L1, T, S, pool, false) >= THR)) return false;
      if (plen <= 1) return false;                               // no model 2 after one subsection: fails
      int L2 = sums(r, plen-1, T2, S2);
      return gate(L2, T2, S2, pool, false) >= THR; }
    // RULE 2 (cff_01): passes if at some friction 0.01 m both models' median dCFF over the patches reach THR (model 1 at
    // every m first: it must pass at some m)
    double[] best1 = new double[101];
    boolean passBest(int[] r, int plen) {
      int L1 = sums(r, plen, T, S); boolean any = false;
      for (int m=0;m<NMU;m++) { best1[m] = muMedian(L1, T, S, m); if (best1[m] >= THR) any = true; }
      if (!any) return false;
      if (plen <= 1) return false;                               // no model 2 after one subsection: fails (cff_01)
      int L2 = sums(r, plen-1, T2, S2);
      for (int m=0;m<NMU;m++) if (best1[m] >= THR && muMedian(L2, T2, S2, m) >= THR) return true;
      return false; }
    double muMedian(int L, double[] T, double[] S, int m) {   // dCFF at friction 0.01 m, as medianOf's pool values
      for (int l=0;l<L;l++) pool[l] = val(T[l], S[l], m); return median(pool, L); }
    // FASTC01 (2026-12-10): passBest's answer from counts. At each friction, the number of patches whose dCFF is >= THR
    // decides whether the patch median is (cnt, from one pass over the patches: each patch's values are monotone in m, so it
    // is on one side of THR over a run of m's); only where the count is exactly half of an even L is the median itself
    // needed. Stops at the first friction where both models pass.
    int[] c1 = new int[102], c2 = new int[102];
    boolean passFast(int[] r, int plen) {
      int L1 = sums(r, plen, T, S); cnt(L1, T, S, THR, false, c1);
      boolean any = false; for (int m=0;m<NMU;m++) if (side(c1[m], L1) >= 0) { any = true; break; }
      if (!any) return false;
      if (plen <= 1) return false;                               // no model 2 after one subsection: fails (cff_01, fast)
      int L2 = sums(r, plen-1, T2, S2); cnt(L2, T2, S2, THR, false, c2);
      for (int m=0;m<NMU;m++) {
        int a = side(c1[m], L1); if (a < 0) continue;
        int b = side(c2[m], L2); if (b < 0) continue;
        if ((a > 0 || tieMedian(L1, T, S, m, THR, false) >= THR) && (b > 0 || tieMedian(L2, T2, S2, m, THR, false) >= THR)) return true; }
      return false; }
    // the patch median at friction 0.01 m where exactly half the L (even) values are on the upper side of x (>= x, strict:
    // > x): the two middle values are the largest value below the cut and the smallest above it, so one pass gives
    // median()'s 0.5 (lo + hi) (the same values, from val)
    double tieMedian(int L, double[] T, double[] S, int m, double x, boolean strict) {
      double lo = -Double.MAX_VALUE, hi = Double.MAX_VALUE;
      for (int l=0;l<L;l++) { double u = val(T[l], S[l], m); if (strict ? u > x : u >= x) { if (u < hi) hi = u; } else if (u > lo) lo = u; }
      return 0.5*(lo+hi); }
    // c[m], m = 0..NMU-1: the number of patches whose dCFF at friction 0.01 m is >= x (strict: > x), as val computes it
    void cnt(int L, double[] T, double[] S, double x, boolean strict, int[] c) {
      final int K = NMU; for (int m=0;m<=K;m++) c[m] = 0;
      for (int l=0;l<L;l++) { double t = T[l], s = S[l];
        if (s == 0) { if (strict ? t > x : t >= x) { c[0]++; c[K]--; } continue; }
        int b = strict ? bnd(t, s, x) : bndLT(t, s, x);
        if (s > 0) { c[0]++; c[b]--; }                         // on the upper side for m < b
        else { c[b]++; c[K]--; } }                             // for m >= b
      for (int m=1;m<K;m++) c[m] += c[m-1]; }
    // the patch median against x from the count c of the L values on its upper side (>= x, or > x): +1 the median is on the
    // upper side, -1 it is not; 0 (L even, exactly half) the median itself decides. Exact: the median of an even count is
    // 0.5 (lo + hi), and lo, hi on the same side of x put it on that side in floating point too (rounding is monotone)
    static int side(int c, int L) {
      if (L % 2 == 1) return 2*c > L ? 1 : -1;
      return 2*c > L ? 1 : (2*c < L ? -1 : 0); }
    // as bnd, for "< x": s > 0: the values are < x for m >= bndLT; s < 0: for m < bndLT
    static int bndLT(double t, double s, double x) {
      final int K = NMU; double mf = (t - x) / (0.01 * s); int m = (int)Math.floor(Math.max(-1, Math.min(K, mf))) + 1; if (m < 0) m = 0; if (m > K) m = K;
      if (s > 0) { while (m > 0 && val(t, s, m-1) < x) m--; while (m < K && !(val(t, s, m) < x)) m++; }
      else       { while (m > 0 && !(val(t, s, m-1) < x)) m--; while (m < K && val(t, s, m) < x) m++; }
      return m; }
    // LAZYBEST: is the score test returns of a landing with receivers r (that passes), model 1's pooled median, above x?
    boolean exceeds(int[] r, int plen, double x) {
      int L1 = sums(r, plen, T, S); return above(L1, T, S, pool, x); }
    // does a landing on j (its directions' pass/fail in ve) beat the best so far, x? (as scoreDirs' highest passing direction > x)
    boolean beats(int j, int plen, double[] ve, double x) {
      for (int e=0;e<2;e++) { if (!ok(ve[e])) continue; if (e == 1 && ok(ve[0]) && RUN[j][1] == RUN[j][0]) continue;
        if (exceeds(RUN[j][e], plen, x)) return true; }
      return false; }
    boolean lazy(double[] b) { return b != null && LAZYBEST; }
    LongMin seen; DataOutputStream out; AtomicLong nUnique;
    ArrayDeque<Map<Integer, List<double[]>>> plans = new ArrayDeque<>();   // 'bestpair': per cluster, departure -> its jumps
    Walker(LongMin seen, DataOutputStream out, AtomicLong nUnique) { this.seen = seen; this.out = out; this.nUnique = nUnique; }
    // (2026-12-17) the switch counters ('bestpair' plans): options considered, then those failing an earlier fault touched,
    // the turn limit, the Kagan limit, both of the last two, the detour rule (checked where the others pass), and passing
    long pruned;                     // -Dpfloor: paths cut at the floor (each with all its extensions)
    final long[] sw = new long[15];   // sw[7]: RUNLEN, landing subsections left out at a departure as farther than the rupture's length so far; sw[8..12]: LEASTJUMP's counts; sw[13]: LJDIRECT's
    // the jump budget: true where a jump of dm metres (on the traces) from subsection s may not be taken
    boolean over(int s, long dm) { return cumM + dm > CUMJUMP_M; }
    void start(int s0, int d0) { len = 0; cumM = 0; pdir[0] = d0; push(s0); pAt[0] = 1.0; for (int k=0;k<PK;k++) pK[k] = 1.0; for (int k=0;k<NX;k++) xAt[k] = 0; visitedParent[parent[s0]] = true; if (FROMSTART) fsSearch(); else explore(s0, d0, 1); visitedParent[parent[s0]] = false; }
    // -Dfromstart: the search from path[0] (pushed, its fault marked). fsM: each subsection's least jumping from the start
    // so far (metres; MAX_VALUE: not reached), fsTouched the subsections set, to reset. fsArr, fsDrop: the arrivals taken
    // from the queue, and those dropped there (the log's counts)
    // (2026-12-27) the least key per subsection: fsM (trace jump), fsM3 (3D jump), fsML (on-fault distance); fsK3, fsKL:
    // the key's 3D jump and on-fault distance at the route's last landing (the trace jump: cumM)
    long[] fsM, fsM3, fsML; int[] fsTouched; int nTouched; long fsArr, fsDrop, fsSeq, fsStampV, fsK3, fsKL; long[] fsStamp; boolean[] fsRes;
    // (2026-12-28) -Dfsorder=trace_or_3d (the user's): three searches from each start, fsPass 0, 1, 2 (-1: the other
    // orders, one search). Pass 0, as 'trace': each subsection's least trace jump, fsMT. Pass 1, the same by the exact 3D
    // jump alone: fsMX. Pass 2 writes the ruptures: an arrival at a landing L is kept where its trace jump is at most
    // fsMT[L] or its 3D jump at most fsMX[L], a minimum counting only where its search reached L (MAX_VALUE: not reached,
    // that criterion not met). Passes 0 and 1 write nothing (pass 2 builds all they keep); every pass's stress tests are
    // counted. fsTE: the subsections set in fsMT or fsMX, to reset. fsArrP, fsDropP: each pass's arrivals and drops;
    // fsKeptT, fsKept3: pass 2's arrivals kept by the trace criterion, and by the 3D one alone; fsDropU: its drops where
    // neither search reached the landing
    long[] fsMT, fsMX; int[] fsTE; int nTE, fsPass = -1; final long[] fsArrP = new long[3], fsDropP = new long[3]; long fsKeptT, fsKept3, fsDropU;
    // (2026-12-29, -Dfspool) fsPT: the 3D search's least trace jump at each subsection; fsPX: the trace search's least 3D
    // jump (each over the routes it follows; under -Dfspmax, the lesser of that and the P search's; pooled into fsMT, fsMX
    // before the writing search, fsPool). fsPoolT, fsPoolX:
    // the subsections (per start) where they lowered a least; fsUnbT, fsUnbX: the leasts no route the writing search
    // follows attains (a least set by a route it does not build; 0 without pooling, as it builds all the searches keep)
    long[] fsPT, fsPX; long fsPoolT, fsPoolX, fsUnbT, fsUnbX;
    // (2026-12-30, -Dfspmax) pmCur: this search's most P at each subsection over the routes it follows (-1: none; pmCurL the
    // set); pmAll: the most over the routes the trace, 3D and P searches follow (pmAllL the set), the writing search's bar
    double[] pmCur, pmAll; int[] pmCurL, pmAllL; int nPmCur, nPmAll;
    // (2026-12-29, -Dsurvey) the start's records and ruptures written, buffered (svR, svE) and written as one block at the
    // start's end; svCur: the id of the arrival being walked (0: the start's own section); svN: arrivals kept, svNR:
    // records, svNE: ruptures written
    ByteArrayOutputStream svRB, svEB; DataOutputStream svR, svE; int svCur, svN, svNR, svNE;
    void svBegin() { if (svRB == null) { svRB = new ByteArrayOutputStream(1<<16); svEB = new ByteArrayOutputStream(1<<16); svR = new DataOutputStream(svRB); svE = new DataOutputStream(svEB); }
      svRB.reset(); svEB.reset(); svCur = svN = svNR = svNE = 0; }
    void svRec(int id, Arr a, int L) { svNR++; if (id < 0) SVNEARN.incrementAndGet(); else SVKEPT.incrementAndGet();
      try { int m = a.path.length; svR.writeInt(id); svR.writeInt(a.par); svR.writeShort(a.path[m-2]); svR.writeShort(L); svR.writeByte(a.dirs[m-1]);
        svR.writeInt((int) a.cum); svR.writeInt((int) a.k3); svR.writeInt(fsMT[L] == Long.MAX_VALUE ? -1 : (int) fsMT[L]); svR.writeInt(fsMX[L] == Long.MAX_VALUE ? -1 : (int) fsMX[L]);
        svR.writeDouble(a.pk); svR.writeDouble(FSPMAX && pmAll[L] >= 0 ? pmAll[L] : -1); } catch (IOException e) { throw new UncheckedIOException(e); } }
    void svEmit(int clen) { svNE++; SVEMITS.incrementAndGet(); try { svE.writeInt(svCur); svE.writeShort(clen); } catch (IOException e) { throw new UncheckedIOException(e); } }
    void svEnd() { SVSTARTS.incrementAndGet();
      try { synchronized (SVOUT) { SVOUT.writeShort(path[0]); SVOUT.writeByte(pdir[0]); SVOUT.writeInt(svNR); SVOUT.writeInt(svNE); svRB.writeTo(SVOUT); svEB.writeTo(SVOUT); } }
      catch (IOException e) { throw new UncheckedIOException(e); } }
    void fsSearch() {
      if (fsM == null) { fsM = new long[n]; fsM3 = new long[n]; fsML = new long[n]; Arrays.fill(fsM, Long.MAX_VALUE); Arrays.fill(fsM3, Long.MAX_VALUE); Arrays.fill(fsML, Long.MAX_VALUE);
        fsTouched = new int[n]; fsStamp = new long[2*n]; fsRes = new boolean[2*n];
        if (FSEITHER) { fsMT = new long[n]; fsMX = new long[n]; fsTE = new int[n]; Arrays.fill(fsMT, Long.MAX_VALUE); Arrays.fill(fsMX, Long.MAX_VALUE); }
        if (FSPOOL) { fsPT = new long[n]; fsPX = new long[n]; Arrays.fill(fsPT, Long.MAX_VALUE); Arrays.fill(fsPX, Long.MAX_VALUE); }
        if (FSPMAX) { pmCur = new double[n]; pmAll = new double[n]; Arrays.fill(pmCur, -1); Arrays.fill(pmAll, -1); pmCurL = new int[n]; pmAllL = new int[n]; } }
      if (FSPARETO) { if (paN == null) { paN = new int[n]; paP = new double[n][]; paT = new long[n][]; paX = new long[n][]; }
        fsPass = 4; fsRun(); fsPass = -1; return; }   // (pareto: pass 4, the one search)
      if (!FSEITHER) { fsPass = -1; fsRun(); return; }
      // (-Dfspmax: pass 3, the P search, after the trace and 3D searches and before the writing search)
      for (fsPass = 0; fsPass < 3; fsPass++) { if (fsPass == 2 && FSPMAX) { fsPass = 3; fsRun(); fsPass = 2; } if (fsPass == 2 && FSPOOL) fsPool(); if (fsPass == 2 && SVOUT != null) svBegin(); fsRun(); }
      if (FSPMAX) { for (int k=0;k<nPmAll;k++) pmAll[pmAllL[k]] = -1; nPmAll = 0; }
      if (SVOUT != null) svEnd();
      for (int k=0;k<nTE;k++) { int x = fsTE[k]; fsMT[x] = fsMX[x] = Long.MAX_VALUE; if (FSPOOL) fsPT[x] = fsPX[x] = Long.MAX_VALUE; }
      nTE = 0; fsPass = -1; }
    // -Dfspool: before the writing search, each least lowered to the other search's (pooled minima)
    void fsPool() {
      for (int k=0;k<nTE;k++) { int x = fsTE[k];
        if (fsPT[x] < fsMT[x]) { fsMT[x] = fsPT[x]; fsPoolT++; }
        if (fsPX[x] < fsMX[x]) { fsMX[x] = fsPX[x]; fsPoolX++; } } }
    void fsRun() {
      PriorityQueue<Arr> pq = new PriorityQueue<>(fsPass == 1 ? FS_BY3D : fsPass == 3 || fsPass == 4 ? FS_BYP : FS_BYKEY);
      fsK3 = 0; fsKL = FSLEN ? LENM[path[0]] : 0;
      fsWalk(pq, false);                                     // the start's fault section
      while (!pq.isEmpty()) { Arr a = pq.poll(); int L = a.path[a.path.length-1];
        if (fsPass == 3) { PM_ARR.incrementAndGet(); if (pmCur[L] > a.pk) { PM_DROP.incrementAndGet(); continue; } }   // (-Dfspmax: a route to the landing with more P followed before)
        else if (fsPass == 4) { PA_ARR.incrementAndGet(); if (paBeaten(L, a.pk, a.cum, a.k3)) { PA_DROP.incrementAndGet(); continue; } }   // (pareto: one route followed before beats it)
        else if (fsPass < 0) { fsArr++;
          if (fsLess(fsM[L], fsM3[L], fsML[L], a.cum, a.k3, a.kl)) { fsDrop++; continue; } }   // a kept rupture from the start reached the landing with a smaller key
        else { fsArrP[fsPass]++;
          if (fsPass < 2) { if (fsM[L] < (fsPass == 0 ? a.cum : a.k3)) { fsDropP[fsPass]++; continue; } }   // (as 'trace', by the trace or the 3D jump)
          else { boolean byT = fsMT[L] != Long.MAX_VALUE && a.cum <= fsMT[L], by3 = fsMX[L] != Long.MAX_VALUE && a.k3 <= fsMX[L];
            boolean byP = FSPMAX && pmAll[L] >= 0 && a.pk >= pmAll[L] * (1 - 1e-12);   // (-Dfspmax: the most P of any route there)
            if (!byT && !by3 && !byP) { fsDropP[2]++; boolean un = fsMT[L] == Long.MAX_VALUE && fsMX[L] == Long.MAX_VALUE && !(FSPMAX && pmAll[L] >= 0); if (un) fsDropU++;
              if (SVOUT != null && (un || (fsMT[L] != Long.MAX_VALUE && a.cum - fsMT[L] < SVNEAR) || (fsMX[L] != Long.MAX_VALUE && a.k3 - fsMX[L] < SVNEAR)))
                svRec(-1, a, L);   // (-Dsurvey: refused within the mapping error of a least, or unreached)
              continue; }
            if (byT) fsKeptT++; else if (by3) fsKept3++; else PM_KEPTP.incrementAndGet(); } }
        len = 0; for (int q=0;q<a.path.length;q++) { cumM = a.cumAt[q]; pdir[len] = a.dirs[q]; push(a.path[q]); visitedParent[parent[a.path[q]]] = true; }
        System.arraycopy(a.x, 0, xAt, (len-1)*NX, NX); pAt[len-1] = pOfX(xAt, (len-1)*NX);   // (the same exposures, so the same P, as when it was queued)
        if (fsPass == 2 && SVOUT != null) { svCur = ++svN; svRec(svCur, a, L); }   // (-Dsurvey: a kept arrival)
        fsK3 = a.k3; fsKL = a.kl;
        fsWalk(pq, true);
        for (int q=1;q<a.path.length;q++) visitedParent[parent[a.path[q]]] = false;
        visitedParent[parent[a.path[0]]] = true; }
      if (fsPass == 2 && FSPOOL) for (int k=0;k<nTE;k++) { int x = fsTE[k];   // (-Dfspool: the leasts no route this search follows attains; fsM, fsM3 its least totals)
        if (fsMT[x] != Long.MAX_VALUE && fsM[x] > fsMT[x]) fsUnbT++;
        if (fsMX[x] != Long.MAX_VALUE && fsM3[x] > fsMX[x]) fsUnbX++; }
      if (FSPMAX) {   // (-Dfspmax) the P search: the other searches' routes raised its most P; the writing search: the most P it does not attain; the trace, 3D and P searches: their most P pooled
        if (fsPass == 3) for (int k=0;k<nPmAll;k++) { int x = pmAllL[k]; if (pmCur[x] < pmAll[x]) PM_POOL.incrementAndGet(); }
        if (fsPass == 2) { for (int k=0;k<nPmAll;k++) { int x = pmAllL[k]; if (pmCur[x] < pmAll[x] * (1 - 1e-12)) PM_UNB.incrementAndGet(); } }
        else for (int k=0;k<nPmCur;k++) { int x = pmCurL[k]; if (pmCur[x] > pmAll[x]) { if (pmAll[x] < 0) pmAllL[nPmAll++] = x; pmAll[x] = pmCur[x]; } }
        for (int k=0;k<nPmCur;k++) pmCur[pmCurL[k]] = -1; nPmCur = 0; }
      for (int k=0;k<nTouched;k++) { int x = fsTouched[k];
        if (fsPass == 0) { fsMT[x] = fsM[x]; if (FSPOOL) fsPX[x] = fsM3[x]; fsTE[nTE++] = x; }   // (trace_or_3d: the passes' minima kept for pass 2; -Dfspool: the other total's too)
        else if (fsPass == 1) { if (fsMT[x] == Long.MAX_VALUE) fsTE[nTE++] = x; fsMX[x] = fsM[x]; if (FSPOOL) fsPT[x] = fsM3[x]; }
        else if (fsPass == 4) paN[x] = 0;   // (pareto: the fronts reset per start)
        else if (fsPass == 3) { if (fsMT[x] == Long.MAX_VALUE && fsMX[x] == Long.MAX_VALUE) fsTE[nTE++] = x;   // (-Dfspmax: the P search's totals, pooled into the leasts by fsPool; PM_LT_*: below both other searches')
          if (fsM[x] < Math.min(fsMT[x], fsPT[x])) PM_LT_T.incrementAndGet(); if (fsM3[x] < Math.min(fsMX[x], fsPX[x])) PM_LT_X.incrementAndGet();
          fsPT[x] = Math.min(fsPT[x], fsM[x]); fsPX[x] = Math.min(fsPX[x], fsM3[x]); }
        fsM[x] = fsM3[x] = fsML[x] = Long.MAX_VALUE; }
      nTouched = 0; len = 1; cumM = 0; }
    // the walk along the last fault section of path[0..len) from its last subsection (a landing, or the start): at each
    // subsection, the floor, the least jumping (landed), the rupture written, and every crossing that passes queued
    void fsWalk(PriorityQueue<Arr> pq, boolean landed) {
      int len1 = len, s = path[len-1], d = pdir[len-1], clen = 1; long kl = fsKL;   // (kl: the on-fault distance to s, the key's third part)
      landed |= JUMPLAND;   // (-Djumpland: the start's own walk sets the leasts and the most P too)
      while (true) {
        if (nEmit.get() > maxEmit || ((nEmit.get() & 0xFFFF) == 0 && System.currentTimeMillis() > deadline)) break;
        if ((fsPass == 2 || fsPass == 4) && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; break; }   // (-Dpfloor, the writing search or pareto's: the path and the rest of the walk cut)
        if (landed && fsPass < 0 && fsLess(cumM, fsK3, kl, fsM[s], fsM3[s], fsML[s])) { if (fsM[s] == Long.MAX_VALUE) fsTouched[nTouched++] = s; fsM3[s] = fsK3; fsM[s] = cumM; fsML[s] = kl; }
        else if (landed && (fsPass == 0 || fsPass == 1)) { long kv = fsPass == 0 ? cumM : fsK3;   // (trace_or_3d's passes 0 and 1: the trace or the 3D jump alone)
          if (kv < fsM[s]) { if (fsM[s] == Long.MAX_VALUE) fsTouched[nTouched++] = s; fsM[s] = kv; }
          if (FSPOOL) { long ov = fsPass == 0 ? fsK3 : cumM; if (ov < fsM3[s]) fsM3[s] = ov; } }   // (-Dfspool: the other total too, over every route followed)
        else if (landed && fsPass == 2 && FSPOOL) { if (fsM[s] == Long.MAX_VALUE) fsTouched[nTouched++] = s;   // (-Dfspool: the writing search's least totals, for fsUnbT, fsUnbX)
          if (cumM < fsM[s]) fsM[s] = cumM; if (fsK3 < fsM3[s]) fsM3[s] = fsK3; }
        else if (landed && fsPass == 4) paAdd(s, pAt[len-1], cumM, fsK3);   // (pareto: this route at s, on s's front)
        else if (landed && fsPass == 3) { if (fsM[s] == Long.MAX_VALUE) fsTouched[nTouched++] = s;   // (-Dfspmax: the P search's least totals, for the leasts)
          fsM[s] = Math.min(fsM[s], cumM); fsM3[s] = Math.min(fsM3[s], fsK3); }
        if (FSPMAX && landed && fsPass >= 0) { double pv = pAt[len-1]; if (pv > pmCur[s]) { if (pmCur[s] < 0) pmCurL[nPmCur++] = s; pmCur[s] = pv; } }   // (-Dfspmax: each search's most P here)
        if (clen >= Math.min(MINPER, parentSize[s])) { if (len >= 2 && fsPass != 0 && fsPass != 1 && fsPass != 3) { if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) pruned++; else { emit(); if (SVOUT != null) svEmit(clen); } } fsCross(pq, s, d, kl); }   // (-Dpfloor: not written, still followed; trace_or_3d: written in pass 2 only)
        int nx = d==0 ? nextS[s] : prevS[s]; if (nx < 0 || !inSubset[nx]) break;
        if (WCHK && !walkOK(nx, d)) break;   // (-Dwalkcheck: the step itself checked)
        pdir[len] = d; push(nx); expStep(s, 0, bendA(turn(s, d, nx, d), s, nx), 0); s = nx; clen++; if (FSLEN) kl += LENM[nx]; }
      len = len1; }
    // pareto's fronts: per subsection the routes that reached it (P there, trace and 3D totals), none holding another's
    // label (at least its P, no more jumping either way); paN[x] of them, x in fsTouched while any
    int[] paN; double[][] paP; long[][] paT, paX;
    boolean paBeaten(int L, double p, long t, long x) {   // does one route on L's front beat (p, t, x)?
      for (int k=0;k<paN[L];k++) { double q = paP[L][k]; long u = paT[L][k], v = paX[L][k];
        if (q >= p && u <= t && v <= x && (q > p || u < t || v < x)) return true; }
      return false; }
    void paAdd(int s, double p, long t, long x) {   // the route (p, t, x) at s onto s's front
      int m = paN[s];
      if (m == 0) { fsTouched[nTouched++] = s; if (paP[s] == null) { paP[s] = new double[4]; paT[s] = new long[4]; paX[s] = new long[4]; } }
      for (int k=0;k<m;k++) if (paP[s][k] >= p && paT[s][k] <= t && paX[s][k] <= x) return;   // (held by one already there)
      int w = 0;
      for (int k=0;k<m;k++) if (!(p >= paP[s][k] && t <= paT[s][k] && x <= paX[s][k])) { paP[s][w] = paP[s][k]; paT[s][w] = paT[s][k]; paX[s][w] = paX[s][k]; w++; }   // (those it holds dropped)
      if (w == paP[s].length) { paP[s] = Arrays.copyOf(paP[s], 2*w); paT[s] = Arrays.copyOf(paT[s], 2*w); paX[s] = Arrays.copyOf(paX[s], 2*w); }
      paP[s][w] = p; paT[s][w] = t; paX[s][w] = x; paN[s] = w + 1; }
    // -Dwalkcheck's stress test of receivers r after path[0..plen): model 1, and under 'both' model 2 where there is one
    boolean walkStress(int[] r, int plen) {
      if (RULE == 2) return FASTC01 ? passFast(r, plen) : passBest(r, plen);
      if (!(gate(sums(r, plen, T, S), T, S, pool, false) >= THR)) return false;
      if (WALKCHECK.equals("model1") || plen <= 1) return true;
      return gate(sums(r, plen-1, T2, S2), T2, S2, pool, false) >= THR; }
    // -Dwalkcheck: does the step onto nx (direction d) from path[0..len) pass the turn and Kagan checks and the stress test?
    boolean walkOK(int nx, int d) {
      WC_STEPS.incrementAndGet();
      if (!globalOK(nx, d, len)) { WC_TURN.incrementAndGet(); return false; }
      if (!RUNOK[nx][d]) { WC_NOSTIFF.incrementAndGet(); return false; }
      if (wcNear[Math.min(path[len-1], nx)]) { WC_NEAR.incrementAndGet(); return true; }   // (centroids within WC_NEAR_KM: no stress test)
      nTests.incrementAndGet();
      if (!walkStress(RUN[nx][d], len)) { WC_STRESS.incrementAndGet(); return false; }
      return true; }
    // every crossing from s (direction d; the rupture path[0..len)) that passes the build's checks, queued with its
    // jumping, path and exposures (the stress test once per departure and receivers: both directions share it where their
    // receivers are the same)
    void fsCross(PriorityQueue<Arr> pq, int s, int d, long kl) {
      fsStampV++; int[] cl = cand[s][d]; int[] wq = null; int nw = 0;   // (wq: -Djumpland's walks across junctions)
      for (int q=0; q<cl.length; q+=3) { int j = cl[q], e = cl[q+1]; long dm = candM[s][d][q/3];
        boolean walk = JUMPLAND && dm == 0;   // (-Djumpland: within the tolerance on the traces, a walk; 2027-01-01: not in 3D only)
        if (visitedParent[parent[j]] || !RUNOK[j][e] || (!walk && !ljRoom(j, e))) continue;
        if ((over(s, dm) && !(BUDGET3D && fsK3 + candX[s][d][q/3] <= CUMJUMP_M)) || !reachOK(s, d, q) || !globalOK(j, e, len)) continue;   // (-Dbudgetby=trace_or_3d: over on the traces and in 3D)
        boolean ok;
        if (fsStamp[2*j+e] == fsStampV) ok = fsRes[2*j+e];
        else if (fsStamp[2*j+1-e] == fsStampV && RUN[j][e] == RUN[j][1-e]) ok = fsRes[2*j+1-e];
        else { nTests.incrementAndGet(); ok = walk && WCHK ? walkStress(RUN[j][e], len) : passes(RUN[j][e], len); }
        fsStamp[2*j+e] = fsStampV; fsRes[2*j+e] = ok;
        if (!ok) continue;
        nPass.incrementAndGet();
        if (walk) { if (wq == null) wq = new int[cl.length/3]; wq[nw++] = q; continue; }
        cumM += dm; pdir[len] = e; push(j); expStep(s, dm, bendA(turn(s, d, j, e), s, j), candG[s][d][q/3]);
        if ((fsPass == 2 || fsPass == 4) && PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; len--; cumM -= dm; continue; }   // (-Dpfloor, the writing search or pareto's: not queued)
        byte[] ds = new byte[len]; for (int k=0;k<len;k++) ds[k] = (byte)pdir[k];
        pq.add(new Arr(cumM, FS3D ? fsK3 + candX[s][d][q/3] : 0, FSLEN ? kl + LENM[j] : 0, fsSeq++, Arrays.copyOf(path, len), ds, Arrays.copyOf(cumAt, len), Arrays.copyOfRange(xAt, (len-1)*NX, len*NX), svCur, pAt[len-1]));
        len--; cumM -= dm; }
      for (int k=0;k<nw;k++) { int q = wq[k], j = cl[q], e = cl[q+1]; long dm = candM[s][d][q/3], k3 = fsK3, kl0 = fsKL;   // (-Djumpland: each walk across a junction, followed now as a walk landed)
        JL_WALKS.incrementAndGet();
        cumM += dm; pdir[len] = e; push(j); expStep(s, dm, bendA(turn(s, d, j, e), s, j), candG[s][d][q/3]); visitedParent[parent[j]] = true;
        if (FS3D) fsK3 = k3 + candX[s][d][q/3]; if (FSLEN) fsKL = kl + LENM[j];
        fsWalk(pq, true);
        visitedParent[parent[j]] = false; fsK3 = k3; fsKL = kl0; len--; cumM -= dm; } }
    void emit() {
      nEmit.incrementAndGet();
      int[] srt = Arrays.copyOf(path, len); Arrays.sort(srt);
      long h1 = 1469598103934665603L, h2 = 0x9E3779B97F4A7C15L;
      for (int v : srt) { h1 = (h1 ^ v) * 1099511628211L; h2 = Long.rotateLeft(h2 ^ (v * 0xC2B2AE3D27D4EB4FL), 31) * 0x165667B19E3779F9L; }
      long key = h1 ^ Long.rotateLeft(h2, 17); float[] f = null;
      if (relp && PCONS && PK > 1) { f = fv; for (int k=0;k<PK;k++) f[k] = (float)Math.log10(pK[(len-1)*PK+k]); }
      double qE = relp ? pAt[len-1] : 0;   // (2026-12-31) written with the path: the best-path pass matches it
      int r = seen.offer(key, cumM, qE, f, relp && PEMP ? xAt : null, (len-1)*NX);
      if (r == 1) nUnique.incrementAndGet(); else if (r == 2) nImproved.incrementAndGet();
      if (r != 0 && out != null) synchronized (out) { try { out.writeLong(key); out.writeLong(cumM); out.writeDouble(qE); out.writeShort(len); for (int q=0;q<len;q++) out.writeShort(path[q]); } catch (IOException e) { throw new UncheckedIOException(e); } }
    }
    void explore(int s, int d, int clen) {   // clen: subsections on the current fault so far
      if (PFLOOR > 0 && pAt[len-1] <= PFLOOR) { pruned++; return; }   // -Dpfloor: this path and all its extensions at or below it
      if (CONNECTION.equals("bestpair") && clen == 1) { Map<Integer, List<double[]>> pl = plan(s, d); plans.push(pl); planDm.add(LEASTJUMP ? null : dmByFault(pl)); ljDm.add(LEASTJUMP ? ljPlanCov : null);
        try { explore2(s, d, clen); } finally { plans.pop(); planDm.remove(planDm.size()-1); ljDm.remove(ljDm.size()-1); } return; }
      explore2(s, d, clen); }
    // 'bestpair' and 'beststress': the score (test's: model 1's) of a landing on j in each direction e (from path[0..plen)),
    // ve[e]; NaN where it has no entry in cl or fails the receivers' stiffness. A direction failing the whole-rupture checks
    // (globalOK) is not scored, but shares the score of the other direction when their receivers are the same (always so
    // under 'subsection'). Then the landing's score: the highest of the directions that pass (ok), or NaN if none does.
    double scoreDirs(int[] cl, int[] cm, int j, int plen, double[] ve, boolean needValue) { return scoreDirs(cl, cm, j, plen, ve, needValue, null); }
    // okOut (if given): each direction's whole-rupture checks (globalOK, the detour rule), before any sharing of scores
    double scoreDirs(int[] cl, int[] cm, int j, int plen, double[] ve, boolean needValue, boolean[] okOut) {   // needValue false: ve and the result only pass (MAX_VALUE) or fail; cm: cl's jump distances
      boolean[] okE = new boolean[2]; boolean[] has = new boolean[2];
      for (int r=0; r<cl.length; r+=3) if (cl[r]==j) { int e = cl[r+1]; has[e] = true; if (!okE[e] && RUNOK[j][e] && (!LANDROOM || ljRoom(j, e)) && globalOK(j, e, plen) && detourOK(j, cm[r/3], plen)) okE[e] = true; }   // (LANDROOM: room)
      if (okOut != null) { okOut[0] = okE[0]; okOut[1] = okE[1]; }
      ve[0] = ve[1] = Double.NaN;
      for (int e=0;e<2;e++) { if (!okE[e]) continue;
        if (e == 1 && okE[0] && RUN[j][1] == RUN[j][0]) { ve[1] = ve[0]; continue; }
        ve[e] = test(RUN[j][e], plen, needValue); }
      for (int e=0;e<2;e++) if (has[e] && Double.isNaN(ve[e]) && RUN[j][e] == RUN[j][1-e]) ve[e] = ve[1-e];
      double v = Double.NaN;
      for (int e=0;e<2;e++) if (ok(ve[e]) && !(v >= ve[e])) v = ve[e];
      return v; }
    // 'bestpair' (option 1): on entering a fault at s (direction d), for each neighbouring fault the departure point along this
    // fault and the landing with the highest model 1 pooled median over all departure points ahead, among those that pass
    Map<Integer, List<double[]>> plan(int s0, int d) {
      Map<Integer, double[]> best = new HashMap<>();     // landing fault -> {departure, landing, score, score per direction (2), whole-rupture checks passed per direction (2)}
      int len0 = len; Map<Integer, long[]> cov = LEASTJUMP ? new HashMap<>() : null; if (LEASTJUMP) ljLen0 = len0;   // LEASTJUMP: the plan's coverage
      Map<Integer, double[]> cls = PLUSCLOSEST ? new HashMap<>() : null;   // PLUSCLOSEST: per landing fault, the closest crossing that passes {as best's, jump}
      List<long[]> xs = LJDIRECT ? new ArrayList<>() : null;   // LJDIRECT: every crossing that passes {jump (metres, on the traces), departure, landing, direction}
      for (int ph = LEASTJUMP ? 0 : 1; ph < 2; ph++) { int x = s0, cl = 1; len = len0;   // LEASTJUMP: the walks (ph 0), then the jumps (ph 1)
      while (true) {
        if (cl >= Math.min(MINPER, parentSize[x]) && len > 1) {
          Map<Integer, Double> sc = new HashMap<>(); int[] cand_ = cand[x][d];
          for (int q=0; q<cand_.length; q+=3) { int j = cand_[q]; if (visitedParent[parent[j]] || recL[j]==0 || sc.containsKey(j)) continue;
            if (LEASTJUMP && (candM[x][d][q/3] == 0) != (ph == 0)) continue;   // a walk: the traces within TOL (one distance per pair: j's entries alike)
            if (LEASTJUMP && ph == 1 && ljD(cov, j) == 0) { sw[8]++; sc.put(j, Double.NaN); continue; }   // a landing a planned walk reaches: no jump to it
            if (!reachOK(x, d, q)) { sw[7]++; sc.put(j, Double.NaN); continue; }   // RUNLEN: farther than the rupture's length since its last jump (or so far): not a candidate here (j's other direction too: one distance per pair)
            if (!SELECTALL && over(x, candM[x][d][q/3])) continue;   // beyond the rupture's remaining jump budget
            boolean anyE = false;
            for (int r=0; r<cand_.length; r+=3) if (cand_[r]==j && RUNOK[j][cand_[r+1]] && (!LANDROOM || ljRoom(j, cand_[r+1]))) { int gf = globalFails(j, cand_[r+1], len); sw[0]++;   // (counted: one option per landing direction)
              if (gf != 0) { if ((gf & 1) != 0) sw[1]++; if ((gf & 2) != 0) sw[2]++; if ((gf & 4) != 0) sw[3]++; if ((gf & 6) == 6) sw[4]++; }
              else if (!detourOK(j, candM[x][d][r/3], len)) sw[5]++;
              else { anyE = true; sw[6]++; } }
            if (!anyE) { sc.put(j, Double.NaN); continue; }   // (j done here: its other entries would only repeat this, and count it twice)
            nTests.incrementAndGet();
            int bk = LEASTJUMP && candM[x][d][q/3] == 0 ? -1 - parent[j] : parent[j];   // LEASTJUMP: a walk kept apart from the jumps to its fault
            double[] ve = new double[2]; boolean[] okD = new boolean[2]; double[] b = best.get(bk); boolean lz = lazy(b);
            double v = scoreDirs(cand_, candM[x][d], j, len, ve, !lz, okD); sc.put(j, v);
            if (cls != null && ok(v) && !(LEASTJUMP && candM[x][d][q/3] == 0)) { int dq = candM[x][d][q/3]; double[] c0 = cls.get(parent[j]);
              if (c0 == null || dq < c0[7]) cls.put(parent[j], new double[]{x, j, v, ve[0], ve[1], okD[0] ? 1 : 0, okD[1] ? 1 : 0, dq}); }
            if (xs != null && ok(v)) for (int e=0;e<2;e++) if (ok(ve[e]) && okD[e]) xs.add(new long[]{candM[x][d][q/3], x, j, e});   // LJDIRECT: each direction that passes (the whole-rupture checks too)
            if (lz && ok(v)) { if (!beats(j, len, ve, b[2])) continue; v = scoreDirs(cand_, candM[x][d], j, len, ve, true, okD); }
            if (ok(v)) { if (b == null || v > b[2]) best.put(bk, new double[]{x, j, v, ve[0], ve[1], okD[0] ? 1 : 0, okD[1] ? 1 : 0}); } } }
        int nx = d==0 ? nextS[x] : prevS[x]; if (nx < 0 || !inSubset[nx]) break;
        pdir[len] = d; push(nx); x = nx; cl++; }
      if (ph == 0) ljWalks(best, cov, d); }   // (ph 0: LEASTJUMP only)
      len = len0;
      if (cls != null) for (Map.Entry<Integer, double[]> en : cls.entrySet()) { double[] b = best.get(en.getKey()), c = en.getValue();   // PLUSCLOSEST: a second planned jump
        if (b == null || b[0] != c[0] || b[1] != c[1]) { best.put(en.getKey() + (1 << 22), Arrays.copyOf(c, 7)); sw[14]++; } }
      if (LEASTJUMP) { ljAccept(best, cov, d); if (xs != null) ljDirect(xs, best, cov, d); ljPlanCov = cov; }
      Map<Integer, List<double[]>> pl = new HashMap<>();
      for (double[] b : best.values()) { int dep = (int)b[0], j = (int)b[1]; int[] cand_ = cand[dep][d];
        for (int q=0; q<cand_.length; q+=3) if (cand_[q] == j) { int e = cand_[q+1]; if (!ok(b[3+e])) continue;   // only the directions that pass
          pl.computeIfAbsent(dep, k -> new ArrayList<>()).add(new double[]{j, e, candM[dep][d][q/3], b[5+e], b[2],
              PEMP ? candG[dep][d][q/3] : 0}); } }   // {landing, direction, jump (metres, on the traces), takeable (1: it passed the whole-rupture checks), the landing's score; the empirical probability: its gap share}
      return pl; }
    // GLOBAL: the destination's propagation direction within MAXTURN of every subsection's so far (each in its own
    // direction of travel), and its Kagan angle within MAXKAGAN of every fault section's so far
    boolean globalOK(int j, int e, int plen) { return globalFails(j, e, plen) == 0; }
    // (2026-12-17, for the switch counters) the checks, each one's result: 0 where all pass, else the sum of 1 (an earlier
    // fault touched: no indirect paths), 2 (the turn limit, against some subsection so far) and 4 (the Kagan limit, against
    // some fault section so far)
    int globalFails(int j, int e, int plen) {
      int m = 0;
      if (NOINDIRECT && !LEASTJUMP && !FROMSTART) { int cur = parent[path[plen-1]];   // no indirect paths: j's fault may touch no earlier fault but the current (the touching rule: deprecated under least jumping, 2026-12-22)
        boolean[] tj = TOUCH[tpar[j]];
        for (int q=0;q<plen;q++) { int pq = parent[path[q]]; if (pq != cur && tj[tpar[path[q]]]) { m |= 1; break; } } }
      if (!GLOBAL) return m;
      double cl = Math.cos(Math.toRadians(MAXTURN)); double sj = e==0 ? 1 : -1;
      for (int q=0;q<plen && (m & 6) != 6;q++) { int p = path[q]; double sp = pdir[q]==0 ? 1 : -1;
        if (sp*sj*(U[p][0]*U[j][0]+U[p][1]*U[j][1]+U[p][2]*U[j][2]) <= cl) m |= 2;
        if (KP != null && KP[pidx[p]][pidx[j]] > MAXKAGAN) m |= 4; }
      return m; }
    // NOINDIRECT's detour rule (2026-12-14, the user's choice; 'bestpair'): may the rupture path[0..plen) land on j by a jump
    // of dm metres (0 at a junction)? Not if a fault it has left (the f-th, departed at path[q]) had in its plan a crossing
    // to j's fault shorter than the jumps taken from path[q], this one included: cumM - cumAt[q] + dm
    ArrayList<Map<Integer, Long>> planDm = new ArrayList<>();   // per fault entered so far: its plan's crossing distance per landing fault
    // LEASTJUMP: per fault entered so far, its plan's coverage (ljPut); the last plan's; the rupture's length on entering the fault being planned
    ArrayList<Map<Integer, long[]>> ljDm = new ArrayList<>(); Map<Integer, long[]> ljPlanCov;
    int ljLen0;
    // the coverage of a landing on j in direction e, departing from dep (on the plan's fault, in direction d), at dm metres
    // of jumping, and its walk routes' (ljWalk): false where it has no room
    boolean ljCover(Map<Integer, long[]> D, int dep, int d, int j, int e, long dm) {
      if (!ljRoom(j, e)) return false;
      ljPut(D, j, e, dm);
      if (!LJHAS[j*2+e]) return true;
      len = ljLen0; for (int x = path[len-1]; x != dep; ) { x = d==0 ? nextS[x] : prevS[x]; pdir[len] = d; push(x); }   // the rupture, its fault walked to the departure
      cumM += dm; pdir[len] = e; push(j); visitedParent[parent[j]] = true;   // (the jump counted: the detour rule's jumping since a fault left, the running length's stretch)
      ljWalk(D, j, e, dm);
      visitedParent[parent[j]] = false; cumM -= dm; len = ljLen0; return true; }
    // walk y's fault section (y the last pushed) in direction e, and on by walks: each landing that passes the build's checks
    // against the rupture and the route so far covered at dm (sw[11]: the crossings checked; sw[12]: refused)
    void ljWalk(Map<Integer, long[]> D, int y, int e, long dm) {
      int len1 = len;
      for (int x = y, c = 1; ; c++) {
        if (c >= Math.min(MINPER, parentSize[x])) { int[] cx = cand[x][e];
          for (int q : LJW[x*2+e]) { int b = cx[q], eb = cx[q+1];
            if (visitedParent[parent[b]] || recL[b] == 0 || !RUNOK[b][eb]) continue;
            sw[11]++;
            if (!reachOK(x, e, q) || globalFails(b, eb, len) != 0 || !detourOK(b, 0, ljLen0) || !passes(RUN[b][eb], len)) { sw[12]++; continue; }
            if (ljRoom(b, eb)) ljPut(D, b, eb, dm);
            pdir[len] = eb; push(b); visitedParent[parent[b]] = true;
            ljWalk(D, b, eb, dm);
            visitedParent[parent[b]] = false; len--; } }
        int nx = e==0 ? nextS[x] : prevS[x]; if (nx < 0 || !inSubset[nx]) break; pdir[len] = e; push(nx); x = nx; }
      len = len1; }
    // the planned walks (best's keys < 0; ph 0): their coverage at 0 jumping
    void ljWalks(Map<Integer, double[]> best, Map<Integer, long[]> cov, int d) {
      for (Map.Entry<Integer, double[]> en : best.entrySet()) { if (en.getKey() >= 0) continue; double[] b = en.getValue(); int j = (int)b[1];
        for (int e=0;e<2;e++) if (ok(b[3+e]) && b[5+e] == 1 && ljCover(cov, (int)b[0], d, j, e, 0)) sw[9]++; } }   // the directions that pass the whole-rupture checks, with room
    // the planned jumps (keys >= 0) by distance: each dropped where the coverage so far reaches its landing with less jumping
    // (ties: none dropped, the same in any order); else its coverage added
    void ljAccept(Map<Integer, double[]> best, Map<Integer, long[]> cov, int d) {
      List<long[]> js = new ArrayList<>();   // {jump (metres, on the traces), best's key}
      for (Map.Entry<Integer, double[]> en : best.entrySet()) { if (en.getKey() < 0) continue; double[] b = en.getValue(); int dep = (int)b[0], j = (int)b[1]; int[] c = cand[dep][d];
        for (int q=0; q<c.length; q+=3) if (c[q] == j) { js.add(new long[]{candM[dep][d][q/3], en.getKey()}); break; } }
      js.sort((u, v) -> Long.compare(u[0], v[0]));
      for (long[] u : js) { int key = (int)u[1]; double[] b = best.get(key); int j = (int)b[1];
        if (ljD(cov, j) < u[0]) { best.remove(key); sw[10]++; continue; }
        for (int e=0;e<2;e++) if (ok(b[3+e]) && b[5+e] == 1) ljCover(cov, (int)b[0], d, j, e, u[0]); } }
    // LJDIRECT: the crossings that pass (xs) and that the plan did not take (its departure and landing), by distance: each
    // skipped where the coverage so far reaches its landing with less jumping (ties: none skipped, the same in any order);
    // else its coverage, and its routes', added at its distance (sw[13]). After ljAccept: for the detour rule only
    void ljDirect(List<long[]> xs, Map<Integer, double[]> best, Map<Integer, long[]> cov, int d) {
      Set<Long> taken = new HashSet<>(); for (double[] b : best.values()) taken.add((long)b[0] << 32 | (long)b[1]);
      xs.sort((u, v) -> Long.compare(u[0], v[0]));
      for (long[] u : xs) { int dep = (int)u[1], j = (int)u[2], e = (int)u[3];
        if (taken.contains((long)dep << 32 | j) || ljD(cov, j) < u[0]) continue;
        if (ljCover(cov, dep, d, j, e, u[0])) sw[13]++; } }
    Map<Integer, Long> dmByFault(Map<Integer, List<double[]>> pl) {
      Map<Integer, Long> m = new HashMap<>();
      for (List<double[]> js : pl.values()) for (double[] je : js) if (je[3] == 1) m.merge(parent[(int)je[0]], (long)je[2], Math::min);   // the directions it could take
      return m; }
    boolean detourOK(int j, long dm, int plen) {
      if (!NOINDIRECT || !CONNECTION.equals("bestpair") || FROMSTART) return true;
      int pj = parent[j], f = 0;
      for (int q=0;q<plen-1;q++) { if (parent[path[q]] == parent[path[q+1]]) continue;
        if (LEASTJUMP) { if (ljD(ljDm.get(f), j) < cumM - cumAt[q] + dm) return false; f++; continue; }   // per subsection: the fault's plan's coverage
        Long D = planDm.get(f).get(pj); if (D != null && D < cumM - cumAt[q] + dm) return false; f++; }
      return true; }
    void explore2(int s, int d, int clen) {
      boolean clusterOK = clen >= Math.min(MINPER, parentSize[s]);
      if (nEmit.get() > maxEmit || ((nEmit.get() & 0xFFFF) == 0 && System.currentTimeMillis() > deadline)) return;
      if (len >= 2 && clusterOK) emit();
      int nx = d==0 ? nextS[s] : prevS[s];
      // relative P: where a switch is allowed, the best of the options here (mx) and continuing's score where it passes (vc)
      // (the empirical P scores nothing: each step's factor from its distance, turn and the departing rake, below)
      double pHere = relp ? pAt[len-1] : 0, mx = Double.NEGATIVE_INFINITY, vc = Double.NaN;
      boolean scored = relp && !PEMP && pHere > 0 && clusterOK && len >= 2, onFirst = parent[s] == parent[path[0]];
      if (scored) {
        List<double[]> js = plans.peek().get(s);
        if (js != null) for (double[] je : js) { int j = (int)je[0], e = (int)je[1];
          if (!visitedParent[parent[j]] && globalOK(j, e, len) && detourOK(j, (long)je[2], len) && !over(s, (long)je[2])) mx = Math.max(mx, je[4]); }
        if (nx >= 0 && inSubset[nx] && RUNOK[nx][d]) { double v = test(RUN[nx][d], len, true); if (ok(v)) { vc = v; mx = Math.max(mx, v); } } }
      // the conserved probability (arg 28): at each parameter node k, each landing fault's factor (optF[q*PK + k], by its
      // subsection optJ[q]) and continuing's (fcK[k])
      int nOpt = 0;
      if (scored && PCONS) {
        List<double[]> js = plans.peek().get(s); double slip = slipOf(aAt[len-1]);
        if (js != null) for (double[] je : js) { int j = (int)je[0], e = (int)je[1];
          if (visitedParent[parent[j]] || !globalOK(j, e, len) || !detourOK(j, (long)je[2], len) || over(s, (long)je[2])) continue;
          boolean dup = false; for (int q=0;q<nOpt;q++) if (optJ[q] == j) dup = true;
          if (dup) continue;
          if (nOpt == optJ.length) { optJ = Arrays.copyOf(optJ, 2*nOpt); optV = Arrays.copyOf(optV, 2*nOpt); optMg = Arrays.copyOf(optMg, 2*nOpt); optF = Arrays.copyOf(optF, 2*nOpt*PK); }
          optJ[nOpt] = j; optV[nOpt] = je[4]; optMg[nOpt] = margin(s, j); nOpt++; }
        boolean hasC = nx >= 0 && inSubset[nx]; double mgc = hasC && !onFirst && !Double.isNaN(vc) ? margin(s, nx) : 0;
        for (int k=0;k<PK;k++) {
          if (nOpt == 0) { fcK[k] = onFirst ? 1 : (Double.isNaN(vc) ? 0 : 1); continue; }
          double qc = !hasC ? 0 : (onFirst ? 1 : (Double.isNaN(vc) ? 0 : qOf(vc, slip, mgc, k)));
          double sum = hasC ? qc : 0, prod = hasC ? 1 - qc : 1;
          for (int q=0;q<nOpt;q++) { double x = qOf(optV[q], slip, optMg[q], k); optF[q*PK+k] = x; sum += x; prod *= 1 - x; }
          double go = 1 - prod;
          fcK[k] = sum > 0 ? go * qc / sum : 0;
          for (int q=0;q<nOpt;q++) optF[q*PK+k] = sum > 0 ? go * optF[q*PK+k] / sum : 0; } }
      int nOptHere = nOpt; int[] optJHere = nOpt > 0 ? Arrays.copyOf(optJ, nOpt) : null; double[] optFHere = nOpt > 0 ? Arrays.copyOf(optF, nOpt*PK) : null;   // (the walk below reuses optJ, optF)
      if (nx >= 0 && inSubset[nx]) { pdir[len] = d; push(nx);
        if (relp) { if (PEMP) expStep(s, 0, bendA(turn(s, d, nx, d), s, nx), 0);
          else if (PCONS) setP(len-1, len-2, scored ? fcK : null, 0);
          else pAt[len-1] = !scored || onFirst ? pHere : (Double.isNaN(vc) ? 0 : pHere * (vc / mx)); }
        explore(nx, d, clen+1); len--; }
      if (!clusterOK) return;                     // no switch before the cluster has its minimum
      int[] cl = cand[s][d];
      if (CONNECTION.equals("bestpair")) {          // jumps planned on entering this fault
        List<double[]> js = plans.peek().get(s); if (js == null) return;
        for (double[] je : js) { int j = (int)je[0], e = (int)je[1]; if (visitedParent[parent[j]] || !globalOK(j, e, len) || !detourOK(j, (long)je[2], len)) continue; nPass.incrementAndGet();
          long dm = (long)je[2]; if (over(s, dm)) continue; cumM += dm; pdir[len] = e; push(j);
          if (relp) { if (PEMP) expStep(s, dm, bendA(turn(s, d, j, e), s, j), je[5]); else if (PCONS) jumpP(scored, j, nOptHere, optJHere, optFHere); else pAt[len-1] = !scored ? 0 : pHere * (je[4] / mx); }
          visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; }
        return;
      }
      if (CONNECTION.equals("beststress")) {        // per landing fault: only the best-stressed passing subsection
        Map<Integer, double[]> bestJ = new HashMap<>();   // parent -> {j, score, score per direction (2)}
        Map<Integer, Double> scoreJ = new HashMap<>();
        for (int q=0; q<cl.length; q+=3) { int j = cl[q]; if (visitedParent[parent[j]] || recL[j]==0 || scoreJ.containsKey(j)) continue;
          if (!SELECTALL && over(s, candM[s][d][q/3])) continue;
          if (!reachOK(s, d, q)) continue;   // RUNLEN (one distance per pair: j's other direction the same)
          boolean anyE = false; for (int r=0; r<cl.length; r+=3) if (cl[r]==j && RUNOK[j][cl[r+1]] && globalOK(j, cl[r+1], len)) anyE = true;
          if (!anyE) continue;
          nTests.incrementAndGet();
          double[] ve = new double[2]; double[] b = bestJ.get(parent[j]); boolean lz = lazy(b);
          double sc = scoreDirs(cl, candM[s][d], j, len, ve, !lz); scoreJ.put(j, sc);
          if (lz && ok(sc)) { if (!beats(j, len, ve, b[1])) continue; sc = scoreDirs(cl, candM[s][d], j, len, ve, true); }
          if (ok(sc)) { if (b == null || sc > b[1]) bestJ.put(parent[j], new double[]{j, sc, ve[0], ve[1]}); } }
        for (double[] b : bestJ.values()) { int j = (int)b[0]; nPass.incrementAndGet();
          for (int q=0; q<cl.length; q+=3) if (cl[q] == j) { int e = cl[q+1], dm = candM[s][d][q/3]; if (!ok(b[2+e]) || over(s, dm) || !globalOK(j, e, len)) continue;
            cumM += dm; pdir[len] = e; push(j); visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; } }
        return;
      }
      for (int q=0; q<cl.length; q+=3) { int j = cl[q], e = cl[q+1], dm = candM[s][d][q/3]; if (visitedParent[parent[j]] || !RUNOK[j][e]) continue;
        if (over(s, dm)) continue;
        if (!reachOK(s, d, q)) continue;   // RUNLEN
        if (!globalOK(j, e, len)) continue;
        nTests.incrementAndGet();
        if (!passes(RUN[j][e], len)) continue;
        nPass.incrementAndGet();
        cumM += dm; pdir[len] = e; push(j); visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; }
    }
  }
  // open-addressing map from 64-bit hashes (0 reserved) to the smallest value offered (a set's smallest total jump; with
  // exposures, E > 0, the value of the path with the highest P, at equal P the smaller exposures: 2026-12-31), grows
  static class LongMin { long[] t, v; double[] p; int size; final int K, E; int[] id; float[][] nd = new float[64][]; double[][] xd = new double[64][]; static final int CH = 1<<20;
    LongMin(int cap, int K, int E) { t = new long[cap]; v = new long[cap]; p = new double[cap]; this.K = K; this.E = E; if (K > 1 || E > 0) id = new int[cap]; }
    // E > 0 (the empirical probability's exposures): each set's E doubles, of the path with the highest P (at equal P the
    // smaller vector, element 0 first), stored by the set's order of arrival (id)
    void putX(int d, double[] x, int xo) { int c = d / CH, r = (d % CH) * E; if (c >= xd.length) xd = Arrays.copyOf(xd, 2*xd.length);
      if (xd[c] == null) xd[c] = new double[CH*E]; System.arraycopy(x, xo, xd[c], r, E); }
    boolean smallerX(double[] x, int xo, int d) { double[] a = xd[d / CH]; int r = (d % CH) * E;
      for (int k=0;k<E;k++) if (x[xo+k] != a[r+k]) return x[xo+k] < a[r+k]; return false; }
    synchronized void exposuresOf(long h, double[] out) { if (h == 0) h = 1; int d = id[slot(h)]; System.arraycopy(xd[d / CH], (d % CH) * E, out, 0, E); }
    // K > 1 (the conserved probability's parameter nodes): each set's log10 P per node, of the path with the highest mean P
    // (at equal mean, the larger vector, node 0 first), stored by the set's order of arrival (id), CH sets per chunk
    void put(int d, float[] f) { int c = d / CH, r = (d % CH) * K; if (c >= nd.length) nd = Arrays.copyOf(nd, 2*nd.length);
      if (nd[c] == null) nd[c] = new float[CH*K]; System.arraycopy(f, 0, nd[c], r, K); }
    boolean larger(float[] f, int d) { float[] a = nd[d / CH]; int r = (d % CH) * K;
      for (int k=0;k<K;k++) if (f[k] != a[r+k]) return f[k] > a[r+k]; return false; }
    synchronized void nodesOf(long h, float[] out) { if (h == 0) h = 1; int d = id[slot(h)]; System.arraycopy(nd[d / CH], (d % CH) * K, out, 0, K); }
    int slot(long h) { int m = t.length-1, i = (int)(h ^ (h>>>32)) & m; while (t[i] != 0 && t[i] != h) i = (i+1) & m; return i; }
    // 1: new; 2: smaller than the best so far (stored); 0: not smaller
    // and p: each set's highest relative P over the paths offered
    synchronized int offer(long h, long x, double q, float[] f, double[] xv, int xo) { if (h == 0) h = 1; if (size*2 > t.length) grow();
      int i = slot(h); if (t[i] == 0) { t[i] = h; v[i] = x; p[i] = q; if (f != null || xv != null) { id[i] = size; if (f != null) put(size, f); if (xv != null) putX(size, xv, xo); } size++; return 1; }
      if (xv != null) {   // (2026-12-31) the path stored: the one whose P and exposures the set keeps
        if (q > p[i] || (q == p[i] && smallerX(xv, xo, id[i]))) { p[i] = q; putX(id[i], xv, xo); v[i] = x; return 2; }
        return 0; }
      if (q > p[i]) { p[i] = q; if (f != null) put(id[i], f); }
      else if (q == p[i]) { if (f != null && larger(f, id[i])) put(id[i], f); }
      if (x < v[i]) { v[i] = x; return 2; } return 0; }
    synchronized double pOf(long h) { if (h == 0) h = 1; return p[slot(h)]; }
    // the best-path pass: true the first time h comes with its smallest value (with exposures: its best path's value and P;
    // a path of the same total jump but less P, written before the best arrived, is not it), then marked taken
    synchronized boolean take(long h, long x, double q) { if (h == 0) h = 1; int i = slot(h); if (t[i] == 0 || v[i] != x || (E > 0 && q != p[i])) return false; v[i] = Long.MIN_VALUE; return true; }
    void grow() { long[] o = t, ov = v; double[] op = p; int[] oi = id; t = new long[o.length*2]; v = new long[o.length*2]; p = new double[o.length*2];
      if (oi != null) id = new int[o.length*2];
      for (int k=0;k<o.length;k++) if (o[k] != 0) { int i = slot(o[k]); t[i] = o[k]; v[i] = ov[k]; p[i] = op[k]; if (oi != null) id[i] = oi[k]; } } }
}
