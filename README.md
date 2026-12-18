# Earthquake rupture set generator for Aotearoa New Zealand

This workflow builds a rupture set (every multifault rupture an earthquake rate model may use) from an OpenSHA fault model's subsections, in one pass. A rupture may continue from one fault to another where the stress change from the rupture so far favours slip on the next fault, and where its path does not turn too sharply. Each rupture gets a probability P from the rates at which observed surface ruptures pass steps, gaps and bends, and the set is thinned by it. Taken most probable first, a rupture is left out when one already kept can stand for it at a cost, its probability times how unlike the two are, of at most `MAX_DROP_COST` (1e-5). The output is an NZSHM22-style rupture-set folder, which the Gibbs sampler of rupture rates (`NZSHM_IFM_Gibbs`) reads as its `DATA_DIR`.

## Predecessors, and why this method

A fault-system inversion, as in UCERF3 (Field et al., 2014; Page et al., 2014) and the 2022 New Zealand National Seismic Hazard Model (NZSHM22; Gerstenberger et al., 2022, 2024), gives each rupture in a rupture set an annual rate. The rupture set comes first: it decides which multifault ruptures can have a rate at all.
- **UCERF3** built its set with binary plausibility filters: jumps of at most 5 km, azimuth changes of at most 60° at a jump and 560° in total, a cumulative rake change of at most 180°, and a Coulomb filter at each jump. Faults connected only at their closest pair of subsections, fixed in advance.
- **Milner et al. (2022)**, whose workflow NZSHM22 adopted, replaced the azimuth rules with Coulomb measures (a favourability ratio, a relative Coulomb probability against alternative branches, and the fraction of positive interactions), allowed jumps of up to 15 km, and capped the cumulative jump distance (about 21 km). Connections between faults are chosen before ruptures are built, one per pair of faults.

The workflow here is a variant of the Milner et al. (2022) OpenSHA approach, differing in three main ways:
- **No connection points fixed in advance.** At each switch, the crossing to each neighbouring fault is the one the stress favours most, given the rupture built so far. The same two faults may connect at different points in different ruptures.
- **One stress test, on the whole rupture so far.** The landing subsection must be loaded by the entire rupture up to the switch, not only by its nearest subsection. A second, shorter model, without the last subsection, removes jumps that only work right at the tip. The test pools every patch of the landing subsection and every friction value from 0 to 1, so no single friction coefficient has to be chosen.
- **Turns as geometry, mechanism as the Kagan angle.** Each switch is bounded by turn limits on the rupture's path and by the Kagan angle (the rotation between double couples) against every subsection so far. Azimuth sums are not used: they grow with mapping detail.

### Against OpenSHA's settings for the NZSHM22 387k set

As of 2026-12-18, with the notebook's current settings. The 387k set's zip does not record its builder settings. Those below come from nzshm-runzi's `coulomb_rupture_sets_full.json`, which sets a 15 km maximum jump, a 5 km adaptive distance, thinning factor 0, at least 2 subsections per fault section and per rupture, and the fault model (CFM 1.0A without the TVZ faults, depths scaled). It was last edited 90 minutes before the set was created. Everything it does not set is the default of `NZSHM22_CoulombRuptureSetBuilder` in nzshm-opensha `b2754a2`, the jar used here.

The same in both: the fault model (`fault_sections.geojson` is byte-identical to the 387k zip's), 2 km stiffness patches, at least 2 subsections per fault section, single-strand ruptures without splays, and jumps and junctions as OpenSHA defines them.

| | This builder | OpenSHA, as used for the 387k set |
|---|---|---|
| Where faults connect | `bestpair`: on entering a fault, for each neighbouring fault, the departure and landing with the highest model 1 ΔCFF among those that pass, given the rupture so far and its direction. The same two faults can connect at different points in different ruptures, and the starting point affects which ruptures exist. | One connection per pair of fault sections, fixed for the whole model before any rupture is built: the pair that passes the connection filters as a two-fault rupture, then the best by ΔCFF within 2 km of the closest passing one (more crossings allowed within 5 km). The same crossing whatever the rupture so far or its direction. |
| Reach of a single jump | Candidate landings within the jump budget, `TOTAL_JUMP_KM` (75 km); a jump is limited only by the total. | 15 km. Jumps over 5 km only from subsections with no shorter connection (adaptive strategy). |
| Total jump | At most `TOTAL_JUMP_KM` (75 km). | ∏ exp(−R / 3 km) ≥ 0.001 over the jumps, about 20.7 km in total. |
| Stress at a switch | The median ΔCFF pooled over the landing subsection's patches × friction 0–1 (step 0.01), from 1 m of slip on the rupture so far (model 1) and without its last subsection (model 2): both above `DCFF_MIN_MPA` (0 MPa). | No single test; see the path filters. |
| Stress quantity | Medians over patches and a range of friction. No patch-pair cap. Sources beyond 150 km left out. | ΔCFF at one friction (μ = 0.5), summed over every patch pair. Each patch pair capped at 1× the receiving patch's self-stiffness. |
| Coulomb path filters | None. The stress test and bestpair's ranking choose the connections; a probability P from observed ruptures drives the thinning (see Thinning). | For at least one starting fault, both: relative Coulomb probability ≥ 0.01, at every added subsection, with each alternative jump landing on the most favourable subsection of its fault within 15 km; and the Coulomb favourability ratio ≥ 0.5 (N = 2), at each added subsection the total ΔCFF divided by the absolute sum of the two largest source interactions, multiplied along the path. |
| Net rupture Coulomb | None. | More than 75% of subsection-pair interactions in the whole rupture positive. |
| Slip rates | Not used. | Relative slip-rate probability ≥ 0.05. |
| Direction and mechanism | Turn at most `MAX_TURN_DEG` (135°) at each switch and Kagan angle at most `MAX_KAGAN_DEG` (90°), both against every subsection so far. | Cumulative rake change at most 360°. No turn or Kagan rule. |
| Indirect paths | A rupture may not land on a fault section that touches (within `MAPPING_TOL_KM`) any earlier fault section but the one it is leaving, anywhere along either. Nor may it detour: a landing on C is refused when a fault the rupture left earlier had, in its bestpair plan, a crossing to C that it could have taken and that is shorter than the jumps taken from that fault. This holds anywhere on C, so it can't be avoided by landing one subsection over. | Rejected where an earlier departure subsection on A and the landing subsection on C are exactly the two ends of OpenSHA's fixed A–C connection (up to 15 km), unless the jumps between them via B add up to less than the direct one (never where the direct one is 0 km). Mostly catches triple junctions; ignores A and C touching elsewhere. |
| Short runs on a fault | At least `MIN_PER_FAULT` (2) subsections, or all of a smaller fault section, without exception. | At least 2, except where a shorter run is the only way to connect (several in a row allowed). |
| Junctions | Edges within `MAPPING_TOL_KM` (150 m) are continuous: the jump counts 0 km and the path turn tests are skipped. | No mapping tolerance. |
| Thinning | The thinning by cost (`MAX_DROP_COST`, x = 1e-5): in order of P, a rupture is left out when a more probable rupture already kept has P × (1 − J) ≤ x with it, J their area-weighted Jaccard similarity, and when P ≤ x. Its edge is thus J ≥ 1 − x/P (0.9 at P = 1e-4, 0.99 at 1e-3), and every rupture left out costs at most x. P is empirical: every step of a path passes with q = exp(−w (1 − g) d/λ_SS − w g d/λ_GAP − (1 − w) d/λ_DS − A/λ_BEND), from its jump distance d (0 along a fault and at a junction), the share g of the jump that is a gap rather than a step, its turn A and the departing subsection's strike-slip share w = cos²(rake). The length scales are fitted to Biasi & Wesnousky's and Rodriguez Padilla et al.'s steps, gaps and bends, and P is averaged exactly over their posterior. A rupture's P is the highest over the paths by which Build reaches its subsections. Unlike OpenSHA's, P comes from observed ruptures rather than stresses, and it is weighed against similarity rather than cut at a threshold alone. | None (thinning factor 0): every rupture that passes the filters is kept. Its relative Coulomb probability is a pass/fail filter at 0.01 (see Coulomb path filters), scored with OpenSHA's own connections and the most favourable landing subsection, from any starting fault. |
| Size | 30,541,363 ruptures built (75 km budget). The thinning by cost keeps 251,970, 5,672 of them M8 or more (largest M 8.28). | 386,568 ruptures, 218,884 of them M8 or more (largest M 8.54). |

## The rules

The knob names are those of the notebook (`rupture_builder.ipynb`), with its current values.

- **Shape.** A rupture is a single strand (no forks), with at least `MIN_PER_FAULT` (2) subsections on each fault section (parent), or all of a smaller one, and at least 2 in all. (`MIN_PER_FAULT` 1 also works; a switch still needs 2 subsections behind it, since model 2 drops the last.) It switches fault only at a jump or a junction, as defined in OpenSHA, and never returns to a fault it has left.
- **Mapping tolerance.** Two fault surfaces, or two subsection edges, closer than `MAPPING_TOL_KM` (150 m) are taken as continuous: the gap is mapping error. Distances are exact closest approaches between OpenSHA's subsection surfaces (`exact_geometry.py`), not OpenSHA's 1 km grid, which reads up to ~0.7 km long. The one tolerance serves both of the next two rules.
- **No indirect paths.** No two non-consecutive faults of a rupture may touch (closer than `MAPPING_TOL_KM`). A rupture may not leave a fault and later land on one touching it, when it could have continued directly. Nor may it detour. On entering each fault, bestpair plans a crossing to each neighbouring fault. A landing on fault C is refused when a fault the rupture left earlier had a planned crossing to C shorter than the jumps actually taken from there to C, including the one being taken. Jumps are measured as the total counts them, 0 at a junction; a crossing with two planned directions counts its shorter one. The direct route is one the builder itself would have allowed, so a detour is still allowed when the direct crossing fails the stress test. There is no parameter. The rule needs bestpair's plans, so it applies under `bestpair` only.
- **Growth along a fault** is free: every end point is allowed.
- **Cumulative jump distance.** The sum of a rupture's jump distances is at most `TOTAL_JUMP_KM` (75 km; about 21 km in Milner et al., 2022). A jump distance is OpenSHA's 3D distance between the departing and landing subsections' surfaces. There is no separate limit on a single jump: it can use the whole budget. A jump at a junction counts 0: there the departing subsection's leading edge is within `MAPPING_TOL_KM` of the landing subsection's trailing edge, so the gap is mapping noise. The budget is a rule of convenience: the thinning should not depend on it much (see Thinning).
- **Candidate landings at a fault switch.** Any subsection on another fault within the reach, which is the jump budget `TOTAL_JUMP_KM`, entered in either direction along its fault, if:
  - the jump path turns less than `MAX_TURN_DEG` (135°) from the pre-jump direction. The jump path runs from the last subsection's leading-edge midpoint to the landing subsection's trailing-edge midpoint, both at mid-depth. The pre-jump direction is the last subsection's along-strike vector, oriented in the direction of travel;
  - the jump path is within 90° of the post-jump direction (no pivot: the rupture does not land and then double back);
  - the post-jump direction turns less than `MAX_TURN_DEG` from the pre-jump direction. The post-jump direction is the landing subsection's along-strike vector, oriented the way the rupture continues.

  The two jump-path tests are skipped at a junction, where the path's direction is mapping noise. The post-jump direction test still applies.
- **Checked against the whole rupture so far.** The landing subsection's propagation direction must be within `MAX_TURN_DEG` of every subsection's so far, each in its own direction of travel. Its Kagan angle (from strike, dip and rake) must be within `MAX_KAGAN_DEG` (90°) of every subsection's so far.
- **The stress test at each switch** (`'cff'`). The source is 1 m of slip on every subsection of the rupture so far (model 1), and the same without the last subsection (model 2). A switch right after a rupture's first subsection therefore fails, because model 2 has no source.
  - ΔCFF = Δτ − μΔσ (Δτ the shear stress change in the landing subsection's rake, Δσ the normal stress change, clamping positive) on every 2 km patch of the landing subsection, at each friction μ from 0 to 1.0 (step 0.01). Each model's score is the median over the patches × friction values pooled.
  - The switch passes if both models' scores are above `DCFF_MIN_MPA` (0 MPa, strictly; a fixed rule): more than about half of the landing's patch and friction combinations are loaded, in both models. An effective friction above 1 is implausible at fault scale. The stress test and the ranking below only choose the connections; P does not use the scores.
  - Build and the checks keep two other tests for comparison (described in `Build.java`'s header): `'cff_01'` (at each friction, the smaller of the two models' patch medians, the score the best over friction) and `'shear_or_unclamping'`.
- **One crossing per neighbouring fault, chosen by stress** (`CONNECTION = 'bestpair'`). On entering a fault, only one departure point and landing are kept for each neighbouring fault: of those that pass the stress test, the one with the highest model 1 score; model 2 only passes or fails a landing. Every departure point ahead and every candidate landing within the reach are considered, whether or not the jump fits what is left of the rupture's jump budget; the budget then applies to the crossing chosen (Build's `-Dselectall=true`, hardwired in the notebook). The choice therefore does not depend on how much of the budget the rupture has used: a fault whose best crossing is beyond what is left gets no crossing, rather than its best one within it. Since the reach is the budget itself, a crossing no rupture of the run could take never wins a fault's plan, but the choice depends on `TOTAL_JUMP_KM`, so a larger budget does not keep every rupture of a smaller one. Where faults connect emerges from the stress, rupture by rupture. Alternatives for comparison: `'closest'`, `'beststress'` and `'all'`.

### Stiffness
As OpenSHA's rupture builder computes it, except for the cap and the patches' orientation:
- 2 km × 2 km patches filling each subsection surface (FILL_OVERLAP).
- Okada (1992) half-space with λ = μ = 30 GPa (Poisson's ratio 0.25).
- Each source slips in its own rake; shear is resolved in the receiver's rake; σ is positive in compression.
- Stored as raw sums: each receiving patch's shear and normal stress change from 1 m of slip on every patch of the source subsection. ΔCFF = Δτ − μ Δσ follows exactly at any friction (step 0.01).
- **No patch-pair cap** (since 2026-12-08). OpenSHA caps each patch-to-patch ΔCFF at ±1× the receiving patch's self-stiffness, at each friction value, to tame the singular stresses next to uniform-slip patch edges where surfaces meet. Here the scores are medians over patches, which a few near-field patch pairs barely move. On the 387k fault model, leaving the cap out changed no rupture under either stress test, at thresholds of 0 and 0.1 MPa, though it moved some scores by up to 0.25 MPa. Without it, the stored stresses are free of friction, so each friction of the sweep is computed exactly.
- **Patches oriented to grid north** (since 2026-12-15). OpenSHA puts every patch centre into one UTM zone (the one at the centre of all the traces: zone 59 for NZ, central meridian 171° E) but orients each patch by its geographic strike, with no correction for grid convergence (about Δlongitude × sin latitude). Away from 171° E every patch was turned against the line to its neighbours, by up to ~6° in NZ, and the same pair of faults got stresses differing by tens of percent depending on where it lay (a 2 km collinear gap: 0.50 to 0.63 MPa per m of slip across NZ's extent). Stiff now gives each patch its grid strike (its upper edge projected into the same zone); the spread is under 1% (`scripts/checks/audit.py`, part E). UTM's scale factor is left as it is (distances up to ~0.4% long at NZ's edges). OpenSHA's own Coulomb filters, which use the same patches, likely carry the same error. Stiffness caches made before the fix are not reused (a new code label).
- Only sources within 150 km (centroids) of the receiver are included. Sources beyond it move a score by at most ~0.007 MPa (`scripts/checks/audit.py`).

## Thinning

The build gives tens of millions of ruptures: 30.5 million at the 75 km budget. Most are near-copies of others (the same faults with a subsection more or less at an end), and most are improbable, with long total jumps or many turns. The thinning keeps the ruptures whose probability no near-copy carries, by a probability P that Build computes in its walk (`ruptures_all_relp.bin`).

### The probability

`PROBABILITY` 'empirical' (the default): passing probabilities taken straight from observed ruptures, with no stress model. Every step of the walk, each subsection boundary the rupture crosses (along its first fault section too), passes with q = exp(−w (1 − g) d/λ_SS − w g d/λ_GAP − (1 − w) d/λ_DS − A/λ_BEND):
- w = cos²(rake) of the departing subsection, its strike-slip share. An oblique subsection's decay rates, per km and per degree, are the rake-weighted means of the strike-slip and dip-slip rates. 49% of NZ subsections are oblique, nearly all at w = 0.12 or 0.88.
- d is the jump distance in km as the budget counts it (OpenSHA's 3D distance; 0 along a fault and at a junction).
- g is the jump's gap share: cos² of the angle between the departing subsection's direction of travel and the jump path (its leading edge midpoint to the landing's trailing edge midpoint, at mid-depth, the path the turn tests use), 0 at 90° or more. A jump straight ahead, between faults end to end, is a gap (g = 1, Rodriguez Padilla et al.'s "spaces between coplanar faults"); one sideways or back, between overlapping faults, a step (g = 0); one between faults offset and apart is split. On the closest connection of each pair of NZ faults, 28% of the jump distance is gap. Dip-slip jumps take λ_DS on their whole distance, gap or step: there are no dip-slip gap data.
- A is the turn between the departing subsection's direction of travel and the next one's, in degrees, charged whatever the mechanism. λ_BEND is fitted to strike-slip bends, so for dip-slip bends it is a choice, not a fit (Biasi & Wesnousky, 2017, find no trend with angle for them).
- Mechanism changes are left to `MAX_KAGAN_DEG`.

A path's P is the product over its steps, exp(−X_SS/λ_SS − X_GAP/λ_GAP − X_DS/λ_DS − X_BEND/λ_BEND), with its exposures X_SS = Σ w (1 − g) d, X_GAP = Σ w g d, X_DS = Σ (1 − w) d and X_BEND = Σ A. Stopping is not modelled: the inversion sets how far a rupture runs. A rupture's P is the highest over its paths, and that path's exposures are written as `ruptures_all_pexp.bin`, so its P at any length scales follows from them. The stress test and bestpair's ranking still choose the connections; P does not use the scores.

**What each feature of a path is charged, and from which data:**

| Feature of a path | How Build charges it | Data |
|---|---|---|
| A strike-slip step of d km: a jump sideways or back, between overlapping faults | exp(−d/λ_SS) | B&W 2016's strike-slip steps, pooled with Rodriguez Padilla et al. 2024's strike-slip step-overs |
| A strike-slip gap of d km: a jump straight ahead, between faults end to end | exp(−d/λ_GAP) | Rodriguez Padilla et al. 2024's strike-slip gaps |
| A strike-slip jump in between: faults offset and apart | its gap share g by λ_GAP, the rest by λ_SS: exp(−g d/λ_GAP − (1 − g) d/λ_SS) | as the steps and gaps |
| A dip-slip jump (normal or reverse), step or gap | exp(−d/λ_DS) | B&W 2016's normal and reverse steps, pooled (no dip-slip gap data) |
| A bend, any mechanism: the turn A between subsections, along a fault, at a junction or across a jump | exp(−A/λ_BEND), every turn however small | B&W 2017's strike-slip bends, pooled with Rodriguez Padilla et al. 2024's (a double bend as one angle); none of its own for dip-slip bends |
| An oblique subsection | its rates blended by its strike-slip share w = cos²(rake): w (1 − g)/λ_SS + w g/λ_GAP + (1 − w)/λ_DS per km of jump; its bends 1/λ_BEND per degree, as any | none of its own |
| Along a fault, or at a junction (d = 0), the rupture's first fault section included | its turn only, as a bend | as the bends |
| A change of mechanism | not in P: no switch between subsections whose mechanisms differ by more than `MAX_KAGAN_DEG` (90°) | none |
| The total jump | not in P beyond its steps: capped at `TOTAL_JUMP_KM` | none |
| Stopping | not modelled: the inversion sets how far a rupture runs | none |

`scripts/calibration/plot_p_geometry.py OUT_DIR` draws these situations as map-view sketches, each with its q, its mean P over the posterior and 90% range, and its data (`p_geometry.png`), and each length scale's curve with its band, the features it was fitted to and the long tails (`p_curves.png`). Both are shown in the [appendix](#appendix-the-empirical-probability-in-figures).

Where the data and Build's geometry differ:
- The steps, gaps and bends are measured on surface traces in map view. Build's d is the 3D distance between subsection surfaces, which for dipping faults can differ from the step seen at the surface.
- Half the bend posterior comes from bends of 5° or more, and B&W's analysis started at 5°. Build charges every turn between subsections, however small, so the small bends of a curving trace add up. It also charges both turns of a double bend (out and back, median 0.8 km long), which in the data pass as a single bend of the same angle does: it over-penalises out-and-back wiggles in the traces (charging the net change in direction over a few km instead is left for later).
- The two data sets share some earthquakes, so the pooling counts some steps and bends twice.

**Its length scales and their uncertainty** (`scripts/calibration/empirical_posterior.py`). Each is fitted as q = exp(−x/λ) to passing and stopping features, as counts, in B&W's convention (the logit of the pass rate is logit q + ln(N_pass / N_stop), each data set with its own offset), with a flat prior on ln λ. The fit depends on where the data are cut: small features are nearly all breached and near the mapping's resolution (1:50,000; half of Rodriguez Padilla et al.'s gaps are under 0.72 km), and they raise their data set's offset. So λ_SS, λ_GAP and λ_BEND each take an even mix of two posteriors, one from the features of 1 km (bends: 5°) or more and one from all; a path's mean P is the average of the two halves'.

| Length scale | Data | λ (90%) |
|---|---|---|
| λ_SS | B&W 2016's strike-slip steps (Table 5, and the per-event ends over 6 km: 62 passed, 31 stopped; none under 1 km), pooled with Rodriguez Padilla et al. 2024's strike-slip step-overs (`rp2024_stepovers.csv`): half the posterior with those of 1 km or more (3 breached, 27 not), half with all 71 (41 breached, 30 not) | 3.11 km (2.41–4.26); the halves 3.44 and 2.87 |
| λ_GAP | Rodriguez Padilla et al. 2024's strike-slip gaps (`rp2024_gaps.csv`): half the posterior from those of 1 km or more (45 breached, to 15.4 km; 4 not, 2.1–4.0 km), half from all 130 (125 breached; 5 not) | 4.85 km (2.78–11.1); the halves 6.05 and 3.96 |
| λ_DS | B&W 2016's dip-slip steps, normal and reverse pooled (32 passed, to 12 km; 7 stopped, to 5 km) | 7.51 km (4.80–13.7) |
| λ_BEND | B&W 2017's strike-slip bends (interior bends passed, end bends stopped), pooled with Rodriguez Padilla et al. 2024's (breached passed; a double bend as one angle): half the posterior from those of 5° or more (B&W 140 passed, 51 stopped; RP 313 and 76), half from all (B&W 151 and 51; RP 373 and 76) | 24.8° (21.8–28.4); the halves 25.8 and 23.9 |

An exponential fits: a stretched exponential's best shape is 1.00 for the strike-slip steps and 1.24 (0.88–1.62) for the bends, barely better (log likelihood 1.0). Strike-slip and dip-slip steps fit better apart than with one length scale (by 2.9 in log likelihood). Normal and reverse steps are too few to fit apart. Maduo's two surface gaps (Yuan et al., 2022: 20 and 38 km, over slip at depth) are left out: one event, published for being extreme, which alone would double λ_GAP.

Build averages each path's P over the four posteriors exactly: for each length scale the mean of exp(−X/λ) over its posterior's rows (`prob_posterior.csv` in the run folder; its logarithm tabulated at 0.01 km and 0.1°, within 1e-7), the four multiplied. The average at long jumps rests on the posteriors' upper tails: for 50 km of strike-slip steps it is 19 times the P at the median λ, for 75 km 385 times (gaps 85 and 3,600, its posterior being wide; dip-slip 4.5 and 21; bends 1.3 at 240° and 2.9 at 480°).

`PROBABILITY` 'conserved' and 'relative' (used 2026-12-14 to 12-16) take P from the stress scores instead: each option's own chance from its ΔCFF score, the slip so far and its prestress margin, the options sharing their combined chance; or, after OpenSHA's RelativeCoulombProb, the score of the option taken over the best option's. Both are described in `Build.java`'s header.

### The thinning by cost

`scripts/cost_cut.py`, the notebook's step 4 (`MAX_DROP_COST`, x = 1e-5; 2026-12-18).
- **The cost.** Two ruptures' similarity J is their area-weighted Jaccard similarity: the area of the subsections they share over the area of those either has (areas as for M, trace length × down-dip width × (1 − aseismic)). 1 − J is a distance (the Marczewski–Steinhaus metric). Leaving a rupture out, with another to stand for it, costs P × (1 − J): the probability it holds, times how far it moves. That is the deletion cost of scenario reduction (Dupačová et al., 2003).
- **The rule.** The ruptures are taken in order of P, the most probable first. A rupture is left out when a rupture already kept would stand for it at a cost of at most x, that is when J ≥ 1 − x/P: its edge, 0.8 at P = 5x, 0.9 at 10x and 0.99 at 100x. A rupture with P ≤ x is left out, since whatever stands for it costs at most x. So one knob sets both the edge and the floor, every rupture left out costs at most x, and no kept rupture lies within the edge of a kept one before it. A probable rupture's near-copies are left out only when very close to it; a rare one's are merged more widely.
- **Why greedy.** A rupture's fate depends only on the ruptures before it, which are at least as probable. So a family of near-copies always keeps its most probable member, and no rupture is left out for a near-copy that was itself left out. From the same candidates, it keeps every rupture the one-shot cost cut kept (see Earlier thinnings), and more.
- **The order.** P highest first. Equal P goes by total jump R in cells of 212 m (√2 × `MAPPING_TOL_KM`: two mapping errors make R uncertain by about that much), the lower first, then by a hash of the subsections. The kept set does not depend on the order the build wrote its ruptures. At 75 km, 47,356 of the 948,088 ruptures with P > 1e-5 share their P and R cell with the rupture before them.
- **No jump-to-length filter** (retired 2026-12-18; see Earlier thinnings). P charges every km jumped, and the cost decides a rupture with a long jump for its length like any other. At 75 km, 25,852 of the 92,969 ruptures the filter left out are kept (ΣP 20.6, the most probable 0.29).
- **Exact.** Any rupture with J ≥ t to a rupture of area A has an area within [t A, A / t]. It also holds at least one subsection of any set of that rupture's subsections with more than (1 − t) A between them (an exact similarity join's prefix filter). The candidates are those, each checked exactly, and the search stops at the first within the edge. It runs in blocks of 100,000 in the order: each block is searched in parallel against the ruptures kept before it, then decided one rupture at a time against its own kept ruptures. The checkup recomputes the order and every stand-in's J. For 200 kept ruptures, it also recomputes by brute force the largest J to any rupture kept before them.
- **Cost.** About a minute for the 30.5 million ruptures of the 75 km build on 7 threads, most of it reading the build, and 7.6 GB of memory at its peak.

**Budget invariance.** The jump budget is a rule of convenience, and the thinned set should not depend on it much. From 70 to 75 km the build grows from 19.1 to 30.5 million ruptures. At 1e-4 the kept set grows from 85,621 to 85,806 (+0.2%; 99.9% of the 70 km set is in the 75 km one, and 99.6% the other way). At 1e-5 it grows from 246,475 to 251,970 (+2.2%; 99.5% and 97.3%), with 5,672 of them M8 or more at both. A smaller x reaches further into the improbable ruptures that the larger budget adds: at 1e-6 the set grows from 658,336 to 708,625 (+7.6%; 99.1% and 92.1%).

**The benchmark**, `j75wn_c0_t135_k90_m2_e150_bestpair_pe_dc1e-05_1797483777` (built 2026-12-17; thinned 2026-12-18, the folder's earlier thinnings set aside in `thinning_old/`). Of the 30,541,363 ruptures it keeps 251,970 (0.83%), holding 99.27% of their ΣP (5,401.6 of 5,441.6). It leaves out 29,593,275 with P ≤ 1e-5 (ΣP 5.4), and 696,118 with a more probable kept rupture within their edge (ΣP 34.6; median J to it 0.74). The summed cost of all it leaves out is 10.4, 0.19% of ΣP. That is an upper bound on the Kantorovich distance between the build and the kept set, in units of P × Jaccard distance.
- By P: every rupture with P > 0.01 is kept (30,463), 98.8% from 1e-3 to 1e-2, 65.8% from 1e-4 to 1e-3, and 3.0% from 1e-5 to 1e-4.
- By total jump: 9,216 kept with no jump (of 9,330), 28,414 of 36,449 up to 10 km, 80,251 at 10–30 km, 81,420 at 30–50 km, 46,146 at 50–70 km and 6,523 at 70–75 km; median 31.9 km.
- Against the NZSHM22 387k set: about as many up to M6 (575 against 525 at M5–6), and more from M6 up to M7.7 (36,002 against 14,989 at M6–7 and 137,333 against 34,206 at M7–7.5; at most 5.2 times per 0.1 bin, at M7.2–7.3). From M7.7 on it has fewer (5,672 against 218,884 at M8 or more; over M7.5–8 as a whole, 72,388 against 117,964). The largest kept magnitude is 8.28; the build reaches 8.67 and the 387k set 8.54.
- At 1e-4 it keeps 85,806 (97.75% of ΣP, a cost of 0.78%), 1,228 of them M8 or more (largest M 8.24), with a median total jump of 16.5 km. At 1e-6 it keeps 708,625 (99.80%, 0.036%), 24,033 of them M8 or more (8.34), median 45.1 km. Both are drawn as lines below (`max_drop_cost_1e-04/` and `max_drop_cost_1e-06/` in the run folder).

![Ruptures per magnitude bin: the 75 km build before thinning, after the thinning by cost at MAX_DROP_COST 1e-6, 1e-5 and 1e-4, and the NZSHM22 387k set](figures/mfd_max_drop_costs.png)

![Ruptures per km of total jump: the 75 km build before thinning and after the thinning by cost at MAX_DROP_COST 1e-6, 1e-5 and 1e-4, and the fraction kept](figures/jump_hist_max_drop_costs.png)

### Earlier thinnings

With `MAX_DROP_COST` `None`, the notebook runs the thinning used from 2026-12-15 to 12-18. `scripts/thinning.py` keeps one rupture per family of near-copies (J above 10^−0.1 = 0.794, so magnitudes within 0.1), the most probable first. `scripts/sampling.py` then samples those families by P, each kept with chance 1 − (1 − P)^`SAMPLE_RUNS` (200), the chance that a rupture like it occurs at least once in that many runs of the probability model. The first step keeps every family however improbable, so its count grows with the budget (444,857 at 70 km, 587,618 at 75 km); the sampling keeps about 19,000. Retired before it, their runs checked with the code of their own commits: the count cut (the N = round(ΣP) most probable, 2026-12-14 to 12-16, last in commit f42d480) and the jump-weight thinning (P = exp(−R / 3 km), 2026-12-11 to 12-14).

**The one-shot cost cut** (the morning of 2026-12-18, `COST_CUT`, commit d6ab777) kept a rupture when P × (1 − J_nn) > x, with J_nn its largest J to any other rupture, kept or not. With no order, a rupture could be cut for a near-copy that was itself cut. At 75 km, 158,916 of the 719,191 ruptures cut for a near-copy had no kept rupture within their edge (ΣP 23.9). It kept 176,177; the thinning by cost keeps all but 333 of them. Those 333 now stand behind a more probable near-copy that the jump-to-length filter used to hide.

**The jump-to-length filter** (2026-12-14 to 12-18, `MAX_JUMP_TO_LENGTH`, 1) left out, before the thinning, ruptures whose total jump exceeded their on-fault length: 92,969 at 75 km, ΣP 21.9. It was meant to stop a short rupture reaching a distant fault by one long jump. P already charges every km jumped, so the filter was a second, cruder rule on the same thing. Some of what it removed was probable: 4,044 of those ruptures have P > 1e-3, the largest 0.29.

**Cutting by P alone** (`scripts/plot_thresholds.py`; the notebook's step 4, a diagnostic, until 2026-12-18) cut the build's set at P ≥ 10^−6 … 10^−2 and drew each cut's ruptures per magnitude and per km of total jump. It is now run by hand.

## Running it

Open `rupture_builder.ipynb`, set the knobs in its first code cell, and run all cells. The notebook steps:
1. Geometry, candidate pairs and exact contacts.
2. Stiffness (only for receivers not yet computed).
3. The build (`scripts/java/Build.java`): `ruptures_all.bin`, and each rupture's probability, `ruptures_all_relp.bin` (and, empirical, its exposures, `ruptures_all_pexp.bin`). About 1.7 hours for the 75 km build (30.5 million ruptures) on 7 threads.
4. The thinning (`scripts/cost_cut.py`; `MAX_DROP_COST`): `ruptures.bin`, the final set. About a minute. With `MAX_DROP_COST` `None`, the Jaccard thinning (`scripts/thinning.py`) instead: `ruptures_jaccard.bin`, about an hour.
5. With `MAX_DROP_COST` `None` only: the sampling (`scripts/sampling.py`; `SAMPLE_RUNS`), `ruptures.bin`. About a minute.
6. The rupture list and summaries, including ruptures per magnitude against the NZSHM22 387k set (`scripts/plot_mfd.py`) and per km of total jump (`scripts/plot_jump_hist.py`).
7. The rupture set as OpenSHA files: `rupture_set.zip`, also unzipped (`rupture_set/`), laid out as an NZSHM22 rupture-set folder. Such a folder is the Gibbs sampler's `DATA_DIR`. After a sampling, the Jaccard thinning's set too (`rupture_set_jaccard/`).
8. Optionally, OpenSHA's rupture-set report on the final set (`MAKE_REPORT`), compared with the NZSHM22 387k set (`REPORT_COMPARE`).
9. The checkup (`scripts/checks/checkup.py`): every rupture's shape, the rules re-derived independently of Build at every switch of a sample, and the thinning (`checkup_report.txt`). About 3 minutes at 75 km on 7 processes.

Requirements:
- the NZSHM22 OpenSHA jar (`JAR`) and a Java JDK (20 used here);
- Python with numpy, numba, pandas and matplotlib (and nbclient to run the notebook from a script);
- memory: Build runs with `-Xmx16g`; `ruptures_all.bin` takes about 100 bytes per rupture (3.1 GB at 75 km), and the thinning by cost about 270 bytes per rupture (7.6 GB at its peak), so on a 24 GB machine a build of more than about 80 million ruptures will not thin;
- disk: the run folder is about 4.7 GB for the 75 km build.

**Caches.** Steps 1 and 2 are cached in labeled folders in `WORK_DIR/caches/`, each named after what shapes it (`scripts/caches.py`):
- `geometry_fs-<fault sections>_near<km>_code-<code>`;
- `stiffness_fs-<fault sections>_r<source radius, km>_code-<code>`.

`<fault sections>` and `<code>` are hashes of the fault-sections file and of the code that makes the cache (comments aside). Any change to them gives a new folder, so the knobs can change without redoing the caches, and a stale cache is never read. Each folder's `cache.json` says what made it, and each run's `settings.json` names the two caches it used.

**Outputs.** Each run writes into a new folder in `WORK_DIR`, named after its knobs and start time (e.g. `j75wn_c0_t135_k90_m2_e150_bestpair_pe_dc1e-05_1797...`: the budget; `wn`, no width rule; `c0`, the stress test's threshold; the turn and Kagan limits, `MIN_PER_FAULT`, `MAPPING_TOL_KM` in metres, the connection; `pe`, the empirical P; `dc1e-05`, `MAX_DROP_COST`, or `ts200` for the sampling). It contains:
- `settings.json` (knobs, fixed rules, run settings, git commit; `rethinned` when the steps after the build were rerun on it) and `build.log`. The build log also counts the switch options the Kagan and turn limits reject, at setup and in the walk; these are switches, not ruptures: each rejection stops every rupture that would grow through it;
- `ruptures_all.bin`, the build's set, each rupture's subsections in order of travel (per rupture: its length, then its subsections; big-endian int16);
- `ruptures_all_relp.bin`, each rupture's probability P (big-endian double, in the order of `ruptures_all.bin`; bestpair only);
- with the empirical P: `prob_posterior.csv` (the length scales' posterior Build read: param, lambda, weight) and `ruptures_all_pexp.bin` (per rupture, its best path's exposures X_SS km, X_DS km, X_BEND deg, X_GAP km: four big-endian doubles); with the conserved P: `section_areas.csv`, `prob_nodes.csv` and `ruptures_all_pnodes.bin`;
- from the thinning: `ruptures.bin` (the final set, in the format and order of `ruptures_all.bin`) and `ruptures.csv`; `thinning.npz` (`kept`: the kept rows of `ruptures_all.bin`; `method` 'greedy_cost', `cut` (x), `source`, `cell_m`, `P_sum`, `P_kept`, `n_low` (with P ≤ x); `order`, each rupture's place in the order among those with P > x (−1 for the rest); `pruned`, the rows with P > x left out, with each one's `stand_in` (a kept rupture before it within its edge, the first found) and `J` to it); `scalars_all.npz` (per rupture of `ruptures_all.bin`: total jump `R_m` in metres, `M`, on-fault length, faults); `thinning.log`. With `MAX_DROP_COST` `None` instead: `ruptures_jaccard.bin` and `.csv`, `thinning.npz` with `method` 'jaccard' (`kept`; `pruned`, `stand_in` and `J` per pruned rupture; `order`), `sampling.npz` (`kept`, `pi`, `u`, `weight`, `runs`, `seed`) and `sampling.log`;
- `counts.png`, `mfd.png` (ruptures per magnitude: the build's set, the final set, and the NZSHM22 387k set), `jump_hist.png` (ruptures per 1 km of total jump, before and after the thinning, and the fraction kept) and `examples.png`;
- `rupture_set.zip` and `rupture_set/`, with `export.log`;
- with `MAKE_REPORT`: `report.log` and `report/` (open `report/index.html`), and for a set of more than `REPORT_MAX_RUPTURES` `rupture_set_sample.zip` and `scalars.log`;
- `checkup_report.txt` and `checkup.json`.

## Code and checks

- **Code.**
  - Java sources in `scripts/java/` (compiled to `scripts/classes/`), run against the NZSHM22 OpenSHA jar.
  - Python helpers in `scripts/` (`exact_geometry.py`, `kagan_pairs.py`, `section_areas.py`, `cost_cut.py`, `thinning.py`, `sampling.py`, `plot_thresholds.py` (by hand), `plot_mfd.py`, `plot_jump_hist.py`, `plot_examples.py`), and the probability's calibration in `scripts/calibration/`.
  - Build's arguments 20-24 are placeholders (`distance 0 0 none coulomb`) for the stress-based jump limit removed on 2026-12-14.
  - Speed-ups in `Build.java` (2026-12-10), exact and on by default (each can be switched off with a `-D` flag for comparison): `cachesums` (each landing's source sums kept and extended one subsection at a time, in the same order of addition); `fastsign`, `lazybest` and `fastmedian` for `'cff'`; and `fastc01` for `'cff_01'`.
- **Checks** in `scripts/checks/`; `CHECKS.md` says what each does and when to run it:
  - the checkup, after every build;
  - the differential tests against an independent reference builder in plain Python;
  - mutation tests, which check that a deliberately broken Build fails a differential case;
  - an audit of the approximations (far sources) and of consistency;
  - `the_works.py`, which runs them all.

## Against published observations

Not yet redone for the cost-cut set (the comparison of 2026-12-11, for the retired jump-weight set, is in the git history). A rupture set lists what is possible, not how often it happens: its ruptures are not event frequencies until an inversion assigns rates. What the set is to be compared against:
- **Jumps.** Biasi and Wesnousky (2016) found strike-slip ruptures crossing steps of at most ~5 km, with none crossing 6 km; dip-slip ruptures crossed up to ~12 km. NZSHM22's single-jump limit is 15 km, and Milner et al.'s (2022) cumulative jump filter about 21 km.
- **Turns at switches.** Biasi and Wesnousky (2017): 95% of strike-slip ruptures' largest interior bends are below 28°, and dip-slip bends reach ~50°. Rodriguez Padilla et al. (2024): the largest breached bends are 47° (single) and 42° (double). So the 135° limit is a backstop, and between 28° and 90° the stress test and P decide. Kaikōura 2016 had such connections (77° between Hundalee and Jordan in this fault model, whose closest subsections are 15.3 km apart).
- **Curvature.** Biasi and Wesnousky (2017): the sum of absolute bends divided by the rupture's length, median 0.5°/km and 95th percentile 1.5°/km for strike-slip ruptures, 1.6 and 5.6°/km for those with dip-slip faults. They measured bends between the longest straight sections that fit a rupture; bends between 5-7 km subsections add small misalignments, so values measured on this set will lean high.
- **Mechanisms.** Biasi and Wesnousky (2017) found only 2 of 42 strike-slip ruptures continuing onto reverse faults; Kaikōura and Darfield did.
- **Rates.** Simulated catalogues show little link between Coulomb compatibility and the rate at which ruptures pass through a jump, once jump distance is accounted for (Milner and Field, 2024). NSHM23 therefore limits rates through jumps in the inversion, with F = e^(−d/3 km) (Shaw and Dieterich, 2007), rather than removing more ruptures from the set. Here P chooses which ruptures are kept but sets no rate.

## References

- Biasi, G. P., and S. G. Wesnousky (2016). Steps and gaps in ground ruptures: empirical bounds on rupture propagation. *BSSA* 106(3).
- Biasi, G. P., and S. G. Wesnousky (2017). Bends and ends of surface ruptures. *BSSA* 107(6).
- Biasi, G. P., and S. G. Wesnousky (2021). Rupture passing probabilities at fault bends and steps, with application to rupture length probabilities for earthquake early warning. *BSSA* 111(4).
- Dupačová, J., N. Gröwe-Kuska, and W. Römisch (2003). Scenario reduction in stochastic programming: an approach using probability metrics. *Mathematical Programming* 95(3).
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

## Appendix: the empirical probability in figures

Drawn by `python scripts/calibration/plot_p_geometry.py figures` from the posteriors in `scripts/calibration/empirical_posterior.py` (2026-12-17). Re-run it when the data or the model change.

**What each geometry is charged, and from which data.** Nine situations in map view. Each shows the step's q, its mean P over the posteriors with the 90% range, the length scale it uses and the data behind that length scale. The distances and angles are examples.

![Map-view sketches of nine fault geometries (gap, step-over, offset jump, bend, junction, dip-slip step, oblique fault, change of mechanism, a whole rupture), each with its passing probability and the data it comes from](figures/p_geometry.png)

**Each length scale's curve.** The top row and bottom left show the passing probability q against distance or turn. The line is the mean over the posterior and the shading its 90% band. The ticks are the features fitted: passed above, stopped below, one row per data set. Where a posterior is a 50/50 mix, its two halves are dashed and dotted. The other two panels show the mean P on a log scale for long jumps (to the 70 km budget) and for many bends (to 480°).

![The passing curves for strike-slip steps, strike-slip gaps, dip-slip steps and bends, each with its 90% band and the features it was fitted to, and the long tails on a log scale](figures/p_curves.png)
