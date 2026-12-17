# Thinning schemes that use P

A list of candidate thinning schemes (2026-12-17). Each one uses Build's per-rupture probability P, has at most one free parameter besides the size of the result, and is unbiased in a sense stated for it. None is implemented except the current one (C1). The numbers come from the 70 km empirical-P build `j70wn_c0_t135_k90_m2_e150_bestpair_pe_ts200_1797475250`.

## Notation

- The build's set has N ruptures i, each with P_i in (0, 1]: the posterior mean of its best path's P (`ruptures_all_relp.bin`).
- The kept set is S. Rupture i is kept with chance π_i = Pr(i ∈ S).
- A total over the build is T = Σ_i f_i, for any per-rupture quantity f: P, P in a magnitude bin, P on a fault, a count in a jump bracket.
- The Horvitz–Thompson estimate of T from the kept set is T̂ = Σ_{i ∈ S} f_i / π_i. Its expectation is T whenever every π_i > 0. The weight 1/π_i is what `sampling.npz` stores as `weight`.

P is a relative plausibility: the product of a path's passing probabilities, with no stopping term. It is not a normalised probability of occurrence. Below, "a draw from the model" means a draw weighted by P.

## What "unbiased" can mean

1. **Design-unbiased.** Each rupture is kept with a known chance π_i > 0 and carries weight 1/π_i, so every total over the build is estimated without bias. Schemes A1–A6, B1 and C2 are of this kind.
2. **Mass-conserving.** The selection is deterministic, but each dropped rupture's P is handed to a kept one, so the totals are exact. Where the P goes is set by a rule, not estimated. B2 and step 1 of C1 are of this kind.
3. **The unit counted.** The enumeration builds some connections in many nearly identical variants. A scheme that is unbiased over ruptures gives such a connection one chance per variant. Being unbiased over families of near-copies needs a definition of a family: either an edge (the Jaccard 0.794, section C) or a definition without one (section B).

Every scheme needs one parameter to set its size (K, P*, n or k). "At most one free parameter" therefore means that nothing else is tuned.

## The 70 km build, for scale

- N = 19,121,940 ruptures, with ΣP = 5,437.7.
- P mass by magnitude: M5–6 377, M6–7 2,940, M7–8 2,091, M8–9 30.
- The current scheme (C1): the jump-to-length filter leaves 19,061,066 ruptures, the Jaccard step keeps 444,857, and the sampling step keeps 19,146 (19,194 expected).

## A. P and a size parameter only

**A1. The union of K runs of the model.** This is the current step 6, applied there to the Jaccard representatives.
- π_i = 1 − (1 − P_i)^K. Parameter K (200 now).
- Design-unbiased.
- On the whole build, with no Jaccard step, K = 200 would keep about 73,400 ruptures (versus 19,146 now): near-copies of probable ruptures each get their own chance.
- Run on the 70 km build (2026-12-17; after the jump-to-length filter, no Jaccard step, the same draws as step 6, so step 6's set at each K is a subset): K = 10, 50, 200, 1,000 and 5,000 keep 17,342, 36,696, 70,515, 152,287 and 324,482 ruptures (step 6: 7,966, 12,654, 19,146, 32,055, 53,595). They come from 10,604, 17,863, 28,763, 49,763 and 81,807 Jaccard families, up to 41, 89, 150, 313 and 456 from one family. Median total jump 2.2, 7.8, 13.9, 23.5 and 33.6 km; M ≥ 8: 207, 796, 2,225, 6,338 and 18,179. At a similar size (A1 at K = 10, 17,342; step 6 at K = 200, 19,146), A1 keeps fewer distinct ruptures (10,604 families) with shorter jumps (median 2.2 km against 9.7 km).

**A2. A threshold with a random tail** (Poisson sampling in proportion to P).
- π_i = min(1, P_i / P*). Everything with P ≥ P* is kept; everything below is kept in proportion to P. Parameter P*, or the expected size n, which sets it through Σ_i min(1, P_i / P*) = n.
- Design-unbiased. A plain cutoff P ≥ P* is this scheme without the tail, and is biased (see the end of this list).
- For K P_i ≪ 1 it is A1 with P* = 1/K.
- On the 70 km build at the current size (n = 19,146): P* = 0.105. 9,982 ruptures are kept surely, and about 9,164 come from the tail.

**A3. Fixed-size sampling in proportion to P.**
- π_i = min(1, c P_i), with c set so that Σ_i π_i = n (ruptures with π_i = 1 are taken first). Parameter n.
- Exactly n ruptures are kept, drawn either:
  - by systematic sampling: one uniform draw u, then the ruptures where the running sum of π crosses u, u + 1, u + 2, …;
  - or by Pareto sampling: keep the n smallest of [U_i / (1 − U_i)] / [π_i / (1 − π_i)].
- Design-unbiased (Pareto: to a close approximation). Less variable than A1 or A2, because the size is fixed.
- Sorting the build by fault and magnitude before a systematic draw spreads the sample across both, with no extra parameter.

**A4. Stratified by fault section.**
- Strata h partition the build, for example by the fault section holding the largest share of the rupture's area.
- Each stratum gets n_h = n Σ_{i ∈ h} P_i / ΣP ruptures (rounded, at least 1), drawn as in A3. Parameter n.
- Design-unbiased. No fault section's ruptures are all left out by chance.
- The choice of strata is a structural decision, not a tuned number.

**A5. n draws with replacement, in proportion to P.**
- Each draw picks rupture i with p_i = P_i / ΣP. Duplicates merge, carrying their counts. Parameter n.
- π_i = 1 − (1 − p_i)^n, which is A1 with P normalised to a distribution.
- Unbiased for the P-normalised distribution (the Hansen–Hurwitz estimate T̂ = (1/n) Σ_draws f_i / p_i).
- The kept set is a catalogue of n events whose relative rates are P.

**A6. Correlated "worlds."**
- In world k (k = 1 … K):
  - draw the length scales λ^(k) once from their posteriors;
  - open each step of the walk (a subsection boundary or a switch, in a direction of travel) with its q(λ^(k));
  - S_k is every rupture whose best path's steps are all open.
- S = ∪_k S_k. Parameter K.
- Pr(i ∈ S_k) = E_λ[Π q] = P_i, so π_i = 1 − (1 − P_i)^K, as in A1. Design-unbiased.
- Unlike A1, each world's set is consistent: a kept rupture's sub-ruptures along its path are kept too, and ruptures sharing a step pass or fail it together. The uncertainty in the length scales is shared within a world instead of averaged per rupture.
- Cost: each step's q must be recomputed from `ruptures_all.bin` and the geometry cache, or the walk run again.

## B. Families of near-copies without the Jaccard edge

**B1. One rupture per combination of fault sections.**
- Family F = the ruptures with the same set of fault sections.
- One representative per family, drawn with chance P_i / P_F, where P_F = Σ_{j ∈ F} P_j. The families are then sampled as in A1–A4, with a family score (its largest P, as now, or P_F).
- π_i = π_F P_i / P_F, so the scheme is design-unbiased. Drawing the representative as the family's most probable member would instead be conservative, leaning toward the top.
- The family definition has no parameter. Its weakness: a family mixes very different sizes. A rupture on part of a fault and one on the whole fault are in the same family, so M7 and M8 variants merge.

**B2. P-weighted k-medoids with Jaccard similarity** (facility location).
- Choose S, with |S| = k, to maximise Σ_i P_i max_{s ∈ S} J(i, s), where J is the area-weighted Jaccard similarity. Parameter k.
- Each rupture is assigned to the kept rupture it most resembles, which carries weight W_s = Σ_{i → s} P_i.
- Mass-conserving, and J is used as a continuous measure, with no edge.
- The objective is monotone and submodular, so a greedy choice is within a factor 1 − 1/e of the best set.
- Cost: similarities between overlapping ruptures. At 19 million ruptures this needs blocks (as the Jaccard step uses) or a stochastic greedy.

**B3. A k-DPP (determinantal point process).**
- L = diag(√P) J diag(√P), with J the area-weighted Jaccard similarity matrix. This is the min–max kernel, which is positive semi-definite, so it needs no edge or bandwidth.
- Pr(S) ∝ det(L_S) for |S| = k. Parameter k.
- The kept set is both probable and diverse. Each rupture's chance of being kept follows from the kernel, so design weights exist.
- The heaviest option: at this size it needs approximate sampling (MCMC or a coreset).

## C. With the Jaccard edge (0.794, the half parameter)

**C1. The current scheme.**
- Step 5: a greedy Jaccard thinning in decreasing P (ties by total-jump cell). A rupture is dropped when a kept one has J > 10^−0.1 = 0.794 with it, so their magnitudes are within 0.1.
- Step 6: A1 with K = 200 on the 444,857 representatives, each with its own P.
- Step 5 is mass-conserving for families (its P is conserved to the stand-ins). Step 6 is design-unbiased over representatives.

**C2. The same edge, with representatives drawn at random.**
- Either draw each family's representative with chance P_i / P_F, instead of keeping its most probable member.
- Or run the greedy in order of the keys −ln U_i / P_i (an exponential race), instead of decreasing P. Among mutual near-copies, rupture i is then first, and kept, with chance P_i / Σ_j P_j.
- Both remove the greedy's lean toward the highest-P member at no extra parameter.
- Exact inclusion chances under overlapping neighbourhoods have no closed form. They can be estimated from repeated runs, for design weights.

## Ruled out

A deterministic top-N, a plain cutoff P ≥ P*, and the count cut (retired 2026-12-16) give π_i = 0 to the tail. That leaves no unbiased estimate, and they keep the short, single-fault end of the build. On the 70 km build, P ≥ 1e-4 keeps 301,104 ruptures, with a median total jump of 31 km (62.6 km in the build), and 12,541 of the build's 12.8 million M8+ ruptures.

## What the Jaccard step does, seen from A2

At the current size (19,146), A2 on the whole build would keep a different mix from the current set. These are expected counts per bracket:

| Total jump (km) | 0 | 0–10 | 10–20 | 20–30 | 30–40 | 40–50 | 50–60 | 60–70 |
|---|---|---|---|---|---|---|---|---|
| Current set (C1) | 5,291 | 4,410 | 3,855 | 2,548 | 1,580 | 818 | 436 | 208 |
| A2, whole build | 7,790 | 6,864 | 2,631 | 864 | 453 | 278 | 163 | 102 |

| Magnitude | 5–6 | 6–7 | 7–8 | 8–9 |
|---|---|---|---|---|
| Current set (C1) | 507 | 5,698 | 12,891 | 50 |
| A2, whole build | 552 | 8,129 | 10,238 | 226 |

Without the Jaccard step, the high-P near-copies take most of a fixed size. These are mainly the many lengths of the same single-fault rupture: 7,790 of the build's 9,330 ruptures with no jump would be kept. Collapsing them frees room for multi-fault ruptures. So the edge is doing real work, and a replacement for it (B1–B3) has to do the same.

## A suggested order of trial

1. **A2 or A4 on the whole build against C1, at the same size.** This is cheap, and shows what the Jaccard step does in each fault section and magnitude bin.
2. **C2 (the exponential race).** A small change to step 5 that removes its lean toward the most probable member.
3. **B2.** The cleanest way to drop the 0.794 edge while keeping P mass, if dropping it is worth the cost.
