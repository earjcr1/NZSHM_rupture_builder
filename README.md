# Stress-and-turns: multifault rupture sets from stress and turns

This workflow builds a rupture set (every multifault rupture an earthquake rate model may use) from an OpenSHA fault model's subsections, in one pass. A rupture may continue from one fault to another where the stress change from the rupture so far favours slip on the next fault, and where its path does not turn too sharply. Hence the name: **stress** decides where ruptures connect, rupture by rupture, and **turns** bound their geometry. The output is an NZSHM22-style rupture-set folder, which the Gibbs sampler of rupture rates (`NZSHM_IFM_Gibbs`) reads as its `DATA_DIR`.

## Predecessors, and why this method

A fault-system inversion, as in UCERF3 (Field et al., 2014; Page et al., 2014) and the 2022 New Zealand National Seismic Hazard Model (NZSHM22; Gerstenberger et al., 2022, 2024), gives each rupture in a rupture set an annual rate. The rupture set comes first: it decides which multifault ruptures can have a rate at all.
- **UCERF3** (Milner et al., 2013) built its set with binary plausibility filters: jumps of at most 5 km, azimuth changes of at most 60° at a jump and 560° in total, a cumulative rake change of at most 180°, and a Coulomb filter at each jump. Faults connected only at their closest pair of subsections, fixed in advance.
- **Milner et al. (2022)**, whose rules NZSHM22 adopted, replaced the azimuth rules with Coulomb measures (a favourability ratio, a relative Coulomb probability against alternative branches, and the fraction of positive interactions), allowed jumps of up to 15 km, and capped the cumulative jump distance (about 21 km). Connections between faults are still chosen before ruptures are built, one per pair of faults.

Stress-and-turns differs in three ways:
- **No connection points fixed in advance.** At each switch, the crossing to each neighbouring fault is the one the stress favours most, given the rupture built so far. The same two faults may connect at different points in different ruptures.
- **One stress test, on the whole rupture so far.** The landing subsection must be loaded by the entire rupture up to the switch, not only by its nearest subsection. A second, shorter model, without the last subsection, removes jumps that only work right at the tip. The test pools every patch of the landing subsection and every friction value from 0 to 1, so no single friction coefficient has to be chosen.
- **Turns as geometry, mechanism as the Kagan angle.** Each switch is bounded by turn limits on the rupture's path and by the Kagan angle (the rotation between double couples) against every subsection so far. Azimuth sums are not used: they grow with mapping detail.

## The rules

These are the rules as of 2026-12-08. The knob names are those of the notebook (`rupture_builder.ipynb`).

- **Shape.** A rupture is a single strand (no forks), with at least `MIN_PER_FAULT` (2) subsections on each fault section (parent). It switches fault only at a jump or a junction, as defined in OpenSHA, and never returns to a fault it has left.
- **Mapping tolerance.** Two fault surfaces, or two subsection edges, closer than `MAPPING_TOL_KM` (150 m) are taken as continuous: the gap is mapping error. Distances are exact closest approaches between OpenSHA's subsection surfaces (`exact_geometry.py`), not OpenSHA's 1 km grid, which reads up to ~0.7 km long. The one tolerance serves both of the next two rules.
- **No indirect paths.** No two non-consecutive faults of a rupture may touch (closer than `MAPPING_TOL_KM`). A rupture may not leave a fault and later land on one touching it, when it could have continued directly.
- **Growth along a fault** is free: every end point is allowed.
- **Cumulative jump distance.** The sum of a rupture's jump distances is at most `TOTAL_JUMP_KM` (21 km, after Milner et al., 2022). A jump distance is OpenSHA's 3D distance between the departing and landing subsections' surfaces. There is no separate limit on a single jump: it can use the whole budget. A jump at a junction counts 0: there the departing subsection's leading edge is within `MAPPING_TOL_KM` of the landing subsection's trailing edge, so the gap is mapping noise.
- **Candidate landings at a fault switch.** Any subsection on another fault within the rupture's remaining jump budget, entered in either direction along its fault, if:
  - the jump path turns less than `MAX_TURN_DEG` (135°) from the pre-jump direction. The jump path runs from the last subsection's leading-edge midpoint to the landing subsection's trailing-edge midpoint, both at mid-depth. The pre-jump direction is the last subsection's along-strike vector, oriented in the direction of travel;
  - the jump path is within 90° of the post-jump direction (no pivot: the rupture does not land and then double back);
  - the post-jump direction turns less than `MAX_TURN_DEG` from the pre-jump direction. The post-jump direction is the landing subsection's along-strike vector, oriented the way the rupture continues.

  The two jump-path tests are skipped at a junction, where the path's direction is mapping noise. The post-jump direction test still applies.
- **Checked against the whole rupture so far.** The landing subsection's propagation direction must be within `MAX_TURN_DEG` of every subsection's so far, each in its own direction of travel. Its Kagan angle (from strike, dip and rake) must be within `MAX_KAGAN_DEG` (90°) of every subsection's so far.
- **The stress test at each switch** (`STRESS_TEST`). The source is 1 m of slip on every subsection of the rupture so far (model 1), and the same without the last subsection (model 2). The switch passes if the landing subsection's score is at least `DCFF_MIN_MPA` in **both** models. A switch right after a rupture's first subsection therefore fails, because model 2 has no source.
  - `'cff'` (the default): ΔCFF is computed on every 2 km patch of the landing subsection at every friction value from 0 to 1.0 (step 0.01). The score is the median over that pooled set (patches × friction). The median is weighted by friction: values up to `FRICTION_TAPER_FROM` (0.8) count fully, and above it their weight falls linearly to 0 at 1.0. An effective friction near 1.0 is implausible, but a hard cut at 0.8 would be arbitrary too.
  - `'shear_or_unclamping'` (2026-12-08): the score is the larger of two medians over the landing subsection's patches: the shear stress change in its rake, and its unclamping (the normal stress change, tension positive). Friction plays no part.
  - **The receiver** (`LANDING_RECEIVER`). `'subsection'` (the default): the landing subsection alone. `'minimum'` (2026-12-08): the landing fault's first `MIN_PER_FAULT` subsections in the direction of travel (fewer where the fault ends), their patches pooled into one median, as if one receiver. Those are the subsections the rupture must break on that fault anyway. A landing's score then depends on which way the rupture continues: `'bestpair'` ranks a landing by its better passing direction and keeps only the directions that pass. On the 387k model (`TOTAL_JUMP_KM` 21, cff with a 0 MPa threshold, `MAX_KAGAN_DEG` 90), `'minimum'` closes the gap at Alpine subsection 40 (from 0.06× to 0.9× its neighbours' ruptures). It also nearly doubles the set (266k → 490k), mostly in long ruptures: it favours end-to-end crossings at junctions, which cost nothing toward `TOTAL_JUMP_KM`.
- **One crossing per neighbouring fault, chosen by stress** (`CONNECTION = 'bestpair'`). On entering a fault, only one departure point and landing are kept for each neighbouring fault: those with the highest score, the lower of the two models' scores. Every departure point ahead whose jump fits the rupture's remaining jump budget is considered. Where faults connect therefore emerges from the stress, rupture by rupture. Alternatives for comparison: `'closest'`, `'beststress'` and `'all'`.

### Stiffness
As OpenSHA's rupture builder computes it, except for the cap:
- 2 km × 2 km patches filling each subsection surface (FILL_OVERLAP).
- Okada (1992) half-space with λ = μ = 30 GPa (Poisson's ratio 0.25).
- Each source slips in its own rake; shear is resolved in the receiver's rake; σ is positive in compression.
- Stored as raw sums: each receiving patch's shear and normal stress change from 1 m of slip on every patch of the source subsection. ΔCFF = Δτ − μ Δσ follows exactly at any friction (step 0.01).
- **No patch-pair cap** (since 2026-12-08). OpenSHA caps each patch-to-patch ΔCFF at ±1× the receiving patch's self-stiffness, at each friction value, to tame the singular stresses next to uniform-slip patch edges where surfaces meet. Here the scores are medians over patches, which a few near-field patch pairs barely move. On the 387k fault model, leaving the cap out changed no rupture under either stress test, at thresholds of 0 and 0.1 MPa, though it moved some scores by up to 0.25 MPa. Without it, the stored stresses are free of friction, which the shear-or-unclamping test needs.
- Only sources within `SOURCE_RADIUS_KM` (150 km, centroids) of the receiver are included. Sources beyond it move a score by at most ~0.007 MPa (`scripts/checks/audit.py`).

## Running it

Open `rupture_builder.ipynb`, set the knobs in its first code cell, and run all cells. The notebook steps:
1. Geometry, candidate pairs and exact contacts.
2. Stiffness (only for receivers not yet computed).
3. The build (`scripts/java/Build.java`).
4. The rupture list and summaries.
5. The rupture set as OpenSHA files: `rupture_set.zip`, also unzipped in `rupture_set/`, laid out as an NZSHM22 rupture-set folder. That folder is the Gibbs sampler's `DATA_DIR`.
6. Optionally, OpenSHA's rupture-set report (`MAKE_REPORT`), compared with the NZSHM22 387k set (`REPORT_COMPARE`).
7. The checkup (`scripts/checks/checkup.py`): every rupture's shape, and the rules re-derived independently of Build at every switch of a sample (`checkup_report.txt`).

Requirements:
- the NZSHM22 OpenSHA jar (`JAR`) and a Java JDK (20 used here);
- Python with numpy and matplotlib.

**Caches.** Steps 1 and 2 are cached in labeled folders in `WORK_DIR/caches/`, each named after what shapes it (`scripts/caches.py`):
- `geometry_fs-<fault sections>_near<km>_code-<code>`;
- `stiffness_fs-<fault sections>_r<SOURCE_RADIUS_KM>_code-<code>`.

`<fault sections>` and `<code>` are hashes of the fault-sections file and of the code that makes the cache (comments aside). Any change to them gives a new folder, so the knobs can change without redoing the caches, and a stale cache is never read. Each folder's `cache.json` says what made it, and each run's `settings.json` names the two caches it used.

**Outputs.** Each run writes into a new folder in `WORK_DIR`, named after its knobs and start time (e.g. `j21_c0_t135_k90_m2_e150_bestpair_1796636585`; `c` for the Coulomb test or `su` for shear-or-unclamping, followed by the threshold). It contains:
- `settings.json` (knobs, fixed rules, run settings, git commit) and `build.log`;
- `ruptures.bin` and `ruptures.csv` (each rupture's subsections in order of travel);
- `counts.png` and `examples.png`;
- `rupture_set.zip` and `rupture_set/`, with `export.log`;
- with `MAKE_REPORT`: `report.log` and `report/` (open `report/index.html`), and for a large set `rupture_set_sample.zip` and `scalars.log`;
- `checkup_report.txt`.

## Code and checks

- **Code.**
  - Java sources in `scripts/java/` (compiled to `scripts/classes/`), run against the NZSHM22 OpenSHA jar.
  - Python helpers in `scripts/` (`exact_geometry.py`, `kagan_pairs.py`, `plot_examples.py`).
  - Set aside (2026-12-08), not in the notebook: `Build.java` can replace the total jump distance with a floor on the
    product of stress-based jump probabilities, P = min(1, slip so far × stress kick / 3 MPa) per jump, a junction P = 1
    (Build's arguments 20-24: `stress`, P_MIN, the stress drop, a section-areas file from `scripts/section_areas.py`, and
    `coulomb` or `stress_test` for the score). Without those arguments Build applies the total jump distance as before.
    The differential and mutation tests cover it.
- **Checks** in `scripts/checks/`; `CHECKS.md` says what each does and when to run it:
  - the checkup, after every build;
  - the differential tests against an independent reference builder in plain Python;
  - mutation tests, which check that a deliberately broken Build fails a differential case;
  - determinism across thread counts;
  - an audit of the approximations (far sources) and of consistency;
  - `the_works.py`, which runs them all.

## Against published observations

On the benchmark set (265,688 ruptures, `TOTAL_JUMP_KM` 21, `DCFF_MIN_MPA` 0, `MAX_KAGAN_DEG` 90), compared with the published numbers (2026-12-08). A rupture set lists what is possible, not how often it happens: these are not event frequencies until an inversion assigns rates.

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
