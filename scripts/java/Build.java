// All-at-once rupture build (2026-12-07, the user's rules). A rupture is a single strand: contiguous runs of subsections
// on fault sections (parents), joined by fault switches. It starts at any subsection in either direction, grows freely
// along its fault, and at any subsection may switch to a candidate landing subsection j (with a continuation direction)
// on a fault it has not visited: within DIST km (15 by default) (OpenSHA 3D surface distance, near.csv); the jump path
// (leading edge midpoint -> landing trailing edge midpoint, mid-depth) less than MAXTURN from the pre-jump direction, and
// less than 90 deg from the post-jump direction (no pivot); both path tests skipped at a junction, where the leading and
// trailing edges (each top to bottom) come within TOL km of each other (exact, edge_gaps.csv; the path's direction is then
// mapping noise); post-jump direction less than MAXTURN from the pre-jump direction; and the Coulomb test: pooled median over receiver patches x friction 0..muMax (1.0 in the notebook; optionally tapered) of the dCFF
// from 1 m slip on every subsection so far > THR MPa (0.1 by default), and also without the last subsection (a jump right after a
// rupture's first subsection therefore fails: option 1, the user's choice). At least 2 subsections.
// MINPER (2026-12-07, the user's choice, default 2): at least that many subsections in every fault cluster (all of a
// smaller fault): no switch, and no rupture recorded, until the current cluster has it.
// CONNECTION 'closest' (2026-12-07, the user's choice; the notebook's default is now 'bestpair'): one connection per pair of faults and direction of
// travel on the departing fault: the closest subsection pair (OpenSHA 3D distance) that passes the turn tests, exact ties
// all kept; the Coulomb test still applies to it in each rupture's context. CONNECTION 'all': every passing landing.
// CONNECTION 'bestpair' (option 1, 2026-12-07, the user's choice): on entering a fault, per neighbouring fault, only the departure
// point and landing with the highest min(model 1, model 2) pooled median over every departure point ahead (>= THR).
// MAXKAGAN (2026-12-07, the user's choice 90): a switch only between subsections whose double couples differ by at most
// this Kagan angle (kagan.csv; within a fault the angle is 0, one mechanism per fault section).
// NOINDIRECT (2026-12-07, the user's request): no two non-consecutive faults of a rupture may touch (exact surface distance <= TOL,
// contacts.csv): a rupture may not leave a fault and later land on one touching it, when it could have continued directly.
// TOL (2026-12-07, the user's choice 0.15 km): one mapping tolerance for both the junction test and NOINDIRECT: closer than this,
// two surfaces or edges are taken as continuous (exact distances from exact_geometry.py, not OpenSHA's 1 km grid).
// CONNECTION 'beststress' (option 4): at each jump, per landing fault, only the subsection with the highest min(model 1,
// model 2) pooled median, if >= THR (both continuation directions that pass the turn tests); departures from any subsection.
// RULE (2026-12-08, the user's request; arg 19): 'cff' (default) the Coulomb test above; 'shear_or_unclamping': each model
// passes if the median over the landing subsection's patches of the shear stress change (in its rake) OR the median of the
// unclamping (the normal stress change, tension positive) is > THR MPa (thrMPa, the threshold under either test); a switch needs both
// models to pass, as before. Friction plays no part. A model's score is max(median shear, median unclamping), and
// 'bestpair' and 'beststress' rank by it, as they rank by the pooled median under 'cff'.
// RULE 'cff_01' (2026-12-10, the user's request): dCFF at the most favourable friction of the sweep (0..FRICTION_MAX,
// step 0.01: 0..1), the same friction for both models. Per friction, the median over the landing's patches of dCFF =
// tau - mu sigma (raw, MPa), per model; the score is the highest over the frictions of min(model 1, model 2), >= THR
// passes. No taper (an existence test over friction, not a typical value). At mu 0 a positive median shear change passes
// however strongly the landing is clamped; at mu 1 unclamping must at least offset a negative shear change. One friction
// for both models: a landing that passes on shear alone with the last subsection and only through unclamping without it
// (or the reverse) fails. Where 'cff' asks whether the landing is loaded at a typical friction (the median over patches
// x frictions pooled), 'cff_01' asks whether it is at some friction.
// RULE 'cff_01_C' (2026-12-11, the user's request): 'cff_01' with each model's sources slipping by that model's average
// slip instead of 1 m, so that THR is a stress in MPa from a slip of the right size: model 1 (every subsection so far,
// area A1) slips D1, model 2 (without the last subsection, A2) D2, from the export's scaling M = log10 A + 4.2 (A in km2,
// C = 4.2), M0 = 10^(1.5 M + 9.05) N m, mu 3e10 Pa: D = M0 / (mu A) = 10^15.35 / 3e16 x sqrt(A) = 0.0746 sqrt(A) m
// (KSLIP; 1 m at A = 180 km2, 2.4 m at 1000, 7.5 m at 10,000). Both models' summed (tau, sigma) are multiplied by their
// D before the medians; the rest is cff_01's. At THR 0 the same landings pass as under cff_01 (D > 0), but 'bestpair' and
// 'beststress' rank by the scaled score (a later departure, more slip). The areas: arg 23 (an areas file, also under
// 'distance'). Not with JUMP_LIMIT 'stress' (its D would apply twice).
// JUMP_LIMIT (2026-12-08, the user's request; args 20-24): 'distance' (default) the total jump distance above; 'stress':
// instead, the product over a rupture's switches of P = min(1, D x c / SDROP) >= P_MIN, where c is the lower of the two
// models' scores (PSCORE 'coulomb': the pooled dCFF median with the taper, under either test; 'stress_test': the run's own
// test score), D the rupture's average slip so far (its area so far A, km2, from a section-areas file: M = log10 A + 4.2,
// D = 10^(1.5 M + 9.05) / (3e10 A 1e6), the export's scaling), SDROP a typical stress drop (3 MPa); a switch at a junction
// has P = 1. Kept as sum log10 P >= log10 P_MIN. The single-jump reach (DIST) still applies.
// LANDING_RECEIVER (2026-12-08, the user's request; arg 25): 'subsection' (default) the stress test's receiver is the
// landing subsection alone; 'minimum': the first MINPER subsections of the landing fault in the direction of travel
// (fewer where the fault, or the subset, ends first), their patches pooled into one median, as if one receiver. A landing's
// score then depends on its continuation direction: 'bestpair' and 'beststress' rank a landing by the higher of its
// directions' scores (those that pass) and keep only the directions that pass; a jump test still counts once per landing.
// WIDTH_RULE (2026-12-11, the user's request; arg 26: a widths file, id,width_km,length_km, or 'none'; arg 27: the mode).
// Down-dip widths (LowDepth - UpDepth) / sin(dip) and trace lengths as section_areas.py computes them. Not with JUMP_LIMIT
// 'stress'. 'total' (default; no free parameter): after the walk, in the best-path pass, a rupture (a set of subsections)
// is removed when its smallest total jump distance exceeds its own length-weighted mean width, sum(L W) / sum(L) over its
// subsections (in increasing id order). Not checked during the walk, so the set need not be prefix-closed; the walk's
// budget is capped at the widest subsection of the subset, past which no rupture can pass (exact: the set is unchanged).
// 'single': a jump that adds distance (not at a junction) may be no longer than the down-dip width of the subsection it
// departs from, checked where the jump budget is (under selectall, on the crossing chosen); totalJumpKm bounds the total.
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
  static boolean SLIPC = false; static final double KSLIP = 0.07462403795227798;   // RULE 'cff_01_C': RULE 2 with slip D = KSLIP sqrt(A km2) m
  static int[] WT = null; static long WSUM;   // friction taper: integer weight of each friction value m (hundredths), and their sum; null: no taper
  static final ThreadLocal<int[]> WBUF = ThreadLocal.withInitial(() -> new int[400*101]);
  static boolean PLIMIT = false; static double LMIN = 0, SDROP = 3.0; static boolean PSCORE_TEST = false; static double[] AREA;   // JUMP_LIMIT 'stress'
  static boolean LANDMIN = false;   // LANDING_RECEIVER 'minimum'
  static final boolean SELECTALL = Boolean.getBoolean("selectall");
  // speed-up (2026-12-09), on by default and exact (the same decisions and scores): -Dfastsign=false to switch off
  static final boolean FASTSIGN = !"false".equals(System.getProperty("fastsign"));
  // speed-up (2026-12-09), on by default and exact: bestpair/beststress compute a passing landing's full score only when it
  // beats the best so far for its landing fault (decided by aboveTest); -Dlazybest=false to switch off
  static final boolean LAZYBEST = !"false".equals(System.getProperty("lazybest"));
  // speed-up (2026-12-09), on by default and exact: the pooled median (RULE 0) without building the pool (fmedian);
  // -Dfastmedian=false to switch off
  static final boolean FASTMEDIAN = !"false".equals(System.getProperty("fastmedian"));
  // speed-up (2026-12-10), on by default and exact: cff_01 (RULE 2) from counts per friction (testFast, exceedsFast; with
  // LAZYBEST, a passing landing's full score only when it beats the best so far); -Dfastc01=false to switch off
  static final boolean FASTC01 = !"false".equals(System.getProperty("fastc01"));
  // speed-up (2026-12-10), on by default and exact: each receiver's source sums kept and extended (Walker.recvSums);
  // -Dcachesums=false to switch off
  static final boolean CACHESUMS = !"false".equals(System.getProperty("cachesums"));
  static long[] WPRE;   // WPRE[k]: the friction weights of values 0..k-1 (1 each without a taper)   // experimental (2026-12-08): bestpair/beststress choose among every candidate, then the budget prunes
  static int[][][] RUN; static boolean[][] RUNOK; static int RECV_MAX = 1;   // RUN[j][e]: the receivers scored for a landing on j continuing in direction e (one shared array when just j); RUNOK: all have stiffness
  static double[] WIDM, LENW;   // WIDTH_RULE: each subsection's down-dip width, metres (null: off), and trace length, km
  static long nWDrop = 0;       // WIDTH_RULE 'total': ruptures removed in the best-path pass
  static boolean WIDSINGLE = false;   // WIDTH_RULE 'single': each jump within the width (default 'total': the total so far)
  static long CUMJUMP_M = Long.MAX_VALUE;   // the most a rupture may jump in total, metres (the sum of its jumps' near.csv distances); no limit by default
  static int[][][] candM;           // candM[s][d][q/3]: the jump distance (near.csv, metres) of cand[s][d]'s entry q; 0 at a junction
  static double[][] U;                 // unit forward (increasing index) travel vector of each subsection
  static int[] tpar; static boolean[][] TOUCH;   // tpar: each subsection's fault section, 0..; TOUCH: the touching set as a table
  static int[] pidx; static float[][] KP;   // fault section index; Kagan angle between fault sections (one mechanism each)
  static int[][] srcPos;            // srcPos[j] -> sparse: for receiver j, arrays below
  static int[][] recSrc; static float[][][] recDat; static int[] recL;
  static int[][][] cand;            // cand[s][d] -> flattened (j, e, kind) triples; d: 0 = +1, 1 = -1; kind: 1 short path, 2 path tested
  static boolean[] inSubset;
  static AtomicLong nTests = new AtomicLong(), nPass = new AtomicLong(), nEmit = new AtomicLong(), nImproved = new AtomicLong();
  static long maxEmit; static long deadline;

  static double[] sub(double[] a, double[] b) { return new double[]{a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
  static double ang(double[] a, double[] b) { double na = Math.sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]), nb = Math.sqrt(b[0]*b[0]+b[1]*b[1]+b[2]*b[2]);
    double c = (a[0]*b[0]+a[1]*b[1]+a[2]*b[2])/(na*nb); return Math.toDegrees(Math.acos(Math.max(-1, Math.min(1, c)))); }
  static double norm(double[] a) { return Math.sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]); }
  static double[] travel(int s, int d) { double[] v = sub(Ex[s], Sx[s]); if (d==1) { v[0]=-v[0]; v[1]=-v[1]; v[2]=-v[2]; } return v; }
  static double[] lead(int s, int d) { return d==0 ? Ex[s] : Sx[s]; }
  static double[] trail(int s, int d) { return d==0 ? Sx[s] : Ex[s]; }

  public static void main(String[] a) throws Exception {
    // args: dir subset|all maxRuptures threads minutes out.bin|none muMax distKm thrMPa maxTurnDeg [closest|all|beststress|bestpair] [minPerFault] [maxKaganDeg] [global 1|0] [noindirect 1|0] [tolKm] [stiffDir] [totalJumpKm] [taperFrom] [cff|shear_or_unclamping|cff_01|cff_01_C] [distance|stress P_MIN SDROP areas.csv coulomb|stress_test] [subsection|minimum] [widths.csv|none] [total|single]
    // (with 'distance', args 21-24 are placeholders, e.g. 0 0 none coulomb, when arg 25 is given)
    // taperFrom: the friction from which each value's weight in the pooled median falls linearly to 0 at muMax (0 or absent: no taper)
    // distKm: the farthest single jump (candidate landings); totalJumpKm: the most a rupture may jump in total (0 or absent: no limit)
    // dir: the geometry cache (geom2, near, contacts, edge_gaps, kagan, mech); stiffDir: the stiffness cache (stiff_*.bin; default dir)
    String dir = a[0]; String subsetFile = a[1]; maxEmit = Long.parseLong(a[2]); int nth = Integer.parseInt(a[3]);
    deadline = System.currentTimeMillis() + (long)(Double.parseDouble(a[4])*60000); String outFile = a[5];
    // strictly above the threshold passes (2026-12-11): THR = nextUp(THR_IN), so v >= THR is exactly v > THR_IN, in every test
    DIST = Double.parseDouble(a[7]); THR_IN = Double.parseDouble(a[8]); THR = Math.nextUp(THR_IN); MAXTURN = Double.parseDouble(a[9]);
    if (a.length > 10) CONNECTION = a[10]; if (a.length > 11) MINPER = Integer.parseInt(a[11]); if (a.length > 12) MAXKAGAN = Double.parseDouble(a[12]); if (a.length > 13) GLOBAL = !a[13].equals("0"); if (a.length > 14) NOINDIRECT = !a[14].equals("0"); if (a.length > 15) TOL = Double.parseDouble(a[15]); String stiffDir = a.length > 16 ? a[16] : dir; if (a.length > 17 && Double.parseDouble(a[17]) > 0) CUMJUMP_M = Math.round(Double.parseDouble(a[17])*1000);
    if (a.length > 20 && a[20].equals("stress")) { PLIMIT = true; CUMJUMP_M = Long.MAX_VALUE;
      double pmin = Double.parseDouble(a[21]); if (!(pmin > 0 && pmin <= 1)) throw new IllegalArgumentException("P_MIN must be in (0, 1]: "+a[21]);
      LMIN = Math.log10(pmin); SDROP = Double.parseDouble(a[22]);
      AREA = readAreas(a[23]);
      if (a.length > 24) { if (a[24].equals("stress_test")) PSCORE_TEST = true; else if (!a[24].equals("coulomb")) throw new IllegalArgumentException("P score must be coulomb or stress_test: "+a[24]); } }
    else if (a.length > 20 && !a[20].equals("distance")) throw new IllegalArgumentException("jump limit must be distance or stress: "+a[20]);
    else if (a.length > 23 && !a[23].equals("none")) AREA = readAreas(a[23]);   // (under 'distance': for 'cff_01_C')
    if (a.length > 25) { if (a[25].equals("minimum")) LANDMIN = true; else if (!a[25].equals("subsection"))
      throw new IllegalArgumentException("landing receiver must be subsection or minimum: "+a[25]); }
    if (a.length > 26 && !a[26].equals("none")) { if (PLIMIT) throw new IllegalArgumentException("the width rule works with the distance jump limit only");
      WIDM = readColumn(a[26], "widths", 1); for (int i=0;i<WIDM.length;i++) WIDM[i] *= 1000; LENW = readColumn(a[26], "widths", 2);
      if (a.length > 27) { if (a[27].equals("single")) WIDSINGLE = true; else if (!a[27].equals("total")) throw new IllegalArgumentException("width rule must be total or single: "+a[27]); } }
    System.out.println("connection: "+CONNECTION+"; at least "+MINPER+" subsections per fault (or all of a smaller fault); Kagan angle at a switch <= "+MAXKAGAN+(GLOBAL ? "; direction and Kagan checked against every subsection so far" : "")+(NOINDIRECT ? "; no indirect paths (non-consecutive faults may not touch)" : "")+"; mapping tolerance "+TOL+" km (junctions, touching)"
        +(SELECTALL ? "; selectall: bestpair and beststress choose each fault's landing among all candidates, the jump budget then applied" : ""));
    System.out.println("single jump <= "+DIST+" km"+(CUMJUMP_M < Long.MAX_VALUE ? "; total jump distance <= "+(CUMJUMP_M/1000.0)+" km (a junction jump counts 0)" : "; no total jump limit"));
    if (WIDM != null) System.out.println(WIDSINGLE ? "width rule (single): a jump may be no longer than the departure subsection's down-dip width"
        : "width rule (total): a rupture is removed when its total jump distance exceeds its length-weighted mean down-dip width");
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
      else if (a[19].equals("cff_01_C")) { RULE = 2; SLIPC = true; }
      else if (!a[19].equals("cff")) throw new IllegalArgumentException("rule must be cff, shear_or_unclamping, cff_01 or cff_01_C: "+a[19]); }
    if (SLIPC && AREA == null) throw new IllegalArgumentException("cff_01_C needs the section areas (arg 23)");
    if (SLIPC && PLIMIT) throw new IllegalArgumentException("cff_01_C with JUMP_LIMIT 'stress' is not supported (the slip would apply twice)");
    if (PLIMIT) {
      System.out.println("jump limit: product of P = min(1, slip so far x "+(PSCORE_TEST && RULE == 1 ? "stress-test score" : "Coulomb score")+" / "+SDROP+" MPa) >= "+Math.pow(10, LMIN)+" (log10 "+LMIN+"; a junction P = 1)"); }
    if (RULE == 1) {
      System.out.println("stress test: median shear change or median unclamping > "+THR_IN+" MPa over the landing subsection's patches, in both models (friction not used)"); }
    else if (RULE == 2 && SLIPC) {
      System.out.println("stress test: cff_01_C: at some friction 0.."+((NMU-1)/100.0)+" (step 0.01), the same in both models, the median dCFF over the landing subsection's patches > "+THR_IN+" MPa (no taper), each model's sources slipping by its average slip D = "+KSLIP+" sqrt(A km2) m (M = log10 A + 4.2, M0 = 10^(1.5 M + 9.05) N m, mu 3e10 Pa)"); }
    else if (RULE == 2) {
      System.out.println("stress test: cff_01: at some friction 0.."+((NMU-1)/100.0)+" (step 0.01), the same in both models, the median dCFF over the landing subsection's patches > "+THR_IN+" MPa (no taper)"); }
    else System.out.println("stress test: pooled median dCFF > "+THR_IN+" MPa in both models");
    if (LANDMIN) System.out.println("landing receivers: the first "+MINPER+" subsections of the landing fault in the direction of travel (fewer where it ends), pooled");
    // geometry
    List<String[]> G = new ArrayList<>();
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/geom2.csv"))) { br.readLine(); String l; while ((l=br.readLine())!=null) G.add(l.split(",")); }
    n = G.size(); parent = new int[n]; C = new double[n][]; Sx = new double[n][]; Ex = new double[n][]; prevS = new int[n]; nextS = new int[n];
    for (String[] t : G) { int i = Integer.parseInt(t[0]); parent[i] = Integer.parseInt(t[1]);
      C[i] = new double[]{Double.parseDouble(t[3]),Double.parseDouble(t[4]),Double.parseDouble(t[5])};
      Sx[i] = new double[]{Double.parseDouble(t[6]),Double.parseDouble(t[7]),Double.parseDouble(t[8])};
      Ex[i] = new double[]{Double.parseDouble(t[9]),Double.parseDouble(t[10]),Double.parseDouble(t[11])}; }
    if (WIDM != null && WIDM.length != n) throw new IllegalStateException("widths: "+WIDM.length+" rows for "+n+" subsections");
    if (AREA != null && AREA.length != n) throw new IllegalStateException("section areas: "+AREA.length+" rows for "+n+" subsections");
    for (int i=0;i<n;i++) { prevS[i] = (i>0 && parent[i-1]==parent[i]) ? i-1 : -1; nextS[i] = (i<n-1 && parent[i+1]==parent[i]) ? i+1 : -1; }
    parentSize = new int[n]; { Map<Integer,Integer> ps = new HashMap<>(); for (int i=0;i<n;i++) ps.merge(parent[i],1,Integer::sum);
      for (int i=0;i<n;i++) parentSize[i] = ps.get(parent[i]); }
    inSubset = new boolean[n]; Arrays.fill(inSubset, true);
    if (!subsetFile.equals("all")) { Arrays.fill(inSubset, false); Set<Integer> ps = new HashSet<>();
      for (String l : java.nio.file.Files.readAllLines(new File(subsetFile).toPath())) if (!l.isBlank()) ps.add(Integer.parseInt(l.trim()));
      for (int i=0;i<n;i++) inSubset[i] = ps.contains(parent[i]); }
    if (WIDM != null && !WIDSINGLE) {   // no rupture with a total jump past the widest subsection can pass: the walk's budget, capped there
      double mx = 0; for (int i=0;i<n;i++) if (inSubset[i]) mx = Math.max(mx, WIDM[i]);
      long cap = (long)Math.floor(mx); if (cap < CUMJUMP_M) CUMJUMP_M = cap;
      System.out.println("width rule (total): the walk's total jump distance capped at "+(cap/1000.0)+" km (the widest subsection)"); }
    // candidate switches
    List<List<int[]>> nb = new ArrayList<>(); for (int i=0;i<n;i++) nb.add(new ArrayList<>());
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/near.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(","); if (Double.parseDouble(t[2]) > DIST) continue;
        int i=Integer.parseInt(t[0]), j=Integer.parseInt(t[1]); int dm = (int)Math.round(Double.parseDouble(t[2])*1000);   // metres
        nb.get(i).add(new int[]{j, dm}); nb.get(j).add(new int[]{i, dm}); } }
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
    cand = new int[n][2][];
    long[] kinds = new long[8]; long nCand = 0, nearLimit = 0;
    for (int s=0;s<n;s++) for (int d=0; d<2; d++) {
      List<Integer> fl = new ArrayList<>(); double[] v = travel(s,d);
      for (int[] jj : nb.get(s)) { int j = jj[0]; if (!inSubset[j] || !inSubset[s]) continue;
        if (MAXKAGAN < 180) { Double kv = kag.get((long)s*n+j);   // every near.csv pair has one: missing means an incomplete cache
          if (kv == null) throw new IllegalStateException("kagan.csv has no angle for subsections "+s+" and "+j+": the geometry cache is incomplete");
          if (kv > MAXKAGAN) { kagOut++; continue; } }
        for (int e=0;e<2;e++) {
          double[] ed = sub(trail(j,e), lead(s,d));             // the jump path (edge path)
          double aD = ang(v, travel(j,e));                      // post-jump direction vs pre-jump direction
          boolean shortPath = junction.contains(((long)s*n+j)*4 + (d==0 ? 1 : 0)*2 + (e==0 ? 0 : 1));   // leading edge of s, trailing edge of j within TOL: a junction, path tests skipped
          double aE = shortPath ? 0 : ang(v, ed);               // jump path vs pre-jump direction
          double aF = shortPath ? 0 : ang(ed, travel(j,e));     // pivot: jump path vs post-jump direction
          boolean pathOK = aE < MAXTURN, dirOK = aD < MAXTURN, nopivot = aF < 90;
          if (Math.abs(aD-MAXTURN)<10 || (!shortPath && (Math.abs(aE-MAXTURN)<10 || Math.abs(aF-90)<10))) nearLimit++;
          if (pathOK && dirOK && nopivot) { fl.add(j); fl.add(e); int kind = shortPath ? 1 : 2; fl.add(kind); fl.add(jj[1]); kinds[kind]++; nCand++; }
        } }
      cand[s][d] = fl.stream().mapToInt(Integer::intValue).toArray();
    }
    // one connection per (departing fault, direction, landing fault): the closest passing pair, exact ties kept
    Map<Long, Integer> best = new HashMap<>();
    for (int s=0;s<n;s++) for (int d=0;d<2;d++) { int[] cl = cand[s][d]; for (int q=0;q<cl.length;q+=4) {
      long key = ((long)parent[s]*2 + d)*1000003L + parent[cl[q]]; best.merge(key, cl[q+3], Math::min); } }
    long kept = 0, all = 0;
    candM = new int[n][2][];
    for (int s=0;s<n;s++) for (int d=0;d<2;d++) { int[] cl = cand[s][d]; List<Integer> f2 = new ArrayList<>(), m2 = new ArrayList<>();
      for (int q=0;q<cl.length;q+=4) { all++; long key = ((long)parent[s]*2 + d)*1000003L + parent[cl[q]];
        if (!CONNECTION.equals("closest") || cl[q+3] == best.get(key)) { f2.add(cl[q]); f2.add(cl[q+1]); f2.add(cl[q+2]); m2.add(cl[q+2] == 1 ? 0 : cl[q+3]); kept++; } }   // a junction jump counts 0 toward the total (mapping noise)
      cand[s][d] = f2.stream().mapToInt(Integer::intValue).toArray(); candM[s][d] = m2.stream().mapToInt(Integer::intValue).toArray(); }
    System.out.printf("connections kept: %d of %d candidate landings (%d fault pairs x directions)%n", kept, all, best.size());
    System.out.println("candidate pairs (x direction) left out by the Kagan limit: "+kagOut);
    System.out.printf("candidate landings (subsection x direction): %d; jump path tested %d, at a junction (edges within %.0f m: path tests skipped) %d; within 10 deg of a limit (tested) %d%n",
        nCand, kinds[2], TOL*1000, kinds[1], nearLimit);
    // unit travel vectors, and Kagan angles between fault sections (GLOBAL checks)
    U = new double[n][]; for (int i=0;i<n;i++) { double[] v = sub(Ex[i], Sx[i]); double nv = norm(v); U[i] = new double[]{v[0]/nv, v[1]/nv, v[2]/nv}; }
    if (GLOBAL && MAXKAGAN < 180) setupKagan(dir);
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
    // build
    ConcurrentHashMap<String, Boolean> dummy = null;
    // each set of subsections is stored once, by the path that builds it with the smallest total jump distance (the
    // highest P; 2026-12-09: the first path to arrive depended on the order of exploration and on thread timing). Paths are
    // written to a temporary file when their set is new or improves on its best so far, then one pass keeps each set's best.
    LongMin seen = new LongMin(1<<24);
    File tmp = outFile.equals("none") ? null : new File(outFile+".paths.tmp");
    DataOutputStream out = tmp == null ? null : new DataOutputStream(new BufferedOutputStream(new FileOutputStream(tmp), 1<<20));
    AtomicInteger nextStart = new AtomicInteger(); long t0 = System.currentTimeMillis();
    AtomicLong nUnique = new AtomicLong();
    ExecutorService ex = Executors.newFixedThreadPool(nth); List<Future<?>> fs = new ArrayList<>();
    for (int th=0; th<nth; th++) fs.add(ex.submit(() -> {
      Walker w = new Walker(seen, out, nUnique);
      int k; while ((k = nextStart.getAndIncrement()) < 2*n) { int s0 = k/2, d0 = k%2; if (!inSubset[s0]) continue;
        if (System.currentTimeMillis() > deadline || nEmit.get() > maxEmit) break;
        w.start(s0, d0); }
      return null; }));
    // a worker's failure (e.g. out of memory) ends the run with an error: without the exit the pool's other threads
    // keep the JVM alive after main has thrown, and the caller waits forever (found 2026-12-08)
    try { for (Future<?> f : fs) f.get(); }
    catch (ExecutionException e) { System.err.println("a worker failed: "+e.getCause()); e.getCause().printStackTrace(); System.exit(1); }
    ex.shutdown();
    long nPaths = 0, nKept = 0;
    if (out != null) { out.close();
      try (DataInputStream in = new DataInputStream(new BufferedInputStream(new FileInputStream(tmp), 1<<20));
           DataOutputStream fin = new DataOutputStream(new BufferedOutputStream(new FileOutputStream(outFile), 1<<20))) {
        short[] buf = new short[4096];
        while (true) { long key; try { key = in.readLong(); } catch (EOFException e) { break; }
          long cm = in.readLong(); int L = in.readShort(); for (int q=0;q<L;q++) buf[q] = in.readShort(); nPaths++;
          if (seen.take(key, cm)) { if (WIDM != null && !WIDSINGLE && cm > meanWidthM(buf, L)) { nWDrop++; continue; }   // WIDTH_RULE 'total'
            nKept++; fin.writeShort(L); for (int q=0;q<L;q++) fin.writeShort(buf[q]); } } }
      if (!tmp.delete()) System.err.println("could not delete "+tmp);
      if (nKept + nWDrop != nUnique.get()) throw new IllegalStateException("best-path pass kept "+nKept+" and removed "+nWDrop+" of "+nUnique.get()+" ruptures"); }
    System.out.printf("starts done %d/%d; emitted %d, unique %d; jump tests %d, passed %d; %.0f s%n", Math.min(nextStart.get(),2*n), 2*n,
        nEmit.get(), nUnique.get(), nTests.get(), nPass.get(), (System.currentTimeMillis()-t0)/1000.0);
    System.out.println("best paths: "+nImproved.get()+" ruptures found again by a path with a smaller total jump"+(out != null ? " ("+nPaths+" paths written, "+nKept+" kept)" : ""));
    if (WIDM != null && !WIDSINGLE) System.out.println(out != null ? "width rule (total): "+nWDrop+" of "+nUnique.get()+" ruptures removed (total jump past their mean down-dip width)"
        : "width rule (total): not applied (no output file)");
  }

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
  // WIDTH_RULE 'total': a rupture's length-weighted mean down-dip width, metres, summed in increasing subsection order
  static double meanWidthM(short[] p, int L) { int[] s = new int[L]; for (int q=0;q<L;q++) s[q] = p[q]; Arrays.sort(s);
    double lw = 0, l = 0; for (int x : s) { lw += LENW[x] * WIDM[x]; l += LENW[x]; } return lw / l; }
  static double[] readAreas(String f) throws IOException { return readColumn(f, "section areas", 1); }
  static double[] readColumn(String f, String what, int col) throws IOException {   // column col of a csv of id,... (one header line), ids 0, 1, ...
    List<String> al = java.nio.file.Files.readAllLines(new File(f).toPath()); List<Double> av = new ArrayList<>();
    for (String l : al.subList(1, al.size())) if (!l.isBlank()) { String[] t = l.split(","); if (Integer.parseInt(t[0]) != av.size()) throw new IllegalStateException(what+" out of order at "+t[0]); av.add(Double.parseDouble(t[col])); }
    return av.stream().mapToDouble(Double::doubleValue).toArray(); }
  // pooled median over patches x friction of the dCFF on the receivers from the given sources
  static double pooledMedian(int[] run, int[] src, int ns, double[] T, double[] S, double[] pool) {
    return medianOf(accumulate(run, src, ns, T, S), T, S, pool); }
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
  static boolean above(int L, double[] T, double[] S, double[] pool, double x) {
    int sg = aboveTest(L, T, S, x); if (sg != 0) return sg > 0; return scoreOf(L, T, S, pool) > x; }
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

  static class Walker {
    int[] path = new int[4096], pdir = new int[4096]; int len; long cumM; double lp; boolean[] visitedParent = new boolean[200000]; int[] srcBuf = new int[4096];   // cumM: the rupture's jump distance so far, metres
    double[] T = new double[400*RECV_MAX], S = new double[400*RECV_MAX], pool = new double[400*RECV_MAX*101];
    double[] T2 = new double[400*RECV_MAX], S2 = new double[400*RECV_MAX];   // model 2's sums
    int sums(int[] run, int ns, double[] T, double[] S) {
      if (!CACHESUMS) return accumulate(run, path, ns, T, S);
      int o = 0; for (int j : run) o += recvSums(j, ns, T, S, o); return o; }
    // CACHESUMS (2026-12-10, exact): each receiver's sums over the sources path[0..n) kept between tests, at n (cur) and at
    // n-1 (prev), and extended by the new sources only: accumulate's additions in accumulate's order, so the same sums to
    // the bit. Valid while path[0..n) is unchanged since: push stamps every position it writes (pid), and with n <= len
    // the stamp at n-1 is unchanged only if no position before it was rewritten (that pops below it, then pushes it again)
    long[] pid = new long[4096]; long pidCtr = 0;
    void push(int x) { path[len] = x; pid[len] = ++pidCtr; if (SLIPC) Ap[len+1] = Ap[len] + AREA[x]; len++; }
    double[] Ap = new double[4097];   // 'cff_01_C': Ap[q] the area (km2) of path[0..q), summed in path order
    // the receivers' summed (tau, sigma) from path[0..ns) (sums), under 'cff_01_C' times the slip of a rupture of that area
    int sumsD(int[] run, int ns, double[] T, double[] S) {
      int L = sums(run, ns, T, S);
      if (SLIPC) { double D = KSLIP * Math.sqrt(Ap[ns]); for (int l=0;l<L;l++) { T[l] *= D; S[l] *= D; } }
      return L; }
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
    // the stress test of a landing with receivers r after path[0..plen): min(model 1, model 2) if both reach THR (needValue;
    // otherwise any value >= THR), else a value below THR
    double[] best1 = new double[101];
    double test(int[] r, int plen, boolean needValue) {
      if (RULE == 2) return FASTC01 ? testFast(r, plen, needValue) : testBest(r, plen, needValue);
      int L1 = sums(r, plen, T, S);
      double v1 = gate(L1, T, S, pool, needValue); if (!(v1 >= THR)) return FAIL;
      if (plen <= 1) return FAIL;                               // no model 2 after one subsection: fails
      int L2 = sums(r, plen-1, T2, S2);
      double v2 = gate(L2, T2, S2, pool, needValue); if (!(v2 >= THR)) return FAIL;
      return needValue ? Math.min(v1, v2) : Double.MAX_VALUE; }
    // RULE 2 (cff_01): per friction m, model 1's median dCFF over the patches (all m first: model 1 must pass at some m),
    // then the best m of min(model 1, model 2)
    double testBest(int[] r, int plen, boolean needValue) {
      int L1 = sumsD(r, plen, T, S); double b1 = FAIL;
      for (int m=0;m<NMU;m++) { best1[m] = muMedian(L1, T, S, m); if (best1[m] > b1) b1 = best1[m]; }
      if (!(b1 >= THR)) return FAIL;
      if (plen <= 1) return FAIL;                               // no model 2 after one subsection: fails
      int L2 = sumsD(r, plen-1, T2, S2); double v = FAIL;
      for (int m=0;m<NMU;m++) { if (!(best1[m] >= THR) || !(best1[m] > v)) continue;   // (min with model 2 cannot beat v)
        double x = Math.min(best1[m], muMedian(L2, T2, S2, m)); if (x > v) v = x; }
      if (!(v >= THR)) return FAIL;
      return needValue ? v : Double.MAX_VALUE; }
    double muMedian(int L, double[] T, double[] S, int m) {   // dCFF at friction 0.01 m, as medianOf's pool values
      for (int l=0;l<L;l++) pool[l] = val(T[l], S[l], m); return median(pool, L); }
    // FASTC01 (2026-12-10): testBest's result from counts. At each friction, the number of patches whose dCFF is >= x
    // (or > x) decides whether the patch median is (cnt, from one pass over the patches: each patch's values are monotone in
    // m, so it is on one side of x over a run of m's); only where the count is exactly half of an even L is the median
    // itself needed. Pass/fail then stops at the first friction where both models pass; the score is computed exactly at
    // the frictions where both pass, and only when needed (exceedsFast decides bestpair's "beats the best so far" the same way).
    int[] c1 = new int[102], c2 = new int[102];
    double testFast(int[] r, int plen, boolean needValue) {
      int L1 = sumsD(r, plen, T, S); cnt(L1, T, S, THR, false, c1);
      boolean any = false; for (int m=0;m<NMU;m++) if (side(c1[m], L1) >= 0) { any = true; break; }
      if (!any) return FAIL;
      if (plen <= 1) return FAIL;                               // no model 2 after one subsection: fails (cff_01, fast)
      int L2 = sumsD(r, plen-1, T2, S2); cnt(L2, T2, S2, THR, false, c2);
      double v = FAIL;
      for (int m=0;m<NMU;m++) {
        int a = side(c1[m], L1); if (a < 0) continue;
        int b = side(c2[m], L2); if (b < 0) continue;
        if (!needValue) {
          if ((a > 0 || tieMedian(L1, T, S, m, THR, false) >= THR) && (b > 0 || tieMedian(L2, T2, S2, m, THR, false) >= THR)) return Double.MAX_VALUE;
          continue; }
        break; }
      if (!needValue) return FAIL;
      // the score, max over m of min(model 1, model 2), without every median: x the score so far (THR at first, then each
      // improvement), the counts at x (>= x at first, then > x) rule out every friction where either median is below it; of
      // the rest, the one with the most patches above x in both models is tried exactly; an improvement raises x and the
      // counts are redone, a miss (a tie that fails) tries the next. Ends when no friction can beat x: v is the maximum.
      double x = THR; boolean strict = false;
      while (true) {
        boolean up = false; tryN++;
        while (true) {
          int bm = -1; long bk = -1;
          for (int m=0;m<NMU;m++) { if (tried[m] == tryN) continue;
            if (side(c1[m], L1) < 0 || side(c2[m], L2) < 0) continue;
            long k = Math.min((long)c1[m]*L2, (long)c2[m]*L1); if (k > bk) { bk = k; bm = m; } }
          if (bm < 0) break;
          tried[bm] = tryN;
          int a = side(c1[bm], L1), b = side(c2[bm], L2);   // a tie (0) first: one pass, and a miss ends the try
          double y1 = a == 0 ? tieMedian(L1, T, S, bm, x, strict) : 0; if (a == 0 && !(strict ? y1 > x : y1 >= x)) continue;
          double y2 = b == 0 ? tieMedian(L2, T2, S2, bm, x, strict) : 0; if (b == 0 && !(strict ? y2 > x : y2 >= x)) continue;
          if (a != 0) y1 = muMedian(L1, T, S, bm);
          if (b != 0) y2 = muMedian(L2, T2, S2, bm);
          double y = Math.min(y1, y2);
          if (strict ? y > x : y >= x) { v = y; up = true; break; } }
        if (!up) break;
        x = v; strict = true; cnt(L1, T, S, x, true, c1); cnt(L2, T2, S2, x, true, c2); }
      if (!(v >= THR)) return FAIL;
      return v; }
    long[] tried = new long[102]; long tryN = 0;
    // the patch median at friction 0.01 m where exactly half the L (even) values are on the upper side of x (>= x, strict:
    // > x): the two middle values are the largest value below the cut and the smallest above it, so one pass gives
    // median()'s 0.5 (lo + hi) (the same values, from val)
    double tieMedian(int L, double[] T, double[] S, int m, double x, boolean strict) {
      double lo = -Double.MAX_VALUE, hi = Double.MAX_VALUE;
      for (int l=0;l<L;l++) { double u = val(T[l], S[l], m); if (strict ? u > x : u >= x) { if (u < hi) hi = u; } else if (u > lo) lo = u; }
      return 0.5*(lo+hi); }
    // is the score (max over friction of min(model 1, model 2)) above x? As testFast, with the counts of values > x
    boolean exceedsFast(int[] r, int plen, double x) {
      int L1 = sumsD(r, plen, T, S); cnt(L1, T, S, x, true, c1);
      boolean any = false; for (int m=0;m<NMU;m++) if (side(c1[m], L1) >= 0) { any = true; break; }
      if (!any || plen <= 1) return false;
      int L2 = sumsD(r, plen-1, T2, S2); cnt(L2, T2, S2, x, true, c2);
      for (int m=0;m<NMU;m++) {
        int a = side(c1[m], L1); if (a < 0) continue;
        int b = side(c2[m], L2); if (b < 0) continue;
        if ((a > 0 || tieMedian(L1, T, S, m, x, true) > x) && (b > 0 || tieMedian(L2, T2, S2, m, x, true) > x)) return true; }
      return false; }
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
    // LAZYBEST: is min(model 1, model 2) of a landing with receivers r (that passes) above x?
    boolean exceeds(int[] r, int plen, double x) {
      if (RULE == 2) return exceedsFast(r, plen, x);
      int L1 = sums(r, plen, T, S); if (!above(L1, T, S, pool, x)) return false;
      int L2 = sums(r, plen-1, T2, S2); return above(L2, T2, S2, pool, x); }
    // does a landing on j (its directions' pass/fail in ve) beat the best so far, x? (as scoreDirs' highest passing direction > x)
    boolean beats(int j, int plen, double[] ve, double x) {
      for (int e=0;e<2;e++) { if (!(ve[e] >= THR)) continue; if (e == 1 && ve[0] >= THR && RUN[j][1] == RUN[j][0]) continue;
        if (exceeds(RUN[j][e], plen, x)) return true; }
      return false; }
    boolean lazy(double[] b) { return b != null && LAZYBEST && !PLIMIT && ((RULE == 0 && FASTSIGN) || (RULE == 2 && FASTC01)); }
    LongMin seen; DataOutputStream out; AtomicLong nUnique;
    ArrayDeque<Map<Integer, List<double[]>>> plans = new ArrayDeque<>();   // 'bestpair': per cluster, departure -> its jumps
    Walker(LongMin seen, DataOutputStream out, AtomicLong nUnique) { this.seen = seen; this.out = out; this.nUnique = nUnique; }
    // the jump budget and the width rule: true where a jump of dm metres from subsection s may not be taken
    boolean over(int s, long dm) { return cumM + dm > CUMJUMP_M || (WIDSINGLE && dm > WIDM[s]); }
    void start(int s0, int d0) { len = 0; cumM = 0; lp = 0; pdir[0] = d0; push(s0); visitedParent[parent[s0]] = true; explore(s0, d0, 1); visitedParent[parent[s0]] = false; }
    void emit() {
      nEmit.incrementAndGet();
      int[] srt = Arrays.copyOf(path, len); Arrays.sort(srt);
      long h1 = 1469598103934665603L, h2 = 0x9E3779B97F4A7C15L;
      for (int v : srt) { h1 = (h1 ^ v) * 1099511628211L; h2 = Long.rotateLeft(h2 ^ (v * 0xC2B2AE3D27D4EB4FL), 31) * 0x165667B19E3779F9L; }
      long key = h1 ^ Long.rotateLeft(h2, 17); int r = seen.offer(key, cumM);
      if (r == 1) nUnique.incrementAndGet(); else if (r == 2) nImproved.incrementAndGet();
      if (r != 0 && out != null) synchronized (out) { try { out.writeLong(key); out.writeLong(cumM); out.writeShort(len); for (int q=0;q<len;q++) out.writeShort(path[q]); } catch (IOException e) { throw new UncheckedIOException(e); } }
    }
    void explore(int s, int d, int clen) {   // clen: subsections on the current fault so far
      if (CONNECTION.equals("bestpair") && clen == 1) { plans.push(plan(s, d)); try { explore2(s, d, clen); } finally { plans.pop(); } return; }
      explore2(s, d, clen); }
    // JUMP_LIMIT 'stress': log10 P of a switch to j from path[0..plen), its stress-test score v = min(model 1, model 2) given
    double jumpLp(int j, int e, int plen, double v) {
      int[] r = RUN[j][e];
      double c = (RULE == 0 || PSCORE_TEST) ? v : Math.min(pooledMedian(r, path, plen, T, S, pool), pooledMedian(r, path, plen-1, T, S, pool));
      double A = 0; for (int q=0;q<plen;q++) A += AREA[path[q]];
      double M = Math.log10(A) + 4.2, D = Math.pow(10, 1.5*M + 9.05) / (3e10 * A * 1e6), k = D * c / SDROP;
      return k >= 1 ? 0 : (k > 0 ? Math.log10(k) : Double.NEGATIVE_INFINITY); }
    boolean anyWithin(int[] cl, int j, int e, double lpj) {   // an entry (j, e) at a junction, or the budget left for lpj
      if (lp + lpj >= LMIN) return true; for (int r=0; r<cl.length; r+=3) if (cl[r]==j && cl[r+1]==e && cl[r+2]==1) return true; return false; }
    // 'bestpair' and 'beststress': the score min(model 1, model 2) of a landing on j in each direction e (from path[0..plen)),
    // ve[e]; NaN where it has no entry in cl or fails the receivers' stiffness. A direction failing the whole-rupture checks
    // (globalOK) is not scored, but shares the score of the other direction when their receivers are the same (always so
    // under 'subsection'). Then lpe[e] (JUMP_LIMIT 'stress'), and the landing's score: the highest of the directions that
    // pass (>= THR, and with an entry at a junction or the budget left), or NaN if none does.
    double scoreDirs(int[] cl, int j, int plen, double[] ve, double[] lpe, boolean needValue) {   // needValue false: ve and the result only pass (MAX_VALUE) or fail
      boolean[] okE = new boolean[2]; boolean[] has = new boolean[2];
      for (int r=0; r<cl.length; r+=3) if (cl[r]==j) { int e = cl[r+1]; has[e] = true; if (!okE[e] && RUNOK[j][e] && globalOK(j, e, plen)) okE[e] = true; }
      ve[0] = ve[1] = lpe[0] = lpe[1] = Double.NaN;
      for (int e=0;e<2;e++) { if (!okE[e]) continue;
        if (e == 1 && okE[0] && RUN[j][1] == RUN[j][0]) { ve[1] = ve[0]; continue; }
        ve[e] = test(RUN[j][e], plen, needValue); }
      for (int e=0;e<2;e++) if (has[e] && Double.isNaN(ve[e]) && RUN[j][e] == RUN[j][1-e]) ve[e] = ve[1-e];
      double v = Double.NaN;
      for (int e=0;e<2;e++) { if (!(ve[e] >= THR)) continue;
        if (PLIMIT) { lpe[e] = jumpLp(j, e, plen, ve[e]); if (!anyWithin(cl, j, e, lpe[e])) continue; }
        if (!(v >= ve[e])) v = ve[e]; }
      return v; }
    // 'bestpair' (option 1): on entering a fault at s (direction d), for each neighbouring fault the departure point along this
    // fault and the landing with the highest min(model 1, model 2) pooled median over all departure points ahead, if >= THR
    Map<Integer, List<double[]>> plan(int s0, int d) {
      Map<Integer, double[]> best = new HashMap<>();     // landing fault -> {departure, landing, score, score per direction (2), log10 P per direction (2)}
      int len0 = len, x = s0, cl = 1;
      while (true) {
        if (cl >= Math.min(MINPER, parentSize[x]) && len > 1) {
          Map<Integer, Double> sc = new HashMap<>(); int[] cand_ = cand[x][d];
          for (int q=0; q<cand_.length; q+=3) { int j = cand_[q]; if (visitedParent[parent[j]] || recL[j]==0 || sc.containsKey(j)) continue;
            if (!PLIMIT && !SELECTALL && over(x, candM[x][d][q/3])) continue;   // beyond the rupture's remaining jump budget (or its width rule)
            boolean anyE = false; for (int r=0; r<cand_.length; r+=3) if (cand_[r]==j && RUNOK[j][cand_[r+1]] && globalOK(j, cand_[r+1], len)) anyE = true;
            if (!anyE) continue;
            nTests.incrementAndGet();
            double[] ve = new double[2], lpe = new double[2]; double[] b = best.get(parent[j]); boolean lz = lazy(b);
            double v = scoreDirs(cand_, j, len, ve, lpe, !lz); sc.put(j, v);
            if (lz && v >= THR) { if (!beats(j, len, ve, b[2])) continue; v = scoreDirs(cand_, j, len, ve, lpe, true); }
            if (v >= THR) { if (b == null || v > b[2]) best.put(parent[j], new double[]{x, j, v, ve[0], ve[1], lpe[0], lpe[1]}); } } }
        int nx = d==0 ? nextS[x] : prevS[x]; if (nx < 0 || !inSubset[nx]) break;
        pdir[len] = d; push(nx); x = nx; cl++; }
      len = len0;
      Map<Integer, List<double[]>> pl = new HashMap<>();
      for (double[] b : best.values()) { int dep = (int)b[0], j = (int)b[1]; int[] cand_ = cand[dep][d];
        for (int q=0; q<cand_.length; q+=3) if (cand_[q] == j) { int e = cand_[q+1]; if (!(b[3+e] >= THR)) continue;   // only the directions that pass
          if (PLIMIT) { boolean jn = cand_[q+2] == 1; if (!jn && lp + b[5+e] < LMIN) continue;
            pl.computeIfAbsent(dep, k -> new ArrayList<>()).add(new double[]{j, e, jn ? 0 : b[5+e]}); }
          else pl.computeIfAbsent(dep, k -> new ArrayList<>()).add(new double[]{j, e, candM[dep][d][q/3]}); } }
      return pl; }
    // GLOBAL: the destination's propagation direction within MAXTURN of every subsection's so far (each in its own
    // direction of travel), and its Kagan angle within MAXKAGAN of every fault section's so far
    boolean globalOK(int j, int e, int plen) {
      if (NOINDIRECT) { int cur = parent[path[plen-1]];   // no indirect paths: j's fault may touch no earlier fault but the current
        boolean[] tj = TOUCH[tpar[j]];
        for (int q=0;q<plen;q++) { int pq = parent[path[q]]; if (pq != cur && tj[tpar[path[q]]]) return false; } }
      if (!GLOBAL) return true;
      double cl = Math.cos(Math.toRadians(MAXTURN)); double sj = e==0 ? 1 : -1;
      for (int q=0;q<plen;q++) { int p = path[q]; double sp = pdir[q]==0 ? 1 : -1;
        if (sp*sj*(U[p][0]*U[j][0]+U[p][1]*U[j][1]+U[p][2]*U[j][2]) <= cl) return false;
        if (KP != null && KP[pidx[p]][pidx[j]] > MAXKAGAN) return false; }
      return true; }
    void explore2(int s, int d, int clen) {
      boolean clusterOK = clen >= Math.min(MINPER, parentSize[s]);
      if (nEmit.get() > maxEmit || ((nEmit.get() & 0xFFFF) == 0 && System.currentTimeMillis() > deadline)) return;
      if (len >= 2 && clusterOK) emit();
      int nx = d==0 ? nextS[s] : prevS[s];
      if (nx >= 0 && inSubset[nx]) { pdir[len] = d; push(nx); explore(nx, d, clen+1); len--; }
      if (!clusterOK) return;                     // no switch before the cluster has its minimum
      int[] cl = cand[s][d];
      if (CONNECTION.equals("bestpair")) {          // jumps planned on entering this fault
        List<double[]> js = plans.peek().get(s); if (js == null) return;
        for (double[] je : js) { int j = (int)je[0], e = (int)je[1]; if (visitedParent[parent[j]] || !globalOK(j, e, len)) continue; nPass.incrementAndGet();
          if (PLIMIT) { double lp0 = lp; lp += je[2]; pdir[len] = e; push(j); visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; lp = lp0; continue; }
          long dm = (long)je[2]; if (over(s, dm)) continue; cumM += dm; pdir[len] = e; push(j); visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; }
        return;
      }
      if (CONNECTION.equals("beststress")) {        // per landing fault: only the best-stressed passing subsection
        Map<Integer, double[]> bestJ = new HashMap<>();   // parent -> {j, score, score per direction (2), log10 P per direction (2)}
        Map<Integer, Double> scoreJ = new HashMap<>();
        for (int q=0; q<cl.length; q+=3) { int j = cl[q]; if (visitedParent[parent[j]] || recL[j]==0 || scoreJ.containsKey(j)) continue;
          if (!PLIMIT && !SELECTALL && over(s, candM[s][d][q/3])) continue;
          boolean anyE = false; for (int r=0; r<cl.length; r+=3) if (cl[r]==j && RUNOK[j][cl[r+1]] && globalOK(j, cl[r+1], len)) anyE = true;
          if (!anyE) continue;
          nTests.incrementAndGet();
          double[] ve = new double[2], lpe = new double[2]; double[] b = bestJ.get(parent[j]); boolean lz = lazy(b);
          double sc = scoreDirs(cl, j, len, ve, lpe, !lz); scoreJ.put(j, sc);
          if (lz && sc >= THR) { if (!beats(j, len, ve, b[1])) continue; sc = scoreDirs(cl, j, len, ve, lpe, true); }
          if (sc >= THR) { if (b == null || sc > b[1]) bestJ.put(parent[j], new double[]{j, sc, ve[0], ve[1], lpe[0], lpe[1]}); } }
        for (double[] b : bestJ.values()) { int j = (int)b[0]; nPass.incrementAndGet();
          for (int q=0; q<cl.length; q+=3) if (cl[q] == j) { int e = cl[q+1], dm = candM[s][d][q/3]; if (!(b[2+e] >= THR) || (!PLIMIT && over(s, dm)) || !globalOK(j, e, len)) continue;
            if (PLIMIT) { boolean jn = cl[q+2] == 1; if (!jn && lp + b[4+e] < LMIN) continue; double lp0 = lp; lp += jn ? 0 : b[4+e];
              pdir[len] = e; push(j); visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; lp = lp0; continue; }
            cumM += dm; pdir[len] = e; push(j); visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; } }
        return;
      }
      for (int q=0; q<cl.length; q+=3) { int j = cl[q], e = cl[q+1], dm = candM[s][d][q/3]; if (visitedParent[parent[j]] || !RUNOK[j][e]) continue;
        if (!PLIMIT && over(s, dm)) continue;
        if (!globalOK(j, e, len)) continue;
        nTests.incrementAndGet();
        double vv = test(RUN[j][e], len, PLIMIT); if (vv < THR) continue;
        double inc = 0; if (PLIMIT && cl[q+2] != 1) { inc = jumpLp(j, e, len, vv); if (lp + inc < LMIN) continue; }
        nPass.incrementAndGet();
        if (PLIMIT) { double lp0 = lp; lp += inc; pdir[len] = e; push(j); visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; lp = lp0; continue; }
        cumM += dm; pdir[len] = e; push(j); visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; }
    }
  }
  // open-addressing map from 64-bit hashes (0 reserved) to the smallest value offered (a set's smallest total jump), grows
  static class LongMin { long[] t, v; int size; LongMin(int cap) { t = new long[cap]; v = new long[cap]; }
    int slot(long h) { int m = t.length-1, i = (int)(h ^ (h>>>32)) & m; while (t[i] != 0 && t[i] != h) i = (i+1) & m; return i; }
    // 1: new; 2: smaller than the best so far (stored); 0: not smaller
    synchronized int offer(long h, long x) { if (h == 0) h = 1; if (size*2 > t.length) grow();
      int i = slot(h); if (t[i] == 0) { t[i] = h; v[i] = x; size++; return 1; } if (x < v[i]) { v[i] = x; return 2; } return 0; }
    // the best-path pass: true the first time h comes with its smallest value (then marked taken)
    synchronized boolean take(long h, long x) { if (h == 0) h = 1; int i = slot(h); if (t[i] == 0 || v[i] != x) return false; v[i] = Long.MIN_VALUE; return true; }
    void grow() { long[] o = t, ov = v; t = new long[o.length*2]; v = new long[o.length*2];
      for (int k=0;k<o.length;k++) if (o[k] != 0) { int i = slot(o[k]); t[i] = o[k]; v[i] = ov[k]; } } }
}
