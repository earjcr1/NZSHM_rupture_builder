// All-at-once rupture build (2026-12-07, the user's rules). A rupture is a single strand: contiguous runs of subsections
// on fault sections (parents), joined by fault switches. It starts at any subsection in either direction, grows freely
// along its fault, and at any subsection may switch to a candidate landing subsection j (with a continuation direction)
// on a fault it has not visited: within DIST km (15 by default) (OpenSHA 3D surface distance, near.csv); the jump path
// (leading edge midpoint -> landing trailing edge midpoint, mid-depth) less than MAXTURN from the pre-jump direction, and
// less than 90 deg from the post-jump direction (no pivot); both path tests skipped at a junction, where the leading and
// trailing edges (each top to bottom) come within TOL km of each other (exact, edge_gaps.csv; the path's direction is then
// mapping noise); post-jump direction less than MAXTURN from the pre-jump direction; and the Coulomb test: pooled median over receiver patches x friction 0..muMax (1.0 in the notebook; optionally tapered) of the dCFF
// from 1 m slip on every subsection so far >= THR MPa (0.1 by default), and also without the last subsection (a jump right after a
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
// unclamping (the normal stress change, tension positive) is >= THR MPa (thrMPa, the threshold under either test); a switch needs both
// models to pass, as before. Friction plays no part. A model's score is max(median shear, median unclamping), and
// 'bestpair' and 'beststress' rank by it, as they rank by the pooled median under 'cff'.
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
// Stiffness (2026-12-08): every pair is stored as raw (sum tau, sum sigma) per receiver patch, with no patch-pair cap (see
// Stiff.java); a cache with capped pairs (made before 2026-12-08) is refused.
import java.io.*; import java.util.*; import java.util.concurrent.*; import java.util.concurrent.atomic.*;
public class Build {
  static int n, NM = 101, NMU = 81; /* NM: stored friction grid 0..1.0; NMU: values used (81: 0..0.8, 101: 0..1.0) */ static int[] parent, prevS, nextS; static double[][] C, Sx, Ex;
  static double MAXTURN = 135, THR = 0.1, DIST = 15; static String CONNECTION = "closest"; static int MINPER = 2; static int[] parentSize; static double MAXKAGAN = 180; static boolean GLOBAL = true; static double TOL = 0.15;   // km: mapping tolerance
  static Set<Long> touching = new HashSet<>();   // fault-section pairs within TOL km (contacts.csv)
  static Set<Long> junction = new HashSet<>();   // edge pairs within TOL km (edge_gaps.csv): key ((i*n + j)*4 + ei*2 + ej)
  static boolean NOINDIRECT = true;
  static int RULE = 0;   // 0: pooled dCFF median; 1: shear or unclamping
  static int[] WT = null; static long WSUM;   // friction taper: integer weight of each friction value m (hundredths), and their sum; null: no taper
  static final ThreadLocal<int[]> WBUF = ThreadLocal.withInitial(() -> new int[400*101]);
  static boolean PLIMIT = false; static double LMIN = 0, SDROP = 3.0; static boolean PSCORE_TEST = false; static double[] AREA;   // JUMP_LIMIT 'stress'
  static boolean LANDMIN = false;   // LANDING_RECEIVER 'minimum'
  static int[][][] RUN; static boolean[][] RUNOK; static int RECV_MAX = 1;   // RUN[j][e]: the receivers scored for a landing on j continuing in direction e (one shared array when just j); RUNOK: all have stiffness
  static long CUMJUMP_M = Long.MAX_VALUE;   // the most a rupture may jump in total, metres (the sum of its jumps' near.csv distances); no limit by default
  static int[][][] candM;           // candM[s][d][q/3]: the jump distance (near.csv, metres) of cand[s][d]'s entry q; 0 at a junction
  static double[][] U;                 // unit forward (increasing index) travel vector of each subsection
  static int[] pidx; static float[][] KP;   // fault section index; Kagan angle between fault sections (one mechanism each)
  static int[][] srcPos;            // srcPos[j] -> sparse: for receiver j, arrays below
  static int[][] recSrc; static float[][][] recDat; static int[] recL;
  static int[][][] cand;            // cand[s][d] -> flattened (j, e, kind) triples; d: 0 = +1, 1 = -1; kind: 1 short path, 2 path tested
  static boolean[] inSubset;
  static AtomicLong nTests = new AtomicLong(), nPass = new AtomicLong(), nEmit = new AtomicLong();
  static long maxEmit; static long deadline;

  static double[] sub(double[] a, double[] b) { return new double[]{a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
  static double ang(double[] a, double[] b) { double na = Math.sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]), nb = Math.sqrt(b[0]*b[0]+b[1]*b[1]+b[2]*b[2]);
    double c = (a[0]*b[0]+a[1]*b[1]+a[2]*b[2])/(na*nb); return Math.toDegrees(Math.acos(Math.max(-1, Math.min(1, c)))); }
  static double norm(double[] a) { return Math.sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]); }
  static double[] travel(int s, int d) { double[] v = sub(Ex[s], Sx[s]); if (d==1) { v[0]=-v[0]; v[1]=-v[1]; v[2]=-v[2]; } return v; }
  static double[] lead(int s, int d) { return d==0 ? Ex[s] : Sx[s]; }
  static double[] trail(int s, int d) { return d==0 ? Sx[s] : Ex[s]; }

  public static void main(String[] a) throws Exception {
    // args: dir subset|all maxRuptures threads minutes out.bin|none muMax distKm thrMPa maxTurnDeg [closest|all|beststress|bestpair] [minPerFault] [maxKaganDeg] [global 1|0] [noindirect 1|0] [tolKm] [stiffDir] [totalJumpKm] [taperFrom] [cff|shear_or_unclamping] [distance|stress P_MIN SDROP areas.csv coulomb|stress_test] [subsection|minimum]
    // (with 'distance', args 21-24 are placeholders, e.g. 0 0 none coulomb, when arg 25 is given)
    // taperFrom: the friction from which each value's weight in the pooled median falls linearly to 0 at muMax (0 or absent: no taper)
    // distKm: the farthest single jump (candidate landings); totalJumpKm: the most a rupture may jump in total (0 or absent: no limit)
    // dir: the geometry cache (geom2, near, contacts, edge_gaps, kagan, mech); stiffDir: the stiffness cache (stiff_*.bin; default dir)
    String dir = a[0]; String subsetFile = a[1]; maxEmit = Long.parseLong(a[2]); int nth = Integer.parseInt(a[3]);
    deadline = System.currentTimeMillis() + (long)(Double.parseDouble(a[4])*60000); String outFile = a[5];
    DIST = Double.parseDouble(a[7]); THR = Double.parseDouble(a[8]); MAXTURN = Double.parseDouble(a[9]);
    if (a.length > 10) CONNECTION = a[10]; if (a.length > 11) MINPER = Integer.parseInt(a[11]); if (a.length > 12) MAXKAGAN = Double.parseDouble(a[12]); if (a.length > 13) GLOBAL = !a[13].equals("0"); if (a.length > 14) NOINDIRECT = !a[14].equals("0"); if (a.length > 15) TOL = Double.parseDouble(a[15]); String stiffDir = a.length > 16 ? a[16] : dir; if (a.length > 17 && Double.parseDouble(a[17]) > 0) CUMJUMP_M = Math.round(Double.parseDouble(a[17])*1000);
    if (a.length > 20 && a[20].equals("stress")) { PLIMIT = true; CUMJUMP_M = Long.MAX_VALUE;
      double pmin = Double.parseDouble(a[21]); if (!(pmin > 0 && pmin <= 1)) throw new IllegalArgumentException("P_MIN must be in (0, 1]: "+a[21]);
      LMIN = Math.log10(pmin); SDROP = Double.parseDouble(a[22]);
      List<String> al = java.nio.file.Files.readAllLines(new File(a[23]).toPath()); List<Double> av = new ArrayList<>();
      for (String l : al.subList(1, al.size())) if (!l.isBlank()) { String[] t = l.split(","); if (Integer.parseInt(t[0]) != av.size()) throw new IllegalStateException("section areas out of order at "+t[0]); av.add(Double.parseDouble(t[1])); }
      AREA = av.stream().mapToDouble(Double::doubleValue).toArray();
      if (a.length > 24) { if (a[24].equals("stress_test")) PSCORE_TEST = true; else if (!a[24].equals("coulomb")) throw new IllegalArgumentException("P score must be coulomb or stress_test: "+a[24]); } }
    else if (a.length > 20 && !a[20].equals("distance")) throw new IllegalArgumentException("jump limit must be distance or stress: "+a[20]);
    if (a.length > 25) { if (a[25].equals("minimum")) LANDMIN = true; else if (!a[25].equals("subsection"))
      throw new IllegalArgumentException("landing receiver must be subsection or minimum: "+a[25]); }
    System.out.println("connection: "+CONNECTION+"; at least "+MINPER+" subsections per fault (or all of a smaller fault); Kagan angle at a switch <= "+MAXKAGAN+(GLOBAL ? "; direction and Kagan checked against every subsection so far" : "")+(NOINDIRECT ? "; no indirect paths (non-consecutive faults may not touch)" : "")+"; mapping tolerance "+TOL+" km (junctions, touching)");
    System.out.println("single jump <= "+DIST+" km"+(CUMJUMP_M < Long.MAX_VALUE ? "; total jump distance <= "+(CUMJUMP_M/1000.0)+" km (a junction jump counts 0)" : "; no total jump limit"));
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
    if (a.length > 19) { if (a[19].equals("shear_or_unclamping")) RULE = 1; else if (!a[19].equals("cff"))
      throw new IllegalArgumentException("rule must be cff or shear_or_unclamping: "+a[19]); }
    if (PLIMIT) {
      System.out.println("jump limit: product of P = min(1, slip so far x "+(PSCORE_TEST && RULE == 1 ? "stress-test score" : "Coulomb score")+" / "+SDROP+" MPa) >= "+Math.pow(10, LMIN)+" (log10 "+LMIN+"; a junction P = 1)"); }
    if (RULE == 1) {
      System.out.println("stress test: median shear change or median unclamping >= "+THR+" MPa over the landing subsection's patches, in both models (friction not used)"); }
    else System.out.println("stress test: pooled median dCFF >= "+THR+" MPa in both models");
    if (LANDMIN) System.out.println("landing receivers: the first "+MINPER+" subsections of the landing fault in the direction of travel (fewer where it ends), pooled");
    // geometry
    List<String[]> G = new ArrayList<>();
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/geom2.csv"))) { br.readLine(); String l; while ((l=br.readLine())!=null) G.add(l.split(",")); }
    n = G.size(); parent = new int[n]; C = new double[n][]; Sx = new double[n][]; Ex = new double[n][]; prevS = new int[n]; nextS = new int[n];
    for (String[] t : G) { int i = Integer.parseInt(t[0]); parent[i] = Integer.parseInt(t[1]);
      C[i] = new double[]{Double.parseDouble(t[3]),Double.parseDouble(t[4]),Double.parseDouble(t[5])};
      Sx[i] = new double[]{Double.parseDouble(t[6]),Double.parseDouble(t[7]),Double.parseDouble(t[8])};
      Ex[i] = new double[]{Double.parseDouble(t[9]),Double.parseDouble(t[10]),Double.parseDouble(t[11])}; }
    if (PLIMIT && AREA.length != n) throw new IllegalStateException("section areas: "+AREA.length+" rows for "+n+" subsections");
    for (int i=0;i<n;i++) { prevS[i] = (i>0 && parent[i-1]==parent[i]) ? i-1 : -1; nextS[i] = (i<n-1 && parent[i+1]==parent[i]) ? i+1 : -1; }
    parentSize = new int[n]; { Map<Integer,Integer> ps = new HashMap<>(); for (int i=0;i<n;i++) ps.merge(parent[i],1,Integer::sum);
      for (int i=0;i<n;i++) parentSize[i] = ps.get(parent[i]); }
    inSubset = new boolean[n]; Arrays.fill(inSubset, true);
    if (!subsetFile.equals("all")) { Arrays.fill(inSubset, false); Set<Integer> ps = new HashSet<>();
      for (String l : java.nio.file.Files.readAllLines(new File(subsetFile).toPath())) if (!l.isBlank()) ps.add(Integer.parseInt(l.trim()));
      for (int i=0;i<n;i++) inSubset[i] = ps.contains(parent[i]); }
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
    LongSet seen = new LongSet(1<<24);
    DataOutputStream out = outFile.equals("none") ? null : new DataOutputStream(new BufferedOutputStream(new FileOutputStream(outFile), 1<<20));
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
    ex.shutdown(); if (out != null) out.close();
    System.out.printf("starts done %d/%d; emitted %d, unique %d; jump tests %d, passed %d; %.0f s%n", Math.min(nextStart.get(),2*n), 2*n,
        nEmit.get(), nUnique.get(), nTests.get(), nPass.get(), (System.currentTimeMillis()-t0)/1000.0);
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

  // the stress test's score for one model: >= THR passes (RULE 0: the pooled dCFF median; RULE 1: the larger of the two medians)
  // over receivers run (their patches pooled as one receiver's)
  static double score(int[] run, int[] src, int ns, double[] T, double[] S, double[] pool) {
    if (RULE == 0) return pooledMedian(run, src, ns, T, S, pool);
    int L = accumulate(run, src, ns, T, S);
    for (int l=0;l<L;l++) pool[l] = T[l];                 // shear
    double sh = median(pool, L);
    for (int l=0;l<L;l++) pool[l] = -S[l];                // unclamping (sigma + in compression)
    double un = median(pool, L);
    return Math.max(sh, un); }
  // the sums over the sources of each receiver patch's (tau, sigma), receivers' patches one after another; returns the patch count
  static int accumulate(int[] run, int[] src, int ns, double[] T, double[] S) {
    int o = 0;
    for (int j : run) { int L = recL[j]; Arrays.fill(T,o,o+L,0); Arrays.fill(S,o,o+L,0);
      for (int q=0;q<ns;q++) { int p = srcPos[j][src[q]]; if (p < 0) continue; float[] v = recDat[j][p];
        for (int l=0;l<L;l++) { T[o+l]+=v[l]; S[o+l]+=v[L+l]; } }
      o += L; }
    return o; }
  // pooled median over patches x friction of the dCFF on the receivers from the given sources
  static double pooledMedian(int[] run, int[] src, int ns, double[] T, double[] S, double[] pool) {
    int L = accumulate(run, src, ns, T, S);
    int N = L*NMU;
    for (int l=0;l<L;l++) for (int m=0;m<NMU;m++) pool[l*NMU+m] = T[l] - 0.01*m*S[l];
    return WT == null ? median(pool, N) : wmedian(pool, N, L);
  }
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
    LongSet seen; DataOutputStream out; AtomicLong nUnique;
    ArrayDeque<Map<Integer, List<double[]>>> plans = new ArrayDeque<>();   // 'bestpair': per cluster, departure -> its jumps
    Walker(LongSet seen, DataOutputStream out, AtomicLong nUnique) { this.seen = seen; this.out = out; this.nUnique = nUnique; }
    void start(int s0, int d0) { len = 0; cumM = 0; lp = 0; pdir[0] = d0; path[len++] = s0; visitedParent[parent[s0]] = true; explore(s0, d0, 1); visitedParent[parent[s0]] = false; }
    void emit() {
      nEmit.incrementAndGet();
      int[] srt = Arrays.copyOf(path, len); Arrays.sort(srt);
      long h1 = 1469598103934665603L, h2 = 0x9E3779B97F4A7C15L;
      for (int v : srt) { h1 = (h1 ^ v) * 1099511628211L; h2 = Long.rotateLeft(h2 ^ (v * 0xC2B2AE3D27D4EB4FL), 31) * 0x165667B19E3779F9L; }
      if (seen.add(h1 ^ Long.rotateLeft(h2, 17))) { nUnique.incrementAndGet();
        if (out != null) synchronized (out) { try { out.writeShort(len); for (int q=0;q<len;q++) out.writeShort(path[q]); } catch (IOException e) { throw new UncheckedIOException(e); } } }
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
    double scoreDirs(int[] cl, int j, int plen, double[] ve, double[] lpe) {
      boolean[] okE = new boolean[2]; boolean[] has = new boolean[2];
      for (int r=0; r<cl.length; r+=3) if (cl[r]==j) { int e = cl[r+1]; has[e] = true; if (!okE[e] && RUNOK[j][e] && globalOK(j, e, plen)) okE[e] = true; }
      ve[0] = ve[1] = lpe[0] = lpe[1] = Double.NaN;
      for (int e=0;e<2;e++) { if (!okE[e]) continue;
        if (e == 1 && okE[0] && RUN[j][1] == RUN[j][0]) { ve[1] = ve[0]; continue; }
        int[] r = RUN[j][e]; double m1 = score(r, path, plen, T, S, pool);
        double m2 = m1 < THR ? 0 : (plen > 1 ? score(r, path, plen-1, T, S, pool) : -Double.MAX_VALUE);   // no model 2 after one subsection: fails
        ve[e] = Math.min(m1, m2); }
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
            if (!PLIMIT && cumM + candM[x][d][q/3] > CUMJUMP_M) continue;   // beyond the rupture's remaining jump budget
            boolean anyE = false; for (int r=0; r<cand_.length; r+=3) if (cand_[r]==j && RUNOK[j][cand_[r+1]] && globalOK(j, cand_[r+1], len)) anyE = true;
            if (!anyE) continue;
            nTests.incrementAndGet();
            double[] ve = new double[2], lpe = new double[2]; double v = scoreDirs(cand_, j, len, ve, lpe); sc.put(j, v);
            if (v >= THR) { double[] b = best.get(parent[j]); if (b == null || v > b[2]) best.put(parent[j], new double[]{x, j, v, ve[0], ve[1], lpe[0], lpe[1]}); } } }
        int nx = d==0 ? nextS[x] : prevS[x]; if (nx < 0 || !inSubset[nx]) break;
        pdir[len] = d; path[len++] = nx; x = nx; cl++; }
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
        for (int q=0;q<plen;q++) { int pq = parent[path[q]]; if (pq != cur && touching.contains((long)pq*1000003L+parent[j])) return false; } }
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
      if (nx >= 0 && inSubset[nx]) { pdir[len] = d; path[len++] = nx; explore(nx, d, clen+1); len--; }
      if (!clusterOK) return;                     // no switch before the cluster has its minimum
      int[] cl = cand[s][d];
      if (CONNECTION.equals("bestpair")) {          // jumps planned on entering this fault
        List<double[]> js = plans.peek().get(s); if (js == null) return;
        for (double[] je : js) { int j = (int)je[0], e = (int)je[1]; if (visitedParent[parent[j]] || !globalOK(j, e, len)) continue; nPass.incrementAndGet();
          if (PLIMIT) { double lp0 = lp; lp += je[2]; pdir[len] = e; path[len++] = j; visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; lp = lp0; continue; }
          long dm = (long)je[2]; cumM += dm; pdir[len] = e; path[len++] = j; visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; }
        return;
      }
      if (CONNECTION.equals("beststress")) {        // per landing fault: only the best-stressed passing subsection
        Map<Integer, double[]> bestJ = new HashMap<>();   // parent -> {j, score, score per direction (2), log10 P per direction (2)}
        Map<Integer, Double> scoreJ = new HashMap<>();
        for (int q=0; q<cl.length; q+=3) { int j = cl[q]; if (visitedParent[parent[j]] || recL[j]==0 || scoreJ.containsKey(j)) continue;
          if (!PLIMIT && cumM + candM[s][d][q/3] > CUMJUMP_M) continue;
          boolean anyE = false; for (int r=0; r<cl.length; r+=3) if (cl[r]==j && RUNOK[j][cl[r+1]] && globalOK(j, cl[r+1], len)) anyE = true;
          if (!anyE) continue;
          nTests.incrementAndGet();
          double[] ve = new double[2], lpe = new double[2]; double sc = scoreDirs(cl, j, len, ve, lpe); scoreJ.put(j, sc);
          if (sc >= THR) { double[] b = bestJ.get(parent[j]); if (b == null || sc > b[1]) bestJ.put(parent[j], new double[]{j, sc, ve[0], ve[1], lpe[0], lpe[1]}); } }
        for (double[] b : bestJ.values()) { int j = (int)b[0]; nPass.incrementAndGet();
          for (int q=0; q<cl.length; q+=3) if (cl[q] == j) { int e = cl[q+1], dm = candM[s][d][q/3]; if (!(b[2+e] >= THR) || !globalOK(j, e, len)) continue;
            if (PLIMIT) { boolean jn = cl[q+2] == 1; if (!jn && lp + b[4+e] < LMIN) continue; double lp0 = lp; lp += jn ? 0 : b[4+e];
              pdir[len] = e; path[len++] = j; visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; lp = lp0; continue; }
            cumM += dm; pdir[len] = e; path[len++] = j; visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; } }
        return;
      }
      for (int q=0; q<cl.length; q+=3) { int j = cl[q], e = cl[q+1], dm = candM[s][d][q/3]; if (visitedParent[parent[j]] || !RUNOK[j][e]) continue;
        if (!PLIMIT && cumM + dm > CUMJUMP_M) continue;
        if (!globalOK(j, e, len)) continue;
        nTests.incrementAndGet();
        int[] rv = RUN[j][e]; double m1 = score(rv, path, len, T, S, pool); if (m1 < THR) continue;
        double m2 = len > 1 ? score(rv, path, len-1, T, S, pool) : -Double.MAX_VALUE; if (m2 < THR) continue;   // (fails at any THR)
        double inc = 0; if (PLIMIT && cl[q+2] != 1) { inc = jumpLp(j, e, len, Math.min(m1, m2)); if (lp + inc < LMIN) continue; }
        nPass.incrementAndGet();
        if (PLIMIT) { double lp0 = lp; lp += inc; pdir[len] = e; path[len++] = j; visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; lp = lp0; continue; }
        cumM += dm; pdir[len] = e; path[len++] = j; visitedParent[parent[j]] = true; explore(j, e, 1); visitedParent[parent[j]] = false; len--; cumM -= dm; }
    }
  }
  // open-addressing set of 64-bit hashes (0 reserved), grows
  static class LongSet { long[] t; int size; LongSet(int cap) { t = new long[cap]; }
    synchronized boolean add(long h) { if (h == 0) h = 1; if (size*2 > t.length) grow();
      int m = t.length-1, i = (int)(h ^ (h>>>32)) & m; while (t[i] != 0) { if (t[i] == h) return false; i = (i+1) & m; } t[i] = h; size++; return true; }
    void grow() { long[] o = t; t = new long[o.length*2]; size = 0; for (long h : o) if (h != 0) { int m=t.length-1, i=(int)(h^(h>>>32)) & m; while (t[i]!=0) i=(i+1)&m; t[i]=h; size++; } } }
}
