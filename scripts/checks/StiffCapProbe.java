// Probe of Stiff.java's cap detection (2026-12-07, the checks). Stiff decides whether a source -> receiver pair needs the
// patch-pair cap by testing every 4th friction value (0, 0.04, ..., 0.96) and 1.0; pairs it finds unbound are stored as
// plain (tau, sigma) sums. Whether a patch pair binds at friction mu is the sign of a quadratic in mu, so it can bind on a
// short interval between the tested values only. This probe recomputes the given receivers' pairs, tests every friction
// value of the grid, and for each pair Stiff stores uncapped but should cap, the largest error in a receiver patch's
// summed dCFF (MPa per m of source slip) at any friction value. The pooled median moves by at most that much per pair.
// Args: fault_sections.geojson SOURCE_RADIUS_KM threads receivers out.csv
//   receivers: comma-separated subsection ids, or a file of ids (one per line).
// out.csv: one row per missed pair: receiver, source, centroid distance km, patches bound, max error MPa/m.
import java.io.*; import java.util.*; import java.util.concurrent.*; import java.util.concurrent.atomic.*;
import org.opensha.sha.faultSurface.*;
import org.opensha.sha.earthquake.faultSysSolution.ruptures.util.*;
import org.opensha.sha.simulators.stiffness.*; import org.opensha.sha.simulators.stiffness.SubSectStiffnessCalculator.*;
public class StiffCapProbe {
  static final int NM = 101; static double mu(int m) { return 0.01*m; }
  public static void main(String[] a) throws Exception {
    List<GeoJSONFaultSection> s = GeoJSONFaultReader.readFaultSections(new File(a[0]));
    double R = Double.parseDouble(a[1]); int nth = Integer.parseInt(a[2]);
    List<Integer> recs = new ArrayList<>();
    File rf = new File(a[3]);
    if (rf.exists()) { for (String l : java.nio.file.Files.readAllLines(rf.toPath())) if (!l.isBlank()) recs.add(Integer.parseInt(l.trim())); }
    else for (String t : a[3].split(",")) recs.add(Integer.parseInt(t.trim()));
    int n = s.size();
    SubSectStiffnessCalculator calc = new SubSectStiffnessCalculator(s, 2d, 3e4, 3e4, 0.5, PatchAlignment.FILL_OVERLAP, 1d);
    List<List<PatchLocation>> P = new ArrayList<>(); double[][] c = new double[n][3];
    for (int i=0;i<n;i++) { List<PatchLocation> p = calc.getPatches(s.get(i)); P.add(p);
      for (PatchLocation q : p) for (int k=0;k<3;k++) c[i][k]+=q.patch.center[k]/p.size(); }
    AtomicInteger next = new AtomicInteger(); AtomicLong nPairs = new AtomicLong(), nCap4 = new AtomicLong();
    List<String> rows = Collections.synchronizedList(new ArrayList<>());
    ExecutorService ex = Executors.newFixedThreadPool(nth); List<Future<?>> fs = new ArrayList<>();
    long t0 = System.currentTimeMillis();
    for (int th=0; th<nth; th++) fs.add(ex.submit(() -> { int k;
      while ((k = next.getAndIncrement()) < recs.size()) {
        int j = recs.get(k); List<PatchLocation> rp = P.get(j); int L = rp.size();
        double[] sT = new double[L], sS = new double[L];
        for (int l=0;l<L;l++) { double[] st = StiffnessCalc.calcStiffness(3e4, 3e4, rp.get(l).patch, rp.get(l).patch); sS[l]=st[0]; sT[l]=st[1]; }
        for (int i=0;i<n;i++) {
          if (i==j) continue;
          double d = Math.sqrt(Math.pow(c[i][0]-c[j][0],2)+Math.pow(c[i][1]-c[j][1],2)+Math.pow(c[i][2]-c[j][2],2))/1000;
          if (d > R) continue;
          List<PatchLocation> sp = P.get(i); int K = sp.size();
          double[][] pt = new double[L][K], ps = new double[L][K]; boolean[][] ok = new boolean[L][K];
          boolean cap4 = false, capAll = false; int bound = 0;
          for (int l=0;l<L;l++) for (int q=0;q<K;q++) {
            double[] st = StiffnessCalc.calcStiffness(3e4, 3e4, sp.get(q).patch, rp.get(l).patch);
            if (st == null || Double.isNaN(st[0]) || Double.isNaN(st[1])) continue;
            pt[l][q]=st[1]; ps[l][q]=st[0]; ok[l][q]=true;
            if (!cap4) for (int m=0;m<NM;m+=4) { double cff = st[1]-mu(m)*st[0], cp = Math.abs(sT[l]-mu(m)*sS[l]);
              if (Math.abs(cff) > cp) { cap4 = true; break; } }
            if (!cap4) { double cff = st[1]-mu(NM-1)*st[0], cp = Math.abs(sT[l]-mu(NM-1)*sS[l]); if (Math.abs(cff) > cp) cap4 = true; }
            boolean b = false;
            for (int m=0;m<NM;m++) { double cff = st[1]-mu(m)*st[0], cp = Math.abs(sT[l]-mu(m)*sS[l]); if (Math.abs(cff) > cp) { b = true; break; } }
            if (b) { capAll = true; bound++; }
          }
          nPairs.incrementAndGet(); if (cap4) nCap4.incrementAndGet();
          if (capAll && !cap4) {                     // Stiff stores this pair uncapped: its error at each patch and friction
            double err = 0;
            for (int l=0;l<L;l++) for (int m=0;m<NM;m++) { double cp = Math.abs(sT[l]-mu(m)*sS[l]), raw = 0, capd = 0;
              for (int q=0;q<K;q++) if (ok[l][q]) { double cff = pt[l][q]-mu(m)*ps[l][q]; raw += cff; capd += Math.max(-cp, Math.min(cp, cff)); }
              err = Math.max(err, Math.abs(raw - capd)); }
            rows.add(j+","+i+","+String.format("%.2f", d)+","+bound+","+String.format("%.6g", err));
          }
        }
      } return null; }));
    for (Future<?> f : fs) f.get(); ex.shutdown();
    try (PrintWriter w = new PrintWriter(a[4])) { w.println("receiver,source,dist_km,patch_pairs_bound,max_err_mpa_per_m"); for (String r : rows) w.println(r); }
    System.out.printf("receivers %d, pairs %,d, capped as Stiff tests %,d, capped but stored uncapped %d; %.0f s%n",
        recs.size(), nPairs.get(), nCap4.get(), rows.size(), (System.currentTimeMillis()-t0)/1000.0);
  }
}
