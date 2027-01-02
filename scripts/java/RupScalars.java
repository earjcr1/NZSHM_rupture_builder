// The report's rupture histograms from every rupture of a large rupture set (2026-12-07): OpenSHA's rupture scalars
// (RupHistogramPlots' HistScalar values: length, magnitude, jumps, rake and azimuth changes, ...), computed one rupture
// at a time and kept as numbers only, so that a set too large for the report's memory (3.6 M ruptures) still gets full
// histograms; the report itself is then built from a random sample (ExportRupSet's sample) and reads these (Report.java,
// --full-scalars). Also the report's summary-table rows for the full set (counts, ranges, ruptures unique against the
// comparison set).
// Args: reference.zip ruptures.bin out.bin threads [compare 1|0]: the set is built from Build's ruptures.bin on the
// reference's sections and scaling, exactly as ExportRupSet builds it; with compare 1 the reference is also the
// comparison set for the unique-rupture counts. (2027-01-02) In place of ruptures.bin, an OpenSHA rupture set (.zip),
// taken as it is (its own sections and magnitudes): for a further set in the report's histograms (Report.java
// --extra-scalars).
// out.bin (DataOutputStream): int nScalars, then per scalar UTF name, int n, n doubles; int nRows, then per row UTF key,
// UTF primary column, UTF comparison column ("" if none).
import java.io.*; import java.util.*; import java.util.concurrent.*; import java.util.concurrent.atomic.*;
import org.opensha.sha.earthquake.faultSysSolution.FaultSystemRupSet;
import org.opensha.sha.earthquake.faultSysSolution.reports.plots.RupHistogramPlots;
import org.opensha.sha.earthquake.faultSysSolution.reports.plots.RupHistogramPlots.HistScalar;
import org.opensha.sha.earthquake.faultSysSolution.ruptures.ClusterRupture;
import org.opensha.sha.earthquake.faultSysSolution.ruptures.util.SectionDistanceAzimuthCalculator;
public class RupScalars {
  static long[] key(List<Integer> s) {   // order-free 128-bit key of a rupture's subsections
    int[] a = s.stream().mapToInt(Integer::intValue).toArray(); Arrays.sort(a);
    long h1 = 1469598103934665603L, h2 = 0x9E3779B97F4A7C15L;
    for (int v : a) { h1 = (h1 ^ v) * 1099511628211L; h2 = Long.rotateLeft(h2 ^ (v * 0xC2B2AE3D27D4EB4FL), 31) * 0x165667B19E3779F9L; }
    return new long[]{h1, h2}; }
  record Key(long a, long b) {}
  public static void main(String[] a) throws Exception {
    FaultSystemRupSet ref = FaultSystemRupSet.load(new File(a[0]));
    FaultSystemRupSet rs = a[1].endsWith(".zip") ? FaultSystemRupSet.load(new File(a[1]))   // (2027-01-02) an OpenSHA rupture set as it is
        : ExportRupSet.build(ref, ExportRupSet.readBin(new File(a[1])));
    int nth = Integer.parseInt(a[3]), n = rs.getNumRuptures();
    SectionDistanceAzimuthCalculator dac = new SectionDistanceAzimuthCalculator(rs.getFaultSectionDataList());
    HistScalar[] sc = RupHistogramPlots.RUP_SET_SCALARS;
    double[][] v = new double[sc.length][n];
    long t0 = System.currentTimeMillis();
    for (boolean parallel : new boolean[] {true, false}) {   // scalars OpenSHA computes in parallel, then the others one by one
      List<Integer> ks = new ArrayList<>(); for (int k=0;k<sc.length;k++) if (sc[k].isParallel() == parallel) ks.add(k);
      if (ks.isEmpty()) continue;
      int threads = parallel ? nth : 1; AtomicInteger next = new AtomicInteger(); AtomicInteger done = new AtomicInteger();
      ExecutorService ex = Executors.newFixedThreadPool(threads); List<Future<?>> fs = new ArrayList<>();
      for (int t=0;t<threads;t++) fs.add(ex.submit(() -> { int r;
        while ((r = next.getAndAdd(1000)) < n) for (int q=r; q<Math.min(n, r+1000); q++) {
          ClusterRupture c = ClusterRupture.forOrderedSingleStrandRupture(rs.getFaultSectionDataForRupture(q), dac);
          for (int k : ks) v[k][q] = sc[k].getValue(q, rs, c, dac);
          int d = done.incrementAndGet(); if (d % 500000 == 0) System.out.printf("%,d of %,d ruptures (%s), %.0f s%n", d, n, parallel ? "parallel scalars" : "the others", (System.currentTimeMillis()-t0)/1000.0); }
        return null; }));
      for (Future<?> f : fs) f.get(); ex.shutdown();
    }
    // summary rows, as ReportPageGen's header table formats them
    List<String[]> rows = new ArrayList<>();
    double mlo = Double.MAX_VALUE, mhi = -Double.MAX_VALUE, llo = Double.MAX_VALUE, lhi = -Double.MAX_VALUE; int slo = Integer.MAX_VALUE, shi = 0;
    for (int r=0;r<n;r++) { double m = rs.getMagForRup(r), l = rs.getLengthForRup(r)*1e-3; int s = rs.getSectionsIndicesForRup(r).size();
      mlo = Math.min(mlo, m); mhi = Math.max(mhi, m); llo = Math.min(llo, l); lhi = Math.max(lhi, l); slo = Math.min(slo, s); shi = Math.max(shi, s); }
    java.text.DecimalFormat two = new java.text.DecimalFormat("0.00"), pct = new java.text.DecimalFormat("0.00%");
    rows.add(new String[]{"Num Ruptures", String.format("%,d", n), ""});
    if (a.length > 4 && a[4].equals("1")) {
      FaultSystemRupSet cmp = ref; int nc = cmp.getNumRuptures();
      Set<Key> ck = new HashSet<>(), pk = new HashSet<>();
      for (int r=0;r<nc;r++) { long[] k = key(cmp.getSectionsIndicesForRup(r)); ck.add(new Key(k[0], k[1])); }
      int pu = 0; for (int r=0;r<n;r++) { long[] k = key(rs.getSectionsIndicesForRup(r)); Key kk = new Key(k[0], k[1]); pk.add(kk); if (!ck.contains(kk)) pu++; }
      int cu = 0; for (Key k : ck) if (!pk.contains(k)) cu++;
      rows.add(new String[]{"Num Unique Ruptures", String.format("%,d (%s)", pu, pct.format((double) pu/n)), String.format("%,d (%s)", cu, pct.format((double) cu/nc))});
    }
    rows.add(new String[]{"Magnitude Range", "["+two.format(mlo)+","+two.format(mhi)+"]", ""});
    rows.add(new String[]{"Length Range", "["+two.format(llo)+","+two.format(lhi)+"] km", ""});
    rows.add(new String[]{"Rupture Section Count Range", "["+slo+","+shi+"]", ""});
    try (DataOutputStream out = new DataOutputStream(new BufferedOutputStream(new FileOutputStream(a[2]), 1<<20))) {
      out.writeInt(sc.length);
      for (int k=0;k<sc.length;k++) { out.writeUTF(sc[k].name()); out.writeInt(n); for (int r=0;r<n;r++) out.writeDouble(v[k][r]); }
      out.writeInt(rows.size()); for (String[] row : rows) { out.writeUTF(row[0]); out.writeUTF(row[1]); out.writeUTF(row[2]); }
    }
    System.out.printf("%d scalars for %,d ruptures written to %s; %.0f s%n", sc.length, n, a[2], (System.currentTimeMillis()-t0)/1000.0);
  }
}
