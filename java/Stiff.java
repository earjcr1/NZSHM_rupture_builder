// Rupture builder, step 2 (2026-12-07). Args: geojson dir SOURCE_RADIUS_KM threads D_KM tag. per source->receiver subsection pair, each receiver patch's summed stress change from 1 m of
// slip on every source patch (OpenSHA: 2 km FILL_OVERLAP patches, lambda = mu = 3e4 MPa, sigma positive in compression).
// The patch-pair CFF cap of OpenSHA's rupture builder (1 x the receiving patch's self-stiffness CFF) is applied at each
// friction value of the grid 0..1.0 (step 0.01): pairs where it never binds are stored as (sum tau, sum sigma) per
// receiver patch; pairs where it binds anywhere store the capped CFF sum per receiver patch and friction value.
import java.io.*; import java.util.*; import java.util.concurrent.*; import java.util.concurrent.atomic.*;
import org.opensha.sha.faultSurface.*;
import org.opensha.sha.earthquake.faultSysSolution.ruptures.util.*;
import org.opensha.sha.simulators.stiffness.*; import org.opensha.sha.simulators.stiffness.SubSectStiffnessCalculator.*;
public class Stiff {
  static final int NM = 101; static double mu(int m) { return 0.01*m; }
  public static void main(String[] a) throws Exception {
    List<GeoJSONFaultSection> s = GeoJSONFaultReader.readFaultSections(new File(a[0]));
    String dir = a[1]; double R = Double.parseDouble(a[2]); int nth = Integer.parseInt(a[3]); double D = Double.parseDouble(a[4]);
    String tag = a[5];                                   // file name tag of this batch: stiff_<tag>_<thread>.bin
    int n = s.size();
    SubSectStiffnessCalculator calc = new SubSectStiffnessCalculator(s, 2d, 3e4, 3e4, 0.5, PatchAlignment.FILL_OVERLAP, 1d);
    List<List<PatchLocation>> P = new ArrayList<>(); double[][] c = new double[n][3];
    for (int i=0;i<n;i++) { List<PatchLocation> p = calc.getPatches(s.get(i)); P.add(p);
      for (PatchLocation q : p) for (int k=0;k<3;k++) c[i][k]+=q.patch.center[k]/p.size(); }
    // receivers: every subsection within 15 km of another fault's (near.csv)
    boolean[] isRec = new boolean[n];
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/near.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(","); if (Double.parseDouble(t[2]) > D) continue;
        isRec[Integer.parseInt(t[0])]=true; isRec[Integer.parseInt(t[1])]=true; } }
    boolean[] done = new boolean[n]; File rf = new File(dir+"/receivers.txt");   // receivers already computed
    if (rf.exists()) for (String l : java.nio.file.Files.readAllLines(rf.toPath())) if (!l.isBlank()) done[Integer.parseInt(l.trim())] = true;
    List<Integer> recs = new ArrayList<>(); for (int j=0;j<n;j++) if (isRec[j] && !done[j]) recs.add(j);
    System.out.println("receivers to compute: "+recs.size()+" (already done: "+java.util.stream.IntStream.range(0,n).filter(x->done[x]).count()+")");
    AtomicInteger next = new AtomicInteger(), nNull = new AtomicInteger(), nCapPairs = new AtomicInteger(); AtomicLong nPairs = new AtomicLong();
    ExecutorService ex = Executors.newFixedThreadPool(nth); List<Future<?>> fs = new ArrayList<>();
    long t0 = System.currentTimeMillis();
    for (int th=0; th<nth; th++) { final int T = th; fs.add(ex.submit(() -> {
      try (DataOutputStream out = new DataOutputStream(new BufferedOutputStream(new FileOutputStream(dir+"/stiff_"+tag+"_"+T+".bin"), 1<<20))) {
        int k;
        while ((k = next.getAndIncrement()) < recs.size()) {
          int j = recs.get(k); List<PatchLocation> rp = P.get(j); int L = rp.size();
          double[] sT = new double[L], sS = new double[L];      // self stiffness (tau, sigma) per receiver patch
          for (int l=0;l<L;l++) { double[] st = StiffnessCalc.calcStiffness(3e4, 3e4, rp.get(l).patch, rp.get(l).patch); sS[l]=st[0]; sT[l]=st[1]; }
          for (int i=0;i<n;i++) {
            if (i==j) continue;
            double d = Math.sqrt(Math.pow(c[i][0]-c[j][0],2)+Math.pow(c[i][1]-c[j][1],2)+Math.pow(c[i][2]-c[j][2],2))/1000;
            if (d > R) continue;
            List<PatchLocation> sp = P.get(i); int K = sp.size();
            double[] tau = new double[L], sig = new double[L]; double[][] cap = null; boolean capped = false;
            double[][] pt = new double[L][K], ps = new double[L][K];
            for (int l=0;l<L;l++) for (int q=0;q<K;q++) {
              double[] st = StiffnessCalc.calcStiffness(3e4, 3e4, sp.get(q).patch, rp.get(l).patch);
              if (st == null || Double.isNaN(st[0]) || Double.isNaN(st[1])) { nNull.incrementAndGet(); continue; }
              pt[l][q]=st[1]; ps[l][q]=st[0]; tau[l]+=st[1]; sig[l]+=st[0];
              if (!capped) for (int m=0;m<NM;m+=4) { double cff = st[1]-mu(m)*st[0], cp = Math.abs(sT[l]-mu(m)*sS[l]);
                if (Math.abs(cff) > cp) { capped = true; break; } }
              if (!capped) { double cff = st[1]-mu(NM-1)*st[0], cp = Math.abs(sT[l]-mu(NM-1)*sS[l]); if (Math.abs(cff) > cp) capped = true; }
            }
            if (capped) {                                          // exact: every friction value, every patch pair
              cap = new double[L][NM];
              for (int l=0;l<L;l++) for (int m=0;m<NM;m++) { double cp = Math.abs(sT[l]-mu(m)*sS[l]), sum = 0;
                for (int q=0;q<K;q++) { double cff = pt[l][q]-mu(m)*ps[l][q]; sum += Math.max(-cp, Math.min(cp, cff)); }
                cap[l][m] = sum; }
              nCapPairs.incrementAndGet();
            }
            out.writeInt(j); out.writeInt(i); out.writeInt(L); out.writeByte(capped ? 1 : 0);
            if (capped) { for (int l=0;l<L;l++) for (int m=0;m<NM;m++) out.writeFloat((float)cap[l][m]); }
            else { for (int l=0;l<L;l++) out.writeFloat((float)tau[l]); for (int l=0;l<L;l++) out.writeFloat((float)sig[l]); }
            nPairs.incrementAndGet();
          }
          if (k % 100 == 0) System.out.printf("%d/%d receivers, %d pairs, %d capped, %d null, %.0f s%n", k, recs.size(),
              nPairs.get(), nCapPairs.get(), nNull.get(), (System.currentTimeMillis()-t0)/1000.0);
        }
      } catch (IOException e) { throw new UncheckedIOException(e); }
    })); }
    for (Future<?> f : fs) f.get(); ex.shutdown();
    try (PrintWriter pw = new PrintWriter(new FileWriter(rf, true))) { for (int j : recs) pw.println(j); }   // only once all are written
    System.out.printf("done: %d receivers, %d pairs, %d capped, %d null patch pairs, %.0f s%n", recs.size(), nPairs.get(),
        nCapPairs.get(), nNull.get(), (System.currentTimeMillis()-t0)/1000.0);
  }
}
