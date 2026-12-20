// Rupture builder, step 2 (2026-12-07). Args: geojson dir SOURCE_RADIUS_KM threads D_KM tag. per source->receiver subsection pair, each receiver patch's summed stress change from 1 m of
// slip on every source patch (OpenSHA: 2 km FILL_OVERLAP patches, lambda = mu = 3e4 MPa, sigma positive in compression),
// stored as (sum tau, sum sigma) per receiver patch. No cap (2026-12-08, the user's choice): OpenSHA's rupture builder caps
// each patch pair's CFF at 1 x the receiving patch's self-stiffness CFF, at each friction value, which brings friction
// into the stored stresses; tested on the 387k fault model, leaving it out changed no rupture under either stress test
// (the scores are medians over patches, which near-field patch pairs barely move). Record format: j, i, L, a flag byte
// (always 0; 1 marked a capped pair in caches made before 2026-12-08), then L tau sums and L sigma sums.
// Grid north (2026-12-15): OpenSHA's SubSectStiffnessCalculator puts every patch centre into one UTM zone (the one at the
// centre of all the traces: 59 for NZ, central meridian 171 E) but orients each patch by its geographic strike, with no
// correction for grid convergence (~ dlon x sin(lat)). Away from the central meridian every patch was turned against
// the line joining it to its neighbours, by up to ~6 deg in NZ, and the same pair of faults gave stresses differing by
// tens of percent depending on where it lay (a 2 km collinear gap: 0.47 to 0.61 per m across NZ's extent; now
// 0.589 to 0.596). Stiff now gives each patch its grid strike (its upper edge's two corners projected into the same
// zone), keeping OpenSHA's centre, size, dip and rake. Left as it was: UTM's scale factor (distances up to ~0.4% long
// at NZ's edges). Checked by audit.py part E (the same pairs placed across the fault model's extent).
// Dip direction (2026-12-21): OpenSHA builds each patch's rectangle from its trace's direction, dipping to its right,
// whatever the section's DipDir; only the centre lies on the true surface (projected along DipDir). The NZ fault model
// gives traces either way round (1,194 of 2,325 subsections run with DipDir on their left, 1,142 of them dipping), so
// those patches were their mirror images about their centres: dipping the other way, the rake applied to that plane.
// Stiff now turns each patch whose right (grid strike + 90) lies more than 90 deg from DipDir (in grid azimuth) by
// 180 deg, keeping its centre, size, dip and rake: the patch dips along DipDir, the rake counting from DipDir - 90 (the
// fault model's convention, Aki and Richards, as kagan_pairs.py). Vertical patches turn too, which keeps a strike-slip
// patch's stresses and puts an oblique one's vertical slip on DipDir's side. Checked by principles.py 2b (a left-hand
// trace must give the stresses of the right-hand one).
import java.io.*; import java.util.*; import java.util.concurrent.*; import java.util.concurrent.atomic.*;
import org.opensha.commons.geo.utm.*; import org.opensha.sha.earthquake.FocalMechanism;
import org.opensha.sha.faultSurface.*;
import org.opensha.sha.earthquake.faultSysSolution.ruptures.util.*;
import org.opensha.sha.simulators.stiffness.*; import org.opensha.sha.simulators.stiffness.SubSectStiffnessCalculator.*;
public class Stiff {
  public static void main(String[] a) throws Exception {
    List<GeoJSONFaultSection> s = GeoJSONFaultReader.readFaultSections(new File(a[0]));
    String dir = a[1]; double R = Double.parseDouble(a[2]); int nth = Integer.parseInt(a[3]); double D = Double.parseDouble(a[4]);
    String tag = a[5];                                   // file name tag of this batch: stiff_<tag>_<thread>.bin
    int n = s.size();
    SubSectStiffnessCalculator calc = new SubSectStiffnessCalculator(s, 2d, 3e4, 3e4, 0.5, PatchAlignment.FILL_OVERLAP, 1d);
    int zone = calc.getUTMZone(); char letter = calc.getUTMLetter(); double maxTurn = 0;
    int nPatch = 0, nFlip = 0, nNear = 0; Set<Integer> flipSect = new TreeSet<>();
    List<List<StiffnessCalc.Patch>> P = new ArrayList<>(); double[][] c = new double[n][3];
    for (int i=0;i<n;i++) { List<PatchLocation> p = calc.getPatches(s.get(i)); List<StiffnessCalc.Patch> pl = new ArrayList<>();
      for (PatchLocation q : p) {
        UTM u0 = new UTM(new WGS84(q.corners[0].getLatitude(), q.corners[0].getLongitude()), zone, letter);   // upper left
        UTM u1 = new UTM(new WGS84(q.corners[1].getLatitude(), q.corners[1].getLongitude()), zone, letter);   // upper right
        double gs = Math.toDegrees(Math.atan2(u1.getEasting()-u0.getEasting(), u1.getNorthing()-u0.getNorthing()));
        double conv = ((gs - Math.toDegrees(q.patch.strike)) % 360 + 540) % 360 - 180;   // grid convergence here
        maxTurn = Math.max(maxTurn, Math.abs(conv));
        double off = Math.abs(((s.get(i).getDipDirection() + conv - (gs + 90)) % 360 + 540) % 360 - 180);
        if (off > 90) { gs = (gs + 180) % 360; nFlip++; flipSect.add(i); }   // the rectangle dipped away from DipDir
        if (off > 60 && off < 120) nNear++;
        nPatch++;
        pl.add(new StiffnessCalc.Patch(q.patch.center, q.patch.L, q.patch.W,
            new FocalMechanism(gs, Math.toDegrees(q.patch.dip), Math.toDegrees(q.patch.rake))));
        for (int k=0;k<3;k++) c[i][k]+=q.patch.center[k]/p.size(); }
      P.add(pl); }
    System.out.printf("UTM zone %d%c; patches turned to grid north by up to %.2f deg%n", zone, letter, maxTurn);
    System.out.printf("dip direction: %d of %d patches (%d of %d subsections) turned 180 deg to dip along DipDir; %d within 30 deg of square to it%n",
        nFlip, nPatch, flipSect.size(), n, nNear);
    // receivers: every subsection within 15 km of another fault's (near.csv)
    boolean[] isRec = new boolean[n];
    try (BufferedReader br = new BufferedReader(new FileReader(dir+"/near.csv"))) { br.readLine(); String l;
      while ((l=br.readLine())!=null) { String[] t=l.split(","); if (Double.parseDouble(t[2]) > D) continue;
        isRec[Integer.parseInt(t[0])]=true; isRec[Integer.parseInt(t[1])]=true; } }
    boolean[] done = new boolean[n]; File rf = new File(dir+"/receivers.txt");   // receivers already computed
    if (rf.exists()) for (String l : java.nio.file.Files.readAllLines(rf.toPath())) if (!l.isBlank()) done[Integer.parseInt(l.trim())] = true;
    List<Integer> recs = new ArrayList<>(); for (int j=0;j<n;j++) if (isRec[j] && !done[j]) recs.add(j);
    System.out.println("receivers to compute: "+recs.size()+" (already done: "+java.util.stream.IntStream.range(0,n).filter(x->done[x]).count()+")");
    AtomicInteger next = new AtomicInteger(), nNull = new AtomicInteger(); AtomicLong nPairs = new AtomicLong();
    ExecutorService ex = Executors.newFixedThreadPool(nth); List<Future<?>> fs = new ArrayList<>();
    long t0 = System.currentTimeMillis();
    for (int th=0; th<nth; th++) { final int T = th; fs.add(ex.submit(() -> {
      try (DataOutputStream out = new DataOutputStream(new BufferedOutputStream(new FileOutputStream(dir+"/stiff_"+tag+"_"+T+".bin"), 1<<20))) {
        int k;
        while ((k = next.getAndIncrement()) < recs.size()) {
          int j = recs.get(k); List<StiffnessCalc.Patch> rp = P.get(j); int L = rp.size();
          for (int i=0;i<n;i++) {
            if (i==j) continue;
            double d = Math.sqrt(Math.pow(c[i][0]-c[j][0],2)+Math.pow(c[i][1]-c[j][1],2)+Math.pow(c[i][2]-c[j][2],2))/1000;
            if (d > R) continue;
            List<StiffnessCalc.Patch> sp = P.get(i); int K = sp.size();
            double[] tau = new double[L], sig = new double[L];
            for (int l=0;l<L;l++) for (int q=0;q<K;q++) {
              double[] st = StiffnessCalc.calcStiffness(3e4, 3e4, sp.get(q), rp.get(l));
              if (st == null || Double.isNaN(st[0]) || Double.isNaN(st[1])) { nNull.incrementAndGet(); continue; }
              tau[l]+=st[1]; sig[l]+=st[0];
            }
            out.writeInt(j); out.writeInt(i); out.writeInt(L); out.writeByte(0);
            for (int l=0;l<L;l++) out.writeFloat((float)tau[l]); for (int l=0;l<L;l++) out.writeFloat((float)sig[l]);
            nPairs.incrementAndGet();
          }
          if (k % 100 == 0) System.out.printf("%d/%d receivers, %d pairs, %d null, %.0f s%n", k, recs.size(),
              nPairs.get(), nNull.get(), (System.currentTimeMillis()-t0)/1000.0);
        }
      } catch (IOException e) { throw new UncheckedIOException(e); }
    })); }
    for (Future<?> f : fs) f.get(); ex.shutdown();
    try (PrintWriter pw = new PrintWriter(new FileWriter(rf, true))) { for (int j : recs) pw.println(j); }   // only once all are written
    System.out.printf("done: %d receivers, %d pairs, %d null patch pairs, %.0f s%n", recs.size(), nPairs.get(),
        nNull.get(), (System.currentTimeMillis()-t0)/1000.0);
  }
}
