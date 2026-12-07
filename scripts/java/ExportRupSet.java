// Exports a built rupture set (Build's .bin: per rupture, its subsections in order of travel) as an OpenSHA rupture-set
// zip, for OpenSHA's report pages (2026-12-07). Sections, logic tree branch, scaling relationship and slip-along-rupture
// model are taken from a reference NZSHM22 rupture set on the same fault sections, so magnitudes, areas and lengths are
// computed exactly as NZSHM22's (checked on the reference's own ruptures before exporting). Faults and jumps
// (ClusterRuptures) are read from the subsection order, as for any single-stranded rupture set. Named faults are copied
// from the reference, so the files match an NZSHM22 rupture set's one for one (2026-12-08: for the Gibbs sampler, which
// reads the set unzipped; the notebook unzips it into the run folder's rupture_set/).
// Args: reference.zip ruptures.bin out.zip [name [sampleSize sample.zip]]
// With sampleSize, a set larger than that is also written as a random sample of that many ruptures (seed 0, in the
// original order) to sample.zip: the report's pages are built from it when the whole set would not fit in memory
// (2026-12-07; its histograms still come from every rupture, RupScalars.java).
import java.io.*; import java.util.*;
import org.opensha.commons.logicTree.LogicTreeBranch;
import org.opensha.sha.earthquake.faultSysSolution.*;
import org.opensha.sha.earthquake.faultSysSolution.modules.*;
import org.opensha.sha.faultSurface.FaultSection;
public class ExportRupSet {
  static List<List<Integer>> readBin(File f) throws IOException {
    List<List<Integer>> out = new ArrayList<>();
    try (DataInputStream in = new DataInputStream(new BufferedInputStream(new FileInputStream(f), 1<<20))) {
      while (true) { int m; try { m = in.readShort(); } catch (EOFException e) { break; }
        List<Integer> r = new ArrayList<>(m); for (int q=0;q<m;q++) r.add((int)in.readShort()); out.add(r); } }
    return out;
  }
  @SuppressWarnings({"rawtypes","unchecked"})
  static FaultSystemRupSet build(FaultSystemRupSet ref, List<List<Integer>> rups) {
    LogicTreeBranch<?> branch = ref.getModule(LogicTreeBranch.class);
    RupSetScalingRelationship scale = branch.getValue(RupSetScalingRelationship.class);
    FaultSystemRupSet.Builder b = FaultSystemRupSet.builder(ref.getFaultSectionDataList(), rups).forScalingRelationship(scale);
    SlipAlongRuptureModel dsr = ref.getModule(SlipAlongRuptureModel.class); if (dsr != null) b.slipAlongRupture(dsr);
    b.addModule(branch);
    FaultSystemRupSet rs = b.build();
    rs.addModule(ClusterRuptures.singleStranded(rs));
    NamedFaults nf = ref.getModule(NamedFaults.class);   // fault name -> parent section IDs, as in the reference (2026-12-08):
    if (nf != null) rs.addModule(new NamedFaults(rs, nf.get()));   // the same fault sections, so it carries over as is
    return rs;
  }
  public static void main(String[] a) throws Exception {
    FaultSystemRupSet ref = FaultSystemRupSet.load(new File(a[0]));
    // check: the reference's own first 5,000 ruptures, rebuilt here, must reproduce its magnitudes, areas and lengths
    int nchk = Math.min(5000, ref.getNumRuptures()); List<List<Integer>> chk = new ArrayList<>();
    for (int r=0;r<nchk;r++) chk.add(new ArrayList<>(ref.getSectionsIndicesForRup(r)));
    FaultSystemRupSet c = build(ref, chk); double dm = 0, da = 0, dl = 0, dr = 0;
    for (int r=0;r<nchk;r++) { dm = Math.max(dm, Math.abs(c.getMagForRup(r)-ref.getMagForRup(r)));
      da = Math.max(da, Math.abs(c.getAreaForRup(r)/ref.getAreaForRup(r)-1)); dl = Math.max(dl, Math.abs(c.getLengthForRup(r)/ref.getLengthForRup(r)-1));
      dr = Math.max(dr, Math.abs(c.getAveRakeForRup(r)-ref.getAveRakeForRup(r))); }
    System.out.printf("check on %d reference ruptures: max |dM| %.2e, max area ratio-1 %.2e, max length ratio-1 %.2e, max |d rake| %.2e%n", nchk, dm, da, dl, dr);
    if (dm > 1e-6 || da > 1e-6 || dl > 1e-6) throw new IllegalStateException("rebuilt reference ruptures do not match: export would not match NZSHM22's");
    List<List<Integer>> rups = readBin(new File(a[1]));
    FaultSystemRupSet rs = build(ref, rups);
    if (a.length > 3) rs.setInfoString(a[3]);
    rs.write(new File(a[2]));
    System.out.printf("%,d ruptures (M %.2f-%.2f) written to %s%n", rs.getNumRuptures(), rs.getMinMag(), rs.getMaxMag(), a[2]);
    if (a.length > 5) {
      int k = Integer.parseInt(a[4]); File sf = new File(a[5]);
      if (rups.size() > k) {
        rs = null;
        List<Integer> idx = new ArrayList<>(); for (int r=0;r<rups.size();r++) idx.add(r);
        Collections.shuffle(idx, new Random(0)); idx = new ArrayList<>(idx.subList(0, k)); Collections.sort(idx);
        List<List<Integer>> sub = new ArrayList<>(k); for (int r : idx) sub.add(rups.get(r));
        FaultSystemRupSet ss = build(ref, sub);
        ss.setInfoString((a.length > 3 ? a[3]+": " : "")+"random sample of "+k+" of "+rups.size()+" ruptures");
        ss.write(sf);
        System.out.printf("random sample of %,d of %,d ruptures written to %s%n", k, rups.size(), a[5]);
      } else if (sf.exists()) sf.delete();
    }
  }
}
