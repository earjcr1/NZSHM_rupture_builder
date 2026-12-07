// Rupture builder, step 1 (2026-12-07): subsection geometry and patch counts (geom.csv), and every pair of subsections on
// different faults within DMAX km (OpenSHA's 3D surface distance; near.csv, with the distance). Args: geojson outdir DMAX
import java.io.*; import java.util.*;
import org.opensha.sha.faultSurface.*; import org.opensha.commons.geo.*;
import org.opensha.sha.earthquake.faultSysSolution.ruptures.util.*;
import org.opensha.sha.simulators.stiffness.*; import org.opensha.sha.simulators.stiffness.SubSectStiffnessCalculator.*;
public class Geom {
  public static void main(String[] a) throws Exception {
    List<GeoJSONFaultSection> s = GeoJSONFaultReader.readFaultSections(new File(a[0]));
    int n = s.size(); double dmax = Double.parseDouble(a[2]);
    SubSectStiffnessCalculator calc = new SubSectStiffnessCalculator(s, 2d, 3e4, 3e4, 0.5, PatchAlignment.FILL_OVERLAP, 1d);
    double[][] c = new double[n][3]; int[] np = new int[n];
    PrintWriter g = new PrintWriter(a[1]+"/geom.csv");
    g.println("id,parent,name,cx,cy,cz,fx,fy,npatch,lenkm,dip,rake");
    for (int i=0;i<n;i++) {
      FaultSection f = s.get(i);
      if (f.getSectionId()!=i) throw new RuntimeException("id "+i);
      List<PatchLocation> p = calc.getPatches(f); np[i]=p.size();
      for (PatchLocation q : p) for (int k=0;k<3;k++) c[i][k]+=q.patch.center[k]/p.size();
      FaultTrace t = f.getFaultTrace();
      // forward unit vector in the patches' UTM frame: from the first patch row's start to end would need surface; use
      // the trace end points projected through two patches' strike instead: azimuth of trace first->last
      double az = Math.toRadians(LocationUtils.azimuth(t.first(), t.last()));
      g.printf(Locale.ROOT,"%d,%d,\"%s\",%.1f,%.1f,%.1f,%.6f,%.6f,%d,%.3f,%.2f,%.1f%n", i, f.getParentSectionId(),
        f.getParentSectionName(), c[i][0], c[i][1], c[i][2], Math.sin(az), Math.cos(az), np[i], t.getTraceLength(),
        f.getAveDip(), f.getAveRake());
    }
    g.close();
    SectionDistanceAzimuthCalculator d = new SectionDistanceAzimuthCalculator(s);
    PrintWriter o = new PrintWriter(a[1]+"/near.csv"); o.println("i,j,dist_km");
    long t0=System.currentTimeMillis(); int cnt=0;
    for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) {
      if (s.get(i).getParentSectionId()==s.get(j).getParentSectionId()) continue;
      double dc = Math.sqrt(Math.pow(c[i][0]-c[j][0],2)+Math.pow(c[i][1]-c[j][1],2)+Math.pow(c[i][2]-c[j][2],2))/1000;
      if (dc > dmax + 55) continue;               // centroids farther apart than any surface within DMAX could be
      double dd = d.getDistance(i,j); if (dd <= dmax) { o.printf(Locale.ROOT,"%d,%d,%.3f%n",i,j,dd); cnt++; }
    }
    o.close();
    System.out.println(n+" subsections; "+cnt+" different-parent pairs within "+dmax+" km; "+(System.currentTimeMillis()-t0)/1000+" s");
  }
}
