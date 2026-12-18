// Subsection 3D geometry for the turn tests (2026-12-07): from OpenSHA's 1 km gridded surface, the centroid and the
// mid-depth midpoints of the start edge (first column along the trace) and end edge (last column), in a local frame
// (km east, km north from 41.5S 173E, z = -depth). And (2026-12-18, for the empirical probability's jumps measured on the
// fault traces, the user's choice) traces.csv: each subsection's trace ends, its first and last trace point, in the same
// frame (km east, km north; map view).
import java.io.*; import java.util.*;
import org.opensha.sha.faultSurface.*; import org.opensha.commons.geo.*;
import org.opensha.sha.earthquake.faultSysSolution.ruptures.util.*;
public class Geom2 {
  static Location O = new Location(-41.5, 173.0);
  static double[] xyz(Location l) { double d = LocationUtils.horzDistance(O, l), az = Math.toRadians(LocationUtils.azimuth(O, l));
    return new double[]{d*Math.sin(az), d*Math.cos(az), -l.getDepth()}; }
  static double[] mean(List<Location> ls) { double[] m = new double[3]; for (Location l : ls) { double[] p = xyz(l); for (int k=0;k<3;k++) m[k]+=p[k]/ls.size(); } return m; }
  public static void main(String[] a) throws Exception {
    List<GeoJSONFaultSection> s = GeoJSONFaultReader.readFaultSections(new File(a[0]));
    PrintWriter g = new PrintWriter(a[1]+"/geom2.csv");
    g.println("id,parent,subidx,cx,cy,cz,sx,sy,sz,ex,ey,ez");
    PrintWriter tr = new PrintWriter(a[1]+"/traces.csv");
    tr.println("id,x0,y0,x1,y1");
    for (FaultSection f : s) {
      EvenlyGriddedSurface surf = (EvenlyGriddedSurface) f.getFaultSurface(1.0, false, false);
      int nr = surf.getNumRows(), nc = surf.getNumCols();
      List<Location> all = new ArrayList<>(), st = new ArrayList<>(), en = new ArrayList<>();
      for (int r=0;r<nr;r++) { for (int cc=0;cc<nc;cc++) all.add(surf.get(r,cc)); st.add(surf.get(r,0)); en.add(surf.get(r,nc-1)); }
      double[] c = mean(all), p = mean(st), e = mean(en);
      g.printf(Locale.ROOT,"%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f%n", f.getSectionId(), f.getParentSectionId(),
        f.getSubSectionIndex(), c[0],c[1],c[2], p[0],p[1],p[2], e[0],e[1],e[2]);
      FaultTrace t = f.getFaultTrace(); double[] t0 = xyz(t.first()), t1 = xyz(t.last());
      tr.printf(Locale.ROOT,"%d,%.4f,%.4f,%.4f,%.4f%n", f.getSectionId(), t0[0], t0[1], t1[0], t1[1]);
    }
    g.close(); tr.close(); System.out.println("wrote geom2.csv, traces.csv");
  }
}
