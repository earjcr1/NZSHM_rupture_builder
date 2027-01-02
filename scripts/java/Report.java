// OpenSHA's rupture-set report (ReportPageGen) for an exported rupture set, optionally compared with another
// (2026-12-07). Same options as ReportPageGen's command line (--input-file, --output-dir, --name, --compare-to,
// --comp-name, --plot-level, --threads, ...), trimmed to what the user wants (2026-12-07):
//  - kept: general information, logic-tree branch, rupture scaling, and the rupture scalar histograms (with their
//    extremes and example ruptures), plus any of OpenSHA's other plots that come before the histograms;
//  - left out: the slip-rate maps (SlipRatePlots), the per-fault pages (SectBySectDetailPlots, NamedFaultPlot),
//    and every plot after the histograms (attached modules, section connections and clusters, jump counts,
//    subsection maximum values, jump azimuths, Biasi & Wesnousky comparisons);
//  - in a comparison, the two rupture sets' histograms are drawn on top of one another in one figure, as fractions
//    of each set's ruptures, not side by side, and without OpenSHA's "Common To Both" bars.
// --full-scalars FILE (RupScalars.java's output; not an OpenSHA option): the report's input is a random sample of a set
// too large for memory; the histograms then use every rupture's values from FILE, the summary table's rows for the
// primary set are FILE's (the whole set's), and the page says which parts come from the sample.
// --extra-scalars FILE NAME (2027-01-02; RupScalars.java's output for another rupture set; not an OpenSHA option, and
// repeatable): that set's values drawn in the histograms too (red, then orange, lines), between the comparison set and
// the primary; the rest of the report is unchanged.
import java.awt.Color;
import java.io.File;
import java.io.IOException;
import java.util.*;
import org.apache.commons.cli.*;
import org.jfree.data.Range;
import org.opensha.commons.data.function.DefaultXY_DataSet;
import org.opensha.commons.data.function.HistogramFunction;
import org.opensha.commons.data.function.XY_DataSet;
import org.opensha.commons.gui.plot.HeadlessGraphPanel;
import org.opensha.commons.gui.plot.PlotCurveCharacterstics;
import org.opensha.commons.gui.plot.PlotLineType;
import org.opensha.commons.gui.plot.PlotSpec;
import org.opensha.commons.util.DataUtils.MinMaxAveTracker;
import org.opensha.sha.earthquake.faultSysSolution.FaultSystemRupSet;
import org.opensha.sha.earthquake.faultSysSolution.FaultSystemSolution;
import org.opensha.sha.earthquake.faultSysSolution.reports.*;
import org.opensha.sha.earthquake.faultSysSolution.reports.plots.*;
import org.opensha.sha.earthquake.faultSysSolution.reports.plots.RupHistogramPlots.HistScalar;
import org.opensha.sha.earthquake.faultSysSolution.reports.plots.RupHistogramPlots.HistScalarValues;

public class Report {
  // (2027-01-02, the user's choice) the primary set blue, the comparison set black, the --extra-scalars sets red, then
  // orange (OpenSHA's: red and blue; the extra sets green then orange before)
  static final Color MAIN = new Color(0, 96, 192), COMP = Color.BLACK;
  static final Color[] EXTRA_C = {new Color(228, 15, 15), new Color(230, 120, 0)};   // --extra-scalars sets, in order
  static final List<String> EXTRA_NAMES = new ArrayList<>(); static final List<Map<String, double[]>> EXTRA = new ArrayList<>();

  static Map<String, double[]> FULL = null;     // --full-scalars: every rupture's values, by HistScalar name
  static List<String[]> FULL_ROWS = null;        // ... and the summary table's rows for the whole set

  public static void main(String[] args) throws Exception {
    List<String> al = new ArrayList<>(Arrays.asList(args));
    int fi = al.indexOf("--full-scalars");
    if (fi >= 0) { readFull(new File(al.get(fi+1))); al.remove(fi+1); al.remove(fi); }
    for (int ei; (ei = al.indexOf("--extra-scalars")) >= 0; ) {
      Map<String, double[]> keepF = FULL; List<String[]> keepR = FULL_ROWS;
      readFull(new File(al.get(ei+1))); EXTRA.add(FULL); EXTRA_NAMES.add(al.get(ei+2)); FULL = keepF; FULL_ROWS = keepR;
      al.remove(ei+2); al.remove(ei+1); al.remove(ei);
    }
    String[] a = al.toArray(new String[0]);
    CommandLine cmd = new DefaultParser().parse(ReportPageGen.createOptions(), a);
    ReportPageGen gen = new ReportPageGen(cmd);
    gen.skipSectBySect();
    List<AbstractRupSetPlot> plots = new ArrayList<>();
    for (AbstractRupSetPlot p : gen.getPlots()) {
      if (p instanceof SectBySectDetailPlots || p instanceof NamedFaultPlot || p instanceof SlipRatePlots) continue;
      if (p.getClass() == RupHistogramPlots.class) {
        Histograms h = new Histograms(scalarsOf((RupHistogramPlots) p)); h.setPlotLevel(p.getPlotLevel()); h.setNumThreads(p.getNumThreads());
        plots.add(h);
        break;   // nothing after the histograms
      }
      plots.add(p);
    }
    gen.setPlots(plots);
    System.out.println("plots: "+plots.stream().map(p -> p.getClass().getSimpleName()).toList());
    gen.generatePage();
    if (FULL_ROWS != null) patchSummary(new File(cmd.getOptionValue("output-dir")));
  }

  static void readFull(File f) throws IOException {
    FULL = new HashMap<>(); FULL_ROWS = new ArrayList<>();
    try (java.io.DataInputStream in = new java.io.DataInputStream(new java.io.BufferedInputStream(new java.io.FileInputStream(f), 1<<20))) {
      int ns = in.readInt();
      for (int k = 0; k < ns; k++) { String name = in.readUTF(); int n = in.readInt(); double[] v = new double[n]; for (int r = 0; r < n; r++) v[r] = in.readDouble(); FULL.put(name, v); }
      int nr = in.readInt(); for (int k = 0; k < nr; k++) FULL_ROWS.add(new String[]{in.readUTF(), in.readUTF(), in.readUTF()});
    }
  }

  /** The summary table's primary column (and the comparison's unique count) for the whole set, and a note on the sample. */
  static void patchSummary(File dir) throws IOException {
    List<String> lines = new ArrayList<>(java.nio.file.Files.readAllLines(new File(dir, "README.md").toPath()));
    String sample = "?";
    for (int i = 0; i < lines.size(); i++) {
      String l = lines.get(i);
      if (l.startsWith("| **Num Ruptures** |")) sample = l.split("\\|")[2].trim();
      for (String[] row : FULL_ROWS)
        if (l.startsWith("| **"+row[0]+"** |")) {
          String[] c = l.split("\\|", -1);   // "", key, primary, comparison, ""
          c[2] = " "+row[1]+" "; if (!row[2].isEmpty() && c.length > 4) c[3] = " "+row[2]+" ";
          lines.set(i, String.join("|", c));
        }
    }
    String full = FULL_ROWS.get(0)[1];
    lines.add(1, ""); lines.add(2, "_This rupture set has "+full+" ruptures, too many for the report's memory: the histograms and cumulative "
        +"distributions, and the table below, use all "+full+"; every other figure, the extremes and example ruptures, and the "
        +"rupture pages use a random sample of "+sample+" of them._");
    org.opensha.commons.util.MarkdownUtils.writeReadmeAndHTML(lines, dir);
    System.out.println("summary table and histograms from all "+full+" ruptures; other figures from a sample of "+sample);
  }

  static double[] arr(List<Double> v) { double[] o = new double[v.size()]; for (int i = 0; i < o.length; i++) o[i] = v.get(i); return o; }

  static HistScalar[] scalarsOf(RupHistogramPlots p) throws Exception {
    java.lang.reflect.Field f = RupHistogramPlots.class.getDeclaredField("scalars"); f.setAccessible(true);
    return (HistScalar[]) f.get(p);
  }

  // ---------- drawing ----------
  // bars: translucent bars under the outline (2027-01-02, the user's choice: the primary set only; the comparison and
  // --extra-scalars sets as lines; every set before)
  static class Series { String name; HistogramFunction h; Color c; boolean bars;
    Series(String n, HistogramFunction h, Color c, boolean bars) { name = n; this.h = h; this.c = c; this.bars = bars; } }

  /** One panel of overlaid histograms: a solid outline per set, over translucent bars where the set has them. x of h is log10 when logX. */
  static PlotSpec overlaySpec(List<Series> ss, String title, String xLabel, String yLabel, boolean logX) {
    List<XY_DataSet> funcs = new ArrayList<>(); List<PlotCurveCharacterstics> chars = new ArrayList<>();
    for (Series s : ss) {
      if (!s.bars) continue;
      DefaultXY_DataSet bars = new DefaultXY_DataSet(); bars.setName(null);
      for (int i = 0; i < s.h.size(); i++) bars.set(logX ? Math.pow(10, s.h.getX(i)) : s.h.getX(i), s.h.getY(i));
      funcs.add(bars); chars.add(new PlotCurveCharacterstics(PlotLineType.HISTOGRAM, 1f, new Color(s.c.getRed(), s.c.getGreen(), s.c.getBlue(), 70)));
    }
    for (Series s : ss) {
      DefaultXY_DataSet step = new DefaultXY_DataSet(); step.setName(s.name);
      double d = s.h.getDelta();
      for (int i = 0; i < s.h.size(); i++) {
        double x0 = s.h.getX(i) - d/2, x1 = s.h.getX(i) + d/2, y = s.h.getY(i);
        if (logX) { x0 = Math.pow(10, x0); x1 = Math.pow(10, x1); }
        if (i == 0) step.set(x0, 0d);
        step.set(x0, y); step.set(x1, y);
        if (i == s.h.size()-1) step.set(x1, 0d); else step.set(x1, s.h.getY(i+1));
      }
      funcs.add(step); chars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 2f, s.c));
    }
    PlotSpec spec = new PlotSpec(funcs, chars, title, xLabel, yLabel);
    spec.setLegendVisible(ss.size() > 1);
    return spec;
  }

  static Range xRange(HistogramFunction h, boolean logX) {
    double lo = h.getMinX() - h.getDelta()/2, hi = h.getMaxX() + h.getDelta()/2;
    return logX ? new Range(Math.pow(10, lo), Math.pow(10, hi)) : new Range(lo, hi);
  }

  static double maxY(List<Series> ss) { double m = 0; for (Series s : ss) m = Math.max(m, s.h.getMaxY()); return m > 0 ? m : 1; }

  static File save(HeadlessGraphPanel gp, File dir, String prefix, int w, int h) throws IOException {
    gp.getChartPanel().setSize(w, h);
    File png = new File(dir, prefix+".png");
    gp.saveAsPNG(png.getAbsolutePath()); gp.saveAsPDF(new File(dir, prefix+".pdf").getAbsolutePath()); gp.saveAsTXT(new File(dir, prefix+".txt").getAbsolutePath());
    return png;
  }

  static File drawOverlay(File dir, String prefix, List<Series> ss, String title, String xLabel, String yLabel, boolean logX, HistogramFunction bins) throws IOException {
    HeadlessGraphPanel gp = new HeadlessGraphPanel(RupHistogramPlots.PLOT_PREFS_DEFAULT);
    gp.drawGraphPanel(overlaySpec(ss, title, xLabel, yLabel, logX), logX, false, xRange(bins, logX), new Range(0, 1.05*maxY(ss)));
    return save(gp, dir, prefix, 800, 600);
  }

  static void scale(HistogramFunction h, double f) { for (int i = 0; i < h.size(); i++) h.set(i, h.getY(i)*f); }

  static int bin(HistogramFunction h, double v, boolean logX) { return logX ? (v <= 0 ? 0 : h.getClosestXIndex(Math.log10(v))) : h.getClosestXIndex(v); }

  static String label(String name, int n, String what) { return name+" ("+String.format("%,d", n)+" "+what+")"; }

  static void deleteAll(File dir, String prefix) { for (String ext : new String[] {".png", ".pdf", ".txt"}) new File(dir, prefix+ext).delete(); }

  // ---------- rupture scalar histograms: OpenSHA's page, with both sets in one figure ----------
  static class Histograms extends RupHistogramPlots {
    final HistScalar[] scalars;
    Histograms(HistScalar[] s) { super(s); scalars = s; }

    @Override public List<String> plot(FaultSystemRupSet rupSet, FaultSystemSolution sol, ReportMetadata meta, File res, String rel, String topLink) throws IOException {
      int n0 = meta.primary.scalarValues.size(), m0 = meta.comparison == null ? 0 : meta.comparison.scalarValues.size();
      List<String> lines = new ArrayList<>(super.plot(rupSet, sol, meta, res, rel, topLink));
      if ((meta.comparison == null && FULL == null) || sol != null) return lines;   // rupture sets only: no rate-weighted panels
      boolean comp = meta.comparison != null;
      for (int k = 0; k < scalars.length; k++) {
        HistScalarValues pv = meta.primary.scalarValues.get(n0+k);
        HistScalar sc = pv.getScalar(); String pre = "hist_"+sc.name();
        if (!new File(res, pre+".png").exists()) continue;   // OpenSHA skipped this one
        double[] P = FULL != null && FULL.containsKey(sc.name()) ? FULL.get(sc.name()) : arr(pv.getValues());   // the whole set's, when given
        double[] Cv = comp ? arr(meta.comparison.scalarValues.get(m0+k).getValues()) : null;
        MinMaxAveTracker track = new MinMaxAveTracker();
        for (double v : P) track.addValue(v);
        if (comp) for (double v : Cv) track.addValue(v);
        List<double[]> Ev = new ArrayList<>(); List<String> En = new ArrayList<>(); List<Color> Ec = new ArrayList<>();   // --extra-scalars
        for (int e = 0; e < EXTRA.size(); e++) if (EXTRA.get(e).containsKey(sc.name())) {
          double[] v = EXTRA.get(e).get(sc.name()); Ev.add(v); En.add(EXTRA_NAMES.get(e)); Ec.add(EXTRA_C[e % EXTRA_C.length]);
          for (double x : v) track.addValue(x);
        }
        boolean logX = sc.isLogX();
        // histogram, as fractions of each set's ruptures
        List<Series> ss = new ArrayList<>();
        for (int j = comp ? 0 : 1; j < 2; j++) {
          double[] v = j == 0 ? Cv : P; HistogramFunction h = sc.getHistogram(track);
          for (double x : v) h.add(bin(h, x, logX), 1d);
          scale(h, 1d/v.length);
          ss.add(new Series(label(j == 0 ? meta.comparison.name : meta.primary.name, v.length, "ruptures"), h, j == 0 ? COMP : MAIN, !(comp && j == 0)));
          if (j == 0 || !comp) for (int e = 0; e < Ev.size(); e++) {   // the extra sets, after the comparison (before the primary)
            HistogramFunction he = sc.getHistogram(track); for (double x : Ev.get(e)) he.add(bin(he, x, logX), 1d);
            scale(he, 1d/Ev.get(e).length); ss.add(new Series(label(En.get(e), Ev.get(e).length, "ruptures"), he, Ec.get(e), false));
          }
        }
        drawOverlay(res, pre, ss, sc.getName()+" Histogram", sc.getxAxisLabel(), "Fraction of ruptures", logX, ss.get(0).h);
        // cumulative fractions, on bins 50 times finer (as OpenSHA)
        HistogramFunction coarse = sc.getHistogram(track); double d = coarse.getDelta()/50d;
        List<XY_DataSet> funcs = new ArrayList<>(); List<PlotCurveCharacterstics> chars = new ArrayList<>();
        HistogramFunction fine = null;
        for (int j = comp ? 0 : 1; j < 2; j++) {
          double[] v = j == 0 ? Cv : P;
          fine = new HistogramFunction(coarse.getMinX() - coarse.getDelta()/2 + d/2, coarse.size() == 1 ? 1 : coarse.size()*50, d);
          for (double x : v) fine.add(bin(fine, x, logX), 1d);
          DefaultXY_DataSet cum = new DefaultXY_DataSet(); double run = 0, tot = v.length;
          for (int i = 0; i < fine.size(); i++) { run += fine.getY(i); cum.set(logX ? Math.pow(10, fine.getX(i)) : fine.getX(i), run/tot); }
          cum.setName(label(j == 0 ? meta.comparison.name : meta.primary.name, v.length, "ruptures"));
          funcs.add(cum); chars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 3f, j == 0 ? COMP : MAIN));
          if (j == 0 || !comp) for (int e = 0; e < Ev.size(); e++) {
            HistogramFunction fe = new HistogramFunction(fine.getMinX(), fine.size(), d); for (double x : Ev.get(e)) fe.add(bin(fe, x, logX), 1d);
            DefaultXY_DataSet ce = new DefaultXY_DataSet(); double re = 0;
            for (int i = 0; i < fe.size(); i++) { re += fe.getY(i); ce.set(logX ? Math.pow(10, fe.getX(i)) : fe.getX(i), re/Ev.get(e).length); }
            ce.setName(label(En.get(e), Ev.get(e).length, "ruptures")); funcs.add(ce); chars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 3f, Ec.get(e)));
          }
        }
        PlotSpec spec = new PlotSpec(funcs, chars, sc.getName()+" Cumulative Distribution", sc.getxAxisLabel(), "Cumulative Fraction");
        spec.setLegendVisible(true);
        HeadlessGraphPanel gp = new HeadlessGraphPanel(RupHistogramPlots.PLOT_PREFS_DEFAULT);
        gp.drawGraphPanel(spec, logX, false, xRange(fine, logX), new Range(0, 1));
        save(gp, res, pre+"_cumulative", 800, 600);
        deleteAll(res, pre+"_comp"); deleteAll(res, pre+"_cumulative_comp");
        // the page: one row, histogram and cumulative, in place of OpenSHA's table (two columns in a comparison)
        for (int i = 0; i < lines.size(); i++)
          if (lines.get(i).startsWith("| ![hist]("+rel+"/"+pre+".png)")) {
            int s0 = i, e0 = i;
            while (s0 > 0 && lines.get(s0-1).startsWith("|")) s0--;
            while (e0+1 < lines.size() && lines.get(e0+1).startsWith("|")) e0++;
            for (int r = s0; r <= e0; r++) lines.remove(s0);
            lines.add(s0, "| ![hist]("+rel+"/"+pre+".png) | ![hist]("+rel+"/"+pre+"_cumulative.png) |");
            lines.add(s0+1, "|-----|-----|");
            break;
          }
      }
      return lines;
    }
  }
}
