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
  static final Color MAIN = Color.RED, COMP = Color.BLUE;   // OpenSHA's colours for the primary and comparison sets

  public static void main(String[] a) throws Exception {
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
  }

  static HistScalar[] scalarsOf(RupHistogramPlots p) throws Exception {
    java.lang.reflect.Field f = RupHistogramPlots.class.getDeclaredField("scalars"); f.setAccessible(true);
    return (HistScalar[]) f.get(p);
  }

  // ---------- drawing ----------
  static class Series { String name; HistogramFunction h; Color c; Series(String n, HistogramFunction h, Color c) { name = n; this.h = h; this.c = c; } }

  /** One panel of overlaid histograms: translucent bars with a solid outline per set. x of h is log10 when logX. */
  static PlotSpec overlaySpec(List<Series> ss, String title, String xLabel, String yLabel, boolean logX) {
    List<XY_DataSet> funcs = new ArrayList<>(); List<PlotCurveCharacterstics> chars = new ArrayList<>();
    for (Series s : ss) {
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
      if (meta.comparison == null || sol != null) return lines;   // rupture sets only: no rate-weighted panels
      for (int k = 0; k < scalars.length; k++) {
        HistScalarValues pv = meta.primary.scalarValues.get(n0+k), cv = meta.comparison.scalarValues.get(m0+k);
        HistScalar sc = pv.getScalar(); String pre = "hist_"+sc.name();
        if (!new File(res, pre+".png").exists()) continue;   // OpenSHA skipped this one
        MinMaxAveTracker track = new MinMaxAveTracker();
        for (double v : pv.getValues()) track.addValue(v);
        for (double v : cv.getValues()) track.addValue(v);
        boolean logX = sc.isLogX();
        // histogram, as fractions of each set's ruptures
        List<Series> ss = new ArrayList<>();
        for (int j = 0; j < 2; j++) {
          HistScalarValues v = j == 0 ? cv : pv; HistogramFunction h = sc.getHistogram(track);
          for (double x : v.getValues()) h.add(bin(h, x, logX), 1d);
          scale(h, 1d/v.getValues().size());
          ss.add(new Series(label(j == 0 ? meta.comparison.name : meta.primary.name, v.getValues().size(), "ruptures"), h, j == 0 ? COMP : MAIN));
        }
        drawOverlay(res, pre, ss, sc.getName()+" Histogram", sc.getxAxisLabel(), "Fraction of ruptures", logX, ss.get(0).h);
        // cumulative fractions, on bins 50 times finer (as OpenSHA)
        HistogramFunction coarse = sc.getHistogram(track); double d = coarse.getDelta()/50d;
        List<XY_DataSet> funcs = new ArrayList<>(); List<PlotCurveCharacterstics> chars = new ArrayList<>();
        HistogramFunction fine = null;
        for (int j = 0; j < 2; j++) {
          HistScalarValues v = j == 0 ? cv : pv;
          fine = new HistogramFunction(coarse.getMinX() - coarse.getDelta()/2 + d/2, coarse.size() == 1 ? 1 : coarse.size()*50, d);
          for (double x : v.getValues()) fine.add(bin(fine, x, logX), 1d);
          DefaultXY_DataSet cum = new DefaultXY_DataSet(); double run = 0, tot = v.getValues().size();
          for (int i = 0; i < fine.size(); i++) { run += fine.getY(i); cum.set(logX ? Math.pow(10, fine.getX(i)) : fine.getX(i), run/tot); }
          cum.setName(label(j == 0 ? meta.comparison.name : meta.primary.name, v.getValues().size(), "ruptures"));
          funcs.add(cum); chars.add(new PlotCurveCharacterstics(PlotLineType.SOLID, 3f, j == 0 ? COMP : MAIN));
        }
        PlotSpec spec = new PlotSpec(funcs, chars, sc.getName()+" Cumulative Distribution", sc.getxAxisLabel(), "Cumulative Fraction");
        spec.setLegendVisible(true);
        HeadlessGraphPanel gp = new HeadlessGraphPanel(RupHistogramPlots.PLOT_PREFS_DEFAULT);
        gp.drawGraphPanel(spec, logX, false, xRange(fine, logX), new Range(0, 1));
        save(gp, res, pre+"_cumulative", 800, 600);
        deleteAll(res, pre+"_comp"); deleteAll(res, pre+"_cumulative_comp");
        // the page: one row, histogram and cumulative, in place of OpenSHA's two columns
        for (int i = 2; i < lines.size()-1; i++)
          if (lines.get(i).startsWith("| ![hist]("+rel+"/"+pre+".png)") && lines.get(i-1).startsWith("|--")) {
            for (int r = 0; r < 4; r++) lines.remove(i-2);
            lines.add(i-2, "| ![hist]("+rel+"/"+pre+".png) | ![hist]("+rel+"/"+pre+"_cumulative.png) |");
            lines.add(i-1, "|-----|-----|");
            break;
          }
      }
      return lines;
    }
  }
}
