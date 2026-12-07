// OpenSHA's rupture-set report (ReportPageGen) for an exported rupture set, optionally compared with another
// (2026-12-07). Same options as ReportPageGen's command line (--input-file, --output-dir, --name, --compare-to,
// --comp-name, --plot-level, --threads, ...), but without any per-fault pages (the user's choice): the parent-section
// detail pages (SectBySectDetailPlots) and the named-fault pages (NamedFaultPlot) are left out.
import java.util.*;
import org.apache.commons.cli.*;
import org.opensha.sha.earthquake.faultSysSolution.reports.*;
import org.opensha.sha.earthquake.faultSysSolution.reports.plots.*;
public class Report {
  public static void main(String[] a) throws Exception {
    CommandLine cmd = new DefaultParser().parse(ReportPageGen.createOptions(), a);
    ReportPageGen gen = new ReportPageGen(cmd);
    gen.skipSectBySect();
    List<AbstractRupSetPlot> plots = new ArrayList<>();
    for (AbstractRupSetPlot p : gen.getPlots()) if (!(p instanceof SectBySectDetailPlots) && !(p instanceof NamedFaultPlot)) plots.add(p);
    gen.setPlots(plots);
    System.out.println("plots: "+plots.stream().map(p -> p.getClass().getSimpleName()).toList());
    gen.generatePage();
  }
}
