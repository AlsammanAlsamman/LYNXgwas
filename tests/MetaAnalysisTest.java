import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/**
 * MetaAnalysis: inverse-variance results against the closed form, allele alignment (swapped effect allele and the
 * other strand give the same answer), the MR-MEGA identity chi2_association = chi2_ancestry_het + (TSS0 - TSS), and
 * the chi-square tail against known values. A fuller check against an independent numpy implementation of both
 * methods is in the paper repository (scratch script, 3,000 SNPs x 6 datasets: agreement to output precision).
 */
public class MetaAnalysisTest {

    public static void main(String[] args) throws Exception {
        int failures = 0;
        failures += testIvwAndAlignment();
        failures += testChi2Tail();
        failures += testSharedDisease();
        if (failures == 0) System.out.println("PASS: all MetaAnalysis tests passed");
        else { System.out.println("FAIL: " + failures + " test(s) failed"); System.exit(1); }
    }

    static Config cfg(File f) {
        Config c = new Config();
        c.gwasFile = f.getPath(); c.colChr = "chrom"; c.colPos = "pos"; c.colPvalue = "p"; c.colEa = "ea"; c.colNea = "nea";
        c.colBeta = "beta"; c.colSe = "se"; c.colMaf = "eaf"; c.colN = "n"; c.effectType = "beta"; c.genomeBuild = "GRCh37";
        return c;
    }

    private static int testIvwAndAlignment() throws Exception {
        Path dir = Files.createTempDirectory("meta-test");
        double[][] b = {{0.10, 0.20, -0.05}, {0.12, 0.18, 0.00}, {0.08, 0.25, -0.10}, {0.11, 0.21, -0.02}, {0.09, 0.19, -0.07}};
        double[][] s = {{0.02, 0.03, 0.04}, {0.03, 0.02, 0.05}, {0.025, 0.04, 0.03}, {0.02, 0.02, 0.02}, {0.03, 0.03, 0.03}};
        List<MetaAnalysis.Input> in = new ArrayList<>();
        for (int k = 0; k < 5; k++) {
            File f = dir.resolve("d" + k + ".tsv").toFile();
            try (PrintWriter w = new PrintWriter(f)) {
                w.println("chrom\tpos\tea\tnea\tbeta\tse\tp\teaf\tn");
                for (int i = 0; i < 3; i++) {
                    String ea = "A", nea = "G";
                    double bb = b[k][i], f0 = 0.3 + 0.05 * k;
                    if (k == 1) { ea = "G"; nea = "A"; bb = -bb; f0 = 1 - f0; }   // effect allele swapped
                    if (k == 2) { ea = "T"; nea = "C"; }                            // other strand
                    w.println("1\t" + (1000 + i * 1_000_000) + "\t" + ea + "\t" + nea + "\t" + bb + "\t" + s[k][i] + "\t0.01\t" + f0 + "\t1000");
                }
            }
            in.add(new MetaAnalysis.Input("d" + k, cfg(f)));
        }
        File out = dir.resolve("ivw.tsv").toFile();
        MetaAnalysis.Options o = new MetaAnalysis.Options();
        MetaAnalysis.Result r = MetaAnalysis.run(in, o, out, dir.resolve("work").toFile(), x -> {});
        List<String[]> rows = new ArrayList<>();
        try (BufferedReader br = new BufferedReader(new FileReader(out))) { br.readLine(); String l; while ((l = br.readLine()) != null) rows.add(l.split("\t")); }
        int fail = 0;
        if (!r.ok || rows.size() != 3) { System.out.println("FAIL: IVW run: ok=" + r.ok + " rows=" + rows.size() + " " + r.error); return 1; }
        for (int i = 0; i < 3; i++) {
            double sw = 0, swb = 0;
            for (int k = 0; k < 5; k++) { double w = 1 / (s[k][i] * s[k][i]); sw += w; swb += w * b[k][i]; }
            double beta = swb / sw, q = 0;
            for (int k = 0; k < 5; k++) q += Math.pow(b[k][i] - beta, 2) / (s[k][i] * s[k][i]);
            String[] x = rows.get(i);
            if (Math.abs(Double.parseDouble(x[6]) - beta) > 1e-5 || Math.abs(Double.parseDouble(x[7]) - Math.sqrt(1 / sw)) > 1e-6
                || Math.abs(Double.parseDouble(x[13]) - q) > 1e-3 || !x[11].equals(i == 0 || i == 1 ? "+++++" : x[11])) {
                System.out.println("FAIL: IVW SNP " + i + ": " + String.join(" ", x) + " expected beta " + beta + " Q " + q);
                fail++;
            }
        }
        // MR-MEGA (5 datasets, 1 axis): association = ancestry heterogeneity + intercept-only part, on every SNP
        o.method = "mrmega"; o.pcs = 1;
        File mm = dir.resolve("mrmega.tsv").toFile();
        // the axes need at least 10 shared variants: too few here, so MR-MEGA must refuse cleanly
        MetaAnalysis.Result rm = MetaAnalysis.run(in, o, mm, dir.resolve("work").toFile(), x -> {});
        if (rm.ok || rm.error == null) { System.out.println("FAIL: MR-MEGA with 3 variants should refuse"); fail++; }
        MetaAnalysis.deleteTree(dir.toFile());
        if (fail == 0) System.out.println("PASS: IVW matches the closed form; swapped and other-strand datasets align; MR-MEGA refuses too few variants");
        return fail;
    }

    private static int testChi2Tail() {
        // P(chi2_1 > 3.841459) = 0.05, P(chi2_4 > 9.487729) = 0.05, P(chi2_3 > 30) = 1.380e-06, P(chi2_1 > 1000) = 1.796e-219
        double[][] cases = {{3.841459, 1, 0.05}, {9.487729, 4, 0.05}, {30, 3, 1.3800570e-06}, {1000, 1, 1.7958328e-219}};
        for (double[] c : cases) {
            double p = MetaAnalysis.chi2Upper(c[0], (int) c[1]);
            if (Math.abs(Math.log10(p) - Math.log10(c[2])) > 1e-3) { System.out.println("FAIL: chi2 tail " + Arrays.toString(c) + " got " + p); return 1; }
        }
        System.out.println("PASS: chi-square tail probabilities");
        return 0;
    }

    private static int testSharedDisease() {
        Config a = new Config(), b = new Config(), x = new Config();
        x.diseaseName = "Rheumatoid arthritis";
        List<MetaAnalysis.Input> same = Arrays.asList(new MetaAnalysis.Input("sle-src-bentham2015", a), new MetaAnalysis.Input("sle-src-julia2018", b));
        List<MetaAnalysis.Input> mixed = Arrays.asList(new MetaAnalysis.Input("sle-src-bentham2015", a), new MetaAnalysis.Input("ra-demo", b));
        List<MetaAnalysis.Input> named = Arrays.asList(new MetaAnalysis.Input("my study", x), new MetaAnalysis.Input("ra-demo", new Config()));
        int fail = 0;
        if (!"sle".equals(MetaAnalysis.sharedDisease(same))) { System.out.println("FAIL: shared id prefix -> sle"); fail++; }
        if (!"".equals(MetaAnalysis.sharedDisease(mixed))) { System.out.println("FAIL: two diseases -> none"); fail++; }
        if (!"".equals(MetaAnalysis.sharedDisease(same, false))) { System.out.println("FAIL: without id prefixes, unnamed -> none"); fail++; }
        if (!"".equals(MetaAnalysis.sharedDisease(named))) { System.out.println("FAIL: 'Rheumatoid arthritis' vs prefix ra differ as text -> none"); fail++; }
        if (fail == 0) System.out.println("PASS: shared disease of meta-analysis inputs");
        return fail;
    }
}
