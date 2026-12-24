import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

/**
 * gnomAD gene constraint (v4.1), bundled as gene_data/gnomad_v4.1_constraint.tsv (built by
 * scripts/packs/build_gnomad_constraint.py): per gene, pLI, LOEUF (upper bound of the loss-of-function
 * observed/expected 90% CI; low = intolerant), missense and synonymous Z. Looked up by gene symbol or Ensembl id.
 * Shown next to genes only; it is not part of any score.
 */
public class GeneConstraint {

    public static final File FILE = new File("gene_data/gnomad_v4.1_constraint.tsv");
    public static final String SOURCE = "gnomAD v4.1 constraint (MANE Select or canonical transcript)";

    private static volatile Map<String, double[]> byKey;   // SYMBOL or ENSG -> {pLI, LOEUF, mis_z, syn_z}

    static synchronized Map<String, double[]> table() {
        if (byKey != null) return byKey;
        Map<String, double[]> m = new HashMap<>();
        if (FILE.isFile()) {
            try (BufferedReader br = new BufferedReader(new InputStreamReader(new FileInputStream(FILE), StandardCharsets.UTF_8))) {
                List<String> h = Arrays.asList(br.readLine().split("\t", -1));
                int iId = h.indexOf("gene_id"), iG = h.indexOf("gene"), iP = h.indexOf("pLI"), iL = h.indexOf("LOEUF"),
                    iM = h.indexOf("mis_z"), iS = h.indexOf("syn_z");
                String line;
                while ((line = br.readLine()) != null) {
                    String[] f = line.split("\t", -1);
                    double[] v = {num(f[iP]), num(f[iL]), num(f[iM]), num(f[iS])};
                    m.put(f[iId], v);
                    m.putIfAbsent(f[iG].toUpperCase(Locale.ROOT), v);
                }
            } catch (Exception e) {
                System.err.println("[constraint] could not read " + FILE + ": " + e.getMessage());
            }
        }
        byKey = m;
        return m;
    }

    public static boolean available() { return !table().isEmpty(); }

    /** {pLI, LOEUF, mis_z, syn_z} of a gene symbol or Ensembl id (version suffix ignored), or null. */
    public static double[] get(String gene) {
        if (gene == null) return null;
        String g = gene.trim();
        if (g.startsWith("ENSG")) g = g.split("\\.")[0];
        else g = g.toUpperCase(Locale.ROOT);
        return table().get(g);
    }

    private static double num(String s) {
        try { return s.isEmpty() || s.equals("NA") ? Double.NaN : Double.parseDouble(s); }
        catch (NumberFormatException e) { return Double.NaN; }
    }
}
