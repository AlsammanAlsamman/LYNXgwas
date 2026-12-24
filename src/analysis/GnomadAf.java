import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.zip.GZIPInputStream;

/**
 * gnomAD allele frequencies, read from the offline pack (resources/gnomad/gnomad_v2.1.1_af_grch37.tsv.gz, BGZF with a
 * tabix index; built by scripts/packs/build_gnomad_af.py, then indexed with `java GnomadAf index`). One row per PASS
 * biallelic SNV of the gnomAD v2.1.1 genomes with AF >= 0.001 overall or in afr, amr, eas, fin or nfe:
 * chr, pos (GRCh37), rsid, ref, alt, af and af per population (afr amr asj eas fin nfe oth). GRCh38 positions are lifted
 * to GRCh37 before lookup. A SNP absent from the pack is rare (AF < 0.001 everywhere) or not a PASS SNV in gnomAD.
 *
 * Two uses: the frequency of given SNPs (locus tables), and the frequency check of a GWAS file (the dataset's effect
 * allele frequency against gnomAD, per SNP: agreement, allele swaps and strand flips, and which population fits best).
 */
public class GnomadAf {

    public static final String[] POPS = {"afr", "amr", "asj", "eas", "fin", "nfe", "oth"};
    public static final String RELEASE = "gnomAD v2.1.1 genomes";

    public static File file() {
        String env = System.getenv("LYNXGWAS_GNOMAD_AF");
        return new File(env != null && !env.trim().isEmpty() ? env.trim() : "resources/gnomad/gnomad_v2.1.1_af_grch37.tsv.gz");
    }

    public static boolean available() {
        File f = file();
        return f.isFile() && new File(f.getPath() + ".tbi").isFile();
    }

    /** gnomAD population for a project's ancestry label (null when gnomAD v2.1.1 genomes have none, e.g. SAS). */
    public static String popFor(String ancestry) {
        String a = ancestry == null ? "" : ancestry.trim().toUpperCase(Locale.ROOT);
        if (a.isEmpty() || a.startsWith("EUR") || a.contains("EUROPE") || a.equals("CEU") || a.equals("NFE")) return "nfe";
        if (a.startsWith("AFR") || a.contains("AFRICA")) return "afr";
        if (a.startsWith("AMR") || a.startsWith("HIS") || a.contains("LATIN") || a.contains("HISPANIC")) return "amr";
        if (a.startsWith("EAS") || a.contains("EAST ASIA")) return "eas";
        if (a.startsWith("FIN")) return "fin";
        return null;
    }

    static String comp(String a) {
        switch (a) { case "A": return "T"; case "T": return "A"; case "C": return "G"; case "G": return "C"; default: return "?"; }
    }

    static boolean palindromic(String a, String b) { return comp(a).equals(b); }

    /** Orientation of (ea, nea) against gnomAD (ref, alt): +1 ea = alt, -1 ea = ref, +2 / -2 the same on the other
     *  strand, 0 no match. Palindromic pairs (A/T, C/G) are only matched as given, never flipped. */
    static int orient(String ea, String nea, String ref, String alt) {
        if (ea.equals(alt) && nea.equals(ref)) return 1;
        if (ea.equals(ref) && nea.equals(alt)) return -1;
        if (palindromic(ea, nea)) return 0;
        if (comp(ea).equals(alt) && comp(nea).equals(ref)) return 2;
        if (comp(ea).equals(ref) && comp(nea).equals(alt)) return -2;
        return 0;
    }

    static double num(String s) {
        try { return s == null || s.isEmpty() || s.equals("NA") ? Double.NaN : Double.parseDouble(s); }
        catch (NumberFormatException e) { return Double.NaN; }
    }

    // ── Lookup of given SNPs ────────────────────────────────────────────

    /** Frequency of the effect allele ea at chr:pos (build of the project) in every population; null when absent. */
    public static Map<String, Object> lookup(String build, String chr, long pos, String ea, String nea) throws IOException {
        if (!available()) return null;
        String c = MultiLocusScanner.normalizeChr(chr).replace("chr", "");
        long p37 = GenomeLiftover.isGrch38(build) ? GenomeLiftover.position("GRCh38", "GRCh37", c, pos) : pos;
        if (p37 <= 0) return null;
        htsjdk.tribble.readers.TabixReader tr = new htsjdk.tribble.readers.TabixReader(file().getAbsolutePath());
        try {
            htsjdk.tribble.readers.TabixReader.Iterator it = tr.query(c + ":" + p37 + "-" + p37);
            String line;
            while (it != null && (line = it.next()) != null) {
                String[] f = line.split("\t", -1);
                int o = orient(ea.toUpperCase(Locale.ROOT), nea.toUpperCase(Locale.ROOT), f[3], f[4]);
                if (o == 0) continue;
                Map<String, Object> m = new LinkedHashMap<>();
                m.put("rsid", f[2]);
                m.put("strand_flip", Math.abs(o) == 2);
                double all = num(f[5]);
                m.put("af", o > 0 ? all : 1 - all);
                for (int k = 0; k < POPS.length; k++) {
                    double v = num(f[6 + k]);
                    m.put("af_" + POPS[k], Double.isNaN(v) ? null : (o > 0 ? v : 1 - v));
                }
                return m;
            }
        } finally {
            tr.close();
        }
        return null;
    }

    // ── Frequency check of a GWAS file ──────────────────────────────────

    public static class Check {
        public boolean ok;
        public String error, pop, bestPop, freqColumn;
        public boolean minorAlleleFreq;          // the column holds MAF (no allele orientation possible)
        public int nWithFreq, nMatched, nPalindromicSkipped, nStrandFlipped, nSwapSuspect, nLargeDiff;
        public double r;                          // Pearson r of the dataset's frequency vs gnomAD (chosen population)
        public Map<String, Double> rByPop = new LinkedHashMap<>();
        public List<double[]> points = new ArrayList<>(); // thinned (gnomAD, dataset) pairs for the scatter plot

        public String toJson() {
            Map<String, Object> m = new LinkedHashMap<>();
            m.put("ok", ok);
            if (error != null) m.put("error", error);
            m.put("release", RELEASE);
            m.put("pop", pop); m.put("best_pop", bestPop); m.put("freq_column", freqColumn);
            m.put("minor_allele_freq", minorAlleleFreq);
            m.put("n_with_freq", nWithFreq); m.put("n_matched", nMatched); m.put("n_palindromic_skipped", nPalindromicSkipped);
            m.put("n_strand_flipped", nStrandFlipped); m.put("n_swap_suspect", nSwapSuspect); m.put("n_large_diff", nLargeDiff);
            m.put("r", Double.isNaN(r) ? null : r);
            Map<String, Object> rp = new LinkedHashMap<>();
            for (Map.Entry<String, Double> e : rByPop.entrySet()) rp.put(e.getKey(), Double.isNaN(e.getValue()) ? null : e.getValue());
            m.put("r_by_pop", rp);
            List<Object> pts = new ArrayList<>();
            for (double[] p : points) pts.add(Arrays.asList(p[0], p[1]));
            m.put("points", pts);
            return MiniJson.encode(m);
        }
    }

    static final double SWAP_DIFF = 0.3, SWAP_CLOSE = 0.1, LARGE_DIFF = 0.2;

    /** Compares the GWAS file's allele frequency column with gnomAD. pop: gnomAD population, or null for the project's
     *  ancestry. Reads the whole GWAS file once and the gnomAD pack once, in order (no random access). */
    public static Check check(Config cfg, String pop) {
        Check r = new Check();
        if (!available()) { r.error = "The gnomAD frequency pack is not installed (run setup)."; return r; }
        if (cfg.colMaf == null || cfg.colMaf.isEmpty()) { r.error = "No allele frequency column is mapped for this dataset."; return r; }
        r.pop = pop != null ? pop : popFor(cfg.ancestry);
        if (r.pop == null) r.pop = "nfe";
        r.freqColumn = cfg.colMaf;
        boolean b38 = GenomeLiftover.isGrch38(cfg.genomeBuild);
        // GWAS SNPs with a frequency, by GRCh37 chromosome -> position
        Map<String, Map<Long, String[]>> want = new HashMap<>();
        int above = 0;
        try (BufferedReader br = gwasio.GwasFiles.open(new File(cfg.gwasFile))) {
            String[] h = br.readLine().trim().split("\t");
            int iC = GwasParser.colIdx(h, cfg.colChr), iP = GwasParser.colIdx(h, cfg.colPos), iA = GwasParser.colIdx(h, cfg.colEa),
                iB = GwasParser.colIdx(h, cfg.colNea), iF = GwasParser.colIdx(h, cfg.colMaf);
            if (iC < 0 || iP < 0 || iA < 0 || iB < 0 || iF < 0) { r.error = "Chromosome, position, alleles or frequency column not found."; return r; }
            String line;
            while ((line = br.readLine()) != null) {
                String[] f = line.split("\t", -1);
                if (f.length <= Math.max(Math.max(iC, iP), Math.max(Math.max(iA, iB), iF))) continue;
                double fr = num(f[iF].trim());
                if (!(fr >= 0 && fr <= 1)) continue;
                String a = f[iA].trim().toUpperCase(Locale.ROOT), b = f[iB].trim().toUpperCase(Locale.ROOT);
                if (a.length() != 1 || b.length() != 1) continue;
                long pos;
                try { pos = Long.parseLong(f[iP].trim()); } catch (NumberFormatException e) { continue; }
                String c = MultiLocusScanner.normalizeChr(f[iC].trim()).replace("chr", "");
                if (b38) { pos = GenomeLiftover.position("GRCh38", "GRCh37", c, pos); if (pos <= 0) continue; }
                r.nWithFreq++;
                if (fr > 0.5) above++;
                want.computeIfAbsent(c, k -> new HashMap<>()).put(pos, new String[]{a, b, f[iF].trim()});
            }
        } catch (Exception e) { r.error = "Could not read the GWAS file: " + e.getMessage(); return r; }
        if (r.nWithFreq == 0) { r.error = "No SNP with a usable allele frequency."; return r; }
        // a column that never exceeds 0.5 is a minor-allele frequency: compare with gnomAD's minor-allele frequency
        r.minorAlleleFreq = above == 0;

        int pi = Arrays.asList(POPS).indexOf(r.pop);
        double[][] sums = new double[POPS.length + 1][5];   // per population (last = chosen): n, sx, sy, sxx, syy, and sxy below
        double[] sxy = new double[POPS.length];
        Random rnd = new Random(42);
        Map<Long, double[]> grid = new LinkedHashMap<>();
        try (BufferedReader br = new BufferedReader(new InputStreamReader(new GZIPInputStream(new FileInputStream(file()), 1 << 16),
                StandardCharsets.US_ASCII), 1 << 16)) {
            String line;
            Map<Long, String[]> cur = null;
            String curChr = null;
            while ((line = br.readLine()) != null) {
                if (line.startsWith("#") || line.startsWith("chr\t")) continue;
                int t1 = line.indexOf('\t');
                String c = line.substring(0, t1);
                if (!c.equals(curChr)) { curChr = c; cur = want.get(c); }
                if (cur == null) continue;
                int t2 = line.indexOf('\t', t1 + 1);
                String[] g = cur.get(Long.parseLong(line.substring(t1 + 1, t2)));
                if (g == null) continue;
                String[] f = line.split("\t", -1);
                if (palindromic(g[0], g[1])) { r.nPalindromicSkipped++; continue; }
                int o = orient(g[0], g[1], f[3], f[4]);
                if (o == 0) continue;
                r.nMatched++;
                if (Math.abs(o) == 2) r.nStrandFlipped++;
                double y = num(g[2]);
                for (int k = 0; k < POPS.length; k++) {
                    double v = num(f[6 + k]);
                    if (Double.isNaN(v)) continue;
                    double x = r.minorAlleleFreq ? Math.min(v, 1 - v) : (o > 0 ? v : 1 - v);
                    double[] s = sums[k];
                    s[0]++; s[1] += x; s[2] += y; s[3] += x * x; s[4] += y * y; sxy[k] += x * y;
                    if (k == pi) {
                        if (!r.minorAlleleFreq && Math.abs(y - x) > SWAP_DIFF && Math.abs(y - (1 - x)) < SWAP_CLOSE && Math.abs(x - 0.5) > 0.1) r.nSwapSuspect++;
                        if (Math.abs(y - x) > LARGE_DIFF) r.nLargeDiff++;
                        grid.putIfAbsent(Math.round(x * 200) * 1000L + Math.round(y * 200), new double[]{round3(x), round3(y)});
                    }
                }
            }
        } catch (Exception e) { r.error = "Could not read the gnomAD pack: " + e.getMessage(); return r; }
        double best = -2;
        for (int k = 0; k < POPS.length; k++) {
            double[] s = sums[k];
            double n = s[0], cov = sxy[k] / n - (s[1] / n) * (s[2] / n);
            double vx = s[3] / n - Math.pow(s[1] / n, 2), vy = s[4] / n - Math.pow(s[2] / n, 2);
            double rr = n > 10 && vx > 0 && vy > 0 ? cov / Math.sqrt(vx * vy) : Double.NaN;
            r.rByPop.put(POPS[k], rr);
            // asj and oth are small groups: never named as the best fit
            if (!Double.isNaN(rr) && rr > best && !POPS[k].equals("asj") && !POPS[k].equals("oth")) { best = rr; r.bestPop = POPS[k]; }
        }
        r.r = r.rByPop.getOrDefault(r.pop, Double.NaN);
        r.points = new ArrayList<>(grid.values());
        if (r.points.size() > 6000) { Collections.shuffle(r.points, rnd); r.points = r.points.subList(0, 6000); }
        r.ok = r.nMatched > 0;
        if (!r.ok) r.error = "No SNP of the dataset was found in gnomAD (check the genome build).";
        return r;
    }

    static double round3(double v) { return Math.round(v * 1000) / 1000.0; }

    // ── Building the indexed pack ───────────────────────────────────────

    /** java GnomadAf index <in.tsv.gz> <out.tsv.gz>: rewrites a gzip TSV (header line, then rows grouped by chromosome
     *  and sorted by position in column 2) as BGZF and writes the tabix index (.tbi) next to it.
     *  java GnomadAf index-bed ...: the same for intervals (0-based start in column 2, end in column 3). */
    public static void main(String[] args) throws Exception {
        if (args.length != 3 || !(args[0].equals("index") || args[0].equals("index-bed"))) {
            System.err.println("usage: java GnomadAf index|index-bed <in.tsv.gz> <out.tsv.gz>");
            System.exit(2);
        }
        final boolean bed = args[0].equals("index-bed");
        File out = new File(args[2]);
        htsjdk.tribble.index.tabix.TabixFormat fmt = bed ? htsjdk.tribble.index.tabix.TabixFormat.BED
            : new htsjdk.tribble.index.tabix.TabixFormat(htsjdk.tribble.index.tabix.TabixFormat.GENERIC_FLAGS, 1, 2, 2, '#', 0);
        htsjdk.tribble.index.tabix.TabixIndexCreator idx = new htsjdk.tribble.index.tabix.TabixIndexCreator(fmt);
        long n = 0;
        htsjdk.samtools.util.BlockCompressedOutputStream bo = new htsjdk.samtools.util.BlockCompressedOutputStream(out);
        try (BufferedReader br = new BufferedReader(new InputStreamReader(new GZIPInputStream(new FileInputStream(args[1]), 1 << 16),
                StandardCharsets.US_ASCII), 1 << 16)) {
            String line;
            boolean header = true;
            while ((line = br.readLine()) != null) {
                if (header) { bo.write(("#" + line + "\n").getBytes(StandardCharsets.US_ASCII)); header = false; continue; }
                if (line.startsWith("chr\t")) continue;
                long start = bo.getFilePointer();
                bo.write((line + "\n").getBytes(StandardCharsets.US_ASCII));
                int t1 = line.indexOf('\t'), t2 = line.indexOf('\t', t1 + 1);
                final String chr = line.substring(0, t1);
                final int pos = Integer.parseInt(line.substring(t1 + 1, t2)) + (bed ? 1 : 0);   // features are 1-based
                int t3 = bed ? line.indexOf('\t', t2 + 1) : -1;
                final int end = bed ? Integer.parseInt(line.substring(t2 + 1, t3 < 0 ? line.length() : t3)) : pos;
                idx.addFeature(new htsjdk.tribble.Feature() {
                    public String getContig() { return chr; }
                    public int getStart() { return pos; }
                    public int getEnd() { return end; }
                }, start);
                if (++n % 5_000_000 == 0) System.out.println(n + " rows");
            }
            htsjdk.tribble.index.Index ix = idx.finalizeIndex(bo.getFilePointer());
            bo.close();   // writes the BGZF end marker
            ix.write(new File(out.getPath() + ".tbi"));
        } catch (Exception e) {
            bo.close();
            throw e;
        }
        System.out.println("wrote " + out + " (" + n + " rows) and its .tbi");
    }
}
