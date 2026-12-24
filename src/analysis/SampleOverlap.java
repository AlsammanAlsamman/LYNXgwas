import java.io.*;
import java.util.*;
import java.util.function.Consumer;

/**
 * Sample overlap between datasets from the correlation of their null Z scores.
 *
 * For two GWAS that share samples, the Z scores of SNPs with no true effect are correlated, with correlation close to
 * (shared samples) / sqrt(N1 N2) times the phenotypic correlation; for case-control studies of one disease that share
 * cohorts this is about the share of samples in common. Each dataset is reduced once to a profile: Z = beta / SE (log OR
 * / SE) on the HapMap3 SNPs of the LD-score files, signed for the first allele of a canonical allele pair (the smaller of
 * the pair and its strand complement, either order), strand-ambiguous SNPs left out. A pair's estimate is the Pearson
 * correlation of Z on the SNPs with |Z| < 2 in both (the null-SNP rule of the joint fine-mapping), when at least
 * {@link #MIN_NULL} such SNPs are shared. SNPs are matched by rsID, so datasets on GRCh37 and GRCh38 can be compared.
 */
public final class SampleOverlap {
    private SampleOverlap() {}

    public static final double NULL_Z = 2.0;
    /** Above this the pair is reported as sharing samples (the meta-analysis uses the same cut-off). */
    public static final double FLAG = MetaAnalysis.OVERLAP_FLAG;
    public static final int MIN_NULL = 1000;
    static final String CACHE_NAME = "null_z_hm3.bin";
    static final int VERSION = 1;

    /** One dataset reduced to its HapMap3 Z scores; idx ascending (index into the sorted HapMap3 rsID list). */
    public static final class Profile {
        public String stamp;
        public int[] idx;
        public float[] z;
        public byte[] allele;
        public int size() { return idx.length; }
    }

    /** One pair's estimate. r is NaN when fewer than MIN_NULL null SNPs are shared. */
    public static final class Pair {
        public double r = Double.NaN;
        public int shared, nullSnps;
        public boolean flagged() { return !Double.isNaN(r) && r > FLAG; }
    }

    // ── HapMap3 SNPs: one global index by rsID, and per build a position -> index map ──

    private static String[] hm3;
    private static final Map<String, Map<Long, Integer>> byBuild = new HashMap<>();

    static synchronized String[] hm3Ids() throws IOException {
        if (hm3 != null) return hm3;
        TreeSet<String> ids = new TreeSet<>();
        File dir = RefBuild.ldscDir("GRCh37");
        for (int c = 1; c <= 22; c++) readLd(new File(dir, c + ".l2.ldscore.gz"), (chr, snp, bp) -> ids.add(snp));
        if (ids.isEmpty()) throw new IOException("The HapMap3 LD-score files are missing (" + dir + "); install the LD score data first");
        hm3 = ids.toArray(new String[0]);
        return hm3;
    }

    static synchronized Map<Long, Integer> positions(String build) throws IOException {
        String b = GenomeLiftover.isGrch38(build) ? "GRCh38" : "GRCh37";
        Map<Long, Integer> m = byBuild.get(b);
        if (m != null) return m;
        String[] ids = hm3Ids();
        Map<Long, Integer> out = new HashMap<>(ids.length * 2);
        File dir = RefBuild.ldscDir(b);
        for (int c = 1; c <= 22; c++)
            readLd(new File(dir, c + ".l2.ldscore.gz"), (chr, snp, bp) -> {
                int i = Arrays.binarySearch(ids, snp);
                if (i >= 0) out.put(chr * 10_000_000_000L + bp, i);
            });
        byBuild.put(b, out);
        return out;
    }

    interface LdRow { void accept(int chr, String snp, long bp); }

    private static void readLd(File f, LdRow row) throws IOException {
        if (!f.isFile()) return;
        try (BufferedReader br = gwasio.GwasFiles.open(f)) {
            br.readLine();
            String line;
            while ((line = br.readLine()) != null) {
                String[] p = line.split("\t");
                if (p.length < 3) continue;
                try { row.accept(Integer.parseInt(p[0]), p[1], Long.parseLong(p[2])); } catch (NumberFormatException ignored) {}
            }
        }
    }

    // ── Profiles ──

    /** What the profile depends on: the file and the columns that make Z. A changed stamp means recompute. */
    public static String stamp(Config cfg) {
        File f = new File(cfg.gwasFile);
        return VERSION + "|" + f.getAbsolutePath() + "|" + f.length() + "|" + f.lastModified() + "|" + cfg.genomeBuild + "|"
            + cfg.colChr + "|" + cfg.colPos + "|" + cfg.colEa + "|" + cfg.colNea + "|" + cfg.colBeta + "|" + cfg.colOr + "|"
            + cfg.colSe + "|" + cfg.colPvalue + "|" + cfg.effectType;
    }

    /** The cached profile of a project, computed (and cached in its folder) when missing or out of date. */
    public static Profile profile(File projectDir, Config cfg, Consumer<String> log) throws IOException {
        File cache = new File(projectDir, "cache/" + CACHE_NAME);
        String st = stamp(cfg);
        Profile p = readCache(cache, st);
        if (p != null) return p;
        log.accept(projectDir.getName() + ": reading the summary statistics");
        p = compute(cfg);
        p.stamp = st;
        writeCache(cache, p);
        log.accept(projectDir.getName() + ": " + p.size() + " HapMap3 SNPs");
        return p;
    }

    static Profile compute(Config cfg) throws IOException {
        Map<Long, Integer> pos = positions(cfg.genomeBuild);
        File gwas = new File(cfg.gwasFile);
        if (!gwas.isFile() && new File(cfg.gwasFile + ".gz").isFile()) gwas = new File(cfg.gwasFile + ".gz");
        if (!gwas.isFile()) throw new IOException("GWAS file not found: " + cfg.gwasFile);
        boolean or = "OR".equalsIgnoreCase(cfg.effectType);
        TreeMap<Integer, float[]> got = new TreeMap<>();   // idx -> {z, allele code}
        try (BufferedReader br = gwasio.GwasFiles.open(gwas)) {
            String header = br.readLine();
            if (header == null) throw new IOException("GWAS file is empty");
            String sep = header.contains("\t") ? "\t" : "\\s+";
            List<String> h = Arrays.asList(header.trim().split(sep));
            int iChr = h.indexOf(cfg.colChr), iPos = h.indexOf(cfg.colPos), iEa = h.indexOf(cfg.colEa), iNea = h.indexOf(cfg.colNea);
            int iBeta = cfg.colBeta.isEmpty() ? -1 : h.indexOf(cfg.colBeta), iOr = cfg.colOr.isEmpty() ? -1 : h.indexOf(cfg.colOr);
            int iSe = cfg.colSe.isEmpty() ? -1 : h.indexOf(cfg.colSe), iP = cfg.colPvalue.isEmpty() ? -1 : h.indexOf(cfg.colPvalue);
            if (iChr < 0 || iPos < 0 || iEa < 0 || iNea < 0) throw new IOException("Chromosome, position or allele columns not found in the GWAS file header");
            if (iBeta < 0 && iOr < 0) throw new IOException("Need an effect column (beta or OR) for the direction of Z");
            if (iSe < 0 && iP < 0) throw new IOException("Need a standard error or a p-value column");
            String line;
            while ((line = br.readLine()) != null) {
                String[] f = sep.equals("\t") ? line.split("\t", -1) : line.trim().split(sep);
                if (f.length <= Math.max(Math.max(iChr, iPos), Math.max(iEa, iNea))) continue;
                String cs = f[iChr].trim();
                if (cs.regionMatches(true, 0, "chr", 0, 3)) cs = cs.substring(3);
                int c; long bp;
                try { c = Integer.parseInt(cs); bp = Long.parseLong(f[iPos].trim()); } catch (NumberFormatException e) { continue; }
                Integer j = pos.get(c * 10_000_000_000L + bp);
                if (j == null || got.containsKey(j)) continue;
                int code = alleleCode(f[iEa].trim().toUpperCase(Locale.ROOT), f[iNea].trim().toUpperCase(Locale.ROOT));
                if (code == 0) continue;
                double b = parse(f, iBeta >= 0 ? iBeta : iOr);
                if (iBeta < 0 || (or && iOr < 0)) b = b > 0 ? Math.log(b) : Double.NaN;
                if (Double.isNaN(b)) continue;
                double se = iSe >= 0 ? parse(f, iSe) : Double.NaN, z;
                if (se > 0) z = b / se;
                else {
                    double p = iP >= 0 ? parse(f, iP) : Double.NaN;
                    if (!(p > 0 && p <= 1)) continue;
                    z = Math.signum(b) * Math.sqrt(LdscRegression.chi2FromP(p));
                }
                if (Double.isNaN(z) || Double.isInfinite(z)) continue;
                got.put(j, new float[]{(float) (code < 0 ? -z : z), Math.abs(code)});
            }
        }
        Profile p = new Profile();
        p.idx = new int[got.size()]; p.z = new float[got.size()]; p.allele = new byte[got.size()];
        int k = 0;
        for (Map.Entry<Integer, float[]> e : got.entrySet()) {
            p.idx[k] = e.getKey(); p.z[k] = e.getValue()[0]; p.allele[k] = (byte) e.getValue()[1]; k++;
        }
        return p;
    }

    private static double parse(String[] f, int i) {
        if (i < 0 || i >= f.length) return Double.NaN;
        try { return Double.parseDouble(f[i].trim()); } catch (NumberFormatException e) { return Double.NaN; }
    }

    private static int base(char c) { return c == 'A' ? 1 : c == 'C' ? 2 : c == 'G' ? 3 : c == 'T' ? 4 : 0; }
    private static char comp(char c) { return c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A'; }

    /**
     * The canonical allele pair of a SNP as a code 1..255 (first allele x 16 + second), negative when Z must be flipped
     * to be signed for the canonical first allele; 0 for indels and strand-ambiguous (A/T, C/G) SNPs.
     */
    static int alleleCode(String ea, String nea) {
        if (ea.length() != 1 || nea.length() != 1) return 0;
        char a = ea.charAt(0), b = nea.charAt(0);
        if (base(a) == 0 || base(b) == 0 || a == b || comp(a) == b) return 0;
        String[] forms = {"" + a + b, "" + b + a, "" + comp(a) + comp(b), "" + comp(b) + comp(a)};
        String min = forms[0];
        for (String s : forms) if (s.compareTo(min) < 0) min = s;
        int code = base(min.charAt(0)) * 16 + base(min.charAt(1));
        boolean same = min.equals(forms[0]) || min.equals(forms[2]);
        return same ? code : -code;
    }

    private static Profile readCache(File f, String stamp) {
        if (!f.isFile()) return null;
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(new FileInputStream(f)))) {
            if (!in.readUTF().equals(stamp)) return null;
            Profile p = new Profile();
            p.stamp = stamp;
            int n = in.readInt();
            p.idx = new int[n]; p.z = new float[n]; p.allele = new byte[n];
            for (int i = 0; i < n; i++) { p.idx[i] = in.readInt(); p.z[i] = in.readFloat(); p.allele[i] = in.readByte(); }
            return p;
        } catch (IOException e) {
            return null;
        }
    }

    private static void writeCache(File f, Profile p) throws IOException {
        f.getParentFile().mkdirs();
        File tmp = new File(f.getPath() + ".tmp");
        try (DataOutputStream out = new DataOutputStream(new BufferedOutputStream(new FileOutputStream(tmp)))) {
            out.writeUTF(p.stamp);
            out.writeInt(p.size());
            for (int i = 0; i < p.size(); i++) { out.writeInt(p.idx[i]); out.writeFloat(p.z[i]); out.writeByte(p.allele[i]); }
        }
        if (f.exists() && !f.delete()) throw new IOException("Cannot replace " + f);
        if (!tmp.renameTo(f)) throw new IOException("Cannot write " + f);
    }

    // ── Pairs ──

    public static Pair pair(Profile a, Profile b) {
        Pair out = new Pair();
        double n = 0, sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
        for (int i = 0, j = 0; i < a.size() && j < b.size(); ) {
            if (a.idx[i] < b.idx[j]) { i++; continue; }
            if (a.idx[i] > b.idx[j]) { j++; continue; }
            if (a.allele[i] == b.allele[j]) {
                out.shared++;
                double x = a.z[i], y = b.z[j];
                if (Math.abs(x) < NULL_Z && Math.abs(y) < NULL_Z) {
                    n++; sa += x; sb += y; saa += x * x; sbb += y * y; sab += x * y;
                }
            }
            i++; j++;
        }
        out.nullSnps = (int) n;
        if (n >= MIN_NULL) {
            double cov = sab / n - sa / n * sb / n, va = saa / n - (sa / n) * (sa / n), vb = sbb / n - (sb / n) * (sb / n);
            if (va > 0 && vb > 0) out.r = cov / Math.sqrt(va * vb);
        }
        return out;
    }
}
