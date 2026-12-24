import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.Consumer;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

/**
 * Meta-analysis of several projects' GWAS summary statistics into one new GWAS file, which then becomes a project
 * of its own (loci, fine-mapping and the rest run on it as on any dataset).
 *
 * Methods (as in the published tools; same statistics, implemented here so that no extra program is needed):
 *   ivw         METAL "SCHEME STDERR": fixed-effect inverse-variance weighting, with Cochran's Q, I2 and its P
 *               (METAL's ANALYZE HETEROGENEITY). Willer, Li, Abecasis, Bioinformatics 2010.
 *   samplesize  METAL "SCHEME SAMPLESIZE": signed Z of each dataset weighted by sqrt(N).
 *   mrmega      MR-MEGA (Magi et al., Hum Mol Genet 2017), following MR-MEGA v0.2: axes of genetic variation from
 *               classical MDS of the mean squared allele-frequency difference between datasets (one variant per
 *               1 Mb with 0.01 < EAF < 0.99 in every dataset); per variant a weighted regression of the effects
 *               on the axes (weights 1/SE^2): association chi2 = TSS0 - RSS (T+1 df), ancestry heterogeneity
 *               TSS - RSS (T df), residual heterogeneity RSS (K-T-1 df), lnBF = (chi2_assoc - (T+1) ln K) / 2;
 *               coefficient SEs scaled by RSS / (K - T - 1). Needs K - 2 > T datasets at a variant.
 * Optional genomic control of each input (METAL GENOMICCONTROL / MR-MEGA --gc): SE x sqrt(lambda) when lambda > 1.
 *
 * Alleles are aligned to the first dataset that has the variant (swaps and, for non-A/T, non-C/G SNPs, strand
 * flips); positions in mixed-build inputs are lifted to GRCh38. Inputs are split by chromosome into a work folder
 * first, so memory holds one chromosome at a time.
 */
public class MetaAnalysis {

    public static class Input {
        public String id;
        public Config cfg;
        public Input(String id, Config cfg) { this.id = id; this.cfg = cfg; }
    }

    /**
     * The disease all inputs share, for the new project's disease name (its histone tracks and disease grouping):
     * each input's own disease name, else its id prefix ("sle" of sle-src-bentham2015); "" when they differ or
     * one has neither.
     */
    public static String sharedDisease(List<Input> inputs) { return sharedDisease(inputs, true); }

    /** Same; with useIdPrefix false only the inputs' own disease names count (server ids are user-chosen names). */
    public static String sharedDisease(List<Input> inputs, boolean useIdPrefix) {
        String shared = null;
        for (Input in : inputs) {
            String d = in.cfg.diseaseName == null ? "" : in.cfg.diseaseName.trim();
            if (d.isEmpty() && useIdPrefix && in.id != null) { int k = in.id.indexOf('-'); d = k > 0 ? in.id.substring(0, k) : ""; }
            if (d.isEmpty()) return "";
            if (shared == null) shared = d;
            else if (!shared.equalsIgnoreCase(d)) return "";
        }
        return shared == null ? "" : shared;
    }

    public static class Options {
        public String method = "ivw";
        public boolean gc = false;
        public int pcs = -1;              // MR-MEGA axes; -1 = min(3, K - 3)
        public int minDatasets = 2;
    }

    public static class Result {
        public boolean ok;
        public String error, build, method;
        public long nVariants, nWritten;
        public int pcs;
        public List<String> ids = new ArrayList<>();
        public double[] lambda;
        public double[] effectScale;      // median SE x sqrt(2pq) x sqrt(N_eff) per dataset (about 2 on the log-odds scale)
        public double[][] axes;           // MR-MEGA: dataset x axis
        public int nDistanceVariants;
        public List<String> lifted = new ArrayList<>();
        /** Correlation of the null Z scores (|z| < 1.96 in both) of every pair: sample overlap or related samples
         *  inflate it; above OVERLAP_FLAG the pair is reported. NaN when fewer than 1000 shared null variants. */
        public double[][] nullZCorr;
        public List<String> overlapping = new ArrayList<>();
    }

    public static final double OVERLAP_FLAG = 0.1;

    static final double MEDIAN_CHI2_1 = 0.4549364;

    /** One input row after reading: alleles as given, effect on the log scale. */
    static final class Row {
        long pos; String ea, nea, rsid; double beta, se, p, eaf, n;
    }

    public static Result run(List<Input> inputs, Options opt, File out, File work, Consumer<String> log) throws IOException {
        Result r = new Result();
        r.method = opt.method;
        int K = inputs.size();
        if (K < 2) { r.error = "At least two datasets are needed."; return r; }
        for (Input in : inputs) r.ids.add(in.id);
        boolean any38 = false;
        for (Input in : inputs) any38 |= GenomeLiftover.isGrch38(in.cfg.genomeBuild);
        r.build = any38 ? "GRCh38" : "GRCh37";
        boolean mrmega = opt.method.equals("mrmega");
        if (mrmega) {
            r.pcs = opt.pcs > 0 ? opt.pcs : Math.max(1, Math.min(3, K - 3));
            if (K - 2 <= r.pcs) { r.error = "MR-MEGA with " + r.pcs + " axes needs at least " + (r.pcs + 3) + " datasets."; return r; }
            for (Input in : inputs) if (in.cfg.colMaf == null || in.cfg.colMaf.isEmpty()) {
                r.error = "MR-MEGA needs the effect-allele frequency of every dataset; " + in.id + " has none mapped."; return r; }
        }
        deleteTree(work);
        Files.createDirectories(work.toPath());

        // 1. split every input by chromosome (positions in the output build), per-dataset lambda for GC
        r.lambda = new double[K];
        r.effectScale = new double[K];
        Set<String> chroms = new TreeSet<>(MetaAnalysis::chrOrder);
        for (int k = 0; k < K; k++) {
            Input in = inputs.get(k);
            boolean lift = any38 && !GenomeLiftover.isGrch38(in.cfg.genomeBuild);
            if (lift) r.lifted.add(in.id);
            log.accept("reading " + in.id + (lift ? " (lifting to GRCh38)" : ""));
            double[] seIdx = new double[1];
            r.lambda[k] = split(in.cfg, k, lift, work, chroms, seIdx);
            Config c = in.cfg;
            double neff = c.nCases > 0 && c.nControls > 0 ? 4.0 / (1.0 / c.nCases + 1.0 / c.nControls) : c.sampleN;
            r.effectScale[k] = neff > 0 ? seIdx[0] * Math.sqrt(neff) : Double.NaN;
            log.accept(String.format(Locale.ROOT, "  %s: lambda %.3f, effect scale %.3g", in.id, r.lambda[k], r.effectScale[k]));
        }
        // inverse-variance weights need one effect scale: a linear-model (0/1) GWAS of a binary trait has SEs far smaller
        // than log-odds GWAS of the same N, and would swamp the others. SE x sqrt(2pq) x sqrt(N_eff) is about 2 on the
        // log-odds scale; datasets more than 3-fold apart are refused (the sample-size scheme does not need effects)
        if (opt.method.equals("ivw") || opt.method.equals("mrmega")) {
            double lo = Double.MAX_VALUE, hi = 0;
            for (double v : r.effectScale) if (v > 0) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
            if (hi > 0 && hi / lo > 3) {
                StringBuilder s = new StringBuilder();
                for (int k = 0; k < K; k++) s.append(k > 0 ? ", " : "").append(inputs.get(k).id).append(String.format(Locale.ROOT, " %.2g", r.effectScale[k]));
                r.error = "The datasets' effects are on different scales (SE x sqrt(2pq N_eff): " + s
                    + "; about 2 for log odds). Use the sample-size scheme, or check the effect type and sample sizes.";
                deleteTree(work);
                return r;
            }
        }
        double[] seScale = new double[K];
        for (int k = 0; k < K; k++) seScale[k] = opt.gc && r.lambda[k] > 1 ? Math.sqrt(r.lambda[k]) : 1;

        // 2. MR-MEGA axes from allele-frequency distances
        double[][] axes = null;
        if (mrmega) {
            List<double[]> eafs = new ArrayList<>();
            for (String c : chroms) {
                Map<Long, double[]> perBin = new TreeMap<>();
                List<Map.Entry<String, Row[]>> byPos = new ArrayList<>(merge(c, K, work).entrySet());
                byPos.sort(Comparator.comparingLong(e -> e.getValue()[firstPresent(e.getValue())].pos));
                for (Map.Entry<String, Row[]> e : byPos) {
                    Row[] rows = e.getValue();
                    double[] f = new double[K];
                    boolean all = true;
                    for (int k = 0; k < K && all; k++) {
                        if (rows[k] == null || !(rows[k].eaf > 0.01 && rows[k].eaf < 0.99)) all = false;
                        else f[k] = rows[k].eaf;
                    }
                    if (all) perBin.put(rows[firstPresent(rows)].pos / 1_000_000L, f);   // one variant per 1 Mb (the last, as MR-MEGA)
                }
                eafs.addAll(perBin.values());
            }
            r.nDistanceVariants = eafs.size();
            if (eafs.size() < 10) { r.error = "Too few variants present in every dataset to compute the axes (" + eafs.size() + ")."; return r; }
            double[][] D = new double[K][K];
            for (int i = 0; i < K; i++) for (int j = i + 1; j < K; j++) {
                double s = 0;
                for (double[] f : eafs) s += (f[i] - f[j]) * (f[i] - f[j]);
                D[i][j] = D[j][i] = s / eafs.size();
            }
            axes = mds(D, r.pcs);
            r.axes = axes;
            log.accept("axes of genetic variation from " + eafs.size() + " variants");
        }

        // 3. per chromosome: combine; null-Z correlation of every pair on the way
        double[][][] zs = new double[K][K][6];
        OutputStream os = out.getName().endsWith(".gz") ? new GZIPOutputStream(new FileOutputStream(out), 1 << 16) : new FileOutputStream(out);
        try (BufferedWriter w = new BufferedWriter(new OutputStreamWriter(os, StandardCharsets.UTF_8), 1 << 16)) {
            w.write(header(opt.method, r.pcs));
            for (String c : chroms) {
                Map<String, Row[]> m = merge(c, K, work);
                List<Map.Entry<String, Row[]>> list = new ArrayList<>(m.entrySet());
                list.sort(Comparator.comparingLong(e -> e.getValue()[firstPresent(e.getValue())].pos));
                for (Map.Entry<String, Row[]> e : list) {
                    r.nVariants++;
                    Row[] rs = e.getValue();
                    for (int i = 0; i < K; i++) {
                        if (rs[i] == null) continue;
                        double zi = rs[i].beta / rs[i].se;
                        if (Math.abs(zi) >= 1.96) continue;
                        for (int j = i + 1; j < K; j++) {
                            if (rs[j] == null) continue;
                            double zj = rs[j].beta / rs[j].se;
                            if (Math.abs(zj) >= 1.96) continue;
                            double[] a = zs[i][j];
                            a[0]++; a[1] += zi; a[2] += zj; a[3] += zi * zi; a[4] += zj * zj; a[5] += zi * zj;
                        }
                    }
                    String line = mrmega ? mrmegaLine(c, e.getValue(), seScale, axes, r.pcs) : metalLine(c, e.getValue(), seScale, opt);
                    if (line != null && countPresent(e.getValue()) >= opt.minDatasets) { w.write(line); r.nWritten++; }
                }
                log.accept("chr" + c + " done");
            }
        }
        deleteTree(work);
        r.nullZCorr = new double[K][K];
        for (int i = 0; i < K; i++) {
            r.nullZCorr[i][i] = 1;
            for (int j = i + 1; j < K; j++) {
                double[] a = zs[i][j];
                double n = a[0], cov = a[5] / n - a[1] / n * a[2] / n, vi = a[3] / n - Math.pow(a[1] / n, 2), vj = a[4] / n - Math.pow(a[2] / n, 2);
                double c = n >= 1000 && vi > 0 && vj > 0 ? cov / Math.sqrt(vi * vj) : Double.NaN;
                r.nullZCorr[i][j] = r.nullZCorr[j][i] = c;
                if (c > OVERLAP_FLAG) r.overlapping.add(String.format(Locale.ROOT, "%s and %s (r = %.2f)", inputs.get(i).id, inputs.get(j).id, c));
            }
        }
        r.ok = r.nWritten > 0;
        if (!r.ok) r.error = "No variant was shared by enough datasets.";
        return r;
    }

    // ── Reading and aligning ────────────────────────────────────────────

    static double split(Config cfg, int k, boolean lift, File work, Set<String> chroms, double[] seIdxOut) throws IOException {
        Map<String, BufferedWriter> ws = new HashMap<>();
        List<Double> chi = new ArrayList<>(), seq = new ArrayList<>();   // seq: SE x sqrt(2pq) of SNPs with 0.05 < EAF < 0.95
        try (BufferedReader br = gwasio.GwasFiles.open(new File(cfg.gwasFile))) {
            String[] h = br.readLine().trim().split("\t");
            int iC = GwasParser.colIdx(h, cfg.colChr), iP = GwasParser.colIdx(h, cfg.colPos), iA = GwasParser.colIdx(h, cfg.colEa),
                iB = GwasParser.colIdx(h, cfg.colNea), iPv = GwasParser.colIdx(h, cfg.colPvalue),
                iBe = cfg.colBeta.isEmpty() ? -1 : GwasParser.colIdx(h, cfg.colBeta), iOr = cfg.colOr.isEmpty() ? -1 : GwasParser.colIdx(h, cfg.colOr),
                iSe = cfg.colSe.isEmpty() ? -1 : GwasParser.colIdx(h, cfg.colSe), iF = cfg.colMaf.isEmpty() ? -1 : GwasParser.colIdx(h, cfg.colMaf),
                iN = cfg.colN.isEmpty() ? -1 : GwasParser.colIdx(h, cfg.colN),
                iR = cfg.colRsid.isEmpty() ? -1 : GwasParser.colIdx(h, cfg.colRsid);
            if (iC < 0 || iP < 0 || iA < 0 || iB < 0 || iPv < 0 || (iBe < 0 && iOr < 0))
                throw new IOException(cfg.gwasFile + ": chromosome, position, alleles, P and an effect column are needed");
            boolean orScale = iBe < 0 || "OR".equalsIgnoreCase(cfg.effectType);
            int iEff = iBe >= 0 ? iBe : iOr;
            double nDefault = cfg.sampleN > 0 ? cfg.sampleN : Double.NaN;
            String line;
            while ((line = br.readLine()) != null) {
                String[] f = line.split("\t", -1);
                try {
                    String a = f[iA].trim().toUpperCase(Locale.ROOT), b = f[iB].trim().toUpperCase(Locale.ROOT);
                    if (a.isEmpty() || b.isEmpty() || a.equals(b)) continue;
                    double p = Double.parseDouble(f[iPv].trim());
                    double eff = Double.parseDouble(f[iEff].trim());
                    double beta = orScale ? Math.log(eff) : eff;
                    double se = iSe >= 0 ? num(f[iSe]) : Double.NaN;
                    if (!(se > 0) && p > 0 && p < 1) { double z = -StatsUtil.qnorm(p / 2); se = Math.abs(beta) / z; }
                    if (!(se > 0) || !Double.isFinite(beta) || !(p > 0 && p <= 1)) continue;
                    String c = MultiLocusScanner.normalizeChr(f[iC].trim()).replace("chr", "");
                    long pos = Long.parseLong(f[iP].trim());
                    if (lift) { pos = GenomeLiftover.position("GRCh37", "GRCh38", c, pos); if (pos <= 0) continue; }
                    double eaf = iF >= 0 ? num(f[iF]) : Double.NaN;
                    double n = iN >= 0 ? num(f[iN]) : nDefault;
                    chi.add((beta / se) * (beta / se));
                    if (eaf > 0.05 && eaf < 0.95) seq.add(se * Math.sqrt(2 * eaf * (1 - eaf)));
                    chroms.add(c);
                    BufferedWriter w = ws.get(c);
                    if (w == null) {
                        File d = new File(work, "c" + c);
                        d.mkdirs();
                        w = new BufferedWriter(new FileWriter(new File(d, "d" + k + ".tsv")), 1 << 16);
                        ws.put(c, w);
                    }
                    w.write(pos + "\t" + a + "\t" + b + "\t" + beta + "\t" + se + "\t" + p + "\t" + eaf + "\t" + n + "\t"
                        + (iR >= 0 ? f[iR].trim() : "") + "\n");
                } catch (RuntimeException ignored) { /* malformed row */ }
            }
        } finally {
            for (BufferedWriter w : ws.values()) w.close();
        }
        if (!seq.isEmpty()) {
            double[] q = new double[seq.size()];
            for (int i = 0; i < q.length; i++) q[i] = seq.get(i);
            Arrays.sort(q);
            seIdxOut[0] = q[q.length / 2];
        } else seIdxOut[0] = Double.NaN;
        if (chi.isEmpty()) return 1;
        double[] a = new double[chi.size()];
        for (int i = 0; i < a.length; i++) a[i] = chi.get(i);
        Arrays.sort(a);
        return a[a.length / 2] / MEDIAN_CHI2_1;
    }

    /** Every dataset's rows of one chromosome, keyed by position and allele pair (strand-independent), aligned to the
     *  first dataset that has the variant: rows are rewritten so that ea / nea match that dataset. */
    static Map<String, Row[]> merge(String c, int K, File work) throws IOException {
        Map<String, Row[]> m = new HashMap<>();
        for (int k = 0; k < K; k++) {
            File f = new File(new File(work, "c" + c), "d" + k + ".tsv");
            if (!f.isFile()) continue;
            try (BufferedReader br = new BufferedReader(new FileReader(f), 1 << 16)) {
                String line;
                while ((line = br.readLine()) != null) {
                    String[] x = line.split("\t", -1);
                    Row row = new Row();
                    row.pos = Long.parseLong(x[0]); row.ea = x[1]; row.nea = x[2];
                    row.beta = Double.parseDouble(x[3]); row.se = Double.parseDouble(x[4]); row.p = Double.parseDouble(x[5]);
                    row.eaf = Double.parseDouble(x[6]); row.n = Double.parseDouble(x[7]); row.rsid = x.length > 8 ? x[8] : "";
                    String key = row.pos + ":" + pairKey(row.ea, row.nea);
                    Row[] rs = m.computeIfAbsent(key, z -> new Row[K]);
                    int ref = firstPresent(rs);
                    if (ref >= 0) {
                        Row R = rs[ref];
                        int o = orient(row.ea, row.nea, R.ea, R.nea);
                        if (o == 0) continue;
                        if (o < 0) { row.beta = -row.beta; row.eaf = 1 - row.eaf; }
                        row.ea = R.ea; row.nea = R.nea;
                    }
                    if (rs[k] == null) rs[k] = row;      // a duplicated variant in one dataset: the first row is kept
                }
            }
        }
        return m;
    }

    static String comp(String a) {
        StringBuilder s = new StringBuilder();
        for (int i = a.length() - 1; i >= 0; i--) {
            char ch = a.charAt(i);
            s.append(ch == 'A' ? 'T' : ch == 'T' ? 'A' : ch == 'C' ? 'G' : ch == 'G' ? 'C' : ch);
        }
        return s.toString();
    }

    static boolean palindromic(String a, String b) { return comp(a).equals(b); }

    /** Strand-independent key of an allele pair (palindromic pairs are already their own complement). */
    static String pairKey(String a, String b) {
        String k1 = a.compareTo(b) < 0 ? a + ":" + b : b + ":" + a;
        if (palindromic(a, b)) return k1;
        String ca = comp(a), cb = comp(b);
        String k2 = ca.compareTo(cb) < 0 ? ca + ":" + cb : cb + ":" + ca;
        return k1.compareTo(k2) < 0 ? k1 : k2;
    }

    /** +1 same alleles, -1 swapped (also after a strand flip of non-palindromic pairs), 0 incompatible. */
    static int orient(String ea, String nea, String rea, String rnea) {
        if (ea.equals(rea) && nea.equals(rnea)) return 1;
        if (ea.equals(rnea) && nea.equals(rea)) return -1;
        if (palindromic(ea, nea)) return 0;
        String ce = comp(ea), cn = comp(nea);
        if (ce.equals(rea) && cn.equals(rnea)) return 1;
        if (ce.equals(rnea) && cn.equals(rea)) return -1;
        return 0;
    }

    static int firstPresent(Row[] rs) { for (int k = 0; k < rs.length; k++) if (rs[k] != null) return k; return -1; }

    static int countPresent(Row[] rs) { int n = 0; for (Row x : rs) if (x != null) n++; return n; }

    // ── Statistics ──────────────────────────────────────────────────────

    static String header(String method, int pcs) {
        String base = "chrom\tpos\trsid\tea\tnea\teaf\tbeta\tse\tp\tn\tn_datasets\tdirection";
        if (method.equals("mrmega")) {
            StringBuilder s = new StringBuilder(base);
            for (int t = 1; t <= pcs; t++) s.append("\tbeta_").append(t).append("\tse_").append(t);
            return s + "\tchisq_association\tdf_association\tchisq_ancestry_het\tdf_ancestry_het\tp_ancestry_het"
                + "\tchisq_residual_het\tdf_residual_het\tp_residual_het\tlnbf\n";
        }
        return base + "\tz\thet_q\thet_df\thet_p\thet_i2\n";
    }

    static String common(String c, Row[] rs, int ref) {
        Row R = rs[ref];
        String rsid = "";
        StringBuilder dir = new StringBuilder();
        double fw = 0, fn = 0, n = 0;
        for (Row x : rs) {
            if (x == null) { dir.append('?'); continue; }
            dir.append(x.beta > 0 ? '+' : x.beta < 0 ? '-' : '0');
            if (rsid.isEmpty() && x.rsid != null && x.rsid.startsWith("rs")) rsid = x.rsid;
            double nn = Double.isNaN(x.n) ? 0 : x.n;
            if (!Double.isNaN(x.eaf) && nn > 0) { fw += x.eaf * nn; fn += nn; }
            n += nn;
        }
        return c + "\t" + R.pos + "\t" + rsid + "\t" + R.ea + "\t" + R.nea + "\t" + (fn > 0 ? g(fw / fn) : "NA") + "\t%BETA%\t%SE%\t%P%\t"
            + (n > 0 ? String.valueOf(Math.round(n)) : "NA") + "\t" + countPresent(rs) + "\t" + dir;
    }

    static String metalLine(String c, Row[] rs, double[] seScale, Options opt) {
        int ref = firstPresent(rs);
        if (ref < 0) return null;
        double beta, se, z, p;
        double q = 0, i2 = 0, qp = Double.NaN;
        int df = countPresent(rs) - 1;
        if (opt.method.equals("samplesize")) {
            double num = 0, den = 0;
            for (Row x : rs) {
                if (x == null) continue;
                if (!(x.n > 0)) return null;
                double zi = Math.signum(x.beta) * -StatsUtil.qnorm(Math.max(x.p, 1e-300) / 2);
                double wi = Math.sqrt(x.n);
                num += zi * wi; den += wi * wi;
            }
            z = num / Math.sqrt(den);
            p = 2 * normUpper(Math.abs(z));
            // no effect size on this scheme: beta and se are written on the Z scale (beta = Z, se = 1), so fine-mapping,
            // which works on Z, still runs; the project is marked effect.type = z
            beta = z; se = 1;
        } else {
            double sw = 0, swb = 0;
            for (int k = 0; k < rs.length; k++) {
                Row x = rs[k];
                if (x == null) continue;
                double s = x.se * seScale[k], w = 1 / (s * s);
                sw += w; swb += w * x.beta;
            }
            beta = swb / sw; se = Math.sqrt(1 / sw); z = beta / se;
            p = 2 * normUpper(Math.abs(z));
            for (int k = 0; k < rs.length; k++) {
                Row x = rs[k];
                if (x == null) continue;
                double s = x.se * seScale[k];
                q += (x.beta - beta) * (x.beta - beta) / (s * s);
            }
            if (df > 0) { qp = chi2Upper(q, df); i2 = q > df ? (q - df) / q : 0; }
        }
        return common(c, rs, ref).replace("%BETA%", g(beta)).replace("%SE%", g(se)).replace("%P%", g(pFloor(p)))
            + "\t" + g(z) + "\t" + g(q) + "\t" + df + "\t" + g(qp) + "\t" + g(i2) + "\n";
    }

    static String mrmegaLine(String c, Row[] rs, double[] seScale, double[][] axes, int T) {
        int ref = firstPresent(rs), M = countPresent(rs), N = T + 1;
        if (M - 2 <= T) return null;
        double[] y = new double[M], w = new double[M];
        double[][] X = new double[M][N];
        int j = 0;
        for (int k = 0; k < rs.length; k++) {
            Row x = rs[k];
            if (x == null) continue;
            double s = x.se * seScale[k];
            y[j] = x.beta; w[j] = 1 / (s * s);
            X[j][0] = 1;
            for (int t = 0; t < T; t++) X[j][t + 1] = axes[k][t];
            j++;
        }
        double[][] A = new double[N][N];
        double[] bv = new double[N];
        for (int i = 0; i < M; i++)
            for (int a = 0; a < N; a++) {
                bv[a] += w[i] * X[i][a] * y[i];
                for (int b = 0; b < N; b++) A[a][b] += w[i] * X[i][a] * X[i][b];
            }
        double[][] V = invert(A);
        if (V == null) return null;   // collinear
        double[] coef = new double[N];
        for (int a = 0; a < N; a++) for (int b = 0; b < N; b++) coef[a] += V[a][b] * bv[b];
        double sw = 0, ybar = 0;
        for (int i = 0; i < M; i++) { sw += w[i]; ybar += w[i] * y[i]; }
        ybar /= sw;
        double tss = 0, tss0 = 0, rss = 0;
        for (int i = 0; i < M; i++) {
            double fit = 0;
            for (int a = 0; a < N; a++) fit += coef[a] * X[i][a];
            tss += w[i] * (y[i] - ybar) * (y[i] - ybar);
            tss0 += w[i] * y[i] * y[i];
            rss += w[i] * (fit - y[i]) * (fit - y[i]);
        }
        int ndf = M - N;
        double ssq = rss / ndf;
        double chiA = Math.abs(tss0 - rss), chiH = Math.abs(tss - rss), chiR = Math.abs(rss);
        double pA = chi2Upper(chiA, N), pH = chi2Upper(chiH, T), pR = ndf > 0 ? chi2Upper(chiR, ndf) : Double.NaN;
        double lnbf = (chiA - N * Math.log(M)) / 2;
        StringBuilder s = new StringBuilder(common(c, rs, ref).replace("%BETA%", g(coef[0]))
            .replace("%SE%", g(Math.sqrt(V[0][0] * ssq))).replace("%P%", g(pFloor(pA))));
        for (int t = 1; t <= T; t++) s.append('\t').append(g(coef[t])).append('\t').append(g(Math.sqrt(V[t][t] * ssq)));
        s.append('\t').append(g(chiA)).append('\t').append(N).append('\t').append(g(chiH)).append('\t').append(T).append('\t').append(g(pH))
         .append('\t').append(g(chiR)).append('\t').append(ndf).append('\t').append(g(pR)).append('\t').append(g(lnbf)).append('\n');
        return s.toString();
    }

    /** Classical MDS: double-centred -D/2, the T leading eigenvectors scaled by sqrt(eigenvalue). */
    static double[][] mds(double[][] D, int T) {
        int n = D.length;
        double[] rowMean = new double[n];
        double mean = 0;
        for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) rowMean[i] += D[i][j]; rowMean[i] /= n; mean += rowMean[i]; }
        mean /= n;
        double[][] B = new double[n][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) B[i][j] = -0.5 * (D[i][j] - rowMean[i] - rowMean[j] + mean);
        double[][] vec = new double[n][n];
        double[] val = jacobi(B, vec);
        Integer[] idx = new Integer[n];
        for (int i = 0; i < n; i++) idx[i] = i;
        Arrays.sort(idx, (a, b) -> Double.compare(val[b], val[a]));
        double[][] out = new double[n][T];
        for (int t = 0; t < T; t++) {
            double sv = Math.sqrt(Math.max(0, val[idx[t]]));
            for (int i = 0; i < n; i++) out[i][t] = vec[i][idx[t]] * sv;
        }
        return out;
    }

    /** Eigen-decomposition of a symmetric matrix (cyclic Jacobi); eigenvectors in the columns of vec. */
    static double[] jacobi(double[][] S, double[][] vec) {
        int n = S.length;
        double[][] a = new double[n][];
        for (int i = 0; i < n; i++) { a[i] = S[i].clone(); Arrays.fill(vec[i], 0); vec[i][i] = 1; }
        for (int sweep = 0; sweep < 100; sweep++) {
            double off = 0;
            for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) off += a[i][j] * a[i][j];
            if (off < 1e-30) break;
            for (int p = 0; p < n; p++) for (int q = p + 1; q < n; q++) {
                if (Math.abs(a[p][q]) < 1e-300) continue;
                double th = (a[q][q] - a[p][p]) / (2 * a[p][q]);
                double t = Math.signum(th) / (Math.abs(th) + Math.sqrt(th * th + 1));
                if (th == 0) t = 1;
                double c = 1 / Math.sqrt(t * t + 1), s = t * c;
                for (int k = 0; k < n; k++) {
                    double akp = a[k][p], akq = a[k][q];
                    a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; k++) {
                    double apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < n; k++) {
                    double vkp = vec[k][p], vkq = vec[k][q];
                    vec[k][p] = c * vkp - s * vkq; vec[k][q] = s * vkp + c * vkq;
                }
            }
        }
        double[] val = new double[n];
        for (int i = 0; i < n; i++) val[i] = a[i][i];
        return val;
    }

    /** Inverse by Gauss-Jordan with partial pivoting; null when singular. */
    static double[][] invert(double[][] A) {
        int n = A.length;
        double[][] m = new double[n][2 * n];
        for (int i = 0; i < n; i++) { System.arraycopy(A[i], 0, m[i], 0, n); m[i][n + i] = 1; }
        for (int c = 0; c < n; c++) {
            int piv = c;
            for (int r = c + 1; r < n; r++) if (Math.abs(m[r][c]) > Math.abs(m[piv][c])) piv = r;
            if (Math.abs(m[piv][c]) < 1e-12 * Math.max(1, Math.abs(A[c][c]))) return null;
            double[] t = m[c]; m[c] = m[piv]; m[piv] = t;
            double d = m[c][c];
            for (int k = 0; k < 2 * n; k++) m[c][k] /= d;
            for (int r = 0; r < n; r++) {
                if (r == c) continue;
                double f = m[r][c];
                if (f != 0) for (int k = 0; k < 2 * n; k++) m[r][k] -= f * m[c][k];
            }
        }
        double[][] inv = new double[n][n];
        for (int i = 0; i < n; i++) System.arraycopy(m[i], n, inv[i], 0, n);
        return inv;
    }

    /** P(N(0,1) > z), accurate far into the tail. */
    static double normUpper(double z) { return 0.5 * StatsUtil.erfc(z / Math.sqrt(2)); }

    /** P(chi2_df > x) through the regularized upper incomplete gamma Q(df/2, x/2). */
    static double chi2Upper(double x, int df) {
        if (!(x > 0)) return 1;
        if (df == 1) return StatsUtil.erfc(Math.sqrt(x / 2));
        double a = df / 2.0, xx = x / 2;
        double lg = StatsUtil.logGamma(a);
        if (xx < a + 1) {           // series for P, then Q = 1 - P
            double sum = 1 / a, del = sum, ap = a;
            for (int i = 0; i < 1000; i++) { ap++; del *= xx / ap; sum += del; if (Math.abs(del) < Math.abs(sum) * 1e-15) break; }
            return Math.max(0, 1 - sum * Math.exp(-xx + a * Math.log(xx) - lg));
        }
        double b = xx + 1 - a, c = 1 / 1e-300, d = 1 / b, h = d;   // continued fraction for Q (Lentz)
        for (int i = 1; i < 1000; i++) {
            double an = -i * (i - a);
            b += 2;
            d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300;
            c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300;
            d = 1 / d;
            double del = d * c;
            h *= del;
            if (Math.abs(del - 1) < 1e-15) break;
        }
        return Math.exp(-xx + a * Math.log(xx) - lg) * h;
    }

    static double num(String s) {
        try { s = s.trim(); return s.isEmpty() || s.equalsIgnoreCase("NA") ? Double.NaN : Double.parseDouble(s); }
        catch (NumberFormatException e) { return Double.NaN; }
    }

    /** P below 1e-300 (|Z| > 37) is written as 1e-300: the parsers read doubles, which end near 1e-308. */
    static double pFloor(double p) { return Math.max(p, 1e-300); }

    static String g(double v) {
        if (Double.isNaN(v) || Double.isInfinite(v)) return "NA";
        if (v == 0) return "0";
        return String.format(Locale.ROOT, "%.6g", v);
    }

    static int chrOrder(String a, String b) {
        return Integer.compare(chrRank(a), chrRank(b)) != 0 ? Integer.compare(chrRank(a), chrRank(b)) : a.compareTo(b);
    }

    static int chrRank(String c) {
        try { return Integer.parseInt(c); } catch (NumberFormatException e) { return c.equals("X") ? 23 : c.equals("Y") ? 24 : 99; }
    }

    static void deleteTree(File f) throws IOException {
        if (!f.exists()) return;
        Files.walk(f.toPath()).sorted(Comparator.reverseOrder()).forEach(p -> { try { Files.delete(p); } catch (IOException ignored) {} });
    }
}
