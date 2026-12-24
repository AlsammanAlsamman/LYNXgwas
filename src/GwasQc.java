import java.io.*;
import java.util.*;

/**
 * Genome-wide GWAS inflation/confounding triage: genomic inflation factor (lambda_GC), computed
 * directly from the project's own summary statistics (no external tool needed), plus an optional
 * user-supplied LDSC intercept to derive the attenuation ratio that separates genuine polygenicity
 * from confounding/population stratification.
 *
 * Before computing lambda_GC, SNPs are thinned to an approximately-independent set via simple
 * distance-based pruning (at most one SNP kept per PRUNE_DISTANCE_BP window per chromosome) — this
 * project deliberately requires no reference panel or external tool for this quick check, so it
 * cannot run genotype-based LD pruning (PLINK --indep-pairwise); distance-based thinning is a
 * lighter proxy that still substantially reduces the effect of dense LD blocks contributing many
 * highly-correlated chi-square values to the median. It is still not equivalent to true LD-based
 * pruning or LDSC's regression intercept — this remains a fast triage signal, not a replacement.
 */
public class GwasQc {

    private static final double MEDIAN_CHI2_DF1 = 0.454936423;
    public static final double LAMBDA_GC_FLAG = 1.1;
    public static final double LDSC_INTERCEPT_FLAG = 1.05;
    /** Keep at most one SNP per this many bp per chromosome before computing lambda_GC. */
    public static final long PRUNE_DISTANCE_BP = 250_000;

    public static class Result {
        public boolean ok;
        public String error;
        public int nSnps;
        public int nSnpsScanned;
        public double medianChi2;
        public double meanChi2;
        public double lambdaGC;
        public boolean lambdaFlagged;
        /** lambda_GC over every SNP (no pruning): the value printed on the QQ plot, as in other tools. */
        public double lambdaAll;
        /** QQ plot points and 95% band as a JSON object (see qqJson), or null. */
        public String qq;

        public String toJson() {
            StringBuilder sb = new StringBuilder("{");
            sb.append("\"ok\":").append(ok);
            if (error != null) sb.append(",\"error\":\"").append(esc(error)).append('"');
            sb.append(",\"n_snps\":").append(nSnps);
            sb.append(",\"n_snps_scanned\":").append(nSnpsScanned);
            sb.append(",\"median_chi2\":").append(medianChi2);
            sb.append(",\"mean_chi2\":").append(meanChi2);
            sb.append(",\"lambda_gc\":").append(lambdaGC);
            sb.append(",\"lambda_flagged\":").append(lambdaFlagged);
            if (qq != null) sb.append(",\"lambda_all\":").append(lambdaAll).append(",\"qq\":").append(qq);
            sb.append('}');
            return sb.toString();
        }

        private static String esc(String s) { return s == null ? "" : s.replace("\\", "\\\\").replace("\"", "\\\""); }
    }

    // Per-SNP values are kept in primitive arrays: files hold up to ~55M SNPs, and one object per SNP ran out
    // of a 5 GB heap. For pruning, each SNP gets one sortable key: chromosome (6 bits) | position (30) | index (27).
    private static final int MAX_SNPS = 1 << 27;
    private static final int MAX_CHROMS = 63;
    private static final long MAX_POS = 1L << 30;

    public static Result compute(Config config) {
        Result r = new Result();
        File f = new File(config.gwasFile);
        if (!f.isFile()) { r.error = "GWAS file not found: " + config.gwasFile; return r; }

        double[] chi2 = new double[1 << 20];
        float[] mlp = new float[1 << 20];
        long[] keys = null;
        int n = 0;
        try (BufferedReader br = gwasio.GwasFiles.open(f)) {
            String headerLine = br.readLine();
            if (headerLine == null) { r.error = "Empty GWAS file"; return r; }
            String[] header = headerLine.trim().split("\t");
            int iPval = colIdx(header, config.colPvalue);
            int iChr  = colIdx(header, config.colChr);
            int iPos  = colIdx(header, config.colPos);
            if (iPval < 0) { r.error = "P-value column not found: " + config.colPvalue; return r; }
            // Chr/pos are needed only for distance-based pruning; if either is unmapped, fall back
            // to computing over every SNP (matches this method's pre-pruning behavior) rather than
            // failing the whole QC check.
            boolean canPrune = iChr >= 0 && iPos >= 0;
            if (canPrune) keys = new long[chi2.length];
            Map<String, Integer> chrIds = new HashMap<>();

            String line;
            while ((line = br.readLine()) != null) {
                if (line.isEmpty()) continue;
                String[] row = line.split("\t", -1);
                if (iPval >= row.length) continue;
                double p;
                try { p = Double.parseDouble(row[iPval].trim()); } catch (NumberFormatException e) { continue; }
                if (!(p > 0 && p < 1)) continue;
                // the lower tail keeps P < 2.2e-16 finite (1 - p/2 rounds to 1 there and the SNP was lost)
                double z = -StatsUtil.qnorm(p / 2.0);
                if (!Double.isFinite(z)) continue;
                long key = 0;
                if (canPrune) {
                    if (iChr >= row.length || iPos >= row.length) continue;
                    long pos;
                    try { pos = Long.parseLong(row[iPos].trim()); } catch (NumberFormatException e) { continue; }
                    String chr = MultiLocusScanner.normalizeChr(row[iChr].trim());
                    Integer id = chrIds.get(chr);
                    if (id == null && chrIds.size() < MAX_CHROMS) { id = chrIds.size(); chrIds.put(chr, id); }
                    // beyond 63 chromosome names or an out-of-range position: kept without pruning (negative key)
                    key = (id == null || pos < 0 || pos >= MAX_POS) ? -1L - n : ((long) id << 57) | (pos << 27) | n;
                }
                if (n == MAX_SNPS) { r.error = "More than " + MAX_SNPS + " SNPs: too many for the QC check"; return r; }
                if (n == chi2.length) {
                    int cap = (int) Math.min(MAX_SNPS, chi2.length * 2L);
                    chi2 = Arrays.copyOf(chi2, cap);
                    mlp = Arrays.copyOf(mlp, cap);
                    if (keys != null) keys = Arrays.copyOf(keys, cap);
                }
                chi2[n] = z * z;
                mlp[n] = (float) -Math.log10(p);
                if (keys != null) keys[n] = key;
                n++;
            }
        } catch (IOException e) {
            r.error = "Failed to read GWAS file: " + e.getMessage();
            return r;
        }

        if (n == 0) { r.error = "No usable p-values found"; return r; }
        r.nSnpsScanned = n;
        double[] kept = keys == null ? Arrays.copyOf(chi2, n) : prune(keys, n, chi2);
        keys = null;

        Arrays.sort(chi2, 0, n);
        r.lambdaAll = (n % 2 == 1 ? chi2[n / 2] : (chi2[n / 2 - 1] + chi2[n / 2]) / 2.0) / MEDIAN_CHI2_DF1;
        chi2 = null;
        Arrays.sort(mlp, 0, n);
        r.qq = qqFromSorted(mlp, n);
        mlp = null;

        Arrays.sort(kept);
        int nk = kept.length;
        double median = (nk % 2 == 1) ? kept[nk / 2] : (kept[nk / 2 - 1] + kept[nk / 2]) / 2.0;
        double sum = 0;
        for (double c : kept) sum += c;

        r.nSnps = nk;
        r.medianChi2 = median;
        r.meanChi2 = sum / nk;
        r.lambdaGC = median / MEDIAN_CHI2_DF1;
        r.lambdaFlagged = r.lambdaGC > LAMBDA_GC_FLAG;
        r.ok = true;
        return r;
    }

    /** Distance-based approximate independence pruning: sort each chromosome by position and keep
     *  a SNP only if it is at least PRUNE_DISTANCE_BP past the last kept SNP on that chromosome.
     *  Sorts keys (see compute) in place; SNPs with a negative key are kept unpruned. */
    private static double[] prune(long[] keys, int n, double[] chi2) {
        Arrays.sort(keys, 0, n);
        double[] kept = new double[1024];
        int nk = 0;
        long lastChr = -1, lastKeptPos = 0;
        for (int i = 0; i < n; i++) {
            long k = keys[i];
            int idx;
            if (k < 0) {
                idx = (int) (-1L - k);
            } else {
                long chr = k >>> 57, pos = (k >>> 27) & (MAX_POS - 1);
                if (chr == lastChr && pos - lastKeptPos < PRUNE_DISTANCE_BP) continue;
                lastChr = chr;
                lastKeptPos = pos;
                idx = (int) (k & (MAX_SNPS - 1));
            }
            if (nk == kept.length) kept = Arrays.copyOf(kept, nk * 2);
            kept[nk++] = chi2[idx];
        }
        return Arrays.copyOf(kept, nk);
    }

    /** QQ points: observed vs expected -log10 P over every SNP, reduced to the distinct points on a 0.01 grid
     *  (a few thousand at most, the plot looks the same), plus the 95% band of the expected order statistics. */
    static String qqJson(double[] mlp) {
        float[] obs = new float[mlp.length];
        for (int i = 0; i < obs.length; i++) obs[i] = (float) mlp[i];
        Arrays.sort(obs);
        return qqFromSorted(obs, obs.length);
    }

    /** qqJson over the first n values of obs, sorted ascending (-log10 P; rank from the top = n - i). */
    private static String qqFromSorted(float[] obs, int n) {
        StringBuilder x = new StringBuilder(), y = new StringBuilder();
        long lastKey = Long.MIN_VALUE;
        int kept = 0;
        for (int i = n - 1; i >= 0; i--) {
            int rank = n - i; // 1 = smallest P
            double e = -Math.log10((rank - 0.5) / n);
            long key = Math.round(e * 100) * 1_000_000L + Math.round(obs[i] * 100);
            if (key == lastKey) continue;
            lastKey = key;
            if (kept++ > 0) { x.append(','); y.append(','); }
            x.append(r3(e)); y.append(r3(obs[i]));
        }
        // band: the k-th smallest of n uniform P values is Beta(k, n-k+1), close to Gamma(k, 1) / n for k << n;
        // Gamma quantiles from chi-square (exact for k = 1, Wilson-Hilferty otherwise)
        StringBuilder bx = new StringBuilder(), lo = new StringBuilder(), hi = new StringBuilder();
        double top = Math.log10(n);
        int steps = 60;
        for (int s = 0; s <= steps; s++) {
            int k = (int) Math.max(1, Math.round(Math.pow(10, top * s / steps)));
            if (k > n) k = n;
            double e = -Math.log10((k - 0.5) / n);
            double qLo = gammaQuantile(k, 0.025) / n, qHi = gammaQuantile(k, 0.975) / n;
            if (s > 0) { bx.append(','); lo.append(','); hi.append(','); }
            bx.append(r3(e)); lo.append(r3(-Math.log10(Math.min(1, qHi)))); hi.append(r3(-Math.log10(Math.max(1e-300, qLo))));
        }
        return "{\"n\":" + n + ",\"exp\":[" + x + "],\"obs\":[" + y + "],\"band_exp\":[" + bx + "],\"band_lo\":[" + lo
                + "],\"band_hi\":[" + hi + "]}";
    }

    /** Quantile of Gamma(k, 1) = chi-square(2k) / 2. */
    static double gammaQuantile(int k, double q) {
        if (k == 1) return -Math.log(1 - q);
        double df = 2.0 * k, z = StatsUtil.qnorm(q), c = 2.0 / (9.0 * df);
        double v = 1 - c + z * Math.sqrt(c);
        return df * v * v * v / 2.0;
    }

    private static String r3(double v) { return String.valueOf(Math.round(v * 1000) / 1000.0); }

    /** (intercept - 1) / (mean_chi2 - 1) — near 0 means genuine polygenicity, well above 0 means confounding. */
    public static double attenuationRatio(double ldscIntercept, double meanChi2) {
        double denom = meanChi2 - 1.0;
        if (denom == 0) return Double.NaN;
        return (ldscIntercept - 1.0) / denom;
    }

    private static int colIdx(String[] header, String name) {
        for (int i = 0; i < header.length; i++) if (header[i].trim().equalsIgnoreCase(name)) return i;
        return -1;
    }
}
