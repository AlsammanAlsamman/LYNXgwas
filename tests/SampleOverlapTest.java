import java.util.*;

/**
 * SampleOverlap: the canonical allele code (swapped alleles and the other strand give the same SNP, with the sign of Z
 * flipped as needed; A/T, C/G and indels dropped), and the null-Z correlation of simulated pairs: Z scores sharing a
 * fraction rho of their noise give r close to rho, independent ones r close to 0, and SNPs with |Z| >= 2 or a
 * different allele pair are left out.
 */
public class SampleOverlapTest {

    public static void main(String[] args) {
        int failures = 0;
        failures += testAlleleCode();
        failures += testCorrelation();
        if (failures == 0) System.out.println("PASS: all SampleOverlap tests passed");
        else { System.out.println("FAIL: " + failures + " test(s) failed"); System.exit(1); }
    }

    private static int check(boolean ok, String what) {
        System.out.println((ok ? "  ok   " : "  FAIL ") + what);
        return ok ? 0 : 1;
    }

    private static int testAlleleCode() {
        int f = 0;
        int ag = SampleOverlap.alleleCode("A", "G");
        f += check(ag > 0, "A/G is the canonical order");
        f += check(SampleOverlap.alleleCode("G", "A") == -ag, "G/A: same SNP, Z flipped");
        f += check(SampleOverlap.alleleCode("T", "C") == ag, "T/C (other strand of A/G): same SNP, same sign");
        f += check(SampleOverlap.alleleCode("C", "T") == -ag, "C/T: other strand, flipped");
        f += check(SampleOverlap.alleleCode("A", "T") == 0 && SampleOverlap.alleleCode("G", "C") == 0, "strand-ambiguous SNPs dropped");
        f += check(SampleOverlap.alleleCode("AT", "A") == 0 && SampleOverlap.alleleCode("N", "A") == 0, "indels and unknown bases dropped");
        f += check(SampleOverlap.alleleCode("A", "C") != ag, "A/C is another SNP than A/G");
        return f;
    }

    static SampleOverlap.Profile profile(int n, double[] z, byte allele) {
        SampleOverlap.Profile p = new SampleOverlap.Profile();
        p.idx = new int[n]; p.z = new float[n]; p.allele = new byte[n];
        for (int i = 0; i < n; i++) { p.idx[i] = i * 2; p.z[i] = (float) z[i]; p.allele[i] = allele; }
        return p;
    }

    private static int testCorrelation() {
        int f = 0, n = 200_000;
        Random rnd = new Random(7);
        double rho = 0.3;
        double[] shared = new double[n], a = new double[n], b = new double[n], c = new double[n];
        for (int i = 0; i < n; i++) {
            shared[i] = rnd.nextGaussian();
            a[i] = Math.sqrt(rho) * shared[i] + Math.sqrt(1 - rho) * rnd.nextGaussian();
            b[i] = Math.sqrt(rho) * shared[i] + Math.sqrt(1 - rho) * rnd.nextGaussian();
            c[i] = rnd.nextGaussian();
        }
        byte al = (byte) SampleOverlap.alleleCode("A", "G");
        SampleOverlap.Profile pa = profile(n, a, al), pb = profile(n, b, al), pc = profile(n, c, al);
        SampleOverlap.Pair ab = SampleOverlap.pair(pa, pb), ac = SampleOverlap.pair(pa, pc);
        // truncating both Z at |Z| < 2 shrinks the correlation a little below rho
        f += check(ab.r > 0.22 && ab.r < 0.31 && ab.flagged(), "shared noise 0.3: r = " + String.format(Locale.ROOT, "%.3f", ab.r) + ", flagged");
        f += check(Math.abs(ac.r) < 0.02 && !ac.flagged(), "independent: r = " + String.format(Locale.ROOT, "%.3f", ac.r) + ", not flagged");
        f += check(ab.shared == n && ab.nullSnps < n && ab.nullSnps > 0.85 * n, "null SNPs are those with |Z| < 2 in both");

        byte other = (byte) SampleOverlap.alleleCode("A", "C");
        SampleOverlap.Profile pd = profile(n, b, other);
        SampleOverlap.Pair ad = SampleOverlap.pair(pa, pd);
        f += check(ad.shared == 0 && Double.isNaN(ad.r), "a different allele pair at the same SNP is not compared");

        SampleOverlap.Profile small = profile(500, a, al);
        f += check(Double.isNaN(SampleOverlap.pair(small, pb).r), "fewer than 1000 null SNPs: no estimate");

        SampleOverlap.Profile shifted = new SampleOverlap.Profile();   // every other SNP of pa
        shifted.idx = new int[n / 2]; shifted.z = new float[n / 2]; shifted.allele = new byte[n / 2];
        for (int i = 0; i < n / 2; i++) { shifted.idx[i] = pb.idx[2 * i]; shifted.z[i] = pb.z[2 * i]; shifted.allele[i] = al; }
        SampleOverlap.Pair half = SampleOverlap.pair(pa, shifted);
        f += check(half.shared == n / 2 && Math.abs(half.r - ab.r) < 0.02, "pairs are matched by SNP index, not by row");
        return f;
    }
}
