package picard.annotation;

import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.Arrays;

public class GeneTest {

    // Transcribed 100-400, coding 150-350, exons 100-149, 200-249 and 300-400.
    private static Gene.Transcript makeTranscript() {
        final Gene gene = new Gene("chr1", 100, 400, false, "gene");
        final Gene.Transcript tx = gene.addTranscript("tx", 100, 400, 150, 350, 3);
        tx.addExon(100, 149);
        tx.addExon(200, 249);
        tx.addExon(300, 400);
        return tx;
    }

    @Test
    public void testAssignLocusFunctionForRange() {
        final Gene.Transcript tx = makeTranscript();

        final LocusFunction[] functions = new LocusFunction[12];
        Arrays.fill(functions, LocusFunction.INTERGENIC);
        functions[1] = LocusFunction.RIBOSOMAL;
        functions[10] = LocusFunction.CODING;
        tx.assignLocusFunctionForRange(145, functions);

        final LocusFunction[] expected = new LocusFunction[12];
        Arrays.fill(expected, 0, 5, LocusFunction.UTR);       // 145-149: exon, before the coding start
        Arrays.fill(expected, 5, 12, LocusFunction.INTRONIC); // 150-156: intron
        expected[1] = LocusFunction.RIBOSOMAL;                // never overwritten
        expected[10] = LocusFunction.CODING;                  // not downgraded
        Assert.assertEquals(functions, expected);

        // Every window from before the transcript to after it, against a per-position definition
        for (int start = 90; start <= 410; ++start) {
            for (int length = 1; length <= 120; length += 7) {
                final LocusFunction[] actual = new LocusFunction[length];
                Arrays.fill(actual, LocusFunction.INTERGENIC);
                tx.assignLocusFunctionForRange(start, actual);
                for (int i = 0; i < length; ++i) {
                    Assert.assertEquals(actual[i], expectedFunction(start + i), "position " + (start + i));
                }
            }
        }
    }

    private static LocusFunction expectedFunction(final int pos) {
        if (pos < 100 || pos > 400) return LocusFunction.INTERGENIC;
        final boolean inExon = (pos <= 149) || (pos >= 200 && pos <= 249) || pos >= 300;
        if (!inExon) return LocusFunction.INTRONIC;
        return (pos < 150 || pos > 350) ? LocusFunction.UTR : LocusFunction.CODING;
    }

    @Test
    public void testAddCoverageCounts() {
        final Gene.Transcript tx = makeTranscript();
        Assert.assertEquals(tx.length(), 201);

        final int[] coverage = new int[tx.length()];
        tx.addCoverageCounts(140, 210, coverage); // the end position is exclusive
        final int[] expected = new int[tx.length()];
        Arrays.fill(expected, 40, 60, 1); // 140-149 and 200-209
        Assert.assertEquals(coverage, expected);

        // Every window from before the transcript to after it, against getTranscriptCoordinate
        for (int start = 90; start <= 410; ++start) {
            for (int end = start; end <= start + 130; end += 9) {
                final int[] actual = new int[tx.length()];
                tx.addCoverageCounts(start, end, actual);
                final int[] fromCoordinates = new int[tx.length()];
                for (int pos = start; pos < end; ++pos) {
                    final int txBase = tx.getTranscriptCoordinate(pos);
                    if (txBase > 0) fromCoordinates[txBase - 1]++;
                }
                Assert.assertEquals(actual, fromCoordinates, "window " + start + "-" + end);
            }
        }
    }
}
