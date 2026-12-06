package picard.sam.markduplicates;

import htsjdk.samtools.SAMException;
import org.testng.Assert;
import org.testng.annotations.Test;
import picard.sam.FixMateInformation;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

public class UmiMateCigarInputTest {
    @Test
    public void explainsMissingMateCigarOnSecondaryAlignmentAfterFixMate() throws IOException {
        final Path input = temporaryFile(".sam");
        final Path fixed = temporaryFile(".sam");
        final Path output = temporaryFile(".sam");
        final Path duplicatesMetrics = temporaryFile(".metrics");
        final Path umiMetrics = temporaryFile(".metrics");
        Files.writeString(input, "@HD\tVN:1.6\tSO:coordinate\n" +
                "@SQ\tSN:chr1\tLN:100\n" +
                "@RG\tID:r1\tSM:test\tLB:lib\tPL:ILLUMINA\n" +
                "q1\t99\tchr1\t10\t60\t3M\t=\t30\t23\tAAA\tIII\tRG:Z:r1\tRX:Z:AAAA\n" +
                "q2\t99\tchr1\t10\t60\t3M\t=\t30\t23\tAAA\tIII\tRG:Z:r1\tRX:Z:AAAA\n" +
                "q1\t355\tchr1\t20\t30\t3M\t=\t30\t13\tAAA\tIII\tRG:Z:r1\tRX:Z:AAAA\n" +
                "q1\t147\tchr1\t30\t60\t3M\t=\t10\t-23\tAAA\tIII\tRG:Z:r1\tRX:Z:AAAA\n" +
                "q2\t147\tchr1\t30\t60\t3M\t=\t10\t-23\tAAA\tIII\tRG:Z:r1\tRX:Z:AAAA\n");
        Assert.assertEquals(new FixMateInformation().instanceMain(new String[]{
                "I=" + input, "O=" + fixed, "IGNORE_MISSING_MATES=false",
                "ADD_MATE_CIGAR=true", "SORT_ORDER=coordinate",
        }), 0);

        final SAMException error = Assert.expectThrows(SAMException.class,
                () -> new UmiAwareMarkDuplicatesWithMateCigar().instanceMain(new String[]{
                        "I=" + fixed, "O=" + output, "M=" + duplicatesMetrics,
                        "UMI_METRICS=" + umiMetrics, "READ_NAME_REGEX=null",
                }));
        Assert.assertTrue(error.getMessage().contains("leaves secondary alignments unchanged"));
        Assert.assertTrue(error.getMessage().contains("q1"));
        Assert.assertNotNull(error.getCause());
    }

    private static Path temporaryFile(final String suffix) throws IOException {
        final Path file = Files.createTempFile("umi-mate-cigar", suffix);
        file.toFile().deleteOnExit();
        return file;
    }
}
