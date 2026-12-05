package picard.sam;

import org.testng.Assert;
import org.testng.annotations.Test;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

public class AddOrReplaceReadGroupsTest {
    @Test
    public void reportsFalselyCoordinateSortedInput() throws Exception {
        final Path input = writeInput("coordinate");
        final Path output = temporarySam();
        final IllegalArgumentException error = Assert.expectThrows(
                IllegalArgumentException.class, () -> runTool(input, output));

        Assert.assertTrue(error.getMessage().contains("input header declares coordinate sort order"));
        Assert.assertTrue(error.getMessage().contains("SortSam"));
        Assert.assertNotNull(error.getCause());
    }

    @Test
    public void sortsInputWhenTheHeaderDeclaresADifferentOrder() throws Exception {
        final Path input = writeInput("unsorted");
        final Path output = temporarySam();
        Assert.assertEquals(runTool(input, output), 0);

        final List<String> reads = Files.readAllLines(output).stream()
                .filter(line -> !line.startsWith("@"))
                .toList();
        Assert.assertEquals(reads.size(), 2);
        Assert.assertTrue(reads.get(0).startsWith("early\t"));
        Assert.assertTrue(reads.get(1).startsWith("late\t"));
    }

    private static Path writeInput(final String sortOrder) throws Exception {
        final Path input = temporarySam();
        Files.writeString(input, "@HD\tVN:1.6\tSO:" + sortOrder + "\n" +
                "@SQ\tSN:chr1\tLN:100\n" +
                "late\t0\tchr1\t27\t20\t1M\t*\t0\t0\tA\tI\n" +
                "early\t0\tchr1\t12\t20\t1M\t*\t0\t0\tA\tI\n");
        return input;
    }

    private static Path temporarySam() throws Exception {
        final Path file = Files.createTempFile("read-group", ".sam");
        file.toFile().deleteOnExit();
        return file;
    }

    private static int runTool(final Path input, final Path output) {
        return new AddOrReplaceReadGroups().instanceMain(new String[] {
                "I=" + input, "O=" + output, "SORT_ORDER=coordinate",
                "RGID=new", "RGLB=lib", "RGPL=ILLUMINA", "RGSM=sample", "RGPU=unit"
        });
    }
}
