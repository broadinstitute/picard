package picard.annotation;


import htsjdk.samtools.util.IOUtil;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import picard.cmdline.CommandLineProgramTest;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.util.Arrays;

public class SortGffTest extends CommandLineProgramTest {
    private static final File TEST_DATA_DIR = new File("testdata/picard/annotation/SortGff");
    public String getCommandLineProgramName() {
        return SortGff.class.getSimpleName();
    }

    @DataProvider(name = "testSortGffDataProvider")
    public Object[][] testSortGffDataProvider() {
        return new Object[][] {
                {new File(TEST_DATA_DIR, "basic.unsorted.gff3"), new File(TEST_DATA_DIR, "basic.sorted.gff3")},
                {new File(TEST_DATA_DIR, "basic.unsorted.with.comments.and.directives.gff3"), new File(TEST_DATA_DIR, "basic.sorted.with.comments.and.directives.gff3")},
                {new File(TEST_DATA_DIR, "child.before.parent.belongs.after.parent.unsorted.gff3"), new File(TEST_DATA_DIR, "child.belongs.after.parent.sorted.gff3")},
                {new File(TEST_DATA_DIR, "child.after.parent.belongs.after.parent.unsorted.gff3"), new File(TEST_DATA_DIR, "child.belongs.after.parent.sorted.gff3")},
                {new File(TEST_DATA_DIR, "child.before.parent.belongs.before.parent.unsorted.gff3"), new File(TEST_DATA_DIR, "child.belongs.before.parent.sorted.gff3")},
                {new File(TEST_DATA_DIR, "child.after.parent.belongs.before.parent.unsorted.gff3"), new File(TEST_DATA_DIR, "child.belongs.before.parent.sorted.gff3")},
                {new File(TEST_DATA_DIR, "parent.parent.child.should.be.parent.parent.child.unsorted.gff3"), new File(TEST_DATA_DIR, "parent.parent.child.sorted.gff3")},
                {new File(TEST_DATA_DIR, "parent.child.parent.should.be.parent.parent.child.unsorted.gff3"), new File(TEST_DATA_DIR, "parent.parent.child.sorted.gff3")},
                {new File(TEST_DATA_DIR, "child.parent.parent.should.be.parent.parent.child.unsorted.gff3"), new File(TEST_DATA_DIR, "parent.parent.child.sorted.gff3")},
                {new File(TEST_DATA_DIR, "parent.parent.child.should.be.parent.child.parent.unsorted.gff3"), new File(TEST_DATA_DIR, "parent.child.parent.sorted.gff3")},
                {new File(TEST_DATA_DIR, "parent.child.parent.should.be.parent.child.parent.unsorted.gff3"), new File(TEST_DATA_DIR, "parent.child.parent.sorted.gff3")},
                {new File(TEST_DATA_DIR, "child.parent.parent.should.be.parent.child.parent.unsorted.gff3"), new File(TEST_DATA_DIR, "parent.child.parent.sorted.gff3")},
                {new File(TEST_DATA_DIR, "parent.parent.child.should.be.child.parent.parent.unsorted.gff3"), new File(TEST_DATA_DIR, "child.parent.parent.sorted.gff3")},
                {new File(TEST_DATA_DIR, "parent.child.parent.should.be.child.parent.parent.unsorted.gff3"), new File(TEST_DATA_DIR, "child.parent.parent.sorted.gff3")},
                {new File(TEST_DATA_DIR, "child.parent.parent.should.be.child.parent.parent.unsorted.gff3"), new File(TEST_DATA_DIR, "child.parent.parent.sorted.gff3")}
        };
    }

    @Test(dataProvider = "testSortGffDataProvider")
    public void testBasicGff(final File inputGff, final File expectedOutputGff) throws IOException {
        final File outGff = File.createTempFile("testBasicGff", ".gff3");
        outGff.deleteOnExit();

        final String[] args = {
                "I=" + inputGff.getAbsolutePath(),
                "O=" + outGff.getAbsolutePath(),
                "nRecordsInMemory=1"
        };

        new SortGff().instanceMain(args);

        IOUtil.assertFilesEqual(expectedOutputGff, outGff);
    }

    @DataProvider(name = "testSortByDictDataProvider")
    public Object[][] testSortByDictDataProvider() {
        return new Object[][] {
                {new File(TEST_DATA_DIR, "basic.unsorted.gff3"), new File(TEST_DATA_DIR, "standard.dict"), new File(TEST_DATA_DIR, "basic.sorted.gff3")},
                {new File(TEST_DATA_DIR, "basic.unsorted.gff3"), new File(TEST_DATA_DIR, "reverse.dict"), new File(TEST_DATA_DIR, "basic.sorted.reverse.dict.gff3")}
        };
    }

    @Test(dataProvider = "testSortByDictDataProvider")
    public void testSortByDictDataProvider(final File inputGff, final File dict, final File expectedOutputGff) throws IOException {
        final File outGff = File.createTempFile("testBasicGff", ".gff3");
        outGff.deleteOnExit();

        final String[] args = {
                "I=" + inputGff.getAbsolutePath(),
                "O=" + outGff.getAbsolutePath(),
                "SD=" + dict.getAbsolutePath(),
                "nRecordsInMemory=1"
        };

        new SortGff().instanceMain(args);

        IOUtil.assertFilesEqual(expectedOutputGff, outGff);
    }

    @Test
    public void testNothingWrittenToStdout() throws IOException {
        // spilled to disk (nRecordsInMemory=1), with a feature starting at 113982 and one with a parent
        final File inputGff = File.createTempFile("testNothingWrittenToStdout", ".gff3");
        inputGff.deleteOnExit();
        Files.write(inputGff.toPath(), Arrays.asList(
                "##gff-version 3",
                "chr1\t.\tgene\t200000\t201000\t.\t+\t.\tID=gene2",
                "chr1\t.\tgene\t113982\t115000\t.\t+\t.\tID=gene1",
                "chr1\t.\texon\t114000\t114500\t.\t+\t.\tID=exon1;Parent=gene1"));
        final File outGff = File.createTempFile("testNothingWrittenToStdout", ".gff3");
        outGff.deleteOnExit();

        final PrintStream stdout = System.out;
        final ByteArrayOutputStream captured = new ByteArrayOutputStream();
        System.setOut(new PrintStream(captured, true));
        try {
            Assert.assertEquals(new SortGff().instanceMain(new String[]{
                    "I=" + inputGff.getAbsolutePath(),
                    "O=" + outGff.getAbsolutePath(),
                    "nRecordsInMemory=1"}), 0);
        } finally {
            System.setOut(stdout);
        }
        Assert.assertEquals(captured.toString(), "");
    }
}
