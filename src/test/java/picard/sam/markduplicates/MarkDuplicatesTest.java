/*
 * The MIT License
 *
 * Copyright (c) 2014 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

package picard.sam.markduplicates;

import htsjdk.samtools.SAMProgramRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMTag;
import htsjdk.samtools.util.CloserUtil;
import htsjdk.samtools.util.CollectionUtil;
import htsjdk.samtools.util.IOUtil;
import htsjdk.samtools.util.IterableAdapter;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.DuplicateScoringStrategy;
import org.testng.Assert;
import org.testng.annotations.BeforeClass;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.*;

/**
 * This class defines the individual test cases to run. The actual running of the test is done
 * by MarkDuplicatesTester (see getTester).
 */
public class MarkDuplicatesTest extends AbstractMarkDuplicatesCommandLineProgramTest {
    protected static String TEST_BASE_NAME = null;
    protected static File TEST_DATA_DIR = null;

    @BeforeClass
    public void setUp() {
        TEST_BASE_NAME = "MarkDuplicates";
        TEST_DATA_DIR = new File("testdata/picard/sam/MarkDuplicates");
    }

    protected AbstractMarkDuplicatesCommandLineProgramTester getTester() {
        return new MarkDuplicatesTester();
    }

    // NB: this test should return different results than MarkDuplicatesWithMateCigar
    @Test
    public void testTwoMappedPairsWithSoftClippingFirstOfPairOnly() {
        final AbstractMarkDuplicatesCommandLineProgramTester tester = getTester();
        tester.getSamRecordSetBuilder().setReadLength(76);
        // NB: no duplicates
        // 5'1: 2, 5'2:46+73M=118
        // 5'1: 2, 5'2:51+68M=118
        tester.addMappedPair(0, 12, 46, false, false, "6S42M28S", "3S73M", true, 50); // only add the first one
        // NB: this next record should not be a duplicate in MarkDuplicates
        tester.addMappedPair(0, 12, 51, false, false, "6S42M28S", "8S68M", true, 50); // only add the first one
        tester.runTest();
    }

    /**
     * Test that PG header records are created & chained appropriately (or not created), and that the PG record chains
     * are as expected.  MarkDuplicates is used both to merge and to mark dupes in this case.
     * @param suppressPg If true, do not create PG header record.
     * @param expectedPnVnByReadName For each read, info about the expect chain of PG records.
     */
    @Test(dataProvider = "pgRecordChainingTest")
    public void pgRecordChainingTest(final boolean suppressPg,
                                     final Map<String, List<ExpectedPnAndVn>> expectedPnVnByReadName) {
        final File outputDir = IOUtil.createTempDir(TEST_BASE_NAME + ".tmp").toFile();
        outputDir.deleteOnExit();
        try {
            // Run MarkDuplicates, merging the 3 input files, and either enabling or suppressing PG header
            // record creation according to suppressPg.
            final MarkDuplicates markDuplicates = new MarkDuplicates();
            final ArrayList<String> args = new ArrayList<>();
            for (int i = 1; i <= 3; ++i) {
                args.add("INPUT=" + new File(TEST_DATA_DIR, "merge" + i + ".sam").getAbsolutePath());
            }
            final File outputSam = new File(outputDir, TEST_BASE_NAME + ".sam");
            args.add("OUTPUT=" + outputSam.getAbsolutePath());
            args.add("METRICS_FILE=" + new File(outputDir, TEST_BASE_NAME + ".duplicate_metrics").getAbsolutePath());
            args.add("ADD_PG_TAG_TO_READS=true");
            if (suppressPg) args.add("PROGRAM_RECORD_ID=null");

            // I generally prefer to call doWork rather than invoking the argument parser, but it is necessary
            // in this case to initialize the command line.
            // Note that for the unit test, version won't come through because it is obtained through jar
            // manifest, and unit test doesn't run code from a jar.
            Assert.assertEquals(markDuplicates.instanceMain(args.toArray(new String[args.size()])), 0);

            // Read the MarkDuplicates output file, and get the PG ID for each read.  In this particular test,
            // the PG ID should be the same for both ends of a pair.
            final SamReader reader = SamReaderFactory.makeDefault().open(outputSam);

            final Map<String, String> pgIdForReadName = new HashMap<>();
            for (final SAMRecord rec : reader) {
                final String existingPgId = pgIdForReadName.get(rec.getReadName());
                final String thisPgId = rec.getStringAttribute(SAMTag.PG.name());
                if (existingPgId != null) {
                    Assert.assertEquals(thisPgId, existingPgId);
                } else {
                    pgIdForReadName.put(rec.getReadName(), thisPgId);
                }
            }
            final SAMFileHeader header = reader.getFileHeader();
            CloserUtil.close(reader);

            // Confirm that for each read name, the chain of PG records contains exactly the number that is expected,
            // and that values in the PG chain are as expected.
            for (final Map.Entry<String, List<ExpectedPnAndVn>> entry : expectedPnVnByReadName.entrySet()) {
                final String readName = entry.getKey();
                final List<ExpectedPnAndVn> expectedList = entry.getValue();
                String pgId = pgIdForReadName.get(readName);
                for (final ExpectedPnAndVn expected : expectedList) {
                    final SAMProgramRecord programRecord = header.getProgramRecord(pgId);
                    if (expected.expectedPn != null) Assert.assertEquals(programRecord.getProgramName(), expected.expectedPn);
                    if (expected.expectedVn != null) Assert.assertEquals(programRecord.getProgramVersion(), expected.expectedVn);
                    pgId = programRecord.getPreviousProgramGroupId();
                }
                Assert.assertNull(pgId);
            }

        } finally {
            IOUtil.recursiveDelete(outputDir.toPath());
        }
    }

    /**
     * Test that new PG records are assigned to the existing PG IDs in the order those IDs are first seen in the reads,
     * rather than in hash order.
     */
    @Test
    public void testChainedPgIdsFollowFirstSeenOrder() throws IOException {
        final File outputDir = IOUtil.createTempDir(TEST_BASE_NAME + ".tmp").toFile();
        outputDir.deleteOnExit();
        try {
            // "bwa" is seen before "samtools", but iterates after it in a HashSet.
            final File input = new File(outputDir, "input.sam");
            Files.write(input.toPath(), Arrays.asList(
                    "@HD\tVN:1.6\tSO:coordinate",
                    "@SQ\tSN:chr1\tLN:1000",
                    "@RG\tID:rg\tSM:sample\tLB:lib",
                    "@PG\tID:bwa\tPN:bwa",
                    "@PG\tID:samtools\tPN:samtools",
                    "read1\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg\tPG:Z:bwa",
                    "read2\t0\tchr1\t200\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg\tPG:Z:samtools"));
            final File outputSam = new File(outputDir, TEST_BASE_NAME + ".sam");
            final String[] args = {
                    "INPUT=" + input.getAbsolutePath(),
                    "OUTPUT=" + outputSam.getAbsolutePath(),
                    "METRICS_FILE=" + new File(outputDir, TEST_BASE_NAME + ".duplicate_metrics").getAbsolutePath()
            };
            Assert.assertEquals(new MarkDuplicates().instanceMain(args), 0);

            try (final SamReader reader = SamReaderFactory.makeDefault().open(outputSam)) {
                final SAMFileHeader header = reader.getFileHeader();
                // The first new PG record chains to the first PG ID seen.
                Assert.assertEquals(header.getProgramRecord("MarkDuplicates").getPreviousProgramGroupId(), "bwa");
            }
        } finally {
            IOUtil.recursiveDelete(outputDir.toPath());
        }
    }

    /**
     * Represents an expected PN value and VN value for a PG record.  If one of these is null, any value is allowed
     * in the PG record being tested.
     */
    private static class ExpectedPnAndVn {
        final String expectedPn;
        final String expectedVn;

        private ExpectedPnAndVn(final String expectedPn, final String expectedVn) {
            this.expectedPn = expectedPn;
            this.expectedVn = expectedVn;
        }
    }

    @DataProvider(name = "pgRecordChainingTest")
    public Object[][] pgRecordChainingTestDataProvider() {
        // Two test cases: One in which PG record generation is enabled, the other in which it is turned off.
        final Map<String, List<ExpectedPnAndVn>> withPgMap = new HashMap<>();
        withPgMap.put("1AAXX.1.1", Arrays.asList(new ExpectedPnAndVn(TEST_BASE_NAME, null), new ExpectedPnAndVn(TEST_BASE_NAME, "1"), new ExpectedPnAndVn("bwa", "1")));
        withPgMap.put("1AAXX.2.1", Arrays.asList(new ExpectedPnAndVn(TEST_BASE_NAME, null), new ExpectedPnAndVn("bwa", "2")));
        withPgMap.put("1AAXX.3.1", Arrays.asList(new ExpectedPnAndVn(TEST_BASE_NAME, null)));

        final Map<String, List<ExpectedPnAndVn>> suppressPgMap = new HashMap<>();
        suppressPgMap .put("1AAXX.1.1", Arrays.asList(new ExpectedPnAndVn(TEST_BASE_NAME, "1"), new ExpectedPnAndVn("bwa", "1")));
        suppressPgMap .put("1AAXX.2.1", Arrays.asList(new ExpectedPnAndVn("bwa", "2")));
        suppressPgMap .put("1AAXX.3.1", new ArrayList<>(0));
        return new Object[][] {
                { false, withPgMap},
                { true, suppressPgMap}
        };
    }

    @Test(dataProvider = "testOpticalDuplicateDetectionDataProvider")
    public void testOpticalDuplicateDetection(final File sam, final long expectedNumOpticalDuplicates) {
        final File outputDir = IOUtil.createTempDir(TEST_BASE_NAME + ".tmp").toFile();
        outputDir.deleteOnExit();
        final File outputSam = new File(outputDir, TEST_BASE_NAME + ".sam");
        outputSam.deleteOnExit();
        final File metricsFile = new File(outputDir, TEST_BASE_NAME + ".duplicate_metrics");
        metricsFile.deleteOnExit();
        // Run MarkDuplicates, merging the 3 input files, and either enabling or suppressing PG header
        // record creation according to suppressPg.
        final MarkDuplicates markDuplicates = new MarkDuplicates();
        markDuplicates.setupOpticalDuplicateFinder();
        markDuplicates.INPUT = CollectionUtil.makeList(sam.getAbsolutePath());
        markDuplicates.OUTPUT = outputSam;
        markDuplicates.METRICS_FILE = metricsFile;
        markDuplicates.TMP_DIR = CollectionUtil.makeList(outputDir);
        // Needed to suppress calling CommandLineProgram.getVersion(), which doesn't work for code not in a jar
        markDuplicates.PROGRAM_RECORD_ID = null;
        Assert.assertEquals(markDuplicates.doWork(), 0);
        Assert.assertEquals(markDuplicates.numOpticalDuplicates(), expectedNumOpticalDuplicates);
        IOUtil.recursiveDelete(outputDir.toPath());

    }

    @DataProvider(name="testOpticalDuplicateDetectionDataProvider")
    public Object[][] testOpticalDuplicateDetectionDataProvider() {
        return new Object[][] {
                {new File(TEST_DATA_DIR, "optical_dupes.sam"), 1L},
                {new File(TEST_DATA_DIR, "optical_dupes_casava.sam"), 1L},
        };
    }

    /**
     * Tests that optical duplicate detection works correctly when read coordinates exceed
     * the range of a short (32767). This test creates 3 duplicate read pairs on tile 2214
     * with coordinates x=(32579, 32588, 32768) y=(36746, 36761, 36824). All three pairs are
     * within 2500 pixels of each other. When x/y are truncated to short, 32768 overflows to
     * -32768, causing the third read pair to appear ~65000 pixels away and be missed as an
     * optical duplicate. With int coordinates, all three are correctly identified, yielding
     * 2 optical duplicates instead of 1.
     */
    @Test
    public void testOpticalDuplicateDetectionWithCoordinateOverflow() {
        final AbstractMarkDuplicatesCommandLineProgramTester tester = getTester();
        tester.getSamRecordSetBuilder().setReadLength(100);

        // Create three duplicate read pairs on tile 2214 with coordinates that exceed Short.MAX_VALUE
        // Read names include tile:x:y coordinates for optical duplicate detection
        // All three pairs map to the same genomic location (chr1:1000)
        tester.addMatePair("RUNID:1:2214:32579:36746", 0, 1000, 1100, false, false, false, false,
                "100M", "100M", false, true, false, false, false, DEFAULT_BASE_QUALITY);
        tester.addMatePair("RUNID:1:2214:32588:36761", 0, 1000, 1100, false, false, true, true,
                "100M", "100M", false, true, false, false, false, DEFAULT_BASE_QUALITY);
        tester.addMatePair("RUNID:1:2214:32768:36824", 0, 1000, 1100, false, false, true, true,
                "100M", "100M", false, true, false, false, false, DEFAULT_BASE_QUALITY);

        // Set pixel distance to 2500 so all three pairs are within range
        // (max separation is ~189 pixels in x and ~78 pixels in y)
        tester.addArg("OPTICAL_DUPLICATE_PIXEL_DISTANCE=2500");

        // With the fix (int coordinates), we expect 2 optical duplicates
        // With the bug (short coordinates), 32768 overflows to -32768, appearing ~65000 pixels away,
        // so only 1 optical duplicate would be detected
        tester.setExpectedOpticalDuplicate(2);
        tester.runTest();
    }

    @Test
    public void testWithBarcodeFragmentDuplicate() {
        final AbstractMarkDuplicatesCommandLineProgramTester tester = getTester();
        tester.addMappedFragment(2, 41212324, false, "50M", DEFAULT_BASE_QUALITY);
        tester.addMappedFragment(2, 41212324, true, "50M", DEFAULT_BASE_QUALITY);
        final String barcodeTag = "BC";
        for (final SAMRecord record : new IterableAdapter<>(tester.getRecordIterator())) {
            record.setAttribute(barcodeTag, "GACT");
        }
        tester.addArg("BARCODE_TAG=" + barcodeTag);
        tester.runTest();
    }

    public void addMappedFragment(final int referenceSequenceIndex, final int alignmentStart, final boolean isDuplicate, final String cigar,
                                  final int defaultQualityScore) {
        final AbstractMarkDuplicatesCommandLineProgramTester tester = getTester();
        tester.addMatePair("RUNID:1:1:15993:13361", 2, 41212324, 41212310, false, false, false, false, "33S35M", "19S49M", true, true, false, false, false, DEFAULT_BASE_QUALITY);
        tester.addMatePair("RUNID:2:2:15993:13362", 2, 41212324, 41212310, false, false, true, true, "33S35M", "19S49M", true, true, false, false, false, DEFAULT_BASE_QUALITY);
        final String barcodeTag = "BC";
        for (final SAMRecord record : new IterableAdapter<>(tester.getRecordIterator())) {
            record.setAttribute(barcodeTag, "Barcode1");
        }
        tester.addArg("BARCODE_TAG=" + barcodeTag);
        tester.addArg("ALLOW_NON_DNA_UMI=" + true);
        tester.runTest();
    }

    @Test
    public void testWithBarcodeDuplicate() {
        final AbstractMarkDuplicatesCommandLineProgramTester tester = getTester();
        tester.getSamRecordSetBuilder().setReadLength(68);
        tester.addMatePair("RUNID:1:1:15993:13361", 2, 41212324, 41212310, false, false, false, false, "33S35M", "19S49M", true, true, false, false, false, DEFAULT_BASE_QUALITY);
        tester.addMatePair("RUNID:2:2:15993:13362", 2, 41212324, 41212310, false, false, true, true, "33S35M", "19S49M", true, true, false, false, false, DEFAULT_BASE_QUALITY);
        final String barcodeTag = "BC";
        for (final SAMRecord record : new IterableAdapter<>(tester.getRecordIterator())) {
            record.setAttribute(barcodeTag, "ATGC");
        }
        tester.addArg("BARCODE_TAG=" + barcodeTag);
        tester.runTest();
    }

    @Test
    public void testWithBarcodeComplex() {
        final AbstractMarkDuplicatesCommandLineProgramTester tester = getTester();
        tester.getSamRecordSetBuilder().setReadLength(68);
        final String readNameOne = "RUNID:1:1:15993:13361";
        final String readNameTwo = "RUNID:2:2:15993:13362";
        final String readNameThree = "RUNID:3:3:15993:13362";

        // first two reads have the same barcode, third read has a different barcode
        tester.addMatePair(readNameOne, 2, 41212324, 41212310, false, false, false, false, "33S35M", "19S49M", true, true, false, false, false, DEFAULT_BASE_QUALITY);
        tester.addMatePair(readNameTwo, 2, 41212324, 41212310, false, false, true, true, "33S35M", "19S49M", true, true, false, false, false, DEFAULT_BASE_QUALITY); // same barcode as the first
        tester.addMatePair(readNameThree, 2, 41212324, 41212310, false, false, false, false, "33S35M", "19S49M", true, true, false, false, false, DEFAULT_BASE_QUALITY);

        final String barcodeTag = "BC";
        for (final SAMRecord record : new IterableAdapter<>(tester.getRecordIterator())) {
            if (record.getReadName().equals(readNameOne) || record.getReadName().equals(readNameTwo)) {
                record.setAttribute(barcodeTag, "AAAA");
            }
            else if (record.getReadName().equals(readNameThree)) {
                record.setAttribute(barcodeTag, "CCCC");
            }
        }
        tester.addArg("BARCODE_TAG=" + barcodeTag);
        tester.runTest();
    }

    @Test
    public void testWithIndividualReadBarcodes() {
        final AbstractMarkDuplicatesCommandLineProgramTester tester = getTester();
        tester.getSamRecordSetBuilder().setReadLength(68);
        final String readNameOne = "RUNID:1:1:15993:13361";
        final String readNameTwo = "RUNID:2:2:15993:13362";
        final String readNameThree = "RUNID:3:3:15993:13362";

        // first two reads have the same barcode (all three), third read has a different barcode for the second end
        tester.addMatePair(readNameOne, 2, 41212324, 41212310, false, false, false, false, "33S35M", "19S49M", true, true, false, false, false, DEFAULT_BASE_QUALITY);
        tester.addMatePair(readNameTwo, 2, 41212324, 41212310, false, false, true, true, "33S35M", "19S49M", true, true, false, false, false, DEFAULT_BASE_QUALITY); // same barcode as the first
        tester.addMatePair(readNameThree, 2, 41212324, 41212310, false, false, false, false, "33S35M", "19S49M", true, true, false, false, false, DEFAULT_BASE_QUALITY);

        final String barcodeTag = "BC";
        final String readOneBarcodeTag = "BX"; // want the same tag as the second end, since this is allowed
        final String readTwoBarcodeTag = "BX";
        for (final SAMRecord record : new IterableAdapter<>(tester.getRecordIterator())) {
            record.setAttribute(barcodeTag, "ATC"); // same barcode
            if (record.getFirstOfPairFlag()) { // always the same value for the first end
                record.setAttribute(readOneBarcodeTag, "ACA");
            }
            else { // second end
                if (record.getReadName().equals(readNameOne) || record.getReadName().equals(readNameTwo)) {
                    record.setAttribute(readTwoBarcodeTag, "GTC");
                } else if (record.getReadName().equals(readNameThree)) {
                    record.setAttribute(readTwoBarcodeTag, "CGA");
                }
            }
        }
        tester.addArg("BARCODE_TAG=" + barcodeTag);
        tester.addArg("READ_ONE_BARCODE_TAG=" + readOneBarcodeTag);
        tester.addArg("READ_TWO_BARCODE_TAG=" + readTwoBarcodeTag);

        tester.runTest();
    }

    @DataProvider(name = "testDuplexUmiDataProvider")
    public Object[][] testDuplexUmiDataProvider() {
        return new Object[][]{
                {
                        // Test case where UMIs are not duplex, but are the same.
                        false,                                // Use duplex UMI (true), or single stranded UMI (false)
                        Arrays.asList("ATC", "ATC"),          // UMIs
                        Arrays.asList(4, 4),                  // First of pair alignment start
                        Arrays.asList(10, 10),                // Second of pair alignment start
                        Arrays.asList(false, true),           // Is duplicate
                        Arrays.asList(false, false),          // Negative Strand Flag of first in pair
                        Arrays.asList(true, true),            // Negative Strand Flag of second in pair
                },{
                        // Test case where UMIs are not duplex, but are different.  None of the reads should be duplicates.
                        false,                                // Use duplex UMI (true), or single stranded UMI (false)
                        Arrays.asList("ATC", "GCG"),          // UMIs
                        Arrays.asList(4, 4),                  // First of pair alignment start
                        Arrays.asList(10, 10),                // Second of pair alignment start
                        Arrays.asList(false, false),          // Is duplicate
                        Arrays.asList(false, false),          // Negative Strand Flag of first in pair
                        Arrays.asList(true, true),            // Negative Strand Flag of second in pair
                },
                {
                        // Two fragments, one top and bottom strand that are duplicates of each other.
                        true,                                // Use duplex UMI (true), or single stranded UMI (false)
                        Arrays.asList("AAA-GGG", "GGG-AAA"), // UMIs
                        Arrays.asList(4, 10),                // First of pair alignment start
                        Arrays.asList(10, 4),                // Second of pair alignment start
                        Arrays.asList(false, true),          // Is duplicate
                        Arrays.asList(false, true),          // Negative Strand Flag of first in pair
                        Arrays.asList(true, false),          // Negative Strand Flag of second in pair
                },
                {
                        // Two fragments, one top and bottom strand that are not duplicates of each other but may
                        // naively appear to be duplicates because they have the same UMI (but not the same
                        // top strand normalized UMI).
                        true,                                // Use duplex UMI (true), or single stranded UMI (false)
                        Arrays.asList("AAA-GGG", "AAA-GGG"), // UMIs
                        Arrays.asList(4, 10),                // First of pair alignment start
                        Arrays.asList(10, 4),                // Second of pair alignment start
                        Arrays.asList(false, false),         // Is duplicate
                        Arrays.asList(false, true),          // Negative Strand Flag of first in pair
                        Arrays.asList(true, false),          // Negative Strand Flag of second in pair
                },

        };
    }

    @Test(dataProvider = "testDuplexUmiDataProvider")
    public void testWithUMIs(final boolean duplexUmi, final List<String> UMIs, final List<Integer> alignmentStart1,
                             final List<Integer> alignmentStart2, final List<Boolean> isDuplicate,
                             final List<Boolean> isFirstNegativeStrand, final List<Boolean> isSecondNegativeStrand) {
        final AbstractMarkDuplicatesCommandLineProgramTester tester = getTester();
        tester.getSamRecordSetBuilder().setReadLength(10);

        for (int k = 0; k < UMIs.size();k++) {
            tester.addMatePair("RUNID" + k, 2, 2, alignmentStart1.get(k), alignmentStart2.get(k), false, false, isDuplicate.get(k), isDuplicate.get(k),
                    "10M", "10M", isFirstNegativeStrand.get(k), isSecondNegativeStrand.get(k),
                    false, false, false, DEFAULT_BASE_QUALITY, UMIs.get(k));
        }
        final String barcodeTag = "RX";

        tester.addArg("BARCODE_TAG=" + barcodeTag);
        tester.addArg("DUPLEX_UMI=" + duplexUmi);
        tester.runTest();
    }
}
