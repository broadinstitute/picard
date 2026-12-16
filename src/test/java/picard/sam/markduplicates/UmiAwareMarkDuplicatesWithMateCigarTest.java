/*
 * The MIT License
 *
 * Copyright (c) 2017 The Broad Institute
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

import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import htsjdk.samtools.util.QualityUtil;
import picard.PicardException;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMRecordSetBuilder;
import htsjdk.samtools.metrics.MetricsFile;
import java.io.File;
import java.io.FileReader;
import java.io.IOException;

import java.util.*;

/**
 * This class defines the individual test cases to run. The actual running of the test is done
 * by UmiAwareMarkDuplicatesWithMateCigarTester (see getTester).
 *
 * @author fleharty
 */
public class UmiAwareMarkDuplicatesWithMateCigarTest extends SimpleMarkDuplicatesWithMateCigarTest {

    @Override
    protected UmiAwareMarkDuplicatesWithMateCigarTester getTester() {
        return new UmiAwareMarkDuplicatesWithMateCigarTester();
    }

    protected UmiAwareMarkDuplicatesWithMateCigarTester getTester(final boolean allowMissingUmis) {
        return new UmiAwareMarkDuplicatesWithMateCigarTester(allowMissingUmis);
    }

    @DataProvider(name = "testUmiSetsDataProvider")
    private Object[][] testUmiSetsDataProvider() {
        return new Object[][]{{
                // Test basic error correction using edit distance of 1
                Arrays.asList("AAAA", "AAAA", "ATTA", "AAAA", "AAAT"), // Observed UMI
                Arrays.asList("AAAA", "AAAA", "ATTA", "AAAA", "AAAA"), // Expected inferred UMI
                Arrays.asList(false, true, false, true, true), // Should it be marked as duplicate?
                1 // Edit Distance to Join
        }, {
                // Test basic error correction using edit distance of 2
                Arrays.asList("AAAA", "AAAA", "ATTA", "AAAA", "AAAT"),
                Arrays.asList("AAAA", "AAAA", "AAAA", "AAAA", "AAAA"),
                Arrays.asList(false, true, true, true, true),
                2
        }, {
                // Test basic error correction using edit distance of 1 where UMIs
                // form a chain in edit distance space so that a UMI with large
                // edit distance will get error corrected to a distant but linked (in edit space) UMI
                Arrays.asList("AAAA", "AAAA", "AAAT", "AAGT", "ACGT", "TCGT", "CCCC"),
                Arrays.asList("AAAA", "AAAA", "AAAA", "AAAA", "AAAA", "AAAA", "CCCC"),
                Arrays.asList(false, true, true, true, true, true, false),
                1
        }, {
                // Test short UMIs
                Arrays.asList("A", "A", "T", "G", "G", "C", "C", "A"),
                Arrays.asList("A", "A", "A", "A", "A", "A", "A", "A"), // All UMIs should get corrected to A
                Arrays.asList(false, true, true, true, true, true, true, true), // All mate pairs should be duplicates except the first
                1
        }, {
                // Test short UMIs with no allowance for errors
                Arrays.asList("A", "A", "T", "G", "G", "C", "C", "A"),
                Arrays.asList("A", "A", "T", "G", "G", "C", "C", "A"), // No UMIs should get corrected
                Arrays.asList(false, true, false, false, true, false, true, true), // Only exactly duplicated UMIs will give rise to a new duplicate set
                0
        }, {
                // Test longish UMIs with relatively large allowance for error
                // UMIs "TTGACATCCA", "ATGCCATCGA", "AAGTCACCGT" should belong to the same duplicate set since
                // they are within edit distance of 4 of each other.  TTGACATCCA should be chosen as the inferred
                // UMI even though it only occurs once.  Since all UMIs only occur once, we choose the UMI that
                // is not marked as duplicate to be the inferred UMI.
                Arrays.asList("TTGACATCCA", "ATGCCATCGA", "AAGTCACCGT"),
                Arrays.asList("TTGACATCCA", "TTGACATCCA", "TTGACATCCA"), // All UMIs should get corrected to TTGACATCCA
                Arrays.asList(false, true, true), // All mate pairs should be duplicates except the first
                4
        }, {
                // Test that the inferred UMI is correct with N
                Arrays.asList("AAAN", "AANN"),
                Arrays.asList("AAAN", "AAAN"), // Only N containing UMI
                Arrays.asList(false, true), // All mate pairs should be duplicates except the first
                1
        }, {
                // Test that the majority with no Ns wins
                Arrays.asList("AAAN", "AAAN", "AAAA", "AAAA", "AAAN"),
                Arrays.asList("AAAA", "AAAA", "AAAA", "AAAA", "AAAA"), // Even though AAAN is majority, AAAA is represented
                Arrays.asList(false, true, true, true, true), // All mate pairs should be duplicates except the first
                1
        }, {
                // Test that the majority with the fewest N wins when both have Ns
                Arrays.asList("AAAN", "AAAN", "AANN", "AANN", "AANN"),
                Arrays.asList("AAAN", "AAAN", "AAAN", "AAAN", "AAAN"), // Even though AANN is majority, AAAN is represented
                Arrays.asList(false, true, true, true, true, true), // All mate pairs should be duplicates except the first
                1
        }};
    }

    @DataProvider(name = "testBadUmiSetsDataProvider")
    private Object[][] testBadUmiSetsDataProvider() {
        return new Object[][]{{
                // The code should not support variable length UMIs, if we observe variable length UMIs
                // ensure that an exception is thrown.
                Arrays.asList("AAAA", "A"),
                Arrays.asList("AAAA", "A"),
                Arrays.asList(false, false),
                4
        }, {
                // The code should not support variable length UMIs, if we observe variable length UMIs
                // ensure that an exception is thrown.
                // Arrays.asList(new String[] {"T", "GG"}),
                Arrays.asList("T", "GG"),
                Arrays.asList("T", "GG"),
                Arrays.asList(false, false),
                1
        }, {
                // Test to make sure that we throw an exception with missing UMIs when allowMissingUmis is false
                // This throws an exception because the UMIs have differing lengths.
                Arrays.asList("TTGA", "TTAT", null),
                Arrays.asList("TTGA", "TTAT", null),
                Arrays.asList(false, false, false),
                4
        }};
    }

    @DataProvider(name = "testEmptyUmiDataProvider")
    private Object[][] testEmptyUmiDataProvider() {
        return new Object[][]{{
                // Test to make sure we treat empty UMIs correctly when they are allowed
                Arrays.asList(null, null, null),
                Arrays.asList(null, null, null),
                Arrays.asList(false, true, true),
                4
        }};
    }

    @Test(dataProvider = "testUmiSetsDataProvider")
    public void testUmi(List<String> umis, List<String> assignedUmi, final List<Boolean> isDuplicate, final int editDistanceToJoin) {
        UmiAwareMarkDuplicatesWithMateCigarTester tester = getTester(false);
        tester.addArg("MAX_EDIT_DISTANCE_TO_JOIN=" + editDistanceToJoin);
        tester.addArg("MOLECULAR_IDENTIFIER_TAG=MI");
        final String dummyLibraryName = "A";

        for (int i = 0; i < umis.size(); i++) {
            tester.addMatePairWithUmi(dummyLibraryName, umis.get(i), assignedUmi.get(i), isDuplicate.get(i), isDuplicate.get(i));
        }
        tester.setExpectedAssignedUmis(assignedUmi).runTest();
    }

    @Test(dataProvider = "testEmptyUmiDataProvider")
    public void testEmptyUmis(List<String> umis, List<String> assignedUmi, final List<Boolean> isDuplicate, final int editDistanceToJoin) {
        UmiAwareMarkDuplicatesWithMateCigarTester tester = getTester(true);
        tester.addArg("MAX_EDIT_DISTANCE_TO_JOIN=" + editDistanceToJoin);
        final String dummyLibraryName = "A";

        for (int i = 0; i < umis.size(); i++) {
            tester.addMatePairWithUmi(dummyLibraryName, umis.get(i), assignedUmi.get(i), isDuplicate.get(i), isDuplicate.get(i));
        }
        tester.setExpectedAssignedUmis(assignedUmi).runTest();
    }

    @Test(dataProvider = "testBadUmiSetsDataProvider", expectedExceptions = {IllegalArgumentException.class, PicardException.class})
    public void testBadUmis(List<String> umis, List<String> assignedUmi, final List<Boolean> isDuplicate, final int editDistanceToJoin) {
        UmiAwareMarkDuplicatesWithMateCigarTester tester = getTester(false);
        tester.addArg("MAX_EDIT_DISTANCE_TO_JOIN=" + editDistanceToJoin);
        final String dummyLibraryName = "A";

        for (int i = 0; i < umis.size(); i++) {
            tester.addMatePairWithUmi(dummyLibraryName, umis.get(i), assignedUmi.get(i), isDuplicate.get(i), isDuplicate.get(i));
        }
        tester.setExpectedAssignedUmis(assignedUmi).runTest();
    }

    @DataProvider(name = "testUmiMetricsDataProvider")
    private Object[][] testUmiMetricsDataProvider() {

        // Calculate values of metrics by hand to ensure they are right
        // effectiveLength4_1 is the effective UMI length observing 5 UMIs where 4 are the same
        double effectiveLength4_1 = -(4. / 5.) * Math.log(4. / 5.) / Math.log(4.) - (1. / 5.) * Math.log(1. / 5.) / Math.log(4.);
        // effectiveLength3_1_1 is the effective UMI length observing 5 UMIs where 3 are the same and the other two are
        // unique
        double effectiveLength3_1_1 = -(3. / 5.) * Math.log(3. / 5.) / Math.log(4.) - 2 * (1. / 5.) * Math.log(1. / 5.) / Math.log(4.);

        double effectiveLength_N = -(3. / 4.) * Math.log(3. / 4.) / Math.log(4.) - (1. / 4.) * Math.log(1. / 4.) / Math.log(4.);

        // estimatedBaseQualityk_n is the phred scaled base quality score where k of n bases are incorrect
        double estimatedBaseQuality1_20 = QualityUtil.getPhredScoreFromErrorProbability(1. / 20.);
        double estimatedBaseQuality3_20 = QualityUtil.getPhredScoreFromErrorProbability(3. / 20.);
        double estimatedBaseQuality_N = QualityUtil.getPhredScoreFromErrorProbability(2. / 16.);

        double estimatedPercentWithN3_7 = 3. / 7.;

        return new Object[][]{{
                // Test basic error correction using edit distance of 1
                Arrays.asList("AAAA", "AAAA", "ATTA", "AAAA", "AAAT"), // Observed UMI
                Arrays.asList("AAAA", "AAAA", "ATTA", "AAAA", "AAAA"), // Expected inferred UMI
                Arrays.asList(false, true, false, true, true), // Should it be marked as duplicate?
                1, // Edit Distance to Join
                new UmiMetrics("A",                  // LIBRARY
                        4.0,                         // MEAN_UMI_LENGTH
                        3,                           // OBSERVED_UNIQUE_UMIS
                        2,                           // INFERRED_UNIQUE_UMIS
                        2,                           // OBSERVED_BASE_ERRORS (Note: This is 2 rather than 1 because we are using paired end reads)
                        2,                           // DUPLICATE_SETS_IGNORING_UMI
                        4,                           // DUPLICATE_SETS_WITH_UMI
                        effectiveLength4_1,          // EFFECTIVE_LENGTH_OF_INFERRED_UMIS
                        effectiveLength3_1_1,        // EFFECTIVE_LENGTH_OF_OBSERVED_UMIS
                        estimatedBaseQuality1_20,    // ESTIMATED_BASE_QUALITY_OF_UMIS
                        0)                           // UMI_WITH_N
        }, {
                // Test basic error correction using edit distance of 2
                Arrays.asList("AAAA", "AAAA", "ATTA", "AAAA", "AAAT"),
                Arrays.asList("AAAA", "AAAA", "AAAA", "AAAA", "AAAA"),
                Arrays.asList(false, true, true, true, true),
                2,
                new UmiMetrics("A",                  // LIBRARY
                        4.0,                         // MEAN_UMI_LENGTH
                        3,                           // OBSERVED_UNIQUE_UMIS
                        1,                           // INFERRED_UNIQUE_UMIS
                        6,                           // OBSERVED_BASE_ERRORS
                        2,                           // DUPLICATE_SETS_IGNORING_UMI
                        2,                           // DUPLICATE_SETS_WITH_UMI
                        0.0,                         // EFFECTIVE_LENGTH_OF_INFERRED_UMIS
                        effectiveLength3_1_1,        // EFFECTIVE_LENGTH_OF_OBSERVED_UMIS
                        estimatedBaseQuality3_20,    // ESTIMATED_BASE_QUALITY_OF_UMIS
                        0)                           // UMI_WITH_N
        }, {
                // Test basic error correction using edit distance of 2 - Ns metrics should not include the umis with Ns
                Arrays.asList("AAAA", "AAAA", "AANA", "ANNA", "ATTA", "AAAA", "ANAT"),
                Arrays.asList("AAAA", "AAAA", "AAAA", "AAAA", "AAAA", "AAAA", "AAAA"),
                Arrays.asList(false, true, true, true, true, true, true),
                2,
                new UmiMetrics("A",                 // LIBRARY
                        4.0,                        // MEAN_UMI_LENGTH
                        2,                          // OBSERVED_UNIQUE_UMIS
                        1,                          // INFERRED_UNIQUE_UMIS
                        4,                          // OBSERVED_BASE_ERRORS
                        2,                          // DUPLICATE_SETS_IGNORING_UMI
                        2,                          // DUPLICATE_SETS_WITH_UMI
                        0.0,                        // EFFECTIVE_LENGTH_OF_INFERRED_UMIS
                        effectiveLength_N,          // EFFECTIVE_LENGTH_OF_OBSERVED_UMIS
                        estimatedBaseQuality_N,     // ESTIMATED_BASE_QUALITY_OF_UMIS
                        estimatedPercentWithN3_7)   // UMI_WITH_N
        }, {
                // Test maximum entropy (EFFECTIVE_LENGTH_OF_INFERRED_UMIS)
                Arrays.asList("AA", "AT", "AC", "AG", "TA", "TT", "TC", "TG", "CA", "CT", "CC", "CG", "GA", "GT", "GC", "GG"),
                Arrays.asList("AA", "AT", "AC", "AG", "TA", "TT", "TC", "TG", "CA", "CT", "CC", "CG", "GA", "GT", "GC", "GG"),
                Arrays.asList(false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false),
                0,
                new UmiMetrics("A",    // LIBRARY
                        2.0,           // MEAN_UMI_LENGTH
                        16,            // OBSERVED_UNIQUE_UMIS
                        16,            // INFERRED_UNIQUE_UMIS
                        0,             // OBSERVED_BASE_ERRORS
                        2,             // DUPLICATE_SETS_IGNORING_UMI
                        32,            // DUPLICATE_SETS_WITH_UMI
                        2.0,           // EFFECTIVE_LENGTH_OF_INFERRED_UMIS
                        2,             // EFFECTIVE_LENGTH_OF_OBSERVED_UMIS
                        -1,            // ESTIMATED_BASE_QUALITY_OF_UMIS
                        0)             // UMI_WITH_N
        }};
    }

    @Test(dataProvider = "testUmiMetricsDataProvider")
    public void testUmiMetrics(List<String> umis, List<String> assignedUmi, final List<Boolean> isDuplicate,
                               final int editDistanceToJoin, final UmiMetrics expectedMetrics) {
        UmiAwareMarkDuplicatesWithMateCigarTester tester = getTester(false);
        tester.addArg("MAX_EDIT_DISTANCE_TO_JOIN=" + editDistanceToJoin);
        tester.addArg("MOLECULAR_IDENTIFIER_TAG=MI");

        for (int i = 0; i < umis.size(); i++) {
            tester.addMatePairWithUmi("A", umis.get(i), assignedUmi.get(i), isDuplicate.get(i), isDuplicate.get(i));
        }
        tester.setExpectedAssignedUmis(assignedUmi);
        tester.setExpectedMetrics(expectedMetrics);
        tester.runTest();
    }

    @DataProvider(name = "testMultipleLibraryUmiMetricsDataProvider")
    private Object[][] testMultipleLibraryUmiMetricsDataProvider() {

        // The effectiveLength is the number of UMIs belonging to each group, 2_1 means there is a group of 2 that are the same,
        // and a group of 1 for a total of 3.   1_1_1 means there are 3 groups of 1 UMI each.
        final double effectiveLength2_1 = -(2. / 3.) * Math.log(2. / 3.) / Math.log(4.) - (1. / 3.) * Math.log(1. / 3.) / Math.log(4.);
        final double effectiveLength1_1_1 = -3 * (1. / 3.) * Math.log(1. / 3.) / Math.log(4.);

        final double estimatedBaseQuality1_12 = QualityUtil.getPhredScoreFromErrorProbability(1. / 12.);
        final double estimatedBaseQuality1_9 = QualityUtil.getPhredScoreFromErrorProbability(1. / 9.);

        return new Object[][]{{
            // Test basic error correction using edit distance of 1
            Arrays.asList("A", "B", "A", "B", "A"), // Adding reads belonging to different libraries in no particular order
            Arrays.asList("AAAA", "AAAA", "ATTA", "AAAA", "AAAT"),  // Observed UMI
            Arrays.asList("AAAA", "AAAA", "ATTA", "AAAA", "AAAA"),  // Inferred UMIs
            Arrays.asList(false, false, false, true, true), // Should it be marked as duplicate?
            1, // Edit Distance to Join
            Arrays.asList(
                new UmiMetrics("A",            // LIBRARY
                    4.0,                       // MEAN_UMI_LENGTH
                    3,                         // OBSERVED_UNIQUE_UMIS
                    2,                         // INFERRED_UNIQUE_UMIS
                    2,                         // OBSERVED_BASE_ERRORS (Note: This is 2 rather than 1 because we are using paired end reads)
                    2,                         // DUPLICATE_SETS_IGNORING_UMI
                    4,                         // DUPLICATE_SETS_WITH_UMI
                    effectiveLength2_1,        // INFERRED_UMI_ENTROPY
                    effectiveLength1_1_1,      // OBSERVED_UMI_ENTROPY
                    estimatedBaseQuality1_12,  // ESTIMATED_BASE_QUALITY_OF_UMIS
                    0),                        // UMI_WITH_N

                new UmiMetrics("B",            // LIBRARY
                    4.0,                       // MEAN_UMI_LENGTH
                    1,                         // OBSERVED_UNIQUE_UMIS
                    1,                         // INFERRED_UNIQUE_UMIS
                    0,                         // OBSERVED_BASE_ERRORS
                    2,                         // DUPLICATE_SETS_IGNORING_UMI
                    2,                         // DUPLICATE_SETS_WITH_UMI
                    0.0,                       // INFERRED_UMI_ENTROPY
                    0.0,                       // OBSERVED_UMI_ENTROPY
                    -1,                        // ESTIMATED_BASE_QUALITY_OF_UMIS
                    0)                         // UMI_WITH_N
                )
        }, {
            // Test basic error correction using edit distance of 1
            Arrays.asList("A", "B", "C", "C", "C"),
            Arrays.asList("AAA", "AAA", "TTA", "AAA", "AAT"),  // Observed UMI
            Arrays.asList("AAA", "AAA", "TTA", "AAA", "AAA"),  // Inferred UMIs
            Arrays.asList(false, false, false, false, true), // Should it be marked as duplicate?
            1, // Edit Distance to Join
            Arrays.asList(
                new UmiMetrics("A",            // LIBRARY
                    3.0,                       // MEAN_UMI_LENGTH
                    1,                         // OBSERVED_UNIQUE_UMIS
                    1,                         // INFERRED_UNIQUE_UMIS
                    0,                         // OBSERVED_BASE_ERRORS
                    2,                         // DUPLICATE_SETS_IGNORING_UMI
                    2,                         // DUPLICATE_SETS_WITH_UMI
                    0.0,                       // INFERRED_UMI_ENTROPY
                    0.0,                       // OBSERVED_UMI_ENTROPY
                    -1,                        // ESTIMATED_BASE_QUALITY_OF_UMIS
                    0),                        // UMI_WITH_N

                new UmiMetrics("B",            // LIBRARY
                    3.0,                       // MEAN_UMI_LENGTH
                    1,                         // OBSERVED_UNIQUE_UMIS
                    1,                         // INFERRED_UNIQUE_UMIS
                    0,                         // OBSERVED_BASE_ERRORS
                    2,                         // DUPLICATE_SETS_IGNORING_UMI
                    2,                         // DUPLICATE_SETS_WITH_UMI
                    0.0,                       // INFERRED_UMI_ENTROPY
                    0.0,                       // OBSERVED_UMI_ENTROPY
                    -1,                        // ESTIMATED_BASE_QUALITY_OF_UMIS
                    0),                        // UMI_WITH_N

                new UmiMetrics("C",            // LIBRARY
                    3.0,                       // MEAN_UMI_LENGTH
                    3,                         // OBSERVED_UNIQUE_UMIS
                    2,                         // INFERRED_UNIQUE_UMIS
                    2,                         // OBSERVED_BASE_ERRORS  (Note: This is 2 rather than 1 because we are using paired end reads)
                    2,                         // DUPLICATE_SETS_IGNORING_UMI
                    4,                         // DUPLICATE_SETS_WITH_UMI
                    effectiveLength2_1,        // INFERRED_UMI_ENTROPY
                    effectiveLength1_1_1,      // OBSERVED_UMI_ENTROPY
                    estimatedBaseQuality1_9,   // ESTIMATED_BASE_QUALITY_OF_UMIS
                    0))                        // UMI_WITH_N
        }};
    }

    @Test(dataProvider = "testMultipleLibraryUmiMetricsDataProvider")
    public void testMultipleLibraryUmiMetrics(final List<String> libraries, final List<String> umis, final List<String> assignedUmi, final List<Boolean> isDuplicate,
                                              final int editDistanceToJoin, final List<UmiMetrics> expectedMetricsList) {

        // Test collection of UMI metrics across multiple libraries
        final Map<String, List<String>> expectedAssignedUmis = new HashMap<>();
        for (int i = 0; i < umis.size(); i++) {
            // Get assigned UMIs for each particular library
            expectedAssignedUmis.putIfAbsent(libraries.get(i), new ArrayList<>());
            expectedAssignedUmis.get(libraries.get(i)).add(assignedUmi.get(i));
        }

        // Evaluate UMI metrics over each library
        for (final UmiMetrics expectedMetrics : expectedMetricsList) {
            final UmiAwareMarkDuplicatesWithMateCigarTester tester = getTester(false);
            tester.addArg("MAX_EDIT_DISTANCE_TO_JOIN=" + editDistanceToJoin);
            tester.addArg("MOLECULAR_IDENTIFIER_TAG=MI");
            for (int i = 0; i < umis.size(); i++) {
                if (expectedMetrics.LIBRARY.equals(libraries.get(i))) {
                    tester.addMatePairWithUmi(libraries.get(i), umis.get(i), assignedUmi.get(i), isDuplicate.get(i), isDuplicate.get(i));
                }
            }

            tester.setExpectedAssignedUmis(expectedAssignedUmis.get(expectedMetrics.LIBRARY));
            tester.setExpectedMetrics(expectedMetrics);
            tester.runTest();
        }
    }

    @DataProvider(name = "testDuplexUmiDataProvider")
    private Object[][] testDuplexUmiDataProvider() {
        return new Object[][]{{
                // Test simple case where there are two fragments that include a top and bottom strand.
                true,                                // Use duplex UMI (true), or single stranded UMI (false)
                0,                                   // MAX_EDIT_DISTANCE_TO_JOIN
                Arrays.asList("AAA-GGG", "GGG-AAA"), // UMIs
                Arrays.asList("AAA-GGG", "GGG-AAA"), // Inferred UMIs
                Arrays.asList(false, true),          // Is duplicate
                Arrays.asList(1, 4),                 // Start Position
                Arrays.asList(4, 1),                 // Mate Start Position
                Arrays.asList(false, true),          // Negative Strand Flag of first in pair
                Arrays.asList(true, false),          // Negative Strand Flag of second in pair
                new UmiMetrics("A",                  // LIBRARY
                        6.0,                         // MEAN_UMI_LENGTH
                        1,                           // OBSERVED_UNIQUE_UMIS
                        1,                           // INFERRED_UNIQUE_UMIS
                        0,                           // OBSERVED_BASE_ERRORS
                        2,                           // DUPLICATE_SETS_IGNORING_UMI
                        2,                           // DUPLICATE_SETS_WITH_UMI
                        0.0,                         // INFERRED_UMI_ENTROPY
                        0.0,                         // OBSERVED_UMI_ENTROPY
                        -1,                          // ESTIMATED_BASE_QUALITY_OF_UMIS
                        0)                           // UMI_WITH_N
        },{
                // Test simple case where there are two fragments with different UMIs.
                // These UMIs will match as duplicates if they are duplex, but in this test they will be
                // seen as non-duplicates because they are single stranded UMIs.
                false,                               // Use duplex UMI (true), or single stranded UMI (false)
                0,                                   // MAX_EDIT_DISTANCE_TO_JOIN
                Arrays.asList("AAA-GGG", "GGG-AAA"), // UMIs
                Arrays.asList("AAA-GGG", "GGG-AAA"), // Inferred UMIs
                Arrays.asList(false, false),         // Is duplicate
                Arrays.asList(1, 4),                 // Start Position
                Arrays.asList(4, 1),                 // Mate Start Position
                Arrays.asList(false, true),          // Negative Strand Flag of first in pair
                Arrays.asList(true, false),          // Negative Strand Flag of second in pair
                new UmiMetrics("A",                  // LIBRARY
                        6.0,                         // MEAN_UMI_LENGTH
                        2,                           // OBSERVED_UNIQUE_UMIS
                        2,                           // INFERRED_UNIQUE_UMIS
                        0,                           // OBSERVED_BASE_ERRORS
                        2,                           // DUPLICATE_SETS_IGNORING_UMI
                        4,                           // DUPLICATE_SETS_WITH_UMI
                        0.5,                         // INFERRED_UMI_ENTROPY
                        0.5,                         // OBSERVED_UMI_ENTROPY
                        -1,                          // ESTIMATED_BASE_QUALITY_OF_UMIS
                        0)                           // UMI_WITH_N
        }, {
                // Test case where a duplex UMI has a single base error.
                true,                                // Use duplex UMI (true), or single stranded UMI (false)
                1,                                   // MAX_EDIT_DISTANCE_TO_JOIN
                Arrays.asList("AAA-GGG", "GGG-ATA"), // UMIs
                Arrays.asList("AAA-GGG", "GGG-AAA"), // Inferred UMIs
                Arrays.asList(false, true),          // Is duplicate
                Arrays.asList(1, 4),                 // Start Position
                Arrays.asList(4, 1),                 // Mate Start Position
                Arrays.asList(false, true),          // Negative Strand Flag of first in pair
                Arrays.asList(true, false),          // Negative Strand Flag of second in pair
                new UmiMetrics("A",                  // LIBRARY
                        6.0,                         // MEAN_UMI_LENGTH
                        2,                           // OBSERVED_UNIQUE_UMIS
                        1,                           // INFERRED_UNIQUE_UMIS
                        2,                           // OBSERVED_BASE_ERRORS
                        2,                           // DUPLICATE_SETS_IGNORING_UMI
                        2,                           // DUPLICATE_SETS_WITH_UMI
                        0.0,                         // INFERRED_UMI_ENTROPY
                        0.5,                         // OBSERVED_UMI_ENTROPY
                        11,                          // ESTIMATED_BASE_QUALITY_OF_UMIS
                        0)                           // UMI_WITH_N
        }};
    }

    @Test(dataProvider = "testDuplexUmiDataProvider")
    public void testDuplexUmi(final boolean duplexUmi, final int editDistanceToJoin, final List<String> umis, final List<String> assignedUmis,
                              final List<Boolean> isDuplicate, final List<Integer> startPos, final List<Integer> mateStartPos,
                              final List<Boolean> negativeStrand1, final List<Boolean> negativeStrand2, final UmiMetrics expectedMetrics) {

        final String libraryName = "A"; // For the purpose of this test, all reads come from library "A".
        final UmiAwareMarkDuplicatesWithMateCigarTester tester = getTester(false);
        tester.addArg("MAX_EDIT_DISTANCE_TO_JOIN=" + editDistanceToJoin);
        tester.addArg("DUPLEX_UMI=" + duplexUmi);

        for (int i = 0; i < umis.size(); i++) {
            tester.addMatePairWithUmi(libraryName, umis.get(i), assignedUmis.get(i), isDuplicate.get(i), isDuplicate.get(i),
                    startPos.get(i), mateStartPos.get(i), negativeStrand1.get(i), negativeStrand2.get(i));
        }

        tester.setExpectedMetrics(expectedMetrics);
        tester.runTest();
    }

    /** UMIs of one length in two libraries of one input. */
    @Test
    public void testUmisInTwoLibraries() throws IOException {
        final SAMRecordSetBuilder builder = new SAMRecordSetBuilder(true, SAMFileHeader.SortOrder.coordinate);
        final SAMFileHeader header = builder.getHeader();
        header.getReadGroups().get(0).setLibrary("A");
        final SAMReadGroupRecord readGroupB = new SAMReadGroupRecord("B");
        readGroupB.setSample(header.getReadGroups().get(0).getSample());
        readGroupB.setLibrary("B");
        header.addReadGroup(readGroupB);
        final String[] readGroups = {header.getReadGroups().get(0).getId(), "B"};
        for (int i = 0; i < readGroups.length; i++) {
            for (final SAMRecord record : builder.addPair("pair" + i, 0, 100 + 1000 * i, 200 + 1000 * i, false, false, "50M", "50M", false, true, -1)) {
                record.setAttribute("RG", readGroups[i]);
                record.setAttribute("RX", "AAAA");
            }
        }

        final File input = File.createTempFile("umisInTwoLibraries", ".bam");
        final File output = File.createTempFile("umisInTwoLibraries.out", ".bam");
        final File metrics = File.createTempFile("umisInTwoLibraries", ".duplicate_metrics");
        final File umiMetrics = File.createTempFile("umisInTwoLibraries", ".umi_metrics");
        for (final File file : Arrays.asList(input, output, metrics, umiMetrics)) {
            file.deleteOnExit();
        }
        try (final SAMFileWriter writer = new SAMFileWriterFactory().makeBAMWriter(header, true, input)) {
            builder.getRecords().forEach(writer::addAlignment);
        }

        final String[] args = {"INPUT=" + input, "OUTPUT=" + output, "METRICS_FILE=" + metrics, "UMI_METRICS_FILE=" + umiMetrics};
        Assert.assertEquals(new UmiAwareMarkDuplicatesWithMateCigar().instanceMain(args), 0);

        final MetricsFile<UmiMetrics, Comparable<?>> metricsFile = new MetricsFile<>();
        try (final FileReader reader = new FileReader(umiMetrics)) {
            metricsFile.read(reader);
        }
        Assert.assertEquals(metricsFile.getMetrics().size(), 2);
        for (final UmiMetrics metric : metricsFile.getMetrics()) {
            Assert.assertEquals(metric.MEAN_UMI_LENGTH, 4.0, metric.LIBRARY);
        }
    }
}
