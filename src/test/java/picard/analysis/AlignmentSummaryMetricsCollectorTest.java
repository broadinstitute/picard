package picard.analysis;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.TextCigarCodec;
import htsjdk.samtools.metrics.MetricsFile;
import htsjdk.samtools.reference.ReferenceSequence;
import htsjdk.samtools.util.StringUtil;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import java.util.Collections;

public class AlignmentSummaryMetricsCollectorTest {

    @DataProvider
    public Object[][] get3PrimeSoftClipData() {
        return new Object[][]{
                {"20M", true, 0},
                {"20M", false, 0},

                {"5H2S", true, 0},
                {"5H2S", false, 0},
                {"5H2S6H", false, 0},
                {"5H2S6H", true, 0},

                {"2H20M", true, 0},
                {"2H20M", false, 0},

                {"2S20M", false, 0},
                {"2S20M", true, 2},
                {"20M2S", true, 0},
                {"20M2S", false, 2},

                {"20M2S4S", false, 6},
                {"20M2S4S", true, 0},

                {"2S20M5S", false, 5},
                {"2S20M4S", true, 2},
                {"4S20M2S", true, 4},
                {"4S20M2S", false, 2},
                {"2H3S10M4S5H", false, 4},
                {"2H3S10M4S5H", true, 3},
        };
    }

    @Test(dataProvider = "get3PrimeSoftClipData")
    public void testGet3PrimeSoftClip(final String cigarString, final boolean negativeStrand, final int expectedSoftClips) {
        final Cigar cigar = TextCigarCodec.decode(cigarString);
        final int resultant5PrimeSoftclips = AlignmentSummaryMetricsCollector.get3PrimeSoftClippedBases(cigar, negativeStrand);
        Assert.assertEquals(resultant5PrimeSoftclips, expectedSoftClips, cigarString + "-" + negativeStrand);
    }

    @Test
    public void testBisulfiteConversionsAwayFromContigStart() {
        // The read covers the C's at positions 5-8; every C->T on the forward strand is a bisulfite conversion.
        final String refBases = "AAAACCCC";
        final SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", refBases.length()));

        final SAMRecord rec = new SAMRecord(header);
        rec.setReadName("read1");
        rec.setReferenceName("chr1");
        rec.setAlignmentStart(5);
        rec.setCigarString("4M");
        rec.setMappingQuality(60);
        rec.setReadString("TTTT");
        rec.setBaseQualityString("IIII");

        final AlignmentSummaryMetricsCollector collector = new AlignmentSummaryMetricsCollector(
                Collections.singleton(MetricAccumulationLevel.ALL_READS), Collections.emptyList(), true,
                Collections.emptyList(), 100000, Collections.emptySet(), true);
        collector.acceptRecord(rec, new ReferenceSequence("chr1", 0, StringUtil.stringToBytes(refBases)));
        collector.finish();

        final MetricsFile<AlignmentSummaryMetrics, Integer> file = new MetricsFile<>();
        collector.addAllLevelsToFile(file);
        final AlignmentSummaryMetrics metrics = file.getMetrics().stream()
                .filter(m -> m.CATEGORY == AlignmentSummaryMetrics.Category.UNPAIRED).findFirst().get();
        Assert.assertEquals(metrics.PF_ALIGNED_BASES, 4);
        Assert.assertEquals(metrics.PF_MISMATCH_RATE, 0.0);
    }
}
