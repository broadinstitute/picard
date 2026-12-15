package picard.analysis;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.reference.ReferenceSequence;
import htsjdk.samtools.util.AbstractLocusInfo;
import htsjdk.samtools.util.AbstractLocusIterator;
import htsjdk.samtools.util.EdgingRecordAndOffset;
import htsjdk.samtools.util.SamLocusIterator;
import org.testng.annotations.BeforeTest;
import org.testng.annotations.Test;

import static org.testng.Assert.assertEquals;
import static picard.analysis.CollectWgsMetricsTestUtils.createIntervalList;
import static picard.analysis.CollectWgsMetricsTestUtils.createReadEndsIterator;
import static picard.analysis.CollectWgsMetricsTestUtils.createSamLocusIterator;
import static picard.analysis.CollectWgsMetricsTestUtils.exampleSamComplexCigarTwoReads;
import static picard.analysis.CollectWgsMetricsTestUtils.exampleSamTwoReads;


public class FastWgsMetricsCollectorTest {
    private byte[] highQualities = {30, 30, 30 ,30, 30, 30, 30, 30, 30, 30, 50, 50, 50 ,50, 50, 50, 50, 50, 50, 60, 60, 60, 70 ,70, 70, 80, 80, 90, 90, 90};
    private byte[] qualities = {2, 2, 3 ,3, 3, 4, 4, 4, 4, 1};
    private byte[] readBases = "ACCTACGTTCAATATTCTTCGAGTCDGTCDAGTCTTCGAGTCTTCGCTTCGAGTCDGTCDAGTCTTCGAGTCTTCGCTTCGAGTCDGTCDGAGTCDGTCD".getBytes();
    private SAMRecord record;
    private SAMSequenceRecord sequence;
    private SAMRecord secondRecord;
    private SAMRecord thirdRecord;
    private ReferenceSequence ref;

    @BeforeTest
    public void setUp(){
        final byte[] referenceBases = ">chrM\nACCTACGTTCAATATTCTTCACCTACGTTCAATATTCTTCACCTACGTTCAATATTCTTCACCTACGTTCAATATTCTTCACCTACGTTCAATATTCTTC".getBytes();
        ref = new ReferenceSequence("chrM", 0, referenceBases);
        sequence = new SAMSequenceRecord("chrM", 100);
        record = new SAMRecord(new SAMFileHeader());
        record.setReadName("test");
        record.setBaseQualities(qualities);
        record.setReadBases(readBases);
        secondRecord = generateRecord("test1");
        thirdRecord = generateRecord("test2");
    }

    private SAMRecord generateRecord(String name) {
        SAMRecord record = new SAMRecord(new SAMFileHeader());
        record.setReadName(name);
        record.setBaseQualities(highQualities);
        record.setReadBases(readBases);
        return record;
    }

    @Test
    public void testAddInfoForQuality() throws Exception {
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        FastWgsMetricsCollector collector = new FastWgsMetricsCollector(collectWgsMetrics, 100, createIntervalList());
        AbstractLocusInfo<EdgingRecordAndOffset> firstInfo = new AbstractLocusInfo<>(sequence, 1);
        AbstractLocusInfo<EdgingRecordAndOffset> secondInfo = new AbstractLocusInfo<>(sequence, 10);
        EdgingRecordAndOffset record1 = EdgingRecordAndOffset.createBeginRecord(record, 0, 10, 1);
        firstInfo.add(record1);
        secondInfo.add(EdgingRecordAndOffset.createEndRecord(record1));
        EdgingRecordAndOffset record2 = EdgingRecordAndOffset.createBeginRecord(record, 0, 10, 1);
        firstInfo.add(record2);
        secondInfo.add(EdgingRecordAndOffset.createEndRecord(record2));
        collector.addInfo(firstInfo, ref, false);
        collector.addInfo(secondInfo, ref, false);
        assertEquals( collector.basesExcludedByBaseq, 20);
    }

    @Test
    public void testAddInfoForOverlap(){
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        FastWgsMetricsCollector collector = new FastWgsMetricsCollector(collectWgsMetrics, 100, createIntervalList());
        AbstractLocusInfo<EdgingRecordAndOffset> firstInfo = new AbstractLocusInfo<>(sequence, 1);
        AbstractLocusInfo<EdgingRecordAndOffset> secondInfo = new AbstractLocusInfo<>(sequence, 5);
        AbstractLocusInfo<EdgingRecordAndOffset> thirdInfo = new AbstractLocusInfo<>(sequence, 10);
        EdgingRecordAndOffset record1 = EdgingRecordAndOffset.createBeginRecord(secondRecord, 0, 10, 1);
        firstInfo.add(record1);
        thirdInfo.add(EdgingRecordAndOffset.createEndRecord(record1));
        EdgingRecordAndOffset record2 = EdgingRecordAndOffset.createBeginRecord(secondRecord, 5, 5, 1);
        secondInfo.add(record2);
        thirdInfo.add(EdgingRecordAndOffset.createEndRecord(record2));
        collector.addInfo(firstInfo, ref, false);
        collector.addInfo(secondInfo, ref, false);
        collector.addInfo(thirdInfo, ref, false);
        assertEquals(collector.basesExcludedByOverlap, 5, "Excluded by overlap:");
    }

    @Test
    public void testOverlapWithAMateEndingOnTheSamePosition() {
        final FastWgsMetricsCollector collector = new FastWgsMetricsCollector(new CollectWgsMetrics(), 100, createIntervalList());
        final SAMRecord mate1 = generateRecord("mates");
        final SAMRecord mate2 = generateRecord("mates");
        final AbstractLocusInfo<EdgingRecordAndOffset> firstInfo = new AbstractLocusInfo<>(sequence, 1);
        final AbstractLocusInfo<EdgingRecordAndOffset> secondInfo = new AbstractLocusInfo<>(sequence, 10);
        final AbstractLocusInfo<EdgingRecordAndOffset> thirdInfo = new AbstractLocusInfo<>(sequence, 19);
        // the first mate covers 1-10 and its END sits on its last base, before the second mate's BEGIN there
        final EdgingRecordAndOffset begin1 = EdgingRecordAndOffset.createBeginRecord(mate1, 0, 10, 1);
        firstInfo.add(begin1);
        secondInfo.add(EdgingRecordAndOffset.createEndRecord(begin1));
        final EdgingRecordAndOffset begin2 = EdgingRecordAndOffset.createBeginRecord(mate2, 0, 10, 10);
        secondInfo.add(begin2);
        thirdInfo.add(EdgingRecordAndOffset.createEndRecord(begin2));
        collector.addInfo(firstInfo, ref, false);
        collector.addInfo(secondInfo, ref, false);
        collector.addInfo(thirdInfo, ref, false);
        assertEquals(collector.basesExcludedByOverlap, 1, "Excluded by overlap:");
    }

    @Test
    public void testOverlapWithAMateBlockStartingAfterThePosition() {
        final FastWgsMetricsCollector collector = new FastWgsMetricsCollector(new CollectWgsMetrics(), 100, createIntervalList());
        final SAMRecord mate1 = generateRecord("mates");
        final SAMRecord mate2 = generateRecord("mates");
        final AbstractLocusInfo<EdgingRecordAndOffset> firstInfo = new AbstractLocusInfo<>(sequence, 10);
        final AbstractLocusInfo<EdgingRecordAndOffset> secondInfo = new AbstractLocusInfo<>(sequence, 15);
        final AbstractLocusInfo<EdgingRecordAndOffset> thirdInfo = new AbstractLocusInfo<>(sequence, 19);
        // a block of the first mate covering 11-15 is handed on at 10, before the second mate, which covers 10-19
        final EdgingRecordAndOffset block = EdgingRecordAndOffset.createBeginRecord(mate1, 5, 5, 11);
        firstInfo.add(block);
        secondInfo.add(EdgingRecordAndOffset.createEndRecord(block));
        final EdgingRecordAndOffset begin2 = EdgingRecordAndOffset.createBeginRecord(mate2, 0, 10, 10);
        firstInfo.add(begin2);
        thirdInfo.add(EdgingRecordAndOffset.createEndRecord(begin2));
        collector.addInfo(firstInfo, ref, false);
        collector.addInfo(secondInfo, ref, false);
        collector.addInfo(thirdInfo, ref, false);
        // only 11-15 overlap; at 10 the first mate has no base
        assertEquals(collector.basesExcludedByOverlap, 5, "Excluded by overlap:");
    }

    @Test
    public void testOverlapWithNoCallsOfAMate() {
        final FastWgsMetricsCollector collector = new FastWgsMetricsCollector(new CollectWgsMetrics(), 100, createIntervalList());
        final SAMRecord mate1 = generateRecord("mates");
        final byte[] bases = readBases.clone();
        for (int i = 4; i < 10; i++) bases[i] = 'N';
        mate1.setReadBases(bases);
        final SAMRecord mate2 = generateRecord("mates");
        final AbstractLocusInfo<EdgingRecordAndOffset> firstInfo = new AbstractLocusInfo<>(sequence, 1);
        final AbstractLocusInfo<EdgingRecordAndOffset> secondInfo = new AbstractLocusInfo<>(sequence, 5);
        final AbstractLocusInfo<EdgingRecordAndOffset> thirdInfo = new AbstractLocusInfo<>(sequence, 11);
        final AbstractLocusInfo<EdgingRecordAndOffset> fourthInfo = new AbstractLocusInfo<>(sequence, 15);
        // the first mate covers 1-10 with no-calls at 5-10, where the second mate (5-14) overlaps it
        final EdgingRecordAndOffset begin1 = EdgingRecordAndOffset.createBeginRecord(mate1, 0, 10, 1);
        firstInfo.add(begin1);
        thirdInfo.add(EdgingRecordAndOffset.createEndRecord(begin1));
        final EdgingRecordAndOffset begin2 = EdgingRecordAndOffset.createBeginRecord(mate2, 0, 10, 5);
        secondInfo.add(begin2);
        fourthInfo.add(EdgingRecordAndOffset.createEndRecord(begin2));
        collector.addInfo(firstInfo, ref, false);
        collector.addInfo(secondInfo, ref, false);
        collector.addInfo(thirdInfo, ref, false);
        collector.addInfo(fourthInfo, ref, false);
        // the no-calls are excluded with the low qualities, and the second mate's bases there are counted
        assertEquals(collector.basesExcludedByOverlap, 0, "Excluded by overlap:");
    }

    @Test
    public void testAddInfoForCapping(){
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        FastWgsMetricsCollector collector = new FastWgsMetricsCollector(collectWgsMetrics, 1, createIntervalList());
        AbstractLocusInfo<EdgingRecordAndOffset> firstInfo = new AbstractLocusInfo<>(sequence, 2);
        AbstractLocusInfo<EdgingRecordAndOffset> secondInfo = new AbstractLocusInfo<>(sequence, 11);
        EdgingRecordAndOffset record1 = EdgingRecordAndOffset.createBeginRecord(thirdRecord, 0, 10, 1);
        firstInfo.add(record1);
        secondInfo.add(EdgingRecordAndOffset.createEndRecord(record1));
        EdgingRecordAndOffset record2 = EdgingRecordAndOffset.createBeginRecord(secondRecord, 0, 10, 1);
        firstInfo.add(record2);
        secondInfo.add(EdgingRecordAndOffset.createEndRecord(record2));
        collector.addInfo(firstInfo, ref, false);
        collector.addInfo(secondInfo, ref, false);
        assertEquals( collector.basesExcludedByCapping, 1, "Excluded by capping:");
    }

    @Test
    public void testForExcludedForQualityHistogramArray(){
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        collectWgsMetrics.INCLUDE_BQ_HISTOGRAM = true;
        FastWgsMetricsCollector collector = new FastWgsMetricsCollector(collectWgsMetrics, 100, createIntervalList());
        AbstractLocusInfo<EdgingRecordAndOffset> firstInfo = new AbstractLocusInfo<>(sequence, 1);
        AbstractLocusInfo<EdgingRecordAndOffset> secondInfo = new AbstractLocusInfo<>(sequence, 30);
        EdgingRecordAndOffset record = EdgingRecordAndOffset.createBeginRecord(secondRecord, 0, 30, 1);
        firstInfo.add(record);
        firstInfo.add(EdgingRecordAndOffset.createEndRecord(record));
        collector.addInfo(firstInfo, ref, false);
        collector.addInfo(secondInfo, ref, false);
        long[] expectedResult =  new long[127];
        expectedResult[30] = 10;
        expectedResult[50] = 9;
        expectedResult[60] = 3;
        expectedResult[70] = 3;
        expectedResult[80] = 2;
        expectedResult[90] = 3;
        assertEquals(collector.unfilteredBaseQHistogramArray, expectedResult);
    }

    @Test
    public void testForBaseQualityHetSens(){
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        collectWgsMetrics.INCLUDE_BQ_HISTOGRAM = true;
        FastWgsMetricsCollector collector = new FastWgsMetricsCollector(collectWgsMetrics, 10, createIntervalList());
        AbstractLocusInfo<EdgingRecordAndOffset> firstInfo = new AbstractLocusInfo<>(sequence, 1);
        AbstractLocusInfo<EdgingRecordAndOffset> secondInfo = new AbstractLocusInfo<>(sequence, 1);
        AbstractLocusInfo<EdgingRecordAndOffset> thirdInfo = new AbstractLocusInfo<>(sequence, 1);
        EdgingRecordAndOffset record1 = EdgingRecordAndOffset.createBeginRecord(secondRecord, 0, 30, 1);
        firstInfo.add(record1);
        thirdInfo.add(EdgingRecordAndOffset.createEndRecord(record1));
        EdgingRecordAndOffset record2 = EdgingRecordAndOffset.createBeginRecord(record, 0, 10, 1);
        firstInfo.add(record2);
        secondInfo.add(EdgingRecordAndOffset.createEndRecord(record2));
        collector.addInfo(firstInfo, ref, false);
        collector.addInfo(secondInfo, ref, false);
        collector.addInfo(thirdInfo, ref, false);

        long[] expectedResult =  new long[127];
        expectedResult[30] = 10;
        expectedResult[50] = 9;
        expectedResult[60] = 3;
        expectedResult[70] = 3;
        expectedResult[80] = 2;
        expectedResult[90] = 3;
        expectedResult[1] = 1;
        expectedResult[2] = 2;
        expectedResult[3] = 3;
        expectedResult[4] = 4;
    }

    @Test
    public void testForHistogramArray(){
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        FastWgsMetricsCollector collector = new FastWgsMetricsCollector(collectWgsMetrics, 10, createIntervalList());
        long[] templateHistogramArray = {0, 1, 3, 0, 0, 0, 0, 0, 0, 0, 0};
        AbstractLocusInfo<EdgingRecordAndOffset> firstInfo = new AbstractLocusInfo<>(sequence, 1);
        AbstractLocusInfo<EdgingRecordAndOffset> secondInfo = new AbstractLocusInfo<>(sequence, 10);
        AbstractLocusInfo<EdgingRecordAndOffset> thirdInfo = new AbstractLocusInfo<>(sequence, 20);
        AbstractLocusInfo<EdgingRecordAndOffset> fourthInfo = new AbstractLocusInfo<>(sequence, 30);
        EdgingRecordAndOffset record1 = EdgingRecordAndOffset.createBeginRecord(record, 0, 10, 1);
        firstInfo.add(record1);
        secondInfo.add(EdgingRecordAndOffset.createEndRecord(record1));
        EdgingRecordAndOffset record2 = EdgingRecordAndOffset.createBeginRecord(secondRecord, 0, 30, 1);
        firstInfo.add(record2);
        fourthInfo.add(EdgingRecordAndOffset.createEndRecord(record2));
        EdgingRecordAndOffset record3 = EdgingRecordAndOffset.createBeginRecord(thirdRecord, 0, 20, 1);
        firstInfo.add(record3);
        thirdInfo.add(EdgingRecordAndOffset.createEndRecord(record3));
        collector.addInfo(firstInfo, ref, false);
        collector.addInfo(secondInfo, ref, false);
        collector.addInfo(thirdInfo, ref, false);
        collector.addInfo(fourthInfo, ref, false);
        assertEquals(collector.unfilteredDepthHistogramArray, templateHistogramArray);
    }

    @Test
    public void testForCollectorWithoutData(){
        long[] templateQualHistogram =  new long[127];
        long[] templateHistogramArray = new long[11];
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        FastWgsMetricsCollector collector = new FastWgsMetricsCollector(collectWgsMetrics, 10, createIntervalList());
        assertEquals(templateHistogramArray, collector.unfilteredDepthHistogramArray);
        assertEquals(templateQualHistogram, collector.unfilteredBaseQHistogramArray);
        assertEquals(collector.basesExcludedByCapping, 0);
        assertEquals(collector.basesExcludedByOverlap, 0);
        assertEquals(collector.basesExcludedByBaseq, 0);
    }

    @Test
    public void testAddInfoWithoutOverlap(){
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        FastWgsMetricsCollector collector = new FastWgsMetricsCollector(collectWgsMetrics, 100, createIntervalList());
        AbstractLocusInfo<EdgingRecordAndOffset> firstInfo = new AbstractLocusInfo<>(sequence, 1);
        AbstractLocusInfo<EdgingRecordAndOffset> secondInfo = new AbstractLocusInfo<>(sequence, 5);
        AbstractLocusInfo<EdgingRecordAndOffset> thirdInfo = new AbstractLocusInfo<>(sequence, 6);
        AbstractLocusInfo<EdgingRecordAndOffset> fourthInfo = new AbstractLocusInfo<>(sequence, 10);
        EdgingRecordAndOffset record1 = EdgingRecordAndOffset.createBeginRecord(secondRecord, 0, 5, 1);
        firstInfo.add(record1);
        secondInfo.add(EdgingRecordAndOffset.createEndRecord(record1));
        EdgingRecordAndOffset record2 = EdgingRecordAndOffset.createBeginRecord(secondRecord, 6, 5, 1);
        thirdInfo.add(record2);
        fourthInfo.add(EdgingRecordAndOffset.createEndRecord(record2));

        collector.addInfo(firstInfo, ref, false);
        collector.addInfo(secondInfo, ref, false);
        assertEquals( collector.basesExcludedByOverlap, 0, "Excluded by overlap:");
    }

    @Test
    public void testForSimpleCigar(){
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        FastWgsMetricsCollector collector = new FastWgsMetricsCollector(collectWgsMetrics, 100, createIntervalList());
        AbstractLocusIterator sli = createReadEndsIterator(exampleSamTwoReads);
        while(sli.hasNext()) {
            AbstractLocusInfo<EdgingRecordAndOffset> info = sli.next();
            collector.addInfo(info, ref, false);
        }
        assertEquals( collector.basesExcludedByOverlap, 12, "Excluded by overlap:");

        assertEquals(collector.highQualityDepthHistogramArray[2],0);
        assertEquals(collector.highQualityDepthHistogramArray[0],84);
        assertEquals(collector.highQualityDepthHistogramArray[1],16);
    }

    @Test
    public void testForSimpleCigarNonFast(){
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        CollectWgsMetrics.WgsMetricsCollector collector = new CollectWgsMetrics.WgsMetricsCollector(collectWgsMetrics, 100, createIntervalList());
        AbstractLocusIterator sli = createSamLocusIterator(exampleSamTwoReads);
        while(sli.hasNext()) {
            AbstractLocusInfo<SamLocusIterator.RecordAndOffset> info = sli.next();
            collector.addInfo(info, ref, false);
        }
        assertEquals( collector.basesExcludedByOverlap, 12,"Excluded by overlap:");
        assertEquals(collector.highQualityDepthHistogramArray[2],0);
        assertEquals(collector.highQualityDepthHistogramArray[0],84);
        assertEquals(collector.highQualityDepthHistogramArray[1],16);
    }

    @Test
    public void testForComplicatedCigar(){
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        FastWgsMetricsCollector collector = new FastWgsMetricsCollector(collectWgsMetrics, 100, createIntervalList());
        AbstractLocusIterator sli = createReadEndsIterator(exampleSamComplexCigarTwoReads);
        while(sli.hasNext()) {
            AbstractLocusInfo<EdgingRecordAndOffset> info = sli.next();
            collector.addInfo(info, ref, false);
        }
        assertEquals( collector.basesExcludedByOverlap, 11, "Excluded by overlap:");

        assertEquals(collector.highQualityDepthHistogramArray[0],3);
        assertEquals(collector.highQualityDepthHistogramArray[1],17);
        assertEquals(collector.highQualityDepthHistogramArray[2],0);
    }

    @Test
    public void testForComplicatedCigarNonFast(){
        CollectWgsMetrics collectWgsMetrics = new CollectWgsMetrics();
        CollectWgsMetrics.WgsMetricsCollector collector = new CollectWgsMetrics.WgsMetricsCollector(collectWgsMetrics, 100, createIntervalList());
        AbstractLocusIterator sli = createSamLocusIterator(exampleSamComplexCigarTwoReads);
        while(sli.hasNext()) {
            AbstractLocusInfo<SamLocusIterator.RecordAndOffset> info = sli.next();
            collector.addInfo(info, ref, false);
        }
        assertEquals( collector.basesExcludedByOverlap, 11,"Excluded by overlap:");
        assertEquals(collector.highQualityDepthHistogramArray[0],3);
        assertEquals(collector.highQualityDepthHistogramArray[1],17);
        assertEquals(collector.highQualityDepthHistogramArray[2],0);
    }
}
