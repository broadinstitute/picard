package picard.analysis.replicates;

import org.testng.Assert;
import org.testng.annotations.Test;

public class IndependentReplicateMetricTest {

    @Test
    public void testReplicationRateFromReplicateSetsCountsTriples() {
        // 1 double, 2 triples and 2 sets of 4: 2 + 6 + 8 reads in 5 sets, so 16 - 5 = 11 replicates out of 20 reads.
        final IndependentReplicateMetric metric = new IndependentReplicateMetric();
        metric.nTotalReads = 20;
        metric.nDuplicateSets = 5;
        metric.nExactlyDouble = 1;
        metric.nExactlyTriple = 2;
        metric.nReadsInBigSets = 8;

        metric.calculateDerivedFields();

        Assert.assertEquals(metric.replicationRateFromReplicateSets, 11 / 20.0);
    }
}
