package picard.illumina.quality;

import htsjdk.samtools.metrics.MetricsFile;
import org.testng.Assert;
import org.testng.annotations.Test;
import picard.cmdline.CommandLineProgramTest;

import java.io.File;
import java.io.IOException;
import java.util.List;

public class CollectHiSeqXPfFailMetricsTest extends CommandLineProgramTest {
    private static final File BASECALLS_DIR = new File("testdata/picard/illumina/25T8B8B25T_hiseqx/Data/Intensities/BaseCalls");

    @Override
    public String getCommandLineProgramName() {
        return CollectHiSeqXPfFailMetrics.class.getSimpleName();
    }

    @Test
    public void testNCyclesIsHonored() throws IOException {
        final int nCycles = 10;
        final File output = new File(getTempOutputDir(), "testNCyclesIsHonored");

        final String[] args = {
                "BASECALLS_DIR=" + BASECALLS_DIR.getPath(),
                "LANE=1",
                "OUTPUT=" + output.getPath(),
                "PROB_EXPLICIT_READS=1",
                "N_CYCLES=" + nCycles
        };
        Assert.assertEquals(runPicardCommandLine(args), 0);

        final List<CollectHiSeqXPfFailMetrics.PFFailDetailedMetric> detailed =
                MetricsFile.readBeans(new File(output.getPath() + CollectHiSeqXPfFailMetrics.detailedMetricsExtension));
        Assert.assertFalse(detailed.isEmpty());
        for (final CollectHiSeqXPfFailMetrics.PFFailDetailedMetric metric : detailed) {
            Assert.assertTrue(metric.NUM_N + metric.NUM_Q_GT_TWO <= nCycles,
                    "Read classified on more than " + nCycles + " cycles: NUM_N=" + metric.NUM_N + " NUM_Q_GT_TWO=" + metric.NUM_Q_GT_TWO);
        }
    }
}
