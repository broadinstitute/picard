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

    private List<CollectHiSeqXPfFailMetrics.PFFailDetailedMetric> runWithProbExplicitReads(final String prefix, final double probExplicitReads) throws IOException {
        final File output = new File(getTempOutputDir(), prefix);
        final String[] args = {
                "BASECALLS_DIR=" + BASECALLS_DIR.getPath(),
                "LANE=1",
                "OUTPUT=" + output.getPath(),
                "PROB_EXPLICIT_READS=" + probExplicitReads
        };
        Assert.assertEquals(runPicardCommandLine(args), 0);
        return MetricsFile.readBeans(new File(output.getPath() + CollectHiSeqXPfFailMetrics.detailedMetricsExtension));
    }

    @Test
    public void testDetailedMetricsAreReproducible() throws IOException {
        final List<CollectHiSeqXPfFailMetrics.PFFailDetailedMetric> first = runWithProbExplicitReads("run1", 0.5);
        final List<CollectHiSeqXPfFailMetrics.PFFailDetailedMetric> second = runWithProbExplicitReads("run2", 0.5);

        Assert.assertFalse(first.isEmpty());
        Assert.assertEquals(second, first);
    }
}
