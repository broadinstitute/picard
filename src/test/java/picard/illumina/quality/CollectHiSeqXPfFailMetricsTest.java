package picard.illumina.quality;

import htsjdk.samtools.metrics.MetricsFile;
import org.apache.commons.io.FileUtils;
import org.testng.Assert;
import org.testng.annotations.Test;
import picard.cmdline.CommandLineProgramTest;

import java.io.File;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.FileReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.file.Files;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

public class CollectHiSeqXPfFailMetricsTest extends CommandLineProgramTest {
    private static final File TEST_DATA_DIR = new File("testdata/picard/illumina/25T8B8B25T_hiseqx/Data");
    private static final int TEMPLATE_CYCLES = 24; // the tool classifies the first 24 cycles

    @Override
    public String getCommandLineProgramName() {
        return CollectHiSeqXPfFailMetrics.class.getSimpleName();
    }

    @Test
    public void testNoCallsAreCountedAsNs() throws IOException {
        // Make the first cluster of tile 1101 a no-call (BCL byte 0) in every cycle the tool reads.
        final File dataDir = new File(Files.createTempDirectory("CollectHiSeqXPfFailMetricsTest").toFile(), "Data");
        dataDir.getParentFile().deleteOnExit();
        FileUtils.copyDirectory(TEST_DATA_DIR, dataDir);
        final File laneDir = new File(dataDir, "Intensities/BaseCalls/L001");
        for (int cycle = 1; cycle <= TEMPLATE_CYCLES; cycle++) {
            setFirstClusterToNoCall(new File(laneDir, "C" + cycle + ".1/s_1_1101.bcl.gz"));
        }

        final File output = new File(dataDir.getParentFile(), "output");
        final String[] args = {
                "BASECALLS_DIR=" + new File(dataDir, "Intensities/BaseCalls").getAbsolutePath(),
                "OUTPUT=" + output.getAbsolutePath(),
                "LANE=1",
                "PROB_EXPLICIT_READS=1"
        };
        Assert.assertEquals(runPicardCommandLine(args), 0);

        final MetricsFile<CollectHiSeqXPfFailMetrics.PFFailDetailedMetric, ?> detailed = new MetricsFile<>();
        try (FileReader reader = new FileReader(output.getAbsolutePath() + CollectHiSeqXPfFailMetrics.detailedMetricsExtension)) {
            detailed.read(reader);
        }
        final CollectHiSeqXPfFailMetrics.PFFailDetailedMetric noCallCluster = detailed.getMetrics().get(0);
        Assert.assertEquals(noCallCluster.TILE.intValue(), 1101);
        Assert.assertEquals(noCallCluster.NUM_N, TEMPLATE_CYCLES);
        Assert.assertEquals(noCallCluster.CLASSIFICATION, CollectHiSeqXPfFailMetrics.ReadClassifier.PfFailReason.MISALIGNED);
    }

    /** A BCL file is a 4-byte little-endian cluster count followed by one byte per cluster; 0 means no-call. */
    private static void setFirstClusterToNoCall(final File bcl) throws IOException {
        final byte[] bytes;
        try (InputStream in = new GZIPInputStream(new FileInputStream(bcl))) {
            bytes = in.readAllBytes();
        }
        bytes[4] = 0;
        try (OutputStream out = new GZIPOutputStream(new FileOutputStream(bcl))) {
            out.write(bytes);
        }
    }
}
