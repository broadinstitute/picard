package picard.fingerprint;

import htsjdk.samtools.metrics.MetricsFile;
import org.testng.Assert;
import org.testng.annotations.Test;
import picard.cmdline.CommandLineProgramTest;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

/**
 * Created by farjoun on 12/6/17.
 */
public class ClusterCrosscheckMetricsTest extends CommandLineProgramTest {

    @Override
    public String getCommandLineProgramName() {
        return ClusterCrosscheckMetrics.class.getSimpleName();
    }

    private final File TEST_DIR = new File("testdata/picard/fingerprint/");
    private final File HAPLOTYPE_MAP = new File(TEST_DIR, "Homo_sapiens_assembly19.haplotype_database.subset.txt");

    private final File NA12891_r1_sam = new File(TEST_DIR, "NA12891.over.fingerprints.r1.sam");
    private final File NA12891_r2_sam = new File(TEST_DIR, "NA12891.over.fingerprints.r2.sam");
    private final File NA12892_r1_sam = new File(TEST_DIR, "NA12892.over.fingerprints.r1.sam");
    private final File NA12892_r2_sam = new File(TEST_DIR, "NA12892.over.fingerprints.r2.sam");


    @Test
    public void testSimpleCluster() throws IOException {

        File metrics = File.createTempFile("Fingerprinting", "NA1291_and_NA12892.RG.crosscheck_metrics");
        metrics.deleteOnExit();

        final String[] args = new String[]{
                "INPUT=" + NA12891_r1_sam.getAbsolutePath(),
                "INPUT=" + NA12892_r1_sam.getAbsolutePath(),
                "INPUT=" + NA12891_r2_sam.getAbsolutePath(),
                "INPUT=" + NA12892_r2_sam.getAbsolutePath(),
                "OUTPUT=" + metrics.getAbsolutePath(),
                "HAPLOTYPE_MAP=" + HAPLOTYPE_MAP,
                "LOD_THRESHOLD=" + -2.0,
                "CROSSCHECK_BY=FILE",
                "EXPECT_ALL_GROUPS_TO_MATCH=false"
        };

        final CrosscheckFingerprints crossChecker = new CrosscheckFingerprints();
        Assert.assertEquals(crossChecker.instanceMain(args), 0);

        File clusteredMetrics = File.createTempFile("Fingerprinting", "NA1291_and_NA12892.RG.clustered_crosscheck_metrics");
        clusteredMetrics.deleteOnExit();

        final String[] clusterArgs = new String[]{
                "INPUT=" + metrics.getAbsolutePath(),
                "OUTPUT=" + clusteredMetrics.getAbsolutePath(),
                "LOD_THRESHOLD=1.5"
        };

        final ClusterCrosscheckMetrics crosscheckerClusterer = new ClusterCrosscheckMetrics();
        Assert.assertEquals(crosscheckerClusterer.instanceMain(clusterArgs), 0);

        final MetricsFile<ClusteredCrosscheckMetric, Comparable<?>> metricsOutput = new MetricsFile<>();
        metricsOutput.read(new FileReader(clusteredMetrics));

        Assert.assertEquals(metricsOutput.getMetrics().size(),8);
        metricsOutput.getMetrics().forEach(m->Assert.assertEquals(m.CLUSTER_SIZE, (Integer) 2));

        final Map<String, Integer> clusterMap = new HashMap<>();

        metricsOutput.getMetrics().forEach(m -> {
            if (!clusterMap.containsKey(m.LEFT_SAMPLE)) {
                clusterMap.put(m.LEFT_SAMPLE, m.CLUSTER);
            } else {
                Assert.assertEquals(clusterMap.get(m.LEFT_SAMPLE), m.CLUSTER);
            }
            if (!clusterMap.containsKey(m.RIGHT_SAMPLE)) {
                clusterMap.put(m.RIGHT_SAMPLE, m.CLUSTER);
            } else {
                Assert.assertEquals(clusterMap.get(m.RIGHT_SAMPLE), m.CLUSTER);
            }
        });
    }

    @Test
    public void testRowsKeepInputOrder() throws IOException {
        // One cluster {A, B}: every pairwise row is kept, in the order of the input file.
        final String[][] pairs = {{"A", "A"}, {"A", "B"}, {"B", "A"}, {"B", "B"}};
        final MetricsFile<CrosscheckMetric, Comparable<?>> input = new MetricsFile<>();
        for (final String[] pair : pairs) {
            final CrosscheckMetric metric = new CrosscheckMetric();
            metric.LEFT_GROUP_VALUE = pair[0];
            metric.RIGHT_GROUP_VALUE = pair[1];
            metric.LEFT_SAMPLE = pair[0];
            metric.RIGHT_SAMPLE = pair[1];
            metric.RESULT = CrosscheckMetric.FingerprintResult.EXPECTED_MATCH;
            metric.DATA_TYPE = CrosscheckMetric.DataType.SAMPLE;
            metric.LOD_SCORE = 10.0;
            input.addMetric(metric);
        }
        final File inputFile = File.createTempFile("ClusterCrosscheckMetricsTest", ".crosscheck_metrics");
        inputFile.deleteOnExit();
        input.write(inputFile);
        final File outputFile = File.createTempFile("ClusterCrosscheckMetricsTest", ".clustered_crosscheck_metrics");
        outputFile.deleteOnExit();

        Assert.assertEquals(runPicardCommandLine(new String[]{
                "INPUT=" + inputFile.getAbsolutePath(),
                "OUTPUT=" + outputFile.getAbsolutePath()}), 0);

        final MetricsFile<ClusteredCrosscheckMetric, Comparable<?>> output = new MetricsFile<>();
        try (FileReader reader = new FileReader(outputFile)) {
            output.read(reader);
        }
        final List<String> actualPairs = output.getMetrics().stream()
                .map(m -> m.LEFT_GROUP_VALUE + "-" + m.RIGHT_GROUP_VALUE)
                .collect(Collectors.toList());
        Assert.assertEquals(actualPairs, Arrays.asList("A-A", "A-B", "B-A", "B-B"));
    }
}
