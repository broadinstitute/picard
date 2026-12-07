package picard.analysis;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.util.Arrays;

import org.testng.Assert;
import org.testng.annotations.Test;

import htsjdk.samtools.metrics.MetricsFile;
import picard.cmdline.CommandLineProgramTest;
import picard.util.RExecutor;

public class CollectBaseDistributionByCycleTest extends CommandLineProgramTest {
    private static final File TEST_DATA_DIR = new File("testdata/picard/sam/BaseDistributionByCycle/");

    public String getCommandLineProgramName() {
        return CollectBaseDistributionByCycle.class.getSimpleName();
    }

    @Test
    public void test() throws IOException {
        final File input = new File(TEST_DATA_DIR, "input.sam");
        final File outfile   = File.createTempFile("test", ".basedistributionbycycle");
        final File pdf   = File.createTempFile("test", ".pdf");
        outfile.deleteOnExit();
        pdf.deleteOnExit();
    
        final String[] args = new String[] {
            "INPUT="  + input.getAbsolutePath(),
            "OUTPUT=" + outfile.getAbsolutePath(),
            "CHART=" + pdf.getAbsolutePath()
        };

        Assert.assertEquals(runPicardCommandLine(args), 0);

        final MetricsFile<BaseDistributionByCycleMetrics, Comparable<?>> output = new MetricsFile<BaseDistributionByCycleMetrics, Comparable<?>>();
        output.read(new FileReader(outfile));

        Assert.assertEquals(output.getMetrics().size(), 9);
        
        for (final BaseDistributionByCycleMetrics metrics : output.getMetrics()) {
            switch(metrics.CYCLE) {
                case 1:
                case 4:
                case 8:
                    Assert.assertEquals(metrics.PCT_A, 0);
                    Assert.assertEquals(metrics.PCT_C, 100);
                    Assert.assertEquals(metrics.PCT_G, 0);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
                case 2:
                case 3:
                    Assert.assertEquals(metrics.PCT_A, 100);
                    Assert.assertEquals(metrics.PCT_C, 0);
                    Assert.assertEquals(metrics.PCT_G, 0);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
                case 5:
                    Assert.assertEquals(metrics.PCT_A, 66.666667);
                    Assert.assertEquals(metrics.PCT_C, 33.333333);
                    Assert.assertEquals(metrics.PCT_G, 0);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
                case 6:
                    Assert.assertEquals(metrics.PCT_A, 33.333333);
                    Assert.assertEquals(metrics.PCT_C, 66.666667);
                    Assert.assertEquals(metrics.PCT_G, 0);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
                case 7:
                    Assert.assertEquals(metrics.PCT_A, 33.333333);
                    Assert.assertEquals(metrics.PCT_C, 0);
                    Assert.assertEquals(metrics.PCT_G, 66.666667);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
                case 9:
                    Assert.assertEquals(metrics.PCT_A, 0);
                    Assert.assertEquals(metrics.PCT_C, 0);
                    Assert.assertEquals(metrics.PCT_G, 100);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
            }
        }

        Assert.assertTrue(pdf.length() > 0, "PDF file was not created");
    }

    @Test
    public void testNoChart() throws IOException {
        final File input = new File(TEST_DATA_DIR, "input.sam");
        final File outfile   = File.createTempFile("test", ".basedistributionbycycle");
        final File pdf   = File.createTempFile("test", ".pdf");
        outfile.deleteOnExit();
        pdf.deleteOnExit();
    
        final String[] args = new String[] {
            "INPUT="  + input.getAbsolutePath(),
            "OUTPUT=" + outfile.getAbsolutePath(),
        };

        Assert.assertEquals(runPicardCommandLine(args), 0);

        final MetricsFile<BaseDistributionByCycleMetrics, Comparable<?>> output = new MetricsFile<BaseDistributionByCycleMetrics, Comparable<?>>();
        output.read(new FileReader(outfile));

        Assert.assertEquals(output.getMetrics().size(), 9);
        
        for (final BaseDistributionByCycleMetrics metrics : output.getMetrics()) {
            switch(metrics.CYCLE) {
                case 1:
                case 4:
                case 8:
                    Assert.assertEquals(metrics.PCT_A, 0);
                    Assert.assertEquals(metrics.PCT_C, 100);
                    Assert.assertEquals(metrics.PCT_G, 0);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
                case 2:
                case 3:
                    Assert.assertEquals(metrics.PCT_A, 100);
                    Assert.assertEquals(metrics.PCT_C, 0);
                    Assert.assertEquals(metrics.PCT_G, 0);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
                case 5:
                    Assert.assertEquals(metrics.PCT_A, 66.666667);
                    Assert.assertEquals(metrics.PCT_C, 33.333333);
                    Assert.assertEquals(metrics.PCT_G, 0);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
                case 6:
                    Assert.assertEquals(metrics.PCT_A, 33.333333);
                    Assert.assertEquals(metrics.PCT_C, 66.666667);
                    Assert.assertEquals(metrics.PCT_G, 0);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
                case 7:
                    Assert.assertEquals(metrics.PCT_A, 33.333333);
                    Assert.assertEquals(metrics.PCT_C, 0);
                    Assert.assertEquals(metrics.PCT_G, 66.666667);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
                case 9:
                    Assert.assertEquals(metrics.PCT_A, 0);
                    Assert.assertEquals(metrics.PCT_C, 0);
                    Assert.assertEquals(metrics.PCT_G, 100);
                    Assert.assertEquals(metrics.PCT_T, 0);
                    Assert.assertEquals(metrics.PCT_N, 0);
                    break;
            }
        }

        Assert.assertEquals(pdf.length(), 0);
    }

    @Test
    public void testBaseClasses() throws IOException {
        // A, C, G and T, then bases counted as N: N, IUPAC codes and '='
        // (the SAM reader upper-cases bases and turns '.' into N before the tool sees them)
        final String bases = "AACCGGTTNRYKM=";
        final File input = File.createTempFile("bases", ".sam");
        final File outfile = File.createTempFile("test", ".basedistributionbycycle");
        input.deleteOnExit();
        outfile.deleteOnExit();
        Files.write(input.toPath(), Arrays.asList(
                "@HD\tVN:1.6\tSO:unsorted",
                "@SQ\tSN:chr1\tLN:1000",
                "r1\t0\tchr1\t1\t60\t" + bases.length() + "M\t*\t0\t0\t" + bases + "\t" + "I".repeat(bases.length()),
                "r2\t16\tchr1\t1\t60\t" + bases.length() + "M\t*\t0\t0\t" + bases + "\t" + "I".repeat(bases.length())));

        Assert.assertEquals(runPicardCommandLine(new String[]{"INPUT=" + input.getAbsolutePath(), "OUTPUT=" + outfile.getAbsolutePath()}), 0);

        final MetricsFile<BaseDistributionByCycleMetrics, Comparable<?>> output = new MetricsFile<>();
        output.read(new FileReader(outfile));
        Assert.assertEquals(output.getMetrics().size(), bases.length());

        // r1 is read forward, r2 (negative strand) from its last base, so each cycle sees bases[c-1] and bases[length-c]
        for (final BaseDistributionByCycleMetrics metrics : output.getMetrics()) {
            final int cycle = metrics.CYCLE;
            final double[] expected = new double[5];
            expected[baseClass(bases.charAt(cycle - 1))] += 50;
            expected[baseClass(bases.charAt(bases.length() - cycle))] += 50;
            Assert.assertEquals(new double[]{metrics.PCT_A, metrics.PCT_C, metrics.PCT_G, metrics.PCT_T, metrics.PCT_N}, expected, "cycle " + cycle);
        }
    }

    private static int baseClass(final char base) {
        switch (Character.toUpperCase(base)) {
            case 'A': return 0;
            case 'C': return 1;
            case 'G': return 2;
            case 'T': return 3;
            default: return 4;
        }
    }

    @Test
    public void testFailureGatkLiteDocker() throws IOException {
        final PrintStream stderr = System.err;
        final String gatkLiteDockerProperty = System.getProperty(RExecutor.GATK_LITE_DOCKER_ENV_VAR);

        try {
            final ByteArrayOutputStream stderrCapture = new ByteArrayOutputStream();
            System.setErr(new PrintStream(stderrCapture));

            System.setProperty(RExecutor.GATK_LITE_DOCKER_ENV_VAR, "true");

            final File input = new File(TEST_DATA_DIR, "input.sam");
            final File outfile   = File.createTempFile("test", ".basedistributionbycycle");
            final File pdf   = File.createTempFile("test", ".pdf");
            outfile.deleteOnExit();
            pdf.deleteOnExit();
            final String[] args = new String[] {
                    "INPUT="  + input.getAbsolutePath(),
                    "OUTPUT=" + outfile.getAbsolutePath(),
                    "CHART=" + pdf.getAbsolutePath()
            };
            Assert.assertEquals(runPicardCommandLine(args), 1);

            Assert.assertEquals(pdf.length(), 0);

            Assert.assertTrue(stderrCapture.toString().contains("The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image."));      
        }
        finally {
            System.setErr(stderr);
            if(gatkLiteDockerProperty != null) {
                System.setProperty(RExecutor.GATK_LITE_DOCKER_ENV_VAR, gatkLiteDockerProperty);
            }
            else{
                System.clearProperty(RExecutor.GATK_LITE_DOCKER_ENV_VAR);
            } 
        }
    }
}
