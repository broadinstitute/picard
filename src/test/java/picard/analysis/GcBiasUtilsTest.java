package picard.analysis;

import htsjdk.samtools.util.StringUtil;
import org.testng.Assert;
import org.testng.annotations.Test;

public class GcBiasUtilsTest {

    @Test
    public void testLowerCaseNoCallsAreCounted() {
        // windows that slide over the run of seven no-calls contain more than four of them and must be rejected (-1)
        final String upper = "ACGTACGTACGTACGTACGTNNNNNNNACGTACGTACGTACGTACGT";
        final int windowSize = 10;
        final int lastWindowStart = upper.length() - windowSize;

        final byte[] upperGcs = GcBiasUtils.calculateAllGcs(StringUtil.stringToBytes(upper), lastWindowStart, windowSize);
        final byte[] lowerGcs = GcBiasUtils.calculateAllGcs(StringUtil.stringToBytes(upper.replace('N', 'n')), lastWindowStart, windowSize);

        Assert.assertEquals(lowerGcs, upperGcs);
    }
}
