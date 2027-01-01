/*
 * The MIT License
 *
 * Copyright (c) 2026 The Broad Institute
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
package picard.vcf.filter;

import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import java.util.Arrays;

/**
 * Unit tests for {@link AlleleBalanceFilter}, focused on the requirement that the result must not depend on the
 * order in which the alleles of a heterozygous genotype are written (see
 * https://github.com/broadinstitute/picard/issues/2082).
 */
public class AlleleBalanceFilterTest {
    private static final Allele REF = Allele.create("A", true);
    private static final Allele ALT1 = Allele.create("G", false);
    private static final Allele ALT2 = Allele.create("T", false);

    private static final double MIN_AB = 0.2;
    private static final String PASS = null;
    private static final String FAIL = AlleleBalanceFilter.AB_FILTER;

    private static Genotype gt(final String sample, final boolean phased, final int[] ad, final Allele... alleles) {
        final GenotypeBuilder builder = new GenotypeBuilder(sample, Arrays.asList(alleles)).phased(phased);
        if (ad != null) {
            builder.AD(ad);
        }
        return builder.make();
    }

    private static VariantContext site(final Genotype... genotypes) {
        return new VariantContextBuilder("test", "chr1", 100, 100, Arrays.asList(REF, ALT1, ALT2)).genotypes(genotypes).make();
    }

    @DataProvider(name = "alleleOrderCases")
    public Object[][] alleleOrderCases() {
        // AD is always ordered by the alleles of the record (REF, ALT1, ALT2), never by the order in GT.
        final int[] refHeavy = {19, 1, 0};    // mostly REF
        final int[] alt1Heavy = {1, 19, 0};   // mostly ALT1
        final int[] alt2Heavy = {1, 0, 19};   // mostly ALT2
        final int[] alt1Only = {1, 19, 19};

        return new Object[][]{
                // Unphased REF/ALT1 hets skewed in opposite directions: pooled 20 vs 20, PASS in every GT order.
                {"0/1 + 0/1, opposite skew", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt1Heavy, REF, ALT1)), PASS},
                {"0/1 + 1/0, opposite skew", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt1Heavy, ALT1, REF)), PASS},
                {"1/0 + 0/1, opposite skew", site(gt("s1", false, refHeavy, ALT1, REF), gt("s2", false, alt1Heavy, REF, ALT1)), PASS},
                {"1/0 + 1/0, opposite skew", site(gt("s1", false, refHeavy, ALT1, REF), gt("s2", false, alt1Heavy, ALT1, REF)), PASS},

                // Phased genotypes: AD does not depend on phase, so 0|1 and 1|0 are pooled the same way.
                {"0|1 + 0|1, opposite skew", site(gt("s1", true, refHeavy, REF, ALT1), gt("s2", true, alt1Heavy, REF, ALT1)), PASS},
                {"0|1 + 1|0, opposite skew", site(gt("s1", true, refHeavy, REF, ALT1), gt("s2", true, alt1Heavy, ALT1, REF)), PASS},
                {"1|0 + 1|0, opposite skew", site(gt("s1", true, refHeavy, ALT1, REF), gt("s2", true, alt1Heavy, ALT1, REF)), PASS},
                {"0/1 + 1|0, opposite skew, mixed phase", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", true, alt1Heavy, ALT1, REF)), PASS},

                // Hets skewed in the same direction stay unbalanced (38 vs 2) whatever the GT order or phase.
                {"0/1 + 1/0, same skew", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, refHeavy, ALT1, REF)), FAIL},
                {"1/0 + 1/0, same skew", site(gt("s1", false, refHeavy, ALT1, REF), gt("s2", false, refHeavy, ALT1, REF)), FAIL},
                {"0|1 + 1|0, same skew", site(gt("s1", true, refHeavy, REF, ALT1), gt("s2", true, refHeavy, ALT1, REF)), FAIL},

                // Multi-allelic hets carrying two alternate alleles.
                {"1/2 + 1/2, opposite skew", site(gt("s1", false, alt1Heavy, ALT1, ALT2), gt("s2", false, alt2Heavy, ALT1, ALT2)), PASS},
                {"1/2 + 2/1, opposite skew", site(gt("s1", false, alt1Heavy, ALT1, ALT2), gt("s2", false, alt2Heavy, ALT2, ALT1)), PASS},
                {"2/1 + 2/1, opposite skew", site(gt("s1", false, alt1Heavy, ALT2, ALT1), gt("s2", false, alt2Heavy, ALT2, ALT1)), PASS},
                {"1|2 + 2|1, opposite skew", site(gt("s1", true, alt1Heavy, ALT1, ALT2), gt("s2", true, alt2Heavy, ALT2, ALT1)), PASS},
                {"1/2 + 2/1, same skew", site(gt("s1", false, alt1Heavy, ALT1, ALT2), gt("s2", false, alt1Heavy, ALT2, ALT1)), FAIL},

                // Hets with different allele pairs are still measured separately.
                {"0/1 + 0/2, different pairs", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt2Heavy, REF, ALT2)), FAIL},
                {"0/1 + 2/0, different pairs", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt2Heavy, ALT2, REF)), FAIL},
                {"0/1 + 1/2, different pairs", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt1Only, ALT1, ALT2)), FAIL},

                // Hom-ref and hom-var samples are not heterozygotes and never contribute.
                {"0/1 + 1/1, hom-var ignored", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt1Heavy, ALT1, ALT1)), FAIL},
                {"1/0 + 1/1, hom-var ignored", site(gt("s1", false, refHeavy, ALT1, REF), gt("s2", false, alt1Heavy, ALT1, ALT1)), FAIL},
                {"0/1 + 0/0, hom-ref ignored", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt1Heavy, REF, REF)), FAIL},
                {"0/0 + 1/1, no hets", site(gt("s1", false, refHeavy, REF, REF), gt("s2", false, alt1Heavy, ALT1, ALT1)), PASS},

                // No-calls, including partial no-calls, are skipped.
                {"0/1 + ./., no-call ignored", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt1Heavy, Allele.NO_CALL, Allele.NO_CALL)), FAIL},
                {"0/1 + ./1, partial no-call ignored", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt1Heavy, Allele.NO_CALL, ALT1)), FAIL},
                {"0/1 + 1/0 + ./., no-call ignored", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt1Heavy, ALT1, REF),
                        gt("s3", false, new int[]{0, 40, 0}, Allele.NO_CALL, Allele.NO_CALL)), PASS},

                // Hets without AD are skipped, as before.
                {"0/1 with AD + 1/0 without AD", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, null, ALT1, REF)), FAIL},
                {"0/1 + 1/0, neither with AD", site(gt("s1", false, null, REF, ALT1), gt("s2", false, null, ALT1, REF)), PASS},
                {"0/1 + 0/1 with AD + 1/0 without AD", site(gt("s1", false, refHeavy, REF, ALT1), gt("s2", false, alt1Heavy, REF, ALT1),
                        gt("s3", false, null, ALT1, REF)), PASS},

                // A group with no observed depth is not filtered, and a balance exactly equal to MIN_AB passes.
                {"0/1 + 1/0, zero depth", site(gt("s1", false, new int[]{0, 0, 0}, REF, ALT1), gt("s2", false, new int[]{0, 0, 0}, ALT1, REF)), PASS},
                {"0/1 + 1/0, balance exactly 0.2", site(gt("s1", false, new int[]{8, 2, 0}, REF, ALT1), gt("s2", false, new int[]{8, 2, 0}, ALT1, REF)), PASS},
        };
    }

    @Test(dataProvider = "alleleOrderCases")
    public void testAlleleOrderDoesNotChangeResult(final String label, final VariantContext ctx, final String expected) {
        Assert.assertEquals(new AlleleBalanceFilter(MIN_AB).filter(ctx), expected, label);
    }
}
