/*
 * The MIT License
 *
 * Copyright (c) 2014 The Broad Institute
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

import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.CollectionUtil;
import htsjdk.samtools.util.ListMap;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFFileReader;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;
import picard.PicardException;
import picard.vcf.VcfTestUtils;

import java.io.File;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.util.Set;
import java.util.SortedSet;
import java.util.TreeSet;

/**
 * Tests for VCF filtration
 */
public class TestFilterVcf {
    private final File TEST_DATA_DIR=new File("testdata/picard/vcf/filter/");
    private final File INPUT = new File(TEST_DATA_DIR,"testFiltering.vcf");
    private final File BAD_INPUT = new File(TEST_DATA_DIR, "testFilteringNoSeqDictionary.vcf");
    private final File SITES_ONLY_INPUT = new File(TEST_DATA_DIR, "testFilteringSitesOnly.vcf");


    @DataProvider(name="goodInputVcfs")
    public Object[][] goodInputVcfs(){
        return new Object[][]{
                {INPUT},
                {SITES_ONLY_INPUT}
        };
    }


    /* write content of javascript in the returned file */
    private File quickJavascriptFilter(final String content) throws Exception {
        final File out = File.createTempFile("jsfilter", ".js");
        out.deleteOnExit();
        try (final PrintWriter pw = new PrintWriter(out)) {
            pw.println(content);
        }
        return out;
    }

    @Test(dataProvider = "goodInputVcfs")
    public void testJavaScript(final File input) throws Exception {
        final File out = VcfTestUtils.createTemporaryIndexedFile("filterVcfTestJS.", ".vcf");
        final FilterVcf filterer = new FilterVcf();
        filterer.INPUT = input;
        filterer.OUTPUT = out;
        filterer.JAVASCRIPT_FILE = quickJavascriptFilter("variant.getStart()%5 != 0");

        final int retval = filterer.doWork();
        Assert.assertEquals(retval, 0);

        //count the number of reads
        final int expectedNumber = 4;
        int count = 0;
        VCFFileReader in = new VCFFileReader(filterer.OUTPUT, false);
        CloseableIterator<VariantContext> iter = in.iterator();
        while (iter.hasNext()) {
            final VariantContext ctx = iter.next();
            count += (ctx.isFiltered() ? 1 : 0);
        }
        iter.close();
        in.close();
        Assert.assertEquals(count, expectedNumber);
    }

    /**
     * Returns a sorted copy of the supplied set, for safer comparison.
     */
    <T extends Comparable> SortedSet<T> sorted(Set<T> in) {
        return new TreeSet<>(in);
    }

    /**
     * Tests that all records get PASS set as their filter when extreme values are used for filtering.
     */
    @Test(dataProvider = "goodInputVcfs")
    public void testNoFiltering(final File input) throws Exception {
        final File out = testFiltering(input, ".vcf.gz", 0, 0, 0, Double.MAX_VALUE);
        final VCFFileReader in = new VCFFileReader(out, false);
        for (final VariantContext ctx : in) {
            if (!ctx.filtersWereApplied() || ctx.isFiltered()) {
                Assert.fail("Context should not have been filtered: " + ctx.toString());
            }
        }
        in.close();
    }

    /**
     * Tests that sites with a het allele balance < 0.4 are marked as filtered out.
     */
    @Test
    public void testAbFiltering() throws Exception {
        final Set<String> fails = CollectionUtil.makeSet("tf2", "rs28566954", "rs28548431");
        final File out = testFiltering(INPUT, ".vcf.gz", 0.4, 0, 0, Double.MAX_VALUE);
        final ListMap<String, String> filters = slurpFilters(out);
        Assert.assertEquals(sorted(filters.keySet()), sorted(fails), "Failed sites did not match expected set of failed sites.");
    }

    /**
     * Tests that genotypes with DP < 18 are marked as failed, but not >= 18.
     */
    @Test
    public void testDpFiltering() throws Exception {
        final Set<String> fails = CollectionUtil.makeSet("rs71509448", "rs71628926", "rs13302979", "rs2710876");
        final File out = testFiltering(INPUT, ".vcf.gz", 0, 18, 0, Double.MAX_VALUE);
        final ListMap<String, String> filters = slurpFilters(out);
        Assert.assertEquals(sorted(filters.keySet()), sorted(fails), "Failed sites did not match expected set of failed sites.");
    }

    /**
     * Tests that genotypes with DP < 18 are marked as failed, but not >= 18.
     */
    @Test
    public void testDpFilteringToVcf() throws Exception {
        final Set<String> fails = CollectionUtil.makeSet("rs71509448", "rs71628926", "rs13302979", "rs2710876");
        final File out = testFiltering(INPUT, ".vcf", 0, 18, 0, Double.MAX_VALUE);
        final ListMap<String, String> filters = slurpFilters(out);
        Assert.assertEquals(sorted(filters.keySet()), sorted(fails), "Failed sites did not match expected set of failed sites.");
    }

    /**
     * Tests that genotypes with low GQ are filtered appropriately.
     */
    @Test
    public void testGqFiltering() throws Exception {
        final Set<String> fails = CollectionUtil.makeSet("rs71509448"); // SNP with GQ=21; lowest GQ in file

        {
            final File out = testFiltering(INPUT, ".vcf.gz", 0, 0, 20, Double.MAX_VALUE);
            final ListMap<String, String> filters = slurpFilters(out);
            Assert.assertEquals(filters.size(), 0, "Should not have filtered sites: " + filters);
        }
        {
            final File out = testFiltering(INPUT, ".vcf.gz", 0, 0, 21, Double.MAX_VALUE);
            final ListMap<String, String> filters = slurpFilters(out);
            Assert.assertEquals(filters.size(), 0, "Should not have filtered sites: " + filters);
        }
        {
            final File out = testFiltering(INPUT, ".vcf.gz", 0, 0, 22, Double.MAX_VALUE);
            final ListMap<String, String> filters = slurpFilters(out);
            Assert.assertEquals(sorted(filters.keySet()), sorted(fails), "Failed sites did not match expected set of failed sites.");
        }
    }

    /**
     * Tests that genotypes with DP < 18 are marked as failed, but not >= 18.
     */
    @Test(dataProvider = "goodInputVcfs")
    public void testFsFiltering(final File input) throws Exception {
        final Set<String> fails = CollectionUtil.makeSet("rs13303033", "rs28548431", "rs2799066");
        final File out = testFiltering(input, ".vcf.gz", 0, 0, 0, 5.0d);
        final ListMap<String, String> filters = slurpFilters(out);
        Assert.assertEquals(sorted(filters.keySet()), sorted(fails), "Failed sites did not match expected set of failed sites.");
    }

    @Test
    public void testCombinedFiltering() throws Exception {
        final TreeSet<String> fails = new TreeSet<String>(CollectionUtil.makeSet("rs13302979", "rs13303033", "rs2710876", "rs2799066", "rs28548431", "rs28566954", "rs71509448", "rs71628926", "tf2"));
        final File out = testFiltering(INPUT, ".vcf.gz", 0.4, 18, 22, 5.0d);
        final ListMap<String, String> filters = slurpFilters(out);
        Assert.assertEquals(new TreeSet<String>(filters.keySet()), fails, "Failed sites did not match expected set of failed sites.");
    }

    /**
     * Utility method that takes a a VCF and a set of parameters and filters the VCF.
     */
    private File testFiltering(final File vcf, final String outputExtension, final double minAb, final int minDp, final int minGq, final double maxFs) throws Exception {
        final File out = VcfTestUtils.createTemporaryIndexedFile("filterVcfTest.", outputExtension);

        final FilterVcf filterer = new FilterVcf();
        filterer.CREATE_INDEX = true;
        filterer.INPUT = vcf;
        filterer.OUTPUT = out;
        filterer.MIN_AB = minAb;
        filterer.MIN_DP = minDp;
        filterer.MIN_GQ = minGq;
        filterer.MAX_FS = maxFs;

        final int retval = filterer.doWork();
        if (retval != 0) {
            throw new PicardException("Return value non-zero: " + retval);
        }

        return out;
    }

    /**
     * Heterozygotes that carry the same pair of alleles are biologically equivalent whichever order the alleles are
     * written in, and whether or not the genotype is phased. Allele-balance filtering must pool their allele depths
     * the same way, so the FILTER decision cannot depend on the order of alleles in the GT field.
     * See https://github.com/broadinstitute/picard/issues/2082
     *
     * Each row is one site: REF, ALT, and one "GT:AD" entry per sample. AD is ordered by the alleles of the record.
     */
    @DataProvider(name = "alleleBalanceGenotypeOrder")
    public Object[][] alleleBalanceGenotypeOrder() {
        return new Object[][]{
                // Issue #2082: both samples 0/1 passes; writing the second as 1/0 must give the same result.
                {"unphased 0/1 + 0/1", "A", "G", new String[]{"0/1:19,1", "0/1:1,19"}, "PASS"},
                {"unphased 0/1 + 1/0", "A", "G", new String[]{"0/1:19,1", "1/0:1,19"}, "PASS"},
                {"unphased 1/0 + 1/0", "A", "G", new String[]{"1/0:19,1", "1/0:1,19"}, "PASS"},

                // Phased genotypes carry the same allele depths, so 0|1 and 1|0 are pooled as well.
                {"phased 0|1 + 0|1", "A", "G", new String[]{"0|1:19,1", "0|1:1,19"}, "PASS"},
                {"phased 0|1 + 1|0", "A", "G", new String[]{"0|1:19,1", "1|0:1,19"}, "PASS"},

                // Samples skewed towards the same allele must still fail, in either order.
                {"unphased 0/1 + 1/0, same skew", "A", "G", new String[]{"0/1:19,1", "1/0:19,1"}, "AlleleBalance"},

                // Multi-allelic hets with two alternate alleles.
                {"multi-allelic 1/2 + 1/2", "A", "G,T", new String[]{"1/2:1,19,1", "1/2:1,1,19"}, "PASS"},
                {"multi-allelic 1/2 + 2/1", "A", "G,T", new String[]{"1/2:1,19,1", "2/1:1,1,19"}, "PASS"},
                {"multi-allelic 2/1 + 2/1", "A", "G,T", new String[]{"2/1:1,19,1", "2/1:1,1,19"}, "PASS"},
                {"multi-allelic 1/2 + 2/1, same skew", "A", "G,T", new String[]{"1/2:1,19,1", "2/1:1,19,1"}, "AlleleBalance"},

                // A heterozygote whose AD is missing (".") is skipped, as before; the remaining 0/1 is unbalanced.
                {"missing AD on 1/0 sample", "A", "G", new String[]{"0/1:19,1", "1/0:."}, "AlleleBalance"},
                {"missing AD on third sample", "A", "G", new String[]{"0/1:19,1", "0/1:1,19", "1/0:."}, "PASS"},

                // No-calls, hom-ref and hom-var samples do not contribute allele depths.
                {"no-call sample ignored", "A", "G", new String[]{"0/1:19,1", "./.:1,19", "1/0:1,19"}, "PASS"},
                {"hom-var sample ignored", "A", "G", new String[]{"0/1:19,1", "1/1:1,19"}, "AlleleBalance"},
                {"hom-ref sample ignored", "A", "G", new String[]{"1/0:19,1", "0/0:1,19"}, "AlleleBalance"},
        };
    }

    @Test(dataProvider = "alleleBalanceGenotypeOrder")
    public void testAlleleBalanceIgnoresUnphasedGenotypeAlleleOrder(final String label, final String ref, final String alt,
                                                                   final String[] samples, final String expected) throws Exception {
        final File input = writeAlleleBalanceVcf(ref, alt, samples);
        final String filter = siteFilter(filterAlleleBalance(input, 0.2));
        Assert.assertEquals(filter, expected, label + ": unexpected FILTER value with MIN_AB=0.2.");
    }

    private File writeAlleleBalanceVcf(final String ref, final String alt, final String[] samples) throws Exception {
        final File vcf = File.createTempFile("alleleBalanceOrder.", ".vcf");
        vcf.deleteOnExit();
        try (final PrintWriter pw = new PrintWriter(vcf)) {
            pw.println("##fileformat=VCFv4.2");
            pw.println("##contig=<ID=chr1,length=1000>");
            pw.println("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">");
            pw.println("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">");
            pw.println("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">");
            pw.println("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">");
            final StringBuilder header = new StringBuilder("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
            final StringBuilder row = new StringBuilder("chr1\t100\trsAbOrder\t" + ref + "\t" + alt + "\t60\tPASS\t.\tGT:AD:DP:GQ");
            for (int i = 0; i < samples.length; i++) {
                header.append("\tSample").append(i + 1);
                row.append("\t").append(samples[i]).append(":20:60");
            }
            pw.println(header);
            pw.println(row);
        }
        return vcf;
    }

    private File filterAlleleBalance(final File input, final double minAb) throws Exception {
        final File out = File.createTempFile("alleleBalanceOrderOut.", ".vcf");
        out.deleteOnExit();
        final FilterVcf filterer = new FilterVcf();
        filterer.CREATE_INDEX = false;
        filterer.INPUT = input;
        filterer.OUTPUT = out;
        filterer.MIN_AB = minAb;
        final int retval = filterer.doWork();
        if (retval != 0) {
            throw new PicardException("Return value non-zero: " + retval);
        }
        return out;
    }

    private String siteFilter(final File vcf) {
        final VCFFileReader in = new VCFFileReader(vcf, false);
        String filter = null;
        for (final VariantContext ctx : in) {
            filter = ctx.isNotFiltered() ? "PASS" : String.join(";", ctx.getFilters());
        }
        in.close();
        return filter;
    }

    /**
     * Tests that attempting to write to an uncompressed vcf fails if the input has no sequence dictionary
     */
    @Test(expectedExceptions = PicardException.class)
    public void testFilteringToVcfWithNoSequenceDictionary() throws Exception {
        final File out = File.createTempFile("filterVcfTest.", ".vcf");
        out.deleteOnExit();

        final FilterVcf filterer = new FilterVcf();
        filterer.CREATE_INDEX = true;
        filterer.INPUT = BAD_INPUT;
        filterer.OUTPUT = out;
        filterer.MIN_AB = 0;
        filterer.MIN_DP = 18;
        filterer.MIN_GQ = 0;
        filterer.MAX_FS = Double.MAX_VALUE;

        filterer.doWork();
    }

    @DataProvider(name = "trueFalse")
    private Object[][] trueFalse() {
        return new Object[][]{{true}, {false}};
    }

    /**
     * Tests that attempting to create no index works
     */
    @Test(dataProvider = "trueFalse")
    public void testFilteringWithoutIndexing(boolean createIndex) throws Exception {
        final File out = File.createTempFile("filterVcfTest.", ".vcf");
        out.deleteOnExit();
        final File out_idx = new File(out.getPath() + ".idx");
        out_idx.deleteOnExit();

        final FilterVcf filterer = new FilterVcf();
        filterer.CREATE_INDEX = createIndex;
        filterer.INPUT = INPUT;
        filterer.OUTPUT = out;
        filterer.MIN_AB = 0;
        filterer.MIN_DP = 18;
        filterer.MIN_GQ = 0;
        filterer.MAX_FS = Double.MAX_VALUE;

        filterer.doWork();

         Assert.assertEquals(out_idx.exists(), createIndex);
    }


    /**
     * Consumes a VCF and returns a ListMap where each they keys are the IDs of filtered out sites and the values are the set of filters.
     */
    private ListMap<String, String> slurpFilters(final File vcf) {
        final ListMap<String, String> map = new ListMap<>();
        final VCFFileReader in = new VCFFileReader(vcf, false);
        for (final VariantContext ctx : in) {
            if (ctx.isNotFiltered()) continue;
            for (final String filter : ctx.getFilters()) {
                map.add(ctx.getID(), filter);
            }
        }
        in.close();
        return map;
    }
}
