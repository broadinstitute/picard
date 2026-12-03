package picard.illumina.parser.readers;

import htsjdk.samtools.util.RuntimeIOException;
import org.testng.Assert;
import org.testng.annotations.Test;
import picard.PicardException;
import picard.illumina.parser.BclData;

import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.FilterInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

public class CbclReaderTest {

    private static final File TestDataDir = new File("testdata/picard/illumina/readerTests/cbcls");
    private static final File PASSING_CBCL_C1_1 = new File(TestDataDir + "/C1.1", "L001_1.cbcl");
    private static final File PASSING_CBCL_C2_1 = new File(TestDataDir + "/C2.1", "L001_1.cbcl");
    private static final File CBCL_WITH_EMPTY_TILE = new File(TestDataDir + "/C3.1", "L001_1.cbcl");
    private static final File TILE_1101_FILTER = new File(TestDataDir, "tile_1101.filter");

    private static final char[] expectedBases = new char[]{
            'G', 'G', 'C', 'C', 'G', 'A', 'A', 'G'
    };

    private static final int[] expectedQuals = new int[]{
            37, 37, 37, 37, 37, 37, 37, 12
    };

    @Test
    public void testReadValidFile() {
        final Map<Integer, File> filters = new HashMap<>();
        filters.put(1101, TILE_1101_FILTER);
        final LocsFileReader locsFileReader = new LocsFileReader(new File("testdata/picard/illumina/readerTests/s_1_6.locs"));
        final List<AbstractIlluminaPositionFileReader.PositionInfo> locs = locsFileReader.toList();
        final CbclReader reader = new CbclReader(Arrays.asList(PASSING_CBCL_C1_1, PASSING_CBCL_C2_1),
                filters, new int[]{2}, 1101, locs, new int[]{1, 2});

        int i = 0;
        while (reader.hasNext()) {
            final BclData bv = reader.next();
            for (int cluster = 0; cluster < bv.bases.length; cluster++) {
                for (int cycle = 0; cycle < bv.bases[cluster].length; cycle++) {
                    final String actual = new String(new byte[]{bv.bases[cluster][cycle]});
                    final String expected = new String(new char[]{expectedBases[i]});
                    Assert.assertEquals(actual, expected, "For cluster " + cluster + " cycle " + cycle + ",");
                    Assert.assertEquals(bv.qualities[cluster][cycle], expectedQuals[i], "For cluster " + cluster + " cycle " + cycle + ",");
                    i++;
                }
            }
        }
        Assert.assertEquals(i, expectedBases.length);
        reader.close();
    }

    @Test
    public void testHeaderClosesStreamForAbsentTile() {
        final int[] openStreams = {0};
        try (final CbclReader reader = new CbclReader(Collections.singletonList(PASSING_CBCL_C1_1),
                Collections.singletonMap(1, TILE_1101_FILTER), new int[]{1}, 1, Collections.emptyList(), new int[]{1}) {
            @Override
            InputStream open(final File file, final boolean seekable, final boolean gzip, final boolean bgzf) {
                final InputStream delegate = super.open(file, seekable, gzip, bgzf);
                openStreams[0]++;
                return new FilterInputStream(delegate) {
                    @Override
                    public void close() throws IOException {
                        super.close();
                        openStreams[0]--;
                    }
                };
            }
        }) {
            reader.readHeader(1);
            Assert.assertEquals(openStreams[0], 0, "A surface without the tile must not retain an open stream");
        }
        Assert.assertEquals(openStreams[0], 0);
    }

    @Test
    public void testHeaderClosesStreamsAfterReadFailure() {
        final int[] openStreams = {0};
        try (final CbclReader reader = new CbclReader(Arrays.asList(PASSING_CBCL_C1_1, PASSING_CBCL_C2_1),
                Collections.singletonMap(1101, TILE_1101_FILTER), new int[]{2}, 1101,
                Collections.emptyList(), new int[]{1, 2}) {
            @Override
            InputStream open(final File file, final boolean seekable, final boolean gzip, final boolean bgzf) {
                final InputStream delegate = file.equals(PASSING_CBCL_C2_1)
                        ? new ByteArrayInputStream(new byte[0]) : super.open(file, seekable, gzip, bgzf);
                openStreams[0]++;
                return new FilterInputStream(delegate) {
                    @Override
                    public void close() throws IOException {
                        super.close();
                        openStreams[0]--;
                    }
                };
            }
        }) {
            Assert.expectThrows(RuntimeIOException.class, () -> reader.readHeader(1101));
            Assert.assertEquals(openStreams[0], 0, "Both acquired streams must be closed after a read failure");
        }
        Assert.assertEquals(openStreams[0], 0, "Closing again must not double-close a stream");
    }

    @Test(expectedExceptions = PicardException.class)
    public void testMissingTile() {
        final Map<Integer, File> filters = new HashMap<>();
        filters.put(1101, TILE_1101_FILTER);
        final LocsFileReader locsFileReader = new LocsFileReader(new File("testdata/picard/illumina/readerTests/s_1_6.locs"));
        List<AbstractIlluminaPositionFileReader.PositionInfo> locs = locsFileReader.toList();
        new CbclReader(Arrays.asList(PASSING_CBCL_C1_1, PASSING_CBCL_C2_1),
                filters, new int[]{2}, 1102, locs, new int[]{1, 2});

    }

    @Test
    public void testEmptyTile() {
        final Map<Integer, File> filters = new HashMap<>();
        filters.put(1101, TILE_1101_FILTER);
        final LocsFileReader locsFileReader = new LocsFileReader(new File("testdata/picard/illumina/readerTests/s_1_6.locs"));
        List<AbstractIlluminaPositionFileReader.PositionInfo> locs = locsFileReader.toList();
        CbclReader reader = new CbclReader(Collections.singletonList(CBCL_WITH_EMPTY_TILE),
                filters, new int[]{1}, 1101, locs, new int[]{3});
        Assert.assertFalse(reader.hasNext());
    }
}
