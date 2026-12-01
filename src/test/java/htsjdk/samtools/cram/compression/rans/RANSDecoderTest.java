package htsjdk.samtools.cram.compression.rans;

import htsjdk.samtools.cram.build.CramContainerIterator;
import htsjdk.samtools.cram.structure.Container;
import htsjdk.samtools.cram.structure.Slice;
import htsjdk.samtools.cram.structure.block.Block;
import htsjdk.samtools.cram.structure.block.BlockCompressionMethod;
import org.junit.Assert;
import org.junit.Test;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

/**
 * GRIDSS fork: {@link RANSDecoder} gives the bytes htsjdk's decoder (Frequencies, D04, D14) gives
 */
public class RANSDecoderTest {
    /** samtools-written CRAM 3.0 with rANS order 0 and 1 blocks, see CRAMIteratorEmbeddedReferenceTest */
    private static final File HTSLIB_CRAM = new File("src/test/resources/embedded_ref.cram");

    private static byte[] bytes(final ByteBuffer buffer) {
        final byte[] b = new byte[buffer.remaining()];
        buffer.get(b);
        return b;
    }

    /**
     * htsjdk 3.0.1's decode, with a fresh decoder state per block
     */
    static byte[] htsjdkUncompress(final byte[] compressed) {
        final ByteBuffer in = ByteBuffer.wrap(compressed);
        if (in.remaining() == 0) {
            return new byte[0];
        }
        final RANS.ORDER order = RANS.ORDER.fromInt(in.get());
        in.order(ByteOrder.LITTLE_ENDIAN);
        in.getInt();
        final ByteBuffer out = ByteBuffer.allocate(in.getInt());
        final ArithmeticDecoder[] d = new ArithmeticDecoder[256];
        final RANSDecodingSymbol[][] syms = new RANSDecodingSymbol[256][256];
        for (int i = 0; i < 256; i++) {
            d[i] = new ArithmeticDecoder();
            for (int j = 0; j < 256; j++) {
                syms[i][j] = new RANSDecodingSymbol();
            }
        }
        if (order == RANS.ORDER.ZERO) {
            Frequencies.readStatsOrder0(in, d[0], syms[0]);
            D04.uncompress(in, d[0], syms[0], out);
        } else {
            Frequencies.readStatsOrder1(in, d, syms);
            D14.uncompress(in, out, d, syms);
        }
        return bytes(out);
    }

    private static void assertRoundTrip(final RANS rans, final byte[] data, final RANS.ORDER order) {
        final byte[] compressed = bytes(rans.compress(ByteBuffer.wrap(data), order));
        final byte[] decoded = bytes(rans.uncompress(ByteBuffer.wrap(compressed)));
        Assert.assertArrayEquals(order + " length " + data.length, data, decoded);
        Assert.assertArrayEquals(htsjdkUncompress(compressed), decoded);
    }

    @Test
    public void decodes_every_length_remainder() {
        final RANS rans = new RANS();
        final Random random = new Random(1);
        for (int length = 0; length < 40; length++) {
            final byte[] data = new byte[length];
            for (int i = 0; i < length; i++) {
                data[i] = (byte) ('0' + random.nextInt(5));
            }
            assertRoundTrip(rans, data, RANS.ORDER.ZERO);
            assertRoundTrip(rans, data, RANS.ORDER.ONE);
        }
    }

    @Test
    public void decodes_one_symbol_and_all_symbols() {
        final RANS rans = new RANS();
        final byte[] one = new byte[10000];
        java.util.Arrays.fill(one, (byte) 'I');
        final byte[] all = new byte[100000];
        final Random random = new Random(2);
        for (int i = 0; i < all.length; i++) {
            all[i] = (byte) random.nextInt(256);
        }
        for (final RANS.ORDER order : RANS.ORDER.values()) {
            assertRoundTrip(rans, one, order);
            assertRoundTrip(rans, all, order);
        }
    }

    @Test
    public void decodes_quality_like_data() {
        final RANS rans = new RANS();
        final Random random = new Random(3);
        final byte[] data = new byte[1 << 20];
        int q = 30;
        for (int i = 0; i < data.length; i++) {
            q = Math.max(2, Math.min(60, q + random.nextInt(7) - 3));
            data[i] = (byte) (random.nextInt(10) == 0 ? 2 : q);
        }
        for (final RANS.ORDER order : RANS.ORDER.values()) {
            assertRoundTrip(rans, data, order);
        }
    }

    @Test
    public void decodes_htslib_blocks_as_htsjdk() throws IOException {
        final List<Block> blocks = new ArrayList<>();
        try (InputStream in = new FileInputStream(HTSLIB_CRAM)) {
            final CramContainerIterator it = new CramContainerIterator(in);
            while (it.hasNext()) {
                final Container c = it.next();
                for (final Slice s : c.getSlices()) {
                    for (final Integer id : s.getSliceBlocks().getExternalContentIDs()) {
                        final Block b = s.getSliceBlocks().getExternalBlock(id);
                        if (b.getCompressionMethod() == BlockCompressionMethod.RANS) {
                            blocks.add(b);
                        }
                    }
                }
            }
        }
        int order1 = 0;
        final RANS rans = new RANS();
        for (final Block b : blocks) {
            final byte[] compressed = b.getCompressedContent();
            order1 += compressed[0] == 1 ? 1 : 0;
            Assert.assertArrayEquals(htsjdkUncompress(compressed), bytes(rans.uncompress(ByteBuffer.wrap(compressed))));
        }
        Assert.assertTrue(blocks.size() + " rANS blocks, " + order1 + " order 1", order1 > 5 && blocks.size() - order1 > 5);
    }
}
