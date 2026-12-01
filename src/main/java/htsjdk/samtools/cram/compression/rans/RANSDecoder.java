package htsjdk.samtools.cram.compression.rans;

/**
 * GRIDSS fork: rANS 4x8 decoder with flat tables, in place of htsjdk's ArithmeticDecoder, RANSDecodingSymbol,
 * Frequencies.readStats*, D04 and D14. It reads the frequency table and the input bytes in the same order as they
 * do, so it gives the same output; htsjdk's decode loop was ~60% of CRAM decode CPU.
 *
 * Each (context, cumulative frequency slot) has one int: ((freq - 1) << 20) | ((slot - start) << 8) | symbol,
 * so a decode step is one table read. Tables are not cleared between blocks: a valid stream only reads the slots
 * its own frequency table sets.
 */
final class RANSDecoder {
    private static final int TF_SHIFT = Constants.TF_SHIFT;
    private static final int TOTFREQ = Constants.TOTFREQ;
    private static final int MASK = TOTFREQ - 1;
    private static final int RANS_BYTE_L = Constants.RANS_BYTE_L;

    private int[] order0;
    private int[] order1;

    /** Next input byte */
    private byte[] in;
    private int ip;

    /**
     * @param in compressed data, from the frequency table on
     * @param out decoded bytes, filled entirely
     * @return input position after the data
     */
    int uncompressOrder0(final byte[] in, final int start, final byte[] out) {
        if (order0 == null) {
            order0 = new int[TOTFREQ];
        }
        this.in = in;
        this.ip = start;
        readStatsOrder0(order0);
        final int[] t = order0;
        int r0 = readInt();
        int r1 = readInt();
        int r2 = readInt();
        int r3 = readInt();
        final int outEnd = out.length & ~3;
        for (int i = 0; i < outEnd; i += 4) {
            final int v0 = t[r0 & MASK];
            final int v1 = t[r1 & MASK];
            final int v2 = t[r2 & MASK];
            final int v3 = t[r3 & MASK];
            out[i] = (byte) v0;
            out[i + 1] = (byte) v1;
            out[i + 2] = (byte) v2;
            out[i + 3] = (byte) v3;
            r0 = renormalize(advance(v0, r0));
            r1 = renormalize(advance(v1, r1));
            r2 = renormalize(advance(v2, r2));
            r3 = renormalize(advance(v3, r3));
        }
        // as D04: the last 1-3 bytes come from states 0, 1, 2. D04 discards the states after them, and a valid
        // stream ends with no input left to read
        final int[] states = { r0, r1, r2 };
        for (int i = outEnd, s = 0; i < out.length; i++, s++) {
            out[i] = (byte) t[states[s] & MASK];
        }
        return ip;
    }

    /**
     * @see #uncompressOrder0
     */
    int uncompressOrder1(final byte[] in, final int start, final byte[] out) {
        if (order1 == null) {
            order1 = new int[RANS.NUMBER_OF_SYMBOLS * TOTFREQ];
        }
        this.in = in;
        this.ip = start;
        readStatsOrder1(order1);
        final int[] t = order1;
        int r0 = readInt();
        int r1 = readInt();
        int r2 = readInt();
        int r3 = readInt();
        final int quarter = out.length >> 2;
        int i0 = 0;
        int i1 = quarter;
        int i2 = 2 * quarter;
        int i3 = 3 * quarter;
        int l0 = 0;
        int l1 = 0;
        int l2 = 0;
        int l3 = 0;
        for (; i0 < quarter; i0++, i1++, i2++, i3++) {
            final int v0 = t[(l0 << TF_SHIFT) | (r0 & MASK)];
            final int v1 = t[(l1 << TF_SHIFT) | (r1 & MASK)];
            final int v2 = t[(l2 << TF_SHIFT) | (r2 & MASK)];
            final int v3 = t[(l3 << TF_SHIFT) | (r3 & MASK)];
            l0 = v0 & 0xFF;
            l1 = v1 & 0xFF;
            l2 = v2 & 0xFF;
            l3 = v3 & 0xFF;
            out[i0] = (byte) l0;
            out[i1] = (byte) l1;
            out[i2] = (byte) l2;
            out[i3] = (byte) l3;
            r0 = advance(v0, r0);
            r1 = advance(v1, r1);
            r2 = advance(v2, r2);
            r3 = advance(v3, r3);
            r0 = renormalize(r0);
            r1 = renormalize(r1);
            r2 = renormalize(r2);
            r3 = renormalize(r3);
        }
        // as D14: state 3 decodes the remainder
        for (; i3 < out.length; i3++) {
            final int v3 = t[(l3 << TF_SHIFT) | (r3 & MASK)];
            l3 = v3 & 0xFF;
            out[i3] = (byte) l3;
            r3 = renormalize(advance(v3, r3));
        }
        return ip;
    }

    private static int advance(final int v, final int r) {
        return ((v >>> 20) + 1) * (r >> TF_SHIFT) + ((v >>> 8) & MASK);
    }

    private int renormalize(int r) {
        while (r < RANS_BYTE_L) {
            r = (r << 8) | (in[ip++] & 0xFF);
        }
        return r;
    }

    private int readInt() {
        final int v = (in[ip] & 0xFF) | (in[ip + 1] & 0xFF) << 8 | (in[ip + 2] & 0xFF) << 16 | (in[ip + 3] & 0xFF) << 24;
        ip += 4;
        return v;
    }

    private int next() {
        return in[ip++] & 0xFF;
    }

    private int peek() {
        return in[ip] & 0xFF;
    }

    /** As Frequencies.readStatsOrder0 */
    private void readStatsOrder0(final int[] t) {
        int rle = 0;
        int x = 0;
        int j = next();
        do {
            x = setSymbol(t, 0, j, readFrequency(), x);
            if (rle == 0 && j + 1 == peek()) {
                j = next();
                rle = next();
            } else if (rle != 0) {
                rle--;
                j++;
            } else {
                j = next();
            }
        } while (j != 0);
    }

    /** As Frequencies.readStatsOrder1 */
    private void readStatsOrder1(final int[] t) {
        int rleI = 0;
        int i = next();
        do {
            int rleJ = 0;
            int x = 0;
            int j = next();
            do {
                int f = readFrequency();
                if (f == 0) {
                    f = TOTFREQ;
                }
                x = setSymbol(t, i << TF_SHIFT, j, f, x);
                if (rleJ == 0 && j + 1 == peek()) {
                    j = next();
                    rleJ = next();
                } else if (rleJ != 0) {
                    rleJ--;
                    j++;
                } else {
                    j = next();
                }
            } while (j != 0);
            if (rleI == 0 && i + 1 == peek()) {
                i = next();
                rleI = next();
            } else if (rleI != 0) {
                rleI--;
                i++;
            } else {
                i = next();
            }
        } while (i != 0);
    }

    private int readFrequency() {
        int f = next();
        if (f >= 128) {
            f = ((f & 127) << 8) | next();
        }
        return f;
    }

    /**
     * @return start of the next symbol
     */
    private static int setSymbol(final int[] t, final int context, final int symbol, final int freq, final int start) {
        final int end = start + freq;
        if (end > TOTFREQ) {
            // htsjdk's Arrays.fill of the reverse lookup table fails the same way
            throw new ArrayIndexOutOfBoundsException("rANS frequencies sum to " + end + " > " + TOTFREQ);
        }
        final int high = ((freq - 1) << 20) | symbol;
        for (int s = start; s < end; s++) {
            t[context | s] = high | ((s - start) << 8);
        }
        return end;
    }
}
