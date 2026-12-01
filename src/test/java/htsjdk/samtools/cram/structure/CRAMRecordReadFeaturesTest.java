package htsjdk.samtools.cram.structure;

import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.build.Utils;
import htsjdk.samtools.cram.encoding.readfeatures.*;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.util.SequenceUtil;
import org.junit.Assert;
import org.junit.Test;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Random;

/**
 * GRIDSS fork: {@link CRAMRecordReadFeatures#restoreReadBases} gives the bases htsjdk 3.0.1's per-base loops give
 */
public class CRAMRecordReadFeaturesTest {
    private static final byte[] BASES = "ACGTNacgtnRYKM".getBytes();
    /** bases toBamReadBasesInPlace leaves unchanged, as in an upper case reference */
    private static final byte[] BAM_READ_BASES = "ACGTNRYKM=".getBytes();
    private static final SubstitutionMatrix MATRIX = new SubstitutionMatrix(new byte[] { 27, 27, 27, 27, 27 });

    /**
     * htsjdk 3.0.1's restoreReadBases
     */
    private static byte[] htsjdkRestoreReadBases(final List<ReadFeature> readFeatures, final int readAlignmentStart, final int readLength,
            final CRAMReferenceRegion region, final SubstitutionMatrix substitutionMatrix) {
        final byte[] bases = new byte[readLength];
        int posInRead = 1;
        int posInSeq = 0;
        final int alignmentStart = readAlignmentStart - 1;
        final int zeroBasedReferenceOffset = region.getRegionStart();
        final byte[] referenceBases = region.getCurrentReferenceBases();
        for (final ReadFeature variation : readFeatures) {
            for (; posInRead < variation.getPosition(); posInRead++) {
                final int rp = alignmentStart + posInSeq++ - zeroBasedReferenceOffset;
                bases[posInRead - 1] = rp >= referenceBases.length ? (byte) 'N' : referenceBases[rp];
            }
            switch (variation.getOperator()) {
                case Substitution.operator:
                    final int rp = alignmentStart + posInSeq - zeroBasedReferenceOffset;
                    final byte refBase = Utils.normalizeBase(rp >= referenceBases.length ? (byte) 'N' : referenceBases[rp]);
                    bases[posInRead++ - 1] = substitutionMatrix.base(refBase, ((Substitution) variation).getCode());
                    posInSeq++;
                    break;
                case Insertion.operator:
                    for (final byte b : ((Insertion) variation).getSequence()) bases[posInRead++ - 1] = b;
                    break;
                case SoftClip.operator:
                    for (final byte b : ((SoftClip) variation).getSequence()) bases[posInRead++ - 1] = b;
                    break;
                case Deletion.operator:
                    posInSeq += ((Deletion) variation).getLength();
                    break;
                case InsertBase.operator:
                    bases[posInRead++ - 1] = ((InsertBase) variation).getBase();
                    break;
                case RefSkip.operator:
                    posInSeq += ((RefSkip) variation).getLength();
                    break;
                default:
                    break;
            }
        }
        for (; posInRead <= readLength && alignmentStart + posInSeq - zeroBasedReferenceOffset < referenceBases.length; posInRead++, posInSeq++) {
            bases[posInRead - 1] = referenceBases[alignmentStart + posInSeq - zeroBasedReferenceOffset];
        }
        for (final ReadFeature variation : readFeatures) {
            if (variation.getOperator() == ReadBase.operator) {
                bases[variation.getPosition() - 1] = ((ReadBase) variation).getBase();
            } else if (variation.getOperator() == Bases.operator) {
                final byte[] b = ((Bases) variation).getBases();
                System.arraycopy(b, 0, bases, variation.getPosition() - 1, b.length);
            }
        }
        return SequenceUtil.toBamReadBasesInPlace(bases);
    }

    private static CRAMReferenceRegion region(final byte[] reference, final int start) {
        final SAMSequenceDictionary dict = new SAMSequenceDictionary(Collections.singletonList(new SAMSequenceRecord("chr", 1000000)));
        final CRAMReferenceRegion region = new CRAMReferenceRegion(new CRAMReferenceSource() {
            @Override
            public byte[] getReferenceBases(final SAMSequenceRecord sequenceRecord, final boolean tryNameVariants) {
                return null;
            }
            @Override
            public byte[] getReferenceBasesByRegion(final SAMSequenceRecord sequenceRecord, final int zeroBasedStart, final int requestedRegionLength) {
                return null;
            }
        }, dict);
        region.setEmbeddedReferenceBases(reference, 0, start);
        return region;
    }

    private static byte[] randomBases(final Random random, final int length) {
        return randomBases(random, length, BASES);
    }

    private static byte[] randomBases(final Random random, final int length, final byte[] alphabet) {
        final byte[] b = new byte[length];
        for (int i = 0; i < length; i++) b[i] = alphabet[random.nextInt(alphabet.length)];
        return b;
    }

    /**
     * Random read features, in read order, that fit a read of the given length
     */
    private static List<ReadFeature> randomFeatures(final Random random, final int readLength) {
        final List<ReadFeature> features = new ArrayList<>();
        int pos = 1;
        if (random.nextInt(4) == 0) {
            final int n = 1 + random.nextInt(Math.min(20, readLength));
            features.add(new SoftClip(pos, randomBases(random, n)));
            pos += n;
        }
        while (true) {
            pos += random.nextInt(30);
            if (pos > readLength) break;
            final int remaining = readLength - pos + 1;
            switch (random.nextInt(8)) {
                case 0:
                    features.add(new Substitution(pos, (byte) random.nextInt(4)));
                    pos++;
                    break;
                case 1: {
                    final int n = 1 + random.nextInt(Math.min(10, remaining));
                    features.add(new Insertion(pos, randomBases(random, n)));
                    pos += n;
                    break;
                }
                case 2:
                    features.add(new Deletion(pos, 1 + random.nextInt(20)));
                    break;
                case 3:
                    features.add(new InsertBase(pos, BASES[random.nextInt(BASES.length)]));
                    pos++;
                    break;
                case 4:
                    features.add(new ReadBase(pos, BASES[random.nextInt(BASES.length)], (byte) 30));
                    pos++;
                    break;
                case 5: {
                    final int n = 1 + random.nextInt(Math.min(10, remaining));
                    features.add(new Bases(pos, randomBases(random, n)));
                    pos += n;
                    break;
                }
                case 6:
                    features.add(new RefSkip(pos, 1 + random.nextInt(100)));
                    break;
                default: {
                    final int n = 1 + random.nextInt(Math.min(20, remaining));
                    features.add(new SoftClip(readLength - n + 1, randomBases(random, n)));
                    return features;
                }
            }
        }
        return features;
    }

    @Test
    public void restores_bases_as_htsjdk_including_past_the_reference_end() {
        final Random random = new Random(1);
        final int regionStart = 1000;
        // reads alternate between a reference needing toBamReadBasesInPlace (lower case, IUPAC) and one that does not
        final byte[][] references = { randomBases(random, 2000), randomBases(random, 2000, BAM_READ_BASES) };
        final CRAMReferenceRegion[] regions = { region(references[0], regionStart), region(references[1], regionStart) };
        Assert.assertFalse(CRAMRecordReadFeatures.isBamReadBases(references[0]));
        Assert.assertTrue(CRAMRecordReadFeatures.isBamReadBases(references[1]));
        int pastEnd = 0;
        for (int i = 0; i < 200000; i++) {
            final byte[] reference = references[i % 2];
            final CRAMReferenceRegion region = regions[i % 2];
            final int readLength = 1 + random.nextInt(300);
            // reads start anywhere in the region, so some run past its end
            final int alignmentStart = regionStart + 1 + random.nextInt(reference.length);
            pastEnd += alignmentStart + readLength > regionStart + reference.length ? 1 : 0;
            final List<ReadFeature> features = random.nextInt(10) == 0 ? null : randomFeatures(random, readLength);
            final byte[] expected = features == null
                    ? null
                    : htsjdkRestoreReadBases(features, alignmentStart, readLength, region, MATRIX);
            final byte[] actual = CRAMRecordReadFeatures.restoreReadBases(features, false, alignmentStart, readLength, region, MATRIX);
            if (features == null) {
                final byte[] ref = new byte[readLength];
                Arrays.fill(ref, (byte) 'N');
                final int from = alignmentStart - 1 - regionStart;
                System.arraycopy(reference, from, ref, 0, Math.min(readLength, reference.length - from));
                Assert.assertArrayEquals(SequenceUtil.toBamReadBasesInPlace(ref), actual);
            } else {
                Assert.assertArrayEquals("read " + i + " features " + features, expected, actual);
            }
        }
        Assert.assertTrue(pastEnd > 1000);
    }

    @Test
    public void reference_is_bam_read_bases_only_when_every_base_is_unchanged_by_toBamReadBasesInPlace() {
        Assert.assertFalse(CRAMRecordReadFeatures.isBamReadBases(null));
        Assert.assertTrue(CRAMRecordReadFeatures.isBamReadBases(new byte[0]));
        for (int b = Byte.MIN_VALUE; b <= Byte.MAX_VALUE; b++) {
            final byte[] reference = { 'A', (byte) b, 'C' };
            boolean unchanged;
            try {
                unchanged = SequenceUtil.toBamReadBasesInPlace(reference.clone())[1] == b;
            } catch (final ArrayIndexOutOfBoundsException e) {
                unchanged = false;
            }
            Assert.assertEquals("base " + b, unchanged, CRAMRecordReadFeatures.isBamReadBases(reference));
        }
    }

    @Test
    public void cigar_should_follow_read_features() {
        Assert.assertEquals("100M", new CRAMRecordReadFeatures().getCigarForReadFeatures(100).toString());
        final List<ReadFeature> features = new ArrayList<>();
        features.add(new SoftClip(1, "ACG".getBytes()));
        features.add(new Substitution(10, (byte) 0));
        features.add(new Deletion(20, 5));
        features.add(new Insertion(40, "AC".getBytes()));
        features.add(new HardClip(51, 7));
        Assert.assertEquals("3S16M5D20M2I9M7H", new CRAMRecordReadFeatures(features).getCigarForReadFeatures(50).toString());
    }

    @Test
    public void unknown_bases_restore_to_no_sequence() {
        final CRAMReferenceRegion region = region("ACGT".getBytes(), 0);
        Assert.assertSame(SAMRecord.NULL_SEQUENCE, CRAMRecordReadFeatures.restoreReadBases(new ArrayList<>(), true, 1, 4, region, MATRIX));
    }
}
