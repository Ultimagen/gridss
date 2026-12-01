/*
 * Copyright (c) 2019 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person
 * obtaining a copy of this software and associated documentation
 * files (the "Software"), to deal in the Software without
 * restriction, including without limitation the rights to use,
 * copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the
 * Software is furnished to do so, subject to the following
 * conditions:
 *
 * The above copyright notice and this permission notice shall be
 * included in all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 * EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES
 * OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
 * NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
 * HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
 * WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR
 * THE USE OR OTHER DEALINGS IN THE SOFTWARE.
 */
package htsjdk.samtools.cram.structure;

import htsjdk.samtools.Cigar;
import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.cram.CRAMException;
import htsjdk.samtools.cram.build.CRAMReferenceRegion;
import htsjdk.samtools.cram.build.Utils;
import htsjdk.samtools.cram.encoding.readfeatures.*;
import htsjdk.samtools.util.SequenceUtil;
import htsjdk.utils.ValidationUtils;

import java.util.*;

/**
 * Class for handling the read features for a {@link CRAMCompressionRecord}.
 */
public class CRAMRecordReadFeatures {
    final List<ReadFeature> readFeatures;

    /**
     * Create a CRAMRecordReadFeatures with no actual read features (i.e. an unmapped record).
     */
    public CRAMRecordReadFeatures() {
        this(Collections.EMPTY_LIST);
    }

    /**
     * Create a CRAMRecordReadFeatures from a list of read features consumed from a stream.
     * @param readFeatures
     */
    public CRAMRecordReadFeatures(final List<ReadFeature> readFeatures) {
        ValidationUtils.nonNull(readFeatures);
        this.readFeatures = readFeatures;
    }

    /**
     * Create the read features for a given SAMRecord.
     * @param samRecord the {@link SAMRecord} for which to create read features
     * @param bamReadBases a modifiable copy of the readbases from the original SAM/BAM record, with the individual
     *                     bases mapped to BAM bases (upper case)
     * @param refBases the reference bases for the entire reference contig to which this record is mapped
     */
    public CRAMRecordReadFeatures(final SAMRecord samRecord, final byte[] bamReadBases, final byte[] refBases) {
        readFeatures = new ArrayList<>();
        final List<CigarElement> cigarElements = samRecord.getCigar().getCigarElements();
        int cigarLen = Cigar.getReadLength(cigarElements);

        byte[] readBases = bamReadBases;
        if (readBases.length == 0) {
            //for SAMRecords with SEQ="*", manufacture 'N's
            readBases = new byte[cigarLen];
            Arrays.fill(readBases, (byte) 'N');
        }

        final byte[] baseQualities = samRecord.getBaseQualities();
        int zeroBasedPositionInRead = 0;
        int alignmentStartOffset = 0;
        for (final CigarElement cigarElement : cigarElements) {
            final int cigarElementLength = cigarElement.getLength();
            final CigarOperator cigarOperator = cigarElement.getOperator();
            switch (cigarOperator) {
                case D:
                    readFeatures.add(new Deletion(zeroBasedPositionInRead + 1, cigarElementLength));
                    break;
                case N:
                    readFeatures.add(new RefSkip(zeroBasedPositionInRead + 1, cigarElementLength));
                    break;
                case P:
                    readFeatures.add(new Padding(zeroBasedPositionInRead + 1, cigarElementLength));
                    break;
                case H:
                    readFeatures.add(new HardClip(zeroBasedPositionInRead + 1, cigarElementLength));
                    break;
                case S:
                    addSoftClip(zeroBasedPositionInRead, cigarElementLength, readBases);
                    break;
                case I:
                    addInsertion(zeroBasedPositionInRead, cigarElementLength, readBases);
                    break;
                case M:
                case X:
                case EQ:
                    addMismatchReadFeatures(
                            refBases,
                            samRecord.getAlignmentStart(),
                            readFeatures,
                            zeroBasedPositionInRead,
                            alignmentStartOffset,
                            cigarElementLength,
                            readBases,
                            baseQualities);
                    break;
                default:
                    throw new IllegalArgumentException("Unsupported cigar operator: " + cigarElement.getOperator());
            }

            if (cigarOperator.consumesReadBases()) {
                zeroBasedPositionInRead += cigarElementLength;
            }
            if (cigarOperator.consumesReferenceBases()) {
                alignmentStartOffset += cigarElementLength;
            }
        }
    }

    public final List<ReadFeature> getReadFeaturesList() { return readFeatures; }

    private void addSoftClip(
            final int zeroBasedPositionInRead,
            final int cigarElementLength,
            final byte[] readBases) {
        final byte[] insertedBases = Arrays.copyOfRange(
                readBases,
                zeroBasedPositionInRead,
                zeroBasedPositionInRead + cigarElementLength);
        readFeatures.add(new SoftClip(zeroBasedPositionInRead + 1, insertedBases));
    }

    private void addInsertion(
            final int zeroBasedPositionInRead,
            final int cigarElementLength,
            final byte[] readBases) {
        final byte[] insertedBases = Arrays.copyOfRange(
                readBases,
                zeroBasedPositionInRead,
                zeroBasedPositionInRead + cigarElementLength);
        for (int i = 0; i < insertedBases.length; i++) {
            // Note: when cigarElementLength > 1, this should use a Bases read feature instead of using n
            // InsertBases read features, but doing so require a ByteArrayLenEncoding, which requires
            // a length subencoding with varying lengths, which in turn requires computing a frequency
            // distribution over the lengths
            final InsertBase insertBase = new InsertBase(zeroBasedPositionInRead + 1 + i, insertedBases[i]);
            readFeatures.add(insertBase);
        }
    }

    /**
     * Processes a stretch of read bases marked as match or mismatch and emits appropriate read features.
     * Briefly the algorithm is:
     * <ul><li>emit nothing for a read base matching corresponding reference base.</li>
     * <li>emit a {@link Substitution} read feature for each ACTGN-ACTGN mismatch.</li>
     * <li>emit {@link ReadBase} for a non-ACTGN mismatch. The side effect is the quality score stored twice.</li>
     * <p>
     * IMPORTANT: reference and read bases are always compared for match/mismatch in upper case due to BAM limitations.
     *
     * @param alignmentStart       CRAM record alignment start
     * @param features             a list of read features to add to
     * @param fromPosInRead        a zero based position in the read to start with
     * @param alignmentStartOffset offset into the reference array
     * @param nofReadBases         how many read bases to process
     * @param bases                the read bases array
     * @param baseQualities        the quality score array
     */
    //Visible for testing
    static void addMismatchReadFeatures(
            final byte[] refBases,
            final int alignmentStart,
            final List<ReadFeature> features,
            final int fromPosInRead,
            final int alignmentStartOffset,
            final int nofReadBases,
            final byte[] bases,
            final byte[] baseQualities) {
        int oneBasedPositionInRead = fromPosInRead + 1;
        int refIndex = alignmentStart + alignmentStartOffset - 1;

        byte refBase;
        for (int i = 0; i < nofReadBases; i++, oneBasedPositionInRead++, refIndex++) {
            refBase = refIndex >= refBases.length ?
                    (byte) 'N' :
                    refBases[refIndex];

            final byte readBase = bases[i + fromPosInRead];

            if (readBase != refBase) {
                final boolean isSubstitution = SequenceUtil.isUpperACGTN(readBase) && SequenceUtil.isUpperACGTN(refBase);
                if (isSubstitution) {
                    features.add(new Substitution(oneBasedPositionInRead, readBase, refBase));
                } else {
                    final byte score =
                            baseQualities.equals(SAMRecord.NULL_QUALS) ?
                                    CRAMCompressionRecord.MISSING_QUALITY_SCORE :
                                    baseQualities[i + fromPosInRead] ;
                    features.add(new ReadBase(oneBasedPositionInRead, readBase, score));
                }
            }
        }
    }

    public int getAlignmentEnd(int alignmentStart, int readLength) {
        int alignmentSpan = readLength;
        if (readFeatures != null) {
            for (final ReadFeature readFeature : readFeatures) {
                // only adjust for read features that affect alignment end
                switch (readFeature.getOperator()) {
                    case InsertBase.operator:
                        alignmentSpan--;
                        break;
                    case Insertion.operator:
                        alignmentSpan -= ((Insertion) readFeature).getSequence().length;
                        break;
                    case SoftClip.operator:
                        alignmentSpan -= ((SoftClip) readFeature).getSequence().length;
                        break;
                    case Deletion.operator:
                        alignmentSpan += ((Deletion) readFeature).getLength();
                        break;
                    case RefSkip.operator:
                        alignmentSpan += ((RefSkip) readFeature).getLength();
                        break;
                    default:
                        break;
                }
            }
        }

        return alignmentStart + alignmentSpan - 1;
    }

    /**
     * Get a Cigar fo this set of read features.
     * @param readLength
     * @return
     */
    public Cigar getCigarForReadFeatures(final int readLength) {
        // GRIDSS fork: add elements straight to the Cigar; new Cigar(list) copied the list (~1% of CRAM decode CPU)
        final Cigar list = new Cigar();
        if (readFeatures == null) {
            list.add(new CigarElement(readLength, CigarOperator.M));
            return list;
        }

        CigarElement cigarElement;
        CigarOperator lastOperator = CigarOperator.MATCH_OR_MISMATCH;
        int lastOpLen = 0;
        int lastOpPos = 1;
        CigarOperator cigarOperator;
        int readFeatureLength;
        for (final ReadFeature feature : readFeatures) {

            final int gap = feature.getPosition() - (lastOpPos + lastOpLen);
            if (gap > 0) {
                if (lastOperator != CigarOperator.MATCH_OR_MISMATCH) {
                    list.add(new CigarElement(lastOpLen, lastOperator));
                    lastOpPos += lastOpLen;
                    lastOpLen = gap;
                } else {
                    lastOpLen += gap;
                }

                lastOperator = CigarOperator.MATCH_OR_MISMATCH;
            }

            switch (feature.getOperator()) {
                case Insertion.operator:
                    cigarOperator = CigarOperator.INSERTION;
                    readFeatureLength = ((Insertion) feature).getSequence().length;
                    break;
                case SoftClip.operator:
                    cigarOperator = CigarOperator.SOFT_CLIP;
                    readFeatureLength = ((SoftClip) feature).getSequence().length;
                    break;
                case HardClip.operator:
                    cigarOperator = CigarOperator.HARD_CLIP;
                    readFeatureLength = ((HardClip) feature).getLength();
                    break;
                case InsertBase.operator:
                    cigarOperator = CigarOperator.INSERTION;
                    readFeatureLength = 1;
                    break;
                case Deletion.operator:
                    cigarOperator = CigarOperator.DELETION;
                    readFeatureLength = ((Deletion) feature).getLength();
                    break;
                case RefSkip.operator:
                    cigarOperator = CigarOperator.SKIPPED_REGION;
                    readFeatureLength = ((RefSkip) feature).getLength();
                    break;
                case Padding.operator:
                    cigarOperator = CigarOperator.PADDING;
                    readFeatureLength = ((Padding) feature).getLength();
                    break;
                case Substitution.operator:
                case ReadBase.operator:
                    cigarOperator = CigarOperator.MATCH_OR_MISMATCH;
                    readFeatureLength = 1;
                    break;
                default:
                    continue;
            }

            if (lastOperator != cigarOperator) {
                // add last feature
                if (lastOpLen > 0) {
                    list.add(new CigarElement(lastOpLen, lastOperator));
                }
                lastOperator = cigarOperator;
                lastOpLen = readFeatureLength;
                lastOpPos = feature.getPosition();
            } else {
                lastOpLen += readFeatureLength;
            }

            if (!cigarOperator.consumesReadBases()) {
                lastOpPos -= readFeatureLength;
            }
        }

        if (lastOperator != null) {
            if (lastOperator != CigarOperator.M) {
                list.add(new CigarElement(lastOpLen, lastOperator));
                if (readLength >= lastOpPos + lastOpLen) {
                    cigarElement = new CigarElement(readLength - (lastOpLen + lastOpPos) + 1, CigarOperator.M);
                    list.add(cigarElement);
                }
            } else if (readLength == 0 || readLength > lastOpPos - 1) {
                if (readLength == 0) {
                    cigarElement = new CigarElement(lastOpLen, CigarOperator.M);
                } else {
                    cigarElement = new CigarElement(readLength - lastOpPos + 1, CigarOperator.M);
                }
                list.add(cigarElement);
            }
        }

        if (list.isEmpty()) {
            list.add(new CigarElement(readLength, CigarOperator.M));
        }

        return list;
    }

    /**
     * Get the read bases for a CRAMRecord given a set of read feaures and a reference region.
     *
     * @param readFeatures list of ReadFeatures for this record. may be null
     * @param isUnknownBases true if CF_UNKNOWN_BASES CRAM flag is set for this read
     * @param readAlignmentStart 1-based CRAM record alignment start
     * @param readLength read length for this read
     * @param cramReferenceRegion CRAMReferenceRegion spanning the reference bases required for this read,
     *                            if reference-compressed. It is the caller's responsibility to have already
     *                            fetched the correct bases (that is, the CRAMReferenceRegion's current bases
     *                            must overlap this read's reference span. It is permissible for the
     *                            region's span to be less than the entire read span in the case
     *                            where the read span exceeds beyond the end of the underlying reference
     *                            sequence.
     * @param substitutionMatrix substitution matrix to use for base resolution
     * @return byte[] of read bases for this read
     */
    public static byte[] restoreReadBases(
            final List<ReadFeature> readFeatures,
            final boolean isUnknownBases,
            final int readAlignmentStart,
            final int readLength,
            final CRAMReferenceRegion cramReferenceRegion,
            final SubstitutionMatrix substitutionMatrix) {
        if (isUnknownBases || readLength == 0) {
            return SAMRecord.NULL_SEQUENCE;
        }
        final byte[] bases = new byte[readLength];

        // ReadFeatures use a 0-based feature position, but the CRAMRecord uses SAM (1 based) coordinates
        int posInRead = 1;
        int posInSeq = 0;
        final int alignmentStart = readAlignmentStart - 1;
        final int zeroBasedReferenceOffset = cramReferenceRegion.getRegionStart();
        final byte[] referenceBases = cramReferenceRegion.getCurrentReferenceBases();
        // GRIDSS fork: when every reference base is already a BAM read base, bases copied from the reference need no
        // toBamReadBasesInPlace pass; only bases from read features are converted (the pass was ~5% of decode CPU)
        final boolean referenceIsBamBases = isBamReadBases(referenceBases);

        if (readFeatures == null) {
            if (referenceBases.length + zeroBasedReferenceOffset < alignmentStart + bases.length) {
                Arrays.fill(bases, (byte) 'N');
                System.arraycopy(
                        referenceBases,
                        alignmentStart - zeroBasedReferenceOffset,
                        bases,
                        0,
                        Math.min(bases.length, referenceBases.length + zeroBasedReferenceOffset - alignmentStart));
            } else {
                System.arraycopy(
                        referenceBases,
                        alignmentStart - zeroBasedReferenceOffset,
                        bases,
                        0,
                        bases.length);
            }
            return referenceIsBamBases ? bases : SequenceUtil.toBamReadBasesInPlace(bases);
        }

        final List<ReadFeature> variations = readFeatures;
        for (final ReadFeature variation : variations) {
            // GRIDSS fork: block copies in place of per-base loops; restoring bases was ~12% of CRAM decode CPU
            final int gap = variation.getPosition() - posInRead;
            if (gap > 0) {
                copyReferenceOrN(referenceBases, alignmentStart + posInSeq - zeroBasedReferenceOffset, bases, posInRead - 1, gap);
                posInRead += gap;
                posInSeq += gap;
            }

            switch (variation.getOperator()) {
                case Substitution.operator:
                    byte refBase = getByteOrDefault(referenceBases, alignmentStart + posInSeq - zeroBasedReferenceOffset, (byte) 'N');
                    // substitution requires ACGTN only:
                    refBase = Utils.normalizeBase(refBase);
                    final Substitution substitution = (Substitution) variation;
                    final byte base = substitutionMatrix.base(refBase, substitution.getCode());
                    bases[posInRead++ - 1] = referenceIsBamBases ? toBamReadBase(base) : base;
                    posInSeq++;
                    break;
                case Insertion.operator:
                    final byte[] inserted = ((Insertion) variation).getSequence();
                    System.arraycopy(inserted, 0, bases, posInRead - 1, inserted.length);
                    if (referenceIsBamBases) {
                        toBamReadBasesInPlace(bases, posInRead - 1, inserted.length);
                    }
                    posInRead += inserted.length;
                    break;
                case SoftClip.operator:
                    final byte[] clipped = ((SoftClip) variation).getSequence();
                    System.arraycopy(clipped, 0, bases, posInRead - 1, clipped.length);
                    if (referenceIsBamBases) {
                        toBamReadBasesInPlace(bases, posInRead - 1, clipped.length);
                    }
                    posInRead += clipped.length;
                    break;
                case Deletion.operator:
                    final Deletion deletion = (Deletion) variation;
                    posInSeq += deletion.getLength();
                    break;
                case InsertBase.operator:
                    final InsertBase insert = (InsertBase) variation;
                    bases[posInRead++ - 1] = referenceIsBamBases ? toBamReadBase(insert.getBase()) : insert.getBase();
                    break;
                case RefSkip.operator:
                    posInSeq += ((RefSkip) variation).getLength();
                    break;
                case Bases.operator:
                case ReadBase.operator:
                    break; // defer until after the reference bases are retrieved
                case Scores.operator:
                case BaseQualityScore.operator:
                    break; // handled by resolveQualityScores
                case Padding.operator:
                case HardClip.operator:
                    break; // handled by getCigarForReadFeatures
                default: throw new CRAMException(String.format("Unrecognized read feature code: %c", variation.getOperator()));
            }
        }

        if (referenceBases != null) {
            // as far as the read or the reference ends; bases past the reference stay 0
            final int from = alignmentStart + posInSeq - zeroBasedReferenceOffset;
            final int length = Math.min(readLength - posInRead + 1, referenceBases.length - from);
            if (length > 0) {
                System.arraycopy(referenceBases, from, bases, posInRead - 1, length);
            }
            if (referenceIsBamBases) {
                // bases past the reference end were never written: the 0 they hold becomes 'N'
                Arrays.fill(bases, posInRead - 1 + Math.max(0, length), readLength, (byte) 'N');
            }
        }

        // ReadBase and Bases feature codes overwrite bases:
        for (final ReadFeature variation : variations) {
            switch (variation.getOperator()) {
                case ReadBase.operator:
                    final ReadBase readBase = (ReadBase) variation;
                    bases[variation.getPosition() - 1] = referenceIsBamBases ? toBamReadBase(readBase.getBase()) : readBase.getBase();
                    break;
                case Bases.operator:
                    final Bases basesOp = (Bases) variation;
                    System.arraycopy(
                            basesOp.getBases(),
                            0,
                            bases,
                            variation.getPosition() - 1,
                            basesOp.getBases().length);
                    if (referenceIsBamBases) {
                        toBamReadBasesInPlace(bases, variation.getPosition() - 1, basesOp.getBases().length);
                    }
                    break;
                default:
                    break;
            }
        }

        return referenceIsBamBases ? bases : SequenceUtil.toBamReadBasesInPlace(bases);
    }

    /**
     * Copy of SequenceUtil's private bamReadBaseLookup: '=' and upper or lower case IUPAC codes map to the upper case
     * code, other bytes below 127 to 'N'. Bytes of 127 or more throw, as in SequenceUtil.toBamReadBasesInPlace.
     */
    private static final byte[] BAM_READ_BASE_LOOKUP = new byte[127];
    static {
        Arrays.fill(BAM_READ_BASE_LOOKUP, (byte) 'N');
        for (final byte base : "=ABCDGHKMNRSTVWY".getBytes()) {
            BAM_READ_BASE_LOOKUP[base] = base;
            BAM_READ_BASE_LOOKUP[base + 'a' - 'A'] = base;
        }
    }

    private static byte toBamReadBase(final byte base) {
        return BAM_READ_BASE_LOOKUP[base];
    }

    private static void toBamReadBasesInPlace(final byte[] bases, final int from, final int length) {
        for (int i = from; i < from + length; i++) {
            bases[i] = BAM_READ_BASE_LOOKUP[bases[i]];
        }
    }

    /** Reference bases array last checked by this thread, and whether all its bases are BAM read bases */
    private static final class BamReadBasesCheck {
        byte[] bases;
        boolean isBamReadBases;
    }
    private static final ThreadLocal<BamReadBasesCheck> LAST_REFERENCE_CHECK = ThreadLocal.withInitial(BamReadBasesCheck::new);

    /**
     * @return true when every byte of the array is its own BAM read base, so toBamReadBasesInPlace leaves copies of
     * it unchanged. Checked once per array: a slice's reference bases are fetched once and shared by all its records.
     */
    static boolean isBamReadBases(final byte[] reference) {
        if (reference == null) {
            return false;
        }
        final BamReadBasesCheck last = LAST_REFERENCE_CHECK.get();
        if (last.bases != reference) {
            boolean isBamReadBases = true;
            for (final byte b : reference) {
                if (b < 0 || b >= BAM_READ_BASE_LOOKUP.length || BAM_READ_BASE_LOOKUP[b] != b) {
                    isBamReadBases = false;
                    break;
                }
            }
            last.bases = reference;
            last.isBamReadBases = isBamReadBases;
        }
        return last.isBamReadBases;
    }

    /**
     * As getByteOrDefault for each of length bases: reference bases from position from, 'N' past the reference end
     */
    private static void copyReferenceOrN(final byte[] reference, final int from, final byte[] to, final int at, final int length) {
        final int inReference = Math.max(0, Math.min(length, reference.length - from));
        if (inReference > 0) {
            System.arraycopy(reference, from, to, at, inReference);
        }
        Arrays.fill(to, at + inReference, at + length, (byte) 'N');
    }

    private static byte getByteOrDefault(final byte[] array, final int pos, final byte outOfBoundsValue) {
        return pos >= array.length ?
                outOfBoundsValue :
                array[pos];
    }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;

        CRAMRecordReadFeatures that = (CRAMRecordReadFeatures) o;

        return getReadFeaturesList() != null ?
                getReadFeaturesList().equals(that.getReadFeaturesList()) :
                that.getReadFeaturesList() == null;
    }

    @Override
    public int hashCode() {
        return getReadFeaturesList() != null ? getReadFeaturesList().hashCode() : 0;
    }
}
