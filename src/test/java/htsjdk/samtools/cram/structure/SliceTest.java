package htsjdk.samtools.cram.structure;

import org.junit.Assert;
import org.junit.Test;

import java.util.Random;

/**
 * GRIDSS fork: {@link Slice#hasMissingQualityScore} finds the scores CRAMCompressionRecord.resolveQualityScores changes
 */
public class SliceTest {
    private static boolean hasMissingQualityScoreOneByOne(final byte[] scores) {
        for (final byte b : scores) {
            if (b == CRAMCompressionRecord.MISSING_QUALITY_SCORE) return true;
        }
        return false;
    }

    @Test
    public void should_find_a_missing_score_at_any_position() {
        final Random random = new Random(1);
        for (int length = 0; length < 40; length++) {
            final byte[] scores = new byte[length];
            for (int i = 0; i < length; i++) scores[i] = (byte) random.nextInt(255); // never 0xFF
            Assert.assertFalse(Slice.hasMissingQualityScore(scores));
            for (int missing = 0; missing < length; missing++) {
                final byte[] withMissing = scores.clone();
                withMissing[missing] = CRAMCompressionRecord.MISSING_QUALITY_SCORE;
                Assert.assertTrue("length " + length + " missing at " + missing, Slice.hasMissingQualityScore(withMissing));
            }
        }
    }

    @Test
    public void should_match_checking_one_score_at_a_time() {
        final Random random = new Random(2);
        for (int i = 0; i < 100000; i++) {
            final byte[] scores = new byte[random.nextInt(300)];
            // scores near 0xFF, the bytes a word-at-a-time check could confuse with it
            for (int j = 0; j < scores.length; j++) scores[j] = (byte) (random.nextInt(4) == 0 ? 0xF0 + random.nextInt(15) : random.nextInt(94));
            if (random.nextInt(4) == 0 && scores.length > 0) scores[random.nextInt(scores.length)] = CRAMCompressionRecord.MISSING_QUALITY_SCORE;
            Assert.assertEquals(hasMissingQualityScoreOneByOne(scores), Slice.hasMissingQualityScore(scores));
        }
    }
}
