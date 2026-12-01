package htsjdk.samtools.cram;

import htsjdk.samtools.Defaults;

import java.util.Set;
import java.util.function.Predicate;

/**
 * GRIDSS fork: the CRAM decode settings, which a program can change before it opens its CRAM readers.
 *
 * They start from samjdk.cram_decode_threads, samjdk.cram_decode_depth and samjdk.cram_skip_tags.
 * A CRAM iterator takes the thread settings when it is created; decode takes the tag setting per container.
 */
public final class CramDecodeSettings {
    /** Skips no tag: decode is the stock htsjdk tag decode */
    public static final Predicate<String> SKIP_NONE = name -> false;

    private static volatile int decodeThreads = Defaults.CRAM_DECODE_THREADS;
    private static volatile int decodeDepth = Defaults.CRAM_DECODE_DEPTH;
    private static volatile Predicate<String> skipTag = skipListed(Defaults.CRAM_SKIP_TAGS);
    private static volatile boolean validateRecords = true;

    private CramDecodeSettings() {
    }

    public static int decodeThreads() {
        return decodeThreads;
    }

    public static int decodeDepth() {
        return decodeDepth;
    }

    /**
     * @return whether decode should leave out the tag with this two-character name
     */
    public static Predicate<String> skipTag() {
        return skipTag;
    }

    /**
     * @param threads containers decoded in parallel per iterator; 0 decodes on the reading thread
     * @param depth containers decoded ahead of the reader
     */
    public static void setDecodeThreads(final int threads, final int depth) {
        decodeThreads = threads;
        decodeDepth = depth;
    }

    public static void setSkipTag(final Predicate<String> skip) {
        skipTag = skip;
    }

    /**
     * @return whether a CRAM iterator validates each record it returns, unless its validation stringency is SILENT
     */
    public static boolean validateRecords() {
        return validateRecords;
    }

    public static void setValidateRecords(final boolean validate) {
        validateRecords = validate;
    }

    /**
     * @return skips the named tags
     */
    public static Predicate<String> skipListed(final Set<String> names) {
        return names.isEmpty() ? SKIP_NONE : names::contains;
    }

    /**
     * @return skips every tag except the named ones
     */
    public static Predicate<String> skipAllBut(final Set<String> keep) {
        return name -> !keep.contains(name);
    }
}
