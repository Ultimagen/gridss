package gridss;

import au.edu.wehi.idsv.*;
import au.edu.wehi.idsv.sam.SamTags;
import com.google.common.io.Files;
import gridss.cmdline.VcfTransformCommandLineProgram;
import htsjdk.samtools.QueryInterval;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMTag;
import htsjdk.samtools.cram.CramDecodeSettings;
import htsjdk.samtools.util.AsyncBufferedIterator;
import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.Log;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;

import java.io.BufferedOutputStream;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.function.Predicate;
import java.util.stream.Collectors;

@CommandLineProgramProperties(
        summary = "Annotates breakpoint variant calls",  
        oneLineSummary = "Annotates breakpoint variant calls",
        programGroup = gridss.cmdline.programgroups.VariantCalling.class
)
public class AnnotateVariants extends VcfTransformCommandLineProgram {
	private static final Log log = Log.getInstance(AnnotateVariants.class);
	/**
	 * Decode each input once for both evidence allocation and reference coverage
	 */
	public boolean sharedCoverageDecode = Defaults.ANNOTATE_SHARED_DECODE;
	public int sharedDecodeMaxCoverageReads = Defaults.ANNOTATE_SHARED_DECODE_MAX_COVERAGE_READS;
	public int sharedDecodeMaxEvidenceRecords = Defaults.ANNOTATE_SHARED_DECODE_MAX_EVIDENCE_RECORDS;
	/**
	 * Decode CRAM on every available processor and skip the tags GRIDSS never reads, unless set explicitly
	 */
	public boolean autoCramDecode = Defaults.ANNOTATE_AUTO_CRAM_DECODE;
	/**
	 * Decode only the records near calls for the shared decode
	 */
	public boolean windowedDecode = Defaults.ANNOTATE_WINDOWED_DECODE;
	private static final String CRAM_DECODE_THREADS_PROPERTY = "samjdk.cram_decode_threads";
	private static final String CRAM_DECODE_DEPTH_PROPERTY = "samjdk.cram_decode_depth";
	private static final String CRAM_SKIP_TAGS_PROPERTY = "samjdk.cram_skip_tags";
	private static final String CRAM_VALIDATE_RECORDS_PROPERTY = "gridss.annotate.validate_cram_records";
	/**
	 * Each thread holds 2 decoded containers: more threads would not keep up with the single reader but would hold more memory
	 */
	private static final int MAX_AUTO_CRAM_DECODE_THREADS = 8;
	/**
	 * Read tags decoded from CRAM inputs: every standard SAM tag and every GRIDSS tag, except MD and AS.
	 * Other tags (lowercase, X?, Y?, Z?) are user-defined and GRIDSS reads none of them.
	 * GRIDSS never reads AS, and reads MD only to fail on reads without NM; decoding both was 10-15% of CRAM decode.
	 */
	static final Set<String> READ_TAGS_TO_DECODE = readTagsToDecode();
	private static Set<String> readTagsToDecode() {
		Set<String> tags = new HashSet<>();
		for (SAMTag tag : SAMTag.values()) {
			if (tag != SAMTag.MD && tag != SAMTag.AS) {
				tags.add(tag.name());
			}
		}
		for (Field field : SamTags.class.getFields()) {
			if (Modifier.isStatic(field.getModifiers()) && field.getType() == String.class && ((String)getStatic(field)).length() == 2) {
				tags.add((String)getStatic(field));
			}
		}
		return Collections.unmodifiableSet(tags);
	}
	private static Object getStatic(Field field) {
		try {
			return field.get(null);
		} catch (IllegalAccessException e) {
			throw new IllegalStateException(e);
		}
	}
	public static void writeAssemblyBreakends(File file, AssemblyEvidenceSource assemblyEvidence) throws IOException {
		log.info("Writing breakend assembly support.");
		File tmp = gridss.Defaults.OUTPUT_TO_TEMP_FILE ? FileSystemContext.getWorkingFileFor(file) : file;
		try (BufferedOutputStream writer = new BufferedOutputStream(new FileOutputStream(tmp))) {
			try (CloseableIterator<DirectedEvidence> it = assemblyEvidence.iterator(SAMEvidenceSource.EvidenceSortOrder.EvidenceStartPosition)) {
				while (it.hasNext()) {
					SingleReadEvidence ass = (SingleReadEvidence) it.next();
					if (!ass.getSAMRecord().isSecondaryOrSupplementary()) {
						writer.write('>');
						writer.write(ass.getEvidenceID().getBytes(StandardCharsets.US_ASCII));
						writer.write('\n');
						if (ass.getBreakendSummary().direction == BreakendDirection.Forward) {
							writer.write(ass.getAnchorSequence(), 0, ass.getAnchorSequence().length);
							writer.write(ass.getBreakendSequence(), 0, ass.getBreakendSequence().length);
						} else {
							writer.write(ass.getBreakendSequence(), 0, ass.getBreakendSequence().length);
							writer.write(ass.getAnchorSequence(), 0, ass.getAnchorSequence().length);
						}
						writer.write('\n');
					}
				}
			}
		}
		if (tmp != file) {
			Files.move(tmp, file);
		}
		log.info("Writing breakend assembly support complete.");
	}
	@Override
	public int doWork(ExecutorService threadpool) throws IOException, InterruptedException, ExecutionException {
		if (!autoCramDecode) {
			return super.doWork(threadpool);
		}
		int threads = CramDecodeSettings.decodeThreads();
		int depth = CramDecodeSettings.decodeDepth();
		Predicate<String> skipTag = CramDecodeSettings.skipTag();
		boolean validateRecords = CramDecodeSettings.validateRecords();
		try {
			if (System.getProperty(CRAM_DECODE_THREADS_PROPERTY) == null) {
				int autoThreads = Math.min(Runtime.getRuntime().availableProcessors(), MAX_AUTO_CRAM_DECODE_THREADS);
				int autoDepth = System.getProperty(CRAM_DECODE_DEPTH_PROPERTY) == null ? 2 * autoThreads : depth;
				CramDecodeSettings.setDecodeThreads(autoThreads, autoDepth);
				log.info(String.format("Decoding CRAM on %d threads (set -D%s to change)", autoThreads, CRAM_DECODE_THREADS_PROPERTY));
			}
			if (System.getProperty(CRAM_SKIP_TAGS_PROPERTY) == null) {
				CramDecodeSettings.setSkipTag(CramDecodeSettings.skipAllBut(READ_TAGS_TO_DECODE));
				log.info(String.format("Skipping CRAM decode of all tags except GRIDSS tags and standard SAM tags other than MD and AS (set -D%s to change)", CRAM_SKIP_TAGS_PROPERTY));
			}
			if (!Boolean.parseBoolean(System.getProperty(CRAM_VALIDATE_RECORDS_PROPERTY, "false"))) {
				// GRIDSS reads LENIENT, so validation only logs warnings; it was ~4% of AnnotateVariants CPU
				CramDecodeSettings.setValidateRecords(false);
				log.info(String.format("Not validating decoded CRAM records (set -D%s=true to change)", CRAM_VALIDATE_RECORDS_PROPERTY));
			}
			return super.doWork(threadpool);
		} finally {
			CramDecodeSettings.setDecodeThreads(threads, depth);
			CramDecodeSettings.setSkipTag(skipTag);
			CramDecodeSettings.setValidateRecords(validateRecords);
		}
	}
	@Override
	public CloseableIterator<VariantContextDirectedEvidence> iterator(CloseableIterator<VariantContextDirectedEvidence> calls, ExecutorService threadpool) {
		AllocateEvidence ae = new AllocateEvidence();
		AnnotateReferenceCoverage arc = new AnnotateReferenceCoverage();
		AnnotateInexactHomology ihom = new AnnotateInexactHomology();
		copyInputs(ae);
		copyInputs(arc);
		copyInputs(ihom);
		ae.INPUT_VCF = INPUT_VCF; // needed for caching 
		if (sharedCoverageDecode) {
			shareDecodeWithCoverage();
		}
		calls = new AsyncBufferedIterator<VariantContextDirectedEvidence>(ae.iterator(calls, threadpool), 128, 2, "AllocateEvidence");
		//List<VariantContextDirectedEvidence> callsList = calls.stream().collect(Collectors.toList());
		calls = new AsyncBufferedIterator<VariantContextDirectedEvidence>(arc.iterator(calls, threadpool), 128, 2, "AnnotateReferenceCoverage");

		calls = ihom.iterator(calls, threadpool);
		AnnotateAlleleFraction aaf = new AnnotateAlleleFraction(new AlleleFractionAnnotator(getContext(), getSamEvidenceSources()));
		return aaf.iterator(calls, threadpool);
	}
	/**
	 * Must run before ae.iterator(): its read-ahead threads start decoding straight away.
	 */
	private void shareDecodeWithCoverage() {
		int windowSize = AnnotateReferenceCoverage.coverageWindowSize(getContext(), getSamEvidenceSources());
		// allocation can move a call within its evidence window; windowSize is far larger
		List<int[]> queries = coverageQueries(windowSize);
		QueryInterval[] decodeIntervals = windowedDecode ? decodeIntervals() : null;
		for (SAMEvidenceSource ses : getSamEvidenceSources()) {
			CoverageReadTee tee = ses.shareDecodeWithCoverage(sharedDecodeMaxCoverageReads, sharedDecodeMaxEvidenceRecords);
			if (tee == null) {
				log.info("Not sharing the decode of " + ses.getFile() + " with reference coverage: evidence reads a different file");
				continue;
			}
			int maxEvidenceWindow = SequentialReferenceCoverageLookup.maxEvidenceWindow(ses.getMetrics().getIdsvMetrics(), ses.getReadPairConcordanceCalculator());
			tee.setCountableWindows(new CoverageReadWindows(queries, windowSize, maxEvidenceWindow, getContext().getDictionary().size()));
			tee.setDecodeIntervals(decodeIntervals);
		}
	}
	/**
	 * Intervals holding every read that can affect a call's annotation.
	 *
	 * Evidence is allocated to a call only if its breakend, plus the breakend margin, overlaps the call, and an
	 * evidence breakend is within the maximum evidence window of its read's alignment. Allocation can move a call
	 * to the breakend of an allocated evidence, and reference coverage at the moved call counts reads starting up to
	 * the maximum evidence window before it. maximumWindowSize of each input bounds each of these distances, so twice the largest bounds
	 * how far a read that matters can be from the call.
	 */
	private QueryInterval[] decodeIntervals() {
		// per input: maximumWindowSize of several inputs counts only the last one's fragment size and read length
		int maxWindow = getSamEvidenceSources().stream()
				.mapToInt(ses -> SAMEvidenceSource.maximumWindowSize(getContext(), Collections.singletonList(ses), getAssemblySource()))
				.max().orElse(SAMEvidenceSource.maximumWindowSize(getContext(), getSamEvidenceSources(), getAssemblySource()));
		int margin = 2 * maxWindow + 1;
		SAMSequenceDictionary dict = getContext().getDictionary();
		List<QueryInterval> intervals = new ArrayList<>();
		for (int[] q : coverageQueries(margin)) {
			int length = dict.getSequence(q[0]).getSequenceLength();
			int start = Math.max(1, Math.min(length, q[1]));
			int end = Math.max(start, Math.min(length, q[2]));
			intervals.add(new QueryInterval(q[0], start, end));
		}
		if (intervals.isEmpty()) return null;
		QueryInterval[] merged = QueryInterval.optimizeIntervals(intervals.toArray(new QueryInterval[0]));
		long bases = 0;
		for (QueryInterval qi : merged) bases += qi.end - qi.start + 1;
		log.info(String.format("Decoding only reads within %d bases of calls: %d intervals, %d bases", margin, merged.length, bases));
		return merged;
	}
	private List<int[]> coverageQueries(int margin) {
		List<int[]> queries = new ArrayList<>();
		try (CloseableIterator<VariantContextDirectedEvidence> it = getBreakends(INPUT_VCF)) {
			while (it.hasNext()) {
				BreakendSummary bs = it.next().getBreakendSummary();
				queries.add(new int[] { bs.referenceIndex, bs.start - 1 - margin, bs.end + margin });
			}
		}
		return queries;
	}
	public static void main(String[] argv) {
        System.exit(new AnnotateVariants().instanceMain(argv));
    }
}
