package au.edu.wehi.idsv;
// Copy of SequentialReferenceCoverageLookup at 1.1.0, with boxed queues and windows, to test the unboxed version gives the same counts

import au.edu.wehi.idsv.util.SlidingWindowList;
import au.edu.wehi.idsv.visualisation.TrackedBuffer;
import com.google.common.collect.*;
import gridss.analysis.IdsvMetrics;
import htsjdk.samtools.SAMRecord;

import java.io.Closeable;
import java.util.Iterator;
import java.util.List;
import java.util.PriorityQueue;

/**
 * Counts the number of reads and read pairs providing support for the
 * absence of a structural variation at a given position
 * 
 * @author Daniel Cameron
 *
 */
public class OriginalSequentialReferenceCoverageLookup implements Closeable, ReferenceCoverageLookup, TrackedBuffer {
	private final int category;
	private final List<Closeable> toClose = Lists.newArrayList();
	private final PeekingIterator<CoverageRead> reads;
	private final PriorityQueue<Integer> currentReferenceRead = Queues.newPriorityQueue();
	private final PriorityQueue<Integer> currentStartReferencePairs = Queues.newPriorityQueue();
	private final PriorityQueue<Integer> currentEndReferencePairs = Queues.newPriorityQueue();
	/**
	 * Maximum distance from read alignment start to last concordant support position 
	 */
	private final int maxEvidenceWindow;
	private int currentReferenceIndex = -1;
	private int currentPosition;
	private int largestWindow;
	private SlidingWindowList<Integer> readCounts;
	private SlidingWindowList<Integer> pairCounts;
	/**
	 * Used to check the data is sequential
	 */
	private CoverageRead lastRead;
	/**
	 * Creates a reference lookup from the given reads
	 * @param context processing context
	 * @param windowSize window size of out-of-order querying.
	 * @param maxFragmentSize maximum fragment
	 * @param reads reads to process. <b>Must</b> be coordinate sorted
	 */
	public OriginalSequentialReferenceCoverageLookup(Iterator<SAMRecord> it, IdsvMetrics metrics, ReadPairConcordanceCalculator pairing, int windowSize, int category) {
		this(it, metrics, pairing, windowSize, category, true);
	}
	public OriginalSequentialReferenceCoverageLookup(Iterator<SAMRecord> it, IdsvMetrics metrics, ReadPairConcordanceCalculator pairing, int windowSize, int category, boolean ignoreDuplicates) {
		this(Iterators.transform(Iterators.filter(it, r -> CoverageRead.isCounted(r, ignoreDuplicates)), r -> CoverageRead.create(r, pairing)),
				it, metrics, pairing, windowSize, category);
	}
	/**
	 * Creates a reference lookup from reads already filtered by {@link CoverageRead#isCounted(SAMRecord, boolean)}
	 */
	public static OriginalSequentialReferenceCoverageLookup fromCoverageReads(Iterator<CoverageRead> it, IdsvMetrics metrics, ReadPairConcordanceCalculator pairing, int windowSize, int category) {
		return new OriginalSequentialReferenceCoverageLookup(it, it, metrics, pairing, windowSize, category);
	}
	private OriginalSequentialReferenceCoverageLookup(Iterator<CoverageRead> it, Iterator<?> source, IdsvMetrics metrics, ReadPairConcordanceCalculator pairing, int windowSize, int category) {
		if (source instanceof Closeable) toClose.add((Closeable)source);
		this.reads = Iterators.peekingIterator(it);
		this.largestWindow = windowSize;
		this.maxEvidenceWindow = maxEvidenceWindow(metrics, pairing);
		this.category = category;
	}
	public static int maxEvidenceWindow(IdsvMetrics metrics, ReadPairConcordanceCalculator pairing) {
		return Math.max(metrics.MAX_READ_LENGTH, Math.max(metrics.MAX_READ_MAPPED_LENGTH, pairing != null ? pairing.maxConcordantFragmentSize() : 0));
	}
	public void close() {
		for (Closeable c : toClose) {
			try {
				c.close();
			} catch (Exception e) {
				e.printStackTrace();
			}
		}
		toClose.clear();
	}
	private int getCount(SlidingWindowList<Integer> counts, int referenceIndex, int position) {
		if (counts.size() <= position) return 0;
		// 10 10 0 good
		// 2 1 1 good
		// 0 1 1 bad
		if (position < counts.size() - counts.getWindowSize()) throw new IllegalArgumentException(String.format("position %d outside of window of size %d ending at position %d", position, counts.getWindowSize(), counts.size()));
		Integer count = counts.get(position);
		if (count == null) return 0;
		return (int)count;
	}
	/* (non-Javadoc)
	 * @see au.edu.wehi.idsv.ReferenceCoverageLookup#readsSupportingNoBreakendAfter(int, int)
	 */
	@Override
	public int readsSupportingNoBreakendAfter(int referenceIndex, int position) {
		ensure(referenceIndex, position);
		return getCount(readCounts, referenceIndex, position);
	}
	/* (non-Javadoc)
	 * @see au.edu.wehi.idsv.ReferenceCoverageLookup#readPairsSupportingNoBreakendAfter(int, int)
	 */
	@Override
	public int readPairsSupportingNoBreakendAfter(int referenceIndex, int position) {
		ensure(referenceIndex, position);
		return getCount(pairCounts, referenceIndex, position);
	}
	/**
	 * Ensures the given position has been processed
	 * @param referenceIndex
	 * @param position
	 */
	private void ensure(int referenceIndex, int position) {
		if (currentReferenceIndex == referenceIndex) {
			if (position < currentPosition - largestWindow) {
				throw new IllegalArgumentException(String.format("Unable to rewind from position %d to %d", currentPosition, position));
			}
			if (position <= currentPosition) {
				// already processed
				return;
			}
		} else {
			if (currentReferenceIndex > referenceIndex) throw new IllegalArgumentException(String.format("Unable to rewind from reference index %d to %d", currentReferenceIndex, referenceIndex));
			currentReferenceIndex = referenceIndex;
			currentPosition = 0;
			currentReferenceRead.clear();
			currentStartReferencePairs.clear();
			currentEndReferencePairs.clear();
			readCounts = new SlidingWindowList<Integer>(largestWindow);
			pairCounts = new SlidingWindowList<Integer>(largestWindow);
		}
		// skip until we're close to out window
		while (reads.hasNext() && reads.peek().referenceIndex < currentReferenceIndex) {
			checkOrdered(reads.next());
		}
		while (reads.hasNext() && reads.peek().referenceIndex == currentReferenceIndex && reads.peek().alignmentStart < position - largestWindow - maxEvidenceWindow) {
			checkOrdered(reads.next());
		}
		// track evidence that could be in our window 
		while (reads.hasNext() && reads.peek().referenceIndex == currentReferenceIndex && reads.peek().alignmentStart < position - largestWindow) {
			addRead(checkOrdered(reads.next()));
		}
		// Call all position not previously called up to largestWindow bases before our target position
		for (currentPosition = Math.max(currentPosition + 1, position - largestWindow); currentPosition <= position; currentPosition++) {
			while (reads.hasNext() && reads.peek().referenceIndex == currentReferenceIndex && reads.peek().alignmentStart == currentPosition) {
				addRead(checkOrdered(reads.next()));
			}
			flushQueues();
			readCounts.set(currentPosition, currentReferenceRead.size());
			pairCounts.set(currentPosition, currentEndReferencePairs.size() - currentStartReferencePairs.size());
		}
		currentPosition--;
	}
	private CoverageRead checkOrdered(CoverageRead read) {
		if (lastRead != null && (read.referenceIndex < lastRead.referenceIndex ||
				(read.referenceIndex == lastRead.referenceIndex && read.alignmentStart < lastRead.alignmentStart))) {
			throw new IllegalStateException(String.format("Input is not sorted: read at %d:%d after read at %d:%d",
					read.referenceIndex,
					read.alignmentStart,
					lastRead.referenceIndex,
					lastRead.alignmentStart));
		}
		lastRead = read;
		return read;
	}
	private void addRead(CoverageRead read) {
		// TODO: process CIGAR instead of just taking the whole alignment length as support for the reference
		currentReferenceRead.add(read.alignmentEnd);
		if (read.pairMateStart != 0) {
			currentStartReferencePairs.add(read.alignmentEnd);
			currentEndReferencePairs.add(read.pairMateStart);
		}
	}
	/**
	 * Flushes the queues of all reads that no longer support the reference
	 * at the given current position
	 */
	private void flushQueues() {
		while (!currentReferenceRead.isEmpty() && currentReferenceRead.peek() <= currentPosition) currentReferenceRead.poll();
		while (!currentStartReferencePairs.isEmpty() && currentStartReferencePairs.peek() <= currentPosition) currentStartReferencePairs.poll();
		while (!currentEndReferencePairs.isEmpty() && currentEndReferencePairs.peek() <= currentPosition) currentEndReferencePairs.poll();
	}
	private String trackedBufferName_currentReferenceRead = "coverage.currentReferenceRead";
	private String trackedBufferName_currentStartReferencePairs = "coverage.currentStartReferencePairs";
	private String trackedBufferName_currentEndReferencePairs = "coverage.currentEndReferencePairs";
	@Override
	public void setTrackedBufferContext(String context) {
		this.trackedBufferName_currentReferenceRead = context + ".coverage.currentReferenceRead";
		this.trackedBufferName_currentStartReferencePairs = context + ".coverage.currentStartReferencePairs";
		this.trackedBufferName_currentEndReferencePairs = context + ".coverage.currentEndReferencePairs";
	}
	@Override
	public List<NamedTrackedBuffer> currentTrackedBufferSizes() {
		return ImmutableList.of(
				new NamedTrackedBuffer(trackedBufferName_currentReferenceRead, currentReferenceRead.size()),
				new NamedTrackedBuffer(trackedBufferName_currentStartReferencePairs, currentStartReferencePairs.size()),
				new NamedTrackedBuffer(trackedBufferName_currentEndReferencePairs, currentEndReferencePairs.size())
				);
	}
	@Override
	public int getCategory() {
		return category;
	}
}
