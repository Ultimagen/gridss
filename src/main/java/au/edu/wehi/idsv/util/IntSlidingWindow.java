package au.edu.wehi.idsv.util;

/**
 * A SlidingWindowList&lt;Integer&gt; without boxing, where an unset or expired element reads as 0
 *
 * Only the windowSize elements with the highest index are retained.
 */
public final class IntSlidingWindow {
	private final int[] buffer;
	private int headIndex = -1;
	public IntSlidingWindow(int windowSize) {
		if (windowSize <= 0) throw new IllegalArgumentException("Window size must be positive");
		buffer = new int[windowSize];
	}
	public int getWindowSize() {
		return buffer.length;
	}
	public int size() {
		return headIndex + 1;
	}
	/**
	 * @return element at index, 0 if unset or expired
	 */
	public int get(int index) {
		if (index <= headIndex - buffer.length) return 0;
		if (index > headIndex) throw new IndexOutOfBoundsException("Index: " + index + ", Size: " + size());
		return buffer[index % buffer.length];
	}
	/**
	 * Sets the element at index, which becomes the highest index. Elements skipped over are unset.
	 * Does nothing if index has expired.
	 */
	public void set(int index, int value) {
		if (index <= headIndex - buffer.length) return;
		for (int i = headIndex + 1; i < index && i < headIndex + buffer.length + 1; i++) {
			buffer[i % buffer.length] = 0;
		}
		buffer[index % buffer.length] = value;
		headIndex = index;
	}
}
