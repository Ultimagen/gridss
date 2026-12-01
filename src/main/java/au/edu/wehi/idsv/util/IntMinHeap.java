package au.edu.wehi.idsv.util;

import java.util.Arrays;
import java.util.NoSuchElementException;

/**
 * Binary min-heap of ints: a PriorityQueue&lt;Integer&gt; without boxing
 */
public final class IntMinHeap {
	private int[] heap = new int[64];
	private int size = 0;
	public int size() {
		return size;
	}
	public boolean isEmpty() {
		return size == 0;
	}
	public void clear() {
		size = 0;
	}
	public void add(int value) {
		if (size == heap.length) heap = Arrays.copyOf(heap, 2 * heap.length);
		int i = size++;
		while (i > 0) {
			int parent = (i - 1) >>> 1;
			if (heap[parent] <= value) break;
			heap[i] = heap[parent];
			i = parent;
		}
		heap[i] = value;
	}
	/**
	 * @return smallest value; the heap must not be empty
	 */
	public int peek() {
		if (size == 0) throw new NoSuchElementException();
		return heap[0];
	}
	public int poll() {
		int min = peek();
		int last = heap[--size];
		int i = 0;
		int half = size >>> 1;
		while (i < half) {
			int child = 2 * i + 1;
			if (child + 1 < size && heap[child + 1] < heap[child]) child++;
			if (last <= heap[child]) break;
			heap[i] = heap[child];
			i = child;
		}
		heap[i] = last;
		return min;
	}
}
