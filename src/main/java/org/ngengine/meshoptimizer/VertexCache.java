package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * Triangle reordering for vertex reuse, based on Forsyth (2006) and Sander et al. (2007).
 */
public final strictfp class VertexCache {
    private static final int CACHE_SIZE = 16;

    private static final float[] CACHE = {
        0f, 0.779f, 0.791f, 0.789f, 0.981f, 0.843f, 0.726f, 0.847f, 0.882f, 0.867f, 0.799f, 0.642f, 0.613f,
        0.600f, 0.568f, 0.372f, 0.234f
    };
    private static final float[] LIVE = {
        0f, 0.995f, 0.713f, 0.450f, 0.404f, 0.059f, 0.005f, 0.147f, 0.006f
    };
    private static final float[] STRIP_CACHE = {
        0f, 1f, 1f, 1f, 0.453f, 0.561f, 0.490f, 0.459f, 0.179f, 0.526f, 0f, 0.227f, 0.184f, 0.490f, 0.112f,
        0.050f, 0.131f
    };
    private static final float[] STRIP_LIVE = {
        0f, 0.956f, 0.786f, 0.577f, 0.558f, 0.618f, 0.549f, 0.499f, 0.489f
    };

    private VertexCache() {}

    private static final class TriangleAdjacency {
        private final int[] counts;
        private final int[] offsets;
        private final int[] data;

        private TriangleAdjacency(int[] indices, int indexCount, int vertexCount) {
            counts = new int[vertexCount];
            offsets = new int[vertexCount];
            data = new int[indexCount];

            for (int i = 0; i < indexCount; i++) {
                counts[indices[i]]++;
            }
            int offset = 0;
            for (int i = 0; i < vertexCount; i++) {
                offsets[i] = offset;
                offset += counts[i];
            }

            for (int i = 0; i < indexCount; i++) {
                data[offsets[indices[i]]++] = i / 3;
            }
            for (int i = 0; i < vertexCount; i++) {
                offsets[i] -= counts[i];
            }
        }
    }

    /**
     * Optimizes a triangle list for a modern GPU vertex cache. Supports in-place use.
     */
    public static void optimizeVertexCache(
            int[] destination, int[] indices, int indexCount, int vertexCount) {
        optimize(destination, indices, indexCount, vertexCount, CACHE, LIVE);
    }

    /**
     * Optimizes a triangle list for compact index encoding. Supports in-place use.
     */
    public static void optimizeVertexCacheStrip(
            int[] destination, int[] indices, int indexCount, int vertexCount) {
        optimize(destination, indices, indexCount, vertexCount, STRIP_CACHE, STRIP_LIVE);
    }

    private static void optimize(
            int[] destination,
            int[] indices,
            int indexCount,
            int vertexCount,
            float[] cacheScores,
            float[] liveScores) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        require(destination.length >= indexCount, "Index destination too small");
        if (indexCount == 0) {
            return;
        }
        if (destination == indices) {
            indices = Arrays.copyOf(indices, indexCount);
        }

        int faces = indexCount / 3;
        TriangleAdjacency adjacency = new TriangleAdjacency(indices, indexCount, vertexCount);
        int[] counts = adjacency.counts;
        int[] offsets = adjacency.offsets;
        int[] triangles = adjacency.data;

        boolean[] emitted = new boolean[faces];
        float[] vertexScores = new float[vertexCount];
        float[] triangleScores = new float[faces];
        for (int i = 0; i < vertexCount; i++) {
            vertexScores[i] = cacheScores[0] + liveScores[Math.min(counts[i], 8)];
        }
        for (int i = 0; i < faces; i++) {
            int offset = i * 3;
            triangleScores[i] =
                    vertexScores[indices[offset]]
                            + vertexScores[indices[offset + 1]]
                            + vertexScores[indices[offset + 2]];
        }

        int[] cache = new int[CACHE_SIZE + 4];
        int[] newCache = new int[CACHE_SIZE + 4];
        int cacheCount = 0;
        int currentTriangle = 0;
        int inputCursor = 1;
        int output = 0;

        while (currentTriangle != -1) {
            int offset = currentTriangle * 3;
            int a = indices[offset];
            int b = indices[offset + 1];
            int c = indices[offset + 2];
            destination[output++] = a;
            destination[output++] = b;
            destination[output++] = c;
            emitted[currentTriangle] = true;
            triangleScores[currentTriangle] = 0;

            newCache[0] = a;
            newCache[1] = b;
            newCache[2] = c;
            int cacheWrite = 3;
            for (int i = 0; i < cacheCount; i++) {
                int index = cache[i];
                newCache[cacheWrite] = index;
                if (index != a && index != b && index != c) {
                    cacheWrite++;
                }
            }
            int[] temp = cache;
            cache = newCache;
            newCache = temp;
            cacheCount = Math.min(cacheWrite, CACHE_SIZE);

            for (int k = 0; k < 3; k++) {
                int vertex = indices[offset + k];
                int begin = offsets[vertex];
                int end = begin + counts[vertex];
                for (int i = begin; i < end; i++) {
                    if (triangles[i] == currentTriangle) {
                        triangles[i] = triangles[end - 1];
                        counts[vertex]--;
                        break;
                    }
                }
            }

            int bestTriangle = -1;
            float bestScore = 0;
            for (int i = 0; i < cacheWrite; i++) {
                int vertex = cache[i];
                int count = counts[vertex];
                if (count == 0) {
                    continue;
                }

                int cachePosition = i >= CACHE_SIZE ? -1 : i;
                float score = cacheScores[1 + cachePosition] + liveScores[Math.min(count, 8)];
                float difference = score - vertexScores[vertex];
                vertexScores[vertex] = score;

                int begin = offsets[vertex];
                int end = begin + count;
                for (int j = begin; j < end; j++) {
                    int triangle = triangles[j];
                    float triangleScore = triangleScores[triangle] + difference;
                    if (bestScore < triangleScore) {
                        bestTriangle = triangle;
                        bestScore = triangleScore;
                    }
                    triangleScores[triangle] = triangleScore;
                }
            }

            currentTriangle = bestTriangle;
            if (currentTriangle == -1) {
                while (inputCursor < faces && emitted[inputCursor]) {
                    inputCursor++;
                }
                currentTriangle = inputCursor < faces ? inputCursor : -1;
            }
        }
        assert output == indexCount;
    }

    /**
     * Optimizes a triangle list for a FIFO cache of the specified size. Supports in-place use.
     */
    public static void optimizeVertexCacheFifo(
            int[] destination, int[] indices, int indexCount, int vertexCount, int cacheSize) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        require(
                destination.length >= indexCount && cacheSize >= 3,
                "Invalid destination or FIFO cache size");
        if (indexCount == 0) {
            return;
        }
        if (destination == indices) {
            indices = Arrays.copyOf(indices, indexCount);
        }

        TriangleAdjacency adjacency = new TriangleAdjacency(indices, indexCount, vertexCount);
        int[] live = adjacency.counts.clone();
        int[] cache = new int[vertexCount];
        int[] deadEnd = new int[indexCount];
        boolean[] emitted = new boolean[indexCount / 3];
        int top = 0;
        int currentVertex = 0;
        int timestamp = cacheSize + 1;
        int inputCursor = 1;
        int output = 0;

        while (currentVertex != -1) {
            int candidates = top;
            int begin = adjacency.offsets[currentVertex];
            int end = begin + adjacency.counts[currentVertex];
            for (int j = begin; j < end; j++) {
                int triangle = adjacency.data[j];
                if (emitted[triangle]) {
                    continue;
                }
                for (int k = 0; k < 3; k++) {
                    int vertex = indices[triangle * 3 + k];
                    destination[output++] = vertex;
                    deadEnd[top++] = vertex;
                    live[vertex]--;
                    if (Integer.compareUnsigned(timestamp - cache[vertex], cacheSize) > 0) {
                        cache[vertex] = timestamp++;
                    }
                }
                emitted[triangle] = true;
            }

            currentVertex = -1;
            int bestPriority = -1;
            for (int j = candidates; j < top; j++) {
                int vertex = deadEnd[j];
                if (live[vertex] > 0) {
                    int age = timestamp - cache[vertex];
                    int priority =
                            Integer.compareUnsigned(2 * live[vertex] + age, cacheSize) <= 0
                                    ? age
                                    : 0;
                    if (priority > bestPriority) {
                        currentVertex = vertex;
                        bestPriority = priority;
                    }
                }
            }
            if (currentVertex == -1) {
                while (top > 0 && currentVertex == -1) {
                    int vertex = deadEnd[--top];
                    if (live[vertex] > 0) {
                        currentVertex = vertex;
                    }
                }
            }
            if (currentVertex == -1) {
                while (inputCursor < vertexCount && live[inputCursor] == 0) {
                    inputCursor++;
                }
                currentVertex = inputCursor < vertexCount ? inputCursor : -1;
            }
        }

        assert output == indexCount;
    }
}
