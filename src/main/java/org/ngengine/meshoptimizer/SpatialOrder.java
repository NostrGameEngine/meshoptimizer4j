package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * Stable spatial reordering and point clustering.
 */
public final strictfp class SpatialOrder {
    private SpatialOrder() {}

    // Insert two zero bits after each of the 20 low bits (Fabian Giesen, 2009).
    private static long part1By2(long x) {
        x &= 0x000fffffL;
        x = (x ^ (x << 32)) & 0x000f00000000ffffL;
        x = (x ^ (x << 16)) & 0x000f0000ff0000ffL;
        x = (x ^ (x << 8)) & 0x000f00f00f00f00fL;
        x = (x ^ (x << 4)) & 0x00c30c30c30c30c3L;
        return (x ^ (x << 2)) & 0x0249249249249249L;
    }

    static float computeBounds(float[] positions, int count, int stride, float[] min, float[] max) {
        Arrays.fill(min, Float.MAX_VALUE);
        Arrays.fill(max, -Float.MAX_VALUE);
        for (int i = 0; i < count; i++) {
            for (int j = 0; j < 3; j++) {
                float value = positions[i * stride + j];
                min[j] = min[j] > value ? value : min[j];
                max[j] = max[j] < value ? value : max[j];
            }
        }
        float extent = 0f;
        for (int i = 0; i < 3; i++) {
            float span = max[i] - min[i];
            extent = span < extent ? extent : span;
        }
        return extent;
    }

    private static long[] computeKeys(float[] positions, int count, int stride, boolean morton) {
        float[] min = new float[3];
        float[] max = new float[3];
        float extent = computeBounds(positions, count, stride, min, max);
        float scale = extent == 0 ? 0f : 65535f / extent;
        long[] keys = new long[count];
        for (int i = 0; i < count; i++) {
            int offset = i * stride;
            int x = (int) ((positions[offset] - min[0]) * scale + 0.5f);
            int y = (int) ((positions[offset + 1] - min[1]) * scale + 0.5f);
            int z = (int) ((positions[offset + 2] - min[2]) * scale + 0.5f);
            keys[i] =
                    morton
                            ? part1By2(x) | (part1By2(y) << 1) | (part1By2(z) << 2)
                            : (long) x | ((long) y << 20) | ((long) z << 40);
        }
        return keys;
    }

    private static void radixPass(
            int[] target, int[] source, long[] keys, int count, int shift, int[] histogram) {
        Arrays.fill(histogram, 0);
        int mask = histogram.length - 1;
        for (int i = 0; i < count; i++) {
            histogram[(int) (keys[i] >>> shift) & mask]++;
        }
        prefixSum(histogram);
        for (int i = 0; i < count; i++) {
            int index = source[i];
            target[histogram[(int) (keys[index] >>> shift) & mask]++] = index;
        }
    }

    static void prefixSum(int[] histogram) {
        int sum = 0;
        for (int i = 0; i < histogram.length; i++) {
            int count = histogram[i];
            histogram[i] = sum;
            sum += count;
        }
    }

    /**
     * Writes a Morton-ordered old-to-new vertex remap.
     */
    public static void spatialSortRemap(
            int[] destination, float[] positions, int vertexCount, int positionStride) {
        int stride = Checks.positions(positions, vertexCount, positionStride);
        require(destination.length >= vertexCount, "Remap destination too small");
        if (vertexCount == 0) {
            return;
        }
        long[] keys = computeKeys(positions, vertexCount, stride, true);
        int[] scratch = new int[vertexCount];
        int[] histogram = new int[1024];
        for (int i = 0; i < vertexCount; i++) {
            destination[i] = i;
        }
        for (int pass = 0; pass < 5; pass++) {
            boolean even = (pass & 1) == 0;
            radixPass(
                    even ? scratch : destination,
                    even ? destination : scratch,
                    keys,
                    vertexCount,
                    pass * 10,
                    histogram);
        }
        for (int i = 0; i < vertexCount; i++) {
            destination[scratch[i]] = i;
        }
    }

    /**
     * Sorts triangles by the Morton order of their centroids. Supports in-place use.
     */
    public static void spatialSortTriangles(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int positionStride) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        int stride = Checks.positions(positions, vertexCount, positionStride);
        require(destination.length >= indexCount, "Index destination too small");
        int faces = indexCount / 3;
        float[] centroids = new float[indexCount];
        for (int i = 0; i < indexCount; i += 3) {
            int a = indices[i] * stride;
            int b = indices[i + 1] * stride;
            int c = indices[i + 2] * stride;
            for (int j = 0; j < 3; j++) {
                centroids[i + j] = (positions[a + j] + positions[b + j] + positions[c + j]) / 3f;
            }
        }
        int[] remap = new int[faces];
        spatialSortRemap(remap, centroids, faces, 12);
        if (destination == indices) {
            indices = Arrays.copyOf(indices, indexCount);
        }
        for (int i = 0; i < faces; i++) {
            System.arraycopy(indices, i * 3, destination, remap[i] * 3, 3);
        }
    }

    /**
     * Groups points into contiguous clusters, writing a new-to-old vertex order.
     */
    public static void spatialClusterPoints(
            int[] destination,
            float[] positions,
            int vertexCount,
            int positionStride,
            int clusterSize) {
        int stride = Checks.positions(positions, vertexCount, positionStride);
        require(
                clusterSize > 0 && destination.length >= vertexCount,
                "Invalid cluster size or destination");
        if (vertexCount == 0) {
            return;
        }
        long[] keys = computeKeys(positions, vertexCount, stride, false);
        int[][] order = new int[3][vertexCount];
        int[] scratch = new int[vertexCount];
        int[] histogram = new int[256];
        for (int k = 0; k < 3; k++) {
            for (int i = 0; i < vertexCount; i++) {
                order[k][i] = i;
            }
            radixPass(scratch, order[k], keys, vertexCount, k * 20, histogram);
            radixPass(order[k], scratch, keys, vertexCount, k * 20 + 8, histogram);
        }
        splitPoints(
                destination,
                order,
                keys,
                0,
                vertexCount,
                scratch,
                new boolean[vertexCount],
                clusterSize);
    }

    private static void splitPoints(
            int[] destination,
            int[][] order,
            long[] keys,
            int offset,
            int count,
            int[] scratch,
            boolean[] rightSide,
            int clusterSize) {
        if (count <= clusterSize) {
            System.arraycopy(order[0], offset, destination, offset, count);
            return;
        }

        int bestAxis = -1;
        int bestDimension = 0;
        for (int k = 0; k < 3; k++) {
            int mask = (1 << 20) - 1;
            int last = (int) (keys[order[k][offset + count - 1]] >>> (k * 20)) & mask;
            int first = (int) (keys[order[k][offset]] >>> (k * 20)) & mask;
            int dimension = last - first;
            if (dimension >= bestDimension) {
                bestDimension = dimension;
                bestAxis = k;
            }
        }
        int split = (int) (((long) count / 2 + clusterSize - 1) / clusterSize * clusterSize);
        for (int i = 0; i < count; i++) {
            rightSide[order[bestAxis][offset + i]] = i >= split;
        }

        for (int k = 0; k < 3; k++) {
            if (k == bestAxis) {
                continue;
            }
            int[] axis = order[k];
            System.arraycopy(axis, offset, scratch, 0, count);
            int left = offset;
            int right = offset + split;
            for (int i = 0; i < count; i++) {
                int point = scratch[i];
                axis[rightSide[point] ? right++ : left++] = point;
            }
        }
        splitPoints(destination, order, keys, offset, split, scratch, rightSide, clusterSize);
        splitPoints(
                destination,
                order,
                keys,
                offset + split,
                count - split,
                scratch,
                rightSide,
                clusterSize);
    }
}
