package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * Overdraw optimization based on Sander, Nehab and Barczak (2007).
 */
public final strictfp class Overdraw {
    private static final int CACHE_SIZE = 16;

    private Overdraw() {}

    private static final class Cache {
        private final int[] timestamps;
        private int timestamp;

        private Cache(int vertexCount) {
            timestamps = new int[vertexCount];
        }

        private void flush() {
            timestamp += CACHE_SIZE + 1;
        }

        private int update(int[] indices, int face) {
            int misses = 0;
            for (int i = face * 3; i < face * 3 + 3; i++) {
                int vertex = indices[i];
                if (Integer.compareUnsigned(timestamp - timestamps[vertex], CACHE_SIZE) > 0) {
                    timestamps[vertex] = timestamp++;
                    misses++;
                }
            }
            return misses;
        }
    }

    /**
     * Reorders a cache-optimized triangle list for reduced overdraw. Supports in-place use.
     */
    public static void optimizeOverdraw(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int positionStride,
            float threshold) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        final int stride = Checks.positions(positions, vertexCount, positionStride);
        require(destination.length >= indexCount, "Index destination too small");
        if (indexCount == 0) {
            return;
        }
        if (destination == indices) {
            indices = Arrays.copyOf(indices, indexCount);
        }

        int faces = indexCount / 3;
        Cache cache = new Cache(vertexCount);
        cache.flush();
        int[] hard = new int[faces];
        int hardCount = 0;
        for (int i = 0; i < faces; i++) {
            int misses = cache.update(indices, i);
            if (i == 0 || misses == 3) {
                hard[hardCount++] = i;
            }
        }

        Arrays.fill(cache.timestamps, 0);
        cache.timestamp = 0;
        int[] clusters = new int[faces + 1];
        int clusterCount = 0;
        for (int i = 0; i < hardCount; i++) {
            int start = hard[i];
            int end = i + 1 < hardCount ? hard[i + 1] : faces;
            cache.flush();
            int misses = 0;
            for (int face = start; face < end; face++) {
                misses += cache.update(indices, face);
            }
            float target = threshold * ((float) misses / (end - start));
            clusters[clusterCount++] = start;
            cache.flush();
            int runningMisses = 0;
            int runningFaces = 0;
            for (int face = start; face < end; face++) {
                runningMisses += cache.update(indices, face);
                runningFaces++;
                if ((float) runningMisses / runningFaces <= target) {
                    clusters[clusterCount++] = face + 1;
                    cache.flush();
                    runningMisses = 0;
                    runningFaces = 0;
                }
            }
            // Merge the trailing subcluster, which rarely reaches the target ACMR.
            if (clusters[clusterCount - 1] != start) {
                clusterCount--;
            }
        }

        float[] sortData =
                calculateSortData(
                        indices,
                        indexCount,
                        positions,
                        vertexCount,
                        stride,
                        clusters,
                        clusterCount);
        float max = 1e-3f;
        for (float value : sortData) {
            float magnitude = Math.abs(value);
            max = max < magnitude ? magnitude : max;
        }
        int[] histogram = new int[1 << 11];
        short[] keys = new short[clusterCount];
        for (int i = 0; i < clusterCount; i++) {
            keys[i] = (short) Quantization.quantizeUnorm(0.5f - 0.5f * (sortData[i] / max), 11);
            histogram[keys[i]]++;
        }
        SpatialOrder.prefixSum(histogram);

        int[] order = new int[clusterCount];
        for (int i = 0; i < clusterCount; i++) {
            order[histogram[keys[i]]++] = i;
        }
        int output = 0;
        for (int cluster : order) {
            int start = clusters[cluster] * 3;
            int end = cluster + 1 < clusterCount ? clusters[cluster + 1] * 3 : indexCount;
            System.arraycopy(indices, start, destination, output, end - start);
            output += end - start;
        }
    }

    private static float[] calculateSortData(
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int stride,
            int[] clusters,
            int clusterCount) {
        float meshX = 0;
        float meshY = 0;
        float meshZ = 0;
        for (int i = 0; i < vertexCount; i++) {
            meshX += positions[i * stride];
            meshY += positions[i * stride + 1];
            meshZ += positions[i * stride + 2];
        }
        meshX /= vertexCount;
        meshY /= vertexCount;
        meshZ /= vertexCount;

        float[] result = new float[clusterCount];
        for (int cluster = 0; cluster < clusterCount; cluster++) {
            int begin = clusters[cluster] * 3;
            int end = cluster + 1 < clusterCount ? clusters[cluster + 1] * 3 : indexCount;
            float areaSum = 0;
            float centerX = 0;
            float centerY = 0;
            float centerZ = 0;
            float normalX = 0;
            float normalY = 0;
            float normalZ = 0;
            for (int i = begin; i < end; i += 3) {
                int a = indices[i] * stride;
                int b = indices[i + 1] * stride;
                int c = indices[i + 2] * stride;
                float ux = positions[b] - positions[a];
                float uy = positions[b + 1] - positions[a + 1];
                float uz = positions[b + 2] - positions[a + 2];
                float vx = positions[c] - positions[a];
                float vy = positions[c + 1] - positions[a + 1];
                float vz = positions[c + 2] - positions[a + 2];

                float nx = uy * vz - uz * vy;
                float ny = uz * vx - ux * vz;
                float nz = ux * vy - uy * vx;
                float area = (float) Math.sqrt(nx * nx + ny * ny + nz * nz);
                float weight = area / 3;
                centerX += (positions[a] + positions[b] + positions[c]) * weight;
                centerY += (positions[a + 1] + positions[b + 1] + positions[c + 1]) * weight;
                centerZ += (positions[a + 2] + positions[b + 2] + positions[c + 2]) * weight;
                normalX += nx;
                normalY += ny;
                normalZ += nz;
                areaSum += area;
            }

            final float inverseArea = areaSum == 0 ? 0 : 1 / areaSum;
            float length =
                    (float) Math.sqrt(normalX * normalX + normalY * normalY + normalZ * normalZ);
            float inverseLength = length == 0 ? 0 : 1 / length;
            normalX *= inverseLength;
            normalY *= inverseLength;
            normalZ *= inverseLength;
            result[cluster] =
                    (centerX * inverseArea - meshX) * normalX
                            + (centerY * inverseArea - meshY) * normalY
                            + (centerZ * inverseArea - meshZ) * normalZ;
        }
        return result;
    }
}
