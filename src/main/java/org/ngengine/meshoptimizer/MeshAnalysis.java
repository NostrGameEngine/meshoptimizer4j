package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

/**
 * Simulated vertex processing and memory access statistics for a mesh.
 */
public final strictfp class MeshAnalysis {
    private MeshAnalysis() {}

    /**
     * Statistics from the FIFO vertex cache and warp simulation.
     */
    public static final class VertexCacheStatistics {
        public final int verticesTransformed;
        public final int warpsExecuted;

        /**
         * Average cache miss ratio, measured in vertex transforms per triangle.
         */
        public final float acmr;

        /**
         * Average transform to vertex ratio, measured in transforms per distinct referenced vertex.
         */
        public final float atvr;

        private VertexCacheStatistics(int transformed, int warps, float acmr, float atvr) {
            this.verticesTransformed = transformed;
            this.warpsExecuted = warps;
            this.acmr = acmr;
            this.atvr = atvr;
        }
    }

    /**
     * Statistics from the direct-mapped cache simulation.
     */
    public static final class VertexFetchStatistics {
        public final long bytesFetched;
        public final float overfetch;

        private VertexFetchStatistics(int bytes, float overfetch) {
            this.bytesFetched = Integer.toUnsignedLong(bytes);
            this.overfetch = overfetch;
        }
    }

    /**
     * Measures vertex transforms, warps, ACMR and ATVR. Zero disables a warp or group limit.
     */
    public static VertexCacheStatistics analyzeVertexCache(
            int[] indices,
            int indexCount,
            int vertexCount,
            int cacheSize,
            int warpSize,
            int primitiveGroupSize) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        require(
                cacheSize >= 3 && (warpSize == 0 || warpSize >= 3) && primitiveGroupSize >= 0,
                "Invalid cache simulation settings");
        int[] cache = new int[vertexCount];
        int timestamp = cacheSize + 1;
        int warpOffset = 0;
        int groupOffset = 0;
        int warps = 0;
        int transformed = 0;

        for (int i = 0; i < indexCount; i += 3) {
            int misses = 0;
            for (int j = i; j < i + 3; j++) {
                if (Integer.compareUnsigned(timestamp - cache[indices[j]], cacheSize) > 0) {
                    misses++;
                }
            }
            if ((primitiveGroupSize != 0 && groupOffset == primitiveGroupSize)
                    || (warpSize != 0
                            && Integer.compareUnsigned(warpOffset + misses, warpSize) > 0)) {
                if (warpOffset != 0) {
                    warps++;
                }
                warpOffset = 0;
                groupOffset = 0;
                timestamp += cacheSize + 1;
            }
            for (int j = i; j < i + 3; j++) {
                int vertex = indices[j];
                if (Integer.compareUnsigned(timestamp - cache[vertex], cacheSize) > 0) {
                    cache[vertex] = timestamp++;
                    transformed++;
                    warpOffset++;
                }
            }
            groupOffset++;
        }
        int unique = 0;
        for (int stamp : cache) {
            if (stamp != 0) {
                unique++;
            }
        }
        if (warpOffset != 0) {
            warps++;
        }
        float transforms = Integer.toUnsignedLong(transformed);
        return new VertexCacheStatistics(
                transformed,
                warps,
                indexCount == 0 ? 0f : transforms / (indexCount / 3),
                unique == 0 ? 0f : transforms / unique);
    }

    /**
     * Measures bytes fetched and overfetch for records of the specified size in bytes.
     */
    public static VertexFetchStatistics analyzeVertexFetch(
            int[] indices, int indexCount, int vertexCount, int vertexSize) {
        Checks.indices(indices, indexCount, vertexCount);
        require(vertexSize > 0 && vertexSize <= 256, "Invalid vertex size");
        boolean[] visited = new boolean[vertexCount];
        int cacheLineSize = 64;
        long[] cache = new long[128 * 1024 / cacheLineSize];
        int unique = 0;
        int bytes = 0;
        for (int i = 0; i < indexCount; i++) {
            int vertex = indices[i];
            if (!visited[vertex]) {
                unique++;
                visited[vertex] = true;
            }
            long start = (long) vertex * vertexSize;
            long end = start + vertexSize;
            for (long tag = start / cacheLineSize;
                    tag < (end + cacheLineSize - 1) / cacheLineSize;
                    tag++) {
                int line = (int) (tag % cache.length);
                if (cache[line] != tag + 1) {
                    bytes += cacheLineSize;
                    cache[line] = tag + 1;
                }
            }
        }
        float overfetch =
                unique == 0
                        ? 0f
                        : (float) Integer.toUnsignedLong(bytes)
                                / (float) ((long) unique * vertexSize);
        return new VertexFetchStatistics(bytes, overfetch);
    }
}
