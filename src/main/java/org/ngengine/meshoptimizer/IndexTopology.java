package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * Triangle adjacency, tessellation patches and provoking vertex generation.
 */
public final class IndexTopology {
    private IndexTopology() {}

    /**
     * Emits a six-index adjacency patch per triangle.
     */
    public static void generateAdjacencyIndexBuffer(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int positionStride) {
        generatePatches(
                destination, indices, indexCount, positions, vertexCount, positionStride, false);
    }

    /**
     * Emits twelve indices per triangle for crack-free point-normal tessellation.
     */
    public static void generateTessellationIndexBuffer(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int positionStride) {
        generatePatches(
                destination, indices, indexCount, positions, vertexCount, positionStride, true);
    }

    private static long edge(int a, int b) {
        return ((long) a << 32) | (b & 0xffffffffL);
    }

    private static int edgeSlot(long[] keys, long key) {
        int h1 = (int) (key >>> 32);
        int h2 = (int) key;
        int m = 0x5bd1e995;
        h1 ^= h2 >>> 18;
        h1 *= m;
        h2 ^= h1 >>> 22;
        h2 *= m;
        h1 ^= h2 >>> 17;
        h1 *= m;
        h2 ^= h1 >>> 19;
        h2 *= m;
        int mask = keys.length - 1;
        int slot = h2 & mask;
        for (int n = 1; keys[slot] != -1L && keys[slot] != key; n++) {
            slot = (slot + n) & mask;
        }
        return slot;
    }

    private static void generatePatches(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int positionStride,
            boolean tessellation) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        int ratio = tessellation ? 4 : 2;
        require(
                destination != indices && destination.length >= (long) ratio * indexCount,
                "Invalid patch destination");
        int[] remap = VertexRemap.binaryPositionRemap(positions, vertexCount, positionStride);
        int buckets = VertexRemap.hashBuckets(indexCount);
        long[] keys = new long[buckets];
        long[] edges = new long[buckets];
        int[] opposite = tessellation ? null : new int[buckets];
        Arrays.fill(keys, -1L);
        for (int i = 0; i < indexCount; i += 3) {
            for (int e = 0; e < 3; e++) {
                int a = indices[i + e];
                int b = indices[i + (e + 1) % 3];
                long key = edge(remap[a], remap[b]);
                int slot = edgeSlot(keys, key);
                if (keys[slot] == -1L) {
                    keys[slot] = key;
                    edges[slot] = edge(a, b);
                    if (opposite != null) {
                        opposite[slot] = indices[i + (e + 2) % 3];
                    }
                }
            }
        }
        for (int i = 0; i < indexCount; i += 3) {
            int output = i * ratio;
            for (int e = 0; e < 3; e++) {
                int a = indices[i + e];
                int b = indices[i + (e + 1) % 3];
                int slot = edgeSlot(keys, edge(remap[b], remap[a]));
                boolean border = keys[slot] == -1L;
                if (tessellation) {
                    long reversed = border ? edge(b, a) : edges[slot];
                    destination[output + e] = a;
                    destination[output + 3 + e * 2] = (int) reversed;
                    destination[output + 4 + e * 2] = (int) (reversed >>> 32);
                    destination[output + 9 + e] = remap[a];
                } else {
                    destination[output + e * 2] = a;
                    destination[output + e * 2 + 1] = border ? a : opposite[slot];
                }
            }
        }
    }

    /**
     * Writes a unique provoking vertex per triangle and returns the length of the new-to-old
     * reorder.
     */
    public static int generateProvokingIndexBuffer(
            int[] destination, int[] reorder, int[] indices, int indexCount, int vertexCount) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        require(
                destination.length >= indexCount
                        && reorder.length >= (long) vertexCount + indexCount / 3
                        && reorder != destination
                        && reorder != indices,
                "Invalid provoking index destinations");
        int[] remap = new int[vertexCount];
        Arrays.fill(remap, -1);
        byte[] valence = new byte[vertexCount];
        for (int i = 0; i < indexCount; i++) {
            valence[indices[i]]++;
        }
        int output = 0;
        for (int i = 0; i < indexCount; i += 3) {
            int a = indices[i];
            int b = indices[i + 1];
            int c = indices[i + 2];
            int va = remap[a] == -1 ? valence[a] & 255 : 256;
            int vb = remap[b] == -1 ? valence[b] & 255 : 256;
            int vc = remap[c] == -1 ? valence[c] & 255 : 256;
            if (vb < 256 && vb <= va && vb <= vc) {
                int t = a;
                a = b;
                b = c;
                c = t;
            } else if (vc < 256 && vc <= va && vc <= vb) {
                int t = c;
                c = b;
                b = a;
                a = t;
            }
            if (remap[a] == -1) {
                remap[a] = output;
            }
            destination[i] = output;
            destination[i + 1] = b;
            destination[i + 2] = c;
            reorder[output++] = a;
            valence[a]--;
            valence[b]--;
            valence[c]--;
        }
        int step = 1;
        for (int i = 1; i < indexCount; i += step, step ^= 3) {
            int vertex = destination[i];
            if (remap[vertex] == -1) {
                remap[vertex] = output;
                reorder[output++] = vertex;
            }
            destination[i] = remap[vertex];
        }
        return output;
    }
}
