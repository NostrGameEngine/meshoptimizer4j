package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.nio.ByteBuffer;
import java.util.Arrays;

/**
 * Vertex deduplication, shadow indices and triangle filtering.
 */
public final class VertexRemap {
    private static final int MURMUR = 0x5bd1e995;

    private VertexRemap() {}

    /**
     * A byte stream whose elements occupy the first size bytes of each stride.
     */
    public static final class Stream {
        private final ByteBuffer data;
        public final int size;
        public final int stride;

        /**
         * Captures the buffer's remaining range without changing its position. The slice shares
         * its contents with the source, so later writes to the data are visible through this stream.
         *
         * @param size number of bytes compared per vertex
         * @param stride distance in bytes between consecutive vertices
         */
        public Stream(ByteBuffer data, int size, int stride) {
            require(size > 0 && size <= 256 && stride >= size, "Invalid stream layout");
            this.data = data.slice();
            this.size = size;
            this.stride = stride;
        }

        /**
         * Wraps an array as a byte stream.
         */
        public Stream(byte[] data, int size, int stride) {
            this(ByteBuffer.wrap(data), size, stride);
        }
    }

    /**
     * Optional equality test evaluated for two vertices whose positions compare equal.
     */
    @FunctionalInterface
    public interface VertexEquality {
        /**
         * Returns whether two vertices with matching positions can share an index.
         * Both arguments are indices into the original vertex buffer.
         */
        boolean equivalent(int left, int right);
    }

    private interface Keys {
        int hash(int index);

        boolean equal(int left, int right);
    }

    private static int hashWord(int hash, int word) {
        word *= MURMUR;
        word ^= word >>> 24;
        word *= MURMUR;
        return hash * MURMUR ^ word;
    }

    private static int hashUpdate(int hash, ByteBuffer data, int offset, int size) {
        int end = offset + size;
        while (end - offset >= 4) {
            int word =
                    (data.get(offset) & 255)
                            | ((data.get(offset + 1) & 255) << 8)
                            | ((data.get(offset + 2) & 255) << 16)
                            | ((data.get(offset + 3) & 255) << 24);
            hash = hashWord(hash, word);
            offset += 4;
        }
        int remaining = end - offset;
        if (remaining > 0) {
            hash ^=
                    (data.get(offset) & 255)
                            | ((data.get(offset + remaining / 2) & 255) << 8)
                            | ((data.get(end - 1) & 255) << 16);
            hash *= MURMUR;
            hash ^= hash >>> 24;
        }
        return hash;
    }

    private static Keys streamKeys(Stream[] streams, int vertexCount) {
        require(streams.length > 0 && streams.length <= 16, "Expected between 1 and 16 streams");
        for (Stream stream : streams) {
            Checks.records(stream.data.capacity(), vertexCount, stream.size, stream.stride);
        }
        return new Keys() {
            @Override
            public int hash(int index) {
                int hash = 0;
                for (Stream stream : streams) {
                    hash = hashUpdate(hash, stream.data, index * stream.stride, stream.size);
                }
                return hash;
            }

            @Override
            public boolean equal(int left, int right) {
                for (Stream stream : streams) {
                    int a = left * stream.stride;
                    int b = right * stream.stride;
                    for (int i = 0; i < stream.size; i++) {
                        if (stream.data.get(a + i) != stream.data.get(b + i)) {
                            return false;
                        }
                    }
                }
                return true;
            }
        };
    }

    private static Keys positionKeys(
            float[] positions, int stride, boolean binary, VertexEquality equality) {
        return new Keys() {
            @Override
            public int hash(int index) {
                int offset = index * stride;
                int x = Float.floatToRawIntBits(positions[offset]);
                int y = Float.floatToRawIntBits(positions[offset + 1]);
                int z = Float.floatToRawIntBits(positions[offset + 2]);
                if (binary) {
                    return hashWord(hashWord(hashWord(0, x), y), z);
                }
                x = x == 0x80000000 ? 0 : x;
                y = y == 0x80000000 ? 0 : y;
                z = z == 0x80000000 ? 0 : z;
                x ^= x >>> 17;
                y ^= y >>> 17;
                z ^= z >>> 17;
                return positionHash(x, y, z);
            }

            @Override
            public boolean equal(int left, int right) {
                int a = left * stride;
                int b = right * stride;
                for (int i = 0; i < 3; i++) {
                    if (binary) {
                        if (Float.floatToRawIntBits(positions[a + i])
                                != Float.floatToRawIntBits(positions[b + i])) {
                            return false;
                        }
                    } else if (positions[a + i] != positions[b + i]) {
                        return false;
                    }
                }
                return equality == null || equality.equivalent(left, right);
            }
        };
    }

    private static int positionHash(int a, int b, int c) {
        return (a * 73856093) ^ (b * 19349663) ^ (c * 83492791);
    }

    static int hashBuckets(int count) {
        long target = (long) count + count / 4;
        require(target <= 1 << 30, "Hash table too large");
        int buckets = 1;
        while (buckets < target) {
            buckets <<= 1;
        }
        return buckets;
    }

    private static int find(int[] table, Keys keys, int index) {
        int mask = table.length - 1;
        int bucket = keys.hash(index) & mask;
        for (int probe = 1; table[bucket] != -1 && !keys.equal(table[bucket], index); probe++) {
            bucket = (bucket + probe) & mask;
        }
        return bucket;
    }

    private static int generate(
            int[] remap,
            int[] indices,
            int indexCount,
            int vertexCount,
            Keys keys,
            boolean compact) {
        require(
                vertexCount >= 0 && remap.length >= vertexCount && remap != indices,
                "Invalid remap destination");
        if (indices == null) {
            require(indexCount == vertexCount, "Unindexed vertex and index counts must match");
        } else {
            Checks.indices(indices, indexCount, vertexCount);
        }
        Arrays.fill(remap, 0, vertexCount, -1);
        int[] table = new int[hashBuckets(vertexCount)];
        Arrays.fill(table, -1);

        int next = 0;
        for (int i = 0; i < indexCount; i++) {
            int vertex = indices == null ? i : indices[i];
            if (remap[vertex] == -1) {
                int bucket = find(table, keys, vertex);
                int representative = table[bucket];
                if (representative == -1) {
                    table[bucket] = vertex;
                    remap[vertex] = compact ? next : vertex;
                    next++;
                } else {
                    remap[vertex] = remap[representative];
                }
            }
        }
        return next;
    }

    /**
     * Generates a compact old-to-new remap using binary vertex equivalence.
     */
    public static int generateVertexRemap(
            int[] destination,
            int[] indices,
            int indexCount,
            byte[] vertices,
            int vertexCount,
            int vertexSize) {
        return generateVertexRemapMulti(
                destination,
                indices,
                indexCount,
                vertexCount,
                new Stream(vertices, vertexSize, vertexSize));
    }

    /**
     * Generates a compact old-to-new remap using binary equivalence across streams.
     */
    public static int generateVertexRemapMulti(
            int[] destination, int[] indices, int indexCount, int vertexCount, Stream... streams) {
        return generate(
                destination,
                indices,
                indexCount,
                vertexCount,
                streamKeys(streams, vertexCount),
                true);
    }

    /**
     * Generates a compact remap based on float3 position and an optional vertex equality test.
     */
    public static int generateVertexRemapCustom(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int positionStride,
            VertexEquality equality) {
        int stride = Checks.positions(positions, vertexCount, positionStride);
        return generate(
                destination,
                indices,
                indexCount,
                vertexCount,
                positionKeys(positions, stride, false, equality),
                true);
    }

    /**
     * Maps each vertex to the first vertex with an equal float3 position, including signed zeros.
     */
    public static void generatePositionRemap(
            int[] destination, float[] positions, int vertexCount, int positionStride) {
        generatePositionRemap(destination, positions, vertexCount, positionStride, null);
    }

    static void generatePositionRemap(
            int[] destination,
            float[] positions,
            int vertexCount,
            int positionStride,
            VertexEquality equality) {
        int stride = Checks.positions(positions, vertexCount, positionStride);
        generate(
                destination,
                null,
                vertexCount,
                vertexCount,
                positionKeys(positions, stride, false, equality),
                false);
    }

    static int[] binaryPositionRemap(float[] positions, int vertexCount, int positionStride) {
        int stride = Checks.positions(positions, vertexCount, positionStride);
        int[] remap = new int[vertexCount];
        generate(
                remap,
                null,
                vertexCount,
                vertexCount,
                positionKeys(positions, stride, true, null),
                false);
        return remap;
    }

    /**
     * Copies vertex records according to an old-to-new remap. Supports in-place use.
     */
    public static void remapVertexBuffer(
            byte[] destination, byte[] vertices, int vertexCount, int vertexSize, int[] remap) {
        require(vertexSize <= 256 && remap.length >= vertexCount, "Invalid vertex remapping input");
        Checks.records(vertices.length, vertexCount, vertexSize, vertexSize);
        for (int i = 0; i < vertexCount; i++) {
            int target = remap[i];
            require(
                    target == -1
                            || (target >= 0
                                    && target < vertexCount
                                    && (target + 1L) * vertexSize <= destination.length),
                    "Invalid remap target");
        }
        if (destination == vertices) {
            vertices = Arrays.copyOf(vertices, vertexCount * vertexSize);
        }
        for (int i = 0; i < vertexCount; i++) {
            if (remap[i] != -1) {
                System.arraycopy(
                        vertices, i * vertexSize, destination, remap[i] * vertexSize, vertexSize);
            }
        }
    }

    /**
     * Rewrites indices from an old-to-new remap. Null indices denote a sequential input.
     */
    public static void remapIndexBuffer(
            int[] destination, int[] indices, int indexCount, int[] remap) {
        require(indexCount >= 0 && destination.length >= indexCount, "Invalid destination size");
        if (indices == null) {
            require(indexCount <= remap.length, "Unindexed input exceeds remap");
        } else {
            Checks.indices(indices, indexCount, remap.length);
        }
        if (destination == remap && indices != null) {
            remap = remap.clone();
        }
        for (int i = 0; i < indexCount; i++) {
            require(remap[indices == null ? i : indices[i]] >= 0, "Referenced vertex is unmapped");
        }
        for (int i = 0; i < indexCount; i++) {
            destination[i] = remap[indices == null ? i : indices[i]];
        }
    }

    /**
     * Generates shadow indices using the first referenced vertex that matches the binary key.
     */
    public static void generateShadowIndexBuffer(
            int[] destination,
            int[] indices,
            int indexCount,
            byte[] vertices,
            int vertexCount,
            int vertexSize,
            int vertexStride) {
        generateShadowIndexBufferMulti(
                destination,
                indices,
                indexCount,
                vertexCount,
                new Stream(vertices, vertexSize, vertexStride));
    }

    /**
     * Generates shadow indices using binary equivalence across streams.
     */
    public static void generateShadowIndexBufferMulti(
            int[] destination, int[] indices, int indexCount, int vertexCount, Stream... streams) {
        Checks.triangles(indexCount);
        require(destination.length >= indexCount, "Index destination too small");
        int[] remap = new int[vertexCount];
        generate(remap, indices, indexCount, vertexCount, streamKeys(streams, vertexCount), false);
        for (int i = 0; i < indexCount; i++) {
            destination[i] = remap[indices[i]];
        }
    }

    /**
     * Filters degenerate and duplicate triangles by binary vertex key. Supports in-place use.
     */
    public static int filterIndexBuffer(
            int[] destination,
            int[] indices,
            int indexCount,
            byte[] vertices,
            int vertexCount,
            int vertexSize,
            int vertexStride) {
        return filterIndexBufferMulti(
                destination,
                indices,
                indexCount,
                vertexCount,
                new Stream(vertices, vertexSize, vertexStride));
    }

    /**
     * Filters degenerate and duplicate triangles across streams while preserving opposite windings.
     */
    public static int filterIndexBufferMulti(
            int[] destination, int[] indices, int indexCount, int vertexCount, Stream... streams) {
        Checks.triangles(indexCount);
        require(destination.length >= indexCount, "Index destination too small");
        int[] remap = new int[vertexCount];
        generate(remap, indices, indexCount, vertexCount, streamKeys(streams, vertexCount), true);

        int buckets = hashBuckets(indexCount / 3);
        int[] table = new int[Math.multiplyExact(buckets, 3)];
        Arrays.fill(table, -1);
        int output = 0;
        for (int i = 0; i < indexCount; i += 3) {
            int a = indices[i];
            int b = indices[i + 1];
            int c = indices[i + 2];
            int ra = remap[a];
            int rb = remap[b];
            int rc = remap[c];
            if (ra == rb || rb == rc || rc == ra) {
                continue;
            }
            if (rb < ra && rb < rc) {
                int t = ra;
                ra = rb;
                rb = rc;
                rc = t;
            } else if (rc < ra && rc < rb) {
                int t = rc;
                rc = rb;
                rb = ra;
                ra = t;
            }

            int mask = buckets - 1;
            int slot = positionHash(ra, rb, rc) & mask;
            for (int n = 1; table[slot * 3] != -1; n++) {
                int offset = slot * 3;
                if (table[offset] == ra && table[offset + 1] == rb && table[offset + 2] == rc) {
                    break;
                }
                slot = (slot + n) & mask;
            }
            int offset = slot * 3;
            if (table[offset] == -1) {
                table[offset] = ra;
                table[offset + 1] = rb;
                table[offset + 2] = rc;
                destination[output++] = a;
                destination[output++] = b;
                destination[output++] = c;
            }
        }
        return output;
    }
}
