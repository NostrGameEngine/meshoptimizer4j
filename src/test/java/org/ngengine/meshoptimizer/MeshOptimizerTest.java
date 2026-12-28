package org.ngengine.meshoptimizer;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.ByteBuffer;
import java.nio.IntBuffer;
import java.nio.ShortBuffer;
import java.util.Arrays;
import java.util.Random;
import org.junit.jupiter.api.Test;

final class MeshOptimizerTest {
    @Test
    void unindexedRemapPreservesFirstUseAndUnusedEntries() {
        byte[] vertices = {1, 2, 4, 5, 1, 2, 5, 4};
        int[] remap = new int[4];
        assertEquals(3, VertexRemap.generateVertexRemap(remap, null, 4, vertices, 4, 2));
        assertArrayEquals(new int[] {0, 1, 0, 2}, remap);
        VertexRemap.remapVertexBuffer(vertices, vertices, 4, 2, remap);
        assertArrayEquals(new byte[] {1, 2, 4, 5, 5, 4}, Arrays.copyOf(vertices, 6));
        assertEquals(2, VertexFetch.optimizeVertexFetchRemap(remap, new int[] {3, 2, 3}, 3, 4));
        assertArrayEquals(new int[] {-1, -1, 1, 0}, remap);
    }

    @Test
    void acceptsUnsignedIndexBuffersAndKeepsTheirPositions() {
        ShortBuffer shorts = ShortBuffer.wrap(new short[] {1, (short) 0xffff, (short) 0x8000});
        shorts.position(1);
        assertArrayEquals(
                new int[] {0xffff, 0x8000}, MeshBuffers.copyIndices(shorts.asReadOnlyBuffer()));
        assertEquals(1, shorts.position());
        ByteBuffer bytes = ByteBuffer.allocateDirect(2);
        bytes.put((byte) 0xff).put((byte) 0x80).flip();
        assertArrayEquals(new int[] {255, 128}, MeshBuffers.copyIndices(bytes));
        assertEquals(0, bytes.position());
        assertArrayEquals(
                new int[] {1, 4}, MeshBuffers.copyIndices(IntBuffer.wrap(new int[] {1, 4})));
    }

    @Test
    void codecPreservesCyclicTriangleWinding() {
        int[] source = {6, 8, 1, 1, 8, 3, 3, 8, 4};
        byte[] encoded = new byte[IndexCodec.encodeIndexBufferBound(source.length, 9)];
        int used = IndexCodec.encodeIndexBuffer(encoded, encoded.length, source, source.length);
        assertEquals(1, IndexCodec.decodeIndexVersion(encoded, used));
        int[] decoded = new int[source.length];
        assertEquals(0, IndexCodec.decodeIndexBuffer(decoded, decoded.length, encoded, used));
        short[] narrow = new short[source.length];
        assertEquals(0, IndexCodec.decodeIndexBuffer(narrow, narrow.length, encoded, used));
        for (int i = 0; i < source.length; i += 3) {
            int k = decoded[i] == source[i] ? 0 : decoded[i] == source[i + 1] ? 1 : 2;
            for (int j = 0; j < 3; j++) {
                assertEquals(source[i + (k + j) % 3], decoded[i + j]);
                assertEquals(decoded[i + j], Short.toUnsignedInt(narrow[i + j]));
            }
        }
        assertEquals(
                0,
                IndexCodec.encodeIndexBuffer(new byte[used - 1], used - 1, source, source.length));
        assertEquals(
                used, IndexCodec.encodeIndexBuffer(new byte[used], used, source, source.length));
    }

    @Test
    void codecHandlesMalformedBytesWithoutReadingPastTheGivenSize() {
        Random random = new Random(317);
        for (int i = 0; i < 2048; i++) {
            byte[] bytes = new byte[random.nextInt(92)];
            random.nextBytes(bytes);
            if (bytes.length > 0) {
                bytes[0] = (byte) 0xe1;
            }
            int[] indices = new int[12];
            int status = IndexCodec.decodeIndexBuffer(indices, indices.length, bytes, bytes.length);
            assertTrue(status <= 0 && status >= -3);
            if (bytes.length > 0) {
                bytes[0] = (byte) 0xd1;
            }
            status = IndexCodec.decodeIndexSequence(indices, indices.length, bytes, bytes.length);
            assertTrue(status <= 0 && status >= -3);
        }
    }

    @Test
    void stripRestartsAfterTheLastConnectedTriangle() {
        int[] triangles = {0, 1, 2, 2, 1, 3, 4, 5, 6};
        int[] strip = new int[TriangleStrip.stripifyBound(triangles.length)];
        int count = TriangleStrip.stripify(strip, triangles, triangles.length, 7, -1);

        assertArrayEquals(new int[] {0, 1, 2, 3, -1, 4, 5, 6}, Arrays.copyOf(strip, count));
        int[] restored = new int[TriangleStrip.unstripifyBound(count)];
        int written = TriangleStrip.unstripify(restored, strip, count, -1);
        assertArrayEquals(triangles, Arrays.copyOf(restored, written));
    }

    @Test
    void coincidentCornersUseTheDegenerateTangentEvenWithDistinctUvs() {
        float[] normals = {0, 0, 1, 0, 0, 1, 0, 0, 1};
        float[] uvs = {0, 0, 1, 0, 0, 1};
        float[] tangents = new float[12];

        for (int corner = 0; corner < 3; corner++) {
            float[] positions = {0, 0, 0, 1, 0, 0, 0, 1, 0};
            System.arraycopy(positions, corner * 3, positions, ((corner + 1) % 3) * 3, 3);

            TangentSpace.generateTangents(tangents, null, 3, positions, 3, 12, normals, 12, uvs, 8, 0);
            assertArrayEquals(new float[] {1, 0, 0, -1, 1, 0, 0, -1, 1, 0, 0, -1}, tangents);
        }
    }

    @Test
    void rejectsUnsupportedLayoutsAndRanges() {
        assertThrows(
                IllegalArgumentException.class,
                () -> VertexCache.optimizeVertexCache(new int[3], new int[] {0, 1, 8}, 3, 3));
        assertThrows(
                IllegalArgumentException.class,
                () -> SpatialOrder.spatialSortRemap(new int[2], new float[5], 2, 12));
        assertThrows(
                IllegalArgumentException.class, () -> new VertexRemap.Stream(new byte[2], 2, 1));
        assertThrows(
                IllegalArgumentException.class,
                () -> IndexCodec.decodeIndexVersion(new byte[2], 3));
    }
}
