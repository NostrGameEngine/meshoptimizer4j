package org.ngengine.meshoptimizer;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;

import com.jme3.scene.Mesh;
import com.jme3.scene.VertexBuffer;
import com.jme3.util.BufferUtils;
import java.nio.FloatBuffer;
import java.nio.ShortBuffer;
import org.junit.jupiter.api.Test;

final class JMonkeyCompatibilityTest {
    @Test
    void canOptimizeAnEngineMeshWithDirectBuffers() {
        Mesh mesh = new Mesh();
        mesh.setBuffer(
                VertexBuffer.Type.Position,
                3,
                BufferUtils.createFloatBuffer(0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0));
        mesh.setBuffer(
                VertexBuffer.Type.Index,
                3,
                BufferUtils.createShortBuffer(
                        (short) 0, (short) 1, (short) 2, (short) 2, (short) 1, (short) 3));
        FloatBuffer sourcePositions =
                (FloatBuffer) mesh.getBuffer(VertexBuffer.Type.Position).getData();
        ShortBuffer sourceIndices = (ShortBuffer) mesh.getBuffer(VertexBuffer.Type.Index).getData();
        final int positionBefore = sourcePositions.position();
        final int indexPositionBefore = sourceIndices.position();
        float[] positions = MeshBuffers.copyPositions(sourcePositions);
        int[] indices = MeshBuffers.copyIndices(sourceIndices);

        int[] sorted = indices.clone();
        VertexCache.optimizeVertexCache(sorted, sorted, sorted.length, mesh.getVertexCount());
        Overdraw.optimizeOverdraw(
                sorted, sorted, sorted.length, positions, mesh.getVertexCount(), 12, 1.05f);
        assertEquals(positionBefore, sourcePositions.position());
        assertEquals(indexPositionBefore, sourceIndices.position());
        assertArrayEquals(new int[] {0, 1, 2, 2, 1, 3}, sorted);

        ShortBuffer optimized = BufferUtils.createShortBuffer(sorted.length);
        for (int index : sorted) {
            optimized.put((short) index);
        }
        optimized.flip();
        mesh.getBuffer(VertexBuffer.Type.Index).updateData(optimized);
        mesh.updateCounts();
        assertEquals(4, mesh.getVertexCount());
        assertEquals(2, mesh.getTriangleCount());
        assertEquals(3, mesh.getIndexBuffer().get(5));
    }
}
