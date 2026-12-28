package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * Reorders vertices in order of first use. Unreferenced vertices are omitted.
 */
public final class VertexFetch {
    private VertexFetch() {}

    /**
     * Writes the old-to-new remap, using -1 for unreferenced vertices.
     */
    public static int optimizeVertexFetchRemap(
            int[] destination, int[] indices, int indexCount, int vertexCount) {
        Checks.indices(indices, indexCount, vertexCount);
        require(
                destination.length >= vertexCount && destination != indices,
                "Invalid remap destination");
        Arrays.fill(destination, 0, vertexCount, -1);
        int nextVertex = 0;
        for (int i = 0; i < indexCount; i++) {
            int index = indices[i];
            if (destination[index] == -1) {
                destination[index] = nextVertex++;
            }
        }
        return nextVertex;
    }

    /**
     * Reorders the vertex records and rewrites the indices in place. In-place vertex reordering is
     * supported.
     */
    public static int optimizeVertexFetch(
            byte[] destination,
            int[] indices,
            int indexCount,
            byte[] vertices,
            int vertexCount,
            int vertexSize) {
        Checks.indices(indices, indexCount, vertexCount);
        require(vertexSize <= 256, "Invalid vertex size");
        Checks.records(vertices.length, vertexCount, vertexSize, vertexSize);
        Checks.records(destination.length, vertexCount, vertexSize, vertexSize);
        if (destination == vertices) {
            vertices = Arrays.copyOf(vertices, vertexCount * vertexSize);
        }
        int[] remap = new int[vertexCount];
        Arrays.fill(remap, -1);
        int nextVertex = 0;
        for (int i = 0; i < indexCount; i++) {
            int index = indices[i];
            if (remap[index] == -1) {
                System.arraycopy(
                        vertices,
                        index * vertexSize,
                        destination,
                        nextVertex * vertexSize,
                        vertexSize);
                remap[index] = nextVertex++;
            }
            indices[i] = remap[index];
        }
        return nextVertex;
    }
}
