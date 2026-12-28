package org.ngengine.meshoptimizer;

/**
 * Validates mesh indices, record layouts and buffer capacities before processing.
 */
final class Checks {
    private Checks() {}

    static void require(boolean condition, String message) {
        if (!condition) {
            throw new IllegalArgumentException(message);
        }
    }

    static void triangles(int count) {
        require(count >= 0 && count % 3 == 0, "Expected a triangle-list index count");
    }

    static void indices(int[] indices, int count, int vertexCount) {
        require(
                count >= 0 && count <= indices.length && vertexCount >= 0,
                "Invalid index or vertex count");
        for (int i = 0; i < count; i++) {
            require(indices[i] >= 0 && indices[i] < vertexCount, "Index outside vertex range");
        }
    }

    static void records(int length, int count, int size, int stride) {
        require(
                count >= 0
                        && size > 0
                        && stride >= size
                        && (count == 0 || (long) (count - 1) * stride + size <= length),
                "Invalid buffer layout");
    }

    static int positions(float[] positions, int count, int strideBytes) {
        require(
                strideBytes >= 12 && strideBytes <= 256 && strideBytes % Float.BYTES == 0,
                "Invalid position stride in bytes");
        int stride = strideBytes / Float.BYTES;
        records(positions.length, count, 3, stride);
        return stride;
    }
}
