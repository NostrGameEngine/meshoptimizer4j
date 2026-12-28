package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * The meshoptimizer lossless meshlet format.
 */
public final class MeshletCodec {
    private static final int LIMIT = 256;
    private static final int[] ROTATIONS = {0, 1, 2, 0, 1};

    private MeshletCodec() {}

    private static int edge(int a, int b) {
        return a << 8 | b;
    }

    private static int findEdge(int[] fifo, int offset, int a, int b, int c) {
        int ab = edge(a, b);
        int bc = edge(b, c);
        int ca = edge(c, a);
        for (int i = 0; i < 6; i++) {
            int value = fifo[(offset - 1 - i) & 7];
            if (value == ab) {
                return i * 4;
            }
            if (value == bc) {
                return i * 4 + 1;
            }
            if (value == ca) {
                return i * 4 + 2;
            }
        }
        return -1;
    }

    private static void validateCounts(int vertices, int triangles) {
        require(
                vertices >= 0 && vertices <= LIMIT && triangles >= 0 && triangles <= LIMIT,
                "Meshlet codec supports at most 256 vertices and 256 triangles");
    }

    /**
     * Returns the upstream worst-case encoded size for one meshlet.
     */
    public static int encodeMeshletBound(int maxVertices, int maxTriangles) {
        require(maxVertices >= 0 && maxTriangles >= 0, "Invalid meshlet size");
        long codes = ((long) maxTriangles + 1) / 2;
        long controls = ((long) maxVertices + 3) / 4;
        return Math.toIntExact(Math.max(16, codes + controls) + maxTriangles * 3L + controls * 16);
    }

    /**
     * Encodes one meshlet, returning the number of bytes or zero on insufficient capacity.
     */
    public static int encodeMeshlet(
            byte[] buffer,
            int size,
            int[] vertices,
            int vertexCount,
            byte[] triangles,
            int triangleCount) {
        validateCounts(vertexCount, triangleCount);
        require(
                size >= 0
                        && size <= buffer.length
                        && (vertexCount == 0 || vertexCount <= vertices.length)
                        && triangleCount * 3 <= triangles.length,
                "Invalid meshlet codec buffers");
        int codeSize = (triangleCount + 1) / 2;
        int controlSize = (vertexCount + 3) / 4;
        byte[] codes = new byte[codeSize];
        byte[] extra = new byte[triangleCount * 3];
        byte[] controls = new byte[controlSize];
        byte[] data = new byte[controlSize * 16];
        int extraSize = encodeTriangles(codes, extra, triangles, triangleCount);
        int dataSize = encodeVertices(controls, data, vertices, vertexCount);
        int gap = Math.max(0, 16 - codeSize - controlSize);
        int used = dataSize + extraSize + gap + controlSize + codeSize;
        if (used > size) {
            return 0;
        }
        System.arraycopy(data, 0, buffer, 0, dataSize);
        System.arraycopy(extra, 0, buffer, dataSize, extraSize);
        int start = dataSize + extraSize;
        Arrays.fill(buffer, start, start + gap, (byte) 0);
        System.arraycopy(controls, 0, buffer, start + gap, controlSize);
        System.arraycopy(codes, 0, buffer, start + gap + controlSize, codeSize);
        return used;
    }

    private static int encodeTriangles(
            byte[] codes, byte[] extra, byte[] triangles, int triangleCount) {
        int[] fifo = new int[8];
        Arrays.fill(fifo, -1);
        int fifoOffset = 0;
        int next = 0;
        int write = 0;
        for (int i = 0; i < triangleCount; i++) {
            int offset = i * 3;
            int a = triangles[offset] & 255;
            int b = triangles[offset + 1] & 255;
            int c = triangles[offset + 2] & 255;
            int found = findEdge(fifo, fifoOffset, a, b, c);
            int rotation = found >= 0 ? found & 3 : a > b && a > c ? 1 : b > c ? 2 : 0;
            a = triangles[offset + ROTATIONS[rotation]] & 255;
            b = triangles[offset + ROTATIONS[rotation + 1]] & 255;
            c = triangles[offset + ROTATIONS[rotation + 2]] & 255;

            int code;
            if (found >= 0) {
                code = (found >>> 2) * 2;
                if (c == next) {
                    next++;
                } else {
                    extra[write++] = (byte) c;
                    code++;
                }
            } else {
                code = 12;
                if (a == next && b == next + 1 && c == next + 2) {
                    next++;
                } else {
                    extra[write++] = (byte) a;
                    code++;
                }
                if (b == next && c == next + 1) {
                    next++;
                } else {
                    extra[write++] = (byte) b;
                    code++;
                }
                if (c == next) {
                    next++;
                } else {
                    extra[write++] = (byte) c;
                    code++;
                }
            }
            codes[i / 2] |= (byte) (code << ((i & 1) * 4));
            fifo[fifoOffset] = edge(c, b);
            fifo[(fifoOffset + 1) & 7] = edge(a, c);
            fifoOffset = (fifoOffset + 2) & 7;
        }
        return write;
    }

    private static int encodeVertices(byte[] control, byte[] data, int[] vertices, int count) {
        int[] values = new int[4];
        int last = -1;
        int write = 0;
        for (int i = 0; i < count; i += 4) {
            Arrays.fill(values, 0);
            for (int k = 0; k < 4 && i + k < count; k++) {
                int vertex = vertices[i + k];
                int delta = vertex - last - 1;
                values[k] = (delta << 1) ^ (delta >> 31);
                last = vertex;
            }

            boolean four =
                    ((values[0] | values[1] | values[2] | values[3]) & 0xff000000) != 0
                            || ((values[0] >>> 16) != 0
                                    && (values[1] >>> 16) != 0
                                    && (values[2] >>> 16) != 0
                                    && (values[3] >>> 16) != 0);
            for (int k = 0; k < 4; k++) {
                int value = values[k];
                int code = four ? 3 : value == 0 ? 0 : value < 256 ? 1 : value < 65536 ? 2 : 3;
                int length = four ? 4 : code;
                for (int b = 0; b < length; b++) {
                    data[write++] = (byte) (value >>> (8 * b));
                }
                control[i / 4] |= (byte) (((code & 1) << k) | ((code >>> 1) << (k + 4)));
            }
        }
        return write;
    }

    /**
     * Decodes global vertex indices and tightly packed local triangle indices.
     */
    public static int decodeMeshlet(
            int[] vertices,
            int vertexCount,
            byte[] triangles,
            int triangleCount,
            byte[] buffer,
            int size) {
        return decode(vertices, null, vertexCount, null, triangles, triangleCount, buffer, size);
    }

    /**
     * Decodes to unsigned 16-bit vertex indices and tightly packed local triangle indices.
     */
    public static int decodeMeshlet(
            short[] vertices,
            int vertexCount,
            byte[] triangles,
            int triangleCount,
            byte[] buffer,
            int size) {
        return decode(null, vertices, vertexCount, null, triangles, triangleCount, buffer, size);
    }

    /**
     * Decodes the triangle index triplet into the low 24 bits of one integer per triangle.
     */
    public static int decodeMeshletRaw(
            int[] vertices,
            int vertexCount,
            int[] triangles,
            int triangleCount,
            byte[] buffer,
            int size) {
        return decode(vertices, null, vertexCount, triangles, null, triangleCount, buffer, size);
    }

    /**
     * Decodes to unsigned 16-bit vertex indices and a packed integer per triangle.
     */
    public static int decodeMeshlet(
            short[] vertices,
            int vertexCount,
            int[] triangles,
            int triangleCount,
            byte[] buffer,
            int size) {
        return decode(null, vertices, vertexCount, triangles, null, triangleCount, buffer, size);
    }

    private static int decode(
            int[] vertices,
            short[] vertices16,
            int vertexCount,
            int[] packed,
            byte[] triangles,
            int triangleCount,
            byte[] buffer,
            int size) {
        validateCounts(vertexCount, triangleCount);
        require(
                size >= 0
                        && size <= buffer.length
                        && (vertexCount == 0
                                || vertexCount
                                        <= (vertices == null ? vertices16.length : vertices.length))
                        && (triangleCount == 0
                                || (packed == null
                                        ? triangleCount * 3 <= triangles.length
                                        : triangleCount <= packed.length)),
                "Invalid meshlet codec buffers");
        int codeSize = (triangleCount + 1) / 2;
        int controlSize = (vertexCount + 3) / 4;
        int gap = Math.max(0, 16 - codeSize - controlSize);
        int end = size - codeSize - controlSize - gap;
        if (end < 0) {
            return -2;
        }
        int codes = size - codeSize;
        int controls = codes - controlSize;
        int read = 0;
        int last = -1;
        for (int i = 0; i < vertexCount; i += 4) {
            if (read > end) {
                return -2;
            }
            int group = buffer[controls + i / 4] & 255;
            for (int k = 0; k < 4; k++) {
                int code = ((group >>> k) & 1) | ((group >>> (k + 3)) & 2);
                int length = group == 255 ? 4 : code;
                int value = 0;
                for (int b = 0; b < length; b++) {
                    value |= (buffer[read++] & 255) << (b * 8);
                }
                int delta = (value >>> 1) ^ -(value & 1);
                last += delta + 1;
                if (i + k < vertexCount) {
                    if (vertices == null) {
                        vertices16[i + k] = (short) last;
                    } else {
                        vertices[i + k] = last;
                    }
                }
            }
        }

        int[] fifo = new int[3];
        int next = 0;
        for (int i = 0; i < triangleCount; i++) {
            if (read > end) {
                return -2;
            }
            int code = (buffer[codes + i / 2] >>> ((i & 1) * 4)) & 15;
            int triangle;
            if (code < 12) {
                int edge = fifo[code / 4] >>> ((code << 3) & 16);
                int c = (code & 1) != 0 ? buffer[read++] & 255 : next++;
                triangle = ((edge & 255) << 16) | (edge & 0xff00) | c | (c << 24);
            } else {
                int a = code > 12 ? buffer[read++] & 255 : next++;
                int b = code > 13 ? buffer[read++] & 255 : next++;
                int c = code > 14 ? buffer[read++] & 255 : next++;
                triangle = c | (a << 8) | (b << 16) | (c << 24);
            }
            if (packed == null) {
                triangles[i * 3] = (byte) (triangle >>> 8);
                triangles[i * 3 + 1] = (byte) (triangle >>> 16);
                triangles[i * 3 + 2] = (byte) (triangle >>> 24);
            } else {
                packed[i] = triangle >>> 8;
            }
            fifo[2] = fifo[1];
            fifo[1] = fifo[0];
            fifo[0] = triangle;
        }
        return read == end ? 0 : -3;
    }
}
