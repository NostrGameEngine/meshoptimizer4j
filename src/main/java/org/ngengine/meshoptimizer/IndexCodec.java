package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * The meshoptimizer lossless triangle-list and index-sequence formats (versions 0 and 1).
 */
public final class IndexCodec {
    private static final int TRIANGLE_HEADER = 0xe0;
    private static final int SEQUENCE_HEADER = 0xd0;
    private static final byte[] AUX = {
        0x00,
        0x76,
        (byte) 0x87,
        0x56,
        0x67,
        0x78,
        (byte) 0xa9,
        (byte) 0x86,
        0x65,
        (byte) 0x89,
        0x68,
        (byte) 0x98,
        0x01,
        0x69,
        0,
        0
    };
    private static final int[] ROTATIONS = {0, 1, 2, 0, 1};

    private IndexCodec() {}

    private static final class Fifo {
        private final long[] edges = new long[16];
        private final int[] vertices = new int[16];
        private int edgeOffset;
        private int vertexOffset;

        private Fifo() {
            Arrays.fill(edges, -1L);
            Arrays.fill(vertices, -1);
        }

        private static long edge(int a, int b) {
            return ((long) a << 32) | Integer.toUnsignedLong(b);
        }

        private int findEdge(int a, int b, int c) {
            long ab = edge(a, b);
            long bc = edge(b, c);
            long ca = edge(c, a);
            for (int i = 0; i < 16; i++) {
                long edge = getEdge(i);
                if (edge == ab) {
                    return i << 2;
                }
                if (edge == bc) {
                    return i << 2 | 1;
                }
                if (edge == ca) {
                    return i << 2 | 2;
                }
            }
            return -1;
        }

        private long getEdge(int age) {
            return edges[(edgeOffset - 1 - age) & 15];
        }

        private void pushEdge(int a, int b) {
            edges[edgeOffset] = edge(a, b);
            edgeOffset = (edgeOffset + 1) & 15;
        }

        private int findVertex(int vertex) {
            for (int i = 0; i < 16; i++) {
                if (getVertex(i + 1) == vertex) {
                    return i;
                }
            }
            return -1;
        }

        private int getVertex(int age) {
            return vertices[(vertexOffset - age) & 15];
        }

        private void pushVertex(int vertex, boolean advance) {
            vertices[vertexOffset] = vertex;
            if (advance) {
                vertexOffset = (vertexOffset + 1) & 15;
            }
        }
    }

    private static final class Cursor {
        private final byte[] buffer;
        private int position;

        private Cursor(byte[] buffer, int position) {
            this.buffer = buffer;
            this.position = position;
        }

        private void write(int value) {
            buffer[position++] = (byte) value;
        }

        private int read() {
            return buffer[position++] & 255;
        }

        private void writeVarint(int value) {
            do {
                write((value & 127) | (Integer.compareUnsigned(value, 127) > 0 ? 128 : 0));
                value >>>= 7;
            } while (value != 0);
        }

        private int readVarint() {
            int value = read();
            if (value < 128) {
                return value;
            }
            int result = value & 127;
            for (int shift = 7; shift <= 28; shift += 7) {
                int group = read();
                result |= (group & 127) << shift;
                if (group < 128) {
                    break;
                }
            }
            return result;
        }

        private void writeIndex(int index, int last) {
            writeVarint(zigzag(index - last));
        }

        private int readIndex(int last) {
            return last + unzigzag(readVarint());
        }
    }

    private static int zigzag(int value) {
        return (value << 1) ^ (value >> 31);
    }

    private static int unzigzag(int value) {
        return (value >>> 1) ^ -(value & 1);
    }

    private static void validateEncode(
            byte[] buffer, int size, int[] indices, int count, int version) {
        require(
                size >= 0 && size <= buffer.length && count >= 0 && count <= indices.length,
                "Invalid index codec buffer length");
        require(version == 0 || version == 1, "Unsupported index encode version");
    }

    /**
     * Encodes a triangle list with format version 1.
     */
    public static int encodeIndexBuffer(byte[] buffer, int size, int[] indices, int count) {
        return encodeIndexBuffer(buffer, size, indices, count, 1);
    }

    /**
     * Encodes a triangle list, returning the number of bytes or zero if the buffer is too small.
     */
    public static int encodeIndexBuffer(
            byte[] buffer, int size, int[] indices, int count, int version) {
        validateEncode(buffer, size, indices, count, version);
        Checks.triangles(count);
        int faces = count / 3;
        if (size < 1 + faces + AUX.length) {
            return 0;
        }
        buffer[0] = (byte) (TRIANGLE_HEADER | version);
        Fifo fifo = new Fifo();
        int next = 0;
        int last = 0;
        int maxFifo = version >= 1 ? 13 : 15;
        int end = size - AUX.length;
        Cursor data = new Cursor(buffer, 1 + faces);
        for (int i = 0; i < count; i += 3) {
            if (data.position > end) {
                return 0;
            }
            int edge = fifo.findEdge(indices[i], indices[i + 1], indices[i + 2]);
            int code = 1 + i / 3;
            if (edge >= 0 && edge >> 2 < 15) {
                int rotation = edge & 3;
                final int a = indices[i + ROTATIONS[rotation]];
                final int b = indices[i + ROTATIONS[rotation + 1]];
                int c = indices[i + ROTATIONS[rotation + 2]];
                int fc = fifo.findVertex(c);
                int fec = fc >= 1 && fc < maxFifo ? fc : c == next ? 0 : 15;
                if (fec == 0) {
                    next++;
                }
                if (fec == 15 && version >= 1) {
                    if (c + 1 == last) {
                        fec = 13;
                        last = c;
                    }
                    if (c == last + 1) {
                        fec = 14;
                        last = c;
                    }
                }
                buffer[code] = (byte) ((edge >> 2) << 4 | fec);
                if (fec == 15) {
                    data.writeIndex(c, last);
                    last = c;
                }
                if (fec == 0 || fec >= maxFifo) {
                    fifo.pushVertex(c, true);
                }
                fifo.pushEdge(c, b);
                fifo.pushEdge(a, c);
            } else {
                int rotation = indices[i + 1] == next ? 1 : indices[i + 2] == next ? 2 : 0;
                int a = indices[i + ROTATIONS[rotation]];
                int b = indices[i + ROTATIONS[rotation + 1]];
                int c = indices[i + ROTATIONS[rotation + 2]];
                boolean reset = a == 0 && b == 1 && c == 2 && next != 0 && version >= 1;
                if (reset) {
                    next = 0;
                    Arrays.fill(fifo.vertices, -1);
                }
                int fb = fifo.findVertex(b);
                int fc = fifo.findVertex(c);
                int fea = a == next ? 0 : 15;
                if (fea == 0) {
                    next++;
                }
                int feb = fb >= 0 && fb < 14 ? fb + 1 : b == next ? 0 : 15;
                if (feb == 0) {
                    next++;
                }
                int fec = fc >= 0 && fc < 14 ? fc + 1 : c == next ? 0 : 15;
                if (fec == 0) {
                    next++;
                }
                int aux = (feb << 4) | fec;
                int tableIndex = auxIndex(aux);
                if (fea == 0 && tableIndex >= 0 && tableIndex < 14 && !reset) {
                    buffer[code] = (byte) (0xf0 | tableIndex);
                } else {
                    buffer[code] = (byte) (0xfe | fea);
                    data.write(aux);
                }

                if (fea == 15) {
                    data.writeIndex(a, last);
                    last = a;
                }
                if (feb == 15) {
                    data.writeIndex(b, last);
                    last = b;
                }
                if (fec == 15) {
                    data.writeIndex(c, last);
                    last = c;
                }
                if (fea == 0 || fea == 15) {
                    fifo.pushVertex(a, true);
                }
                if (feb == 0 || feb == 15) {
                    fifo.pushVertex(b, true);
                }
                if (fec == 0 || fec == 15) {
                    fifo.pushVertex(c, true);
                }
                fifo.pushEdge(b, a);
                fifo.pushEdge(c, b);
                fifo.pushEdge(a, c);
            }
        }
        if (data.position > end) {
            return 0;
        }
        System.arraycopy(AUX, 0, buffer, data.position, AUX.length);
        return data.position + AUX.length;
    }

    private static int auxIndex(int value) {
        for (int i = 0; i < AUX.length; i++) {
            if ((AUX[i] & 255) == value) {
                return i;
            }
        }
        return -1;
    }

    private static int vertexBits(long vertexCount) {
        require(vertexCount >= 0 && vertexCount <= 0x1_0000_0000L, "Invalid unsigned vertex count");
        return Math.max(1, Long.SIZE - Long.numberOfLeadingZeros(Math.max(0, vertexCount - 1)));
    }

    /**
     * Returns the upstream worst-case triangle encoding size.
     */
    public static int encodeIndexBufferBound(int count, long vertexCount) {
        Checks.triangles(count);
        int groups = (vertexBits(vertexCount) + 7) / 7;
        return Math.toIntExact(17L + (long) (count / 3) * (2 + 3 * groups));
    }

    /**
     * Returns the upstream worst-case sequence encoding size.
     */
    public static int encodeIndexSequenceBound(int count, long vertexCount) {
        require(count >= 0, "Invalid index count");
        int groups = (vertexBits(vertexCount) + 8) / 7;
        return Math.toIntExact(5L + (long) count * groups);
    }

    /**
     * Determines the triangle or sequence format version from its header. Returns -1 on invalid
     * headers.
     */
    public static int decodeIndexVersion(byte[] buffer, int size) {
        require(size >= 0 && size <= buffer.length, "Invalid codec size");
        if (size < 1) {
            return -1;
        }
        int header = buffer[0] & 0xf0;
        int version = buffer[0] & 15;
        return (header == TRIANGLE_HEADER || header == SEQUENCE_HEADER) && version <= 1
                ? version
                : -1;
    }

    /**
     * Decodes a triangle list. Returns 0 on success or an upstream negative error code.
     */
    public static int decodeIndexBuffer(int[] destination, int count, byte[] buffer, int size) {
        return decodeTriangles(destination, null, count, buffer, size);
    }

    /**
     * Decodes a triangle list to raw unsigned 16-bit indices.
     */
    public static int decodeIndexBuffer(short[] destination, int count, byte[] buffer, int size) {
        return decodeTriangles(null, destination, count, buffer, size);
    }

    private static void validateDecode(
            int[] ints, short[] shorts, int count, byte[] buffer, int size) {
        int length = ints != null ? ints.length : shorts.length;
        require(
                count >= 0 && count <= length && size >= 0 && size <= buffer.length,
                "Invalid index codec buffer length");
    }

    private static void writeOutput(int[] ints, short[] shorts, int offset, int index) {
        if (ints != null) {
            ints[offset] = index;
        } else {
            shorts[offset] = (short) index;
        }
    }

    private static int decodeTriangles(
            int[] ints, short[] shorts, int count, byte[] buffer, int size) {
        validateDecode(ints, shorts, count, buffer, size);
        Checks.triangles(count);
        int faces = count / 3;
        if (size < 1 + faces + AUX.length) {
            return -2;
        }
        int version = decodeIndexVersion(buffer, size);
        if ((buffer[0] & 0xf0) != TRIANGLE_HEADER || version < 0) {
            return -1;
        }
        int end = size - AUX.length;
        Cursor data = new Cursor(buffer, 1 + faces);
        Fifo fifo = new Fifo();
        int next = 0;
        int last = 0;
        int maxFifo = version >= 1 ? 13 : 15;

        for (int i = 0; i < faces; i++) {
            int code = buffer[1 + i] & 255;
            int a;
            int b;
            int c;
            if (code < 0xf0) {
                long edge = fifo.getEdge(code >>> 4);
                a = (int) (edge >>> 32);
                b = (int) edge;
                int fec = code & 15;
                if (fec < maxFifo) {
                    c = fec == 0 ? next++ : fifo.getVertex(fec + 1);
                    fifo.pushVertex(c, fec == 0);
                } else {
                    if (data.position > end) {
                        return -2;
                    }
                    c = fec != 15 ? last + (fec * 2 - 27) : data.readIndex(last);
                    last = c;
                    fifo.pushVertex(c, true);
                }
                fifo.pushEdge(c, b);
                fifo.pushEdge(a, c);
            } else {
                boolean table = code < 0xfe;
                if (!table && data.position > end) {
                    return -2;
                }
                int aux = table ? buffer[end + (code & 15)] & 255 : data.read();
                int fea = code == 0xff ? 15 : 0;
                int feb = aux >>> 4;
                final int fec = aux & 15;
                if (!table && aux == 0) {
                    next = 0;
                }
                a = fea == 0 ? next++ : 0;
                b = feb == 0 ? next++ : fifo.getVertex(feb);
                c = fec == 0 ? next++ : fifo.getVertex(fec);
                if (!table) {
                    if (fea == 15) {
                        a = data.readIndex(last);
                        last = a;
                    }
                    if (feb == 15) {
                        b = data.readIndex(last);
                        last = b;
                    }
                    if (fec == 15) {
                        c = data.readIndex(last);
                        last = c;
                    }
                }
                fifo.pushVertex(a, true);
                fifo.pushVertex(b, feb == 0 || (!table && feb == 15));
                fifo.pushVertex(c, fec == 0 || (!table && fec == 15));
                fifo.pushEdge(b, a);
                fifo.pushEdge(c, b);
                fifo.pushEdge(a, c);
            }

            writeOutput(ints, shorts, i * 3, a);
            writeOutput(ints, shorts, i * 3 + 1, b);
            writeOutput(ints, shorts, i * 3 + 2, c);
        }
        return data.position == end ? 0 : -3;
    }

    /**
     * Encodes an arbitrary index sequence with format version 1.
     */
    public static int encodeIndexSequence(byte[] buffer, int size, int[] indices, int count) {
        return encodeIndexSequence(buffer, size, indices, count, 1);
    }

    /**
     * Encodes an index sequence with the chosen version. Returns zero on insufficient capacity.
     */
    public static int encodeIndexSequence(
            byte[] buffer, int size, int[] indices, int count, int version) {
        validateEncode(buffer, size, indices, count, version);
        if (size < 5L + count) {
            return 0;
        }
        buffer[0] = (byte) (SEQUENCE_HEADER | version);
        int[] last = new int[2];
        int baseline = 0;
        Cursor data = new Cursor(buffer, 1);
        int end = size - 4;
        for (int i = 0; i < count; i++) {
            if (data.position >= end) {
                return 0;
            }
            int index = indices[i];
            if (Math.abs(index - last[baseline]) >= 30) {
                baseline ^= 1;
            }
            data.writeVarint((zigzag(index - last[baseline]) << 1) | baseline);
            last[baseline] = index;
        }
        if (data.position > end) {
            return 0;
        }
        Arrays.fill(buffer, data.position, data.position + 4, (byte) 0);
        return data.position + 4;
    }

    /**
     * Decodes an index sequence. Returns 0 on success or an upstream negative error code.
     */
    public static int decodeIndexSequence(int[] destination, int count, byte[] buffer, int size) {
        return decodeSequence(destination, null, count, buffer, size);
    }

    /**
     * Decodes an index sequence to raw unsigned 16-bit indices.
     */
    public static int decodeIndexSequence(short[] destination, int count, byte[] buffer, int size) {
        return decodeSequence(null, destination, count, buffer, size);
    }

    private static int decodeSequence(
            int[] ints, short[] shorts, int count, byte[] buffer, int size) {
        validateDecode(ints, shorts, count, buffer, size);
        if (size < 5L + count) {
            return -2;
        }
        if ((buffer[0] & 0xf0) != SEQUENCE_HEADER || decodeIndexVersion(buffer, size) < 0) {
            return -1;
        }
        int[] last = new int[2];
        Cursor data = new Cursor(buffer, 1);
        int end = size - 4;
        for (int i = 0; i < count; i++) {
            if (data.position >= end) {
                return -2;
            }
            int value = data.readVarint();
            int baseline = value & 1;
            int index = last[baseline] + unzigzag(value >>> 1);
            last[baseline] = index;
            writeOutput(ints, shorts, i, index);
        }
        return data.position == end ? 0 : -3;
    }
}
