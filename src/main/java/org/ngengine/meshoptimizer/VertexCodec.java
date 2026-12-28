package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * The meshoptimizer lossless vertex-buffer format (versions 0 and 1).
 */
public final class VertexCodec {
    private static final int HEADER = 0xa0;
    private static final int BLOCK_BYTES = 8192;
    private static final int BLOCK_MAX = 256;
    private static final int GROUP = 16;
    private static final int GROUP_LIMIT = 24;
    private static final int TAIL_MIN_V0 = 32;
    private static final int TAIL_MIN_V1 = 24;
    private static final int[] BITS_V0 = {0, 2, 4, 8};
    private static final int[] BITS_V1 = {0, 1, 2, 4, 8};

    private VertexCodec() {}

    private static int blockSize(int stride) {
        return Math.min((BLOCK_BYTES / stride) & ~(GROUP - 1), BLOCK_MAX);
    }

    private static int alignGroup(int count) {
        return (count + GROUP - 1) & ~(GROUP - 1);
    }

    private static int groupHeaderSize(int count) {
        return (count / GROUP + 3) / 4;
    }

    private static boolean groupIsZero(byte[] source, int offset) {
        int bits = 0;
        for (int i = 0; i < GROUP; i++) {
            bits |= source[offset + i];
        }
        return bits == 0;
    }

    private static int measureGroup(byte[] source, int offset, int bits) {
        if (bits == 0) {
            return groupIsZero(source, offset) ? 0 : Integer.MAX_VALUE;
        }
        if (bits == 8) {
            return GROUP;
        }
        int bytes = GROUP * bits / 8;
        int sentinel = (1 << bits) - 1;
        for (int i = 0; i < GROUP; i++) {
            if ((source[offset + i] & 255) >= sentinel) {
                bytes++;
            }
        }
        return bytes;
    }

    private static int encodeGroup(byte[] target, int write, byte[] source, int offset, int bits) {
        if (bits == 0) {
            return write;
        }
        if (bits == 8) {
            System.arraycopy(source, offset, target, write, GROUP);
            return write + GROUP;
        }
        int valuesPerByte = 8 / bits;
        int sentinel = (1 << bits) - 1;
        for (int i = 0; i < GROUP; i += valuesPerByte) {
            int packed = 0;
            for (int j = 0; j < valuesPerByte; j++) {
                int value = Math.min(source[offset + i + j] & 255, sentinel);
                // One-bit groups use least-significant bit first.
                if (bits == 1) {
                    packed |= value << j;
                } else {
                    packed = (packed << bits) | value;
                }
            }
            target[write++] = (byte) packed;
        }
        for (int i = 0; i < GROUP; i++) {
            int value = source[offset + i] & 255;
            if (value >= sentinel) {
                target[write++] = (byte) value;
            }
        }
        return write;
    }

    private static int encodeBytes(
            byte[] target, int write, int size, byte[] source, int count, int[] bits, int mode) {
        int header = write;
        int headerSize = groupHeaderSize(count);
        if (size - write < headerSize) {
            return -1;
        }
        write += headerSize;
        Arrays.fill(target, header, write, (byte) 0);
        int lastBits = -1;
        for (int i = 0; i < count; i += GROUP) {
            if (size - write < GROUP_LIMIT) {
                return -1;
            }
            int best = 3;
            int bestSize = measureGroup(source, i, bits[mode + best]);
            for (int k = 0; k < 3; k++) {
                int candidate = bits[mode + k];
                int candidateSize = measureGroup(source, i, candidate);
                if (candidateSize < bestSize
                        || (candidateSize == bestSize
                                && candidate == lastBits
                                && bits[mode + best] != 8)) {
                    best = k;
                    bestSize = candidateSize;
                }
            }
            int group = i / GROUP;
            target[header + group / 4] |= (byte) (best << ((group % 4) * 2));
            lastBits = bits[mode + best];
            write = encodeGroup(target, write, source, i, lastBits);
        }
        return write;
    }

    private static int readWord(byte[] data, int offset, int width) {
        int value = data[offset] & 255;
        if (width >= 2) {
            value |= (data[offset + 1] & 255) << 8;
        }
        if (width == 4) {
            value |= ((data[offset + 2] & 255) << 16) | ((data[offset + 3] & 255) << 24);
        }
        return value;
    }

    private static void encodeDeltas(
            byte[] target,
            byte[] vertices,
            int offset,
            int count,
            int stride,
            byte[] previous,
            int lane,
            int channel) {
        int width = 1 << (channel & 3);
        int wordOffset = lane & ~(width - 1);
        int shift = (lane & (width - 1)) * 8;
        int prior = readWord(previous, wordOffset, width);
        int current = offset + wordOffset;
        for (int i = 0; i < count; i++) {
            int value = readWord(vertices, current, width);
            int delta;
            if (width == 4) {
                delta = Integer.rotateLeft(value ^ prior, channel >>> 4);
            } else {
                int difference = width == 1 ? (byte) (value - prior) : (short) (value - prior);
                delta = (difference << 1) ^ (difference >> 31);
            }
            target[i] = (byte) (delta >>> shift);
            current += stride;
            prior = value;
        }
    }

    private static int estimateBits(int value) {
        return value <= 15 ? (value <= 3 ? (value == 0 ? 0 : 2) : 4) : 8;
    }

    private static int estimateRotate(byte[] vertices, int count, int stride, int lane) {
        long[] sizes = new long[8];
        int offset = lane;
        int last = readWord(vertices, offset, 4);
        for (int base = 0; base < count; base += GROUP) {
            int consistency = 0;
            int length = Math.min(count - base, GROUP);
            for (int i = 0; i < length; i++) {
                int value = readWord(vertices, offset, 4);
                consistency |= value ^ last;
                last = value;
                offset += stride;
            }
            for (int rot = 0; rot < sizes.length; rot++) {
                int mask = Integer.rotateLeft(consistency, rot);
                sizes[rot] +=
                        estimateBits(mask & 255)
                                + estimateBits((mask >>> 8) & 255)
                                + estimateBits((mask >>> 16) & 255)
                                + estimateBits(mask >>> 24);
            }
        }
        int best = 0;
        for (int rot = 1; rot < sizes.length; rot++) {
            if (sizes[rot] < sizes[best]) {
                best = rot;
            }
        }
        return best;
    }

    private static int estimateChannel(
            byte[] vertices,
            int count,
            int stride,
            int lane,
            int vertexBlockSize,
            int maxChannel,
            int rotation,
            byte[] scratch,
            byte[] previous) {
        long[] sizes = new long[3];
        for (int i = 0; i < count; i += vertexBlockSize * 3) {
            int length = Math.min(vertexBlockSize, count - i);
            Arrays.fill(scratch, length, alignGroup(length), (byte) 0);
            System.arraycopy(vertices, Math.max(0, i - 1) * stride, previous, 0, stride);

            for (int channel = 0; channel < maxChannel; channel++) {
                for (int j = 0; j < 4; j++) {
                    encodeDeltas(
                            scratch,
                            vertices,
                            i * stride,
                            length,
                            stride,
                            previous,
                            lane + j,
                            channel | (rotation << 4));
                    for (int g = 0; g < length; g += GROUP) {
                        int size =
                                Math.min(measureGroup(scratch, g, 1), measureGroup(scratch, g, 2));
                        sizes[channel] +=
                                Math.min(size, Math.min(measureGroup(scratch, g, 4), GROUP));
                    }
                }
            }
        }
        int best = 0;
        for (int channel = 1; channel < maxChannel; channel++) {
            if (sizes[channel] < sizes[best]) {
                best = channel;
            }
        }
        return best == 2 ? best | (rotation << 4) : best;
    }

    private static int estimateControl(byte[] buffer, int count, int aligned, int level) {
        boolean zero = true;
        for (int i = 0; i < aligned; i += GROUP) {
            if (!groupIsZero(buffer, i)) {
                zero = false;
                break;
            }
        }
        if (zero) {
            return 2;
        }
        if (level == 0) {
            return 1;
        }

        int bytes0 = groupHeaderSize(aligned);
        int bytes1 = bytes0;
        for (int i = 0; i < aligned; i += GROUP) {
            int packed =
                    Math.min(
                            Math.min(measureGroup(buffer, i, 1), measureGroup(buffer, i, 2)),
                            measureGroup(buffer, i, 4));
            bytes0 += Math.min(packed, measureGroup(buffer, i, 0));
            bytes1 += Math.min(packed, GROUP);
        }
        return bytes0 < count || bytes1 < count ? (bytes0 < bytes1 ? 0 : 1) : 3;
    }

    private static int encodeBlock(
            byte[] target,
            int write,
            int size,
            byte[] vertices,
            int offset,
            int count,
            int stride,
            byte[] previous,
            byte[] channels,
            int version,
            int level,
            byte[] scratch) {
        int aligned = alignGroup(count);
        Arrays.fill(scratch, count, aligned, (byte) 0);
        int controlSize = version == 0 ? 0 : stride / 4;
        if (size - write < controlSize) {
            return -1;
        }
        int control = write;
        write += controlSize;
        Arrays.fill(target, control, write, (byte) 0);

        for (int lane = 0; lane < stride; lane++) {
            encodeDeltas(
                    scratch,
                    vertices,
                    offset,
                    count,
                    stride,
                    previous,
                    lane,
                    version == 0 ? 0 : channels[lane / 4] & 255);
            int mode = 0;
            if (version != 0) {
                mode = estimateControl(scratch, count, aligned, level);
                target[control + lane / 4] |= (byte) (mode << ((lane % 4) * 2));
            }
            if (mode == 3) {
                if (size - write < count) {
                    return -1;
                }
                System.arraycopy(scratch, 0, target, write, count);
                write += count;
            } else if (mode != 2) {
                write =
                        encodeBytes(
                                target,
                                write,
                                size,
                                scratch,
                                aligned,
                                version == 0 ? BITS_V0 : BITS_V1,
                                mode);
                if (write < 0) {
                    return -1;
                }
            }
        }
        System.arraycopy(vertices, offset + stride * (count - 1), previous, 0, stride);
        return write;
    }

    private static void validateStride(int stride) {
        require(stride > 0 && stride <= 256 && stride % 4 == 0, "Invalid vertex codec stride");
    }

    /**
     * Encodes tightly packed records with version 1 and the upstream default compression level.
     */
    public static int encodeVertexBuffer(
            byte[] buffer, int size, byte[] vertices, int count, int stride) {
        return encodeVertexBufferLevel(buffer, size, vertices, count, stride, 2, 1);
    }

    /**
     * Encodes tightly packed records. Returns the encoded size or zero on insufficient capacity.
     */
    public static int encodeVertexBufferLevel(
            byte[] buffer,
            int size,
            byte[] vertices,
            int count,
            int stride,
            int level,
            int version) {
        validateStride(stride);
        Checks.records(vertices.length, count, stride, stride);
        require(
                size >= 0 && size <= buffer.length && buffer != vertices,
                "Invalid vertex codec buffer");
        require(level >= 0 && level <= 9 && version <= 1, "Invalid compression level or version");
        version = version < 0 ? 1 : version;
        if (size < 1) {
            return 0;
        }

        buffer[0] = (byte) (HEADER | version);
        byte[] first = new byte[stride];
        if (count > 0) {
            System.arraycopy(vertices, 0, first, 0, stride);
        }

        int block = blockSize(stride);
        byte[] previous = new byte[stride];
        byte[] scratch = new byte[BLOCK_MAX];
        byte[] channels = new byte[stride / 4];
        if (version != 0 && level > 1 && count > 1) {
            for (int lane = 0; lane < stride; lane += 4) {
                int rotation = level >= 3 ? estimateRotate(vertices, count, stride, lane) : 0;
                channels[lane / 4] =
                        (byte)
                                estimateChannel(
                                        vertices,
                                        count,
                                        stride,
                                        lane,
                                        block,
                                        level >= 3 ? 3 : 2,
                                        rotation,
                                        scratch,
                                        previous);
            }
        }

        System.arraycopy(first, 0, previous, 0, stride);
        int write = 1;
        for (int i = 0; i < count; i += block) {
            write =
                    encodeBlock(
                            buffer,
                            write,
                            size,
                            vertices,
                            i * stride,
                            Math.min(block, count - i),
                            stride,
                            previous,
                            channels,
                            version,
                            level,
                            scratch);
            if (write < 0) {
                return 0;
            }
        }

        int tail = stride + (version == 0 ? 0 : channels.length);
        int padded = Math.max(tail, version == 0 ? TAIL_MIN_V0 : TAIL_MIN_V1);
        if (size - write < padded) {
            return 0;
        }
        int padding = padded - tail;
        Arrays.fill(buffer, write, write + padding, (byte) 0);
        System.arraycopy(first, 0, buffer, write + padding, stride);
        if (version != 0) {
            System.arraycopy(channels, 0, buffer, write + padding + stride, channels.length);
        }
        return write + padded;
    }

    /**
     * Returns the upstream worst-case encoding size for tightly packed vertex records.
     */
    public static int encodeVertexBufferBound(int count, int stride) {
        validateStride(stride);
        require(count >= 0, "Invalid vertex count");
        int block = blockSize(stride);
        long blockCount = ((long) count + block - 1) / block;
        int bytesPerBlock = stride / 4 + stride * (groupHeaderSize(block) + block);
        return Math.toIntExact(
                1 + blockCount * bytesPerBlock + Math.max(stride + stride / 4, TAIL_MIN_V0));
    }

    /**
     * Returns the encoded vertex format version or -1 if the header is invalid.
     */
    public static int decodeVertexVersion(byte[] buffer, int size) {
        require(size >= 0 && size <= buffer.length, "Invalid vertex codec size");
        if (size == 0 || (buffer[0] & 0xf0) != HEADER || (buffer[0] & 15) > 1) {
            return -1;
        }
        return buffer[0] & 15;
    }

    private static int decodeGroup(byte[] source, int read, byte[] target, int offset, int bits) {
        if (bits == 0) {
            Arrays.fill(target, offset, offset + GROUP, (byte) 0);
            return read;
        }
        if (bits == 8) {
            System.arraycopy(source, read, target, offset, GROUP);
            return read + GROUP;
        }
        int valuesPerByte = 8 / bits;
        int nextLiteral = read + GROUP / valuesPerByte;
        int sentinel = (1 << bits) - 1;
        for (int i = 0; i < GROUP; i += valuesPerByte) {
            int packed = source[read++] & 255;
            for (int j = 0; j < valuesPerByte; j++) {
                int shift = bits == 1 ? j : 8 - (j + 1) * bits;
                int value = (packed >>> shift) & sentinel;
                target[offset + i + j] = value == sentinel ? source[nextLiteral++] : (byte) value;
            }
        }
        return nextLiteral;
    }

    private static int decodeBytes(
            byte[] source,
            int read,
            int size,
            byte[] target,
            int offset,
            int count,
            int[] bits,
            int mode) {
        int headerSize = groupHeaderSize(count);
        if (size - read < headerSize) {
            return -1;
        }
        int header = read;
        read += headerSize;
        for (int i = 0; i < count; i += GROUP) {
            if (size - read < GROUP_LIMIT) {
                return -1;
            }
            int group = i / GROUP;
            int kind = (source[header + group / 4] >>> ((group % 4) * 2)) & 3;
            read = decodeGroup(source, read, target, offset + i, bits[mode + kind]);
        }
        return read;
    }

    private static void decodeDeltas(
            byte[] lanes,
            byte[] vertices,
            int offset,
            int count,
            int stride,
            byte[] previous,
            int lane,
            int width,
            int rotation) {
        for (int start = 0; start < 4; start += width) {
            int prior = readWord(previous, lane + start, width);
            int out = offset + lane + start;
            int input = start * count;
            for (int i = 0; i < count; i++) {
                int encoded = lanes[input + i] & 255;
                for (int byteIndex = 1; byteIndex < width; byteIndex++) {
                    encoded |= (lanes[input + i + byteIndex * count] & 255) << (byteIndex * 8);
                }
                int value =
                        width == 4
                                ? Integer.rotateRight(encoded, rotation) ^ prior
                                : ((encoded >>> 1) ^ -(encoded & 1)) + prior;
                for (int byteIndex = 0; byteIndex < width; byteIndex++) {
                    vertices[out + byteIndex] = (byte) (value >>> (byteIndex * 8));
                }
                prior = width == 1 ? value & 255 : width == 2 ? value & 65535 : value;
                out += stride;
            }
        }
    }

    private static int decodeBlock(
            byte[] buffer,
            int read,
            int size,
            byte[] destination,
            int offset,
            int count,
            int stride,
            byte[] previous,
            int channels,
            int version,
            byte[] scratch) {
        int aligned = alignGroup(count);
        int controlSize = version == 0 ? 0 : stride / 4;
        if (size - read < controlSize) {
            return -1;
        }
        int control = read;
        read += controlSize;
        for (int lane = 0; lane < stride; lane += 4) {
            int modes = version == 0 ? 0 : buffer[control + lane / 4] & 255;
            for (int j = 0; j < 4; j++) {
                int mode = (modes >>> (j * 2)) & 3;
                int start = j * count;
                if (mode == 3) {
                    if (size - read < count) {
                        return -1;
                    }
                    System.arraycopy(buffer, read, scratch, start, count);
                    read += count;
                } else if (mode == 2) {
                    Arrays.fill(scratch, start, start + count, (byte) 0);
                } else {
                    read =
                            decodeBytes(
                                    buffer,
                                    read,
                                    size,
                                    scratch,
                                    start,
                                    aligned,
                                    version == 0 ? BITS_V0 : BITS_V1,
                                    mode);
                    if (read < 0) {
                        return -1;
                    }
                }
            }

            int channel = version == 0 ? 0 : buffer[channels + lane / 4] & 255;
            if ((channel & 3) == 3) {
                return -1;
            }
            decodeDeltas(
                    scratch,
                    destination,
                    offset,
                    count,
                    stride,
                    previous,
                    lane,
                    1 << (channel & 3),
                    channel >>> 4);
        }
        System.arraycopy(destination, offset + stride * (count - 1), previous, 0, stride);
        return read;
    }

    /**
     * Decodes a tightly packed vertex buffer. Returns 0 on success or an upstream negative error
     * code.
     */
    public static int decodeVertexBuffer(
            byte[] destination, int count, int stride, byte[] buffer, int size) {
        validateStride(stride);
        Checks.records(destination.length, count, stride, stride);
        require(
                size >= 0 && size <= buffer.length && buffer != destination,
                "Invalid vertex codec buffer");
        if (size == 0) {
            return -2;
        }
        int version = decodeVertexVersion(buffer, size);
        if (version < 0) {
            return -1;
        }
        int tail = stride + (version == 0 ? 0 : stride / 4);
        int padded = Math.max(tail, version == 0 ? TAIL_MIN_V0 : TAIL_MIN_V1);
        if (size - 1 < padded) {
            return -2;
        }
        int tailOffset = size - tail;
        byte[] previous = Arrays.copyOfRange(buffer, tailOffset, tailOffset + stride);
        byte[] scratch = new byte[BLOCK_MAX * 4];
        int block = blockSize(stride);
        int read = 1;
        for (int i = 0; i < count; i += block) {
            read =
                    decodeBlock(
                            buffer,
                            read,
                            size,
                            destination,
                            i * stride,
                            Math.min(block, count - i),
                            stride,
                            previous,
                            tailOffset + stride,
                            version,
                            scratch);
            if (read < 0) {
                return -2;
            }
        }
        return size - read == padded ? 0 : -3;
    }
}
