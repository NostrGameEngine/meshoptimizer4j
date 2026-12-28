package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * Measures, rasterizes, and compacts two-state and four-state opacity micromaps.
 */
public final strictfp class OpacityMaps {
    private static final int[][] EDGES = {
        {0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {5, 1}, {1, 3}, {3, 5}
    };
    private static final int[][] TRIANGLES = {
        {0, 1, 5, 0, 6, 5}, {5, 3, 1, 8, 7, 6}, {1, 2, 3, 1, 2, 7}, {3, 5, 4, 8, 4, 3}
    };
    private static final int MURMUR = 0x5bd1e995;

    private OpacityMaps() {}

    private static void validateTexture(int width, int height) {
        require(
                width >= 1 && width <= 16384 && height >= 1 && height <= 16384,
                "Invalid texture dimensions");
    }

    /**
     * Returns the number of bytes storing all microtriangles at this subdivision level.
     */
    public static int opacityMapEntrySize(int level, int states) {
        require(
                level >= 0 && level <= 12 && (states == 2 || states == 4),
                "Invalid opacity map format");
        return ((1 << (level * 2)) * (states >>> 1) + 7) >>> 3;
    }

    private static int quantizeSubpixel(float value, int size) {
        return (int) (value * (size * 4) + (value >= 0 ? 0.5f : -0.5f));
    }

    private static int hashWord(int hash, int key) {
        key *= MURMUR;
        key ^= key >>> 24;
        key *= MURMUR;
        return hash * MURMUR ^ key;
    }

    /**
     * Determines levels and deduplicates raster requests in triangle order.
     */
    public static int opacityMapMeasure(
            byte[] levels,
            int[] sources,
            int[] mapIndices,
            int[] indices,
            int indexCount,
            float[] uv,
            int vertexCount,
            int uvStride,
            int width,
            int height,
            int maxLevel,
            float targetEdge) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        validateTexture(width, height);
        require(uvStride >= 8 && uvStride <= 256 && uvStride % 4 == 0, "Invalid UV stride");
        Checks.records(uv.length, vertexCount, 2, uvStride / 4);
        int faces = indexCount / 3;
        require(
                levels.length >= faces && sources.length >= faces && mapIndices.length >= faces,
                "Invalid opacity map destinations");
        require(
                maxLevel >= 0 && maxLevel <= 12 && targetEdge >= 0f,
                "Invalid opacity map subdivision");
        int stride = uvStride / 4;
        float textureArea = (float) width * height;
        int[] table = new int[VertexRemap.hashBuckets(faces)];
        Arrays.fill(table, -1);
        int mask = table.length - 1;
        int[] quantized = new int[Math.multiplyExact(faces, 6)];
        int unique = 0;
        for (int i = 0; i < faces; i++) {
            int a = indices[i * 3] * stride;
            int b = indices[i * 3 + 1] * stride;
            int c = indices[i * 3 + 2] * stride;
            float u0 = uv[a];
            float v0 = uv[a + 1];
            float u1 = uv[b];
            float v1 = uv[b + 1];
            float u2 = uv[c];
            float v2 = uv[c + 1];
            int level = maxLevel;
            if (targetEdge > 0) {
                float area =
                        Math.abs((u1 - u0) * (v2 - v0) - (u2 - u0) * (v1 - v0)) * 0.5f * textureArea;
                float ratio = (float) Math.sqrt(area) / targetEdge;
                float l = (float) (Math.log(ratio > 1 ? ratio : 1f) / Math.log(2));
                level = Math.min(maxLevel, Math.max(0, (int) (l + 0.5f)));
            }

            int base = unique * 6;
            quantized[base] = quantizeSubpixel(u0, width);
            quantized[base + 1] = quantizeSubpixel(v0, height);
            quantized[base + 2] = quantizeSubpixel(u1, width);
            quantized[base + 3] = quantizeSubpixel(v1, height);
            quantized[base + 4] = quantizeSubpixel(u2, width);
            quantized[base + 5] = quantizeSubpixel(v2, height);
            int hash = level;
            for (int k = 0; k < 6; k++) {
                hash = hashWord(hash, quantized[base + k]);
            }
            int slot = hash & mask;
            for (int probe = 1; table[slot] != -1; probe++) {
                int entry = table[slot];
                int offset = entry * 6;
                if (levels[entry] == level
                        && Arrays.equals(
                                quantized, base, base + 6, quantized, offset, offset + 6)) {
                    break;
                }
                slot = (slot + probe) & mask;
            }
            if (table[slot] == -1) {
                table[slot] = unique;
                levels[unique] = (byte) level;
                sources[unique++] = i;
            }
            mapIndices[i] = table[slot];
        }
        return unique;
    }

    private static final class Raster {
        private final byte[] texture;
        private final byte[] result;
        private final int width;
        private final int height;
        private final int stride;
        private final int pitch;
        private final float widthFixed;
        private final float heightFixed;
        private final int edgeSamples;
        private final int states;
        private final float[] corners;
        private final int[] pointOffsets = new int[6];
        private final int[] edgeValues = new int[9];

        private Raster(
                byte[] result,
                byte[] texture,
                int stride,
                int pitch,
                int width,
                int height,
                int edgeSamples,
                int states,
                int level) {
            this.result = result;
            this.texture = texture;
            this.stride = stride;
            this.pitch = pitch;
            this.width = width;
            this.height = height;
            this.widthFixed = width * 256f;
            this.heightFixed = height * 256f;
            this.edgeSamples = edgeSamples;
            this.states = states;
            corners = new float[(level + 1) * 9];
        }

        private float sample(float u, float v) {
            u = Math.abs(u - 0.5f) > 0.5f ? u - (float) Math.floor(u) : u;
            v = Math.abs(v - 0.5f) > 0.5f ? v - (float) Math.floor(v) : v;
            int uf = Math.max(0, (int) (u * widthFixed - 127.5f));
            int vf = Math.max(0, (int) (v * heightFixed - 127.5f));
            int x = uf >> 8;
            int y = vf >> 8;
            if (x >= width || y >= height) {
                return 0f;
            }
            int rx = uf & 255;
            int ry = vf & 255;
            int offset = y * pitch + x * stride;
            int dx = x + 1 < width ? stride : 0;
            int dy = y + 1 < height ? pitch : 0;
            int a00 = texture[offset] & 255;
            int a10 = texture[offset + dx] & 255;
            int a01 = texture[offset + dy] & 255;
            int a11 = texture[offset + dx + dy] & 255;
            int ax0 = a00 * 256 + (a10 - a00) * rx;
            int ax1 = a01 * 256 + (a11 - a01) * rx;
            return (ax0 * 256 + (ax1 - ax0) * ry) * (1f / (255f * 65536f));
        }

        private void storeSample(int offset, float u, float v) {
            corners[offset] = u;
            corners[offset + 1] = v;
            corners[offset + 2] = sample(u, v);
        }

        private int sampleEdge(int a, int b) {
            float step = 1f / (edgeSamples + 1);
            float u = corners[a];
            float v = corners[a + 1];
            float du = (corners[b] - u) * step;
            float dv = (corners[b + 1] - v) * step;
            int mask = 0;
            int count = 0;
            for (int i = 0; i < edgeSamples; i++) {
                u += du;
                v += dv;
                if (sample(u, v) >= 0.5f) {
                    mask |= 1 << i;
                    count++;
                }
            }
            return mask | (count << 16);
        }

        private void rasterizeTriangle(int index, int a, int b, int c, int e0, int e1, int e2) {
            float u = (corners[a] + corners[b] + corners[c]) * (1f / 3f);
            float v = (corners[a + 1] + corners[b + 1] + corners[c + 1]) * (1f / 3f);
            float ac = sample(u, v);
            float a0 = corners[a + 2];
            float a1 = corners[b + 2];
            float a2 = corners[c + 2];
            float coverage = (a0 + a1 + a2) * 0.12f + ac * 0.64f;
            if (edgeSamples != 0) {
                float scale = 1f / edgeSamples;
                coverage =
                        ac * 0.22f
                                + ((e0 >>> 16) + (e1 >>> 16) + (e2 >>> 16)) * scale * 0.23f
                                + (a0 + a1 + a2) * 0.03f;
            }
            int covered = coverage >= 0.5f ? 1 : 0;
            if (states == 2) {
                result[index / 8] |= (byte) (covered << (index % 8));
                return;
            }

            boolean transparent = a0 < 0.5f && a1 < 0.5f && a2 < 0.5f && ac < 0.5f;
            boolean opaque = a0 > 0.5f && a1 > 0.5f && a2 > 0.5f && ac > 0.5f;
            int unknown = 2 + covered;
            int state = transparent ? 0 : opaque ? 1 : unknown;
            if (edgeSamples != 0 && (transparent || opaque)) {
                int expected = opaque ? (1 << edgeSamples) - 1 : 0;
                if ((e0 & 65535) != expected
                        || (e1 & 65535) != expected
                        || (e2 & 65535) != expected) {
                    state = unknown;
                }
            }
            result[index / 4] |= (byte) (state << ((index % 4) * 2));
        }

        private void subdivide(int index, int level, int a, int b, int c, int scratch) {
            if (level == 0) {
                rasterizeTriangle(
                        index, a, b, c, sampleEdge(a, b), sampleEdge(b, c), sampleEdge(c, a));
                return;
            }

            int ab = scratch;
            int bc = scratch + 3;
            int ca = scratch + 6;
            storeSample(ab, (corners[a] + corners[b]) / 2f, (corners[a + 1] + corners[b + 1]) / 2f);
            storeSample(bc, (corners[b] + corners[c]) / 2f, (corners[b + 1] + corners[c + 1]) / 2f);
            storeSample(ca, (corners[c] + corners[a]) / 2f, (corners[c + 1] + corners[a + 1]) / 2f);

            if (level == 1 && edgeSamples > 0) {
                pointOffsets[0] = a;
                pointOffsets[1] = ab;
                pointOffsets[2] = b;
                pointOffsets[3] = bc;
                pointOffsets[4] = c;
                pointOffsets[5] = ca;
                for (int i = 0; i < EDGES.length; i++) {
                    edgeValues[i] =
                            sampleEdge(pointOffsets[EDGES[i][0]], pointOffsets[EDGES[i][1]]);
                }
                for (int i = 0; i < TRIANGLES.length; i++) {
                    int[] tri = TRIANGLES[i];
                    rasterizeTriangle(
                            index * 4 + i,
                            pointOffsets[tri[0]],
                            pointOffsets[tri[1]],
                            pointOffsets[tri[2]],
                            edgeValues[tri[3]],
                            edgeValues[tri[4]],
                            edgeValues[tri[5]]);
                }
                return;
            }
            subdivide(index * 4, level - 1, a, ab, ca, scratch + 9);
            subdivide(index * 4 + 1, level - 1, ca, bc, ab, scratch + 9);
            subdivide(index * 4 + 2, level - 1, ab, b, bc, scratch + 9);
            subdivide(index * 4 + 3, level - 1, bc, ca, c, scratch + 9);
        }
    }

    /**
     * Samples an alpha texture to classify all microtriangles in one subdivided triangle.
     */
    public static void opacityMapRasterize(
            byte[] result,
            int level,
            int states,
            float[] uv0,
            float[] uv1,
            float[] uv2,
            byte[] texture,
            int stride,
            int pitch,
            int width,
            int height) {
        final int size = opacityMapEntrySize(level, states);
        validateTexture(width, height);
        require(
                stride >= 1 && stride <= 4 && pitch >= stride * width,
                "Invalid alpha texture layout");
        Checks.records(texture.length, height, (width - 1) * stride + 1, pitch);
        require(
                result.length >= size
                        && result != texture
                        && uv0.length >= 2
                        && uv1.length >= 2
                        && uv2.length >= 2,
                "Invalid opacity map buffers");
        Arrays.fill(result, 0, size, (byte) 0);
        float area =
                Math.abs(
                                (uv1[0] - uv0[0]) * (uv2[1] - uv0[1])
                                        - (uv2[0] - uv0[0]) * (uv1[1] - uv0[1]))
                        * 0.5f
                        * ((float) width * height);
        float edge = (float) Math.sqrt(area) / (1 << level);
        int edgeSamples = Math.min(7, Math.max(0, (int) (edge * 0.75f)));

        Raster raster =
                new Raster(
                        result, texture, stride, pitch, width, height, edgeSamples, states, level);
        raster.storeSample(0, uv0[0], uv0[1]);
        raster.storeSample(3, uv1[0], uv1[1]);
        raster.storeSample(6, uv2[0], uv2[1]);
        raster.subdivide(0, level, 0, 3, 6, 9);
    }

    private static int specialIndex(byte[] data, int offset, int level, int states, int size) {
        int first = data[offset] & (states == 2 ? 1 : 3);
        if (level == 0) {
            return -(first + 1);
        }
        if (level == 1 && states == 2) {
            return (data[offset] & 15) == (-first & 15) ? -(first + 1) : 0;
        }
        int expected = first * (states == 2 ? 255 : 85);
        for (int i = 0; i < size; i++) {
            if ((data[offset + i] & 255) != expected) {
                return 0;
            }
        }
        return -(first + 1);
    }

    private static int hashEntry(byte[] data, int offset, int size, int level) {
        int hash = level;
        if (size < 4) {
            hash ^= (data[offset] & 255) | ((data[offset + size - 1] & 255) << 8);
        } else {
            for (int i = offset; i < offset + size; i += 4) {
                int word =
                        (data[i] & 255)
                                | ((data[i + 1] & 255) << 8)
                                | ((data[i + 2] & 255) << 16)
                                | ((data[i + 3] & 255) << 24);
                hash = hashWord(hash, word);
            }
        }
        hash ^= hash >>> 13;
        hash *= MURMUR;
        return hash ^ (hash >>> 15);
    }

    /**
     * Deduplicates maps in place and replaces uniform maps with their negative special indices.
     */
    public static int opacityMapCompact(
            byte[] data,
            int dataSize,
            byte[] levels,
            int[] offsets,
            int mapCount,
            int[] mapIndices,
            int triangleCount,
            int states) {
        require(
                dataSize >= 0
                        && dataSize <= data.length
                        && mapCount >= 0
                        && mapCount <= offsets.length
                        && mapCount <= levels.length
                        && triangleCount >= 0
                        && triangleCount <= mapIndices.length
                        && (states == 2 || states == 4),
                "Invalid opacity map buffers");
        for (int i = 0; i < mapCount; i++) {
            int size = opacityMapEntrySize(levels[i], states);
            require(
                    offsets[i] >= 0 && offsets[i] <= dataSize - size,
                    "Opacity map outside data range");
        }
        for (int i = 0; i < triangleCount; i++) {
            require(mapIndices[i] < mapCount, "Opacity map index outside valid range");
        }

        byte[] old = Arrays.copyOf(data, dataSize);
        int[] table = new int[VertexRemap.hashBuckets(mapCount)];
        Arrays.fill(table, -1);
        int mask = table.length - 1;
        int[] remap = new int[mapCount];
        int count = 0;
        int output = 0;
        for (int i = 0; i < mapCount; i++) {
            int level = levels[i];
            int offset = offsets[i];
            int size = opacityMapEntrySize(level, states);
            int special = specialIndex(old, offset, level, states, size);
            if (special < 0) {
                remap[i] = special;
                continue;
            }

            int slot = hashEntry(old, offset, size, level) & mask;
            for (int probe = 1; table[slot] != -1; probe++) {
                int entry = table[slot];
                int other = offsets[entry];
                if (levels[entry] == level
                        && Arrays.equals(old, offset, offset + size, data, other, other + size)) {
                    break;
                }
                slot = (slot + probe) & mask;
            }
            if (table[slot] == -1) {
                require(output <= dataSize - size, "Opacity map destination too small");
                System.arraycopy(old, offset, data, output, size);
                levels[count] = (byte) level;
                offsets[count] = output;
                table[slot] = count++;
                output += size;
            }
            remap[i] = table[slot];
        }
        for (int i = 0; i < triangleCount; i++) {
            if (mapIndices[i] >= 0) {
                mapIndices[i] = remap[mapIndices[i]];
            }
        }
        return count;
    }
}
