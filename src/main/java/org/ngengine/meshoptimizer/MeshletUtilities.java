package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * Local meshlet indexing, meshlet optimization and bounding volumes.
 */
public final strictfp class MeshletUtilities {
    static final int MAX_VERTICES = 256;
    static final int MAX_TRIANGLES = 512;

    /**
     * Bounding sphere and conservative normal cone. Each result owns its coordinate arrays.
     * The cone axis and cutoff are also available as signed normalized bytes.
     */
    public static final class Bounds {
        public final float[] center = new float[3];
        public float radius;
        public final float[] coneApex = new float[3];
        public final float[] coneAxis = new float[3];
        public float coneCutoff;
        public final byte[] coneAxisS8 = new byte[3];
        public byte coneCutoffS8;

        private Bounds() {}
    }

    private MeshletUtilities() {}

    private static float sqrt(float value) {
        return (float) Math.sqrt(value);
    }

    private static void computeBoundingSphere(
            float[] result,
            float[] points,
            int count,
            int pointsStride,
            float[] radii,
            int radiiStride,
            int axisCount,
            int[] indices) {
        final float[][] axes = {
            // X, Y, Z
            {1, 0, 0},
            {0, 1, 0},
            {0, 0, 1},

            // XYZ, -XYZ, X-YZ, XY-Z; normalized to unit length
            {0.57735026f, 0.57735026f, 0.57735026f},
            {-0.57735026f, 0.57735026f, 0.57735026f},
            {0.57735026f, -0.57735026f, 0.57735026f},
            {0.57735026f, 0.57735026f, -0.57735026f},
        };

        assert count > 0;
        assert axisCount <= axes.length;

        int pointsStrideFloat = pointsStride / Float.BYTES;
        int radiiStrideFloat = radiiStride / Float.BYTES;

        // find extremum points along all axes; for each axis we get a pair of points with min/max
        // coordinates
        int[] pmin = new int[7];
        int[] pmax = new int[7];
        float[] tmin = new float[7];
        float[] tmax = new float[7];

        for (int axis = 0; axis < axisCount; ++axis) {
            pmin[axis] = 0;
            pmax[axis] = 0;
            tmin[axis] = Float.MAX_VALUE;
            tmax[axis] = -Float.MAX_VALUE;
        }

        for (int i = 0; i < count; ++i) {
            int v = indices != null ? indices[i] : i;
            int p = v * pointsStrideFloat;
            float r = (radii == null ? 0f : radii[v * radiiStrideFloat]);

            for (int axis = 0; axis < axisCount; ++axis) {
                float[] ax = axes[axis];

                float tp = ax[0] * points[p + 0] + ax[1] * points[p + 1] + ax[2] * points[p + 2];
                float tpmin = tp - r;
                float tpmax = tp + r;

                pmin[axis] = (tpmin < tmin[axis]) ? v : pmin[axis];
                pmax[axis] = (tpmax > tmax[axis]) ? v : pmax[axis];
                tmin[axis] = (tpmin < tmin[axis]) ? tpmin : tmin[axis];
                tmax[axis] = (tpmax > tmax[axis]) ? tpmax : tmax[axis];
            }
        }

        // find the pair of points with largest distance
        int paxis = 0;
        float paxisdr = 0;

        for (int axis = 0; axis < axisCount; ++axis) {
            int p1 = pmin[axis] * pointsStrideFloat;
            int p2 = pmax[axis] * pointsStrideFloat;
            float r1 = (radii == null ? 0f : radii[pmin[axis] * radiiStrideFloat]);
            float r2 = (radii == null ? 0f : radii[pmax[axis] * radiiStrideFloat]);

            float d2 =
                    (points[p2 + 0] - points[p1 + 0]) * (points[p2 + 0] - points[p1 + 0])
                            + (points[p2 + 1] - points[p1 + 1]) * (points[p2 + 1] - points[p1 + 1])
                            + (points[p2 + 2] - points[p1 + 2]) * (points[p2 + 2] - points[p1 + 2]);
            float dr = sqrt(d2) + r1 + r2;

            if (dr > paxisdr) {
                paxisdr = dr;
                paxis = axis;
            }
        }

        // use the longest segment as the initial sphere diameter
        int p1 = pmin[paxis] * pointsStrideFloat;
        int p2 = pmax[paxis] * pointsStrideFloat;
        float r1 = (radii == null ? 0f : radii[pmin[paxis] * radiiStrideFloat]);
        float r2 = (radii == null ? 0f : radii[pmax[paxis] * radiiStrideFloat]);

        float paxisd =
                sqrt(
                        (points[p2 + 0] - points[p1 + 0]) * (points[p2 + 0] - points[p1 + 0])
                                + (points[p2 + 1] - points[p1 + 1])
                                        * (points[p2 + 1] - points[p1 + 1])
                                + (points[p2 + 2] - points[p1 + 2])
                                        * (points[p2 + 2] - points[p1 + 2]));
        float paxisk = paxisd > 0 ? (paxisd + r2 - r1) / (2 * paxisd) : 0.0f;

        float[] center = {
            points[p1 + 0] + (points[p2 + 0] - points[p1 + 0]) * paxisk,
            points[p1 + 1] + (points[p2 + 1] - points[p1 + 1]) * paxisk,
            points[p1 + 2] + (points[p2 + 2] - points[p1 + 2]) * paxisk
        };
        float radius = paxisdr / 2;

        // iteratively adjust the sphere up until all points fit
        for (int i = 0; i < count; ++i) {
            int v = indices != null ? indices[i] : i;
            int p = v * pointsStrideFloat;
            float r = (radii == null ? 0f : radii[v * radiiStrideFloat]);

            float d2 =
                    (points[p + 0] - center[0]) * (points[p + 0] - center[0])
                            + (points[p + 1] - center[1]) * (points[p + 1] - center[1])
                            + (points[p + 2] - center[2]) * (points[p + 2] - center[2]);
            float d = sqrt(d2);

            if (d + r > radius) {
                float k = d > 0 ? (d + r - radius) / (2 * d) : 0.0f;

                center[0] += k * (points[p + 0] - center[0]);
                center[1] += k * (points[p + 1] - center[1]);
                center[2] += k * (points[p + 2] - center[2]);
                radius = (radius + d + r) / 2;
            }
        }

        result[0] = center[0];
        result[1] = center[1];
        result[2] = center[2];
        result[3] = radius;
    }

    private static Bounds computeClusterBounds(
            int[] indices,
            int indexCount,
            int[] corners,
            int cornerCount,
            float[] vertexPositions,
            int vertexPositionsStride) {
        int vertexStrideFloat = vertexPositionsStride / Float.BYTES;

        // compute triangle normals (.w completes plane equation)
        float[] normals = new float[indexCount / 3 * 4];
        int triangles = 0;

        for (int i = 0; i < indexCount; i += 3) {
            int a = indices[i + 0];
            int b = indices[i + 1];
            int c = indices[i + 2];

            int p0 = vertexStrideFloat * a;
            int p1 = vertexStrideFloat * b;
            int p2 = vertexStrideFloat * c;

            float[] p10 = {
                vertexPositions[p1 + 0] - vertexPositions[p0 + 0],
                vertexPositions[p1 + 1] - vertexPositions[p0 + 1],
                vertexPositions[p1 + 2] - vertexPositions[p0 + 2]
            };
            float[] p20 = {
                vertexPositions[p2 + 0] - vertexPositions[p0 + 0],
                vertexPositions[p2 + 1] - vertexPositions[p0 + 1],
                vertexPositions[p2 + 2] - vertexPositions[p0 + 2]
            };

            float normalx = p10[1] * p20[2] - p10[2] * p20[1];
            float normaly = p10[2] * p20[0] - p10[0] * p20[2];
            float normalz = p10[0] * p20[1] - p10[1] * p20[0];

            float area = sqrt(normalx * normalx + normaly * normaly + normalz * normalz);

            // no need to include degenerate triangles - they will be invisible anyway
            if (area == 0.0f) {
                continue;
            }

            normalx /= area;
            normaly /= area;
            normalz /= area;

            // record triangle normals; normal and corner 0 define a plane equation
            normals[triangles * 4 + 0] = normalx;
            normals[triangles * 4 + 1] = normaly;
            normals[triangles * 4 + 2] = normalz;
            normals[triangles * 4 + 3] =
                    -(normalx * vertexPositions[p0 + 0]
                            + normaly * vertexPositions[p0 + 1]
                            + normalz * vertexPositions[p0 + 2]);
            triangles++;
        }

        Bounds bounds = new Bounds();

        // degenerate cluster, no valid triangles => trivial reject (cone data is 0)
        if (triangles == 0) {
            return bounds;
        }

        // compute cluster bounding sphere; we'll use the center to determine normal cone apex as
        // well
        float[] psphere = new float[4];
        computeBoundingSphere(
                psphere, vertexPositions, cornerCount, vertexPositionsStride, null, 0, 7, corners);

        final float[] center = {psphere[0], psphere[1], psphere[2]};

        // treating triangle normals as points, find the bounding sphere - the sphere center
        // determines the optimal cone axis
        float[] nsphere = new float[4];
        computeBoundingSphere(nsphere, normals, triangles, Float.BYTES * 4, null, 0, 3, null);

        float[] axis = {nsphere[0], nsphere[1], nsphere[2]};
        float axislength = sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
        float invaxislength = axislength == 0.0f ? 0.0f : 1.0f / axislength;

        axis[0] *= invaxislength;
        axis[1] *= invaxislength;
        axis[2] *= invaxislength;

        // compute a tight cone around all normals, mindp = cos(angle/2)
        float mindp = 1.0f;

        for (int i = 0; i < triangles; ++i) {
            float dp =
                    normals[i * 4 + 0] * axis[0]
                            + normals[i * 4 + 1] * axis[1]
                            + normals[i * 4 + 2] * axis[2];

            mindp = (dp < mindp) ? dp : mindp;
        }

        // fill bounding sphere info; note that below we can return bounds without cone information
        // for degenerate cones
        bounds.center[0] = center[0];
        bounds.center[1] = center[1];
        bounds.center[2] = center[2];
        bounds.radius = psphere[3];

        // degenerate cluster, normal cone is larger than a hemisphere => trivial accept
        // note that if mindp is positive but close to 0, the triangle intersection code below gets
        // less stable
        // we arbitrarily decide that if a normal cone is ~168 degrees wide or more, the cone isn't
        // useful
        if (mindp <= 0.1f) {
            bounds.coneCutoff = 1;
            bounds.coneCutoffS8 = 127;
            return bounds;
        }

        float maxt = 0;

        // we need to find the point on center-t*axis ray that lies in negative half-space of all
        // triangles
        for (int i = 0; i < triangles; ++i) {
            // dot(center-t*axis-corner, trinormal) = 0
            // dot(center-corner, trinormal) - t * dot(axis, trinormal) = 0
            float dc =
                    center[0] * normals[i * 4 + 0]
                            + center[1] * normals[i * 4 + 1]
                            + center[2] * normals[i * 4 + 2]
                            + normals[i * 4 + 3];
            float dn =
                    axis[0] * normals[i * 4 + 0]
                            + axis[1] * normals[i * 4 + 1]
                            + axis[2] * normals[i * 4 + 2];

            // dn should be larger than mindp cutoff above
            assert dn > 0.0f;
            float t = dc / dn;

            maxt = (t > maxt) ? t : maxt;
        }

        // cone apex should be in the negative half-space of all cluster triangles by construction
        bounds.coneApex[0] = center[0] - axis[0] * maxt;
        bounds.coneApex[1] = center[1] - axis[1] * maxt;
        bounds.coneApex[2] = center[2] - axis[2] * maxt;

        // note: this axis is the axis of the normal cone, but our test for perspective camera
        // effectively negates the axis
        bounds.coneAxis[0] = axis[0];
        bounds.coneAxis[1] = axis[1];
        bounds.coneAxis[2] = axis[2];

        // cos(a) for normal cone is mindp; we need to add 90 degrees on both sides and invert the
        // cone
        // which gives us -cos(a+90) = -(-sin(a)) = sin(a) = sqrt(1 - cos^2(a))
        bounds.coneCutoff = sqrt(1 - mindp * mindp);

        // quantize axis & cutoff to 8-bit SNORM format
        bounds.coneAxisS8[0] = (byte) Quantization.quantizeSnorm(bounds.coneAxis[0], 8);
        bounds.coneAxisS8[1] = (byte) Quantization.quantizeSnorm(bounds.coneAxis[1], 8);
        bounds.coneAxisS8[2] = (byte) Quantization.quantizeSnorm(bounds.coneAxis[2], 8);

        // for the 8-bit test to be conservative, we need to adjust the cutoff by measuring the max.
        // error
        float coneAxisS8E0 = Math.abs(bounds.coneAxisS8[0] / 127.0f - bounds.coneAxis[0]);
        float coneAxisS8E1 = Math.abs(bounds.coneAxisS8[1] / 127.0f - bounds.coneAxis[1]);
        float coneAxisS8E2 = Math.abs(bounds.coneAxisS8[2] / 127.0f - bounds.coneAxis[2]);

        // note that we need to round this up instead of rounding to nearest, hence +1
        int coneCutoffS8 =
                (int) (127 * (bounds.coneCutoff + coneAxisS8E0 + coneAxisS8E1 + coneAxisS8E2) + 1);

        bounds.coneCutoffS8 = (coneCutoffS8 > 127) ? 127 : (byte) coneCutoffS8;

        return bounds;
    }

    /**
     * Computes the culling sphere and normal cone of a triangle cluster.
     */
    public static Bounds computeClusterBounds(
            int[] indices,
            int indexCount,
            float[] vertexPositions,
            int vertexCount,
            int vertexPositionsStride) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        Checks.positions(vertexPositions, vertexCount, vertexPositionsStride);
        require(indexCount / 3 <= MAX_TRIANGLES, "Cluster contains too many triangles");

        int[] cache = new int[512];
        Arrays.fill(cache, -1);

        int[] corners = new int[indexCount + 1]; // +1 for branchless slot
        int cornerCount = 0;

        for (int i = 0; i < indexCount; ++i) {
            int v = indices[i];
            assert v < vertexCount;

            int key = v & (cache.length - 1);
            int c = cache[key];

            // branchless append if vertex isn't in cache
            corners[cornerCount] = v;
            cornerCount += c != v ? 1 : 0;
            cache[key] = v;
        }

        return computeClusterBounds(
                indices, indexCount, corners, cornerCount, vertexPositions, vertexPositionsStride);
    }

    /**
     * Computes culling bounds from a meshlet vertex slice and local triangles.
     */
    public static Bounds computeMeshletBounds(
            int[] meshletVertices,
            byte[] meshletTriangles,
            int triangleCount,
            float[] vertexPositions,
            int vertexCount,
            int vertexPositionsStride) {
        Checks.positions(vertexPositions, vertexCount, vertexPositionsStride);
        require(
                triangleCount >= 0
                        && triangleCount <= MAX_TRIANGLES
                        && meshletTriangles.length >= triangleCount * 3,
                "Invalid meshlet triangle data");

        int[] indices = new int[triangleCount * 3];
        int cornerCount = 0;

        for (int i = 0; i < triangleCount * 3; ++i) {
            int t = meshletTriangles[i] & 255;
            require(t < meshletVertices.length, "Meshlet local index outside vertex slice");
            int index = meshletVertices[t];
            require(index >= 0 && index < vertexCount, "Meshlet vertex outside mesh");

            indices[i] = index;

            // meshletVertices[] slice should only contain vertices used by triangle indices, which
            // is the case for any well formed meshlet
            cornerCount = t >= cornerCount ? t + 1 : cornerCount;
        }

        return computeClusterBounds(
                indices,
                triangleCount * 3,
                meshletVertices,
                cornerCount,
                vertexPositions,
                vertexPositionsStride);
    }

    /**
     * Computes a sphere enclosing points or spheres when radii are supplied.
     */
    public static Bounds computeSphereBounds(
            float[] positions, int count, int positionsStride, float[] radii, int radiiStride) {
        Checks.positions(positions, count, positionsStride);
        if (radii != null) {
            require(
                    radiiStride >= 4 && radiiStride <= 256 && radiiStride % 4 == 0,
                    "Invalid radius stride");
            Checks.records(radii.length, count, 1, radiiStride / 4);
        }

        Bounds bounds = new Bounds();

        if (count == 0) {
            return bounds;
        }

        float[] psphere = new float[4];
        computeBoundingSphere(
                psphere, positions, count, positionsStride, radii, radiiStride, 7, null);

        bounds.center[0] = psphere[0];
        bounds.center[1] = psphere[1];
        bounds.center[2] = psphere[2];
        bounds.radius = psphere[3];

        return bounds;
    }

    /**
     * Reorders triangles and local vertices using the selected optimization level.
     */
    public static void optimizeMeshletLevel(
            int[] meshletVertices,
            int vertexCount,
            byte[] meshletTriangles,
            int triangleCount,
            int level) {
        require(
                triangleCount >= 0
                        && triangleCount <= MAX_TRIANGLES
                        && vertexCount >= 0
                        && vertexCount <= MAX_VERTICES
                        && meshletVertices.length >= vertexCount
                        && meshletTriangles.length >= triangleCount * 3,
                "Invalid meshlet buffers");
        require(level >= 0 && level <= 9, "Invalid meshlet optimization level");

        byte[] indices = meshletTriangles;
        final int[] vertices = meshletVertices;

        // cache tracks vertex timestamps (corresponding to triangle index! all 3 vertices are added
        // at the same time and never removed)
        byte[] cache = new byte[vertexCount];

        // note that we start from a value that means all vertices aren't in cache
        int cacheLast = 128;
        final int cacheCutoff = 3; // 3 triangles = ~5..9 vertices depending on reuse

        // vertex valence is used to prioritize triangles for level>0
        // note: we use 8-bit counters for performance; for outlier vertices the valence is
        // incorrect but that just affects the heuristic
        byte[] valence = new byte[vertexCount];

        for (int i = 0; i < triangleCount; ++i) {
            int a = indices[i * 3 + 0] & 255;
            int b = indices[i * 3 + 1] & 255;
            int c = indices[i * 3 + 2] & 255;
            require(
                    a < vertexCount && b < vertexCount && c < vertexCount,
                    "Meshlet local index outside vertex slice");

            valence[a]++;
            valence[b]++;
            valence[c]++;
        }

        for (int i = 0; i < triangleCount; ++i) {
            int next = -1;
            int nextScore = -1;
            int edges = 0;

            for (int j = i; j < triangleCount; ++j) {
                int a = indices[j * 3 + 0] & 255;
                int b = indices[j * 3 + 1] & 255;
                int c = indices[j * 3 + 2] & 255;
                assert a < vertexCount && b < vertexCount && c < vertexCount;

                // compute cache distance using unsigned 8-bit subtraction, so cache timestamp
                // overflow is handled gracefully
                int ad = (cacheLast - cache[a]) & 255;
                int bd = (cacheLast - cache[b]) & 255;
                int cd = (cacheLast - cache[c]) & 255;

                int match =
                        (ad < cacheCutoff ? 1 : 0)
                                + (bd < cacheCutoff ? 1 : 0)
                                + (cd < cacheCutoff ? 1 : 0);

                if (level != 0) {
                    // prefer low minimum valence
                    int vmin =
                            Math.min(
                                    Math.min(valence[a] & 255, valence[b] & 255), valence[c] & 255);

                    // prefer vertices with smaller cache distance and valence to improve traversal
                    // locality
                    int score = match * 1024 + (1023 - ad - bd - cd);
                    score = score * 256 + (255 - vmin);

                    next = (score > nextScore) ? j : next;
                    nextScore = (score > nextScore) ? score : nextScore;

                    // terminate after finding enough edge matches
                    if (match >= 2 && ++edges >= level) {
                        break;
                    }
                } else {
                    int score = match;

                    next = (score > nextScore) ? j : next;
                    nextScore = (score > nextScore) ? score : nextScore;

                    // settle for a first edge match, which makes the function ~linear in practice
                    if (match >= 2) {
                        break;
                    }
                }
            }

            assert next >= 0;

            int a = indices[next * 3 + 0] & 255;
            int b = indices[next * 3 + 1] & 255;
            final int c = indices[next * 3 + 2] & 255;

            // shift triangles before the next one forward so that we always keep an ordered
            // partition
            // note: this could have swapped triangles [i] and [next] but that distorts the order
            // and may skew the output sequence
            System.arraycopy(indices, i * 3, indices, (i + 1) * 3, (next - i) * 3);

            indices[i * 3 + 0] = (byte) a;
            indices[i * 3 + 1] = (byte) b;
            indices[i * 3 + 2] = (byte) c;

            // cache timestamp is the same between all vertices of each triangle to reduce overflow
            cacheLast++;
            cache[a] = (byte) cacheLast;
            cache[b] = (byte) cacheLast;
            cache[c] = (byte) cacheLast;

            // update vertex valences for scoring heuristic
            valence[a]--;
            valence[b]--;
            valence[c]--;
        }

        // rotate triangles to maximize compressibility; only done at level >= 1 for compatibility
        if (level >= 1) {
            Arrays.fill(cache, (byte) 0);

            for (int i = 0; i < triangleCount; ++i) {
                int a = indices[i * 3 + 0] & 255;
                int b = indices[i * 3 + 1] & 255;
                int c = indices[i * 3 + 2] & 255;

                // if only the middle vertex has been used, rotate triangle to ensure new vertices
                // are always sequential
                if (cache[a] == 0 && cache[b] != 0 && cache[c] == 0) {
                    // abc -> bca
                    int t = a;
                    a = b;
                    b = c;
                    c = t;
                } else if (cache[a] == 0 && cache[b] == 0 && cache[c] == 0) {
                    // out of three edges, the edge ab can not be reused by subsequent triangles in
                    // some encodings
                    // if subsequent triangles don't share edges ca or bc, we can rotate the
                    // triangle to fix this
                    boolean needAB = false;
                    boolean needBC = false;
                    boolean needCA = false;

                    for (int j = i + 1; j < triangleCount && j <= i + cacheCutoff; ++j) {
                        int oa = indices[j * 3 + 0] & 255;
                        int ob = indices[j * 3 + 1] & 255;
                        int oc = indices[j * 3 + 2] & 255;

                        // note: edge comparisons are reversed as reused edges are flipped
                        needAB |=
                                (oa == b && ob == a)
                                        || (ob == b && oc == a)
                                        || (oc == b && oa == a);
                        needBC |=
                                (oa == c && ob == b)
                                        || (ob == c && oc == b)
                                        || (oc == c && oa == b);
                        needCA |=
                                (oa == a && ob == c)
                                        || (ob == a && oc == c)
                                        || (oc == a && oa == c);
                    }

                    if (needAB && !needBC) {
                        // abc -> bca
                        int t = a;
                        a = b;
                        b = c;
                        c = t;
                    } else if (needAB && !needCA) {
                        // abc -> cab
                        int t = c;
                        c = b;
                        b = a;
                        a = t;
                    } else if (!needAB && needBC && !needCA) {
                        // abc -> cab: put bc at most recent FIFO position
                        int t = c;
                        c = b;
                        b = a;
                        a = t;
                    }
                }

                indices[i * 3] = (byte) a;
                indices[i * 3 + 1] = (byte) b;
                indices[i * 3 + 2] = (byte) c;

                cache[a] = 1;
                cache[b] = 1;
                cache[c] = 1;
            }
        }

        // reorder meshlet vertices for access locality assuming index buffer is scanned
        // sequentially
        int[] order = new int[vertexCount];

        short[] remap = new short[vertexCount];
        Arrays.fill(remap, (short) -1);

        int vertexOffset = 0;

        for (int i = 0; i < triangleCount * 3; ++i) {
            int index = indices[i] & 255;
            short r = remap[index];

            if (r < 0) {
                r = (short) vertexOffset;
                remap[index] = r;
                order[vertexOffset] = vertices[index];
                vertexOffset++;
            }

            indices[i] = (byte) r;
        }

        assert vertexOffset <= vertexCount;
        System.arraycopy(order, 0, vertices, 0, vertexOffset);
    }

    /**
     * Reorders triangles and local vertices using the compatibility optimization level.
     */
    public static void optimizeMeshlet(
            int[] meshletVertices, byte[] meshletTriangles, int triangleCount, int vertexCount) {
        optimizeMeshletLevel(meshletVertices, vertexCount, meshletTriangles, triangleCount, 0);
    }

    /**
     * Converts a triangle list into local 8-bit indices and returns its vertex count.
     */
    public static int extractMeshletIndices(
            int[] vertices, byte[] triangles, int[] indices, int indexCount) {
        Checks.triangles(indexCount);
        require(
                indexCount / 3 <= MAX_TRIANGLES
                        && indexCount <= indices.length
                        && indexCount <= triangles.length
                        && vertices != indices,
                "Invalid meshlet buffers");

        int unique = 0;

        // direct mapped cache for fast lookups based on low index bits; inspired by vkLodClusters
        // from NVIDIA
        short[] cache = new short[1024];
        Arrays.fill(cache, (short) -1);

        for (int i = 0; i < indexCount; ++i) {
            int v = indices[i];
            int key = v & (cache.length - 1);
            short c = cache[key];

            // fast path: vertex has been seen before
            if (c >= 0 && vertices[c] == v) {
                triangles[i] = (byte) c;
                continue;
            }

            // fast path: vertex has never been seen before
            if (c < 0) {
                require(
                        unique < MAX_VERTICES && unique < vertices.length,
                        "Meshlet vertex capacity exceeded");
                cache[key] = (short) unique;
                triangles[i] = (byte) unique;
                vertices[unique++] = v;
                continue;
            }

            // slow path: collision with a different vertex, so we need to look through all vertices
            int pos = -1;
            for (int j = 0; j < unique; ++j) {
                if (vertices[j] == v) {
                    pos = j;
                    break;
                }
            }

            if (pos < 0) {
                require(
                        unique < MAX_VERTICES && unique < vertices.length,
                        "Meshlet vertex capacity exceeded");
                pos = unique;
                vertices[unique++] = v;
            }

            cache[key] = (short) pos;
            triangles[i] = (byte) pos;
        }

        assert unique <= MAX_VERTICES;
        return unique;
    }
}
