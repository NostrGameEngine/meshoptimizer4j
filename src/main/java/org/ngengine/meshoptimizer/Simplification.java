package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;
import java.util.BitSet;

/** Topology-aware quadric edge collapse and connected-component simplification. */
public final strictfp class Simplification {
    /** Preserves topological borders. */
    public static final int LOCK_BORDER = 1;

    /** Operates on the indexed subset. */
    public static final int SPARSE = 1 << 1;

    /** Uses absolute error units. */
    public static final int ERROR_ABSOLUTE = 1 << 2;

    /** Prunes disconnected components. */
    public static final int PRUNE = 1 << 3;

    /** Promotes even triangle sizes and shapes. */
    public static final int REGULARIZE = 1 << 4;

    /** Allows collapses at unprotected attribute discontinuities. */
    public static final int PERMISSIVE = 1 << 5;

    /** Promotes even triangle sizes with a smaller regularization weight. */
    public static final int REGULARIZE_LIGHT = 1 << 6;

    /** Preserves folds between opposite-facing triangles. */
    public static final int PRESERVE_FOLDS = 1 << 7;

    /** Clamps attribute error. */
    public static final int ERROR_CLAMPED = 1 << 8;

    /** Prevents a vertex from moving. */
    public static final int VERTEX_LOCK = 1;

    /** Protects a discontinuity when using permissive mode. */
    public static final int VERTEX_PROTECT = 1 << 1;

    /** Increases the chance that the vertex is preserved. */
    public static final int VERTEX_PRIORITY = 1 << 2;

    private static final int UPDATE_POSITIONS = 1 << 29;

    private static final int MANIFOLD = 0;
    private static final int BORDER = 1;
    private static final int SEAM = 2;
    private static final int COMPLEX = 3;
    private static final int FRINGE = 4;
    private static final int LOCKED = 5;
    private static final int[] NEXT = {1, 2, 0, 1};
    private static final int MAX_ATTRIBUTES = 32;

    private static final boolean[][] CAN_COLLAPSE = {
        {true, true, true, true, true, true},
        {false, true, false, false, true, true},
        {false, false, true, false, false, true},
        {false, false, false, true, true, true},
        {false, false, false, false, true, false},
        {false, false, false, false, false, false}
    };
    private static final boolean[][] HAS_OPPOSITE = {
        {true, true, true, true, true, true},
        {true, false, true, false, false, false},
        {true, true, true, false, false, true},
        {true, false, false, false, false, false},
        {true, false, false, false, false, false},
        {true, false, true, false, false, false}
    };

    private Simplification() {}

    private static float sqrt(float value) {
        return (float) Math.sqrt(value);
    }

    private static final class ErrorState {
        float result;
        float vertex;
        float nextComponent;
    }

    private static final class EdgeAdjacency {
        final int[] offsets;
        final int[] next;
        final int[] previous;

        EdgeAdjacency(int indexCount, int vertexCount) {
            offsets = new int[vertexCount + 1];
            next = new int[indexCount];
            previous = new int[indexCount];
        }

        void update(int[] indices, int indexCount, int vertexCount, int[] remap) {
            Arrays.fill(offsets, 0);
            for (int i = 0; i < indexCount; i++) {
                int vertex = remap == null ? indices[i] : remap[indices[i]];
                offsets[vertex + 1]++;
            }
            int offset = 0;
            for (int i = 1; i <= vertexCount; i++) {
                int count = offsets[i];
                offsets[i] = offset;
                offset += count;
            }
            for (int i = 0; i < indexCount; i += 3) {
                int a = indices[i], b = indices[i + 1], c = indices[i + 2];
                if (remap != null) {
                    a = remap[a];
                    b = remap[b];
                    c = remap[c];
                }
                int ai = offsets[a + 1]++;
                int bi = offsets[b + 1]++;
                int ci = offsets[c + 1]++;
                next[ai] = b;
                previous[ai] = c;
                next[bi] = c;
                previous[bi] = a;
                next[ci] = a;
                previous[ci] = b;
            }
        }
    }

    private static void buildPositionRemap(
            int[] remap,
            int[] wedge,
            float[] positions,
            int vertexCount,
            int stride,
            int[] sparseRemap) {
        if (sparseRemap != null) {
            float[] subset = new float[Math.multiplyExact(vertexCount, 3)];
            for (int i = 0; i < vertexCount; i++) {
                System.arraycopy(positions, sparseRemap[i] * (stride / 4), subset, i * 3, 3);
            }
            VertexRemap.generatePositionRemap(remap, subset, vertexCount, 12);
        } else {
            VertexRemap.generatePositionRemap(remap, positions, vertexCount, stride);
        }
        if (wedge != null) {
            for (int i = 0; i < vertexCount; i++) {
                wedge[i] = i;
            }
            for (int i = 0; i < vertexCount; i++) {
                int root = remap[i];
                if (root != i) {
                    wedge[i] = wedge[root];
                    wedge[root] = i;
                }
            }
        }
    }

    private static int[] buildSparseRemap(int[] indices, int indexCount) {
        BitSet visited = new BitSet();
        for (int i = 0; i < indexCount; i++) {
            visited.set(indices[i]);
        }
        int[] remap = new int[visited.cardinality()];
        int[] table = new int[VertexRemap.hashBuckets(remap.length)];
        Arrays.fill(table, -1);
        int mask = table.length - 1;
        int offset = 0;
        for (int i = 0; i < indexCount; i++) {
            int index = indices[i];
            int bucket = index * 0x5bd1e995 & mask;
            for (int probe = 1; table[bucket] != -1 && remap[table[bucket]] != index; probe++) {
                bucket = (bucket + probe) & mask;
            }
            if (table[bucket] == -1) {
                remap[offset] = index;
                table[bucket] = offset++;
            }
            indices[i] = table[bucket];
        }
        return remap;
    }

    private static Quadric[] createQuadrics(int size) {
        Quadric[] result = new Quadric[size];
        for (int i = 0; i < size; i++) {
            result[i] = new Quadric();
        }
        return result;
    }

    private static QuadricGrad[] createGradients(int size) {
        QuadricGrad[] result = new QuadricGrad[size];
        for (int i = 0; i < size; i++) {
            result[i] = new QuadricGrad();
        }
        return result;
    }

    private static Collapse[] createCollapses(int size) {
        Collapse[] result = new Collapse[size];
        for (int i = 0; i < size; i++) {
            result[i] = new Collapse();
        }
        return result;
    }

    private static boolean hasEdge(EdgeAdjacency adjacency, int a, int b) {
        int count = adjacency.offsets[a + 1] - adjacency.offsets[a];
        int edgeOffset = adjacency.offsets[a];

        for (int i = 0; i < count; ++i) if (adjacency.next[edgeOffset + i] == b) return true;

        return false;
    }

    private static boolean hasEdge(
            EdgeAdjacency adjacency, int a, int b, int[] remap, int[] wedge) {
        int v = a;

        do {
            int count = adjacency.offsets[v + 1] - adjacency.offsets[v];
            int edgeOffset = adjacency.offsets[v];

            for (int i = 0; i < count; ++i)
                if (remap[adjacency.next[edgeOffset + i]] == remap[b]) return true;

            v = wedge[v];
        } while (v != a);

        return false;
    }

    private static void classifyVertices(
            int[] result,
            int[] loop,
            int[] loopback,
            int vertexCount,
            EdgeAdjacency adjacency,
            int[] remap,
            int[] wedge,
            byte[] vertexLock,
            int[] sparseRemap,
            int options) {
        Arrays.fill(loop, -1);
        Arrays.fill(loopback, -1);

        // incoming & outgoing open edges: -1 if no open edges, i if there are more than 1
        // note that this is the same data as required in loop[] arrays; loop[] data is only used
        // for border/seam by default
        // in permissive mode we also use it to guide complex-complex collapses, so we fill it for
        // all vertices
        int[] openinc = loopback;
        int[] openout = loop;

        for (int i = 0; i < vertexCount; ++i) {
            int vertex = (i);

            int count = adjacency.offsets[vertex + 1] - adjacency.offsets[vertex];
            int edgeOffset = adjacency.offsets[vertex];

            for (int j = 0; j < count; ++j) {
                int target = adjacency.next[edgeOffset + j];

                if (target == vertex) {
                    // degenerate triangles have two distinct edges instead of three, and the self
                    // edge
                    // is bi-directional by definition; this can break border/seam classification by
                    // "closing"
                    // the open edge from another triangle and falsely marking the vertex as
                    // manifold
                    // instead we mark the vertex as having >1 open edges which turns it into
                    // locked/complex
                    openinc[vertex] = openout[vertex] = vertex;
                } else if (!hasEdge(adjacency, target, vertex)) {
                    openinc[target] = (openinc[target] == -1) ? vertex : target;
                    openout[vertex] = (openout[vertex] == -1) ? target : vertex;
                }
            }
        }

        for (int i = 0; i < vertexCount; ++i) {
            if (remap[i] == i) {
                if (wedge[i] == i) {
                    // no attribute seam, need to check if it's manifold
                    int openi = openinc[i], openo = openout[i];

                    // note: we classify any vertices with no open edges as manifold
                    // this is technically incorrect - if 4 triangles share an edge, we'll classify
                    // vertices as manifold
                    // it's unclear if this is a problem in practice
                    if (openi == -1 && openo == -1) {
                        result[i] = MANIFOLD;
                    } else if (openi != -1
                            && openo != -1
                            && remap[openi] == remap[openo]
                            && openi != i) {
                        // classify half-seams as seams (the branch below would mis-classify them as
                        // borders)
                        // half-seam is a single vertex that connects to both vertices of a
                        // potential seam
                        // treating these as seams allows collapsing the "full" seam vertex onto
                        // them
                        result[i] = SEAM;
                    } else if (openi != i && openo != i) {
                        result[i] = BORDER;
                    } else {
                        result[i] = LOCKED;
                    }
                } else if (wedge[wedge[i]] == i) {
                    // attribute seam; need to distinguish between Seam and Locked
                    int w = wedge[i];
                    int openiv = openinc[i], openov = openout[i];
                    int openiw = openinc[w], openow = openout[w];

                    // seam should have one open half-edge for each vertex, and the edges need to
                    // "connect" - point to the same vertex post-remap
                    if (openiv != -1
                            && openiv != i
                            && openov != -1
                            && openov != i
                            && openiw != -1
                            && openiw != w
                            && openow != -1
                            && openow != w
                            && remap[openiv] == remap[openow]
                            && remap[openov] == remap[openiw]
                            && remap[openiv] != remap[openov]) {
                        result[i] = SEAM;
                    } else {
                        // mismatched seam endpoints or disconnected seam; we don't have
                        // classification available
                        result[i] = LOCKED;
                    }
                } else {
                    // more than one vertex maps to this one; we don't have classification available
                    result[i] = LOCKED;
                }
            } else {
                assert remap[i] < i;

                result[i] = result[remap[i]];
            }
        }

        if ((options & PERMISSIVE) != 0)
            for (int i = 0; i < vertexCount; ++i)
                if (result[i] == SEAM || result[i] == LOCKED) {
                    if (remap[i] != i) {
                        // only process primary vertices; wedges will be updated to match the
                        // primary vertex
                        result[i] = result[remap[i]];
                        continue;
                    }

                    int v = (i);

                    // vertexLock may protect any wedge, not just the primary vertex, so we switch
                    // to complex only if no wedges are protected
                    boolean protect = false;
                    do {
                        int rv = sparseRemap != null ? sparseRemap[v] : v;
                        protect |= vertexLock != null && (vertexLock[rv] & VERTEX_PROTECT) != 0;
                        v = wedge[v];
                    } while (v != i);

                    // check if any adjoining edge doesn't have an opposite edge (indicating vertex
                    // is on the border)
                    boolean border = false;
                    do {
                        int edgeOffset = adjacency.offsets[v];
                        int count = adjacency.offsets[v + 1] - adjacency.offsets[v];

                        for (int j = 0; j < count; ++j)
                            border |=
                                    !hasEdge(
                                            adjacency,
                                            adjacency.next[edgeOffset + j],
                                            v,
                                            remap,
                                            wedge);
                        v = wedge[v];
                    } while (v != i);

                    // border vertices with attribute discontinuities can only collapse along the
                    // border, so they need a separate tagging
                    result[i] = protect ? result[i] : (border ? FRINGE : COMPLEX);
                }

        if (vertexLock != null) {
            // vertexLock may lock any wedge, not just the primary vertex, so we need to lock the
            // primary vertex and relock any wedges
            for (int i = 0; i < vertexCount; ++i) {
                int ri = sparseRemap != null ? sparseRemap[i] : (i);

                if ((vertexLock[ri] & VERTEX_LOCK) != 0) result[remap[i]] = LOCKED;
            }

            for (int i = 0; i < vertexCount; ++i)
                if (result[remap[i]] == LOCKED) result[i] = LOCKED;
        }

        if ((options & LOCK_BORDER) != 0)
            for (int i = 0; i < vertexCount; ++i)
                if (result[i] == BORDER || result[i] == FRINGE) result[i] = LOCKED;
    }

    private static final class Vector3 {
        float x, y, z;

        Vector3(float x, float y, float z) {
            this.x = x;
            this.y = y;
            this.z = z;
        }
    }

    private static float rescalePositions(
            Vector3[] result,
            float[] vertexPositionsData,
            int vertexCount,
            int vertexPositionsStride,
            int[] sparseRemap,
            float[] outOffset) {
        int vertexStrideFloat = vertexPositionsStride / Float.BYTES;

        float[] minv = {Float.MAX_VALUE, Float.MAX_VALUE, Float.MAX_VALUE};
        float[] maxv = {-Float.MAX_VALUE, -Float.MAX_VALUE, -Float.MAX_VALUE};

        for (int i = 0; i < vertexCount; ++i) {
            int ri = sparseRemap != null ? sparseRemap[i] : (i);
            int offset = ri * vertexStrideFloat;

            if (result != null) {
                result[i] =
                        new Vector3(
                                vertexPositionsData[offset],
                                vertexPositionsData[offset + 1],
                                vertexPositionsData[offset + 2]);
            }

            for (int j = 0; j < 3; ++j) {
                float vj = vertexPositionsData[offset + j];

                minv[j] = minv[j] > vj ? vj : minv[j];
                maxv[j] = maxv[j] < vj ? vj : maxv[j];
            }
        }

        float extent = 0.f;

        extent = (maxv[0] - minv[0]) < extent ? extent : (maxv[0] - minv[0]);
        extent = (maxv[1] - minv[1]) < extent ? extent : (maxv[1] - minv[1]);
        extent = (maxv[2] - minv[2]) < extent ? extent : (maxv[2] - minv[2]);

        if (result != null) {
            float scale = extent == 0 ? 0.f : 1.f / extent;

            for (int i = 0; i < vertexCount; ++i) {
                result[i].x = (result[i].x - minv[0]) * scale;
                result[i].y = (result[i].y - minv[1]) * scale;
                result[i].z = (result[i].z - minv[2]) * scale;
            }
        }

        if (outOffset != null) {
            outOffset[0] = minv[0];
            outOffset[1] = minv[1];
            outOffset[2] = minv[2];
        }

        return extent;
    }

    private static void rescaleAttributes(
            float[] result,
            float[] vertexAttributesData,
            int vertexCount,
            int vertexAttributesStride,
            float[] attributeWeights,
            int attributeCount,
            int[] attributeRemap,
            int[] sparseRemap) {
        int vertexAttributesStrideFloat = vertexAttributesStride / Float.BYTES;

        for (int i = 0; i < vertexCount; ++i) {
            int ri = sparseRemap != null ? sparseRemap[i] : (i);

            for (int k = 0; k < attributeCount; ++k) {
                int rk = attributeRemap[k];
                float a = vertexAttributesData[ri * vertexAttributesStrideFloat + rk];

                result[i * attributeCount + k] = a * attributeWeights[rk];
            }
        }
    }

    private static void finalizeVertices(
            float[] vertexPositionsData,
            int vertexPositionsStride,
            float[] vertexAttributesData,
            int vertexAttributesStride,
            float[] attributeWeights,
            int attributeCount,
            int vertexCount,
            Vector3[] vertexPositions,
            float[] vertexAttributes,
            int[] sparseRemap,
            int[] attributeRemap,
            float vertexScale,
            float[] vertexOffset,
            int[] vertexKind,
            int[] vertexUpdate,
            byte[] vertexLock) {
        int vertexPositionsStrideFloat = vertexPositionsStride / Float.BYTES;
        int vertexAttributesStrideFloat = vertexAttributesStride / Float.BYTES;

        for (int i = 0; i < vertexCount; ++i) {
            if (vertexUpdate[i] == 0) continue;

            int ri = sparseRemap != null ? sparseRemap[i] : (i);

            // updating externally locked vertices is not allowed
            if (vertexLock != null && (vertexLock[ri] & VERTEX_LOCK) != 0) continue;

            // moving locked vertices may result in floating point drift
            if (vertexKind[i] != LOCKED) {
                Vector3 p = vertexPositions[i];
                int offset = ri * vertexPositionsStrideFloat;

                vertexPositionsData[offset + 0] = p.x * vertexScale + vertexOffset[0];
                vertexPositionsData[offset + 1] = p.y * vertexScale + vertexOffset[1];
                vertexPositionsData[offset + 2] = p.z * vertexScale + vertexOffset[2];
            }

            if (attributeCount != 0) {
                int sourceOffset = i * attributeCount;
                int targetOffset = ri * vertexAttributesStrideFloat;

                for (int k = 0; k < attributeCount; ++k) {
                    int rk = attributeRemap[k];

                    vertexAttributesData[targetOffset + rk] =
                            vertexAttributes[sourceOffset + k] / attributeWeights[rk];
                }
            }
        }
    }

    private static final class Quadric {
        // a00*x^2 + a11*y^2 + a22*z^2 + 2*a10*xy + 2*a20*xz + 2*a21*yz + 2*b0*x + 2*b1*y + 2*b2*z +
        // c
        float a00, a11, a22;
        float a10, a20, a21;
        float b0, b1, b2, c;
        float w;

        Quadric() {}

        Quadric(Quadric from) {
            a00 = from.a00;
            a11 = from.a11;
            a22 = from.a22;
            a10 = from.a10;
            a20 = from.a20;
            a21 = from.a21;
            b0 = from.b0;
            b1 = from.b1;
            b2 = from.b2;
            c = from.c;
            w = from.w;
        }

        void clear() {
            a00 = a11 = a22 = a10 = a20 = a21 = b0 = b1 = b2 = c = w = 0;
        }
    }

    private static final class QuadricGrad {
        // gx*x + gy*y + gz*z + gw
        float gx, gy, gz, gw;
    }

    private static final class Collapse {
        int v0, v1;
        boolean bidi;
        float error;

        void set(int v0, int v1, boolean bidi) {
            this.v0 = v0;
            this.v1 = v1;
            this.bidi = bidi;
        }
    }

    private static float normalize(Vector3 v) {
        float length = sqrt(v.x * v.x + v.y * v.y + v.z * v.z);

        if (length > 0) {
            v.x /= length;
            v.y /= length;
            v.z /= length;
        }

        return length;
    }

    private static void quadricAdd(Quadric Q, Quadric R) {
        Q.a00 += R.a00;
        Q.a11 += R.a11;
        Q.a22 += R.a22;
        Q.a10 += R.a10;
        Q.a20 += R.a20;
        Q.a21 += R.a21;
        Q.b0 += R.b0;
        Q.b1 += R.b1;
        Q.b2 += R.b2;
        Q.c += R.c;
        Q.w += R.w;
    }

    private static void quadricAdd(QuadricGrad G, QuadricGrad R) {
        G.gx += R.gx;
        G.gy += R.gy;
        G.gz += R.gz;
        G.gw += R.gw;
    }

    private static void quadricAdd(
            QuadricGrad[] G, int target, QuadricGrad[] R, int source, int attributeCount) {
        for (int k = 0; k < attributeCount; ++k) {
            G[target + k].gx += R[source + k].gx;
            G[target + k].gy += R[source + k].gy;
            G[target + k].gz += R[source + k].gz;
            G[target + k].gw += R[source + k].gw;
        }
    }

    private static float quadricEval(Quadric Q, Vector3 v) {
        float rx = (Q.b0 + Q.a10 * v.y) * 2.f;
        float ry = (Q.b1 + Q.a21 * v.z) * 2.f;
        float rz = (Q.b2 + Q.a20 * v.x) * 2.f;

        rx += Q.a00 * v.x;
        ry += Q.a11 * v.y;
        rz += Q.a22 * v.z;

        return Q.c + rx * v.x + ry * v.y + rz * v.z;
    }

    private static float quadricError(Quadric Q, Vector3 v) {
        float r = quadricEval(Q, v);
        float s = Q.w == 0.f ? 0.f : 1.f / Q.w;

        return Math.abs(r) * s;
    }

    private static float quadricError(
            Quadric Q,
            QuadricGrad[] G,
            int gradientOffset,
            int attributeCount,
            Vector3 v,
            float[] va,
            int attributeOffset,
            boolean clamped) {
        float r = quadricEval(Q, v);

        // see quadricFromAttributes for general derivation; here we need to add the parts of
        // (eval(pos) - attr)^2 that depend on attr
        for (int k = 0; k < attributeCount; ++k) {
            float a = va[attributeOffset + k];
            float g =
                    v.x * G[gradientOffset + k].gx
                            + v.y * G[gradientOffset + k].gy
                            + v.z * G[gradientOffset + k].gz
                            + G[gradientOffset + k].gw;

            r += a * (a * Q.w - 2 * g);
        }

        // note: unlike position error, we do not normalize by Q.w to retain edge scaling as
        // described in quadricFromAttributes
        // we do support clamping, with the error limited to the cumulative weight (= area), which
        // makes perceptual error map to position error more closely
        float e = Math.abs(r);
        return clamped ? (e < Q.w ? e : Q.w) : e;
    }

    private static void quadricFromPlane(Quadric Q, float a, float b, float c, float d, float w) {
        float aw = a * w;
        float bw = b * w;
        float cw = c * w;
        float dw = d * w;

        Q.a00 = a * aw;
        Q.a11 = b * bw;
        Q.a22 = c * cw;
        Q.a10 = a * bw;
        Q.a20 = a * cw;
        Q.a21 = b * cw;
        Q.b0 = a * dw;
        Q.b1 = b * dw;
        Q.b2 = c * dw;
        Q.c = d * dw;
        Q.w = w;
    }

    private static void quadricFromPoint(Quadric Q, float x, float y, float z, float w) {
        Q.a00 = Q.a11 = Q.a22 = w;
        Q.a10 = Q.a20 = Q.a21 = 0;
        Q.b0 = -x * w;
        Q.b1 = -y * w;
        Q.b2 = -z * w;
        Q.c = (x * x + y * y + z * z) * w;
        Q.w = w;
    }

    private static void quadricFromTriangle(
            Quadric Q, Vector3 p0, Vector3 p1, Vector3 p2, float weight) {
        Vector3 p10 = new Vector3(p1.x - p0.x, p1.y - p0.y, p1.z - p0.z);
        Vector3 p20 = new Vector3(p2.x - p0.x, p2.y - p0.y, p2.z - p0.z);

        // normal = cross(p1 - p0, p2 - p0)
        Vector3 normal =
                new Vector3(
                        p10.y * p20.z - p10.z * p20.y,
                        p10.z * p20.x - p10.x * p20.z,
                        p10.x * p20.y - p10.y * p20.x);
        float area = normalize(normal);

        float distance = normal.x * p0.x + normal.y * p0.y + normal.z * p0.z;

        // we use sqrt(area) so that the error is scaled linearly; this tends to improve silhouettes
        quadricFromPlane(Q, normal.x, normal.y, normal.z, -distance, sqrt(area) * weight);
    }

    private static void quadricFromTriangleEdge(
            Quadric Q, Vector3 p0, Vector3 p1, Vector3 p2, float weight) {
        Vector3 p10 = new Vector3(p1.x - p0.x, p1.y - p0.y, p1.z - p0.z);

        // edge length; keep squared length around for projection correction
        float lengthsq = p10.x * p10.x + p10.y * p10.y + p10.z * p10.z;
        float length = sqrt(lengthsq);

        // p20p = length of projection of p2-p0 onto p1-p0; note that p10 is unnormalized so we need
        // to correct it later
        Vector3 p20 = new Vector3(p2.x - p0.x, p2.y - p0.y, p2.z - p0.z);
        float p20p = p20.x * p10.x + p20.y * p10.y + p20.z * p10.z;

        // perp = perpendicular vector from p2 to line segment p1-p0
        // note: since p10 is unnormalized we need to correct the projection; we scale p20 instead
        // to take advantage of normalize below
        Vector3 perp =
                new Vector3(
                        p20.x * lengthsq - p10.x * p20p,
                        p20.y * lengthsq - p10.y * p20p,
                        p20.z * lengthsq - p10.z * p20p);
        normalize(perp);

        float distance = perp.x * p0.x + perp.y * p0.y + perp.z * p0.z;

        // note: the weight is scaled linearly with edge length; this has to match the triangle
        // weight
        quadricFromPlane(Q, perp.x, perp.y, perp.z, -distance, length * weight);
    }

    private static void quadricFromAttributes(
            Quadric Q,
            QuadricGrad[] G,
            Vector3 p0,
            Vector3 p1,
            Vector3 p2,
            float[] attributes,
            int offset0,
            int offset1,
            int offset2,
            int attributeCount) {
        // for each attribute we want to encode the following function into the quadric:
        // (eval(pos) - attr)^2
        // where eval(pos) interpolates attribute across the triangle like so:
        // eval(pos) = pos.x * gx + pos.y * gy + pos.z * gz + gw
        // where gx/gy/gz/gw are gradients
        Vector3 p10 = new Vector3(p1.x - p0.x, p1.y - p0.y, p1.z - p0.z);
        Vector3 p20 = new Vector3(p2.x - p0.x, p2.y - p0.y, p2.z - p0.z);

        // normal = cross(p1 - p0, p2 - p0)
        Vector3 normal =
                new Vector3(
                        p10.y * p20.z - p10.z * p20.y,
                        p10.z * p20.x - p10.x * p20.z,
                        p10.x * p20.y - p10.y * p20.x);
        float area = sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z) * 0.5f;

        // quadric is weighted with the square of edge length (= area)
        // this equalizes the units with the positional error (which, after normalization, is a
        // square of distance)
        // as a result, a change in weighted attribute of 1 along distance d is approximately
        // equivalent to a change in position of d
        float w = area;

        // we compute gradients using barycentric coordinates; barycentric coordinates can be
        // computed as follows:
        // v = (d11 * d20 - d01 * d21) / denom
        // w = (d00 * d21 - d01 * d20) / denom
        // u = 1 - v - w
        // here v0, v1 are triangle edge vectors, v2 is a vector from point to triangle corner, and
        // dij = dot(vi, vj)
        // note: v2 and d20/d21 can not be evaluated here as v2 is effectively an unknown variable;
        // we need these only as variables for derivation of gradients
        Vector3 v0 = p10;
        Vector3 v1 = p20;
        float d00 = v0.x * v0.x + v0.y * v0.y + v0.z * v0.z;
        float d01 = v0.x * v1.x + v0.y * v1.y + v0.z * v1.z;
        float d11 = v1.x * v1.x + v1.y * v1.y + v1.z * v1.z;
        float denom = d00 * d11 - d01 * d01;
        float denomr = denom == 0 ? 0.f : 1.f / denom;

        // precompute gradient factors
        // these are derived by directly computing derivative of eval(pos) = a0 * u + a1 * v + a2 *
        // w and factoring out expressions that are shared between attributes
        float gx1 = (d11 * v0.x - d01 * v1.x) * denomr;
        float gx2 = (d00 * v1.x - d01 * v0.x) * denomr;
        float gy1 = (d11 * v0.y - d01 * v1.y) * denomr;
        float gy2 = (d00 * v1.y - d01 * v0.y) * denomr;
        float gz1 = (d11 * v0.z - d01 * v1.z) * denomr;
        float gz2 = (d00 * v1.z - d01 * v0.z) * denomr;

        Q.clear();

        Q.w = w;

        for (int k = 0; k < attributeCount; ++k) {
            float a0 = attributes[offset0 + k],
                    a1 = attributes[offset1 + k],
                    a2 = attributes[offset2 + k];

            // compute gradient of eval(pos) for x/y/z/w
            // the formulas below are obtained by directly computing derivative of eval(pos) = a0 *
            // u + a1 * v + a2 * w
            float gx = gx1 * (a1 - a0) + gx2 * (a2 - a0);
            float gy = gy1 * (a1 - a0) + gy2 * (a2 - a0);
            float gz = gz1 * (a1 - a0) + gz2 * (a2 - a0);
            float gw = a0 - p0.x * gx - p0.y * gy - p0.z * gz;

            // quadric encodes (eval(pos)-attr)^2; this means that the resulting expansion needs to
            // compute, for example, pos.x * pos.y * K
            // since quadrics already encode factors for pos.x * pos.y, we can accumulate almost
            // everything in basic quadric fields
            // note: for simplicity we scale all factors by weight here instead of outside the loop
            Q.a00 += w * (gx * gx);
            Q.a11 += w * (gy * gy);
            Q.a22 += w * (gz * gz);

            Q.a10 += w * (gy * gx);
            Q.a20 += w * (gz * gx);
            Q.a21 += w * (gz * gy);

            Q.b0 += w * (gx * gw);
            Q.b1 += w * (gy * gw);
            Q.b2 += w * (gz * gw);

            Q.c += w * (gw * gw);

            // the only remaining sum components are ones that depend on attr; these will be added
            // during error evaluation, see quadricError
            G[k].gx = w * gx;
            G[k].gy = w * gy;
            G[k].gz = w * gz;
            G[k].gw = w * gw;
        }
    }

    private static void quadricVolumeGradient(QuadricGrad G, Vector3 p0, Vector3 p1, Vector3 p2) {
        Vector3 p10 = new Vector3(p1.x - p0.x, p1.y - p0.y, p1.z - p0.z);
        Vector3 p20 = new Vector3(p2.x - p0.x, p2.y - p0.y, p2.z - p0.z);

        // normal = cross(p1 - p0, p2 - p0)
        Vector3 normal =
                new Vector3(
                        p10.y * p20.z - p10.z * p20.y,
                        p10.z * p20.x - p10.x * p20.z,
                        p10.x * p20.y - p10.y * p20.x);
        float area = normalize(normal) * 0.5f;

        G.gx = normal.x * area;
        G.gy = normal.y * area;
        G.gz = normal.z * area;
        G.gw = (-p0.x * normal.x - p0.y * normal.y - p0.z * normal.z) * area;
    }

    private static boolean quadricSolve(Vector3 p, Quadric Q, QuadricGrad GV) {
        // solve A*p = -b where A is the quadric matrix and b is the linear term
        float a00 = Q.a00, a11 = Q.a11, a22 = Q.a22;
        float a10 = Q.a10, a20 = Q.a20, a21 = Q.a21;
        float x0 = -Q.b0, x1 = -Q.b1, x2 = -Q.b2;

        float eps = 1e-6f * Q.w;

        // LDL decomposition: A = LDL^T
        float d0 = a00;
        float l10 = a10 / d0;
        float l20 = a20 / d0;

        float d1 = a11 - a10 * l10;
        float dl21 = a21 - a20 * l10;
        float l21 = dl21 / d1;

        float d2 = a22 - a20 * l20 - dl21 * l21;

        // solve L*y = x
        float y0 = x0;
        float y1 = x1 - l10 * y0;
        float y2 = x2 - l20 * y0 - l21 * y1;

        // solve D*z = y
        float z0 = y0 / d0;
        float z1 = y1 / d1;
        float z2 = y2 / d2;

        // augment system with linear constraint GV using Lagrange multiplier
        float a30 = GV.gx, a31 = GV.gy, a32 = GV.gz;
        float x3 = -GV.gw;

        float l30 = a30 / d0;
        float dl31 = a31 - a30 * l10;
        float l31 = dl31 / d1;
        float dl32 = a32 - a30 * l20 - dl31 * l21;
        float l32 = dl32 / d2;
        float d3 = 0.f - a30 * l30 - dl31 * l31 - dl32 * l32;

        float y3 = x3 - l30 * y0 - l31 * y1 - l32 * y2;
        float z3 =
                Math.abs(d3) > eps ? y3 / d3 : 0.f; // if d3 is zero, we can ignore the constraint

        // substitute L^T*p = z
        float lambda = z3;
        float pz = z2 - l32 * lambda;
        float py = z1 - l21 * pz - l31 * lambda;
        float px = z0 - l10 * py - l20 * pz - l30 * lambda;

        p.x = px;
        p.y = py;
        p.z = pz;

        return Math.abs(d0) > eps && Math.abs(d1) > eps && Math.abs(d2) > eps;
    }

    private static void quadricReduceAttributes(
            Quadric Q, Quadric A, QuadricGrad[] G, int gradientOffset, int attributeCount) {
        // update vertex quadric with attribute quadric; multiply by vertex weight to minimize
        // normalized error
        Q.a00 += A.a00 * Q.w;
        Q.a11 += A.a11 * Q.w;
        Q.a22 += A.a22 * Q.w;
        Q.a10 += A.a10 * Q.w;
        Q.a20 += A.a20 * Q.w;
        Q.a21 += A.a21 * Q.w;
        Q.b0 += A.b0 * Q.w;
        Q.b1 += A.b1 * Q.w;
        Q.b2 += A.b2 * Q.w;

        float iaw = A.w == 0 ? 0.f : Q.w / A.w;

        // update linear system based on attribute gradients (BB^T/a)
        for (int k = 0; k < attributeCount; ++k) {
            QuadricGrad g = G[gradientOffset + k];

            Q.a00 -= (g.gx * g.gx) * iaw;
            Q.a11 -= (g.gy * g.gy) * iaw;
            Q.a22 -= (g.gz * g.gz) * iaw;
            Q.a10 -= (g.gx * g.gy) * iaw;
            Q.a20 -= (g.gx * g.gz) * iaw;
            Q.a21 -= (g.gy * g.gz) * iaw;

            Q.b0 -= (g.gx * g.gw) * iaw;
            Q.b1 -= (g.gy * g.gw) * iaw;
            Q.b2 -= (g.gz * g.gw) * iaw;
        }
    }

    private static void fillFaceQuadrics(
            Quadric[] vertexQuadrics,
            QuadricGrad[] volumeGradients,
            int[] indices,
            int indexCount,
            Vector3[] vertexPositions,
            int[] remap) {
        Quadric Q = new Quadric();
        QuadricGrad GV = new QuadricGrad();
        for (int i = 0; i < indexCount; i += 3) {
            int i0 = indices[i + 0];
            int i1 = indices[i + 1];
            int i2 = indices[i + 2];

            quadricFromTriangle(
                    Q, vertexPositions[i0], vertexPositions[i1], vertexPositions[i2], 1.f);

            quadricAdd(vertexQuadrics[remap[i0]], Q);
            quadricAdd(vertexQuadrics[remap[i1]], Q);
            quadricAdd(vertexQuadrics[remap[i2]], Q);

            if (volumeGradients != null) {
                quadricVolumeGradient(
                        GV, vertexPositions[i0], vertexPositions[i1], vertexPositions[i2]);

                quadricAdd(volumeGradients[remap[i0]], GV);
                quadricAdd(volumeGradients[remap[i1]], GV);
                quadricAdd(volumeGradients[remap[i2]], GV);
            }
        }
    }

    private static void fillVertexQuadrics(
            Quadric[] vertexQuadrics,
            Vector3[] vertexPositions,
            int vertexCount,
            int[] remap,
            byte[] vertexLock,
            int[] sparseRemap,
            int options) {
        Quadric Q = new Quadric();
        // by default, we use a very small weight to improve triangulation and numerical stability
        // without affecting the shape or error
        float factor =
                ((options & REGULARIZE_LIGHT) != 0)
                        ? 1e-2f
                        : (((options & REGULARIZE) != 0) ? 1e-1f : 1e-7f);

        for (int i = 0; i < vertexCount; ++i) {
            if (remap[i] != i) continue;

            // increase regularization weight for vertices marked as priority; for now we only
            // examine the primary vertex
            int ri = sparseRemap != null ? sparseRemap[i] : (i);
            boolean priority = vertexLock != null && (vertexLock[ri] & VERTEX_PRIORITY) != 0;

            Vector3 p = vertexPositions[i];
            float w = vertexQuadrics[i].w * (priority ? 1.0f : factor);

            quadricFromPoint(Q, p.x, p.y, p.z, w);

            quadricAdd(vertexQuadrics[i], Q);
        }
    }

    private static void fillEdgeQuadrics(
            Quadric[] vertexQuadrics,
            int[] indices,
            int indexCount,
            Vector3[] vertexPositions,
            int[] remap,
            int[] vertexKind,
            int[] loop,
            int[] loopback) {
        Quadric Q = new Quadric();
        Quadric QT = new Quadric();
        for (int i = 0; i < indexCount; i += 3) {

            for (int e = 0; e < 3; ++e) {
                int i0 = indices[i + e];
                int i1 = indices[i + NEXT[e]];

                int k0 = vertexKind[i0];
                int k1 = vertexKind[i1];

                // early out: manifold vertices never lie on a border
                if (k0 == MANIFOLD || k1 == MANIFOLD) continue;

                // one of the vertices must be border/seam/fringe; additional checks help validate
                // the border
                if (k0 != BORDER
                        && k0 != SEAM
                        && k0 != FRINGE
                        && k1 != BORDER
                        && k1 != SEAM
                        && k1 != FRINGE) continue;

                // if i0/i1 are border/seam we check if they are on the same edge loop
                // note that we need to add the error even for edges that connect e.g. border &
                // locked
                // if we don't do that, the adjacent border->border edge won't have correct errors
                // for corners
                if ((k0 == BORDER || k0 == SEAM) && loop[i0] != i1) continue;

                if ((k1 == BORDER || k1 == SEAM) && loopback[i1] != i0) continue;

                // fringe vertices don't have proper edge loops, so we need to add edge quadrics to
                // fringe-fringe or fringe-locked edges
                // note that border-fringe edges are still processed, guarded by the loop check
                // above
                if ((k0 == FRINGE || k1 == FRINGE) && (k0 == COMPLEX || k1 == COMPLEX)) continue;

                int i2 = indices[i + NEXT[e + 1]];

                // we try hard to maintain border edge geometry; seam edges can move more freely
                // due to topological restrictions on collapses, seam quadrics slightly improve
                // collapse structure but aren't critical
                float kEdgeWeightSeam = 0.5f; // applied twice due to opposite edges
                float kEdgeWeightBorder = 10.f;

                float edgeWeight = (k0 == SEAM || k1 == SEAM) ? kEdgeWeightSeam : kEdgeWeightBorder;

                quadricFromTriangleEdge(
                        Q,
                        vertexPositions[i0],
                        vertexPositions[i1],
                        vertexPositions[i2],
                        edgeWeight);

                quadricFromTriangle(
                        QT,
                        vertexPositions[i0],
                        vertexPositions[i1],
                        vertexPositions[i2],
                        edgeWeight);

                // mix edge quadric with triangle quadric to stabilize collapses in both directions;
                // both quadrics inherit edge weight so that their error is added
                QT.w = 0;
                quadricAdd(Q, QT);

                quadricAdd(vertexQuadrics[remap[i0]], Q);
                quadricAdd(vertexQuadrics[remap[i1]], Q);
            }
        }
    }

    private static int oppositeVertex(
            EdgeAdjacency adjacency, int a, int b, int[] remap, int[] wedge) {
        int v = a;
        int r = -1;

        do {
            int count = adjacency.offsets[v + 1] - adjacency.offsets[v];
            int edgeOffset = adjacency.offsets[v];

            for (int i = 0; i < count; ++i)
                if (remap[adjacency.next[edgeOffset + i]] == remap[b])
                    r = (r == -1) ? adjacency.previous[edgeOffset + i] : a;

            v = wedge[v];
        } while (v != a);

        // we only return the opposite vertex if it's unique
        return r == a ? -1 : r;
    }

    private static void fillFoldQuadrics(
            Quadric[] vertexQuadrics,
            EdgeAdjacency adjacency,
            Vector3[] vertexPositions,
            int vertexCount,
            int[] remap,
            int[] wedge) {
        Quadric Q = new Quadric();
        Quadric QO = new Quadric();
        for (int i0 = 0; i0 < vertexCount; ++i0)
            for (int i = adjacency.offsets[i0]; i < adjacency.offsets[i0 + 1]; ++i) {
                int i1 = adjacency.next[i];
                int i2 = adjacency.previous[i];

                // since we only process paired edges each edge should occur twice; skip redundant
                // edges
                if (remap[i1] > remap[i0]) continue;

                int i3 = oppositeVertex(adjacency, i1, (i0), remap, wedge);

                if (i3 == -1) continue;

                Vector3 p10 =
                        new Vector3(
                                vertexPositions[i1].x - vertexPositions[i0].x,
                                vertexPositions[i1].y - vertexPositions[i0].y,
                                vertexPositions[i1].z - vertexPositions[i0].z);
                Vector3 p20 =
                        new Vector3(
                                vertexPositions[i2].x - vertexPositions[i0].x,
                                vertexPositions[i2].y - vertexPositions[i0].y,
                                vertexPositions[i2].z - vertexPositions[i0].z);
                Vector3 p30 =
                        new Vector3(
                                vertexPositions[i3].x - vertexPositions[i0].x,
                                vertexPositions[i3].y - vertexPositions[i0].y,
                                vertexPositions[i3].z - vertexPositions[i0].z);

                Vector3 normal =
                        new Vector3(
                                p10.y * p20.z - p10.z * p20.y,
                                p10.z * p20.x - p10.x * p20.z,
                                p10.x * p20.y - p10.y * p20.x);
                Vector3 opposite =
                        new Vector3(
                                p30.y * p10.z - p30.z * p10.y,
                                p30.z * p10.x - p30.x * p10.z,
                                p30.x * p10.y - p30.y * p10.x);
                float nl = sqrt(normal.x * normal.x + normal.y * normal.y + normal.z * normal.z);
                float ol =
                        sqrt(
                                opposite.x * opposite.x
                                        + opposite.y * opposite.y
                                        + opposite.z * opposite.z);

                // identify folds by checking dihedral angle against a somewhat arbitrary ~30 degree
                // cutoff
                if (normal.x * opposite.x + normal.y * opposite.y + normal.z * opposite.z
                        >= -0.85f * nl * ol) continue;

                // use both triangles for symmetry since we won't visit this edge again
                quadricFromTriangleEdge(
                        Q, vertexPositions[i0], vertexPositions[i1], vertexPositions[i2], 1.f);
                quadricFromTriangleEdge(
                        QO, vertexPositions[i0], vertexPositions[i1], vertexPositions[i3], 1.f);
                quadricAdd(Q, QO);

                quadricAdd(vertexQuadrics[remap[i0]], Q);
                quadricAdd(vertexQuadrics[remap[i1]], Q);
            }
    }

    private static void fillAttributeQuadrics(
            Quadric[] attributeQuadrics,
            QuadricGrad[] attributeGradients,
            int[] indices,
            int indexCount,
            Vector3[] vertexPositions,
            float[] vertexAttributes,
            int attributeCount) {
        Quadric QA = new Quadric();
        QuadricGrad[] G = createGradients(attributeCount);
        for (int i = 0; i < indexCount; i += 3) {
            int i0 = indices[i + 0];
            int i1 = indices[i + 1];
            int i2 = indices[i + 2];

            quadricFromAttributes(
                    QA,
                    G,
                    vertexPositions[i0],
                    vertexPositions[i1],
                    vertexPositions[i2],
                    vertexAttributes,
                    i0 * attributeCount,
                    i1 * attributeCount,
                    i2 * attributeCount,
                    attributeCount);

            quadricAdd(attributeQuadrics[i0], QA);
            quadricAdd(attributeQuadrics[i1], QA);
            quadricAdd(attributeQuadrics[i2], QA);

            quadricAdd(attributeGradients, i0 * attributeCount, G, 0, attributeCount);
            quadricAdd(attributeGradients, i1 * attributeCount, G, 0, attributeCount);
            quadricAdd(attributeGradients, i2 * attributeCount, G, 0, attributeCount);
        }
    }

    // does triangle ABC flip when C is replaced with D?
    private static boolean hasTriangleFlip(Vector3 a, Vector3 b, Vector3 c, Vector3 d) {
        Vector3 eb = new Vector3(b.x - a.x, b.y - a.y, b.z - a.z);
        Vector3 ec = new Vector3(c.x - a.x, c.y - a.y, c.z - a.z);
        Vector3 ed = new Vector3(d.x - a.x, d.y - a.y, d.z - a.z);

        Vector3 nbc =
                new Vector3(
                        eb.y * ec.z - eb.z * ec.y,
                        eb.z * ec.x - eb.x * ec.z,
                        eb.x * ec.y - eb.y * ec.x);
        Vector3 nbd =
                new Vector3(
                        eb.y * ed.z - eb.z * ed.y,
                        eb.z * ed.x - eb.x * ed.z,
                        eb.x * ed.y - eb.y * ed.x);

        float ndp = nbc.x * nbd.x + nbc.y * nbd.y + nbc.z * nbd.z;
        float abc = nbc.x * nbc.x + nbc.y * nbc.y + nbc.z * nbc.z;
        float abd = nbd.x * nbd.x + nbd.y * nbd.y + nbd.z * nbd.z;

        // scale is cos(angle); somewhat arbitrarily set to ~75 degrees
        // note that the "pure" check is ndp <= 0 (90 degree cutoff) but that allows flipping
        // through a series of close-to-90 collapses
        return ndp <= 0.25f * sqrt(abc * abd);
    }

    private static boolean hasTriangleFlips(
            EdgeAdjacency adjacency,
            Vector3[] vertexPositions,
            int[] collapseRemap,
            int i0,
            int i1) {
        assert collapseRemap[i0] == i0;
        assert collapseRemap[i1] == i1;

        Vector3 v0 = vertexPositions[i0];
        Vector3 v1 = vertexPositions[i1];

        int edgeOffset = adjacency.offsets[i0];
        int count = adjacency.offsets[i0 + 1] - adjacency.offsets[i0];

        for (int i = 0; i < count; ++i) {
            int a = collapseRemap[adjacency.next[edgeOffset + i]];
            int b = collapseRemap[adjacency.previous[edgeOffset + i]];

            // skip triangles that will get collapsed by i0->i1 collapse or already got collapsed
            // previously
            if (a == i1 || b == i1 || a == b) continue;

            // early-out when at least one triangle flips due to a collapse
            if (hasTriangleFlip(vertexPositions[a], vertexPositions[b], v0, v1)) return true;
        }

        return false;
    }

    private static boolean hasTriangleFlips(
            EdgeAdjacency adjacency, Vector3[] vertexPositions, int i0, Vector3 v1) {
        Vector3 v0 = vertexPositions[i0];

        int edgeOffset = adjacency.offsets[i0];
        int count = adjacency.offsets[i0 + 1] - adjacency.offsets[i0];

        for (int i = 0; i < count; ++i) {
            int a = adjacency.next[edgeOffset + i], b = adjacency.previous[edgeOffset + i];

            if (hasTriangleFlip(vertexPositions[a], vertexPositions[b], v0, v1)) return true;
        }

        return false;
    }

    private static float getNeighborhoodRadius(
            EdgeAdjacency adjacency, Vector3[] vertexPositions, int i0) {
        Vector3 v0 = vertexPositions[i0];

        int edgeOffset = adjacency.offsets[i0];
        int count = adjacency.offsets[i0 + 1] - adjacency.offsets[i0];

        float result = 0.f;

        for (int i = 0; i < count; ++i) {
            int a = adjacency.next[edgeOffset + i], b = adjacency.previous[edgeOffset + i];

            Vector3 va = vertexPositions[a];
            Vector3 vb = vertexPositions[b];

            float da =
                    (va.x - v0.x) * (va.x - v0.x)
                            + (va.y - v0.y) * (va.y - v0.y)
                            + (va.z - v0.z) * (va.z - v0.z);
            float db =
                    (vb.x - v0.x) * (vb.x - v0.x)
                            + (vb.y - v0.y) * (vb.y - v0.y)
                            + (vb.z - v0.z) * (vb.z - v0.z);

            result = result < da ? da : result;
            result = result < db ? db : result;
        }

        return sqrt(result);
    }

    private static int getComplexTarget(
            int v, int target, int[] remap, int[] loop, int[] loopback) {
        int r = remap[target];

        // use loop metadata to guide complex collapses towards the correct wedge
        // this works for edges on attribute discontinuities because loop/loopback track the single
        // half-edge without a pair, similar to seams
        if (loop[v] != -1 && remap[loop[v]] == r) return loop[v];
        else if (loopback[v] != -1 && remap[loopback[v]] == r) return loopback[v];
        else return target;
    }

    private static int boundEdgeCollapses(
            EdgeAdjacency adjacency, int vertexCount, int indexCount, int[] vertexKind) {
        int dualCount = 0;

        for (int i = 0; i < vertexCount; ++i) {
            int k = vertexKind[i];
            int e = adjacency.offsets[i + 1] - adjacency.offsets[i];

            dualCount += (k == MANIFOLD || k == SEAM) ? e : 0;
        }

        assert dualCount <= indexCount;

        // pad capacity by 3 so that we can check for overflow once per triangle instead of once per
        // edge
        return (indexCount - dualCount / 2) + 3;
    }

    private static int pickEdgeCollapses(
            Collapse[] collapses,
            int collapseCapacity,
            int[] indices,
            int indexCount,
            int[] remap,
            int[] vertexKind,
            int[] loop,
            int[] loopback) {
        int collapseCount = 0;

        for (int i = 0; i < indexCount; i += 3) {

            // this should never happen as boundEdgeCollapses should give an upper bound for the
            // collapse count, but in an unlikely event it does we can just drop extra collapses
            if (collapseCount + 3 > collapseCapacity) break;

            for (int e = 0; e < 3; ++e) {
                int i0 = indices[i + e];
                int i1 = indices[i + NEXT[e]];

                // this can happen either when input has a zero-length edge, or when we perform
                // collapses for complex
                // topology w/seams and collapse a manifold vertex that connects to both wedges onto
                // one of them
                // we leave edges like this alone since they may be important for preserving mesh
                // integrity
                if (remap[i0] == remap[i1]) continue;

                int k0 = vertexKind[i0];
                int k1 = vertexKind[i1];

                // the edge has to be collapsible in at least one direction
                if (!(CAN_COLLAPSE[k0][k1] | CAN_COLLAPSE[k1][k0])) continue;

                // manifold and seam edges should occur twice (i0->i1 and i1->i0) - skip redundant
                // edges
                if (HAS_OPPOSITE[k0][k1] && remap[i1] > remap[i0]) continue;

                // two vertices are on a border or a seam, but there's no direct edge between them
                // this indicates that they belong to two different edge loops and we should not
                // collapse this edge
                // loop[] and loopback[] track half edges so we only need to check one of them
                if ((k0 == BORDER || k0 == SEAM) && k1 != MANIFOLD && loop[i0] != i1) continue;
                if ((k1 == BORDER || k1 == SEAM) && k0 != MANIFOLD && loopback[i1] != i0) continue;

                // edge can be collapsed in either direction - we will pick the one with minimum
                // error
                // note: we evaluate error later during collapse ranking, here we just tag the edge
                // as bidirectional
                if (CAN_COLLAPSE[k0][k1] & CAN_COLLAPSE[k1][k0]) {
                    collapses[collapseCount++].set(i0, i1, true);
                } else {
                    // edge can only be collapsed in one direction
                    int e0 = CAN_COLLAPSE[k0][k1] ? i0 : i1;
                    int e1 = CAN_COLLAPSE[k0][k1] ? i1 : i0;

                    collapses[collapseCount++].set(e0, e1, false);
                }
            }
        }

        return collapseCount;
    }

    private static void rankEdgeCollapses(
            Collapse[] collapses,
            int collapseCount,
            Vector3[] vertexPositions,
            float[] vertexAttributes,
            Quadric[] vertexQuadrics,
            Quadric[] attributeQuadrics,
            QuadricGrad[] attributeGradients,
            int attributeCount,
            int[] remap,
            int[] wedge,
            int[] vertexKind,
            int[] loop,
            int[] loopback,
            boolean clamped) {
        for (int i = 0; i < collapseCount; ++i) {
            Collapse c = collapses[i];

            int i0 = c.v0;
            int i1 = c.v1;
            boolean bidi = c.bidi;

            float ei = quadricError(vertexQuadrics[remap[i0]], vertexPositions[i1]);
            float ej =
                    bidi
                            ? quadricError(vertexQuadrics[remap[i1]], vertexPositions[i0])
                            : Float.MAX_VALUE;

            if (attributeCount != 0) {
                ei +=
                        quadricError(
                                attributeQuadrics[i0],
                                attributeGradients,
                                i0 * attributeCount,
                                attributeCount,
                                vertexPositions[i1],
                                vertexAttributes,
                                i1 * attributeCount,
                                clamped);
                ej +=
                        bidi
                                ? quadricError(
                                        attributeQuadrics[i1],
                                        attributeGradients,
                                        i1 * attributeCount,
                                        attributeCount,
                                        vertexPositions[i0],
                                        vertexAttributes,
                                        i0 * attributeCount,
                                        clamped)
                                : 0;

                // seam edges need to aggregate attribute errors between primary and secondary
                // edges, as attribute quadrics are separate
                if (vertexKind[i0] == SEAM) {
                    // for seam collapses we need to find the seam pair; this is a bit tricky since
                    // we need to rely on edge loops as target vertex may be locked (and thus have
                    // more than two wedges)
                    int s0 = wedge[i0];
                    int s1 = loop[i0] == i1 ? loopback[s0] : loop[s0];

                    assert wedge[s0] == i0; // s0 may be equal to i0 for half-seams
                    assert s1 != -1 && remap[s1] == remap[i1];

                    // note: this should never happen due to the assertion above, but when disabled
                    // if we ever hit this case we'll get a memory safety issue; for now play it
                    // safe
                    s1 = (s1 != -1) ? s1 : wedge[i1];

                    ei +=
                            quadricError(
                                    attributeQuadrics[s0],
                                    attributeGradients,
                                    s0 * attributeCount,
                                    attributeCount,
                                    vertexPositions[s1],
                                    vertexAttributes,
                                    s1 * attributeCount,
                                    clamped);
                    ej +=
                            bidi
                                    ? quadricError(
                                            attributeQuadrics[s1],
                                            attributeGradients,
                                            s1 * attributeCount,
                                            attributeCount,
                                            vertexPositions[s0],
                                            vertexAttributes,
                                            s0 * attributeCount,
                                            clamped)
                                    : 0;
                } else {
                    // complex edges can have multiple wedges, so we need to aggregate errors for
                    // all wedges based on the selected target
                    if (vertexKind[i0] == COMPLEX || vertexKind[i0] == FRINGE)
                        for (int v = wedge[i0]; v != i0; v = wedge[v]) {
                            int t = getComplexTarget(v, i1, remap, loop, loopback);

                            ei +=
                                    quadricError(
                                            attributeQuadrics[v],
                                            attributeGradients,
                                            v * attributeCount,
                                            attributeCount,
                                            vertexPositions[t],
                                            vertexAttributes,
                                            t * attributeCount,
                                            clamped);
                        }

                    if ((vertexKind[i1] == COMPLEX || vertexKind[i1] == FRINGE) && bidi)
                        for (int v = wedge[i1]; v != i1; v = wedge[v]) {
                            int t = getComplexTarget(v, i0, remap, loop, loopback);

                            ej +=
                                    quadricError(
                                            attributeQuadrics[v],
                                            attributeGradients,
                                            v * attributeCount,
                                            attributeCount,
                                            vertexPositions[t],
                                            vertexAttributes,
                                            t * attributeCount,
                                            clamped);
                        }
                }
            }

            // pick edge direction with minimal error (branchless)
            boolean rev = bidi & (ej < ei);

            c.v0 = rev ? i1 : i0;
            c.v1 = rev ? i0 : i1;
            c.error = ej < ei ? ej : ei;
        }
    }

    private static void sortEdgeCollapses(
            int[] sortOrder, Collapse[] collapses, int collapseCount) {
        // we use counting sort to order collapses by error; since the exact sort order is not as
        // critical,
        // only top 12 bits of exponent+mantissa (8 bits of exponent and 4 bits of mantissa) are
        // used.
        // to avoid excessive stack usage, we clamp the exponent range as collapses with errors much
        // higher than 1 are not useful.
        int sortBits = 12;
        int sortBins = 2048 + 512; // exponent range [-127, 32)

        // fill histogram for counting sort
        int[] histogram = new int[sortBins];

        for (int i = 0; i < collapseCount; ++i) {
            // skip sign bit since error is non-negative
            int error = Float.floatToRawIntBits(collapses[i].error);
            int key = (error << 1) >>> (32 - sortBits);
            key = key < sortBins ? key : sortBins - 1;

            histogram[key]++;
        }

        // compute offsets based on histogram data
        int histogramSum = 0;

        for (int i = 0; i < sortBins; ++i) {
            int count = histogram[i];
            histogram[i] = (histogramSum);
            histogramSum += count;
        }

        assert histogramSum == collapseCount;

        // compute sort order based on offsets
        for (int i = 0; i < collapseCount; ++i) {
            // skip sign bit since error is non-negative
            int error = Float.floatToRawIntBits(collapses[i].error);
            int key = (error << 1) >>> (32 - sortBits);
            key = key < sortBins ? key : sortBins - 1;

            sortOrder[histogram[key]++] = (i);
        }
    }

    private static int performEdgeCollapses(
            int[] collapseRemap,
            int[] collapseLocked,
            Collapse[] collapses,
            int collapseCount,
            int[] collapseOrder,
            int[] remap,
            int[] wedge,
            int[] vertexKind,
            int[] loop,
            int[] loopback,
            Vector3[] vertexPositions,
            EdgeAdjacency adjacency,
            int triangleCollapseGoal,
            float errorLimit,
            ErrorState state) {
        int edgeCollapses = 0;
        int triangleCollapses = 0;

        // most collapses remove 2 triangles; use this to establish a bound on the pass in terms of
        // error limit
        // note that edgeCollapseGoal is an estimate; triangleCollapseGoal will be used to actually
        // limit collapses
        int edgeCollapseGoal = triangleCollapseGoal / 2;

        for (int i = 0; i < collapseCount; ++i) {
            Collapse c = collapses[collapseOrder[i]];

            if (c.error > errorLimit) {

                break;
            }

            if (triangleCollapses >= triangleCollapseGoal) {

                break;
            }

            // we limit the error in each pass based on the error of optimal last collapse; since
            // many collapses will be locked
            // as they will share vertices with other successful collapses, we need to increase the
            // acceptable error by some factor
            float errorGoal =
                    edgeCollapseGoal < collapseCount
                            ? 1.5f * collapses[collapseOrder[edgeCollapseGoal]].error
                            : Float.MAX_VALUE;

            // on average, each collapse is expected to lock 6 other collapses; to avoid degenerate
            // passes on meshes with odd
            // topology, we only abort if we got over 1/6 collapses accordingly.
            if (c.error > errorGoal
                    && c.error > state.result
                    && triangleCollapses > triangleCollapseGoal / 6) {

                break;
            }

            int i0 = c.v0;
            int i1 = c.v1;

            int r0 = remap[i0];
            int r1 = remap[i1];

            int kind = vertexKind[i0];

            // we don't collapse vertices that had source or target vertex involved in a collapse
            // it's important to not move the vertices twice since it complicates the
            // tracking/remapping logic
            // it's important to not move other vertices towards a moved vertex to preserve error
            // since we don't re-rank collapses mid-pass
            if ((collapseLocked[r0] | collapseLocked[r1]) != 0) {

                continue;
            }

            if (hasTriangleFlips(adjacency, vertexPositions, collapseRemap, r0, r1)) {
                // adjust collapse goal since this collapse is invalid and shouldn't factor into
                // error goal
                edgeCollapseGoal++;

                continue;
            }

            assert collapseRemap[r0] == r0;
            assert collapseRemap[r1] == r1;

            if (kind == COMPLEX || kind == FRINGE) {
                collapseRemap[i0] = i1;

                // remap all vertices in the complex to the target vertex, using the same ranking
                // that we used to evaluate the collapses
                for (int v = wedge[i0]; v != i0; v = wedge[v])
                    collapseRemap[v] = getComplexTarget(v, i1, remap, loop, loopback);
            } else if (kind == SEAM) {
                // for seam collapses we need to move the seam pair together; this is a bit tricky
                // since we need to rely on edge loops as target vertex may be locked (and thus have
                // more than two wedges)
                int s0 = wedge[i0];
                int s1 = loop[i0] == i1 ? loopback[s0] : loop[s0];
                assert wedge[s0] == i0; // s0 may be equal to i0 for half-seams
                assert s1 != -1 && remap[s1] == r1;

                // additional asserts to verify that the seam pair is consistent
                assert kind != vertexKind[i1] || s1 == wedge[i1];
                assert loop[i0] == i1 || loopback[i0] == i1;
                assert loop[s0] == s1 || loopback[s0] == s1;

                // note: this should never happen due to the assertion above, but when disabled if
                // we ever hit this case we'll get a memory safety issue; for now play it safe
                s1 = (s1 != -1) ? s1 : wedge[i1];

                collapseRemap[i0] = i1;
                collapseRemap[s0] = s1;
            } else {
                assert wedge[i0] == i0;

                collapseRemap[i0] = i1;
            }

            // note: we technically don't need to lock r1 if it's a locked vertex, as it can't move
            // and its quadric won't be used
            // however, this results in slightly worse error on some meshes because the locked
            // collapses get an unfair advantage wrt scheduling
            collapseLocked[r0] = 1;
            collapseLocked[r1] = 1;

            // border edges collapse 1 triangle, other edges collapse 2 or more
            // fringe edges often collapse 1 but may also collapse 2 because they don't respect
            // loops, so we conservatively assume 2
            triangleCollapses += (kind == BORDER) ? 1 : 2;
            edgeCollapses++;

            state.result = state.result < c.error ? c.error : state.result;
        }

        return edgeCollapses;
    }

    private static void updateQuadrics(
            int[] collapseRemap,
            int vertexCount,
            Quadric[] vertexQuadrics,
            QuadricGrad[] volumeGradients,
            Quadric[] attributeQuadrics,
            QuadricGrad[] attributeGradients,
            int attributeCount,
            Vector3[] vertexPositions,
            int[] remap,
            ErrorState state) {
        for (int i = 0; i < vertexCount; ++i) {
            if (collapseRemap[i] == i) continue;

            int i0 = (i);
            int i1 = collapseRemap[i];

            int r0 = remap[i0];
            int r1 = remap[i1];

            // ensure we only update vertexQuadrics once: primary vertex must be moved if any wedge
            // is moved
            if (i0 == r0) {
                quadricAdd(vertexQuadrics[r1], vertexQuadrics[r0]);

                if (volumeGradients != null) quadricAdd(volumeGradients[r1], volumeGradients[r0]);
            }

            if (attributeCount != 0) {
                quadricAdd(attributeQuadrics[i1], attributeQuadrics[i0]);
                quadricAdd(
                        attributeGradients,
                        i1 * attributeCount,
                        attributeGradients,
                        i0 * attributeCount,
                        attributeCount);

                if (i0 == r0) {
                    // when attributes are used, distance error needs to be recomputed as collapses
                    // don't track it; it is safe to do this after the quadric adjustment
                    float derr = quadricError(vertexQuadrics[r0], vertexPositions[r1]);
                    state.vertex = state.vertex < derr ? derr : state.vertex;
                }
            }
        }
    }

    private static void solvePositions(
            Vector3[] vertexPositions,
            int vertexCount,
            Quadric[] vertexQuadrics,
            QuadricGrad[] volumeGradients,
            Quadric[] attributeQuadrics,
            QuadricGrad[] attributeGradients,
            int attributeCount,
            int[] remap,
            int[] wedge,
            EdgeAdjacency adjacency,
            int[] vertexKind,
            int[] vertexUpdate) {

        for (int i = 0; i < vertexCount; ++i) {
            if (vertexUpdate[i] == 0) continue;

            // moving vertices on an attribute discontinuity may result in extrapolating UV outside
            // of the chart bounds
            // moving vertices on a border requires a stronger edge quadric to preserve the border
            // geometry
            if (vertexKind[i] != MANIFOLD && vertexKind[i] != COMPLEX) continue;

            if (remap[i] != i) {
                vertexPositions[i] = vertexPositions[remap[i]];
                continue;
            }

            Vector3 vp = vertexPositions[i];

            Quadric Q = new Quadric(vertexQuadrics[i]);
            QuadricGrad GV = new QuadricGrad();

            // add a point quadric for regularization to stabilize the solution
            Quadric R = new Quadric();
            quadricFromPoint(R, vp.x, vp.y, vp.z, Q.w * 1e-4f);
            quadricAdd(Q, R);

            if (attributeCount != 0) {
                // optimal point simultaneously minimizes attribute quadrics for all wedges
                int v = (i);
                do {
                    quadricReduceAttributes(
                            Q,
                            attributeQuadrics[v],
                            attributeGradients,
                            v * attributeCount,
                            attributeCount);
                    v = wedge[v];
                } while (v != i);

                // minimizing attribute quadrics results in volume loss so we incorporate volume
                // gradient as a constraint
                if (volumeGradients != null) GV = volumeGradients[i];
            }

            Vector3 p = new Vector3(0, 0, 0);
            if (!quadricSolve(p, Q, GV)) {

                continue;
            }

            // reject updates that move the vertex too far from its neighborhood
            // this detects and fixes most cases when the quadric is not well-defined
            float nr = getNeighborhoodRadius(adjacency, vertexPositions, (i));
            float dp =
                    (p.x - vp.x) * (p.x - vp.x)
                            + (p.y - vp.y) * (p.y - vp.y)
                            + (p.z - vp.z) * (p.z - vp.z);

            if (dp > nr * nr) {

                continue;
            }

            // reject updates that would flip a neighboring triangle, as we do for edge collapse
            if (hasTriangleFlips(adjacency, vertexPositions, (i), p)) {

                continue;
            }

            // reject updates that increase positional error too much; allow some tolerance to
            // improve attribute quality
            if (quadricError(vertexQuadrics[i], p)
                    > quadricError(vertexQuadrics[i], vp) * 1.5f + 1e-6f) {

                continue;
            }

            vertexPositions[i] = p;
        }
    }

    private static void solveAttributes(
            Vector3[] vertexPositions,
            float[] vertexAttributes,
            int vertexCount,
            Quadric[] attributeQuadrics,
            QuadricGrad[] attributeGradients,
            int attributeCount,
            int[] remap,
            int[] wedge,
            int[] vertexKind,
            int[] vertexUpdate) {
        for (int i = 0; i < vertexCount; ++i) {
            if (vertexUpdate[i] == 0) continue;

            if (remap[i] != i) continue;

            for (int k = 0; k < attributeCount; ++k) {
                int shared = -1;

                // for complex vertices, preserve attribute continuity and use highest weight wedge
                // if values were shared
                if (vertexKind[i] == COMPLEX || vertexKind[i] == FRINGE) {
                    shared = (i);

                    for (int v = wedge[i]; v != i; v = wedge[v])
                        if (vertexAttributes[v * attributeCount + k]
                                != vertexAttributes[i * attributeCount + k]) shared = -1;
                        else if (shared != -1
                                && attributeQuadrics[v].w > attributeQuadrics[shared].w) shared = v;
                }

                // update attributes for all wedges
                int v = (i);
                do {
                    int r = (shared == -1) ? v : shared;

                    Vector3 p = vertexPositions[i]; // same for all wedges
                    Quadric A = attributeQuadrics[r];
                    QuadricGrad G = attributeGradients[r * attributeCount + k];

                    float iw = A.w == 0 ? 0.f : 1.f / A.w;
                    float av = (G.gx * p.x + G.gy * p.y + G.gz * p.z + G.gw) * iw;

                    vertexAttributes[v * attributeCount + k] = av;
                    v = wedge[v];
                } while (v != i);
            }
        }
    }

    private static int remapIndexBuffer(
            int[] indices, int indexCount, int[] collapseRemap, int[] remap) {
        int write = 0;

        for (int i = 0; i < indexCount; i += 3) {
            int v0 = collapseRemap[indices[i + 0]];
            int v1 = collapseRemap[indices[i + 1]];
            int v2 = collapseRemap[indices[i + 2]];

            // we never move the vertex twice during a single pass
            assert collapseRemap[v0] == v0;
            assert collapseRemap[v1] == v1;
            assert collapseRemap[v2] == v2;

            // collapse zero area triangles even if they are not topologically degenerate
            // this is required to cleanup manifold->seam collapses when a vertex is collapsed onto
            // a seam pair
            // as well as complex collapses and some other cases where cross wedge collapses are
            // performed
            int r0 = remap[v0];
            int r1 = remap[v1];
            int r2 = remap[v2];

            if (r0 != r1 && r0 != r2 && r1 != r2) {
                indices[write + 0] = v0;
                indices[write + 1] = v1;
                indices[write + 2] = v2;
                write += 3;
            }
        }

        return write;
    }

    private static void remapEdgeLoops(int[] loop, int vertexCount, int[] collapseRemap) {
        for (int i = 0; i < vertexCount; ++i) {
            // note: this is a no-op for vertices that were remapped
            // ideally we would clear the loop entries for those for consistency, even though they
            // aren't going to be used
            // however, the remapping process needs loop information for remapped vertices, so this
            // would require a separate pass
            if (loop[i] != -1) {
                int l = loop[i];
                int r = collapseRemap[l];

                // i == r is a special case when the seam edge is collapsed in a direction opposite
                // to where loop goes
                if (i == r) loop[i] = (loop[l] != -1) ? collapseRemap[loop[l]] : -1;
                else loop[i] = r;
            }
        }
    }

    private static int follow(int[] parents, int index) {
        while (index != parents[index]) {
            int parent = parents[index];
            parents[index] = parents[parent];
            index = parent;
        }

        return index;
    }

    private static int buildComponents(
            int[] components, int vertexCount, int[] indices, int indexCount, int[] remap) {
        for (int i = 0; i < vertexCount; ++i) components[i] = (i);

        // compute a unique (but not sequential!) index for each component via union-find
        for (int i = 0; i < indexCount; i += 3) {

            for (int e = 0; e < 3; ++e) {
                int i0 = indices[i + e];
                int i1 = indices[i + NEXT[e]];

                int r0 = remap[i0];
                int r1 = remap[i1];

                r0 = follow(components, r0);
                r1 = follow(components, r1);

                // merge components with larger indices into components with smaller indices
                // this guarantees that the root of the component is always the one with the
                // smallest index
                if (r0 != r1) components[r0 < r1 ? r1 : r0] = r0 < r1 ? r0 : r1;
            }
        }

        // make sure each element points to the component root *before* we renumber the components
        for (int i = 0; i < vertexCount; ++i)
            if (remap[i] == i) components[i] = follow(components, (i));

        int nextComponent = 0;

        // renumber components using sequential indices
        // a sequential pass is sufficient because component root always has the smallest index
        // note: it is unsafe to use follow() in this pass because we're replacing component links
        // with sequential indices inplace
        for (int i = 0; i < vertexCount; ++i) {
            if (remap[i] == i) {
                int root = components[i];
                assert root <= i; // make sure we already computed the component for non-roots
                components[i] = (root == i) ? nextComponent++ : components[root];
            } else {
                assert remap[i] < i; // make sure we already computed the component
                components[i] = components[remap[i]];
            }
        }

        return nextComponent;
    }

    private static void measureComponents(
            float[] componentErrors,
            int componentCount,
            int[] components,
            Vector3[] vertexPositions,
            int vertexCount) {

        // compute approximate sphere center for each component as an average
        for (int i = 0; i < vertexCount; ++i) {
            int c = components[i];
            assert components[i] < componentCount;

            Vector3 v = vertexPositions[i]; // copy avoids aliasing issues

            componentErrors[c * 4 + 0] += v.x;
            componentErrors[c * 4 + 1] += v.y;
            componentErrors[c * 4 + 2] += v.z;
            componentErrors[c * 4 + 3] += 1; // weight
        }

        // complete the center computation, and reinitialize [3] as a radius
        for (int i = 0; i < componentCount; ++i) {
            float w = componentErrors[i * 4 + 3];
            float iw = w == 0.f ? 0.f : 1.f / w;

            componentErrors[i * 4 + 0] *= iw;
            componentErrors[i * 4 + 1] *= iw;
            componentErrors[i * 4 + 2] *= iw;
            componentErrors[i * 4 + 3] = 0; // radius
        }

        // compute squared radius for each component
        for (int i = 0; i < vertexCount; ++i) {
            int c = components[i];

            float dx = vertexPositions[i].x - componentErrors[c * 4 + 0];
            float dy = vertexPositions[i].y - componentErrors[c * 4 + 1];
            float dz = vertexPositions[i].z - componentErrors[c * 4 + 2];
            float r = dx * dx + dy * dy + dz * dz;

            componentErrors[c * 4 + 3] =
                    componentErrors[c * 4 + 3] < r ? r : componentErrors[c * 4 + 3];
        }

        // we've used the output buffer as scratch space, so we need to move the results to proper
        // indices
        // note: we keep the squared error to make it match quadric error metric
        for (int i = 0; i < componentCount; ++i) componentErrors[i] = componentErrors[i * 4 + 3];
    }

    private static int pruneComponents(
            int[] indices,
            int indexCount,
            int[] components,
            float[] componentErrors,
            int componentCount,
            float errorCutoff,
            ErrorState state) {

        int write = 0;
        float minError = Float.MAX_VALUE;

        for (int i = 0; i < indexCount; i += 3) {
            int v0 = indices[i + 0], v1 = indices[i + 1], v2 = indices[i + 2];
            int c = components[v0];
            assert c == components[v1] && c == components[v2];

            if (componentErrors[c] > errorCutoff) {
                minError = minError > componentErrors[c] ? componentErrors[c] : minError;

                indices[write + 0] = v0;
                indices[write + 1] = v1;
                indices[write + 2] = v2;
                write += 3;
            }
        }

        // update next error with the smallest error of the remaining components
        state.nextComponent = minError;
        return write;
    }

    private static int simplifyEdge(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] vertexPositionsData,
            int vertexCount,
            int vertexPositionsStride,
            float[] vertexAttributesData,
            int vertexAttributesStride,
            float[] attributeWeights,
            int attributeCount,
            byte[] vertexLock,
            int targetIndexCount,
            float targetError,
            int options,
            float[] outResultError) {

        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        Checks.positions(vertexPositionsData, vertexCount, vertexPositionsStride);
        require(
                destination.length >= indexCount
                        && targetIndexCount >= 0
                        && targetIndexCount <= indexCount
                        && targetError >= 0,
                "Invalid simplification target");
        require((options & ~(511 | UPDATE_POSITIONS)) == 0, "Unsupported simplification options");
        require(
                vertexLock == null || vertexLock.length >= vertexCount,
                "Vertex lock buffer is too small");
        require(outResultError == null || outResultError.length >= 1, "Error destination is empty");
        require(
                attributeCount >= 0
                        && attributeCount <= MAX_ATTRIBUTES
                        && vertexAttributesStride >= attributeCount * Float.BYTES
                        && vertexAttributesStride <= 256
                        && vertexAttributesStride % Float.BYTES == 0,
                "Invalid attribute layout");
        if (attributeCount > 0) {
            require(
                    attributeWeights != null
                            && attributeWeights.length >= attributeCount
                            && vertexAttributesData != null,
                    "Missing vertex attribute data");
            Checks.records(
                    vertexAttributesData.length,
                    vertexCount,
                    attributeCount,
                    vertexAttributesStride / Float.BYTES);
            for (int i = 0; i < attributeCount; i++) {
                require(attributeWeights[i] >= 0, "Invalid attribute weight");
            }
        }

        int[] result = destination;
        if (result != indices) System.arraycopy(indices, 0, result, 0, indexCount);

        // build an index remap and update indices/vertexCount to minimize the subsequent work
        // note: as a consequence, errors will be computed relative to the subset extent
        int[] sparseRemap = null;
        if ((options & SPARSE) != 0) sparseRemap = buildSparseRemap(result, indexCount);
        if (sparseRemap != null) vertexCount = sparseRemap.length;

        // build adjacency information
        EdgeAdjacency adjacency = new EdgeAdjacency(indexCount, vertexCount);
        adjacency.update(result, indexCount, vertexCount, null);

        // build position remap that maps each vertex to the one with identical position
        // wedge table stores next vertex with identical position for each vertex
        int[] remap = new int[vertexCount];
        int[] wedge = new int[vertexCount];
        buildPositionRemap(
                remap, wedge, vertexPositionsData, vertexCount, vertexPositionsStride, sparseRemap);

        // classify vertices; vertex kind determines collapse rules, see CAN_COLLAPSE
        int[] vertexKind = new int[vertexCount];
        int[] loop = new int[vertexCount];
        int[] loopback = new int[vertexCount];
        classifyVertices(
                vertexKind,
                loop,
                loopback,
                vertexCount,
                adjacency,
                remap,
                wedge,
                vertexLock,
                sparseRemap,
                options);

        Vector3[] vertexPositions = new Vector3[vertexCount];
        float[] vertexOffset = new float[3];
        float vertexScale =
                rescalePositions(
                        vertexPositions,
                        vertexPositionsData,
                        vertexCount,
                        vertexPositionsStride,
                        sparseRemap,
                        vertexOffset);

        float[] vertexAttributes = null;
        int[] attributeRemap = new int[MAX_ATTRIBUTES];

        if (attributeCount != 0) {
            // remap attributes to only include ones with weight > 0 to minimize memory/compute
            // overhead for quadrics
            int attributesUsed = 0;
            for (int i = 0; i < attributeCount; ++i)
                if (attributeWeights[i] > 0) attributeRemap[attributesUsed++] = (i);

            attributeCount = attributesUsed;
            vertexAttributes = new float[Math.multiplyExact(vertexCount, attributeCount)];
            rescaleAttributes(
                    vertexAttributes,
                    vertexAttributesData,
                    vertexCount,
                    vertexAttributesStride,
                    attributeWeights,
                    attributeCount,
                    attributeRemap,
                    sparseRemap);
        }

        Quadric[] vertexQuadrics = createQuadrics(vertexCount);

        Quadric[] attributeQuadrics = null;
        QuadricGrad[] attributeGradients = null;
        QuadricGrad[] volumeGradients = null;

        if (attributeCount != 0) {
            attributeQuadrics = createQuadrics(vertexCount);

            attributeGradients = createGradients(Math.multiplyExact(vertexCount, attributeCount));

            if ((options & UPDATE_POSITIONS) != 0) {
                volumeGradients = createGradients(vertexCount);
            }
        }

        fillFaceQuadrics(
                vertexQuadrics, volumeGradients, result, indexCount, vertexPositions, remap);
        fillVertexQuadrics(
                vertexQuadrics,
                vertexPositions,
                vertexCount,
                remap,
                vertexLock,
                sparseRemap,
                options);
        fillEdgeQuadrics(
                vertexQuadrics,
                result,
                indexCount,
                vertexPositions,
                remap,
                vertexKind,
                loop,
                loopback);

        if ((options & PRESERVE_FOLDS) != 0)
            fillFoldQuadrics(vertexQuadrics, adjacency, vertexPositions, vertexCount, remap, wedge);

        if (attributeCount != 0)
            fillAttributeQuadrics(
                    attributeQuadrics,
                    attributeGradients,
                    result,
                    indexCount,
                    vertexPositions,
                    vertexAttributes,
                    attributeCount);

        int[] components = null;
        float[] componentErrors = null;
        int componentCount = 0;
        ErrorState state = new ErrorState();

        if ((options & PRUNE) != 0) {
            components = new int[vertexCount];
            componentCount = buildComponents(components, vertexCount, result, indexCount, remap);

            componentErrors =
                    new float
                            [componentCount
                                    * 4]; // overallocate for temporary use inside measureComponents
            measureComponents(
                    componentErrors, componentCount, components, vertexPositions, vertexCount);

            state.nextComponent = Float.MAX_VALUE;
            for (int i = 0; i < componentCount; ++i)
                state.nextComponent =
                        state.nextComponent > componentErrors[i]
                                ? componentErrors[i]
                                : state.nextComponent;
        }

        int collapseCapacity = boundEdgeCollapses(adjacency, vertexCount, indexCount, vertexKind);

        Collapse[] edgeCollapses = createCollapses(collapseCapacity);
        int[] collapseOrder = new int[collapseCapacity];
        int[] collapseRemap = new int[vertexCount];
        int[] collapseLocked = new int[vertexCount];

        int resultCount = indexCount;

        // targetError input is linear; we need to adjust it to match quadricError units
        float errorScale = ((options & ERROR_ABSOLUTE) != 0) ? vertexScale : 1.f;
        float errorLimit = (targetError * targetError) / (errorScale * errorScale);

        while (resultCount > targetIndexCount) {
            // note: throughout the simplification process adjacency structure reflects welded
            // topology for result-in-progress
            adjacency.update(result, resultCount, vertexCount, remap);

            int edgeCollapseCount =
                    pickEdgeCollapses(
                            edgeCollapses,
                            collapseCapacity,
                            result,
                            resultCount,
                            remap,
                            vertexKind,
                            loop,
                            loopback);
            assert edgeCollapseCount <= collapseCapacity;

            // no edges can be collapsed any more due to topology restrictions
            if (edgeCollapseCount == 0) break;

            rankEdgeCollapses(
                    edgeCollapses,
                    edgeCollapseCount,
                    vertexPositions,
                    vertexAttributes,
                    vertexQuadrics,
                    attributeQuadrics,
                    attributeGradients,
                    attributeCount,
                    remap,
                    wedge,
                    vertexKind,
                    loop,
                    loopback,
                    (options & ERROR_CLAMPED) != 0);

            sortEdgeCollapses(collapseOrder, edgeCollapses, edgeCollapseCount);

            int triangleCollapseGoal = (resultCount - targetIndexCount) / 3;

            for (int i = 0; i < vertexCount; ++i) collapseRemap[i] = (i);

            Arrays.fill(collapseLocked, 0);

            int collapses =
                    performEdgeCollapses(
                            collapseRemap,
                            collapseLocked,
                            edgeCollapses,
                            edgeCollapseCount,
                            collapseOrder,
                            remap,
                            wedge,
                            vertexKind,
                            loop,
                            loopback,
                            vertexPositions,
                            adjacency,
                            triangleCollapseGoal,
                            errorLimit,
                            state);

            // no edges can be collapsed any more due to hitting the error limit or triangle
            // collapse limit
            if (collapses == 0) break;

            updateQuadrics(
                    collapseRemap,
                    vertexCount,
                    vertexQuadrics,
                    volumeGradients,
                    attributeQuadrics,
                    attributeGradients,
                    attributeCount,
                    vertexPositions,
                    remap,
                    state);

            // updateQuadrics will update vertex error if we use attributes, but if we don't then
            // state.result and state.vertex are equivalent
            state.vertex = attributeCount == 0 ? state.result : state.vertex;

            // note: we update loops following edge collapses, but after this we might still have
            // stale loop data
            // this can happen when a triangle with a loop edge gets collapsed along a non-loop edge
            // that works since a loop that points to a vertex that is no longer connected is not
            // affecting collapse logic
            remapEdgeLoops(loop, vertexCount, collapseRemap);
            remapEdgeLoops(loopback, vertexCount, collapseRemap);

            resultCount = remapIndexBuffer(result, resultCount, collapseRemap, remap);

            if (((options & PRUNE) != 0)
                    && resultCount > targetIndexCount
                    && state.nextComponent <= state.vertex)
                resultCount =
                        pruneComponents(
                                result,
                                resultCount,
                                components,
                                componentErrors,
                                componentCount,
                                state.vertex,
                                state);
        }

        // at this point, state.nextComponent might be stale: component it references may have been
        // removed through a series of edge collapses
        boolean componentNextstale = true;

        // we're done with the regular simplification but we're still short of the target; try
        // pruning more aggressively towards errorLimit
        while (((options & PRUNE) != 0)
                && resultCount > targetIndexCount
                && state.nextComponent <= errorLimit) {

            float componentCutoff =
                    state.nextComponent * 1.5f < errorLimit
                            ? state.nextComponent * 1.5f
                            : errorLimit;

            // track maximum error in eligible components as we are increasing resulting error
            float componentMaxerror = 0;
            for (int i = 0; i < componentCount; ++i)
                if (componentErrors[i] > componentMaxerror && componentErrors[i] <= componentCutoff)
                    componentMaxerror = componentErrors[i];

            int newCount =
                    pruneComponents(
                            result,
                            resultCount,
                            components,
                            componentErrors,
                            componentCount,
                            componentCutoff,
                            state);
            if (newCount == resultCount && !componentNextstale) break;

            componentNextstale = false; // pruneComponents guarantees next error is up to date
            resultCount = newCount;
            state.result = state.result < componentMaxerror ? componentMaxerror : state.result;
            state.vertex = state.vertex < componentMaxerror ? componentMaxerror : state.vertex;
        }

        // if solve is requested, update input buffers destructively from internal data
        if ((options & UPDATE_POSITIONS) != 0) {
            int[] vertexUpdate = collapseLocked; // reuse as scratch space
            Arrays.fill(vertexUpdate, 0);

            // limit quadric solve to vertices that are still used in the result
            for (int i = 0; i < resultCount; ++i) {
                int v = result[i];

                // mark the vertex for finalizeVertices and root vertex for solve*
                vertexUpdate[remap[v]] = vertexUpdate[v] = 1;
            }

            // edge adjacency may be stale as we haven't updated it after last series of edge
            // collapses
            adjacency.update(result, resultCount, vertexCount, remap);

            solvePositions(
                    vertexPositions,
                    vertexCount,
                    vertexQuadrics,
                    volumeGradients,
                    attributeQuadrics,
                    attributeGradients,
                    attributeCount,
                    remap,
                    wedge,
                    adjacency,
                    vertexKind,
                    vertexUpdate);

            if (attributeCount != 0)
                solveAttributes(
                        vertexPositions,
                        vertexAttributes,
                        vertexCount,
                        attributeQuadrics,
                        attributeGradients,
                        attributeCount,
                        remap,
                        wedge,
                        vertexKind,
                        vertexUpdate);

            finalizeVertices(
                    vertexPositionsData,
                    vertexPositionsStride,
                    vertexAttributesData,
                    vertexAttributesStride,
                    attributeWeights,
                    attributeCount,
                    vertexCount,
                    vertexPositions,
                    vertexAttributes,
                    sparseRemap,
                    attributeRemap,
                    vertexScale,
                    vertexOffset,
                    vertexKind,
                    vertexUpdate,
                    vertexLock);
        }

        // convert resulting indices back into the dense space of the larger mesh
        if (sparseRemap != null)
            for (int i = 0; i < resultCount; ++i) result[i] = sparseRemap[result[i]];

        // state.result is quadratic; we need to remap it back to linear
        if (outResultError != null) outResultError[0] = sqrt(state.result) * errorScale;

        return resultCount;
    }

    /**
     * Simplifies the triangle list using positional quadrics. The error destination is optional.
     */
    public static int simplify(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] vertexPositionsData,
            int vertexCount,
            int vertexPositionsStride,
            int targetIndexCount,
            float targetError,
            int options,
            float[] outResultError) {
        require((options & UPDATE_POSITIONS) == 0, "Use simplifyWithUpdate to modify vertices");

        return simplifyEdge(
                destination,
                indices,
                indexCount,
                vertexPositionsData,
                vertexCount,
                vertexPositionsStride,
                null,
                0,
                null,
                0,
                null,
                targetIndexCount,
                targetError,
                options,
                outResultError);
    }

    /**
     * Simplifies the triangle list using positions, weighted attributes and optional vertex flags.
     */
    public static int simplifyWithAttributes(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] vertexPositionsData,
            int vertexCount,
            int vertexPositionsStride,
            float[] vertexAttributesData,
            int vertexAttributesStride,
            float[] attributeWeights,
            int attributeCount,
            byte[] vertexLock,
            int targetIndexCount,
            float targetError,
            int options,
            float[] outResultError) {
        require((options & UPDATE_POSITIONS) == 0, "Use simplifyWithUpdate to modify vertices");

        return simplifyEdge(
                destination,
                indices,
                indexCount,
                vertexPositionsData,
                vertexCount,
                vertexPositionsStride,
                vertexAttributesData,
                vertexAttributesStride,
                attributeWeights,
                attributeCount,
                vertexLock,
                targetIndexCount,
                targetError,
                options,
                outResultError);
    }

    /** Simplifies in place and updates positions and attributes of surviving vertices. */
    public static int simplifyWithUpdate(
            int[] indices,
            int indexCount,
            float[] vertexPositionsData,
            int vertexCount,
            int vertexPositionsStride,
            float[] vertexAttributesData,
            int vertexAttributesStride,
            float[] attributeWeights,
            int attributeCount,
            byte[] vertexLock,
            int targetIndexCount,
            float targetError,
            int options,
            float[] outResultError) {
        return simplifyEdge(
                indices,
                indices,
                indexCount,
                vertexPositionsData,
                vertexCount,
                vertexPositionsStride,
                vertexAttributesData,
                vertexAttributesStride,
                attributeWeights,
                attributeCount,
                vertexLock,
                targetIndexCount,
                targetError,
                options | UPDATE_POSITIONS,
                outResultError);
    }

    private static final class Reservoir {
        float x, y, z;
        float r, g, b;
        float w;
    }

    private static Reservoir[] createReservoirs(int size) {
        Reservoir[] result = new Reservoir[size];
        for (int i = 0; i < size; i++) {
            result[i] = new Reservoir();
        }
        return result;
    }

    private static int cellSlot(int[] table, int id) {
        int hash = id ^ (id >>> 13);
        hash *= 0x5bd1e995;
        hash ^= hash >>> 15;
        int mask = table.length - 1;
        int slot = hash & mask;
        for (int probe = 1; table[slot] != -1 && table[slot] != id; probe++) {
            slot = (slot + probe) & mask;
        }
        return slot;
    }

    private static int fillVertexCells(
            int[] table, int tableSize, int[] cells, int[] vertexIds, int count) {
        Arrays.fill(table, -1);
        int[] cellBySlot = new int[tableSize];
        int result = 0;
        for (int i = 0; i < count; i++) {
            int id = vertexIds[i];
            int slot = cellSlot(table, id);
            if (table[slot] == -1) {
                table[slot] = id;
                cellBySlot[slot] = result++;
            }
            cells[i] = cellBySlot[slot];
        }
        return result;
    }

    private static int countVertexCells(int[] table, int tableSize, int[] vertexIds, int count) {
        Arrays.fill(table, -1);
        int result = 0;
        for (int i = 0; i < count; i++) {
            int id = vertexIds[i];
            int slot = cellSlot(table, id);
            if (table[slot] == -1) {
                table[slot] = id;
                result++;
            }
        }
        return result;
    }

    private static int filterTriangles(
            int[] destination,
            int[] table,
            int tableSize,
            int[] indices,
            int indexCount,
            int[] cells,
            int[] remap) {
        Arrays.fill(table, -1);
        int output = 0;
        for (int i = 0; i < indexCount; i += 3) {
            int a = remap[cells[indices[i]]];
            int b = remap[cells[indices[i + 1]]];
            int c = remap[cells[indices[i + 2]]];
            if (a == b || a == c || b == c) {
                continue;
            }
            if (b < a && b < c) {
                int t = a;
                a = b;
                b = c;
                c = t;
            } else if (c < a && c < b) {
                int t = c;
                c = b;
                b = a;
                a = t;
            }

            int mask = tableSize - 1;
            int slot = ((a * 73856093) ^ (b * 19349663) ^ (c * 83492791)) & mask;
            for (int probe = 1; table[slot] != -1; probe++) {
                int offset = table[slot];
                if (destination[offset] == a
                        && destination[offset + 1] == b
                        && destination[offset + 2] == c) {
                    break;
                }
                slot = (slot + probe) & mask;
            }
            if (table[slot] == -1) {
                table[slot] = output;
                destination[output++] = a;
                destination[output++] = b;
                destination[output++] = c;
            }
        }
        return output;
    }

    private static void computeVertexIds(
            int[] vertexIds,
            Vector3[] vertexPositions,
            byte[] vertexLock,
            int vertexCount,
            int gridSize) {
        assert gridSize >= 1 && gridSize <= 1024;
        float cellScale = (float) (gridSize - 1);

        for (int i = 0; i < vertexCount; ++i) {
            Vector3 v = vertexPositions[i];

            int xi = (int) (v.x * cellScale + 0.5f);
            int yi = (int) (v.y * cellScale + 0.5f);
            int zi = (int) (v.z * cellScale + 0.5f);

            if (vertexLock != null && (vertexLock[i] & VERTEX_LOCK) != 0)
                vertexIds[i] = (1 << 30) | i;
            else vertexIds[i] = (xi << 20) | (yi << 10) | zi;
        }
    }

    private static int countTriangles(int[] vertexIds, int[] indices, int indexCount) {
        int result = 0;

        for (int i = 0; i < indexCount; i += 3) {
            int id0 = vertexIds[indices[i + 0]];
            int id1 = vertexIds[indices[i + 1]];
            int id2 = vertexIds[indices[i + 2]];

            result += ((id0 != id1) & (id0 != id2) & (id1 != id2)) ? 1 : 0;
        }

        return result;
    }

    private static void fillCellQuadrics(
            Quadric[] cellQuadrics,
            int[] indices,
            int indexCount,
            Vector3[] vertexPositions,
            int[] vertexCells) {
        Quadric Q = new Quadric();
        for (int i = 0; i < indexCount; i += 3) {
            int i0 = indices[i + 0];
            int i1 = indices[i + 1];
            int i2 = indices[i + 2];

            int c0 = vertexCells[i0];
            int c1 = vertexCells[i1];
            int c2 = vertexCells[i2];

            boolean singleCell = (c0 == c1) & (c0 == c2);

            quadricFromTriangle(
                    Q,
                    vertexPositions[i0],
                    vertexPositions[i1],
                    vertexPositions[i2],
                    singleCell ? 3.f : 1.f);

            if (singleCell) {
                quadricAdd(cellQuadrics[c0], Q);
            } else {
                quadricAdd(cellQuadrics[c0], Q);
                quadricAdd(cellQuadrics[c1], Q);
                quadricAdd(cellQuadrics[c2], Q);
            }
        }
    }

    private static void fillCellReservoirs(
            Reservoir[] cellReservoirs,
            int cellCount,
            Vector3[] vertexPositions,
            float[] vertexColors,
            int vertexColorsStride,
            int vertexCount,
            int[] vertexCells) {

        int vertexColorsStrideFloat = vertexColorsStride / Float.BYTES;

        for (int i = 0; i < vertexCount; ++i) {
            int cell = vertexCells[i];
            Vector3 v = vertexPositions[i];
            Reservoir r = cellReservoirs[cell];

            int colorOffset = i * vertexColorsStrideFloat;
            float red = vertexColors == null ? 0f : vertexColors[colorOffset];
            float green = vertexColors == null ? 0f : vertexColors[colorOffset + 1];
            float blue = vertexColors == null ? 0f : vertexColors[colorOffset + 2];

            r.x += v.x;
            r.y += v.y;
            r.z += v.z;
            r.r += red;
            r.g += green;
            r.b += blue;
            r.w += 1.f;
        }

        for (int i = 0; i < cellCount; ++i) {
            Reservoir r = cellReservoirs[i];

            float iw = r.w == 0.f ? 0.f : 1.f / r.w;

            r.x *= iw;
            r.y *= iw;
            r.z *= iw;
            r.r *= iw;
            r.g *= iw;
            r.b *= iw;
        }
    }

    private static void fillCellRemap(
            int[] cellRemap,
            float[] cellErrors,
            int cellCount,
            int[] vertexCells,
            Quadric[] cellQuadrics,
            Vector3[] vertexPositions,
            int vertexCount) {
        Arrays.fill(cellRemap, -1);

        for (int i = 0; i < vertexCount; ++i) {
            int cell = vertexCells[i];
            float error = quadricError(cellQuadrics[cell], vertexPositions[i]);

            if (cellRemap[cell] == -1 || cellErrors[cell] > error) {
                cellRemap[cell] = i;
                cellErrors[cell] = error;
            }
        }
    }

    private static void fillCellRemap(
            int[] cellRemap,
            float[] cellErrors,
            int cellCount,
            int[] vertexCells,
            Reservoir[] cellReservoirs,
            Vector3[] vertexPositions,
            float[] vertexColors,
            int vertexColorsStride,
            float colorWeight,
            int vertexCount) {

        int vertexColorsStrideFloat = vertexColorsStride / Float.BYTES;

        Arrays.fill(cellRemap, -1);

        for (int i = 0; i < vertexCount; ++i) {
            int cell = vertexCells[i];
            Vector3 v = vertexPositions[i];
            Reservoir r = cellReservoirs[cell];

            int colorOffset = i * vertexColorsStrideFloat;
            float red = vertexColors == null ? 0f : vertexColors[colorOffset];
            float green = vertexColors == null ? 0f : vertexColors[colorOffset + 1];
            float blue = vertexColors == null ? 0f : vertexColors[colorOffset + 2];

            float posError =
                    (v.x - r.x) * (v.x - r.x)
                            + (v.y - r.y) * (v.y - r.y)
                            + (v.z - r.z) * (v.z - r.z);
            float colError =
                    (red - r.r) * (red - r.r)
                            + (green - r.g) * (green - r.g)
                            + (blue - r.b) * (blue - r.b);
            float error = posError + colorWeight * colError;

            if (cellRemap[cell] == -1 || cellErrors[cell] > error) {
                cellRemap[cell] = i;
                cellErrors[cell] = error;
            }
        }
    }

    private static float interpolate(
            float y, float x0, float y0, float x1, float y1, float x2, float y2) {
        // three point interpolation from "revenge of interpolation search" paper
        float num = (y1 - y) * (x1 - x2) * (x1 - x0) * (y2 - y0);
        float den = (y2 - y) * (x1 - x2) * (y0 - y1) + (y0 - y) * (x1 - x0) * (y1 - y2);
        return x1 + (den == 0.f ? 0.f : num / den);
    }

    /** Simplifies a triangle list using a spatial grid. Supports optional vertex locks. */
    public static int simplifySloppy(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] vertexPositionsData,
            int vertexCount,
            int vertexPositionsStride,
            byte[] vertexLock,
            int targetIndexCount,
            float targetError,
            float[] outResultError) {

        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        Checks.positions(vertexPositionsData, vertexCount, vertexPositionsStride);
        require(
                destination.length >= indexCount
                        && targetIndexCount >= 0
                        && targetIndexCount <= indexCount
                        && targetError >= 0f,
                "Invalid simplification target");
        require(
                vertexLock == null || vertexLock.length >= vertexCount,
                "Vertex lock buffer is too small");
        require(outResultError == null || outResultError.length >= 1, "Error destination is empty");

        // we expect to get ~2 triangles/vertex in the output
        int targetCellCount = targetIndexCount / 6;

        Vector3[] vertexPositions = new Vector3[vertexCount];
        rescalePositions(
                vertexPositions,
                vertexPositionsData,
                vertexCount,
                vertexPositionsStride,
                null,
                null);

        // find the optimal grid size using guided binary search

        int[] vertexIds = new int[vertexCount];

        int kInterpolationPasses = 5;

        // invariant: # of triangles in minGrid <= targetCount
        int minGrid =
                (int) (1f / (targetError < 1e-3f ? 1e-3f : (targetError < 1f ? targetError : 1f)));
        int maxGrid = 1025;
        int minTriangles = 0;
        int maxTriangles = indexCount / 3;

        // when we're error-limited, we compute the triangle count for the min. size; this
        // accelerates convergence and provides the correct answer when we can't use a larger grid
        if (minGrid > 1 || vertexLock != null) {
            computeVertexIds(vertexIds, vertexPositions, vertexLock, vertexCount, minGrid);
            minTriangles = countTriangles(vertexIds, indices, indexCount);
        }

        // instead of starting in the middle, let's guess as to what the answer might be! triangle
        // count usually grows as a square of grid size...
        int nextGridSize = (int) (sqrt(targetCellCount) + .5f);

        for (int pass = 0; pass < 10 + kInterpolationPasses; ++pass) {
            if (minTriangles >= targetIndexCount / 3 || maxGrid - minGrid <= 1) break;

            // we clamp the prediction of the grid size to make sure that the search converges
            int gridSize = nextGridSize;
            gridSize =
                    (gridSize <= minGrid)
                            ? minGrid + 1
                            : (gridSize >= maxGrid ? maxGrid - 1 : gridSize);

            computeVertexIds(vertexIds, vertexPositions, vertexLock, vertexCount, gridSize);
            int triangles = countTriangles(vertexIds, indices, indexCount);

            float tip =
                    interpolate(
                            (float) (targetIndexCount / 3),
                            (float) (minGrid),
                            (float) (minTriangles),
                            (float) (gridSize),
                            (float) (triangles),
                            (float) (maxGrid),
                            (float) (maxTriangles));

            if (triangles <= targetIndexCount / 3) {
                minGrid = gridSize;
                minTriangles = triangles;
            } else {
                maxGrid = gridSize;
                maxTriangles = triangles;
            }

            // we start by using interpolation search - it usually converges faster
            // however, interpolation search has a worst case of O(N) so we switch to binary search
            // after a few iterations which converges in O(logN)
            nextGridSize =
                    (pass < kInterpolationPasses) ? (int) (tip + 0.5f) : (minGrid + maxGrid) / 2;
        }

        if (minTriangles == 0) {
            if (outResultError != null) outResultError[0] = 1.f;

            return 0;
        }

        // build vertex->cell association by mapping all vertices with the same quantized position
        // to the same cell
        int tableSize = VertexRemap.hashBuckets(vertexCount);
        int[] table = new int[tableSize];

        int[] vertexCells = new int[vertexCount];

        computeVertexIds(vertexIds, vertexPositions, vertexLock, vertexCount, minGrid);
        int cellCount = fillVertexCells(table, tableSize, vertexCells, vertexIds, vertexCount);

        // build a quadric for each target cell
        Quadric[] cellQuadrics = createQuadrics(cellCount);

        fillCellQuadrics(cellQuadrics, indices, indexCount, vertexPositions, vertexCells);

        // for each target cell, find the vertex with the minimal error
        int[] cellRemap = new int[cellCount];
        float[] cellErrors = new float[cellCount];

        fillCellRemap(
                cellRemap,
                cellErrors,
                cellCount,
                vertexCells,
                cellQuadrics,
                vertexPositions,
                vertexCount);

        // compute error
        float resultError = 0.f;

        for (int i = 0; i < cellCount; ++i)
            resultError = resultError < cellErrors[i] ? cellErrors[i] : resultError;

        // vertex collapses often result in duplicate triangles; we need a table to filter them out
        int tritableSize = VertexRemap.hashBuckets(minTriangles);
        int[] tritable = new int[tritableSize];

        // note: this is the first and last write to destination, which allows aliasing destination
        // with indices
        int write =
                filterTriangles(
                        destination,
                        tritable,
                        tritableSize,
                        indices,
                        indexCount,
                        vertexCells,
                        cellRemap);

        if (outResultError != null) outResultError[0] = sqrt(resultError);

        return write;
    }

    /** Removes disconnected components below the given relative error. */
    public static int simplifyPrune(
            int[] destination,
            int[] indices,
            int indexCount,
            float[] vertexPositionsData,
            int vertexCount,
            int vertexPositionsStride,
            float targetError) {

        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        Checks.positions(vertexPositionsData, vertexCount, vertexPositionsStride);
        require(
                destination.length >= indexCount && targetError >= 0f,
                "Invalid simplification target");

        int[] result = destination;
        if (result != indices) System.arraycopy(indices, 0, result, 0, indexCount);

        // build position remap that maps each vertex to the one with identical position
        int[] remap = new int[vertexCount];
        buildPositionRemap(
                remap, null, vertexPositionsData, vertexCount, vertexPositionsStride, null);

        Vector3[] vertexPositions = new Vector3[vertexCount];
        rescalePositions(
                vertexPositions,
                vertexPositionsData,
                vertexCount,
                vertexPositionsStride,
                null,
                null);

        int[] components = new int[vertexCount];
        int componentCount = buildComponents(components, vertexCount, indices, indexCount, remap);

        float[] componentErrors =
                new float
                        [componentCount
                                * 4]; // overallocate for temporary use inside measureComponents
        measureComponents(
                componentErrors, componentCount, components, vertexPositions, vertexCount);

        ErrorState state = new ErrorState();
        int resultCount =
                pruneComponents(
                        result,
                        indexCount,
                        components,
                        componentErrors,
                        componentCount,
                        targetError * targetError,
                        state);

        return resultCount;
    }

    /** Reduces a point set to representative indices, optionally considering RGB colors. */
    public static int simplifyPoints(
            int[] destination,
            float[] vertexPositionsData,
            int vertexCount,
            int vertexPositionsStride,
            float[] vertexColors,
            int vertexColorsStride,
            float colorWeight,
            int targetVertexCount) {

        Checks.positions(vertexPositionsData, vertexCount, vertexPositionsStride);
        if (vertexColors != null) {
            Checks.positions(vertexColors, vertexCount, vertexColorsStride);
        }
        require(
                targetVertexCount >= 0
                        && targetVertexCount <= vertexCount
                        && destination.length >= targetVertexCount,
                "Invalid point simplification target");

        int targetCellCount = targetVertexCount;

        if (targetCellCount == 0) return 0;

        Vector3[] vertexPositions = new Vector3[vertexCount];
        rescalePositions(
                vertexPositions,
                vertexPositionsData,
                vertexCount,
                vertexPositionsStride,
                null,
                null);

        // find the optimal grid size using guided binary search

        int[] vertexIds = new int[vertexCount];

        int tableSize = VertexRemap.hashBuckets(vertexCount);
        int[] table = new int[tableSize];

        int kInterpolationPasses = 5;

        // invariant: # of vertices in minGrid <= targetCount
        int minGrid = 0;
        int maxGrid = 1025;
        int minVertices = 0;
        int maxVertices = vertexCount;

        // instead of starting in the middle, let's guess as to what the answer might be! surface
        // point count usually grows as a square of grid size...
        int nextGridSize = (int) (sqrt(targetCellCount) + .5f);

        for (int pass = 0; pass < 10 + kInterpolationPasses; ++pass) {
            assert minVertices < targetVertexCount;
            assert maxGrid - minGrid > 1;

            // we clamp the prediction of the grid size to make sure that the search converges
            int gridSize = nextGridSize;
            gridSize =
                    (gridSize <= minGrid)
                            ? minGrid + 1
                            : (gridSize >= maxGrid ? maxGrid - 1 : gridSize);

            computeVertexIds(vertexIds, vertexPositions, null, vertexCount, gridSize);
            int vertices = countVertexCells(table, tableSize, vertexIds, vertexCount);

            float tip =
                    interpolate(
                            (float) (targetVertexCount),
                            (float) (minGrid),
                            (float) (minVertices),
                            (float) (gridSize),
                            (float) (vertices),
                            (float) (maxGrid),
                            (float) (maxVertices));

            if (vertices <= targetVertexCount) {
                minGrid = gridSize;
                minVertices = vertices;
            } else {
                maxGrid = gridSize;
                maxVertices = vertices;
            }

            if (vertices == targetVertexCount || maxGrid - minGrid <= 1) break;

            // we start by using interpolation search - it usually converges faster
            // however, interpolation search has a worst case of O(N) so we switch to binary search
            // after a few iterations which converges in O(logN)
            nextGridSize =
                    (pass < kInterpolationPasses) ? (int) (tip + 0.5f) : (minGrid + maxGrid) / 2;
        }

        if (minVertices == 0) return 0;

        // build vertex->cell association by mapping all vertices with the same quantized position
        // to the same cell
        int[] vertexCells = new int[vertexCount];

        computeVertexIds(vertexIds, vertexPositions, null, vertexCount, minGrid);
        int cellCount = fillVertexCells(table, tableSize, vertexCells, vertexIds, vertexCount);

        // accumulate points into a reservoir for each target cell
        Reservoir[] cellReservoirs = createReservoirs(cellCount);

        fillCellReservoirs(
                cellReservoirs,
                cellCount,
                vertexPositions,
                vertexColors,
                vertexColorsStride,
                vertexCount,
                vertexCells);

        // for each target cell, find the vertex with the minimal error
        int[] cellRemap = new int[cellCount];
        float[] cellErrors = new float[cellCount];

        // we scale the color weight to bring it to the same scale as position so that error
        // addition makes sense
        float colorWeightScaled = colorWeight * (minGrid == 1 ? 1.f : 1.f / (minGrid - 1));

        fillCellRemap(
                cellRemap,
                cellErrors,
                cellCount,
                vertexCells,
                cellReservoirs,
                vertexPositions,
                vertexColors,
                vertexColorsStride,
                colorWeightScaled * colorWeightScaled,
                vertexCount);

        // copy results to the output
        assert cellCount <= targetVertexCount;
        System.arraycopy(cellRemap, 0, destination, 0, cellCount);

        return cellCount;
    }

    /** Returns the mesh scale for converting relative simplification errors to absolute errors. */
    public static float simplifyScale(
            float[] vertexPositions, int vertexCount, int vertexPositionsStride) {

        int stride = Checks.positions(vertexPositions, vertexCount, vertexPositionsStride);
        return SpatialOrder.computeBounds(
                vertexPositions, vertexCount, stride, new float[3], new float[3]);
    }
}
