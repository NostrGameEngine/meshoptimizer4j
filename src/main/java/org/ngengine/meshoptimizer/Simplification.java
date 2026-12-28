package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;
import java.util.BitSet;

/**
 * Topology-aware quadric edge collapse and connected-component simplification.
 */
public final strictfp class Simplification {
    /**
     * Preserves topological borders.
     */
    public static final int LOCK_BORDER = 1;

    /**
     * Operates on the indexed subset.
     */
    public static final int SPARSE = 1 << 1;

    /**
     * Uses absolute error units.
     */
    public static final int ERROR_ABSOLUTE = 1 << 2;

    /**
     * Prunes disconnected components.
     */
    public static final int PRUNE = 1 << 3;

    /**
     * Promotes even triangle sizes and shapes.
     */
    public static final int REGULARIZE = 1 << 4;

    /**
     * Allows collapses at unprotected attribute discontinuities.
     */
    public static final int PERMISSIVE = 1 << 5;

    /**
     * Promotes even triangle sizes with a smaller regularization weight.
     */
    public static final int REGULARIZE_LIGHT = 1 << 6;

    /**
     * Preserves folds between opposite-facing triangles.
     */
    public static final int PRESERVE_FOLDS = 1 << 7;

    /**
     * Clamps attribute error.
     */
    public static final int ERROR_CLAMPED = 1 << 8;

    /**
     * Prevents a vertex from moving.
     */
    public static final int VERTEX_LOCK = 1;

    /**
     * Protects a discontinuity when using permissive mode.
     */
    public static final int VERTEX_PROTECT = 1 << 1;

    /**
     * Increases the chance that the vertex is preserved.
     */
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
    private static final int INTERPOLATION_PASSES = 5;
    // Each seam contributes two directed edges.
    private static final float SEAM_WEIGHT = 0.5f;
    private static final float BORDER_WEIGHT = 10.0f;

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
        private float result;
        private float vertex;
        private float nextComponent;
    }

    private static final class EdgeAdjacency {
        private final int[] offsets;
        private final int[] next;
        private final int[] previous;

        private EdgeAdjacency(int indexCount, int vertexCount) {
            offsets = new int[vertexCount + 1];
            next = new int[indexCount];
            previous = new int[indexCount];
        }

        private void update(int[] indices, int indexCount, int vertexCount, int[] remap) {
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
                int a = indices[i];
                int b = indices[i + 1];
                int c = indices[i + 2];
                if (remap != null) {
                    a = remap[a];
                    b = remap[b];
                    c = remap[c];
                }
                int ai = offsets[a + 1]++;
                int bi = offsets[b + 1]++;
                final int ci = offsets[c + 1]++;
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

        for (int i = 0; i < count; ++i) {
            if (adjacency.next[edgeOffset + i] == b) {
                return true;
            }
        }

        return false;
    }

    private static boolean hasEdge(
            EdgeAdjacency adjacency, int a, int b, int[] remap, int[] wedge) {
        int v = a;

        do {
            int count = adjacency.offsets[v + 1] - adjacency.offsets[v];
            int edgeOffset = adjacency.offsets[v];

            for (int i = 0; i < count; ++i) {
                if (remap[adjacency.next[edgeOffset + i]] == remap[b]) {
                    return true;
                }
            }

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
        int[] incoming = loopback;
        int[] outgoing = loop;

        for (int i = 0; i < vertexCount; ++i) {
            int vertex = i;

            int count = adjacency.offsets[vertex + 1] - adjacency.offsets[vertex];
            int edgeOffset = adjacency.offsets[vertex];

            for (int j = 0; j < count; ++j) {
                int target = adjacency.next[edgeOffset + j];

                if (target == vertex) {
                    // A self-edge can hide an open edge on an adjacent triangle. Mark both
                    // directions as ambiguous so the vertex cannot be classified as manifold.
                    outgoing[vertex] = vertex;
                    incoming[vertex] = vertex;
                } else if (!hasEdge(adjacency, target, vertex)) {
                    incoming[target] = (incoming[target] == -1) ? vertex : target;
                    outgoing[vertex] = (outgoing[vertex] == -1) ? target : vertex;
                }
            }
        }

        for (int i = 0; i < vertexCount; ++i) {
            if (remap[i] == i) {
                if (wedge[i] == i) {
                    // no attribute seam, need to check if it's manifold
                    int incomingVertex = incoming[i];
                    int outgoingVertex = outgoing[i];

                    // No open edges usually means manifold. This heuristic can miss cases
                    // where four triangles share one edge.
                    if (incomingVertex == -1 && outgoingVertex == -1) {
                        result[i] = MANIFOLD;
                    } else if (incomingVertex != -1
                            && outgoingVertex != -1
                            && remap[incomingVertex] == remap[outgoingVertex]
                            && incomingVertex != i) {
                        // A half-seam connects to both copies of a seam vertex. Treat it as
                        // a seam so that the full seam can collapse onto it.
                        result[i] = SEAM;
                    } else if (incomingVertex != i && outgoingVertex != i) {
                        result[i] = BORDER;
                    } else {
                        result[i] = LOCKED;
                    }
                } else if (wedge[wedge[i]] == i) {
                    // attribute seam; need to distinguish between Seam and Locked
                    int w = wedge[i];
                    int incomingVertex = incoming[i];
                    int outgoingVertex = outgoing[i];
                    int incomingWedge = incoming[w];
                    int outgoingWedge = outgoing[w];

                    // seam should have one open half-edge for each vertex, and the edges need to
                    // "connect" - point to the same vertex post-remap
                    if (incomingVertex != -1
                            && incomingVertex != i
                            && outgoingVertex != -1
                            && outgoingVertex != i
                            && incomingWedge != -1
                            && incomingWedge != w
                            && outgoingWedge != -1
                            && outgoingWedge != w
                            && remap[incomingVertex] == remap[outgoingWedge]
                            && remap[outgoingVertex] == remap[incomingWedge]
                            && remap[incomingVertex] != remap[outgoingVertex]) {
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

        if ((options & PERMISSIVE) != 0) {
            for (int i = 0; i < vertexCount; ++i) {
                if (result[i] == SEAM || result[i] == LOCKED) {
                    if (remap[i] != i) {
                        // only process primary vertices; wedges will be updated to match the
                        // primary vertex
                        result[i] = result[remap[i]];
                        continue;
                    }

                    int v = i;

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

                        for (int j = 0; j < count; ++j) {
                            border |=
                                    !hasEdge(
                                            adjacency,
                                            adjacency.next[edgeOffset + j],
                                            v,
                                            remap,
                                            wedge);
                        }
                        v = wedge[v];
                    } while (v != i);

                    // border vertices with attribute discontinuities can only collapse along the
                    // border, so they need a separate tagging
                    result[i] = protect ? result[i] : (border ? FRINGE : COMPLEX);
                }
            }
        }

        if (vertexLock != null) {
            // vertexLock may lock any wedge, not just the primary vertex, so we need to lock the
            // primary vertex and relock any wedges
            for (int i = 0; i < vertexCount; ++i) {
                int ri = sparseRemap != null ? sparseRemap[i] : i;

                if ((vertexLock[ri] & VERTEX_LOCK) != 0) {
                    result[remap[i]] = LOCKED;
                }
            }

            for (int i = 0; i < vertexCount; ++i) {
                if (result[remap[i]] == LOCKED) {
                    result[i] = LOCKED;
                }
            }
        }

        if ((options & LOCK_BORDER) != 0) {
            for (int i = 0; i < vertexCount; ++i) {
                if (result[i] == BORDER || result[i] == FRINGE) {
                    result[i] = LOCKED;
                }
            }
        }
    }

    private static final class Vector3 {
        private float vx;
        private float vy;
        private float vz;

        private Vector3(float x, float y, float z) {
            this.vx = x;
            this.vy = y;
            this.vz = z;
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
            int ri = sparseRemap != null ? sparseRemap[i] : i;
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

        float extent = 0.0f;

        extent = (maxv[0] - minv[0]) < extent ? extent : (maxv[0] - minv[0]);
        extent = (maxv[1] - minv[1]) < extent ? extent : (maxv[1] - minv[1]);
        extent = (maxv[2] - minv[2]) < extent ? extent : (maxv[2] - minv[2]);

        if (result != null) {
            float scale = extent == 0 ? 0.0f : 1.0f / extent;

            for (int i = 0; i < vertexCount; ++i) {
                result[i].vx = (result[i].vx - minv[0]) * scale;
                result[i].vy = (result[i].vy - minv[1]) * scale;
                result[i].vz = (result[i].vz - minv[2]) * scale;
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
            int ri = sparseRemap != null ? sparseRemap[i] : i;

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
            if (vertexUpdate[i] == 0) {
                continue;
            }

            int ri = sparseRemap != null ? sparseRemap[i] : i;

            // updating externally locked vertices is not allowed
            if (vertexLock != null && (vertexLock[ri] & VERTEX_LOCK) != 0) {
                continue;
            }

            // moving locked vertices may result in floating point drift
            if (vertexKind[i] != LOCKED) {
                Vector3 p = vertexPositions[i];
                int offset = ri * vertexPositionsStrideFloat;

                vertexPositionsData[offset + 0] = p.vx * vertexScale + vertexOffset[0];
                vertexPositionsData[offset + 1] = p.vy * vertexScale + vertexOffset[1];
                vertexPositionsData[offset + 2] = p.vz * vertexScale + vertexOffset[2];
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
        // Coefficients of the symmetric quadratic form p^T A p + 2 b^T p + c.
        private float a00;
        private float a11;
        private float a22;
        private float a10;
        private float a20;
        private float a21;
        private float b0;
        private float b1;
        private float b2;
        private float constant;
        private float weight;

        private Quadric() {}

        private Quadric(Quadric from) {
            a00 = from.a00;
            a11 = from.a11;
            a22 = from.a22;
            a10 = from.a10;
            a20 = from.a20;
            a21 = from.a21;
            b0 = from.b0;
            b1 = from.b1;
            b2 = from.b2;
            constant = from.constant;
            weight = from.weight;
        }

        private void clear() {
            a00 = 0f;
            a11 = 0f;
            a22 = 0f;
            a10 = 0f;
            a20 = 0f;
            a21 = 0f;
            b0 = 0f;
            b1 = 0f;
            b2 = 0f;
            constant = 0f;
            weight = 0f;
        }
    }

    private static final class QuadricGrad {
        // gx*x + gy*y + gz*z + gw
        private float gx;
        private float gy;
        private float gz;
        private float gw;
    }

    private static final class Collapse {
        private int v0;
        private int v1;
        private boolean bidi;
        private float error;

        private void set(int v0, int v1, boolean bidi) {
            this.v0 = v0;
            this.v1 = v1;
            this.bidi = bidi;
        }
    }

    private static float normalize(Vector3 v) {
        float length = sqrt(v.vx * v.vx + v.vy * v.vy + v.vz * v.vz);

        if (length > 0) {
            v.vx /= length;
            v.vy /= length;
            v.vz /= length;
        }

        return length;
    }

    private static void quadricAdd(Quadric quadric, Quadric other) {
        quadric.a00 += other.a00;
        quadric.a11 += other.a11;
        quadric.a22 += other.a22;
        quadric.a10 += other.a10;
        quadric.a20 += other.a20;
        quadric.a21 += other.a21;
        quadric.b0 += other.b0;
        quadric.b1 += other.b1;
        quadric.b2 += other.b2;
        quadric.constant += other.constant;
        quadric.weight += other.weight;
    }

    private static void quadricAdd(QuadricGrad gradient, QuadricGrad other) {
        gradient.gx += other.gx;
        gradient.gy += other.gy;
        gradient.gz += other.gz;
        gradient.gw += other.gw;
    }

    private static void quadricAdd(
            QuadricGrad[] gradients,
            int target,
            QuadricGrad[] otherGradients,
            int source,
            int attributeCount) {
        for (int k = 0; k < attributeCount; ++k) {
            quadricAdd(gradients[target + k], otherGradients[source + k]);
        }
    }

    private static float quadricEval(Quadric quadric, Vector3 v) {
        float rx = (quadric.b0 + quadric.a10 * v.vy) * 2.0f;
        float ry = (quadric.b1 + quadric.a21 * v.vz) * 2.0f;
        float rz = (quadric.b2 + quadric.a20 * v.vx) * 2.0f;

        rx += quadric.a00 * v.vx;
        ry += quadric.a11 * v.vy;
        rz += quadric.a22 * v.vz;

        return quadric.constant + rx * v.vx + ry * v.vy + rz * v.vz;
    }

    private static float quadricError(Quadric quadric, Vector3 v) {
        float r = quadricEval(quadric, v);
        float s = quadric.weight == 0.0f ? 0.0f : 1.0f / quadric.weight;

        return Math.abs(r) * s;
    }

    private static float quadricError(
            Quadric quadric,
            QuadricGrad[] gradients,
            int gradientOffset,
            int attributeCount,
            Vector3 v,
            float[] va,
            int attributeOffset,
            boolean clamped) {
        float r = quadricEval(quadric, v);

        // see quadricFromAttributes for general derivation; here we need to add the parts of
        // (eval(pos) - attr)^2 that depend on attr
        for (int k = 0; k < attributeCount; ++k) {
            float a = va[attributeOffset + k];
            float g =
                    v.vx * gradients[gradientOffset + k].gx
                            + v.vy * gradients[gradientOffset + k].gy
                            + v.vz * gradients[gradientOffset + k].gz
                            + gradients[gradientOffset + k].gw;

            r += a * (a * quadric.weight - 2 * g);
        }

        // note: unlike position error, we do not normalize by quadric.weight to retain edge scaling as
        // described in quadricFromAttributes
        // we do support clamping, with the error limited to the cumulative weight (= area), which
        // makes perceptual error map to position error more closely
        float e = Math.abs(r);
        return clamped ? (e < quadric.weight ? e : quadric.weight) : e;
    }

    private static void quadricFromPlane(Quadric quadric, float a, float b, float c, float d, float w) {
        float aw = a * w;
        float bw = b * w;
        float cw = c * w;
        final float dw = d * w;

        quadric.a00 = a * aw;
        quadric.a11 = b * bw;
        quadric.a22 = c * cw;
        quadric.a10 = a * bw;
        quadric.a20 = a * cw;
        quadric.a21 = b * cw;
        quadric.b0 = a * dw;
        quadric.b1 = b * dw;
        quadric.b2 = c * dw;
        quadric.constant = d * dw;
        quadric.weight = w;
    }

    private static void quadricFromPoint(Quadric quadric, float x, float y, float z, float w) {
        quadric.a00 = quadric.a11 = quadric.a22 = w;
        quadric.a10 = quadric.a20 = quadric.a21 = 0;
        quadric.b0 = -x * w;
        quadric.b1 = -y * w;
        quadric.b2 = -z * w;
        quadric.constant = (x * x + y * y + z * z) * w;
        quadric.weight = w;
    }

    private static void quadricFromTriangle(
            Quadric quadric, Vector3 p0, Vector3 p1, Vector3 p2, float weight) {
        Vector3 p10 = new Vector3(p1.vx - p0.vx, p1.vy - p0.vy, p1.vz - p0.vz);
        Vector3 p20 = new Vector3(p2.vx - p0.vx, p2.vy - p0.vy, p2.vz - p0.vz);

        // normal = cross(p1 - p0, p2 - p0)
        Vector3 normal =
                new Vector3(
                        p10.vy * p20.vz - p10.vz * p20.vy,
                        p10.vz * p20.vx - p10.vx * p20.vz,
                        p10.vx * p20.vy - p10.vy * p20.vx);
        float area = normalize(normal);

        float distance = normal.vx * p0.vx + normal.vy * p0.vy + normal.vz * p0.vz;

        // we use sqrt(area) so that the error is scaled linearly; this tends to improve silhouettes
        quadricFromPlane(quadric, normal.vx, normal.vy, normal.vz, -distance, sqrt(area) * weight);
    }

    private static void quadricFromTriangleEdge(
            Quadric quadric, Vector3 p0, Vector3 p1, Vector3 p2, float weight) {
        Vector3 p10 = new Vector3(p1.vx - p0.vx, p1.vy - p0.vy, p1.vz - p0.vz);

        // edge length; keep squared length around for projection correction
        float lengthSquared = p10.vx * p10.vx + p10.vy * p10.vy + p10.vz * p10.vz;
        float length = sqrt(lengthSquared);

        // p20p = length of projection of p2-p0 onto p1-p0; note that p10 is unnormalized so we need
        // to correct it later
        Vector3 p20 = new Vector3(p2.vx - p0.vx, p2.vy - p0.vy, p2.vz - p0.vz);
        float p20p = p20.vx * p10.vx + p20.vy * p10.vy + p20.vz * p10.vz;

        // perp = perpendicular vector from p2 to line segment p1-p0
        // note: since p10 is unnormalized we need to correct the projection; we scale p20 instead
        // to take advantage of normalize below
        Vector3 perp =
                new Vector3(
                        p20.vx * lengthSquared - p10.vx * p20p,
                        p20.vy * lengthSquared - p10.vy * p20p,
                        p20.vz * lengthSquared - p10.vz * p20p);
        normalize(perp);

        float distance = perp.vx * p0.vx + perp.vy * p0.vy + perp.vz * p0.vz;

        // note: the weight is scaled linearly with edge length; this has to match the triangle
        // weight
        quadricFromPlane(quadric, perp.vx, perp.vy, perp.vz, -distance, length * weight);
    }

    private static void quadricFromAttributes(
            Quadric quadric,
            QuadricGrad[] gradients,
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
        // eval(pos) = pos.vx * gx + pos.vy * gy + pos.vz * gz + gw
        // where gx/gy/gz/gw are gradients
        Vector3 p10 = new Vector3(p1.vx - p0.vx, p1.vy - p0.vy, p1.vz - p0.vz);
        Vector3 p20 = new Vector3(p2.vx - p0.vx, p2.vy - p0.vy, p2.vz - p0.vz);

        // normal = cross(p1 - p0, p2 - p0)
        Vector3 normal =
                new Vector3(
                        p10.vy * p20.vz - p10.vz * p20.vy,
                        p10.vz * p20.vx - p10.vx * p20.vz,
                        p10.vx * p20.vy - p10.vy * p20.vx);
        float area = sqrt(normal.vx * normal.vx + normal.vy * normal.vy + normal.vz * normal.vz) * 0.5f;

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
        float d00 = v0.vx * v0.vx + v0.vy * v0.vy + v0.vz * v0.vz;
        float d01 = v0.vx * v1.vx + v0.vy * v1.vy + v0.vz * v1.vz;
        float d11 = v1.vx * v1.vx + v1.vy * v1.vy + v1.vz * v1.vz;
        float denom = d00 * d11 - d01 * d01;
        float denomr = denom == 0 ? 0.0f : 1.0f / denom;

        // precompute gradient factors
        // these are derived by directly computing derivative of eval(pos) = a0 * u + a1 * v + a2 *
        // w and factoring out expressions that are shared between attributes
        float gx1 = (d11 * v0.vx - d01 * v1.vx) * denomr;
        float gx2 = (d00 * v1.vx - d01 * v0.vx) * denomr;
        float gy1 = (d11 * v0.vy - d01 * v1.vy) * denomr;
        float gy2 = (d00 * v1.vy - d01 * v0.vy) * denomr;
        float gz1 = (d11 * v0.vz - d01 * v1.vz) * denomr;
        float gz2 = (d00 * v1.vz - d01 * v0.vz) * denomr;

        quadric.clear();

        quadric.weight = w;

        for (int k = 0; k < attributeCount; ++k) {
            float a0 = attributes[offset0 + k];
            float a1 = attributes[offset1 + k];
            float a2 = attributes[offset2 + k];

            // compute gradient of eval(pos) for x/y/z/w
            // the formulas below are obtained by directly computing derivative of eval(pos) = a0 *
            // u + a1 * v + a2 * w
            float gx = gx1 * (a1 - a0) + gx2 * (a2 - a0);
            float gy = gy1 * (a1 - a0) + gy2 * (a2 - a0);
            float gz = gz1 * (a1 - a0) + gz2 * (a2 - a0);
            final float gw = a0 - p0.vx * gx - p0.vy * gy - p0.vz * gz;

            // quadric encodes (eval(pos)-attr)^2; this means that the resulting expansion needs to
            // compute, for example, pos.vx * pos.vy * K
            // since quadrics already encode factors for pos.vx * pos.vy, we can accumulate almost
            // everything in basic quadric fields
            // note: for simplicity we scale all factors by weight here instead of outside the loop
            quadric.a00 += w * (gx * gx);
            quadric.a11 += w * (gy * gy);
            quadric.a22 += w * (gz * gz);

            quadric.a10 += w * (gy * gx);
            quadric.a20 += w * (gz * gx);
            quadric.a21 += w * (gz * gy);

            quadric.b0 += w * (gx * gw);
            quadric.b1 += w * (gy * gw);
            quadric.b2 += w * (gz * gw);

            quadric.constant += w * (gw * gw);

            // the only remaining sum components are ones that depend on attr; these will be added
            // during error evaluation, see quadricError
            gradients[k].gx = w * gx;
            gradients[k].gy = w * gy;
            gradients[k].gz = w * gz;
            gradients[k].gw = w * gw;
        }
    }

    private static void quadricVolumeGradient(QuadricGrad gradient, Vector3 p0, Vector3 p1, Vector3 p2) {
        Vector3 p10 = new Vector3(p1.vx - p0.vx, p1.vy - p0.vy, p1.vz - p0.vz);
        Vector3 p20 = new Vector3(p2.vx - p0.vx, p2.vy - p0.vy, p2.vz - p0.vz);

        // normal = cross(p1 - p0, p2 - p0)
        Vector3 normal =
                new Vector3(
                        p10.vy * p20.vz - p10.vz * p20.vy,
                        p10.vz * p20.vx - p10.vx * p20.vz,
                        p10.vx * p20.vy - p10.vy * p20.vx);
        float area = normalize(normal) * 0.5f;

        gradient.gx = normal.vx * area;
        gradient.gy = normal.vy * area;
        gradient.gz = normal.vz * area;
        gradient.gw = (-p0.vx * normal.vx - p0.vy * normal.vy - p0.vz * normal.vz) * area;
    }

    private static boolean quadricSolve(Vector3 p, Quadric quadric, QuadricGrad volumeGradient) {
        // solve A*p = -b where A is the quadric matrix and b is the linear term
        float a00 = quadric.a00;
        float a11 = quadric.a11;
        float a22 = quadric.a22;
        float a10 = quadric.a10;
        float a20 = quadric.a20;
        float a21 = quadric.a21;
        float x0 = -quadric.b0;
        float x1 = -quadric.b1;
        float x2 = -quadric.b2;

        float eps = 1e-6f * quadric.weight;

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

        // augment system with linear constraint volumeGradient using Lagrange multiplier
        float a30 = volumeGradient.gx;
        float a31 = volumeGradient.gy;
        float a32 = volumeGradient.gz;
        float x3 = -volumeGradient.gw;

        float l30 = a30 / d0;
        float dl31 = a31 - a30 * l10;
        float l31 = dl31 / d1;
        float dl32 = a32 - a30 * l20 - dl31 * l21;
        float l32 = dl32 / d2;
        float d3 = 0.0f - a30 * l30 - dl31 * l31 - dl32 * l32;

        float y3 = x3 - l30 * y0 - l31 * y1 - l32 * y2;
        float z3 =
                Math.abs(d3) > eps ? y3 / d3 : 0.0f; // if d3 is zero, we can ignore the constraint

        // substitute L^T*p = z
        float lambda = z3;
        float pz = z2 - l32 * lambda;
        float py = z1 - l21 * pz - l31 * lambda;
        float px = z0 - l10 * py - l20 * pz - l30 * lambda;

        p.vx = px;
        p.vy = py;
        p.vz = pz;

        return Math.abs(d0) > eps && Math.abs(d1) > eps && Math.abs(d2) > eps;
    }

    private static void quadricReduceAttributes(
            Quadric quadric,
            Quadric attributeQuadric,
            QuadricGrad[] gradients,
            int gradientOffset,
            int attributeCount) {
        // update vertex quadric with attribute quadric; multiply by vertex weight to minimize
        // normalized error
        quadric.a00 += attributeQuadric.a00 * quadric.weight;
        quadric.a11 += attributeQuadric.a11 * quadric.weight;
        quadric.a22 += attributeQuadric.a22 * quadric.weight;
        quadric.a10 += attributeQuadric.a10 * quadric.weight;
        quadric.a20 += attributeQuadric.a20 * quadric.weight;
        quadric.a21 += attributeQuadric.a21 * quadric.weight;
        quadric.b0 += attributeQuadric.b0 * quadric.weight;
        quadric.b1 += attributeQuadric.b1 * quadric.weight;
        quadric.b2 += attributeQuadric.b2 * quadric.weight;

        float iaw = attributeQuadric.weight == 0 ? 0.0f : quadric.weight / attributeQuadric.weight;

        // update linear system based on attribute gradients (BB^T/a)
        for (int k = 0; k < attributeCount; ++k) {
            QuadricGrad g = gradients[gradientOffset + k];

            quadric.a00 -= (g.gx * g.gx) * iaw;
            quadric.a11 -= (g.gy * g.gy) * iaw;
            quadric.a22 -= (g.gz * g.gz) * iaw;
            quadric.a10 -= (g.gx * g.gy) * iaw;
            quadric.a20 -= (g.gx * g.gz) * iaw;
            quadric.a21 -= (g.gy * g.gz) * iaw;

            quadric.b0 -= (g.gx * g.gw) * iaw;
            quadric.b1 -= (g.gy * g.gw) * iaw;
            quadric.b2 -= (g.gz * g.gw) * iaw;
        }
    }

    private static void fillFaceQuadrics(
            Quadric[] vertexQuadrics,
            QuadricGrad[] volumeGradients,
            int[] indices,
            int indexCount,
            Vector3[] vertexPositions,
            int[] remap) {
        Quadric quadric = new Quadric();
        QuadricGrad volumeGradient = new QuadricGrad();
        for (int i = 0; i < indexCount; i += 3) {
            int i0 = indices[i + 0];
            int i1 = indices[i + 1];
            int i2 = indices[i + 2];

            quadricFromTriangle(
                    quadric, vertexPositions[i0], vertexPositions[i1], vertexPositions[i2], 1.0f);

            quadricAdd(vertexQuadrics[remap[i0]], quadric);
            quadricAdd(vertexQuadrics[remap[i1]], quadric);
            quadricAdd(vertexQuadrics[remap[i2]], quadric);

            if (volumeGradients != null) {
                quadricVolumeGradient(
                        volumeGradient, vertexPositions[i0], vertexPositions[i1], vertexPositions[i2]);

                quadricAdd(volumeGradients[remap[i0]], volumeGradient);
                quadricAdd(volumeGradients[remap[i1]], volumeGradient);
                quadricAdd(volumeGradients[remap[i2]], volumeGradient);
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
        Quadric quadric = new Quadric();
        // by default, we use a very small weight to improve triangulation and numerical stability
        // without affecting the shape or error
        float factor =
                ((options & REGULARIZE_LIGHT) != 0)
                        ? 1e-2f
                        : (((options & REGULARIZE) != 0) ? 1e-1f : 1e-7f);

        for (int i = 0; i < vertexCount; ++i) {
            if (remap[i] != i) {
                continue;
            }

            // increase regularization weight for vertices marked as priority; for now we only
            // examine the primary vertex
            int ri = sparseRemap != null ? sparseRemap[i] : i;
            boolean priority = vertexLock != null && (vertexLock[ri] & VERTEX_PRIORITY) != 0;

            Vector3 p = vertexPositions[i];
            float w = vertexQuadrics[i].weight * (priority ? 1.0f : factor);

            quadricFromPoint(quadric, p.vx, p.vy, p.vz, w);

            quadricAdd(vertexQuadrics[i], quadric);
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
        Quadric quadric = new Quadric();
        Quadric triangleQuadric = new Quadric();
        for (int i = 0; i < indexCount; i += 3) {

            for (int e = 0; e < 3; ++e) {
                int i0 = indices[i + e];
                int i1 = indices[i + NEXT[e]];

                int k0 = vertexKind[i0];
                int k1 = vertexKind[i1];

                // early out: manifold vertices never lie on a border
                if (k0 == MANIFOLD || k1 == MANIFOLD) {
                    continue;
                }

                // one of the vertices must be border/seam/fringe; additional checks help validate
                // the border
                if (k0 != BORDER
                        && k0 != SEAM
                        && k0 != FRINGE
                        && k1 != BORDER
                        && k1 != SEAM
                        && k1 != FRINGE) {
                    continue;
                }

                // if i0/i1 are border/seam we check if they are on the same edge loop
                // note that we need to add the error even for edges that connect e.g. border &
                // locked
                // if we don't do that, the adjacent border->border edge won't have correct errors
                // for corners
                if ((k0 == BORDER || k0 == SEAM) && loop[i0] != i1) {
                    continue;
                }

                if ((k1 == BORDER || k1 == SEAM) && loopback[i1] != i0) {
                    continue;
                }

                // fringe vertices don't have proper edge loops, so we need to add edge quadrics to
                // fringe-fringe or fringe-locked edges
                // note that border-fringe edges are still processed, guarded by the loop check
                // above
                if ((k0 == FRINGE || k1 == FRINGE) && (k0 == COMPLEX || k1 == COMPLEX)) {
                    continue;
                }

                int i2 = indices[i + NEXT[e + 1]];

                // we try hard to maintain border edge geometry; seam edges can move more freely
                // due to topological restrictions on collapses, seam quadrics slightly improve
                // collapse structure but aren't critical
                float edgeWeight = (k0 == SEAM || k1 == SEAM) ? SEAM_WEIGHT : BORDER_WEIGHT;

                quadricFromTriangleEdge(
                        quadric,
                        vertexPositions[i0],
                        vertexPositions[i1],
                        vertexPositions[i2],
                        edgeWeight);

                quadricFromTriangle(
                        triangleQuadric,
                        vertexPositions[i0],
                        vertexPositions[i1],
                        vertexPositions[i2],
                        edgeWeight);

                // mix edge quadric with triangle quadric to stabilize collapses in both directions;
                // both quadrics inherit edge weight so that their error is added
                triangleQuadric.weight = 0;
                quadricAdd(quadric, triangleQuadric);

                quadricAdd(vertexQuadrics[remap[i0]], quadric);
                quadricAdd(vertexQuadrics[remap[i1]], quadric);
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

            for (int i = 0; i < count; ++i) {
                if (remap[adjacency.next[edgeOffset + i]] == remap[b]) {
                    r = (r == -1) ? adjacency.previous[edgeOffset + i] : a;
                }
            }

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
        Quadric quadric = new Quadric();
        Quadric oppositeQuadric = new Quadric();
        for (int i0 = 0; i0 < vertexCount; ++i0) {
            for (int i = adjacency.offsets[i0]; i < adjacency.offsets[i0 + 1]; ++i) {
                int i1 = adjacency.next[i];
                int i2 = adjacency.previous[i];

                // since we only process paired edges each edge should occur twice; skip redundant
                // edges
                if (remap[i1] > remap[i0]) {
                    continue;
                }

                int i3 = oppositeVertex(adjacency, i1, i0, remap, wedge);

                if (i3 == -1) {
                    continue;
                }

                Vector3 p10 =
                        new Vector3(
                                vertexPositions[i1].vx - vertexPositions[i0].vx,
                                vertexPositions[i1].vy - vertexPositions[i0].vy,
                                vertexPositions[i1].vz - vertexPositions[i0].vz);
                Vector3 p20 =
                        new Vector3(
                                vertexPositions[i2].vx - vertexPositions[i0].vx,
                                vertexPositions[i2].vy - vertexPositions[i0].vy,
                                vertexPositions[i2].vz - vertexPositions[i0].vz);
                Vector3 p30 =
                        new Vector3(
                                vertexPositions[i3].vx - vertexPositions[i0].vx,
                                vertexPositions[i3].vy - vertexPositions[i0].vy,
                                vertexPositions[i3].vz - vertexPositions[i0].vz);

                Vector3 normal =
                        new Vector3(
                                p10.vy * p20.vz - p10.vz * p20.vy,
                                p10.vz * p20.vx - p10.vx * p20.vz,
                                p10.vx * p20.vy - p10.vy * p20.vx);
                Vector3 opposite =
                        new Vector3(
                                p30.vy * p10.vz - p30.vz * p10.vy,
                                p30.vz * p10.vx - p30.vx * p10.vz,
                                p30.vx * p10.vy - p30.vy * p10.vx);
                float nl = sqrt(normal.vx * normal.vx + normal.vy * normal.vy + normal.vz * normal.vz);
                float ol =
                        sqrt(
                                opposite.vx * opposite.vx
                                        + opposite.vy * opposite.vy
                                        + opposite.vz * opposite.vz);

                // identify folds by checking dihedral angle against a somewhat arbitrary ~30 degree
                // cutoff
                if (normal.vx * opposite.vx + normal.vy * opposite.vy + normal.vz * opposite.vz
                        >= -0.85f * nl * ol) {
                    continue;
                }

                // use both triangles for symmetry since we won't visit this edge again
                quadricFromTriangleEdge(
                        quadric, vertexPositions[i0], vertexPositions[i1], vertexPositions[i2], 1.0f);
                quadricFromTriangleEdge(
                        oppositeQuadric, vertexPositions[i0], vertexPositions[i1], vertexPositions[i3], 1.0f);
                quadricAdd(quadric, oppositeQuadric);

                quadricAdd(vertexQuadrics[remap[i0]], quadric);
                quadricAdd(vertexQuadrics[remap[i1]], quadric);
            }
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
        Quadric attributeQuadric = new Quadric();
        QuadricGrad[] gradients = createGradients(attributeCount);
        for (int i = 0; i < indexCount; i += 3) {
            int i0 = indices[i + 0];
            int i1 = indices[i + 1];
            int i2 = indices[i + 2];

            quadricFromAttributes(
                    attributeQuadric,
                    gradients,
                    vertexPositions[i0],
                    vertexPositions[i1],
                    vertexPositions[i2],
                    vertexAttributes,
                    i0 * attributeCount,
                    i1 * attributeCount,
                    i2 * attributeCount,
                    attributeCount);

            quadricAdd(attributeQuadrics[i0], attributeQuadric);
            quadricAdd(attributeQuadrics[i1], attributeQuadric);
            quadricAdd(attributeQuadrics[i2], attributeQuadric);

            quadricAdd(attributeGradients, i0 * attributeCount, gradients, 0, attributeCount);
            quadricAdd(attributeGradients, i1 * attributeCount, gradients, 0, attributeCount);
            quadricAdd(attributeGradients, i2 * attributeCount, gradients, 0, attributeCount);
        }
    }

    // does triangle ABC flip when C is replaced with D?
    private static boolean hasTriangleFlip(Vector3 a, Vector3 b, Vector3 c, Vector3 d) {
        Vector3 eb = new Vector3(b.vx - a.vx, b.vy - a.vy, b.vz - a.vz);
        Vector3 ec = new Vector3(c.vx - a.vx, c.vy - a.vy, c.vz - a.vz);
        Vector3 ed = new Vector3(d.vx - a.vx, d.vy - a.vy, d.vz - a.vz);

        Vector3 nbc =
                new Vector3(
                        eb.vy * ec.vz - eb.vz * ec.vy,
                        eb.vz * ec.vx - eb.vx * ec.vz,
                        eb.vx * ec.vy - eb.vy * ec.vx);
        Vector3 nbd =
                new Vector3(
                        eb.vy * ed.vz - eb.vz * ed.vy,
                        eb.vz * ed.vx - eb.vx * ed.vz,
                        eb.vx * ed.vy - eb.vy * ed.vx);

        float ndp = nbc.vx * nbd.vx + nbc.vy * nbd.vy + nbc.vz * nbd.vz;
        float abc = nbc.vx * nbc.vx + nbc.vy * nbc.vy + nbc.vz * nbc.vz;
        float abd = nbd.vx * nbd.vx + nbd.vy * nbd.vy + nbd.vz * nbd.vz;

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
            if (a == i1 || b == i1 || a == b) {
                continue;
            }

            // early-out when at least one triangle flips due to a collapse
            if (hasTriangleFlip(vertexPositions[a], vertexPositions[b], v0, v1)) {
                return true;
            }
        }

        return false;
    }

    private static boolean hasTriangleFlips(
            EdgeAdjacency adjacency, Vector3[] vertexPositions, int i0, Vector3 v1) {
        Vector3 v0 = vertexPositions[i0];

        int edgeOffset = adjacency.offsets[i0];
        int count = adjacency.offsets[i0 + 1] - adjacency.offsets[i0];

        for (int i = 0; i < count; ++i) {
            int a = adjacency.next[edgeOffset + i];
            int b = adjacency.previous[edgeOffset + i];

            if (hasTriangleFlip(vertexPositions[a], vertexPositions[b], v0, v1)) {
                return true;
            }
        }

        return false;
    }

    private static float getNeighborhoodRadius(
            EdgeAdjacency adjacency, Vector3[] vertexPositions, int i0) {
        Vector3 v0 = vertexPositions[i0];

        int edgeOffset = adjacency.offsets[i0];
        int count = adjacency.offsets[i0 + 1] - adjacency.offsets[i0];

        float result = 0.0f;

        for (int i = 0; i < count; ++i) {
            int a = adjacency.next[edgeOffset + i];
            int b = adjacency.previous[edgeOffset + i];

            Vector3 va = vertexPositions[a];
            Vector3 vb = vertexPositions[b];

            float da =
                    (va.vx - v0.vx) * (va.vx - v0.vx)
                            + (va.vy - v0.vy) * (va.vy - v0.vy)
                            + (va.vz - v0.vz) * (va.vz - v0.vz);
            float db =
                    (vb.vx - v0.vx) * (vb.vx - v0.vx)
                            + (vb.vy - v0.vy) * (vb.vy - v0.vy)
                            + (vb.vz - v0.vz) * (vb.vz - v0.vz);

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
        if (loop[v] != -1 && remap[loop[v]] == r) {
            return loop[v];
        } else if (loopback[v] != -1 && remap[loopback[v]] == r) {
            return loopback[v];
        } else {
            return target;
        }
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
            if (collapseCount + 3 > collapseCapacity) {
                break;
            }

            for (int e = 0; e < 3; ++e) {
                int i0 = indices[i + e];
                int i1 = indices[i + NEXT[e]];

                // this can happen either when input has a zero-length edge, or when we perform
                // collapses for complex
                // topology w/seams and collapse a manifold vertex that connects to both wedges onto
                // one of them
                // we leave edges like this alone since they may be important for preserving mesh
                // integrity
                if (remap[i0] == remap[i1]) {
                    continue;
                }

                int k0 = vertexKind[i0];
                int k1 = vertexKind[i1];

                // the edge has to be collapsible in at least one direction
                if (!(CAN_COLLAPSE[k0][k1] | CAN_COLLAPSE[k1][k0])) {
                    continue;
                }

                // manifold and seam edges should occur twice (i0->i1 and i1->i0) - skip redundant
                // edges
                if (HAS_OPPOSITE[k0][k1] && remap[i1] > remap[i0]) {
                    continue;
                }

                // two vertices are on a border or a seam, but there's no direct edge between them
                // this indicates that they belong to two different edge loops and we should not
                // collapse this edge
                // loop[] and loopback[] track half edges so we only need to check one of them
                if ((k0 == BORDER || k0 == SEAM) && k1 != MANIFOLD && loop[i0] != i1) {
                    continue;
                }
                if ((k1 == BORDER || k1 == SEAM) && k0 != MANIFOLD && loopback[i1] != i0) {
                    continue;
                }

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
                    if (vertexKind[i0] == COMPLEX || vertexKind[i0] == FRINGE) {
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
                    }

                    if ((vertexKind[i1] == COMPLEX || vertexKind[i1] == FRINGE) && bidi) {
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
            histogram[i] = histogramSum;
            histogramSum += count;
        }

        assert histogramSum == collapseCount;

        // compute sort order based on offsets
        for (int i = 0; i < collapseCount; ++i) {
            // skip sign bit since error is non-negative
            int error = Float.floatToRawIntBits(collapses[i].error);
            int key = (error << 1) >>> (32 - sortBits);
            key = key < sortBins ? key : sortBins - 1;

            sortOrder[histogram[key]++] = i;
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

            final int kind = vertexKind[i0];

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
                for (int v = wedge[i0]; v != i0; v = wedge[v]) {
                    collapseRemap[v] = getComplexTarget(v, i1, remap, loop, loopback);
                }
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
            if (collapseRemap[i] == i) {
                continue;
            }

            int i0 = i;
            int i1 = collapseRemap[i];

            int r0 = remap[i0];
            int r1 = remap[i1];

            // ensure we only update vertexQuadrics once: primary vertex must be moved if any wedge
            // is moved
            if (i0 == r0) {
                quadricAdd(vertexQuadrics[r1], vertexQuadrics[r0]);

                if (volumeGradients != null) {
                    quadricAdd(volumeGradients[r1], volumeGradients[r0]);
                }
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
            if (vertexUpdate[i] == 0) {
                continue;
            }

            // moving vertices on an attribute discontinuity may result in extrapolating UV outside
            // of the chart bounds
            // moving vertices on a border requires a stronger edge quadric to preserve the border
            // geometry
            if (vertexKind[i] != MANIFOLD && vertexKind[i] != COMPLEX) {
                continue;
            }

            if (remap[i] != i) {
                vertexPositions[i] = vertexPositions[remap[i]];
                continue;
            }

            Vector3 vp = vertexPositions[i];

            Quadric quadric = new Quadric(vertexQuadrics[i]);
            QuadricGrad volumeGradient = new QuadricGrad();

            // add a point quadric for regularization to stabilize the solution
            Quadric regularizer = new Quadric();
            quadricFromPoint(regularizer, vp.vx, vp.vy, vp.vz, quadric.weight * 1e-4f);
            quadricAdd(quadric, regularizer);

            if (attributeCount != 0) {
                // optimal point simultaneously minimizes attribute quadrics for all wedges
                int v = i;
                do {
                    quadricReduceAttributes(
                            quadric,
                            attributeQuadrics[v],
                            attributeGradients,
                            v * attributeCount,
                            attributeCount);
                    v = wedge[v];
                } while (v != i);

                // minimizing attribute quadrics results in volume loss so we incorporate volume
                // gradient as a constraint
                if (volumeGradients != null) {
                    volumeGradient = volumeGradients[i];
                }
            }

            Vector3 p = new Vector3(0, 0, 0);
            if (!quadricSolve(p, quadric, volumeGradient)) {
                continue;
            }

            // reject updates that move the vertex too far from its neighborhood
            // this detects and fixes most cases when the quadric is not well-defined
            float nr = getNeighborhoodRadius(adjacency, vertexPositions, i);
            float dp =
                    (p.vx - vp.vx) * (p.vx - vp.vx)
                            + (p.vy - vp.vy) * (p.vy - vp.vy)
                            + (p.vz - vp.vz) * (p.vz - vp.vz);

            if (dp > nr * nr) {
                continue;
            }

            // reject updates that would flip a neighboring triangle, as we do for edge collapse
            if (hasTriangleFlips(adjacency, vertexPositions, i, p)) {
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
            if (vertexUpdate[i] == 0) {
                continue;
            }

            if (remap[i] != i) {
                continue;
            }

            for (int k = 0; k < attributeCount; ++k) {
                int shared = -1;

                // for complex vertices, preserve attribute continuity and use highest weight wedge
                // if values were shared
                if (vertexKind[i] == COMPLEX || vertexKind[i] == FRINGE) {
                    shared = i;

                    for (int v = wedge[i]; v != i; v = wedge[v]) {
                        if (vertexAttributes[v * attributeCount + k]
                                != vertexAttributes[i * attributeCount + k]) {
                            shared = -1;
                        } else if (shared != -1
                                && attributeQuadrics[v].weight > attributeQuadrics[shared].weight) {
                            shared = v;
                        }
                    }
                }

                // update attributes for all wedges
                int v = i;
                do {
                    int r = (shared == -1) ? v : shared;

                    Vector3 p = vertexPositions[i]; // same for all wedges
                    Quadric attributeQuadric = attributeQuadrics[r];
                    QuadricGrad gradient = attributeGradients[r * attributeCount + k];

                    float iw = attributeQuadric.weight == 0 ? 0.0f : 1.0f / attributeQuadric.weight;
                    float av = (gradient.gx * p.vx + gradient.gy * p.vy
                            + gradient.gz * p.vz + gradient.gw) * iw;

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
                if (i == r) {
                    loop[i] = (loop[l] != -1) ? collapseRemap[loop[l]] : -1;
                } else {
                    loop[i] = r;
                }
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
        for (int i = 0; i < vertexCount; ++i) {
            components[i] = i;
        }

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
                if (r0 != r1) {
                    components[r0 < r1 ? r1 : r0] = r0 < r1 ? r0 : r1;
                }
            }
        }

        // make sure each element points to the component root *before* we renumber the components
        for (int i = 0; i < vertexCount; ++i) {
            if (remap[i] == i) {
                components[i] = follow(components, i);
            }
        }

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

            componentErrors[c * 4 + 0] += v.vx;
            componentErrors[c * 4 + 1] += v.vy;
            componentErrors[c * 4 + 2] += v.vz;
            componentErrors[c * 4 + 3] += 1; // weight
        }

        // complete the center computation, and reinitialize [3] as a radius
        for (int i = 0; i < componentCount; ++i) {
            float w = componentErrors[i * 4 + 3];
            float iw = w == 0.0f ? 0.0f : 1.0f / w;

            componentErrors[i * 4 + 0] *= iw;
            componentErrors[i * 4 + 1] *= iw;
            componentErrors[i * 4 + 2] *= iw;
            componentErrors[i * 4 + 3] = 0; // radius
        }

        // compute squared radius for each component
        for (int i = 0; i < vertexCount; ++i) {
            int c = components[i];

            float dx = vertexPositions[i].vx - componentErrors[c * 4 + 0];
            float dy = vertexPositions[i].vy - componentErrors[c * 4 + 1];
            float dz = vertexPositions[i].vz - componentErrors[c * 4 + 2];
            float r = dx * dx + dy * dy + dz * dz;

            componentErrors[c * 4 + 3] =
                    componentErrors[c * 4 + 3] < r ? r : componentErrors[c * 4 + 3];
        }

        // we've used the output buffer as scratch space, so we need to move the results to proper
        // indices
        // note: we keep the squared error to make it match quadric error metric
        for (int i = 0; i < componentCount; ++i) {
            componentErrors[i] = componentErrors[i * 4 + 3];
        }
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
            int v0 = indices[i + 0];
            int v1 = indices[i + 1];
            int v2 = indices[i + 2];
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
        if (result != indices) {
            System.arraycopy(indices, 0, result, 0, indexCount);
        }

        // build an index remap and update indices/vertexCount to minimize the subsequent work
        // note: as a consequence, errors will be computed relative to the subset extent
        int[] sparseRemap = null;
        if ((options & SPARSE) != 0) {
            sparseRemap = buildSparseRemap(result, indexCount);
        }
        if (sparseRemap != null) {
            vertexCount = sparseRemap.length;
        }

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
        final float vertexScale =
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
            for (int i = 0; i < attributeCount; ++i) {
                if (attributeWeights[i] > 0) {
                    attributeRemap[attributesUsed++] = i;
                }
            }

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

        if ((options & PRESERVE_FOLDS) != 0) {
            fillFoldQuadrics(vertexQuadrics, adjacency, vertexPositions, vertexCount, remap, wedge);
        }

        if (attributeCount != 0) {
            fillAttributeQuadrics(
                    attributeQuadrics,
                    attributeGradients,
                    result,
                    indexCount,
                    vertexPositions,
                    vertexAttributes,
                    attributeCount);
        }

        int[] components = null;
        float[] componentErrors = null;
        int componentCount = 0;
        ErrorState state = new ErrorState();

        if ((options & PRUNE) != 0) {
            components = new int[vertexCount];
            componentCount = buildComponents(components, vertexCount, result, indexCount, remap);

            // measureComponents uses four floats per component as temporary storage.
            componentErrors = new float[componentCount * 4];
            measureComponents(
                    componentErrors, componentCount, components, vertexPositions, vertexCount);

            state.nextComponent = Float.MAX_VALUE;
            for (int i = 0; i < componentCount; ++i) {
                state.nextComponent =
                        state.nextComponent > componentErrors[i]
                                ? componentErrors[i]
                                : state.nextComponent;
            }
        }

        int collapseCapacity = boundEdgeCollapses(adjacency, vertexCount, indexCount, vertexKind);

        Collapse[] edgeCollapses = createCollapses(collapseCapacity);
        int[] collapseOrder = new int[collapseCapacity];
        int[] collapseRemap = new int[vertexCount];
        int[] collapseLocked = new int[vertexCount];

        int resultCount = indexCount;

        // targetError input is linear; we need to adjust it to match quadricError units
        float errorScale = ((options & ERROR_ABSOLUTE) != 0) ? vertexScale : 1.0f;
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
            if (edgeCollapseCount == 0) {
                break;
            }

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

            for (int i = 0; i < vertexCount; ++i) {
                collapseRemap[i] = i;
            }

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
            if (collapses == 0) {
                break;
            }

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
                    && state.nextComponent <= state.vertex) {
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
        }

        // at this point, state.nextComponent might be stale: component it references may have been
        // removed through a series of edge collapses
        boolean componentNextStale = true;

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
            float componentMaxError = 0;
            for (int i = 0; i < componentCount; ++i) {
                if (componentErrors[i] > componentMaxError && componentErrors[i] <= componentCutoff) {
                    componentMaxError = componentErrors[i];
                }
            }

            int newCount =
                    pruneComponents(
                            result,
                            resultCount,
                            components,
                            componentErrors,
                            componentCount,
                            componentCutoff,
                            state);
            if (newCount == resultCount && !componentNextStale) {
                break;
            }

            componentNextStale = false; // pruneComponents guarantees next error is up to date
            resultCount = newCount;
            state.result = state.result < componentMaxError ? componentMaxError : state.result;
            state.vertex = state.vertex < componentMaxError ? componentMaxError : state.vertex;
        }

        // if solve is requested, update input buffers destructively from internal data
        if ((options & UPDATE_POSITIONS) != 0) {
            int[] vertexUpdate = collapseLocked; // reuse as scratch space
            Arrays.fill(vertexUpdate, 0);

            // limit quadric solve to vertices that are still used in the result
            for (int i = 0; i < resultCount; ++i) {
                int v = result[i];

                // mark the vertex for finalizeVertices and root vertex for solve*
                vertexUpdate[v] = 1;
                vertexUpdate[remap[v]] = 1;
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

            if (attributeCount != 0) {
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
            }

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
        if (sparseRemap != null) {
            for (int i = 0; i < resultCount; ++i) {
                result[i] = sparseRemap[result[i]];
            }
        }

        // state.result is quadratic; we need to remap it back to linear
        if (outResultError != null) {
            outResultError[0] = sqrt(state.result) * errorScale;
        }

        return resultCount;
    }

    /**
     * Simplifies a triangle list using positional quadrics. The destination must hold the original
     * index count because the error limit or mesh topology may prevent reaching the target.
     * Errors are relative to the mesh scale unless {@link #ERROR_ABSOLUTE} is set.
     *
     * @param outResultError optional array receiving the achieved error at element zero
     * @return the number of indices written to the destination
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
     * Both strides are in bytes. An attribute with a zero weight does not contribute to the error.
     *
     * @return the number of indices written to the destination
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

    /**
     * Simplifies in place and updates positions and attributes of surviving vertices.
     * The surviving indices stay in the original vertex numbering.
     *
     * @return the number of valid entries at the start of the index array
     */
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
        private float posX;
        private float posY;
        private float posZ;
        private float red;
        private float green;
        private float blue;
        private float weight;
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

            int xi = (int) (v.vx * cellScale + 0.5f);
            int yi = (int) (v.vy * cellScale + 0.5f);
            int zi = (int) (v.vz * cellScale + 0.5f);

            if (vertexLock != null && (vertexLock[i] & VERTEX_LOCK) != 0) {
                vertexIds[i] = (1 << 30) | i;
            } else {
                vertexIds[i] = (xi << 20) | (yi << 10) | zi;
            }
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
        Quadric quadric = new Quadric();
        for (int i = 0; i < indexCount; i += 3) {
            int i0 = indices[i + 0];
            int i1 = indices[i + 1];
            int i2 = indices[i + 2];

            int c0 = vertexCells[i0];
            int c1 = vertexCells[i1];
            int c2 = vertexCells[i2];

            boolean singleCell = (c0 == c1) & (c0 == c2);

            quadricFromTriangle(
                    quadric,
                    vertexPositions[i0],
                    vertexPositions[i1],
                    vertexPositions[i2],
                    singleCell ? 3.0f : 1.0f);

            if (singleCell) {
                quadricAdd(cellQuadrics[c0], quadric);
            } else {
                quadricAdd(cellQuadrics[c0], quadric);
                quadricAdd(cellQuadrics[c1], quadric);
                quadricAdd(cellQuadrics[c2], quadric);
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
            Reservoir cellData = cellReservoirs[cell];

            int colorOffset = i * vertexColorsStrideFloat;
            final float red = vertexColors == null ? 0f : vertexColors[colorOffset];
            final float green = vertexColors == null ? 0f : vertexColors[colorOffset + 1];
            final float blue = vertexColors == null ? 0f : vertexColors[colorOffset + 2];

            cellData.posX += v.vx;
            cellData.posY += v.vy;
            cellData.posZ += v.vz;
            cellData.red += red;
            cellData.green += green;
            cellData.blue += blue;
            cellData.weight += 1.0f;
        }

        for (int i = 0; i < cellCount; ++i) {
            Reservoir cellData = cellReservoirs[i];

            float iw = cellData.weight == 0.0f ? 0.0f : 1.0f / cellData.weight;

            cellData.posX *= iw;
            cellData.posY *= iw;
            cellData.posZ *= iw;
            cellData.red *= iw;
            cellData.green *= iw;
            cellData.blue *= iw;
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
            Reservoir cellData = cellReservoirs[cell];

            int colorOffset = i * vertexColorsStrideFloat;
            float red = vertexColors == null ? 0f : vertexColors[colorOffset];
            float green = vertexColors == null ? 0f : vertexColors[colorOffset + 1];
            float blue = vertexColors == null ? 0f : vertexColors[colorOffset + 2];

            float posError =
                    (v.vx - cellData.posX) * (v.vx - cellData.posX)
                            + (v.vy - cellData.posY) * (v.vy - cellData.posY)
                            + (v.vz - cellData.posZ) * (v.vz - cellData.posZ);
            float colError =
                    (red - cellData.red) * (red - cellData.red)
                            + (green - cellData.green) * (green - cellData.green)
                            + (blue - cellData.blue) * (blue - cellData.blue);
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
        return x1 + (den == 0.0f ? 0.0f : num / den);
    }

    /**
     * Simplifies a triangle list using a spatial grid. Supports optional vertex locks.
     */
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
        int nextGridSize = (int) (sqrt(targetCellCount) + 0.5f);

        for (int pass = 0; pass < 10 + INTERPOLATION_PASSES; ++pass) {
            if (minTriangles >= targetIndexCount / 3 || maxGrid - minGrid <= 1) {
                break;
            }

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
                            (float) minGrid,
                            (float) minTriangles,
                            (float) gridSize,
                            (float) triangles,
                            (float) maxGrid,
                            (float) maxTriangles);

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
                    (pass < INTERPOLATION_PASSES) ? (int) (tip + 0.5f) : (minGrid + maxGrid) / 2;
        }

        if (minTriangles == 0) {
            if (outResultError != null) {
                outResultError[0] = 1.0f;
            }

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
        float resultError = 0.0f;

        for (int i = 0; i < cellCount; ++i) {
            resultError = resultError < cellErrors[i] ? cellErrors[i] : resultError;
        }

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

        if (outResultError != null) {
            outResultError[0] = sqrt(resultError);
        }

        return write;
    }

    /**
     * Removes disconnected components below the given relative error.
     */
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
        if (result != indices) {
            System.arraycopy(indices, 0, result, 0, indexCount);
        }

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

        // measureComponents uses four floats per component as temporary storage.
        float[] componentErrors = new float[componentCount * 4];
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

    /**
     * Reduces a point set to representative indices, optionally considering RGB colors.
     */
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

        if (targetCellCount == 0) {
            return 0;
        }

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

        // invariant: # of vertices in minGrid <= targetCount
        int minGrid = 0;
        int maxGrid = 1025;
        int minVertices = 0;
        int maxVertices = vertexCount;

        // instead of starting in the middle, let's guess as to what the answer might be! surface
        // point count usually grows as a square of grid size...
        int nextGridSize = (int) (sqrt(targetCellCount) + 0.5f);

        for (int pass = 0; pass < 10 + INTERPOLATION_PASSES; ++pass) {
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
                            (float) targetVertexCount,
                            (float) minGrid,
                            (float) minVertices,
                            (float) gridSize,
                            (float) vertices,
                            (float) maxGrid,
                            (float) maxVertices);

            if (vertices <= targetVertexCount) {
                minGrid = gridSize;
                minVertices = vertices;
            } else {
                maxGrid = gridSize;
                maxVertices = vertices;
            }

            if (vertices == targetVertexCount || maxGrid - minGrid <= 1) {
                break;
            }

            // we start by using interpolation search - it usually converges faster
            // however, interpolation search has a worst case of O(N) so we switch to binary search
            // after a few iterations which converges in O(logN)
            nextGridSize =
                    (pass < INTERPOLATION_PASSES) ? (int) (tip + 0.5f) : (minGrid + maxGrid) / 2;
        }

        if (minVertices == 0) {
            return 0;
        }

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
        float colorWeightScaled = colorWeight * (minGrid == 1 ? 1.0f : 1.0f / (minGrid - 1));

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

    /**
     * Returns the mesh scale for converting relative simplification errors to absolute errors.
     */
    public static float simplifyScale(
            float[] vertexPositions, int vertexCount, int vertexPositionsStride) {
        int stride = Checks.positions(vertexPositions, vertexCount, vertexPositionsStride);
        return SpatialOrder.computeBounds(
                vertexPositions, vertexCount, stride, new float[3], new float[3]);
    }
}
