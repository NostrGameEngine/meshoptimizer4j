package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * Groups triangle lists into meshlets for mesh shading and clustered rendering.
 */
public final strictfp class Meshlets {
    private static final int MAX_SEEDS = 256;
    private static final int ADD_SEEDS = 4;
    private static final int MAX_TREE_DEPTH = 50;

    /**
     * Ranges in the meshlet vertex and triangle arrays. Vertex offsets count indices and
     * triangle offsets count bytes. Each triangle uses three local vertex indices.
     */
    public static final class Meshlet {
        public final int vertexOffset;
        public final int triangleOffset;
        public final int vertexCount;
        public final int triangleCount;

        private Meshlet(int vertexOffset, int triangleOffset, int vertexCount, int triangleCount) {
            this.vertexOffset = vertexOffset;
            this.triangleOffset = triangleOffset;
            this.vertexCount = vertexCount;
            this.triangleCount = triangleCount;
        }
    }

    private static final class Cursor {
        private int vertexOffset;
        private int triangleOffset;
        private int vertexCount;
        private int triangleCount;

        private Meshlet snapshot() {
            return new Meshlet(vertexOffset, triangleOffset, vertexCount, triangleCount);
        }
    }

    private static final class Cone {
        private float px;
        private float py;
        private float pz;
        private float nx;
        private float ny;
        private float nz;

        private void clear() {
            px = 0f;
            py = 0f;
            pz = 0f;
            nx = 0f;
            ny = 0f;
            nz = 0f;
        }
    }

    private static final class KdTree {
        private final int[] axes;
        private final int[] children;
        private final int[] pointsOrSplits;
        private final Cone[] points;
        private final int[] order;

        private KdTree(Cone[] points) {
            this.points = points;
            order = new int[points.length];
            int size = Math.multiplyExact(points.length, 2);
            axes = new int[size];
            children = new int[size];
            pointsOrSplits = new int[size];
            for (int i = 0; i < order.length; i++) {
                order[i] = i;
            }
            build(0, 0, order.length, 0);
        }

        private int buildLeaf(int node, int start, int count) {
            axes[node] = 3;
            children[node] = count;
            for (int i = 0; i < count; i++) {
                pointsOrSplits[node + i] = order[start + i];
            }
            return node + count;
        }

        private int build(int node, int start, int count, int depth) {
            if (count <= 8) {
                return buildLeaf(node, start, count);
            }
            float[] mean = new float[3];
            float[] variance = new float[3];

            float runningCount = 1;
            float inverse = 1;
            for (int i = start;
                    i < start + count;
                    i++, runningCount += 1f, inverse = 1f / runningCount) {
                Cone point = points[order[i]];
                for (int axis = 0; axis < 3; axis++) {
                    float value = coordinate(point, axis);
                    float delta = value - mean[axis];
                    mean[axis] += delta * inverse;
                    variance[axis] += delta * (value - mean[axis]);
                }
            }
            int axis =
                    variance[0] >= variance[1] && variance[0] >= variance[2]
                            ? 0
                            : variance[1] >= variance[2] ? 1 : 2;
            float split = mean[axis];
            int middle = start;
            for (int i = start; i < start + count; i++) {
                int index = order[i];
                float value = coordinate(points[index], axis);
                order[i] = order[middle];
                order[middle] = index;
                if (value < split) {
                    middle++;
                }
            }
            int leftCount = middle - start;
            if (leftCount <= 4 || leftCount >= count - 4 || depth >= MAX_TREE_DEPTH) {
                return buildLeaf(node, start, count);
            }
            axes[node] = axis;
            pointsOrSplits[node] = Float.floatToRawIntBits(split);
            int next = build(node + 1, start, leftCount, depth + 1);
            children[node] = next - node - 1;
            return build(next, middle, count - leftCount, depth + 1);
        }

        private void nearest(int node, boolean[] emitted, Cone position, Nearest result) {
            int count = children[node];
            if (count == 0) {
                return;
            }
            int axis = axes[node];
            if (axis == 3) {
                boolean inactive = true;
                for (int i = 0; i < count; i++) {
                    int index = pointsOrSplits[node + i];
                    if (emitted[index]) {
                        continue;
                    }
                    inactive = false;
                    float distance = distance(points[index], position.px, position.py, position.pz);
                    if (distance < result.limit) {
                        result.index = index;
                        result.limit = distance;
                    }
                }
                if (inactive) {
                    children[node] = 0;
                }
            } else {
                float delta =
                        coordinate(position, axis) - Float.intBitsToFloat(pointsOrSplits[node]);
                int first = delta <= 0 ? 0 : count;
                int second = first ^ count;
                if ((children[node + 1 + first] | children[node + 1 + second]) == 0) {
                    children[node] = 0;
                }
                nearest(node + 1 + first, emitted, position, result);
                if (Math.abs(delta) <= result.limit) {
                    nearest(node + 1 + second, emitted, position, result);
                }
            }
        }
    }

    private static final class Nearest {
        private int index;
        private float limit;
    }

    private static final class TriangleAdjacency {
        private final int[] counts;
        private final int[] offsets;
        private final int[] data;

        private TriangleAdjacency(int[] indices, int indexCount, int vertexCount) {
            counts = new int[vertexCount];
            offsets = new int[vertexCount];
            data = new int[indexCount];

            for (int i = 0; i < indexCount; i++) {
                counts[indices[i]]++;
            }
            int offset = 0;
            for (int i = 0; i < vertexCount; i++) {
                offsets[i] = offset;
                offset += counts[i];
            }

            for (int i = 0; i < indexCount; i++) {
                data[offsets[indices[i]]++] = i / 3;
            }
            for (int i = 0; i < vertexCount; i++) {
                offsets[i] -= counts[i];
            }
        }

        private void remove(int vertex, int triangle) {
            int offset = offsets[vertex];
            int size = counts[vertex];
            for (int i = 0; i < size; i++) {
                if (data[offset + i] == triangle) {
                    data[offset + i] = data[offset + size - 1];
                    counts[vertex]--;
                    break;
                }
            }
        }
    }

    private Meshlets() {}

    private static float coordinate(Cone point, int axis) {
        return axis == 0 ? point.px : axis == 1 ? point.py : point.pz;
    }

    private static float distance(Cone point, float x, float y, float z) {
        float dx = point.px - x;
        float dy = point.py - y;
        float dz = point.pz - z;
        return (float) Math.sqrt(dx * dx + dy * dy + dz * dz);
    }

    private static float computeCones(
            Cone[] triangles, int[] indices, float[] positions, int stride) {
        float areaSum = 0;
        for (int i = 0; i < triangles.length; i++) {
            int a = indices[i * 3] * stride;
            int b = indices[i * 3 + 1] * stride;
            int c = indices[i * 3 + 2] * stride;
            float ux = positions[b] - positions[a];
            float uy = positions[b + 1] - positions[a + 1];
            float uz = positions[b + 2] - positions[a + 2];
            float vx = positions[c] - positions[a];
            float vy = positions[c + 1] - positions[a + 1];
            float vz = positions[c + 2] - positions[a + 2];
            float nx = uy * vz - uz * vy;
            float ny = uz * vx - ux * vz;
            float nz = ux * vy - uy * vx;
            float area = (float) Math.sqrt(nx * nx + ny * ny + nz * nz);
            final float inverse = area == 0f ? 0f : 1f / area;
            Cone result = new Cone();
            result.px = (positions[a] + positions[b] + positions[c]) / 3f;
            result.py = (positions[a + 1] + positions[b + 1] + positions[c + 1]) / 3f;
            result.pz = (positions[a + 2] + positions[b + 2] + positions[c + 2]) / 3f;
            result.nx = nx * inverse;
            result.ny = ny * inverse;
            result.nz = nz * inverse;
            triangles[i] = result;
            areaSum += area;
        }
        return areaSum;
    }

    private static void meshletCone(Cone result, Cone sum, int triangleCount) {
        float centerScale = triangleCount == 0 ? 0f : 1f / triangleCount;
        float length = sum.nx * sum.nx + sum.ny * sum.ny + sum.nz * sum.nz;
        final float axisScale = length == 0f ? 0f : 1f / (float) Math.sqrt(length);
        result.px = sum.px * centerScale;
        result.py = sum.py * centerScale;
        result.pz = sum.pz * centerScale;
        result.nx = sum.nx * axisScale;
        result.ny = sum.ny * axisScale;
        result.nz = sum.nz * axisScale;
    }

    private static int extra(short[] used, int a, int b, int c) {
        return (used[a] < 0 ? 1 : 0) + (used[b] < 0 ? 1 : 0) + (used[c] < 0 ? 1 : 0);
    }

    private static int append(
            Cursor cursor,
            int a,
            int b,
            int c,
            short[] used,
            Meshlet[] meshlets,
            int[] vertices,
            byte[] triangles,
            int output,
            int maxVertices,
            int maxTriangles,
            boolean split) {
        if (cursor.vertexCount + extra(used, a, b, c) > maxVertices
                || cursor.triangleCount >= maxTriangles
                || split) {
            meshlets[output++] = cursor.snapshot();
            for (int i = 0; i < cursor.vertexCount; i++) {
                used[vertices[cursor.vertexOffset + i]] = -1;
            }
            cursor.vertexOffset += cursor.vertexCount;
            cursor.triangleOffset += cursor.triangleCount * 3;
            cursor.vertexCount = 0;
            cursor.triangleCount = 0;
        }
        if (used[a] < 0) {
            used[a] = (short) cursor.vertexCount;
            vertices[cursor.vertexOffset + cursor.vertexCount++] = a;
        }
        if (used[b] < 0) {
            used[b] = (short) cursor.vertexCount;
            vertices[cursor.vertexOffset + cursor.vertexCount++] = b;
        }
        if (used[c] < 0) {
            used[c] = (short) cursor.vertexCount;
            vertices[cursor.vertexOffset + cursor.vertexCount++] = c;
        }
        int offset = cursor.triangleOffset + cursor.triangleCount * 3;
        triangles[offset] = (byte) used[a];
        triangles[offset + 1] = (byte) used[b];
        triangles[offset + 2] = (byte) used[c];
        cursor.triangleCount++;
        return output;
    }

    /**
     * Returns the required meshlet array capacity. Use the minimum triangle count for flexible
     * builders.
     */
    public static int buildMeshletsBound(int indexCount, int maxVertices, int maxTriangles) {
        Checks.triangles(indexCount);
        require(
                maxVertices >= 3 && maxVertices <= 256 && maxTriangles >= 1 && maxTriangles <= 512,
                "Invalid meshlet size limits");
        int conservative = maxVertices - 2;
        long byVertices = ((long) indexCount + conservative - 1) / conservative;
        long byTriangles = ((long) indexCount / 3 + maxTriangles - 1) / maxTriangles;
        return (int) Math.max(byVertices, byTriangles);
    }

    private static void validateOutput(
            Meshlet[] meshlets,
            int[] vertices,
            byte[] triangles,
            int[] indices,
            int indexCount,
            int vertexCount,
            int maxVertices,
            int minTriangles,
            int maxTriangles) {
        int bound = buildMeshletsBound(indexCount, maxVertices, minTriangles);
        Checks.indices(indices, indexCount, vertexCount);
        require(
                maxTriangles >= minTriangles && maxTriangles <= 512,
                "Invalid meshlet triangle limits");
        require(
                meshlets.length >= bound
                        && vertices.length >= indexCount
                        && triangles.length >= indexCount
                        && vertices != indices,
                "Invalid meshlet destinations");
    }

    private static short[] usedVertices(int[] indices, int indexCount, int vertexCount) {
        short[] used = new short[vertexCount];
        if (vertexCount <= indexCount) {
            Arrays.fill(used, (short) -1);
        } else {
            for (int i = 0; i < indexCount; i++) {
                used[indices[i]] = -1;
            }
        }
        return used;
    }

    /**
     * Builds meshlets in input triangle order.
     */
    public static int buildMeshletsScan(
            Meshlet[] meshlets,
            int[] vertices,
            byte[] triangles,
            int[] indices,
            int indexCount,
            int vertexCount,
            int maxVertices,
            int maxTriangles) {
        validateOutput(
                meshlets,
                vertices,
                triangles,
                indices,
                indexCount,
                vertexCount,
                maxVertices,
                maxTriangles,
                maxTriangles);
        short[] used = usedVertices(indices, indexCount, vertexCount);
        Cursor cursor = new Cursor();
        int output = 0;
        for (int i = 0; i < indexCount; i += 3) {
            output =
                    append(
                            cursor,
                            indices[i],
                            indices[i + 1],
                            indices[i + 2],
                            used,
                            meshlets,
                            vertices,
                            triangles,
                            output,
                            maxVertices,
                            maxTriangles,
                            false);
        }
        if (cursor.triangleCount != 0) {
            meshlets[output++] = cursor.snapshot();
        }
        return output;
    }

    /**
     * Builds meshlets using connectivity and spatial scoring.
     */
    public static int buildMeshlets(
            Meshlet[] meshlets,
            int[] vertices,
            byte[] triangles,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int positionStride,
            int maxVertices,
            int maxTriangles,
            float coneWeight) {
        return buildMeshletsFlex(
                meshlets,
                vertices,
                triangles,
                indices,
                indexCount,
                positions,
                vertexCount,
                positionStride,
                maxVertices,
                maxTriangles,
                maxTriangles,
                coneWeight,
                0f);
    }

    /**
     * Builds meshlets with flexible triangle counts and an optional spatial split threshold.
     */
    public static int buildMeshletsFlex(
            Meshlet[] meshlets,
            int[] vertices,
            byte[] triangles,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int positionStride,
            int maxVertices,
            int minTriangles,
            int maxTriangles,
            float coneWeight,
            float splitFactor) {
        validateOutput(
                meshlets,
                vertices,
                triangles,
                indices,
                indexCount,
                vertexCount,
                maxVertices,
                minTriangles,
                maxTriangles);
        int stride = Checks.positions(positions, vertexCount, positionStride);
        require(
                coneWeight >= 0f && coneWeight <= 1f && splitFactor >= 0f,
                "Invalid cone weight or split factor");
        if (indexCount == 0) {
            return 0;
        }

        TriangleAdjacency adjacency = new TriangleAdjacency(indices, indexCount, vertexCount);
        int faceCount = indexCount / 3;
        boolean[] emitted = new boolean[faceCount];
        Cone[] cones = new Cone[faceCount];
        float area = computeCones(cones, indices, positions, stride);
        float averageArea = area / faceCount * 0.5f;
        float radius = (float) Math.sqrt(averageArea * maxTriangles) * 0.5f;
        KdTree tree = new KdTree(cones);

        float x = Float.MAX_VALUE;
        float y = Float.MAX_VALUE;
        float z = Float.MAX_VALUE;
        for (Cone cone : cones) {
            x = x > cone.px ? cone.px : x;
            y = y > cone.py ? cone.py : y;
            z = z > cone.pz ? cone.pz : z;
        }
        int initial = -1;
        float initialScore = Float.MAX_VALUE;
        for (int i = 0; i < faceCount; i++) {
            float score = distance(cones[i], x, y, z);
            if (initial == -1 || score < initialScore) {
                initial = i;
                initialScore = score;
            }
        }

        int[] seeds = new int[MAX_SEEDS];
        int seedCount = 0;
        short[] used = usedVertices(indices, indexCount, vertexCount);
        Cursor cursor = new Cursor();
        Cone sum = new Cone();
        Cone cluster = new Cone();
        Nearest nearest = new Nearest();
        int output = 0;

        for (; ; ) {
            meshletCone(cluster, sum, cursor.triangleCount);
            int best =
                    output == 0 && cursor.triangleCount == 0
                            ? initial
                            : neighbor(
                                    cursor,
                                    cluster,
                                    vertices,
                                    indices,
                                    adjacency,
                                    cones,
                                    used,
                                    radius,
                                    coneWeight);
            boolean split = false;
            if (best == -1) {
                nearest.index = -1;
                nearest.limit = Float.MAX_VALUE;
                tree.nearest(0, emitted, cluster, nearest);
                best = nearest.index;
                split =
                        cursor.triangleCount >= minTriangles
                                && splitFactor > 0
                                && nearest.limit > radius * splitFactor;
            }
            if (best == -1) {
                break;
            }

            int additional =
                    extra(used, indices[best * 3], indices[best * 3 + 1], indices[best * 3 + 2]);
            if (split
                    || cursor.vertexCount + additional > maxVertices
                    || cursor.triangleCount >= maxTriangles) {
                int write = 0;
                for (int i = 0; i < seedCount; i++) {
                    if (!emitted[seeds[i]]) {
                        seeds[write++] = seeds[i];
                    }
                }
                seedCount = Math.min(write, MAX_SEEDS - ADD_SEEDS);
                seedCount +=
                        appendSeeds(
                                seeds, seedCount, cursor, vertices, indices, adjacency, cones, x, y,
                                z);
                int seed = selectSeed(seeds, seedCount, indices, adjacency.counts, cones, x, y, z);
                if (seed != -1) {
                    best = seed;
                }
            }

            int a = indices[best * 3];
            int b = indices[best * 3 + 1];
            int c = indices[best * 3 + 2];
            int next =
                    append(
                            cursor,
                            a,
                            b,
                            c,
                            used,
                            meshlets,
                            vertices,
                            triangles,
                            output,
                            maxVertices,
                            maxTriangles,
                            split);
            if (next != output) {
                output = next;
                sum.clear();
            }
            adjacency.remove(a, best);
            adjacency.remove(b, best);
            adjacency.remove(c, best);
            Cone triangle = cones[best];
            sum.px += triangle.px;
            sum.py += triangle.py;
            sum.pz += triangle.pz;
            sum.nx += triangle.nx;
            sum.ny += triangle.ny;
            sum.nz += triangle.nz;
            emitted[best] = true;
        }

        if (cursor.triangleCount != 0) {
            meshlets[output++] = cursor.snapshot();
        }
        return output;
    }

    /**
     * Builds spatial meshlets using surface-area heuristic subdivision for ray tracing.
     */
    public static int buildMeshletsSpatial(
            Meshlet[] meshlets,
            int[] vertices,
            byte[] triangles,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int positionStride,
            int maxVertices,
            int minTriangles,
            int maxTriangles,
            float fillWeight) {
        validateOutput(
                meshlets,
                vertices,
                triangles,
                indices,
                indexCount,
                vertexCount,
                maxVertices,
                minTriangles,
                maxTriangles);
        int stride = Checks.positions(positions, vertexCount, positionStride);
        require(fillWeight >= 0f, "Invalid fill weight");
        if (indexCount == 0) {
            return 0;
        }

        SpatialBuilder builder =
                new SpatialBuilder(
                        indices,
                        indexCount,
                        positions,
                        stride,
                        usedVertices(indices, indexCount, vertexCount),
                        maxVertices,
                        minTriangles,
                        maxTriangles,
                        fillWeight);
        builder.split(0, indexCount / 3, 0);
        int meshletCount = 0;
        for (boolean boundary : builder.boundary) {
            meshletCount += boundary ? 1 : 0;
        }

        int bound = buildMeshletsBound(indexCount, maxVertices, minTriangles);
        Cursor cursor = new Cursor();
        int output = 0;
        int pending = meshletCount;
        for (int i = 0; i < builder.boundary.length; i++) {
            boolean split = i > 0 && builder.boundary[i];
            if (split && meshletCount > bound && output + pending >= bound) {
                split = false;
            }
            int triangle = builder.axes[0][i] * 3;
            output =
                    append(
                            cursor,
                            indices[triangle],
                            indices[triangle + 1],
                            indices[triangle + 2],
                            builder.used,
                            meshlets,
                            vertices,
                            triangles,
                            output,
                            maxVertices,
                            maxTriangles,
                            split);
            if (builder.boundary[i]) {
                pending--;
            }
        }
        if (cursor.triangleCount != 0) {
            meshlets[output++] = cursor.snapshot();
        }
        return output;
    }

    private static final class SpatialBuilder {
        private final int[] indices;
        private final short[] used;
        private final int maxVertices;
        private final int minTriangles;
        private final int maxTriangles;
        private final float fillWeight;
        private final int[][] axes;
        private final boolean[] boundary;
        private final boolean[] sides;
        private final int[] temporary;
        private final int[] vertexTotals;
        private final float[] boxes;
        private final float[] areas;
        private final float[] leftBox = new float[6];
        private final float[] rightBox = new float[6];

        private SpatialBuilder(
                int[] indices,
                int indexCount,
                float[] positions,
                int stride,
                short[] used,
                int maxVertices,
                int minTriangles,
                int maxTriangles,
                float fillWeight) {
            this.indices = indices;
            this.used = used;
            this.maxVertices = maxVertices;
            this.minTriangles = minTriangles;
            this.maxTriangles = maxTriangles;
            this.fillWeight = fillWeight;
            int faces = indexCount / 3;
            axes = new int[3][faces];
            boundary = new boolean[faces];
            sides = new boolean[faces];
            temporary = new int[faces];
            vertexTotals = new int[faces];
            boxes = new float[Math.multiplyExact(faces, 6)];
            areas = new float[faces * 2];

            for (int i = 0; i < faces; i++) {
                int a = indices[i * 3] * stride;
                int b = indices[i * 3 + 1] * stride;
                int c = indices[i * 3 + 2] * stride;
                for (int k = 0; k < 3; k++) {
                    float va = positions[a + k];
                    float vb = positions[b + k];
                    float vc = positions[c + k];
                    float min = va < vb ? va : vb;
                    float max = va > vb ? va : vb;
                    boxes[i * 6 + k] = vc < min ? vc : min;
                    boxes[i * 6 + k + 3] = vc > max ? vc : max;
                }
            }

            int[] keys = new int[faces];
            int[] histogram = new int[1024];
            for (int axis = 0; axis < 3; axis++) {
                for (int i = 0; i < faces; i++) {
                    float centroid = (boxes[i * 6 + axis] + boxes[i * 6 + axis + 3]) / 2f;
                    int bits = Float.floatToRawIntBits(centroid);
                    keys[i] = bits ^ ((bits >> 31) | 0x80000000);
                    temporary[i] = i;
                }
                for (int pass = 0; pass < 3; pass++) {
                    final int[] source = (pass & 1) == 0 ? temporary : axes[axis];
                    final int[] target = (pass & 1) == 0 ? axes[axis] : temporary;
                    int shift = pass * 10 + 2;
                    Arrays.fill(histogram, 0);
                    for (int key : keys) {
                        histogram[(key >>> shift) & 1023]++;
                    }
                    SpatialOrder.prefixSum(histogram);
                    for (int triangle : source) {
                        target[histogram[(keys[triangle] >>> shift) & 1023]++] = triangle;
                    }
                }
            }
        }

        private int countVertices(int[] order, int offset, int count, boolean store) {
            int total = 0;
            for (int i = 0; i < count; i++) {
                int triangle = order[offset + i] * 3;
                int a = indices[triangle];
                int b = indices[triangle + 1];
                int c = indices[triangle + 2];
                total += extra(used, a, b, c);
                used[a] = 1;
                used[b] = 1;
                used[c] = 1;
                if (store) {
                    vertexTotals[i] = total;
                }
            }
            for (int i = 0; i < count; i++) {
                int triangle = order[offset + i] * 3;
                used[indices[triangle]] = -1;
                used[indices[triangle + 1]] = -1;
                used[indices[triangle + 2]] = -1;
            }
            return total;
        }

        private float mergeBox(float[] box, int triangle) {
            for (int k = 0; k < 3; k++) {
                float min = boxes[triangle * 6 + k];
                float max = boxes[triangle * 6 + k + 3];
                box[k] = min < box[k] ? min : box[k];
                box[k + 3] = max > box[k + 3] ? max : box[k + 3];
            }
            float x = box[3] - box[0];
            float y = box[4] - box[1];
            float z = box[5] - box[2];
            return x * y + y * z + z * x;
        }

        private void computeArea(int[] order, int offset, int count) {
            Arrays.fill(leftBox, 0, 3, Float.MAX_VALUE);
            Arrays.fill(leftBox, 3, 6, -Float.MAX_VALUE);
            System.arraycopy(leftBox, 0, rightBox, 0, 6);
            for (int i = 0; i < count; i++) {
                areas[i] = mergeBox(leftBox, order[offset + i]);
                areas[i + count] = mergeBox(rightBox, order[offset + count - 1 - i]);
            }
        }

        private static boolean divisible(int size, int min, int max) {
            return min * 2 <= max ? size >= min : size % min <= (size / min) * (max - min);
        }

        private void split(int offset, int count, int depth) {
            if (count <= maxTriangles
                    && countVertices(axes[0], offset, count, false) <= maxVertices) {
                boundary[offset] = true;
                return;
            }

            boolean vertexBound = count <= maxTriangles;
            int step = minTriangles == maxTriangles && count > maxTriangles ? maxTriangles : 1;
            int min =
                    vertexBound && maxVertices / 3 < minTriangles ? maxVertices / 3 : minTriangles;
            int maxFill = vertexBound ? maxVertices : maxTriangles;
            int bestAxis = -1;
            int bestSplit = 0;
            float bestCost = Float.MAX_VALUE;

            boolean aligned = count >= min * 2 && divisible(count, min, maxTriangles);
            int end = aligned ? count - min : count - 1;
            float inverse = 1f / maxFill;
            for (int axis = 0; axis < 3; axis++) {
                computeArea(axes[axis], offset, count);
                if (vertexBound) {
                    countVertices(axes[axis], offset, count, true);
                }
                float axisCost = Float.MAX_VALUE;
                int axisSplit = 0;
                for (int i = min - 1; i < end; i += step) {
                    int left = i + 1;
                    int right = count - left;
                    if (!divisible(left, min, maxTriangles)
                            || (aligned && !divisible(right, min, maxTriangles))) {
                        continue;
                    }
                    float leftArea = areas[i];
                    float rightArea = areas[right - 1 + count];
                    float cost = leftArea * left + rightArea * right;
                    if (cost > axisCost) {
                        continue;
                    }
                    int leftFill = vertexBound ? vertexTotals[i] : left;
                    int rightFill = vertexBound ? vertexTotals[i] : right;
                    int leftSpace = (int) ((leftFill + maxFill - 1) * inverse) * maxFill - leftFill;
                    int rightSpace =
                            (int) ((rightFill + maxFill - 1) * inverse) * maxFill - rightFill;
                    cost += fillWeight * (leftSpace * leftArea + rightSpace * rightArea);
                    if (cost < axisCost) {
                        axisCost = cost;
                        axisSplit = left;
                    }
                }
                if (axisSplit != 0 && axisCost < bestCost) {
                    bestAxis = axis;
                    bestCost = axisCost;
                    bestSplit = axisSplit;
                }
            }

            if (bestAxis < 0 || depth >= MAX_TREE_DEPTH) {
                for (int i = 0; i < count; ) {
                    int chunk = Math.min(maxTriangles, count - i);
                    boundary[offset + i] = true;
                    i +=
                            countVertices(axes[0], offset + i, chunk, false) <= maxVertices
                                    ? chunk
                                    : maxVertices / 3;
                }
                return;
            }

            for (int i = 0; i < count; i++) {
                sides[axes[bestAxis][offset + i]] = i >= bestSplit;
            }
            for (int axis = 0; axis < 3; axis++) {
                if (axis == bestAxis) {
                    continue;
                }
                int[] order = axes[axis];
                System.arraycopy(order, offset, temporary, 0, count);
                int left = offset;
                int right = offset + bestSplit;
                for (int i = 0; i < count; i++) {
                    int triangle = temporary[i];
                    order[sides[triangle] ? right++ : left++] = triangle;
                }
            }
            split(offset, bestSplit, depth + 1);
            split(offset + bestSplit, count - bestSplit, depth + 1);
        }
    }

    private static int neighbor(
            Cursor cursor,
            Cone cluster,
            int[] vertices,
            int[] indices,
            TriangleAdjacency adjacency,
            Cone[] triangles,
            short[] used,
            float radius,
            float coneWeight) {
        int bestTriangle = -1;
        int bestPriority = 5;
        float bestScore = Float.MAX_VALUE;
        int[] live = adjacency.counts;
        for (int i = 0; i < cursor.vertexCount; i++) {
            int vertex = vertices[cursor.vertexOffset + i];
            int first = adjacency.offsets[vertex];
            int end = first + live[vertex];
            for (int j = first; j < end; j++) {
                int triangle = adjacency.data[j];
                int a = indices[triangle * 3];
                int b = indices[triangle * 3 + 1];
                int c = indices[triangle * 3 + 2];
                int additional = extra(used, a, b, c);
                int priority;
                if (additional == 0) {
                    priority = 0;
                } else if (live[a] == 1 || live[b] == 1 || live[c] == 1) {
                    priority = 1;
                } else if ((live[a] == 2 ? 1 : 0) + (live[b] == 2 ? 1 : 0) + (live[c] == 2 ? 1 : 0)
                        >= 2) {
                    priority = 1 + additional;
                } else {
                    priority = 2 + additional;
                }
                if (priority > bestPriority) {
                    continue;
                }
                Cone cone = triangles[triangle];
                float d = distance(cone, cluster.px, cluster.py, cluster.pz);
                float spread = cone.nx * cluster.nx + cone.ny * cluster.ny + cone.nz * cluster.nz;
                float alignment = 1f - spread * coneWeight;
                float score =
                        (1 + d / radius * (1 - coneWeight))
                                * (alignment < 1e-3f ? 1e-3f : alignment);
                if (priority < bestPriority || score < bestScore) {
                    bestTriangle = triangle;
                    bestPriority = priority;
                    bestScore = score;
                }
            }
        }
        return bestTriangle;
    }

    private static int liveScore(int[] indices, int[] live, int triangle) {
        return live[indices[triangle * 3]]
                + live[indices[triangle * 3 + 1]]
                + live[indices[triangle * 3 + 2]];
    }

    private static int appendSeeds(
            int[] seeds,
            int offset,
            Cursor cursor,
            int[] vertices,
            int[] indices,
            TriangleAdjacency adjacency,
            Cone[] triangles,
            float x,
            float y,
            float z) {
        int[] best = new int[ADD_SEEDS];
        int[] bestLive = new int[ADD_SEEDS];
        float[] bestScore = new float[ADD_SEEDS];
        Arrays.fill(best, -1);
        Arrays.fill(bestLive, Integer.MAX_VALUE);
        Arrays.fill(bestScore, Float.MAX_VALUE);

        for (int i = 0; i < cursor.vertexCount; i++) {
            int vertex = vertices[cursor.vertexOffset + i];
            int first = adjacency.offsets[vertex];
            int end = first + adjacency.counts[vertex];
            int neighbor = -1;
            int minimum = Integer.MAX_VALUE;
            for (int j = first; j < end; j++) {
                int triangle = adjacency.data[j];
                int live = liveScore(indices, adjacency.counts, triangle);
                if (live < minimum) {
                    neighbor = triangle;
                    minimum = live;
                }
            }
            if (neighbor != -1) {
                float score = distance(triangles[neighbor], x, y, z);
                for (int j = 0; j < ADD_SEEDS; j++) {
                    if (minimum < bestLive[j]
                            || (minimum == bestLive[j] && score <= bestScore[j])) {
                        best[j] = neighbor;
                        bestLive[j] = minimum;
                        bestScore[j] = score;
                        break;
                    }
                }
            }
        }
        int count = 0;
        for (int seed : best) {
            if (seed != -1) {
                seeds[offset + count++] = seed;
            }
        }
        return count;
    }

    private static int selectSeed(
            int[] seeds,
            int count,
            int[] indices,
            int[] live,
            Cone[] triangles,
            float x,
            float y,
            float z) {
        int best = -1;
        int bestLive = Integer.MAX_VALUE;
        float bestScore = Float.MAX_VALUE;
        for (int i = 0; i < count; i++) {
            int seed = seeds[i];
            int score = liveScore(indices, live, seed);
            float distance = distance(triangles[seed], x, y, z);
            if (score < bestLive || (score == bestLive && distance < bestScore)) {
                best = seed;
                bestLive = score;
                bestScore = distance;
            }
        }
        return best;
    }
}
