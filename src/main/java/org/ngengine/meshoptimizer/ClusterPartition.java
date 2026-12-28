package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * Agglomerative partitioning of clusters by shared vertices and optional spatial proximity.
 */
public final strictfp class ClusterPartition {
    private ClusterPartition() {}

    private static final class Adjacency {
        private final int[] offsets;
        private final int[] clusters;
        private final int[] shared;

        private Adjacency(int[] indices, int[] starts, int count, int vertexCount) {
            int[] references = new int[vertexCount + 1];
            for (int i = 0; i < starts[count]; i++) {
                references[indices[i]]++;
            }

            long capacity = 0;
            for (int i = 0; i < count; i++) {
                long neighbors = 0;
                for (int j = starts[i]; j < starts[i + 1]; j++) {
                    neighbors += references[indices[j]] - 1;
                }
                capacity += Math.min(neighbors, count - 1);
            }
            offsets = new int[count + 1];
            clusters = new int[Math.toIntExact(capacity)];
            shared = new int[clusters.length];

            SpatialOrder.prefixSum(references);
            int[] refData = new int[references[vertexCount]];
            for (int i = 0; i < count; i++) {
                for (int j = starts[i]; j < starts[i + 1]; j++) {
                    refData[references[indices[j]]++] = i;
                }
            }
            System.arraycopy(references, 0, references, 1, vertexCount);
            references[0] = 0;

            int[] slots = new int[count];
            Arrays.fill(slots, -1);
            for (int i = 0; i < count; i++) {
                int start = offsets[i];
                int end = start;
                for (int j = starts[i]; j < starts[i + 1]; j++) {
                    int vertex = indices[j];
                    for (int k = references[vertex]; k < references[vertex + 1]; k++) {
                        int neighbor = refData[k];
                        if (neighbor == i) {
                            continue;
                        }
                        int slot = slots[neighbor];
                        if (slot >= start && slot < end && clusters[slot] == neighbor) {
                            shared[slot]++;
                        } else {
                            slots[neighbor] = end;
                            clusters[end] = neighbor;
                            shared[end++] = 1;
                        }
                    }
                }
                offsets[i + 1] = end;
            }
        }
    }

    private static final class Group {
        private int root;
        private int next = -1;
        private int size = 1;
        private int vertices;
        private final float[] center = new float[3];
        private float radius;

        private Group(int index, int vertices) {
            root = index;
            this.vertices = vertices;
        }
    }

    // Heap tie ordering is part of the clustering heuristic.
    private static final class Heap {
        private final int[] ids;
        private final int[] weights;
        private int size;

        private Heap(int capacity) {
            ids = new int[capacity];
            weights = new int[capacity];
        }

        private void push(int id, int weight) {
            int i = size++;
            while (i > 0) {
                int parent = (i - 1) / 2;
                if (weight >= weights[parent]) {
                    break;
                }
                ids[i] = ids[parent];
                weights[i] = weights[parent];
                i = parent;
            }
            ids[i] = id;
            weights[i] = weight;
        }

        private int pop() {
            final int result = ids[0];
            int id = ids[--size];
            int weight = weights[size];
            int i = 0;
            while ((long) i * 2 + 1 < size) {
                int child = i * 2 + 1;
                if (child + 1 < size && weights[child + 1] < weights[child]) {
                    child++;
                }
                if (weights[child] >= weight) {
                    break;
                }
                ids[i] = ids[child];
                weights[i] = weights[child];
                i = child;
            }
            ids[i] = id;
            weights[i] = weight;
            return result;
        }
    }

    private static float distance(Group a, Group b) {
        float x = b.center[0] - a.center[0];
        float y = b.center[1] - a.center[1];
        float z = b.center[2] - a.center[2];
        return (float) Math.sqrt(x * x + y * y + z * z);
    }

    private static float boundsScore(Group a, Group b) {
        float d = distance(a, b);
        float radius =
                d + a.radius < b.radius
                        ? b.radius
                        : d + b.radius < a.radius ? a.radius : (d + b.radius + a.radius) / 2;
        return radius > 0 ? a.radius / radius : 0f;
    }

    private static void mergeBounds(Group a, Group b) {
        float d = distance(a, b);
        if (d + a.radius < b.radius) {
            System.arraycopy(b.center, 0, a.center, 0, 3);
            a.radius = b.radius;
        } else if (d + b.radius > a.radius) {
            float k = d > 0 ? (d + b.radius - a.radius) / (2 * d) : 0f;
            for (int axis = 0; axis < 3; axis++) {
                a.center[axis] += (b.center[axis] - a.center[axis]) * k;
            }
            a.radius = (d + b.radius + a.radius) / 2;
        }
        b.radius = 0f;
    }

    private static void merge(Group[] groups, int a, int b, boolean bounds) {
        int tail = a;
        while (groups[tail].next >= 0) {
            tail = groups[tail].next;
        }
        groups[tail].next = b;
        groups[a].size += groups[b].size;
        groups[b].size = 0;
        if (bounds) {
            mergeBounds(groups[a], groups[b]);
        }
    }

    private static final class Candidate {
        private int group;
        private int shared;
    }

    private static void pick(
            Group[] groups,
            int id,
            Adjacency adjacency,
            int maxSize,
            boolean bounds,
            int[] accumulated,
            Candidate result) {
        final float expected = 1f / (float) Math.sqrt(groups[id].vertices);
        result.group = -1;
        result.shared = 0;
        float bestScore = 0;
        for (int cluster = id; cluster >= 0; cluster = groups[cluster].next) {
            for (int j = adjacency.offsets[cluster]; j < adjacency.offsets[cluster + 1]; j++) {
                int other = groups[adjacency.clusters[j]].root;
                if (other >= 0) {
                    accumulated[other] += adjacency.shared[j];
                }
            }
        }
        for (int cluster = id; cluster >= 0; cluster = groups[cluster].next) {
            for (int j = adjacency.offsets[cluster]; j < adjacency.offsets[cluster + 1]; j++) {
                int other = groups[adjacency.clusters[j]].root;
                if (other < 0 || accumulated[other] == 0) {
                    continue;
                }
                int shared = accumulated[other];
                accumulated[other] = 0;
                if (groups[id].size + groups[other].size > maxSize) {
                    continue;
                }
                float inverse = 1f / (float) Math.sqrt(groups[other].vertices);
                float score = shared * (expected + inverse);
                if (bounds) {
                    score *= 1f + 0.4f * boundsScore(groups[id], groups[other]);
                }
                if (score > bestScore) {
                    result.group = other;
                    result.shared = shared;
                    bestScore = score;
                }
            }
        }
    }

    private static void mergeSpatial(
            Group[] groups,
            int[] order,
            int offset,
            int count,
            int targetSize,
            int maxSize,
            int depth) {
        int total = 0;
        for (int i = offset; i < offset + count; i++) {
            total += groups[order[i]].size;
        }
        if (total <= maxSize || count <= 8) {
            for (int i = offset; i < offset + count; i++) {
                int id = order[i];
                if (groups[id].size == 0 || groups[id].size >= targetSize) {
                    continue;
                }
                int best = -1;
                float bestScore = -1f;
                for (int j = offset; j < offset + count; j++) {
                    int other = order[j];
                    if (id == other
                            || groups[other].size == 0
                            || groups[id].size + groups[other].size > maxSize) {
                        continue;
                    }
                    float score = boundsScore(groups[id], groups[other]);
                    if (score > bestScore) {
                        best = other;
                        bestScore = score;
                    }
                }
                if (best != -1) {
                    merge(groups, best, id, true);
                }
            }
            return;
        }

        float[] mean = new float[3];
        float[] variance = new float[3];
        float running = 1;
        float inverse = 1;
        for (int i = offset; i < offset + count; i++, running += 1f, inverse = 1f / running) {
            float[] point = groups[order[i]].center;
            for (int axis = 0; axis < 3; axis++) {
                float delta = point[axis] - mean[axis];
                mean[axis] += delta * inverse;
                variance[axis] += delta * (point[axis] - mean[axis]);
            }
        }
        int axis =
                variance[0] >= variance[1] && variance[0] >= variance[2]
                        ? 0
                        : variance[1] >= variance[2] ? 1 : 2;
        int middle = offset;
        for (int i = offset; i < offset + count; i++) {
            int id = order[i];
            order[i] = order[middle];
            order[middle] = id;
            if (groups[id].center[axis] < mean[axis]) {
                middle++;
            }
        }
        int left = middle - offset;
        if (left <= 4 || count - left <= 4 || depth >= 40) {
            left = count / 2;
        }
        mergeSpatial(groups, order, offset, left, targetSize, maxSize, depth + 1);
        mergeSpatial(groups, order, offset + left, count - left, targetSize, maxSize, depth + 1);
    }

    private static void measure(
            Group group, int[] indices, int start, int end, float[] positions, int stride) {
        for (int i = start; i < end; i++) {
            int offset = indices[i] * stride;
            for (int axis = 0; axis < 3; axis++) {
                group.center[axis] += positions[offset + axis];
            }
        }
        for (int axis = 0; axis < 3; axis++) {
            group.center[axis] /= end - start;
        }
        float radius = 0f;
        for (int i = start; i < end; i++) {
            int offset = indices[i] * stride;
            float x = positions[offset] - group.center[0];
            float y = positions[offset + 1] - group.center[1];
            float z = positions[offset + 2] - group.center[2];
            float square = x * x + y * y + z * z;
            radius = radius < square ? square : radius;
        }
        group.radius = (float) Math.sqrt(radius);
    }

    /**
     * Writes a partition ID for every cluster and returns the number of partitions.
     */
    public static int partitionClusters(
            int[] destination,
            int[] clusterIndices,
            int totalIndexCount,
            int[] clusterIndexCounts,
            int clusterCount,
            float[] positions,
            int vertexCount,
            int positionStride,
            int targetPartitionSize) {
        Checks.indices(clusterIndices, totalIndexCount, vertexCount);
        require(
                clusterCount >= 0
                        && clusterCount <= clusterIndexCounts.length
                        && clusterCount <= destination.length
                        && targetPartitionSize > 0,
                "Invalid cluster layout or target size");
        final int stride =
                positions == null ? 0 : Checks.positions(positions, vertexCount, positionStride);
        final int maxSize =
                (int)
                        Math.min(
                                Integer.MAX_VALUE,
                                (long) targetPartitionSize + targetPartitionSize / 3);
        int[] starts = new int[clusterCount + 1];
        int[] unique = new int[totalIndexCount];
        int[] visited = new int[vertexCount];
        int input = 0;
        int write = 0;
        for (int i = 0; i < clusterCount; i++) {
            int count = clusterIndexCounts[i];
            require(count > 0 && count <= totalIndexCount - input, "Invalid cluster index count");
            starts[i] = write;
            for (int end = input + count; input < end; input++) {
                int vertex = clusterIndices[input];
                if (visited[vertex] != i + 1) {
                    unique[write++] = vertex;
                    visited[vertex] = i + 1;
                }
            }
        }
        require(input == totalIndexCount, "Cluster counts do not cover the index buffer");
        starts[clusterCount] = write;
        Adjacency adjacency = new Adjacency(unique, starts, clusterCount, vertexCount);

        Group[] groups = new Group[clusterCount];
        Heap heap = new Heap(clusterCount);
        for (int i = 0; i < clusterCount; i++) {
            Group group = new Group(i, starts[i + 1] - starts[i]);
            if (positions != null) {
                measure(group, unique, starts[i], starts[i + 1], positions, stride);
            }
            groups[i] = group;
            heap.push(i, group.vertices);
        }
        int[] accumulated = new int[clusterCount];
        Candidate candidate = new Candidate();
        while (heap.size > 0) {
            int id = heap.pop();
            Group group = groups[id];
            if (group.size == 0) {
                continue;
            }
            for (int i = id; i >= 0; i = groups[i].next) {
                groups[i].root = -1;
            }
            if (group.size >= targetPartitionSize) {
                continue;
            }
            pick(groups, id, adjacency, maxSize, positions != null, accumulated, candidate);
            if (candidate.group == -1) {
                continue;
            }
            Group other = groups[candidate.group];
            group.vertices = Math.max(1, group.vertices + other.vertices - candidate.shared);
            other.vertices = 0;
            merge(groups, id, candidate.group, positions != null);
            for (int i = id; i >= 0; i = groups[i].next) {
                groups[i].root = id;
            }
            heap.push(id, group.vertices);
        }
        if (positions != null) {
            int[] order = new int[clusterCount];
            int count = 0;
            for (int i = 0; i < clusterCount; i++) {
                if (groups[i].size != 0) {
                    order[count++] = i;
                }
            }
            mergeSpatial(groups, order, 0, count, targetPartitionSize, maxSize, 0);
        }

        int partitions = 0;
        for (int i = 0; i < clusterCount; i++) {
            if (groups[i].size == 0) {
                continue;
            }
            for (int j = i; j >= 0; j = groups[j].next) {
                destination[j] = partitions;
            }
            partitions++;
        }
        return partitions;
    }
}
