package org.ngengine.meshoptimizer;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.BufferedInputStream;
import java.io.BufferedOutputStream;
import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import java.util.Random;
import java.util.concurrent.TimeUnit;
import java.util.stream.IntStream;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.MethodSource;

final class NativeParityTest {
    static IntStream seeds() {
        return IntStream.range(0, 1000);
    }

    @ParameterizedTest(name = "seed {0}")
    @MethodSource("seeds")
    void compareWithUpstream(int seed) throws Exception {
        Random random = new Random(seed);
        int side = seed < 3 ? 0 : 4 + seed % 9;
        int vertices = seed == 0 ? 0 : Math.max(12, side * side + 12);
        int stride = 3 + seed % 5;
        final int strideBytes = stride * 4;
        float[] positions = new float[vertices * stride];
        for (int i = 0; i < vertices; i++) {
            positions[i * stride] = side == 0 ? i : i % side;
            positions[i * stride + 1] = side == 0 ? i % 2 : i / side;
            positions[i * stride + 2] = random.nextInt(9) / 8f;
            for (int k = 3; k < stride; k++) {
                positions[i * stride + k] = random.nextInt(100) / 2f;
            }
        }
        if (vertices > 0) {
            System.arraycopy(positions, 0, positions, (vertices - 2) * stride, stride);
            System.arraycopy(positions, 0, positions, (vertices - 1) * stride, 3);
            positions[(vertices - 1) * stride] = -0f;
        }
        int[] mesh = indices(seed, side, vertices, random);
        int[] sampleBits = new int[320];
        for (int i = 0; i < sampleBits.length; i++) {
            sampleBits[i] = random.nextInt();
        }
        int[] special = {
            0,
            0x80000000,
            0x7f800000,
            0xff800000,
            0x7fc14200,
            0xffcf0000,
            1,
            0x00800000,
            0x3f800000,
            0x387fc000,
            0x38800000,
            0x477fefff,
            0x477ff000
        };
        System.arraycopy(special, 0, sampleBits, 0, special.length);
        int clusterSize = seed % 8 + 1;
        int restart = seed % 2 == 0 ? 0 : -1;
        float threshold = 1.01f + (seed % 4) * 0.15f;
        Map<String, int[]> nativeResults =
                oracle(
                        vertices,
                        stride,
                        mesh,
                        positions,
                        clusterSize,
                        restart,
                        threshold,
                        sampleBits,
                        seed);
        int[] output = new int[mesh.length];
        final int[] remap = new int[vertices];

        VertexCache.optimizeVertexCache(output, mesh, mesh.length, vertices);
        match(nativeResults, "cache", output);
        VertexCache.optimizeVertexCacheStrip(output, mesh, mesh.length, vertices);
        match(nativeResults, "cache-strip", output);
        VertexCache.optimizeVertexCacheFifo(output, mesh, mesh.length, vertices, 12);
        match(nativeResults, "cache-fifo", output);
        Overdraw.optimizeOverdraw(
                output, mesh, mesh.length, positions, vertices, strideBytes, threshold);
        match(nativeResults, "overdraw", output);
        MeshAnalysis.VertexCacheStatistics cache =
                MeshAnalysis.analyzeVertexCache(mesh, mesh.length, vertices, 16, 32, 13);
        match(
                nativeResults,
                "cache-stat",
                cache.verticesTransformed,
                cache.warpsExecuted,
                bits(cache.acmr),
                bits(cache.atvr));
        MeshAnalysis.VertexFetchStatistics fetch =
                MeshAnalysis.analyzeVertexFetch(mesh, mesh.length, vertices, strideBytes);
        match(nativeResults, "fetch-stat", (int) fetch.bytesFetched, bits(fetch.overfetch));

        VertexRemap.generatePositionRemap(remap, positions, vertices, strideBytes);
        match(nativeResults, "position-remap", remap);
        SpatialOrder.spatialSortRemap(remap, positions, vertices, strideBytes);
        match(nativeResults, "spatial-remap", remap);
        SpatialOrder.spatialClusterPoints(remap, positions, vertices, strideBytes, clusterSize);
        match(nativeResults, "spatial-cluster", remap);
        SpatialOrder.spatialSortTriangles(
                output, mesh, mesh.length, positions, vertices, strideBytes);
        match(nativeResults, "spatial-triangles", output);

        ByteBuffer bytes = ByteBuffer.allocate(positions.length * 4).order(ByteOrder.LITTLE_ENDIAN);
        bytes.asFloatBuffer().put(positions);
        byte[] source = bytes.array();
        final byte[] packed = new byte[source.length];
        int count =
                VertexRemap.generateVertexRemap(
                        remap, mesh, mesh.length, source, vertices, strideBytes);
        match(nativeResults, "remap-count", count);
        match(nativeResults, "remap", remap);
        System.arraycopy(mesh, 0, output, 0, mesh.length);
        VertexRemap.remapIndexBuffer(output, output, output.length, remap);
        match(nativeResults, "remap-indices", output);
        VertexRemap.remapVertexBuffer(packed, source, vertices, strideBytes, remap);
        match(nativeResults, "remap-vertices", unsigned(packed, packed.length));

        VertexRemap.Stream[] streams = {
            new VertexRemap.Stream(source, 12, strideBytes),
            new VertexRemap.Stream(source, 4, strideBytes)
        };
        count = VertexRemap.generateVertexRemapMulti(remap, mesh, mesh.length, vertices, streams);
        match(nativeResults, "multi-count", count);
        match(nativeResults, "multi", remap);
        count =
                VertexRemap.generateVertexRemapCustom(
                        remap,
                        mesh,
                        mesh.length,
                        positions,
                        vertices,
                        strideBytes,
                        (int left, int right) -> (left & 1) == (right & 1));
        match(nativeResults, "custom-count", count);
        match(nativeResults, "custom", remap);

        VertexRemap.generateShadowIndexBuffer(
                output, mesh, mesh.length, source, vertices, 12, strideBytes);
        match(nativeResults, "shadow", output);
        VertexRemap.generateShadowIndexBufferMulti(output, mesh, mesh.length, vertices, streams);
        match(nativeResults, "shadow-multi", output);
        count =
                VertexRemap.filterIndexBuffer(
                        output, mesh, mesh.length, source, vertices, 12, strideBytes);
        match(nativeResults, "filter", Arrays.copyOf(output, count));
        count = VertexRemap.filterIndexBufferMulti(output, mesh, mesh.length, vertices, streams);
        match(nativeResults, "filter-multi", Arrays.copyOf(output, count));

        int[] patches = new int[mesh.length * 4];
        IndexTopology.generateAdjacencyIndexBuffer(
                patches, mesh, mesh.length, positions, vertices, strideBytes);
        match(nativeResults, "adjacency", Arrays.copyOf(patches, mesh.length * 2));
        IndexTopology.generateTessellationIndexBuffer(
                patches, mesh, mesh.length, positions, vertices, strideBytes);
        match(nativeResults, "tessellation", patches);
        int[] reorder = new int[vertices + mesh.length / 3];
        count =
                IndexTopology.generateProvokingIndexBuffer(
                        output, reorder, mesh, mesh.length, vertices);
        match(nativeResults, "provoking", output);
        match(nativeResults, "provoking-reorder", Arrays.copyOf(reorder, count));

        count = VertexFetch.optimizeVertexFetchRemap(remap, mesh, mesh.length, vertices);
        match(nativeResults, "fetch-count", count);
        match(nativeResults, "fetch-remap", remap);
        output = mesh.clone();
        Arrays.fill(packed, (byte) 0);
        count =
                VertexFetch.optimizeVertexFetch(
                        packed, output, mesh.length, source, vertices, strideBytes);
        match(nativeResults, "fetch-copy-count", count);
        match(nativeResults, "fetch-indices", output);
        match(nativeResults, "fetch-vertices", unsigned(packed, packed.length));

        int[] strip = new int[TriangleStrip.stripifyBound(mesh.length)];
        count = TriangleStrip.stripify(strip, mesh, mesh.length, vertices, restart);
        match(nativeResults, "strip", Arrays.copyOf(strip, count));
        int[] list = new int[TriangleStrip.unstripifyBound(count)];
        match(nativeResults, "strip-bounds", strip.length, list.length);
        int listCount = TriangleStrip.unstripify(list, strip, count, restart);
        match(nativeResults, "unstrip", Arrays.copyOf(list, listCount));

        int indexBound = IndexCodec.encodeIndexBufferBound(mesh.length, vertices);
        int sequenceBound = IndexCodec.encodeIndexSequenceBound(mesh.length, vertices);
        match(nativeResults, "index-bounds", indexBound, sequenceBound);
        for (int version = 0; version <= 1; version++) {
            byte[] encoded = new byte[indexBound];
            int used =
                    IndexCodec.encodeIndexBuffer(
                            encoded, encoded.length, mesh, mesh.length, version);
            match(nativeResults, "index-" + version, unsigned(encoded, used));
            assertEquals(0, IndexCodec.decodeIndexBuffer(output, output.length, encoded, used));
            match(nativeResults, "index-decode-" + version, output);
            encoded = new byte[sequenceBound];
            used =
                    IndexCodec.encodeIndexSequence(
                            encoded, encoded.length, mesh, mesh.length, version);
            match(nativeResults, "seq-" + version, unsigned(encoded, used));
            assertEquals(0, IndexCodec.decodeIndexSequence(output, output.length, encoded, used));
            match(nativeResults, "seq-decode-" + version, output);
            assertArrayEquals(mesh, output);
        }

        RasterAnalysis.OverdrawStatistics overdraw =
                RasterAnalysis.analyzeOverdraw(mesh, mesh.length, positions, vertices, strideBytes);
        match(
                nativeResults,
                "overdraw-stat",
                (int) overdraw.pixelsCovered,
                (int) overdraw.pixelsShaded,
                bits(overdraw.overdraw));
        RasterAnalysis.CoverageStatistics coverage =
                RasterAnalysis.analyzeCoverage(mesh, mesh.length, positions, vertices, strideBytes);
        match(
                nativeResults,
                "coverage",
                bits(coverage.extent),
                bits(coverage.coverage[0]),
                bits(coverage.coverage[1]),
                bits(coverage.coverage[2]));

        byte[] locks = new byte[vertices];
        float[] attributes = new float[vertices * 2];
        for (int i = 0; i < vertices; i++) {
            locks[i] =
                    (byte)
                            (i % 31 == 0
                                    ? Simplification.VERTEX_LOCK
                                    : i % 11 == 0
                                            ? Simplification.VERTEX_PROTECT
                                            : i % 13 == 0 ? Simplification.VERTEX_PRIORITY : 0);
            attributes[i * 2] = positions[i * stride] * 0.125f;
            attributes[i * 2 + 1] = positions[i * stride + 2] * 0.25f;
        }
        final float[] weights = {0.4f, 0.75f};
        int target = mesh.length / 6 * 3;
        float[] error = new float[1];
        count =
                Simplification.simplify(
                        output,
                        mesh,
                        mesh.length,
                        positions,
                        vertices,
                        strideBytes,
                        target,
                        0.5f,
                        0,
                        error);
        match(nativeResults, "simplify", Arrays.copyOf(output, count));
        match(nativeResults, "simplify-error", bits(error[0]));
        int options =
                Simplification.SPARSE
                        | Simplification.PERMISSIVE
                        | Simplification.PRESERVE_FOLDS
                        | Simplification.ERROR_CLAMPED
                        | Simplification.PRUNE;
        count =
                Simplification.simplifyWithAttributes(
                        output,
                        mesh,
                        mesh.length,
                        positions,
                        vertices,
                        strideBytes,
                        attributes,
                        8,
                        weights,
                        2,
                        locks,
                        target,
                        0.5f,
                        options,
                        error);
        match(nativeResults, "simplify-attributes", Arrays.copyOf(output, count));
        match(nativeResults, "simplify-attributes-error", bits(error[0]));
        float[] updatedPositions = positions.clone();
        output = mesh.clone();
        count =
                Simplification.simplifyWithUpdate(
                        output,
                        output.length,
                        updatedPositions,
                        vertices,
                        strideBytes,
                        attributes,
                        8,
                        weights,
                        2,
                        locks,
                        target,
                        0.5f,
                        options,
                        error);
        match(nativeResults, "simplify-update", Arrays.copyOf(output, count));
        match(nativeResults, "simplify-update-error", bits(error[0]));
        int[] updated = new int[positions.length + attributes.length];
        for (int i = 0; i < positions.length; i++) {
            updated[i] = bits(updatedPositions[i]);
        }
        for (int i = 0; i < attributes.length; i++) {
            updated[positions.length + i] = bits(attributes[i]);
        }
        match(nativeResults, "simplify-update-data", updated);

        count =
                Simplification.simplifySloppy(
                        output,
                        mesh,
                        mesh.length,
                        positions,
                        vertices,
                        strideBytes,
                        locks,
                        target,
                        0.5f,
                        error);
        match(nativeResults, "simplify-sloppy", Arrays.copyOf(output, count));
        match(nativeResults, "simplify-sloppy-error", bits(error[0]));
        count =
                Simplification.simplifyPrune(
                        output, mesh, mesh.length, positions, vertices, strideBytes, 0.125f);
        match(nativeResults, "simplify-prune", Arrays.copyOf(output, count));
        count =
                Simplification.simplifyPoints(
                        remap,
                        positions,
                        vertices,
                        strideBytes,
                        positions,
                        strideBytes,
                        0.25f,
                        vertices / 3);
        match(nativeResults, "simplify-points", Arrays.copyOf(remap, count));
        match(
                nativeResults,
                "simplify-scale",
                bits(Simplification.simplifyScale(positions, vertices, strideBytes)));

        byte[] vertexEncoded = new byte[VertexCodec.encodeVertexBufferBound(vertices, strideBytes)];
        match(nativeResults, "vertex-bound", vertexEncoded.length);
        byte[] vertexDecoded = new byte[source.length];
        int defaultSize =
                VertexCodec.encodeVertexBuffer(
                        vertexEncoded, vertexEncoded.length, source, vertices, strideBytes);
        match(nativeResults, "vertex-default-1", unsigned(vertexEncoded, defaultSize));
        // The JVM API selects the old format per call instead of changing a global setting.
        int legacySize =
                VertexCodec.encodeVertexBufferLevel(
                        vertexEncoded, vertexEncoded.length, source, vertices, strideBytes, 2, 0);
        match(nativeResults, "vertex-default-0", unsigned(vertexEncoded, legacySize));
        for (int version = 0; version <= 1; version++) {
            for (int level = 0; level <= 4; level++) {
                int used =
                        VertexCodec.encodeVertexBufferLevel(
                                vertexEncoded,
                                vertexEncoded.length,
                                source,
                                vertices,
                                strideBytes,
                                level,
                                version);
                match(
                        nativeResults,
                        "vertex-" + version + "-" + level,
                        unsigned(vertexEncoded, used));
                assertEquals(
                        0,
                        VertexCodec.decodeVertexBuffer(
                                vertexDecoded, vertices, strideBytes, vertexEncoded, used));
                assertArrayEquals(source, vertexDecoded);
            }
        }

        int[] quantized = new int[sampleBits.length * 5];
        for (int i = 0; i < sampleBits.length; i++) {
            float value = Float.intBitsToFloat(sampleBits[i]);
            int precision = i % 24;
            quantized[i * 5] = Short.toUnsignedInt(Quantization.quantizeHalf(value));
            quantized[i * 5 + 1] = bits(Quantization.dequantizeHalf((short) sampleBits[i]));
            quantized[i * 5 + 2] = bits(Quantization.quantizeFloat(value, precision));
            float normalized = Float.isNaN(value) ? 0f : value;
            quantized[i * 5 + 3] = Quantization.quantizeUnorm(normalized, precision + 1);
            quantized[i * 5 + 4] = Quantization.quantizeSnorm(normalized, precision + 2);
        }
        match(nativeResults, "quantization", quantized);
        match(
                nativeResults,
                "position-exponent",
                Quantization.computePositionExponent(
                        new float[] {-18.25f, -300000f, -0.5f},
                        new float[] {800.5f, 60f, 10000000f},
                        -16,
                        16));
        compareAdvanced(nativeResults, mesh, positions, vertices, stride, seed);
        if (seed == 999) {
            int[] versions = new int[257 * 2];
            for (int i = -1; i < 256; i++) {
                byte[] header = i < 0 ? new byte[0] : new byte[] {(byte) i};
                versions[(i + 1) * 2] = IndexCodec.decodeIndexVersion(header, header.length);
                versions[(i + 1) * 2 + 1] = VertexCodec.decodeVertexVersion(header, header.length);
            }
            match(nativeResults, "codec-versions", versions);
            compareVertexBlocks(nativeResults);
            compareClosedRemesh(nativeResults);
        }
        assertTrue(nativeResults.isEmpty(), nativeResults.keySet().toString());
    }

    private static void compareAdvanced(
            Map<String, int[]> results,
            int[] mesh,
            float[] positions,
            int vertexCount,
            int stride,
            int seed) {
        int strideBytes = stride * 4;
        int maxVertices = 8;
        int minTriangles = 2;
        int maxTriangles = 6;
        int capacity = Meshlets.buildMeshletsBound(mesh.length, maxVertices, minTriangles);
        Meshlets.Meshlet[] meshlets = new Meshlets.Meshlet[capacity];
        match(results, "meshlet-build-bound", meshlets.length);
        int[] vertices = new int[mesh.length];
        byte[] triangles = new byte[mesh.length];
        for (int kind = 0; kind < 4; kind++) {
            int count;
            switch (kind) {
                case 0:
                    count =
                            Meshlets.buildMeshletsScan(
                                    meshlets,
                                    vertices,
                                    triangles,
                                    mesh,
                                    mesh.length,
                                    vertexCount,
                                    maxVertices,
                                    maxTriangles);
                    break;
                case 1:
                    count =
                            Meshlets.buildMeshlets(
                                    meshlets,
                                    vertices,
                                    triangles,
                                    mesh,
                                    mesh.length,
                                    positions,
                                    vertexCount,
                                    strideBytes,
                                    maxVertices,
                                    maxTriangles,
                                    0.25f);
                    break;
                case 2:
                    count =
                            Meshlets.buildMeshletsFlex(
                                    meshlets,
                                    vertices,
                                    triangles,
                                    mesh,
                                    mesh.length,
                                    positions,
                                    vertexCount,
                                    strideBytes,
                                    maxVertices,
                                    minTriangles,
                                    maxTriangles,
                                    0.25f,
                                    0.5f);
                    break;
                default:
                    count =
                            Meshlets.buildMeshletsSpatial(
                                    meshlets,
                                    vertices,
                                    triangles,
                                    mesh,
                                    mesh.length,
                                    positions,
                                    vertexCount,
                                    strideBytes,
                                    maxVertices,
                                    minTriangles,
                                    maxTriangles,
                                    0.5f);
                    break;
            }
            int[] description = new int[count * 4];
            for (int i = 0; i < count; i++) {
                Meshlets.Meshlet meshlet = meshlets[i];
                description[i * 4] = meshlet.vertexOffset;
                description[i * 4 + 1] = meshlet.triangleOffset;
                description[i * 4 + 2] = meshlet.vertexCount;
                description[i * 4 + 3] = meshlet.triangleCount;
            }
            int vertexEnd =
                    count == 0
                            ? 0
                            : meshlets[count - 1].vertexOffset + meshlets[count - 1].vertexCount;
            int triangleEnd =
                    count == 0
                            ? 0
                            : meshlets[count - 1].triangleOffset
                                    + meshlets[count - 1].triangleCount * 3;
            String name = "meshlet-" + kind;
            match(results, name + "-desc", description);
            match(results, name + "-verts", Arrays.copyOf(vertices, vertexEnd));
            match(results, name + "-tris", unsigned(triangles, triangleEnd));
        }

        int[] localVertices = new int[256];
        byte[] localTriangles = new byte[mesh.length];
        int count =
                MeshletUtilities.extractMeshletIndices(
                        localVertices, localTriangles, mesh, mesh.length);
        match(results, "extract-vertices", Arrays.copyOf(localVertices, count));
        match(results, "extract-triangles", unsigned(localTriangles, mesh.length));
        matchBounds(
                results,
                "sphere",
                MeshletUtilities.computeSphereBounds(positions, vertexCount, strideBytes, null, 0));
        float[] radii = new float[vertexCount];
        for (int i = 0; i < vertexCount; i++) {
            radii[i] = (i % 7) * 0.125f;
        }
        matchBounds(
                results,
                "sphere-with-radii",
                MeshletUtilities.computeSphereBounds(
                        positions, vertexCount, strideBytes, radii, 4));
        matchBounds(
                results,
                "cluster-bounds",
                MeshletUtilities.computeClusterBounds(
                        mesh, mesh.length, positions, vertexCount, strideBytes));
        matchBounds(
                results,
                "meshlet-bounds",
                MeshletUtilities.computeMeshletBounds(
                        localVertices,
                        localTriangles,
                        mesh.length / 3,
                        positions,
                        vertexCount,
                        strideBytes));
        int[] defaultVertices = Arrays.copyOf(localVertices, count);
        byte[] defaultTriangles = localTriangles.clone();
        MeshletUtilities.optimizeMeshlet(defaultVertices, defaultTriangles, mesh.length / 3, count);
        match(results, "meshlet-default-vertices", defaultVertices);
        match(results, "meshlet-default-triangles", unsigned(defaultTriangles, mesh.length));
        MeshletUtilities.optimizeMeshletLevel(
                localVertices, count, localTriangles, mesh.length / 3, seed % 10);
        match(results, "meshlet-opt-vertices", Arrays.copyOf(localVertices, count));
        match(results, "meshlet-opt-triangles", unsigned(localTriangles, mesh.length));
        for (int i = 0; i < count; i++) {
            localVertices[i] += i % 8 == 3 ? 0x80000000 : i % 8 == 5 ? (1 << 20) : 0;
        }
        byte[] encoded = new byte[MeshletCodec.encodeMeshletBound(count, mesh.length / 3)];
        match(results, "meshlet-encode-bound", encoded.length);
        int used =
                MeshletCodec.encodeMeshlet(
                        encoded,
                        encoded.length,
                        localVertices,
                        count,
                        localTriangles,
                        mesh.length / 3);
        match(results, "meshlet-encoded", unsigned(encoded, used));
        int[] decodedVertices = new int[count];
        int[] decodedTriangles = new int[mesh.length / 3];
        assertEquals(
                0,
                MeshletCodec.decodeMeshletRaw(
                        decodedVertices, count, decodedTriangles, mesh.length / 3, encoded, used));
        match(results, "meshlet-decoded-verts", decodedVertices);
        match(results, "meshlet-decoded-tris", decodedTriangles);
        short[] shortVertices = new short[count];
        byte[] byteTriangles = new byte[mesh.length];
        assertEquals(
                0,
                MeshletCodec.decodeMeshlet(
                        shortVertices, count, byteTriangles, mesh.length / 3, encoded, used));
        int[] unsignedVertices = new int[count];
        for (int i = 0; i < count; i++) {
            unsignedVertices[i] = Short.toUnsignedInt(shortVertices[i]);
        }
        match(results, "meshlet-short-verts", unsignedVertices);
        match(results, "meshlet-byte-tris", unsigned(byteTriangles, byteTriangles.length));

        int clusters = (mesh.length + 5) / 6;
        int[] clusterSizes = new int[clusters];
        int[] groups = new int[clusters];
        Arrays.fill(clusterSizes, 6);
        if (clusters > 0) {
            clusterSizes[clusters - 1] = mesh.length - (clusters - 1) * 6;
        }
        for (int spatial = 0; spatial < 2; spatial++) {
            String name = spatial == 0 ? "partition-topology" : "partition-spatial";
            int partitions =
                    ClusterPartition.partitionClusters(
                            groups,
                            mesh,
                            mesh.length,
                            clusterSizes,
                            clusters,
                            spatial == 0 ? null : positions,
                            vertexCount,
                            spatial == 0 ? 0 : strideBytes,
                            3);
            match(results, name + "-count", partitions);
            match(results, name, groups);
        }

        float[] corners = new float[mesh.length * 4];
        TangentSpace.generateNormals(
                corners, mesh, mesh.length, positions, vertexCount, strideBytes, 1.5f, 2.25f);
        matchFloats(results, "normals", corners, mesh.length * 3);
        float[] uv = new float[vertexCount * 2];
        float[] normals = new float[vertexCount * 3];
        float[] filterData = new float[vertexCount * 4];
        for (int i = 0; i < vertexCount; i++) {
            uv[i * 2] = positions[i * stride] * 0.125f;
            uv[i * 2 + 1] = positions[i * stride + 1] * 0.125f;
            normals[i * 3 + 2] = 1f;
            filterData[i * 4] = (i % 17 - 8) * 0.125f;
            filterData[i * 4 + 1] = (i % 7 - 3) * 0.25f;
            filterData[i * 4 + 2] = (i % 11) * -0.0625f;
            filterData[i * 4 + 3] = 0.25f;
        }
        TangentSpace.generateTangents(
                corners,
                mesh,
                mesh.length,
                positions,
                vertexCount,
                strideBytes,
                normals,
                12,
                uv,
                8,
                seed % 4);
        matchFloats(results, "tangents", corners, corners.length);

        for (int filterStride : new int[] {4, 8}) {
            byte[] filtered = new byte[vertexCount * filterStride];
            int precision = filterStride == 4 ? 6 : 12;
            VertexFilters.encodeFilterOct(
                    filtered, vertexCount, filterStride, precision, filterData);
            match(results, "oct-" + filterStride, unsigned(filtered, filtered.length));
            VertexFilters.decodeFilterOct(filtered, vertexCount, filterStride);
            match(results, "oct-dec-" + filterStride, unsigned(filtered, filtered.length));
            VertexFilters.encodeFilterColor(
                    filtered, vertexCount, filterStride, precision, filterData);
            match(results, "color-" + filterStride, unsigned(filtered, filtered.length));
            VertexFilters.decodeFilterColor(filtered, vertexCount, filterStride);
            match(results, "color-dec-" + filterStride, unsigned(filtered, filtered.length));
            if (filterStride == 8) {
                VertexFilters.encodeFilterQuat(
                        filtered, vertexCount, filterStride, precision, filterData);
                match(results, "quat", unsigned(filtered, filtered.length));
                VertexFilters.decodeFilterQuat(filtered, vertexCount, filterStride);
                match(results, "quat-dec", unsigned(filtered, filtered.length));
            }
        }
        int[] exp = new int[vertexCount * 4];
        for (VertexFilters.ExponentMode mode : VertexFilters.ExponentMode.values()) {
            VertexFilters.encodeFilterExp(exp, vertexCount, 16, 15, filterData, mode);
            match(results, "exp-" + mode.ordinal(), exp);
            VertexFilters.decodeFilterExp(exp, vertexCount, 16);
            match(results, "exp-dec-" + mode.ordinal(), exp);
        }

        final int states = seed % 2 == 0 ? 2 : 4;
        int width = 17;
        int height = 13;
        int pitch = 37;
        byte[] texture = new byte[pitch * height];
        for (int i = 0; i < texture.length; i++) {
            texture[i] = (byte) (i * 43 + seed * 31);
        }
        byte[] levels = new byte[mesh.length / 3];
        int[] sources = new int[levels.length];
        final int[] offsets = new int[levels.length];
        int[] maps = new int[levels.length];
        int mapCount =
                OpacityMaps.opacityMapMeasure(
                        levels,
                        sources,
                        maps,
                        mesh,
                        mesh.length,
                        uv,
                        vertexCount,
                        8,
                        width,
                        height,
                        5,
                        seed % 3 == 0 ? 0f : 0.75f);
        match(results, "opacity-levels", unsigned(levels, mapCount));
        match(results, "opacity-sources", Arrays.copyOf(sources, mapCount));
        match(results, "opacity-indices", maps);
        int size = 0;
        for (int i = 0; i < mapCount; i++) {
            offsets[i] = size;
            size += OpacityMaps.opacityMapEntrySize(levels[i], states);
        }
        match(results, "opacity-offsets", Arrays.copyOf(offsets, mapCount));
        byte[] opacity = new byte[size];
        for (int i = 0; i < mapCount; i++) {
            int face = sources[i] * 3;
            byte[] entry = new byte[OpacityMaps.opacityMapEntrySize(levels[i], states)];
            OpacityMaps.opacityMapRasterize(
                    entry,
                    levels[i],
                    states,
                    uvAt(uv, mesh[face]),
                    uvAt(uv, mesh[face + 1]),
                    uvAt(uv, mesh[face + 2]),
                    texture,
                    2,
                    pitch,
                    width,
                    height);
            System.arraycopy(entry, 0, opacity, offsets[i], entry.length);
        }
        match(results, "opacity-raster", unsigned(opacity, opacity.length));
        int compact =
                OpacityMaps.opacityMapCompact(
                        opacity, size, levels, offsets, mapCount, maps, maps.length, states);
        match(results, "opacity-compact-levels", unsigned(levels, compact));
        match(results, "opacity-compact-offsets", Arrays.copyOf(offsets, compact));
        match(results, "opacity-compact-map", maps);
        int compactEnd =
                compact == 0
                        ? 0
                        : offsets[compact - 1]
                                + OpacityMaps.opacityMapEntrySize(levels[compact - 1], states);
        match(results, "opacity-compact-data", unsigned(opacity, compactEnd));

        int resolution = 6 + seed % 7;
        int upper =
                Remeshing.remesh(
                        null,
                        0,
                        mesh,
                        mesh.length,
                        positions,
                        vertexCount,
                        strideBytes,
                        resolution,
                        seed % 4);
        match(results, "remesh-bound", upper);
        float[] remeshed = new float[upper * 9];
        int remeshCount =
                Remeshing.remesh(
                        remeshed,
                        upper,
                        mesh,
                        mesh.length,
                        positions,
                        vertexCount,
                        strideBytes,
                        resolution,
                        seed % 4);
        matchFloats(results, "remesh", remeshed, remeshCount * 9);
    }

    private static float[] uvAt(float[] uv, int index) {
        return new float[] {uv[index * 2], uv[index * 2 + 1]};
    }

    private static void compareVertexBlocks(Map<String, int[]> results) {
        int count = 601;
        for (int stride : new int[] {4, 12, 256}) {
            byte[] data = new byte[count * stride];
            int state = 0x31a52;
            for (int i = 0; i < data.length; i++) {
                state = state * 1664525 + 1013904223;
                int lane = (i % stride) % 4;
                data[i] =
                        (byte)
                                (lane == 0
                                        ? 0
                                        : lane == 1
                                                ? i / stride
                                                : lane == 2 ? state >>> 29 : state >>> 24);
            }
            byte[] encoded = new byte[VertexCodec.encodeVertexBufferBound(count, stride)];
            int used =
                    VertexCodec.encodeVertexBufferLevel(
                            encoded, encoded.length, data, count, stride, 3, 1);
            match(results, "vertex-blocks-" + stride, unsigned(encoded, used));
            byte[] decoded = new byte[data.length];
            assertEquals(0, VertexCodec.decodeVertexBuffer(decoded, count, stride, encoded, used));
            assertArrayEquals(data, decoded);
        }
    }

    private static void compareClosedRemesh(Map<String, int[]> results) {
        float[] positions = {
            0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1
        };
        int[] indices = {
            0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4, 3, 7, 6, 3, 6, 2, 0, 4, 7, 0, 7,
            3, 1, 2, 6, 1, 6, 5
        };
        for (int options = 0; options < 4; options++) {
            int bound =
                    Remeshing.remesh(
                            null, 0, indices, indices.length, positions, 8, 12, 12, options);
            String name = "closed-remesh-" + options;
            match(results, name + "-bound", bound);
            float[] output = new float[bound * 9];
            int count =
                    Remeshing.remesh(
                            output, bound, indices, indices.length, positions, 8, 12, 12, options);
            assertTrue(count > 0);
            matchFloats(results, name, output, count * 9);
        }
    }

    private static void matchBounds(
            Map<String, int[]> results, String name, MeshletUtilities.Bounds bounds) {
        match(
                results,
                name,
                bits(bounds.center[0]),
                bits(bounds.center[1]),
                bits(bounds.center[2]),
                bits(bounds.radius),
                bits(bounds.coneApex[0]),
                bits(bounds.coneApex[1]),
                bits(bounds.coneApex[2]),
                bits(bounds.coneAxis[0]),
                bits(bounds.coneAxis[1]),
                bits(bounds.coneAxis[2]),
                bits(bounds.coneCutoff),
                bounds.coneAxisS8[0],
                bounds.coneAxisS8[1],
                bounds.coneAxisS8[2],
                bounds.coneCutoffS8);
    }

    private static void matchFloats(
            Map<String, int[]> results, String name, float[] values, int count) {
        int[] raw = new int[count];
        for (int i = 0; i < count; i++) {
            raw[i] = bits(values[i]);
        }
        match(results, name, raw);
    }

    private static int[] indices(int seed, int side, int vertices, Random random) {
        if (seed == 0) {
            return new int[0];
        }
        if (seed == 1) {
            return new int[] {0, 0, 0, 1, 2, 3, 3, 1, 2, 1, 3, 2, vertices - 2, 3, 2};
        }
        if (seed == 2) {
            return new int[] {1, 2, 3, 6, 8, 7};
        }
        int[] result = new int[(side - 1) * (side - 1) * 6 + 9];
        int write = 0;
        for (int i = 0; i < side - 1; i++) {
            for (int j = 0; j < side - 1; j++) {
                int a = i * side + j;
                result[write++] = a;
                result[write++] = a + 1;
                result[write++] = a + side;
                result[write++] = a + 1;
                result[write++] = a + side + 1;
                result[write++] = a + side;
            }
        }
        result[write++] = vertices - 2;
        result[write++] = 1;
        result[write++] = side;
        result[write++] = side;
        result[write++] = 1;
        result[write++] = vertices - 1;
        result[write++] = vertices - 4;
        result[write++] = vertices - 5;
        result[write] = vertices - 3;
        if ((seed & 1) != 0) {
            for (int i = 3; i < result.length; i += 3) {
                int other = random.nextInt(i / 3 + 1) * 3;
                for (int j = 0; j < 3; j++) {
                    int temp = result[other + j];
                    result[other + j] = result[i + j];
                    result[i + j] = temp;
                }
            }
        }
        return result;
    }

    private static int bits(float value) {
        return Float.floatToRawIntBits(value);
    }

    private static void match(Map<String, int[]> results, String label, int... actual) {
        assertArrayEquals(results.remove(label), actual, label);
    }

    private static int[] unsigned(byte[] source, int length) {
        int[] result = new int[length];
        for (int i = 0; i < length; i++) {
            result[i] = Byte.toUnsignedInt(source[i]);
        }
        return result;
    }

    private static Map<String, int[]> oracle(
            int vertexCount,
            int stride,
            int[] indices,
            float[] positions,
            int clusterSize,
            int restart,
            float threshold,
            int[] samples,
            int seed)
            throws IOException, InterruptedException {
        Process process =
                new ProcessBuilder(System.getProperty("meshoptimizer.reference"))
                        .redirectError(ProcessBuilder.Redirect.INHERIT)
                        .start();
        try {
            try (DataOutputStream input =
                    new DataOutputStream(new BufferedOutputStream(process.getOutputStream()))) {
                input.writeInt(vertexCount);
                input.writeInt(stride);
                input.writeInt(indices.length);
                input.writeInt(clusterSize);
                input.writeInt(restart);
                input.writeInt(bits(threshold));
                input.writeInt(seed);
                for (int index : indices) {
                    input.writeInt(index);
                }
                for (float position : positions) {
                    input.writeInt(bits(position));
                }
                input.writeInt(samples.length);
                for (int sample : samples) {
                    input.writeInt(sample);
                }
            }

            Map<String, int[]> results = new HashMap<>();
            try (DataInputStream output =
                    new DataInputStream(new BufferedInputStream(process.getInputStream()))) {
                for (int nameLength = output.readInt();
                        nameLength != 0;
                        nameLength = output.readInt()) {
                    String name =
                            new String(output.readNBytes(nameLength), StandardCharsets.US_ASCII);
                    int[] values = new int[output.readInt()];
                    for (int i = 0; i < values.length; i++) {
                        values[i] = output.readInt();
                    }
                    assertNull(results.put(name, values), name);
                }
            }
            assertTrue(process.waitFor(10, TimeUnit.SECONDS), "Reference process timed out");
            assertEquals(0, process.exitValue(), "Reference process failed");
            return results;
        } finally {
            process.destroyForcibly();
        }
    }
}
