#include "meshoptimizer.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <cstring>
#include <vector>

// The driver only marshals data to and from the upstream public API.
static uint32_t read_u32()
{
    unsigned char raw[4];
    if (!std::cin.read(reinterpret_cast<char*>(raw), sizeof(raw)))
        std::exit(2);
    return uint32_t(raw[0]) << 24 | uint32_t(raw[1]) << 16 | uint32_t(raw[2]) << 8 | raw[3];
}

static void write_u32(uint32_t value)
{
    char raw[4] = {char(value >> 24), char(value >> 16), char(value >> 8), char(value)};
    std::cout.write(raw, sizeof(raw));
}

static uint32_t bits(float value)
{
    uint32_t result;
    std::memcpy(&result, &value, sizeof(result));
    return result;
}

static float from_bits(uint32_t value)
{
    float result;
    std::memcpy(&result, &value, sizeof(result));
    return result;
}

template <typename T>
static void write(const char* label, const std::vector<T>& data, size_t count)
{
    uint32_t length = uint32_t(std::strlen(label));
    write_u32(length);
    std::cout.write(label, length);
    write_u32(uint32_t(count));
    for (size_t i = 0; i < count; ++i)
        write_u32(uint32_t(data[i]));
}

static void write(const char* label, const std::vector<uint32_t>& data)
{
    write(label, data, data.size());
}

static void write_floats(const char* label, const std::vector<float>& values, size_t count)
{
    std::vector<uint32_t> raw(count);
    for (size_t i = 0; i < count; ++i)
        raw[i] = bits(values[i]);
    write(label, raw);
}

static void write_bounds(const char* label, const meshopt_Bounds& bounds)
{
    std::vector<uint32_t> raw = {bits(bounds.center[0]), bits(bounds.center[1]), bits(bounds.center[2]),
        bits(bounds.radius), bits(bounds.cone_apex[0]), bits(bounds.cone_apex[1]), bits(bounds.cone_apex[2]),
        bits(bounds.cone_axis[0]), bits(bounds.cone_axis[1]), bits(bounds.cone_axis[2]), bits(bounds.cone_cutoff),
        uint32_t(bounds.cone_axis_s8[0]), uint32_t(bounds.cone_axis_s8[1]), uint32_t(bounds.cone_axis_s8[2]),
        uint32_t(bounds.cone_cutoff_s8)};
    write(label, raw);
}

static void advanced(const uint32_t* indices, size_t index_count, const float* positions, size_t vertex_count,
    size_t stride, uint32_t seed)
{
    const size_t stride_bytes = stride * sizeof(float);
    const size_t max_vertices = 8, min_triangles = 2, max_triangles = 6;
    size_t bound = meshopt_buildMeshletsBound(index_count, max_vertices, min_triangles);
    write("meshlet-build-bound", {uint32_t(bound)});
    std::vector<meshopt_Meshlet> meshlets(bound);
    std::vector<uint32_t> vertices(index_count);
    std::vector<unsigned char> triangles(index_count);
    for (int kind = 0; kind < 4; ++kind)
    {
        size_t count;
        if (kind == 0)
            count = meshopt_buildMeshletsScan(meshlets.data(), vertices.data(), triangles.data(),
                indices, index_count, vertex_count, max_vertices, max_triangles);
        else if (kind == 1)
            count = meshopt_buildMeshlets(meshlets.data(), vertices.data(), triangles.data(),
                indices, index_count, positions, vertex_count, stride_bytes, max_vertices, max_triangles, 0.25f);
        else if (kind == 2)
            count = meshopt_buildMeshletsFlex(meshlets.data(), vertices.data(), triangles.data(),
                indices, index_count, positions, vertex_count, stride_bytes, max_vertices, min_triangles,
                max_triangles, 0.25f, 0.5f);
        else
            count = meshopt_buildMeshletsSpatial(meshlets.data(), vertices.data(), triangles.data(),
                indices, index_count, positions, vertex_count, stride_bytes, max_vertices, min_triangles,
                max_triangles, 0.5f);
        std::string label = "meshlet-" + std::to_string(kind);
        std::vector<uint32_t> desc;
        size_t vertex_end = 0, triangle_end = 0;
        for (size_t i = 0; i < count; ++i)
        {
            const meshopt_Meshlet& m = meshlets[i];
            desc.insert(desc.end(), {m.vertex_offset, m.triangle_offset, m.vertex_count, m.triangle_count});
            vertex_end = m.vertex_offset + m.vertex_count;
            triangle_end = m.triangle_offset + m.triangle_count * 3;
        }
        write((label + "-desc").c_str(), desc);
        write((label + "-verts").c_str(), vertices, vertex_end);
        write((label + "-tris").c_str(), triangles, triangle_end);
    }

    std::vector<uint32_t> local_vertices(256);
    std::vector<unsigned char> local_triangles(index_count);
    size_t count = meshopt_extractMeshletIndices(local_vertices.data(), local_triangles.data(), indices, index_count);
    write("extract-vertices", local_vertices, count);
    write("extract-triangles", local_triangles, index_count);
    write_bounds("sphere", meshopt_computeSphereBounds(positions, vertex_count, stride_bytes, nullptr, 0));
    std::vector<float> radii(vertex_count);
    for (size_t i = 0; i < vertex_count; ++i)
        radii[i] = float(i % 7) * 0.125f;
    write_bounds("sphere-with-radii", meshopt_computeSphereBounds(positions, vertex_count, stride_bytes, radii.data(), 4));
    write_bounds("cluster-bounds", meshopt_computeClusterBounds(indices, index_count, positions, vertex_count,
        stride_bytes));
    write_bounds("meshlet-bounds", meshopt_computeMeshletBounds(local_vertices.data(), local_triangles.data(),
        index_count / 3, positions, vertex_count, stride_bytes));

    auto default_vertices = local_vertices;
    auto default_triangles = local_triangles;
    meshopt_optimizeMeshlet(default_vertices.data(), default_triangles.data(), index_count / 3, count);
    write("meshlet-default-vertices", default_vertices, count);
    write("meshlet-default-triangles", default_triangles, index_count);

    int level = seed % 10;
    meshopt_optimizeMeshletLevel(local_vertices.data(), count, local_triangles.data(), index_count / 3, level);
    write("meshlet-opt-vertices", local_vertices, count);
    write("meshlet-opt-triangles", local_triangles, index_count);
    // Mix sequential indices, small deltas, and values requiring the four-byte fallback.
    for (size_t i = 0; i < count; ++i)
        local_vertices[i] += i % 8 == 3 ? 0x80000000u : i % 8 == 5 ? (1u << 20) : 0u;
    std::vector<unsigned char> encoded(meshopt_encodeMeshletBound(count, index_count / 3));
    write("meshlet-encode-bound", {uint32_t(encoded.size())});
    size_t used = meshopt_encodeMeshlet(encoded.data(), encoded.size(), local_vertices.data(), count,
        local_triangles.data(), index_count / 3);
    write("meshlet-encoded", encoded, used);
    // Raw decoding requires output storage rounded up to 16 bytes.
    std::vector<uint32_t> decoded_vertices((count + 3) & ~size_t(3));
    std::vector<uint32_t> decoded_triangles((index_count / 3 + 3) & ~size_t(3));
    if (meshopt_decodeMeshletRaw(decoded_vertices.data(), count, decoded_triangles.data(), index_count / 3,
        encoded.data(), used) != 0)
        std::exit(6);
    write("meshlet-decoded-verts", decoded_vertices, count);
    write("meshlet-decoded-tris", decoded_triangles, index_count / 3);

    std::vector<uint16_t> short_vertices((count + 1) & ~size_t(1));
    std::vector<unsigned char> byte_triangles((index_count + 3) & ~size_t(3));
    if (meshopt_decodeMeshlet(short_vertices.data(), count, 2, byte_triangles.data(), index_count / 3, 3,
        encoded.data(), used) != 0)
        std::exit(7);
    write("meshlet-short-verts", short_vertices, count);
    write("meshlet-byte-tris", byte_triangles, index_count);

    const size_t clusters = (index_count + 5) / 6;
    std::vector<uint32_t> cluster_sizes(clusters, 6), groups(clusters);
    if (clusters)
        cluster_sizes.back() = uint32_t(index_count - (clusters - 1) * 6);
    for (int spatial = 0; spatial < 2; ++spatial)
    {
        std::string name = spatial == 0 ? "partition-topology" : "partition-spatial";
        size_t partitions = meshopt_partitionClusters(groups.data(), indices, index_count, cluster_sizes.data(),
            clusters, spatial ? positions : nullptr, vertex_count, spatial ? stride_bytes : 0, 3);
        write((name + "-count").c_str(), {uint32_t(partitions)});
        write(name.c_str(), groups);
    }

    std::vector<float> corner_result(index_count * 4);
    meshopt_generateNormals(corner_result.data(), indices, index_count, positions, vertex_count, stride_bytes,
        1.5f, 2.25f);
    write_floats("normals", corner_result, index_count * 3);
    std::vector<float> uv(vertex_count * 2), normals(vertex_count * 3), filter_data(vertex_count * 4);
    for (size_t i = 0; i < vertex_count; ++i)
    {
        uv[i * 2] = positions[i * stride] * 0.125f;
        uv[i * 2 + 1] = positions[i * stride + 1] * 0.125f;
        normals[i * 3 + 2] = 1.f;
        filter_data[i * 4] = float(int(i % 17) - 8) * 0.125f;
        filter_data[i * 4 + 1] = float(int(i % 7) - 3) * 0.25f;
        filter_data[i * 4 + 2] = float(i % 11) * -0.0625f;
        filter_data[i * 4 + 3] = 0.25f;
    }
    meshopt_generateTangents(corner_result.data(), indices, index_count, positions, vertex_count, stride_bytes,
        normals.data(), 12, uv.data(), 8, seed % 4);
    write_floats("tangents", corner_result, index_count * 4);
    for (int filter_stride : {4, 8})
    {
        std::vector<unsigned char> filtered(vertex_count * filter_stride);
        int precision = filter_stride == 4 ? 6 : 12;
        std::string suffix = std::to_string(filter_stride);
        meshopt_encodeFilterOct(filtered.data(), vertex_count, filter_stride, precision, filter_data.data());
        write(("oct-" + suffix).c_str(), filtered, filtered.size());
        meshopt_decodeFilterOct(filtered.data(), vertex_count, filter_stride);
        write(("oct-dec-" + suffix).c_str(), filtered, filtered.size());
        meshopt_encodeFilterColor(filtered.data(), vertex_count, filter_stride, precision, filter_data.data());
        write(("color-" + suffix).c_str(), filtered, filtered.size());
        meshopt_decodeFilterColor(filtered.data(), vertex_count, filter_stride);
        write(("color-dec-" + suffix).c_str(), filtered, filtered.size());
        if (filter_stride == 8)
        {
            meshopt_encodeFilterQuat(filtered.data(), vertex_count, filter_stride, precision, filter_data.data());
            write("quat", filtered, filtered.size());
            meshopt_decodeFilterQuat(filtered.data(), vertex_count, filter_stride);
            write("quat-dec", filtered, filtered.size());
        }
    }
    std::vector<uint32_t> exp(vertex_count * 4);
    for (int mode = 0; mode < 4; ++mode)
    {
        std::string suffix = std::to_string(mode);
        meshopt_encodeFilterExp(exp.data(), vertex_count, 16, 15, filter_data.data(), meshopt_EncodeExpMode(mode));
        write(("exp-" + suffix).c_str(), exp);
        meshopt_decodeFilterExp(exp.data(), vertex_count, 16);
        write(("exp-dec-" + suffix).c_str(), exp);
    }

    int states = seed % 2 == 0 ? 2 : 4;
    int w = 17, h = 13, pitch = 37;
    std::vector<unsigned char> texture(pitch * h);
    for (size_t i = 0; i < texture.size(); ++i)
        texture[i] = static_cast<unsigned char>(i * 43 + seed * 31);
    std::vector<unsigned char> levels(index_count / 3);
    std::vector<uint32_t> sources(index_count / 3), offsets(index_count / 3);
    std::vector<int> maps(index_count / 3);
    size_t map_count = meshopt_opacityMapMeasure(levels.data(), sources.data(), maps.data(), indices, index_count,
        uv.data(), vertex_count, 8, w, h, 5, seed % 3 == 0 ? 0.f : 0.75f);
    write("opacity-levels", levels, map_count);
    write("opacity-sources", sources, map_count);
    write("opacity-indices", maps, maps.size());
    std::vector<unsigned char> opacity;
    for (size_t i = 0; i < map_count; ++i)
    {
        size_t offset = opacity.size();
        offsets[i] = uint32_t(offset);
        opacity.resize(offset + meshopt_opacityMapEntrySize(levels[i], states));
        size_t face = sources[i] * 3;
        meshopt_opacityMapRasterize(opacity.data() + offset, levels[i], states, &uv[indices[face] * 2],
            &uv[indices[face + 1] * 2], &uv[indices[face + 2] * 2], texture.data(), 2, pitch, w, h);
    }
    write("opacity-offsets", offsets, map_count);
    write("opacity-raster", opacity, opacity.size());
    size_t compact = meshopt_opacityMapCompact(opacity.data(), opacity.size(), levels.data(), offsets.data(),
        map_count, maps.data(), maps.size(), states);
    write("opacity-compact-levels", levels, compact);
    write("opacity-compact-offsets", offsets, compact);
    write("opacity-compact-map", maps, maps.size());
    size_t opacity_end = compact == 0 ? 0 : offsets[compact - 1] + meshopt_opacityMapEntrySize(levels[compact - 1], states);
    write("opacity-compact-data", opacity, opacity_end);

    int resolution = 6 + seed % 7;
    size_t triangle_bound = meshopt_remesh(nullptr, 0, indices, index_count, positions, vertex_count,
        stride_bytes, resolution, seed % 4);
    write("remesh-bound", {uint32_t(triangle_bound)});
    // A non-null pointer requests triangulation even if the upper bound is zero.
    std::vector<float> remeshed(std::max(size_t(1), triangle_bound * 9));
    size_t remesh_count = meshopt_remesh(remeshed.data(), triangle_bound, indices, index_count, positions,
        vertex_count, stride_bytes, resolution, seed % 4);
    write_floats("remesh", remeshed, remesh_count * 9);
}

static void check_vertex_blocks()
{
    const size_t count = 601;
    for (size_t stride : {size_t(4), size_t(12), size_t(256)})
    {
        std::vector<unsigned char> data(count * stride);
        uint32_t state = 0x31a52u;
        for (size_t i = 0; i < data.size(); ++i)
        {
            state = state * 1664525u + 1013904223u;
            size_t lane = (i % stride) % 4;
            data[i] = lane == 0 ? 0 : lane == 1 ? static_cast<unsigned char>(i / stride) :
                lane == 2 ? static_cast<unsigned char>(state >> 29) : static_cast<unsigned char>(state >> 24);
        }
        std::vector<unsigned char> encoded(meshopt_encodeVertexBufferBound(count, stride));
        size_t used = meshopt_encodeVertexBufferLevel(encoded.data(), encoded.size(), data.data(), count, stride, 3, 1);
        std::string name = "vertex-blocks-" + std::to_string(stride);
        write(name.c_str(), encoded, used);
    }
}

static void check_closed_remesh()
{
    const float positions[] = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1};
    const uint32_t indices[] = {0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
        3, 7, 6, 3, 6, 2, 0, 4, 7, 0, 7, 3, 1, 2, 6, 1, 6, 5};
    for (unsigned int options = 0; options < 4; ++options)
    {
        const size_t bound = meshopt_remesh(nullptr, 0, indices, 36, positions, 8, 12, 12, options);
        std::vector<float> output(bound * 9);
        const size_t count = meshopt_remesh(output.data(), bound, indices, 36, positions, 8, 12, 12, options);
        std::string name = "closed-remesh-" + std::to_string(options);
        write((name + "-bound").c_str(), {uint32_t(bound)});
        write_floats(name.c_str(), output, count * 9);
    }
}

int main()
{
    const size_t vertex_count = read_u32();
    const size_t stride = read_u32();
    const size_t index_count = read_u32();
    const size_t point_group = read_u32();
    const unsigned int restart = read_u32();
    const float threshold = from_bits(read_u32());
    const uint32_t seed = read_u32();
    std::vector<uint32_t> indices(index_count);
    std::vector<float> positions(vertex_count * stride);
    for (size_t i = 0; i < index_count; ++i)
        indices[i] = read_u32();
    for (size_t i = 0; i < positions.size(); ++i)
        positions[i] = from_bits(read_u32());
    const size_t samples = read_u32();
    std::vector<uint32_t> sample_bits(samples);
    for (size_t i = 0; i < samples; ++i)
        sample_bits[i] = read_u32();

    const size_t stride_bytes = stride * sizeof(float);
    const uint32_t empty_index = 0;
    const uint32_t* src = indices.empty() ? &empty_index : indices.data();
    const float* pos = positions.data();
    std::vector<uint32_t> output(index_count);
    std::vector<uint32_t> remap(vertex_count);

    meshopt_optimizeVertexCache(output.data(), src, index_count, vertex_count);
    write("cache", output);
    meshopt_optimizeVertexCacheStrip(output.data(), src, index_count, vertex_count);
    write("cache-strip", output);
    meshopt_optimizeVertexCacheFifo(output.data(), src, index_count, vertex_count, 12);
    write("cache-fifo", output);
    meshopt_optimizeOverdraw(output.data(), src, index_count, pos, vertex_count, stride_bytes, threshold);
    write("overdraw", output);

    meshopt_VertexCacheStatistics cache = meshopt_analyzeVertexCache(src, index_count, vertex_count, 16, 32, 13);
    write("cache-stat", {cache.vertices_transformed, cache.warps_executed, bits(cache.acmr), bits(cache.atvr)});
    meshopt_VertexFetchStatistics fetch = meshopt_analyzeVertexFetch(src, index_count, vertex_count, stride_bytes);
    write("fetch-stat", {fetch.bytes_fetched, bits(fetch.overfetch)});

    meshopt_generatePositionRemap(remap.data(), pos, vertex_count, stride_bytes);
    write("position-remap", remap);
    meshopt_spatialSortRemap(remap.data(), pos, vertex_count, stride_bytes);
    write("spatial-remap", remap);
    meshopt_spatialClusterPoints(remap.data(), pos, vertex_count, stride_bytes, point_group);
    write("spatial-cluster", remap);
    meshopt_spatialSortTriangles(output.data(), src, index_count, pos, vertex_count, stride_bytes);
    write("spatial-triangles", output);

    size_t count = meshopt_generateVertexRemap(remap.data(), src, index_count, pos, vertex_count, stride_bytes);
    write("remap-count", {uint32_t(count)});
    write("remap", remap);
    output = indices;
    meshopt_remapIndexBuffer(output.data(), output.data(), index_count, remap.data());
    write("remap-indices", output);
    std::vector<unsigned char> packed(vertex_count * stride_bytes, 0);
    meshopt_remapVertexBuffer(packed.data(), pos, vertex_count, stride_bytes, remap.data());
    write("remap-vertices", packed, packed.size());

    const meshopt_Stream streams[] = {{pos, 3 * sizeof(float), stride_bytes},
                                      {pos, sizeof(float), stride_bytes}};
    count = meshopt_generateVertexRemapMulti(remap.data(), src, index_count, vertex_count, streams, 2);
    write("multi-count", {uint32_t(count)});
    write("multi", remap);
    count = meshopt_generateVertexRemapCustom(remap.data(), src, index_count, pos, vertex_count, stride_bytes,
        [](void*, unsigned int left, unsigned int right) { return int((left & 1) == (right & 1)); }, nullptr);
    write("custom-count", {uint32_t(count)});
    write("custom", remap);

    meshopt_generateShadowIndexBuffer(output.data(), src, index_count, pos, vertex_count, 12, stride_bytes);
    write("shadow", output);
    meshopt_generateShadowIndexBufferMulti(output.data(), src, index_count, vertex_count, streams, 2);
    write("shadow-multi", output);
    count = meshopt_filterIndexBuffer(output.data(), src, index_count, pos, vertex_count, 12, stride_bytes);
    write("filter", output, count);
    count = meshopt_filterIndexBufferMulti(output.data(), src, index_count, vertex_count, streams, 2);
    write("filter-multi", output, count);

    std::vector<uint32_t> patches(index_count * 4);
    meshopt_generateAdjacencyIndexBuffer(patches.data(), src, index_count, pos, vertex_count, stride_bytes);
    write("adjacency", patches, index_count * 2);
    meshopt_generateTessellationIndexBuffer(patches.data(), src, index_count, pos, vertex_count, stride_bytes);
    write("tessellation", patches);

    std::vector<uint32_t> reorder(vertex_count + index_count / 3);
    count = meshopt_generateProvokingIndexBuffer(output.data(), reorder.data(), src, index_count, vertex_count);
    write("provoking", output);
    write("provoking-reorder", reorder, count);

    count = meshopt_optimizeVertexFetchRemap(remap.data(), src, index_count, vertex_count);
    write("fetch-count", {uint32_t(count)});
    write("fetch-remap", remap);
    output = indices;
    std::fill(packed.begin(), packed.end(), 0);
    count = meshopt_optimizeVertexFetch(packed.data(), output.data(), index_count, pos, vertex_count, stride_bytes);
    write("fetch-copy-count", {uint32_t(count)});
    write("fetch-indices", output);
    write("fetch-vertices", packed, packed.size());

    std::vector<uint32_t> strip(meshopt_stripifyBound(index_count));
    count = meshopt_stripify(strip.data(), src, index_count, vertex_count, restart);
    write("strip", strip, count);
    std::vector<uint32_t> unstrip(meshopt_unstripifyBound(count));
    write("strip-bounds", {uint32_t(strip.size()), uint32_t(unstrip.size())});
    size_t unstrip_count = meshopt_unstripify(unstrip.data(), strip.empty() ? &empty_index : strip.data(), count, restart);
    write("unstrip", unstrip, unstrip_count);

    for (int version = 0; version <= 1; ++version)
    {
        meshopt_encodeIndexVersion(version);
        std::vector<unsigned char> encoded(meshopt_encodeIndexBufferBound(index_count, vertex_count));
        if (version == 0)
            write("index-bounds", {uint32_t(encoded.size()), uint32_t(meshopt_encodeIndexSequenceBound(index_count, vertex_count))});
        size_t used = meshopt_encodeIndexBuffer(encoded.data(), encoded.size(), src, index_count);
        write(version == 0 ? "index-0" : "index-1", encoded, used);
        int status = meshopt_decodeIndexBuffer(output.data(), index_count, 4, encoded.data(), used);
        if (status != 0)
            return 3;
        write(version == 0 ? "index-decode-0" : "index-decode-1", output);
        encoded.resize(meshopt_encodeIndexSequenceBound(index_count, vertex_count));
        used = meshopt_encodeIndexSequence(encoded.data(), encoded.size(), src, index_count);
        write(version == 0 ? "seq-0" : "seq-1", encoded, used);
        if (meshopt_decodeIndexSequence(output.data(), index_count, 4, encoded.data(), used) != 0)
            return 8;
        write(version == 0 ? "seq-decode-0" : "seq-decode-1", output);
    }

    auto overdraw = meshopt_analyzeOverdraw(src, index_count, pos, vertex_count, stride_bytes);
    write("overdraw-stat", {overdraw.pixels_covered, overdraw.pixels_shaded, bits(overdraw.overdraw)});
    auto coverage = meshopt_analyzeCoverage(src, index_count, pos, vertex_count, stride_bytes);
    write("coverage", {bits(coverage.extent), bits(coverage.coverage[0]), bits(coverage.coverage[1]),
        bits(coverage.coverage[2])});

    std::vector<unsigned char> locks(vertex_count);
    std::vector<float> attributes(vertex_count * 2);
    for (size_t i = 0; i < vertex_count; ++i)
    {
        locks[i] = static_cast<unsigned char>(i % 31 == 0 ? meshopt_SimplifyVertex_Lock :
            i % 11 == 0 ? meshopt_SimplifyVertex_Protect : i % 13 == 0 ? meshopt_SimplifyVertex_Priority : 0);
        attributes[i * 2] = positions[i * stride] * 0.125f;
        attributes[i * 2 + 1] = positions[i * stride + 2] * 0.25f;
    }
    const float weights[] = {0.4f, 0.75f};
    const size_t target = (index_count / 6) * 3;
    float error = 0;
    count = meshopt_simplify(output.data(), src, index_count, pos, vertex_count, stride_bytes, target, 0.5f, 0, &error);
    write("simplify", output, count);
    write("simplify-error", {bits(error)});
    const unsigned int options = meshopt_SimplifySparse | meshopt_SimplifyPermissive |
        meshopt_SimplifyPreserveFolds | meshopt_SimplifyErrorClamped | meshopt_SimplifyPrune;
    count = meshopt_simplifyWithAttributes(output.data(), src, index_count, pos, vertex_count, stride_bytes,
        attributes.data(), 8, weights, 2, locks.data(), target, 0.5f, options, &error);
    write("simplify-attributes", output, count);
    write("simplify-attributes-error", {bits(error)});
    std::vector<float> updating_positions = positions;
    output = indices;
    count = meshopt_simplifyWithUpdate(output.data(), index_count, updating_positions.data(), vertex_count, stride_bytes,
        attributes.data(), 8, weights, 2, locks.data(), target, 0.5f, options, &error);
    write("simplify-update", output, count);
    write("simplify-update-error", {bits(error)});
    std::vector<uint32_t> updated;
    for (float value : updating_positions)
        updated.push_back(bits(value));
    for (float value : attributes)
        updated.push_back(bits(value));
    write("simplify-update-data", updated);

    count = meshopt_simplifySloppy(output.data(), src, index_count, pos, vertex_count, stride_bytes,
        locks.data(), target, 0.5f, &error);
    write("simplify-sloppy", output, count);
    write("simplify-sloppy-error", {bits(error)});
    count = meshopt_simplifyPrune(output.data(), src, index_count, pos, vertex_count, stride_bytes, 0.125f);
    write("simplify-prune", output, count);
    count = meshopt_simplifyPoints(remap.data(), pos, vertex_count, stride_bytes, pos, stride_bytes, 0.25f,
        vertex_count / 3);
    write("simplify-points", remap, count);
    write("simplify-scale", {bits(meshopt_simplifyScale(pos, vertex_count, stride_bytes))});

    std::vector<unsigned char> encoded(meshopt_encodeVertexBufferBound(vertex_count, stride_bytes));
    write("vertex-bound", {uint32_t(encoded.size())});
    for (int version = 0; version <= 1; ++version)
    {
        meshopt_encodeVertexVersion(version);
        size_t default_size = meshopt_encodeVertexBuffer(encoded.data(), encoded.size(), pos,
            vertex_count, stride_bytes);
        write(version == 0 ? "vertex-default-0" : "vertex-default-1", encoded, default_size);
        for (int level = 0; level <= 4; ++level)
        {
            size_t used = meshopt_encodeVertexBufferLevel(encoded.data(), encoded.size(), pos, vertex_count,
                stride_bytes, level, version);
            std::string name = "vertex-" + std::to_string(version) + "-" + std::to_string(level);
            write(name.c_str(), encoded, used);
            std::vector<unsigned char> decoded(vertex_count * stride_bytes);
            if (meshopt_decodeVertexBuffer(decoded.data(), vertex_count, stride_bytes, encoded.data(), used) != 0)
                return 4;
            if (vertex_count && std::memcmp(decoded.data(), pos, decoded.size()) != 0)
                return 5;
        }
    }

    std::vector<uint32_t> quantized;
    for (size_t i = 0; i < samples; ++i)
    {
        float value = from_bits(sample_bits[i]);
        int precision = int(i % 24);
        unsigned short half = meshopt_quantizeHalf(value);
        quantized.push_back(half);
        quantized.push_back(bits(meshopt_dequantizeHalf(static_cast<unsigned short>(sample_bits[i]))));
        quantized.push_back(bits(meshopt_quantizeFloat(value, precision)));
        // The normalized integer formats describe real inputs, unlike the bitwise float formats above.
        float normalized = (sample_bits[i] & 0x7fffffff) > 0x7f800000 ? 0.f : value;
        quantized.push_back(uint32_t(meshopt_quantizeUnorm(normalized, precision + 1)));
        quantized.push_back(uint32_t(meshopt_quantizeSnorm(normalized, precision + 2)));
    }
    write("quantization", quantized);
    const float minv[3] = {-18.25f, -300000.f, -0.5f};
    const float maxv[3] = {800.5f, 60.f, 10000000.f};
    write("position-exponent", {uint32_t(meshopt_computePositionExponent(minv, maxv, -16, 16))});
    advanced(src, index_count, pos, vertex_count, stride, seed);
    if (seed == 999)
    {
        // Include the empty input and every possible byte header, including unsupported versions.
        std::vector<uint32_t> versions;
        for (int i = -1; i < 256; ++i)
        {
            unsigned char header = static_cast<unsigned char>(i);
            versions.push_back(uint32_t(meshopt_decodeIndexVersion(&header, i < 0 ? 0 : 1)));
            versions.push_back(uint32_t(meshopt_decodeVertexVersion(&header, i < 0 ? 0 : 1)));
        }
        write("codec-versions", versions);
        check_vertex_blocks();
        check_closed_remesh();
    }
    write_u32(0);
}
