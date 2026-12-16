package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/** Per-corner normal and tangent generation based on Mikkelsen (2008). */
public final strictfp class TangentSpace {
    /** Uses the reference tangent weighting scheme. */
    public static final int TANGENT_COMPATIBLE = 1;

    /** Produces zero tangents for isolated degenerate triangles. */
    public static final int TANGENT_ZERO_FALLBACK = 1 << 1;

    private static final int[] NEXT = {1, 2, 0, 1};

    private TangentSpace() {}

    private static float sqrt(float value) {
        return (float) Math.sqrt(value);
    }

    private static boolean equalComponents(float[] data, int left, int right, int count) {
        for (int i = 0; i < count; i++) {
            if (data[left + i] != data[right + i]) {
                return false;
            }
        }
        return true;
    }

    private static void validateGeometry(
            float[] result,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int stride,
            int components) {
        Checks.triangles(indexCount);
        Checks.positions(positions, vertexCount, stride);
        require(result.length >= (long) indexCount * components, "Corner destination too small");
        if (indices == null) {
            require(indexCount == vertexCount, "Unindexed vertex and index counts must match");
        } else {
            Checks.indices(indices, indexCount, vertexCount);
        }
    }

    private static final class Tangent {
        float x, y, z, w;
    }

    private static void computeFaceTangents(
            Tangent[] result,
            int triangleCount,
            int[] indices,
            float[] vertexPositions,
            int vertexPositionsStride,
            float[] vertexUvs,
            int vertexUvsStride) {
        int vertexPositionStrideFloat = vertexPositionsStride / Float.BYTES;
        int vertexUvStrideFloat = vertexUvsStride / Float.BYTES;

        for (int i = 0; i < triangleCount; ++i) {
            int a = indices != null ? indices[i * 3 + 0] : (i * 3 + 0);
            int b = indices != null ? indices[i * 3 + 1] : (i * 3 + 1);
            int c = indices != null ? indices[i * 3 + 2] : (i * 3 + 2);

            int pa = a * vertexPositionStrideFloat;
            int pb = b * vertexPositionStrideFloat;
            int pc = c * vertexPositionStrideFloat;

            int ta = a * vertexUvStrideFloat;
            int tb = b * vertexUvStrideFloat;
            int tc = c * vertexUvStrideFloat;

            // compute face tangents using chain rule, see eq. 42
            float dp1x = vertexPositions[pb + 0] - vertexPositions[pa + 0],
                    dp1y = vertexPositions[pb + 1] - vertexPositions[pa + 1],
                    dp1z = vertexPositions[pb + 2] - vertexPositions[pa + 2];
            float dp2x = vertexPositions[pc + 0] - vertexPositions[pa + 0],
                    dp2y = vertexPositions[pc + 1] - vertexPositions[pa + 1],
                    dp2z = vertexPositions[pc + 2] - vertexPositions[pa + 2];
            float dt1x = vertexUvs[tb + 0] - vertexUvs[ta + 0],
                    dt1y = vertexUvs[tb + 1] - vertexUvs[ta + 1];
            float dt2x = vertexUvs[tc + 0] - vertexUvs[ta + 0],
                    dt2y = vertexUvs[tc + 1] - vertexUvs[ta + 1];

            float rx = dt2y * dp1x - dt1y * dp2x;
            float ry = dt2y * dp1y - dt1y * dp2y;
            float rz = dt2y * dp1z - dt1y * dp2z;

            // .w stores orientation (+1/-1) or 0 for degenerate triangles, see eq. 48
            float det = dt1x * dt2y - dt1y * dt2x;
            float rw = det == 0.f ? 0.f : (det > 0.f ? 1.f : -1.f);

            // treat zero area triangles as degenerate even if their UVs aren't for consistency
            rw =
                    (vertexPositions[pa + 0] == vertexPositions[pb + 0]
                                    && vertexPositions[pa + 1] == vertexPositions[pb + 1]
                                    && vertexPositions[pa + 2] == vertexPositions[pb + 2])
                            ? 0.f
                            : rw;
            rw =
                    (vertexPositions[pa + 0] == vertexPositions[pc + 0]
                                    && vertexPositions[pa + 1] == vertexPositions[pc + 1]
                                    && vertexPositions[pa + 2] == vertexPositions[pc + 2])
                            ? 0.f
                            : rw;
            rw =
                    (vertexPositions[pb + 0] == vertexPositions[pc + 0]
                                    && vertexPositions[pb + 1] == vertexPositions[pc + 1]
                                    && vertexPositions[pb + 2] == vertexPositions[pc + 2])
                            ? 0.f
                            : rw;

            float rl = sqrt(rx * rx + ry * ry + rz * rz);
            float rs = rl != 0.f ? rw / rl : 0.f;

            result[i] = new Tangent();
            result[i].x = rx * rs;
            result[i].y = ry * rs;
            result[i].z = rz * rs;
            result[i].w = rw;
        }
    }

    private static final class Normal {
        float x, y, z;
        boolean id;
    }

    private static void computeFaceNormals(
            Normal[] result,
            int triangleCount,
            int[] indices,
            float[] vertexPositions,
            int vertexPositionsStride) {
        int vertexPositionStrideFloat = vertexPositionsStride / Float.BYTES;

        for (int i = 0; i < triangleCount; ++i) {
            int a = indices != null ? indices[i * 3 + 0] : (i * 3 + 0);
            int b = indices != null ? indices[i * 3 + 1] : (i * 3 + 1);
            int c = indices != null ? indices[i * 3 + 2] : (i * 3 + 2);

            int pa = a * vertexPositionStrideFloat;
            int pb = b * vertexPositionStrideFloat;
            int pc = c * vertexPositionStrideFloat;

            float dp1x = vertexPositions[pb + 0] - vertexPositions[pa + 0],
                    dp1y = vertexPositions[pb + 1] - vertexPositions[pa + 1],
                    dp1z = vertexPositions[pb + 2] - vertexPositions[pa + 2];
            float dp2x = vertexPositions[pc + 0] - vertexPositions[pa + 0],
                    dp2y = vertexPositions[pc + 1] - vertexPositions[pa + 1],
                    dp2z = vertexPositions[pc + 2] - vertexPositions[pa + 2];

            float nx = dp1y * dp2z - dp1z * dp2y;
            float ny = dp1z * dp2x - dp1x * dp2z;
            float nz = dp1x * dp2y - dp1y * dp2x;

            float nl = sqrt(nx * nx + ny * ny + nz * nz);
            float ns = nl != 0.f ? 1.f / nl : 0.f;

            result[i] = new Normal();
            result[i].x = nx * ns;
            result[i].y = ny * ns;
            result[i].z = nz * ns;
            result[i].id = nl != 0.f;
        }
    }

    private static final class CornerAdjacency {
        final int[] offsets;
        final int[] data;

        CornerAdjacency(int[] indices, int indexCount, int[] remap, int vertexCount) {
            offsets = new int[vertexCount + 1];
            data = new int[indexCount];
            for (int i = 0; i < indexCount; i++) {
                offsets[remap[indices == null ? i : indices[i]] + 1]++;
            }
            int start = 0;
            for (int i = 1; i <= vertexCount; i++) {
                int length = offsets[i];
                offsets[i] = start;
                start += length;
            }
            for (int i = 0; i < indexCount; i++) {
                int vertex = remap[indices == null ? i : indices[i]];
                data[offsets[vertex + 1]++] = (i / 3 << 2) | (i % 3);
            }
        }
    }

    private static int follow2(int[] parents, int index) {
        while (index != parents[index]) {
            int parent = parents[index];
            parents[index] = parents[parent];
            index = parent;
        }

        return index;
    }

    private static void mergeTangentGroups(
            int[] groups,
            int[] facegroups,
            int[] facesign,
            int[] data,
            int offset,
            int count,
            int[] indices,
            int[] remap) {

        for (int i = 0; i < count; ++i) {
            int ti = data[offset + i] >> 2;
            int cib = ti * 3 + NEXT[(data[offset + i] & 3) + 0];
            int cic = ti * 3 + NEXT[(data[offset + i] & 3) + 1];

            int nib = indices != null ? remap[indices[cib]] : remap[cib];
            int nic = indices != null ? remap[indices[cic]] : remap[cic];

            for (int j = i + 1; j < count; ++j) {
                int tj = data[offset + j] >> 2;
                int cjb = tj * 3 + NEXT[(data[offset + j] & 3) + 0];
                int cjc = tj * 3 + NEXT[(data[offset + j] & 3) + 1];

                int njb = indices != null ? remap[indices[cjb]] : remap[cjb];
                int njc = indices != null ? remap[indices[cjc]] : remap[cjc];

                // merge tangent groups if triangles are adjacent and orientations agree or either
                // one is degenerate
                if ((njb == nic || njc == nib) && (facesign[ti] | facesign[tj]) != 3) {
                    // if either triangle is degenerate, it could have been assigned to a concrete
                    // orientation; we need to confirm that via facegroups
                    if ((facesign[ti] & facesign[tj]) == 0) {
                        int gti = follow2(facegroups, ti);
                        int gtj = follow2(facegroups, tj);

                        // skip merge if orientations diverge; otherwise, union the groups with gti
                        // as the root
                        if (gti != gtj) {
                            if ((facesign[gti] | facesign[gtj]) == 3) continue;

                            facegroups[gtj] = gti;
                            facesign[gti] |= facesign[gtj];
                        }
                    }

                    // union tangent groups for individual corners with gi as the root; the
                    // orientations must match due to facegroups check above
                    int gi = follow2(groups, ti * 3 + (data[offset + i] & 3));
                    int gj = follow2(groups, tj * 3 + (data[offset + j] & 3));

                    if (gi != gj) groups[gj] = gi;
                }
            }
        }
    }

    private static void mergeNormalGroups(
            int[] groups,
            int[] data,
            int offset,
            int count,
            int[] indices,
            int[] remap,
            Normal[] faceNormals,
            float creaseCutoff) {

        for (int i = 0; i < count; ++i) {
            int ti = data[offset + i] >> 2;
            int cib = ti * 3 + NEXT[(data[offset + i] & 3) + 0];
            int cic = ti * 3 + NEXT[(data[offset + i] & 3) + 1];

            int nib = indices != null ? remap[indices[cib]] : remap[cib];
            int nic = indices != null ? remap[indices[cic]] : remap[cic];

            Normal fi = faceNormals[ti];

            for (int j = i + 1; j < count; ++j) {
                int tj = data[offset + j] >> 2;
                int cjb = tj * 3 + NEXT[(data[offset + j] & 3) + 0];
                int cjc = tj * 3 + NEXT[(data[offset + j] & 3) + 1];

                int njb = indices != null ? remap[indices[cjb]] : remap[cjb];
                int njc = indices != null ? remap[indices[cjc]] : remap[cjc];

                Normal fj = faceNormals[tj];

                // merge normal groups if triangles are adjacent and normal angle is below crease
                // threshold
                if ((njb == nic || njc == nib)
                        && fi.x * fj.x + fi.y * fj.y + fi.z * fj.z > creaseCutoff
                        && fi.id == fj.id) {
                    // union normal groups for individual corners with gi as the root
                    int gi = follow2(groups, ti * 3 + (data[offset + i] & 3));
                    int gj = follow2(groups, tj * 3 + (data[offset + j] & 3));

                    if (gi != gj) groups[gj] = gi;
                }
            }
        }
    }

    private static float optacos(float x) {
        // approximation for acos(x) = sqrt(1 - abs(x)) * 2-degree polynomial, max error ~5e-4
        float ax = Math.abs(x);
        ax = ax > 1.f ? 1.f : ax;
        float r = 1.570337f + ax * (-0.2053972f + ax * 0.05147786f);
        r *= sqrt(1.0f - ax);
        return x < 0.f ? 3.1415926f - r : r;
    }

    private static void accumulateTangents(
            float[] result,
            int[] groups,
            int[] indices,
            int indexCount,
            Tangent[] faceTangents,
            float[] vertexPositions,
            int vertexPositionsStride,
            float[] vertexNormals,
            int vertexNormalsStride,
            int options) {

        int vertexPositionStrideFloat = vertexPositionsStride / Float.BYTES;
        int vertexNormalStrideFloat = vertexNormalsStride / Float.BYTES;

        int faceCount = indexCount / 3;

        for (int i = 0; i < faceCount; ++i) {
            Tangent t = faceTangents[i];

            if (t.w == 0.f) continue;

            for (int k = 0; k < 3; ++k) {
                int r = groups[i * 3 + k] * 4;

                int a = indices != null ? indices[i * 3 + k] : (i * 3 + k);
                int b = indices != null ? indices[i * 3 + NEXT[k]] : (i * 3 + NEXT[k]);
                int c = indices != null ? indices[i * 3 + NEXT[k + 1]] : (i * 3 + NEXT[k + 1]);

                int pa = a * vertexPositionStrideFloat;
                int pb = b * vertexPositionStrideFloat;
                int pc = c * vertexPositionStrideFloat;

                int n = a * vertexNormalStrideFloat;

                // reproject tangent vector onto vertex normal
                float sd =
                        t.x * vertexNormals[n + 0]
                                + t.y * vertexNormals[n + 1]
                                + t.z * vertexNormals[n + 2];
                float sx = t.x - vertexNormals[n + 0] * sd,
                        sy = t.y - vertexNormals[n + 1] * sd,
                        sz = t.z - vertexNormals[n + 2] * sd;
                float sl = sqrt(sx * sx + sy * sy + sz * sz);

                // compute incident angle for weighting, in tangent plane
                // note: this step is absent from the paper, reference implementation computes angle
                // after projecting edges to tangent plane...
                float dp1x = vertexPositions[pb + 0] - vertexPositions[pa + 0],
                        dp1y = vertexPositions[pb + 1] - vertexPositions[pa + 1],
                        dp1z = vertexPositions[pb + 2] - vertexPositions[pa + 2];
                float dp2x = vertexPositions[pc + 0] - vertexPositions[pa + 0],
                        dp2y = vertexPositions[pc + 1] - vertexPositions[pa + 1],
                        dp2z = vertexPositions[pc + 2] - vertexPositions[pa + 2];

                float dp1d =
                        dp1x * vertexNormals[n + 0]
                                + dp1y * vertexNormals[n + 1]
                                + dp1z * vertexNormals[n + 2];
                float dp2d =
                        dp2x * vertexNormals[n + 0]
                                + dp2y * vertexNormals[n + 1]
                                + dp2z * vertexNormals[n + 2];

                dp1x -= vertexNormals[n + 0] * dp1d;
                dp1y -= vertexNormals[n + 1] * dp1d;
                dp1z -= vertexNormals[n + 2] * dp1d;
                dp2x -= vertexNormals[n + 0] * dp2d;
                dp2y -= vertexNormals[n + 1] * dp2d;
                dp2z -= vertexNormals[n + 2] * dp2d;

                float dp1l = dp1x * dp1x + dp1y * dp1y + dp1z * dp1z;
                float dp2l = dp2x * dp2x + dp2y * dp2y + dp2z * dp2z;
                float dpl = sqrt(dp1l * dp2l);

                float cosa =
                        (dp1x * dp2x + dp1y * dp2y + dp1z * dp2z) * (dpl == 0.f ? 0.f : 1.f / dpl);
                float angle = optacos(cosa); // optacos handles clamping to [-1..1]

                // accumulate renormalized tangent weighted by angle
                float w = angle * (sl == 0.f ? 0.f : 1.f / sl);

                // weight larger adjacent triangles more to reduce interpolation artifacts from
                // slivers; this deviates from reference implementation for higher quality
                if ((options & TANGENT_COMPATIBLE) == 0) w *= dpl;

                result[r + 0] += sx * w;
                result[r + 1] += sy * w;
                result[r + 2] += sz * w;
            }
        }
    }

    private static void accumulateNormals(
            float[] result,
            int[] groups,
            int[] indices,
            int indexCount,
            Normal[] faceNormals,
            float[] vertexPositions,
            int vertexPositionsStride) {

        int vertexPositionStrideFloat = vertexPositionsStride / Float.BYTES;

        int faceCount = indexCount / 3;

        for (int i = 0; i < faceCount; ++i) {
            Normal n = faceNormals[i];

            for (int k = 0; k < 3; ++k) {
                int r = groups[i * 3 + k] * 3;

                int a = indices != null ? indices[i * 3 + k] : (i * 3 + k);
                int b = indices != null ? indices[i * 3 + NEXT[k]] : (i * 3 + NEXT[k]);
                int c = indices != null ? indices[i * 3 + NEXT[k + 1]] : (i * 3 + NEXT[k + 1]);

                int pa = a * vertexPositionStrideFloat;
                int pb = b * vertexPositionStrideFloat;
                int pc = c * vertexPositionStrideFloat;

                // compute incident angle for weighting
                float dp1x = vertexPositions[pb + 0] - vertexPositions[pa + 0],
                        dp1y = vertexPositions[pb + 1] - vertexPositions[pa + 1],
                        dp1z = vertexPositions[pb + 2] - vertexPositions[pa + 2];
                float dp2x = vertexPositions[pc + 0] - vertexPositions[pa + 0],
                        dp2y = vertexPositions[pc + 1] - vertexPositions[pa + 1],
                        dp2z = vertexPositions[pc + 2] - vertexPositions[pa + 2];

                float dp1l = dp1x * dp1x + dp1y * dp1y + dp1z * dp1z;
                float dp2l = dp2x * dp2x + dp2y * dp2y + dp2z * dp2z;
                float dpl = sqrt(dp1l * dp2l);

                float cosa =
                        (dp1x * dp2x + dp1y * dp2y + dp1z * dp2z) * (dpl == 0.f ? 0.f : 1.f / dpl);
                float angle = optacos(cosa); // optacos handles clamping to [-1..1]

                // accumulate normal weighted by angle and edge length product; this weighting
                // scheme matches the default scheme used for tangents
                float w = angle * dpl;

                result[r + 0] += n.x * w;
                result[r + 1] += n.y * w;
                result[r + 2] += n.z * w;
            }
        }
    }

    private static void smoothNormals(
            float[] result, float[] scratch, int[] groups, int indexCount, float alpha) {

        int faceCount = indexCount / 3;

        Arrays.fill(scratch, 0f);

        // for each triangle, accumulate normal deltas alongside each edge in both directions
        for (int i = 0; i < faceCount; ++i) {
            for (int k = 0; k < 3; ++k) {
                int ga = groups[i * 3 + k];
                int gb = groups[i * 3 + NEXT[k]];

                int na = ga * 3;
                int nb = gb * 3;

                // normal alignment is symmetric; we compute it once per edge and use dp^2 for
                // stronger alignment
                float dp =
                        result[na + 0] * result[nb + 0]
                                + result[na + 1] * result[nb + 1]
                                + result[na + 2] * result[nb + 2];
                float w = (dp > 0.f ? dp * dp : 0.f);

                float nx = (result[nb + 0] - result[na + 0]) * w,
                        ny = (result[nb + 1] - result[na + 1]) * w,
                        nz = (result[nb + 2] - result[na + 2]) * w;

                // accumulate deltas; the last component is used to compute delta averages below
                int sa = ga * 4;
                int sb = gb * 4;

                scratch[sa + 0] += nx;
                scratch[sa + 1] += ny;
                scratch[sa + 2] += nz;
                scratch[sa + 3] += 1.f;

                scratch[sb + 0] -= nx;
                scratch[sb + 1] -= ny;
                scratch[sb + 2] -= nz;
                scratch[sb + 3] += 1.f;
            }
        }

        // apply average delta to group roots and renormalize the results
        for (int i = 0; i < indexCount; ++i)
            if (groups[i] == i && scratch[i * 4 + 3] > 0.f) {
                int r = i * 3;
                int s = i * 4;

                float sw = alpha / scratch[s + 3];
                float rx = result[r + 0] + scratch[s + 0] * sw,
                        ry = result[r + 1] + scratch[s + 1] * sw,
                        rz = result[r + 2] + scratch[s + 2] * sw;

                float rl = sqrt(rx * rx + ry * ry + rz * rz);
                float rs = rl == 0.f ? 0.f : 1.f / rl;

                result[r + 0] = rx * rs;
                result[r + 1] = ry * rs;
                result[r + 2] = rz * rs;
            }
    }

    /** Computes a tangent and orientation for each triangle corner. */
    public static void generateTangents(
            float[] result,
            int[] indices,
            int indexCount,
            float[] vertexPositions,
            int vertexCount,
            int vertexPositionsStride,
            float[] vertexNormals,
            int vertexNormalsStride,
            float[] vertexUvs,
            int vertexUvsStride,
            int options) {

        validateGeometry(
                result,
                indices,
                indexCount,
                vertexPositions,
                vertexCount,
                vertexPositionsStride,
                4);
        require(
                (options & ~(TANGENT_COMPATIBLE | TANGENT_ZERO_FALLBACK)) == 0,
                "Invalid tangent options");

        int faceCount = indexCount / 3;

        // compute vertex remap to unique vertex index
        int[] remap = new int[vertexCount];
        int normalStride = Checks.positions(vertexNormals, vertexCount, vertexNormalsStride);
        require(
                vertexUvsStride >= 8
                        && vertexUvsStride <= 256
                        && vertexUvsStride % Float.BYTES == 0,
                "Invalid texture coordinate stride");
        int uvStride = vertexUvsStride / Float.BYTES;
        Checks.records(vertexUvs.length, vertexCount, 2, uvStride);
        VertexRemap.generatePositionRemap(
                remap,
                vertexPositions,
                vertexCount,
                vertexPositionsStride,
                (left, right) ->
                        equalComponents(vertexNormals, left * normalStride, right * normalStride, 3)
                                && equalComponents(
                                        vertexUvs, left * uvStride, right * uvStride, 2));

        // build adjacency information
        CornerAdjacency adjacency = new CornerAdjacency(indices, indexCount, remap, vertexCount);

        // compute per-triangle tangents
        Tangent[] faceTangents = new Tangent[faceCount];
        computeFaceTangents(
                faceTangents,
                faceCount,
                indices,
                vertexPositions,
                vertexPositionsStride,
                vertexUvs,
                vertexUvsStride);

        // compute per-corner tangent groups: triangles adjacent to the same vertex with the same
        // orientation are merged in strips
        int[] groups = new int[indexCount];
        for (int i = 0; i < indexCount; ++i) groups[i] = (i);

        // compute per-face orientation groups: degenerate triangles are merged with adjacent
        // non-degenerate ones and inherit their orientation, stored as a bitmask
        int[] facegroups = new int[faceCount];
        int[] facesign = new int[faceCount];

        for (int i = 0; i < faceCount; ++i) {
            facegroups[i] = (i);
            facesign[i] = (faceTangents[i].w > 0.f ? 1 : 0) | (faceTangents[i].w < 0.f ? 2 : 0);
        }

        for (int i = 0; i < vertexCount; ++i)
            if (adjacency.offsets[i + 1] != adjacency.offsets[i])
                mergeTangentGroups(
                        groups,
                        facegroups,
                        facesign,
                        adjacency.data,
                        adjacency.offsets[i],
                        adjacency.offsets[i + 1] - adjacency.offsets[i],
                        indices,
                        remap);

        for (int i = 0; i < indexCount; ++i) groups[i] = follow2(groups, (i));

        // accumulate tangents into their own respective groups
        Arrays.fill(result, 0, indexCount * 4, 0f);
        accumulateTangents(
                result,
                groups,
                indices,
                indexCount,
                faceTangents,
                vertexPositions,
                vertexPositionsStride,
                vertexNormals,
                vertexNormalsStride,
                options);

        // finalize tangent signs for each face using facegroups
        for (int i = 0; i < faceCount; ++i) {
            int fg = follow2(facegroups, (i));
            float w =
                    (facesign[fg] & 1) != 0
                            ? 1.f
                            : -1.f; // note: if face is degenerate, we canonicalize to -1 for
                                    // consistency

            result[(i * 3 + 0) * 4 + 3] =
                    result[(i * 3 + 1) * 4 + 3] = result[(i * 3 + 2) * 4 + 3] = w;
        }

        // finalize tangent vectors by normalizing roots and propagating the rest
        for (int i = 0; i < indexCount; ++i)
            if (groups[i] == i) {
                int r = i * 4;
                float l =
                        sqrt(
                                result[r + 0] * result[r + 0]
                                        + result[r + 1] * result[r + 1]
                                        + result[r + 2] * result[r + 2]);
                float s = l == 0.f ? 0.f : 1.f / l;

                result[r + 0] *= s;
                result[r + 1] *= s;
                result[r + 2] *= s;

                // for isolated degenerate triangles, use (1, 0, 0) tangent for consistency
                result[r + 0] =
                        (l == 0.f && (options & TANGENT_ZERO_FALLBACK) == 0) ? 1.f : result[r + 0];
            }

        for (int i = 0; i < indexCount; ++i)
            if (groups[i] != i)
                System.arraycopy(
                        result, groups[i] * 4, result, i * 4, 3); // .w was set per face earlier
    }

    /** Computes a normal for each triangle corner, with crease detection and optional smoothing. */
    public static void generateNormals(
            float[] result,
            int[] indices,
            int indexCount,
            float[] vertexPositions,
            int vertexCount,
            int vertexPositionsStride,
            float creaseAngle,
            float smoothing) {

        validateGeometry(
                result,
                indices,
                indexCount,
                vertexPositions,
                vertexCount,
                vertexPositionsStride,
                3);
        require(
                creaseAngle >= 0f && creaseAngle <= 3.1415927f && smoothing >= 0f,
                "Invalid normal crease angle or smoothing");

        int faceCount = indexCount / 3;
        float creaseCutoff = (float) Math.cos(creaseAngle);

        // compute vertex remap to unique vertex index
        int[] remap = new int[vertexCount];
        VertexRemap.generatePositionRemap(
                remap, vertexPositions, vertexCount, vertexPositionsStride);

        // build adjacency information
        CornerAdjacency adjacency = new CornerAdjacency(indices, indexCount, remap, vertexCount);

        // compute per-triangle normals
        Normal[] faceNormals = new Normal[faceCount];
        computeFaceNormals(faceNormals, faceCount, indices, vertexPositions, vertexPositionsStride);

        // compute per-corner normal groups: triangles adjacent to the same vertex with similar
        // normals are merged in strips
        int[] groups = new int[indexCount];
        for (int i = 0; i < indexCount; ++i) groups[i] = (i);

        for (int i = 0; i < vertexCount; ++i)
            if (adjacency.offsets[i + 1] != adjacency.offsets[i])
                mergeNormalGroups(
                        groups,
                        adjacency.data,
                        adjacency.offsets[i],
                        adjacency.offsets[i + 1] - adjacency.offsets[i],
                        indices,
                        remap,
                        faceNormals,
                        creaseCutoff);

        for (int i = 0; i < indexCount; ++i) groups[i] = follow2(groups, (i));

        // accumulate normals into their own respective groups
        Arrays.fill(result, 0, indexCount * 3, 0f);
        accumulateNormals(
                result,
                groups,
                indices,
                indexCount,
                faceNormals,
                vertexPositions,
                vertexPositionsStride);

        // normalize accumulated normals; we need to do this before smoothing as smoothing expects
        // normalized inputs
        for (int i = 0; i < indexCount; ++i)
            if (groups[i] == i) {
                int r = i * 3;
                float l =
                        sqrt(
                                result[r + 0] * result[r + 0]
                                        + result[r + 1] * result[r + 1]
                                        + result[r + 2] * result[r + 2]);
                float s = l == 0.f ? 0.f : 1.f / l;

                result[r + 0] *= s;
                result[r + 1] *= s;
                result[r + 2] *= s;
            }

        if (smoothing > 0.f) {
            int passes = (int) Math.ceil(smoothing);
            passes = passes < 10 ? passes : 10; // clamp to avoid pathological cases

            float[] scratch = new float[indexCount * 4];

            for (int pass = 0; pass < passes; ++pass) {
                float rem = smoothing - (float) (pass);
                float alpha = 0.5f * (rem < 1.f ? rem : 1.f);

                smoothNormals(result, scratch, groups, indexCount, alpha);
            }
        }

        // finalize normal vectors by propagating the rest
        for (int i = 0; i < indexCount; ++i)
            if (groups[i] != i) System.arraycopy(result, groups[i] * 3, result, i * 3, 3);
    }
}
