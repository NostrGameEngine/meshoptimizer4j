package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;

/**
 * Per-corner normal and tangent generation based on Mikkelsen (2008).
 */
public final strictfp class TangentSpace {
    /**
     * Uses the reference tangent weighting scheme.
     */
    public static final int TANGENT_COMPATIBLE = 1;

    /**
     * Produces zero tangents for isolated degenerate triangles.
     */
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
        private float vx;
        private float vy;
        private float vz;
        private float orientation;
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
            float dp1x = vertexPositions[pb + 0] - vertexPositions[pa + 0];
            float dp1y = vertexPositions[pb + 1] - vertexPositions[pa + 1];
            float dp1z = vertexPositions[pb + 2] - vertexPositions[pa + 2];
            float dp2x = vertexPositions[pc + 0] - vertexPositions[pa + 0];
            float dp2y = vertexPositions[pc + 1] - vertexPositions[pa + 1];
            float dp2z = vertexPositions[pc + 2] - vertexPositions[pa + 2];
            float dt1x = vertexUvs[tb + 0] - vertexUvs[ta + 0];
            float dt1y = vertexUvs[tb + 1] - vertexUvs[ta + 1];
            float dt2x = vertexUvs[tc + 0] - vertexUvs[ta + 0];
            float dt2y = vertexUvs[tc + 1] - vertexUvs[ta + 1];

            final float rx = dt2y * dp1x - dt1y * dp2x;
            final float ry = dt2y * dp1y - dt1y * dp2y;
            final float rz = dt2y * dp1z - dt1y * dp2z;

            // Orientation is +1 or -1 for valid triangles and 0 for degenerate ones (eq. 48).
            float det = dt1x * dt2y - dt1y * dt2x;
            float rw = det == 0.0f ? 0.0f : (det > 0.0f ? 1.0f : -1.0f);

            // Coincident vertices make a face degenerate even when its UVs are distinct.
            if (equalComponents(vertexPositions, pa, pb, 3)
                    || equalComponents(vertexPositions, pa, pc, 3)
                    || equalComponents(vertexPositions, pb, pc, 3)) {
                rw = 0.0f;
            }

            float rl = sqrt(rx * rx + ry * ry + rz * rz);
            float rs = rl != 0.0f ? rw / rl : 0.0f;

            result[i] = new Tangent();
            result[i].vx = rx * rs;
            result[i].vy = ry * rs;
            result[i].vz = rz * rs;
            result[i].orientation = rw;
        }
    }

    private static final class Normal {
        private float vx;
        private float vy;
        private float vz;
        private boolean hasArea;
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

            float dp1x = vertexPositions[pb + 0] - vertexPositions[pa + 0];
            float dp1y = vertexPositions[pb + 1] - vertexPositions[pa + 1];
            float dp1z = vertexPositions[pb + 2] - vertexPositions[pa + 2];
            float dp2x = vertexPositions[pc + 0] - vertexPositions[pa + 0];
            float dp2y = vertexPositions[pc + 1] - vertexPositions[pa + 1];
            float dp2z = vertexPositions[pc + 2] - vertexPositions[pa + 2];

            float nx = dp1y * dp2z - dp1z * dp2y;
            float ny = dp1z * dp2x - dp1x * dp2z;
            float nz = dp1x * dp2y - dp1y * dp2x;

            float nl = sqrt(nx * nx + ny * ny + nz * nz);
            float ns = nl != 0.0f ? 1.0f / nl : 0.0f;

            result[i] = new Normal();
            result[i].vx = nx * ns;
            result[i].vy = ny * ns;
            result[i].vz = nz * ns;
            result[i].hasArea = nl != 0.0f;
        }
    }

    private static final class CornerAdjacency {
        private final int[] offsets;
        private final int[] data;

        private CornerAdjacency(int[] indices, int indexCount, int[] remap, int vertexCount) {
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

    private static int findGroupRoot(int[] parents, int index) {
        while (index != parents[index]) {
            int parent = parents[index];
            parents[index] = parents[parent];
            index = parent;
        }

        return index;
    }

    private static void mergeTangentGroups(
            int[] groups,
            int[] faceGroups,
            int[] faceSigns,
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
                if ((njb == nic || njc == nib) && (faceSigns[ti] | faceSigns[tj]) != 3) {
                    // if either triangle is degenerate, it could have been assigned to a concrete
                    // orientation; we need to confirm that via faceGroups
                    if ((faceSigns[ti] & faceSigns[tj]) == 0) {
                        int gti = findGroupRoot(faceGroups, ti);
                        int gtj = findGroupRoot(faceGroups, tj);

                        // skip merge if orientations diverge; otherwise, union the groups with gti
                        // as the root
                        if (gti != gtj) {
                            if ((faceSigns[gti] | faceSigns[gtj]) == 3) {
                                continue;
                            }

                            faceGroups[gtj] = gti;
                            faceSigns[gti] |= faceSigns[gtj];
                        }
                    }

                    // union tangent groups for individual corners with gi as the root; the
                    // orientations must match due to faceGroups check above
                    int gi = findGroupRoot(groups, ti * 3 + (data[offset + i] & 3));
                    int gj = findGroupRoot(groups, tj * 3 + (data[offset + j] & 3));

                    if (gi != gj) {
                        groups[gj] = gi;
                    }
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
                        && fi.vx * fj.vx + fi.vy * fj.vy + fi.vz * fj.vz > creaseCutoff
                        && fi.hasArea == fj.hasArea) {
                    // union normal groups for individual corners with gi as the root
                    int gi = findGroupRoot(groups, ti * 3 + (data[offset + i] & 3));
                    int gj = findGroupRoot(groups, tj * 3 + (data[offset + j] & 3));

                    if (gi != gj) {
                        groups[gj] = gi;
                    }
                }
            }
        }
    }

    private static float approximateAcos(float x) {
        // approximation for acos(x) = sqrt(1 - abs(x)) * 2-degree polynomial, max error ~5e-4
        // Clamp the absolute cosine to handle roundoff in normalized dot products.
        float ax = Math.abs(x);
        ax = ax > 1.0f ? 1.0f : ax;
        float r = 1.570337f + ax * (-0.2053972f + ax * 0.05147786f);
        r *= sqrt(1.0f - ax);
        return x < 0.0f ? 3.1415926f - r : r;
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

            if (t.orientation == 0.0f) {
                continue;
            }

            for (int k = 0; k < 3; ++k) {
                final int r = groups[i * 3 + k] * 4;

                int a = indices != null ? indices[i * 3 + k] : (i * 3 + k);
                int b = indices != null ? indices[i * 3 + NEXT[k]] : (i * 3 + NEXT[k]);
                int c = indices != null ? indices[i * 3 + NEXT[k + 1]] : (i * 3 + NEXT[k + 1]);

                int pa = a * vertexPositionStrideFloat;
                int pb = b * vertexPositionStrideFloat;
                int pc = c * vertexPositionStrideFloat;

                int n = a * vertexNormalStrideFloat;

                // reproject tangent vector onto vertex normal
                float sd =
                        t.vx * vertexNormals[n + 0]
                                + t.vy * vertexNormals[n + 1]
                                + t.vz * vertexNormals[n + 2];
                float sx = t.vx - vertexNormals[n + 0] * sd;
                float sy = t.vy - vertexNormals[n + 1] * sd;
                float sz = t.vz - vertexNormals[n + 2] * sd;
                final float sl = sqrt(sx * sx + sy * sy + sz * sz);

                // compute incident angle for weighting, in tangent plane
                // note: this step is absent from the paper, reference implementation computes angle
                // after projecting edges to tangent plane...
                float dp1x = vertexPositions[pb + 0] - vertexPositions[pa + 0];
                float dp1y = vertexPositions[pb + 1] - vertexPositions[pa + 1];
                float dp1z = vertexPositions[pb + 2] - vertexPositions[pa + 2];
                float dp2x = vertexPositions[pc + 0] - vertexPositions[pa + 0];
                float dp2y = vertexPositions[pc + 1] - vertexPositions[pa + 1];
                float dp2z = vertexPositions[pc + 2] - vertexPositions[pa + 2];

                float dp1d =
                        dp1x * vertexNormals[n + 0]
                                + dp1y * vertexNormals[n + 1]
                                + dp1z * vertexNormals[n + 2];
                final float dp2d =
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
                        (dp1x * dp2x + dp1y * dp2y + dp1z * dp2z) * (dpl == 0.0f ? 0.0f : 1.0f / dpl);
                float angle = approximateAcos(cosa);

                // accumulate renormalized tangent weighted by angle
                float w = angle * (sl == 0.0f ? 0.0f : 1.0f / sl);

                // weight larger adjacent triangles more to reduce interpolation artifacts from
                // slivers; this deviates from reference implementation for higher quality
                if ((options & TANGENT_COMPATIBLE) == 0) {
                    w *= dpl;
                }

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
                float dp1x = vertexPositions[pb + 0] - vertexPositions[pa + 0];
                float dp1y = vertexPositions[pb + 1] - vertexPositions[pa + 1];
                float dp1z = vertexPositions[pb + 2] - vertexPositions[pa + 2];
                float dp2x = vertexPositions[pc + 0] - vertexPositions[pa + 0];
                float dp2y = vertexPositions[pc + 1] - vertexPositions[pa + 1];
                float dp2z = vertexPositions[pc + 2] - vertexPositions[pa + 2];

                float dp1l = dp1x * dp1x + dp1y * dp1y + dp1z * dp1z;
                float dp2l = dp2x * dp2x + dp2y * dp2y + dp2z * dp2z;
                float dpl = sqrt(dp1l * dp2l);

                float cosa =
                        (dp1x * dp2x + dp1y * dp2y + dp1z * dp2z) * (dpl == 0.0f ? 0.0f : 1.0f / dpl);
                float angle = approximateAcos(cosa);

                // accumulate normal weighted by angle and edge length product; this weighting
                // scheme matches the default scheme used for tangents
                float w = angle * dpl;

                result[r + 0] += n.vx * w;
                result[r + 1] += n.vy * w;
                result[r + 2] += n.vz * w;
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
                float w = (dp > 0.0f ? dp * dp : 0.0f);

                float nx = (result[nb + 0] - result[na + 0]) * w;
                float ny = (result[nb + 1] - result[na + 1]) * w;
                float nz = (result[nb + 2] - result[na + 2]) * w;

                // accumulate deltas; the last component is used to compute delta averages below
                int sa = ga * 4;
                final int sb = gb * 4;

                scratch[sa + 0] += nx;
                scratch[sa + 1] += ny;
                scratch[sa + 2] += nz;
                scratch[sa + 3] += 1.0f;

                scratch[sb + 0] -= nx;
                scratch[sb + 1] -= ny;
                scratch[sb + 2] -= nz;
                scratch[sb + 3] += 1.0f;
            }
        }

        // apply average delta to group roots and renormalize the results
        for (int i = 0; i < indexCount; ++i) {
            if (groups[i] == i && scratch[i * 4 + 3] > 0.0f) {
                int r = i * 3;
                int s = i * 4;

                float sw = alpha / scratch[s + 3];
                float rx = result[r + 0] + scratch[s + 0] * sw;
                float ry = result[r + 1] + scratch[s + 1] * sw;
                float rz = result[r + 2] + scratch[s + 2] * sw;

                float rl = sqrt(rx * rx + ry * ry + rz * rz);
                float rs = rl == 0.0f ? 0.0f : 1.0f / rl;

                result[r + 0] = rx * rs;
                result[r + 1] = ry * rs;
                result[r + 2] = rz * rs;
            }
        }
    }

    /**
     * Computes a tangent and orientation for each triangle corner.
     */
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

        final int faceCount = indexCount / 3;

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
                (int left, int right) ->
                        equalComponents(vertexNormals, left * normalStride, right * normalStride, 3)
                                && equalComponents(
                                        vertexUvs, left * uvStride, right * uvStride, 2));

        // build adjacency information
        final CornerAdjacency adjacency = new CornerAdjacency(indices, indexCount, remap, vertexCount);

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
        for (int i = 0; i < indexCount; ++i) {
            groups[i] = i;
        }

        // compute per-face orientation groups: degenerate triangles are merged with adjacent
        // non-degenerate ones and inherit their orientation, stored as a bitmask
        int[] faceGroups = new int[faceCount];
        int[] faceSigns = new int[faceCount];

        for (int i = 0; i < faceCount; ++i) {
            faceGroups[i] = i;
            float orientation = faceTangents[i].orientation;
            faceSigns[i] = (orientation > 0.0f ? 1 : 0) | (orientation < 0.0f ? 2 : 0);
        }

        for (int i = 0; i < vertexCount; ++i) {
            if (adjacency.offsets[i + 1] != adjacency.offsets[i]) {
                mergeTangentGroups(
                        groups,
                        faceGroups,
                        faceSigns,
                        adjacency.data,
                        adjacency.offsets[i],
                        adjacency.offsets[i + 1] - adjacency.offsets[i],
                        indices,
                        remap);
            }
        }

        for (int i = 0; i < indexCount; ++i) {
            groups[i] = findGroupRoot(groups, i);
        }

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

        // finalize tangent signs for each face using faceGroups
        for (int i = 0; i < faceCount; ++i) {
            int fg = findGroupRoot(faceGroups, i);
            // Degenerate faces without a sign use the same negative orientation.
            float sign = (faceSigns[fg] & 1) != 0 ? 1.0f : -1.0f;
            result[(i * 3 + 0) * 4 + 3] = sign;
            result[(i * 3 + 1) * 4 + 3] = sign;
            result[(i * 3 + 2) * 4 + 3] = sign;
        }

        // finalize tangent vectors by normalizing roots and propagating the rest
        for (int i = 0; i < indexCount; ++i) {
            if (groups[i] == i) {
                int r = i * 4;
                float l =
                        sqrt(
                                result[r + 0] * result[r + 0]
                                        + result[r + 1] * result[r + 1]
                                        + result[r + 2] * result[r + 2]);
                float s = l == 0.0f ? 0.0f : 1.0f / l;

                result[r + 0] *= s;
                result[r + 1] *= s;
                result[r + 2] *= s;

                // for isolated degenerate triangles, use (1, 0, 0) tangent for consistency
                result[r + 0] =
                        (l == 0.0f && (options & TANGENT_ZERO_FALLBACK) == 0) ? 1.0f : result[r + 0];
            }
        }

        for (int i = 0; i < indexCount; ++i) {
            if (groups[i] != i) {
                // Keep the face sign in the fourth component.
                System.arraycopy(result, groups[i] * 4, result, i * 4, 3);
            }
        }
    }

    /**
     * Computes a normal for each triangle corner, with crease detection and optional smoothing.
     */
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
        final float creaseCutoff = (float) Math.cos(creaseAngle);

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
        for (int i = 0; i < indexCount; ++i) {
            groups[i] = i;
        }

        for (int i = 0; i < vertexCount; ++i) {
            if (adjacency.offsets[i + 1] != adjacency.offsets[i]) {
                mergeNormalGroups(
                        groups,
                        adjacency.data,
                        adjacency.offsets[i],
                        adjacency.offsets[i + 1] - adjacency.offsets[i],
                        indices,
                        remap,
                        faceNormals,
                        creaseCutoff);
            }
        }

        for (int i = 0; i < indexCount; ++i) {
            groups[i] = findGroupRoot(groups, i);
        }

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
        for (int i = 0; i < indexCount; ++i) {
            if (groups[i] == i) {
                int r = i * 3;
                float l =
                        sqrt(
                                result[r + 0] * result[r + 0]
                                        + result[r + 1] * result[r + 1]
                                        + result[r + 2] * result[r + 2]);
                float s = l == 0.0f ? 0.0f : 1.0f / l;

                result[r + 0] *= s;
                result[r + 1] *= s;
                result[r + 2] *= s;
            }
        }

        if (smoothing > 0.0f) {
            int passes = (int) Math.ceil(smoothing);
            passes = passes < 10 ? passes : 10; // clamp to avoid pathological cases

            float[] scratch = new float[indexCount * 4];

            for (int pass = 0; pass < passes; ++pass) {
                float rem = smoothing - (float) pass;
                float alpha = 0.5f * (rem < 1.0f ? rem : 1.0f);

                smoothNormals(result, scratch, groups, indexCount, alpha);
            }
        }

        // finalize normal vectors by propagating the rest
        for (int i = 0; i < indexCount; ++i) {
            if (groups[i] != i) {
                System.arraycopy(result, groups[i] * 3, result, i * 3, 3);
            }
        }
    }
}
