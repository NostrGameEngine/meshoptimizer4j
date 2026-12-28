package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

/**
 * Experimental voxel remeshing with optional quadric vertex placement.
 */
public final strictfp class Remeshing {
    /**
     * Keeps a surface shell instead of filling the interior.
     */
    public static final int SHELL = 1;

    /**
     * Moves output points to minimize a local quadric.
     */
    public static final int SOLVE = 1 << 1;

    private static final int[][][] TRIANGLES = new int[256][2][5];
    private static final int[] ALTERNATE = new int[256];
    private static final int[] COUNTS = new int[256];

    static {
        int[] filled = new int[256];
        addCase(filled, 0x00, 0, new int[] {}, new int[] {});
        addCase(filled, 0x01, 0, new int[] {}, new int[] {});
        addCase(filled, 0x03, 0, new int[] {}, new int[] {});
        addCase(filled, 0x06, 0, new int[] {}, new int[] {});
        addCase(filled, 0x07, 0, new int[] {0x120}, new int[] {});
        addCase(filled, 0x0f, 2, new int[] {0x130, 0x032}, new int[] {0x321, 0x120});
        addCase(filled, 0x16, 1, new int[] {0x124, 0x142}, new int[] {});
        addCase(filled, 0x17, 0, new int[] {0x124}, new int[] {});
        addCase(filled, 0x18, 0, new int[] {}, new int[] {});
        addCase(filled, 0x19, 1, new int[] {0x043, 0x403}, new int[] {});
        addCase(filled, 0x1b, 1, new int[] {0x134, 0x430}, new int[] {0x410, 0x013});
        addCase(filled, 0x1d, 1, new int[] {0x243, 0x340}, new int[] {0x320, 0x024});
        addCase(filled, 0x1e, 1, new int[] {0x142, 0x432, 0x341}, new int[] {0x132});
        addCase(filled, 0x1f, 2, new int[] {0x412, 0x213}, new int[] {0x134, 0x432});
        addCase(filled, 0x3c, 1, new int[] {0x345, 0x324, 0x543, 0x423}, new int[] {});
        addCase(filled, 0x3d, 1, new int[] {0x253, 0x524, 0x350}, new int[] {0x240, 0x504, 0x320});
        addCase(filled, 0x3f, 2, new int[] {0x325, 0x524}, new int[] {0x243, 0x345});
        addCase(filled, 0x69, 1, new int[] {0x035, 0x560, 0x306, 0x536}, new int[] {});
        addCase(filled, 0x6b, 1, new int[] {0x063, 0x605, 0x365}, new int[] {0x305});
        addCase(filled, 0x6f, 1, new int[] {0x365, 0x560}, new int[] {0x530, 0x036});
        addCase(filled, 0x7e, 0, new int[] {0x142, 0x536}, new int[] {});
        addCase(filled, 0x7f, 0, new int[] {0x365}, new int[] {});
        addCase(filled, 0xf0, 2, new int[] {0x547, 0x746}, new int[] {0x465, 0x567});
        addCase(filled, 0xff, 0, new int[] {}, new int[] {});

        int[][] rotations = {{2, 3, 6, 7, 0, 1, 4, 5}, {4, 0, 6, 2, 5, 1, 7, 3}};
        for (int pass = 0; pass < 3; pass++) {
            for (int code = 0; code < 256; code++) {
                if (filled[code] != 1) {
                    continue;
                }
                for (int[] rotation : rotations) {
                    int rotated = 0;
                    for (int i = 0; i < 8; i++) {
                        rotated |= ((code >>> i) & 1) << rotation[i];
                    }
                    if (filled[rotated] != 0) {
                        continue;
                    }
                    for (int k = 0; k < 2; k++) {
                        for (int i = 0; TRIANGLES[code][k][i] != 0; i++) {
                            int tri = TRIANGLES[code][k][i];
                            TRIANGLES[rotated][k][i] =
                                    (rotation[(tri >>> 8) & 15] << 8)
                                            | (rotation[(tri >>> 4) & 15] << 4)
                                            | rotation[tri & 15];
                        }
                    }
                    ALTERNATE[rotated] = ALTERNATE[code];
                    filled[rotated] = 1;
                }
                filled[code] = 2;
            }
        }
        for (int code = 0; code < 256; code++) {
            assert filled[code] != 0;
            while (TRIANGLES[code][0][COUNTS[code]] != 0) {
                COUNTS[code]++;
            }
            assert TRIANGLES[code][1][COUNTS[code]] == 0;
        }
    }

    private Remeshing() {}

    private static void addCase(int[] filled, int code, int mode, int[] primary, int[] alternate) {
        if (mode == 0) {
            alternate = primary;
        }
        System.arraycopy(primary, 0, TRIANGLES[code][0], 0, primary.length);
        System.arraycopy(alternate, 0, TRIANGLES[code][1], 0, alternate.length);
        ALTERNATE[code] = mode;
        filled[code] = 1;
    }

    private static float sqrt(float value) {
        return (float) Math.sqrt(value);
    }

    private static boolean emptyRow(byte[] grid, int start, int count) {
        for (int i = start; i < start + count; i++) {
            if (grid[i] != 0) {
                return false;
            }
        }
        return true;
    }

    private static final class Voxel {
        private int coord;
        private int octants;

        private float px;
        private float py;
        private float pz;
        private float weight;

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
    }

    private static void voxelAccumulate(Voxel vox, float px, float py, float pz, float w) {
        vox.px += px * w;
        vox.py += py * w;
        vox.pz += pz * w;
        vox.weight += w;
    }

    private static void voxelAccumulateQ(Voxel vox, float a, float b, float c, float d, float w) {
        float aw = a * w;
        float bw = b * w;
        float cw = c * w;
        final float dw = d * w;

        vox.a00 += a * aw;
        vox.a11 += b * bw;
        vox.a22 += c * cw;
        vox.a10 += a * bw;
        vox.a20 += a * cw;
        vox.a21 += b * cw;
        vox.b0 += a * dw;
        vox.b1 += b * dw;
        vox.b2 += c * dw;
        vox.constant += d * dw;
    }

    private static float voxelError(Voxel vox, float x, float y, float z) {
        float rx = (vox.b0 + vox.a10 * y) * 2.0f + vox.a00 * x;
        float ry = (vox.b1 + vox.a21 * z) * 2.0f + vox.a11 * y;
        float rz = (vox.b2 + vox.a20 * x) * 2.0f + vox.a22 * z;

        return Math.abs(vox.constant + rx * x + ry * y + rz * z);
    }

    private static boolean voxelSolve(float[] point, Voxel vox, float lambda) {
        // solve A*p = -b where A is the quadric matrix and b is the linear term
        float rw = lambda * vox.weight;
        float a00 = rw + vox.a00;
        float a11 = rw + vox.a11;
        float a22 = rw + vox.a22;
        float a10 = vox.a10;
        float a20 = vox.a20;
        float a21 = vox.a21;
        float x0 = lambda * vox.px - vox.b0;
        float x1 = lambda * vox.py - vox.b1;
        float x2 = lambda * vox.pz - vox.b2;

        final float eps = 1e-6f * vox.weight;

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

        // substitute L^T*p = z
        point[2] = z2;
        point[1] = z1 - l21 * point[2];
        point[0] = z0 - l10 * point[1] - l20 * point[2];

        return Math.abs(d0) > eps && Math.abs(d1) > eps && Math.abs(d2) > eps;
    }

    private static float measureGrid(
            float[] positions,
            int vertexCount,
            int positionStride,
            int resolution,
            float[] offset) {
        float[] min = new float[3];
        float[] max = new float[3];
        float extent =
                SpatialOrder.computeBounds(
                        positions, vertexCount, positionStride / Float.BYTES, min, max);
        extent *= (resolution + 1e-2f) / resolution;
        float scale = extent == 0 ? 0f : (resolution - 2) / extent;
        for (int i = 0; i < 3; i++) {
            offset[i] = min[i] - (extent - (max[i] - min[i])) * 0.5f;
        }
        return scale;
    }

    private static void voxelize(
            byte[] grid,
            int[] rowOffsets,
            Voxel[] voxels,
            int[] indices,
            int indexCount,
            float[] vertexPositions,
            int vertexCount,
            int vertexPositionsStride,
            int resolution,
            float scale,
            float[] offset,
            int options) {
        int vertexStrideFloat = vertexPositionsStride / Float.BYTES;

        for (int i = 0; i < indexCount; i += 3) {
            int a = indices[i + 0];
            int b = indices[i + 1];
            int c = indices[i + 2];
            assert a < vertexCount && b < vertexCount && c < vertexCount;

            int va = a * vertexStrideFloat;
            int vb = b * vertexStrideFloat;
            int vc = c * vertexStrideFloat;

            float ex = vertexPositions[vb + 0] - vertexPositions[va + 0];
            float ey = vertexPositions[vb + 1] - vertexPositions[va + 1];
            float ez = vertexPositions[vb + 2] - vertexPositions[va + 2];
            float fx = vertexPositions[vc + 0] - vertexPositions[va + 0];
            float fy = vertexPositions[vc + 1] - vertexPositions[va + 1];
            float fz = vertexPositions[vc + 2] - vertexPositions[va + 2];
            float gx = vertexPositions[vc + 0] - vertexPositions[vb + 0];
            float gy = vertexPositions[vc + 1] - vertexPositions[vb + 1];
            float gz = vertexPositions[vc + 2] - vertexPositions[vb + 2];

            // use maximum edge length to establish sampling rate
            float el2 = ex * ex + ey * ey + ez * ez;
            float fl2 = fx * fx + fy * fy + fz * fz;
            float gl2 = gx * gx + gy * gy + gz * gz;

            float maxEdge = el2 > fl2 ? el2 : fl2;
            maxEdge = maxEdge > gl2 ? maxEdge : gl2;
            maxEdge = sqrt(maxEdge);

            // we target 2 samples per voxel edge which should be enough to hit all voxels at any
            // rotation
            int samples = (int) (maxEdge * scale * 2.0f);
            samples = samples > 1 ? samples : 1;
            samples = samples < resolution * 2 ? samples : resolution * 2;

            // normal is used to compute area for weighting as well as for the quadric
            float nx = ey * fz - ez * fy;
            float ny = ez * fx - ex * fz;
            float nz = ex * fy - ey * fx;
            float area = sqrt(nx * nx + ny * ny + nz * nz);

            // skip degenerate triangles; they don't contribute to voxelization and may result in
            // NaN when computing voxel centroid
            if (area == 0.0f) {
                continue;
            }

            float ns = 1.0f / area;
            nx *= ns;
            ny *= ns;
            nz *= ns;

            float sx = vertexPositions[va + 0] - offset[0];
            float sy = vertexPositions[va + 1] - offset[1];
            float sz = vertexPositions[va + 2] - offset[2];
            float sr = 1.0f;
            float weight = area / ((samples + 1) * (samples + 2));

            // this division is on a critical path, and for dense input meshes the branch is almost
            // never taken so it's worth skipping it
            if (samples > 1) {
                sr = 1.0f / (float) samples;
            }

            for (int u = 0; u <= samples; ++u) {
                for (int v = 0; v <= samples - u; ++v) {
                    float su = (float) u * sr;
                    float sv = (float) v * sr;
                    float px = sx + su * ex + sv * fx;
                    float py = sy + su * ey + sv * fy;
                    float pz = sz + su * ez + sv * fz;

                    // compute coordinates with an extra bit to use in octant mask
                    int hx = (int) (px * (scale * 2));
                    int hy = (int) (py * (scale * 2));
                    int hz = (int) (pz * (scale * 2));
                    int x = hx >> 1;
                    int y = hy >> 1;
                    int z = hz >> 1;

                    // safety: rounding errors and non-finite inputs may produce out of bounds
                    // coordinates, so we clamp them
                    int cutoff = resolution - 3;
                    x = (x >= 0 && x < cutoff) ? x : cutoff;
                    y = (y >= 0 && y < cutoff) ? y : cutoff;
                    z = (z >= 0 && z < cutoff) ? z : cutoff;

                    int row = (y + 1) + resolution * (z + 1);
                    int idx = (x + 1) + resolution * row;

                    if (voxels != null) {
                        assert grid[idx] != 0 && grid[idx] != (byte) 0xff;
                        Voxel vox = voxels[rowOffsets[row] + ((grid[idx] & 255) - 1)];

                        vox.coord = (x << 20) | (y << 10) | z;
                        vox.octants |= 1 << ((hx & 1) | ((hy & 1) << 1) | ((hz & 1) << 2));

                        voxelAccumulate(vox, px, py, pz, weight);

                        if ((options & SOLVE) != 0) {
                            float distance = nx * px + ny * py + nz * pz;
                            voxelAccumulateQ(vox, nx, ny, nz, -distance, weight);
                        }
                    } else {
                        grid[idx] = 1;
                    }
                }
            }
        }
    }

    private static int packRows(byte[] grid, int[] rowOffsets, int resolution) {
        int result = 0;
        int slice = resolution * resolution;

        for (int i = 0; i < slice; ++i) {
            int dataOffset = i * resolution;

            if (emptyRow(grid, dataOffset, resolution)) {
                // mark empty rows with a sentinel to accelerate further processing
                rowOffsets[i] = -1;
                continue;
            }

            int count = 0;

            for (int x = 0; x < resolution; ++x) {
                assert grid[dataOffset + x] <= 1; // voxelize only produces 0/1 values

                count += grid[dataOffset + x];
                grid[dataOffset + x] = grid[dataOffset + x] != 0 ? (byte) count : 0;
            }

            // Byte offsets reserve 0 for empty voxels and 0xff for interior voxels.
            assert count < 255;

            rowOffsets[i] = result;
            result += count;
        }

        return result;
    }

    private static int solidifyQueue(int row, int[] worklist, boolean[] queued, int pending) {
        if (queued[row]) {
            return pending;
        }

        queued[row] = true;
        worklist[pending] = row;
        return pending + 1;
    }

    private static void solidify(
            byte[] grid, int[] rowOffsets, int[] worklist, boolean[] queued, int resolution) {
        int pending = 0;

        // mark the interior empty voxels as 'inside'; we will propagate 'empty' state from the
        // boundary
        for (int z = 1; z < resolution - 1; ++z) {
            for (int y = 1; y < resolution - 1; ++y) {
                // rows without occupied voxels shortcircuit the interior propagation and are kept
                // as 'empty'
                if (rowOffsets[y + resolution * z] == -1) {
                    continue;
                }

                int dataOffset = resolution * (y + resolution * z);

                for (int x = 1; x < resolution - 1; ++x) {
                    grid[dataOffset + x] =
                            (grid[dataOffset + x] == 0) ? (byte) 0xff : grid[dataOffset + x];
                }
            }
        }

        // queue all rows for processing; note that boundary rows are always empty but we need them
        // to propagate into neighboring rows
        for (int z = 0; z < resolution; ++z) {
            for (int y = 0; y < resolution; ++y) {
                pending = solidifyQueue(y + resolution * z, worklist, queued, pending);
            }
        }

        while (pending != 0) {
            int row = worklist[--pending];
            assert queued[row];
            queued[row] = false;

            int dataOffset = resolution * row;

            // propagate outside state to the interior within row; rows without occupied voxels have
            // no 'inside' voxels
            if (rowOffsets[row] != -1) {
                for (int x = 1; x < resolution - 1; ++x) {
                    grid[dataOffset + x] =
                            (grid[dataOffset + x] == (byte) 0xff && grid[dataOffset + x - 1] == 0)
                                    ? 0
                                    : grid[dataOffset + x];
                }

                for (int x = resolution - 2; x >= 1; --x) {
                    grid[dataOffset + x] =
                            (grid[dataOffset + x] == (byte) 0xff && grid[dataOffset + x + 1] == 0)
                                    ? 0
                                    : grid[dataOffset + x];
                }
            }

            // propagate outside state to the interior into neighboring rows
            int y = row % resolution;
            int z = row / resolution;

            for (int k = 0; k < 4; ++k) {
                int yn = y + (k == 0 ? -1 : (k == 1 ? 1 : 0));
                int zn = z + (k == 2 ? -1 : (k == 3 ? 1 : 0));

                if (yn < 1 || yn >= resolution - 1 || zn < 1 || zn >= resolution - 1) {
                    continue;
                }

                // neighboring rows without occupied voxels have no 'inside' voxels and can be
                // skipped
                if (rowOffsets[yn + resolution * zn] == -1) {
                    continue;
                }

                int nextOffset = resolution * (yn + resolution * zn);
                boolean changed = false;

                for (int x = 1; x < resolution - 1; ++x) {
                    byte rep =
                            grid[dataOffset + x] == 0 && grid[nextOffset + x] == (byte) 0xff
                                    ? 0
                                    : grid[nextOffset + x];
                    changed |= rep != grid[nextOffset + x];
                    grid[nextOffset + x] = rep;
                }

                if (changed) {
                    pending =
                            solidifyQueue(yn + resolution * zn, worklist, queued, pending);
                }
            }
        }
    }

    private static void solve(Voxel[] voxels, int voxelCount, float scale, int options) {
        // regularization factor is a tradeoff between solve stability/uniformity and adherence to
        // the original surface
        float factor = 3e-2f;

        // cutoff is a squared distance in model space; sqrt(3)/scale is the voxel diagonal
        float cutoff = 3.0f / (scale * scale);
        float rscale = 1.0f / scale;
        float[] point = new float[3];

        for (int i = 0; i < voxelCount; ++i) {
            Voxel vox = voxels[i];
            float px = vox.px / vox.weight;
            float py = vox.py / vox.weight;
            float pz = vox.pz / vox.weight;

            // voxel corner, used for clamping and debug visualization
            float cx = ((vox.coord >> 20) & 1023) * rscale;
            float cy = ((vox.coord >> 10) & 1023) * rscale;
            float cz = (vox.coord & 1023) * rscale;

            if ((options & SOLVE) != 0) {
                // compute minimizing point; this includes regularization to stabilize the solve
                if (voxelSolve(point, vox, factor)) {
                    float sx = point[0];
                    float sy = point[1];
                    float sz = point[2];
                    float d = (sx - px) * (sx - px) + (sy - py) * (sy - py) + (sz - pz) * (sz - pz);

                    // reject solutions that move the vertex too far from voxel centroid; this is a
                    // safety net in case regularization is insufficient
                    if (d < cutoff) {
                        // use a clamped solution to reduce intersections
                        px = sx > cx ? sx : cx;
                        px = px < cx + rscale ? px : cx + rscale;
                        py = sy > cy ? sy : cy;
                        py = py < cy + rscale ? py : cy + rscale;
                        pz = sz > cz ? sz : cz;
                        pz = pz < cz + rscale ? pz : cz + rscale;
                    }
                }
            }

            vox.px = px;
            vox.py = py;
            vox.pz = pz;
        }
    }

    private static void emitVertex(
            float[] result,
            int output,
            int x,
            int y,
            int z,
            int corner,
            byte[] grid,
            int[] rowOffsets,
            Voxel[] voxels,
            int resolution,
            float[] offset) {
        int ox = corner & 1;
        int oy = (corner >> 1) & 1;
        int oz = (corner >> 2) & 1;

        int row = (y + oy) + resolution * (z + oz);
        int idx = (x + ox) + resolution * row;

        assert grid[idx] != 0 && grid[idx] != (byte) 0xff;
        Voxel vox = voxels[rowOffsets[row] + ((grid[idx] & 255) - 1)];

        result[output + 0] = vox.px + offset[0];
        result[output + 1] = vox.py + offset[1];
        result[output + 2] = vox.pz + offset[2];
    }

    private static boolean octantDecider(
            int x,
            int y,
            int z,
            int cube,
            byte[] grid,
            int[] rowOffsets,
            Voxel[] voxels,
            int resolution) {
        for (int c = 0; c < 8; ++c) {
            if ((cube & (1 << c)) != 0) {
                int ox = c & 1;
                int oy = (c >> 1) & 1;
                int oz = (c >> 2) & 1;

                int row = (y + oy) + resolution * (z + oz);
                int idx = (x + ox) + resolution * row;

                assert grid[idx] != 0;

                // note: unlike vertex emission, which never consults interior occupied corners,
                // here we need to skip corners without an occupied voxel
                if (grid[idx] == (byte) 0xff) {
                    continue;
                }

                Voxel vox = voxels[rowOffsets[row] + ((grid[idx] & 255) - 1)];

                // test octant contained within the cell (opposite of the corner index)
                if ((vox.octants & (1 << (7 - c))) != 0) {
                    return false;
                }
            }
        }

        // select alternate configuration if *all* octants are empty
        return true;
    }

    private static boolean quadricDecider(
            int x,
            int y,
            int z,
            int cube,
            byte[] grid,
            int[] rowOffsets,
            Voxel[] voxels,
            int resolution,
            float rscale) {
        // quads are encoded implicitly as 0xabc 0xcbd
        int quad = (TRIANGLES[cube][0][0] << 4) | (TRIANGLES[cube][0][1] & 0xf);

        Voxel[] corner = new Voxel[4];

        for (int i = 0; i < 4; ++i) {
            int c = (quad >> (12 - i * 4)) & 0xf;
            int row = (y + ((c >> 1) & 1)) + resolution * (z + ((c >> 2) & 1));
            int idx = (x + (c & 1)) + resolution * row;

            assert grid[idx] != 0 && grid[idx] != (byte) 0xff;
            corner[i] = voxels[rowOffsets[row] + ((grid[idx] & 255) - 1)];
        }

        // accumulate the quadrics of all four corners; we sum (a+d)+(b+c) to get the same results
        // on both sides of thin sheets
        Voxel va = corner[0];
        Voxel vb = corner[1];
        Voxel vc = corner[2];
        Voxel vd = corner[3];

        Voxel sum = new Voxel();
        sum.a00 = (va.a00 + vd.a00) + (vb.a00 + vc.a00);
        sum.a11 = (va.a11 + vd.a11) + (vb.a11 + vc.a11);
        sum.a22 = (va.a22 + vd.a22) + (vb.a22 + vc.a22);
        sum.a10 = (va.a10 + vd.a10) + (vb.a10 + vc.a10);
        sum.a20 = (va.a20 + vd.a20) + (vb.a20 + vc.a20);
        sum.a21 = (va.a21 + vd.a21) + (vb.a21 + vc.a21);
        sum.b0 = (va.b0 + vd.b0) + (vb.b0 + vc.b0);
        sum.b1 = (va.b1 + vd.b1) + (vb.b1 + vc.b1);
        sum.b2 = (va.b2 + vd.b2) + (vb.b2 + vc.b2);
        sum.constant = (va.constant + vd.constant) + (vb.constant + vc.constant);
        sum.weight = (va.weight + vd.weight) + (vb.weight + vc.weight);

        // evaluate error for midpoints of primary (bc) and alternate (ad) diagonal
        float error0 =
                voxelError(
                        sum,
                        (vb.px + vc.px) * 0.5f,
                        (vb.py + vc.py) * 0.5f,
                        (vb.pz + vc.pz) * 0.5f);
        float error1 =
                voxelError(
                        sum,
                        (va.px + vd.px) * 0.5f,
                        (va.py + vd.py) * 0.5f,
                        (va.pz + vd.pz) * 0.5f);

        // select alternate configuration if it is clearly better and if the primary error is not
        // too small, to avoid excessive flips
        return error0 > sum.weight * (0.1f * 0.1f * rscale * rscale)
                && error1 < error0 * (0.85f * 0.85f);
    }

    private static int polygonize(
            float[] destination,
            int maxTriangleCount,
            byte[] grid,
            int[] rowOffsets,
            Voxel[] voxels,
            int resolution,
            float scale,
            float[] offset,
            int options) {
        int result = 0;
        int slice = resolution * resolution;
        float rscale = 1.0f / scale;

        for (int z = 0; z < resolution - 1; ++z) {
            for (int y = 0; y < resolution - 1; ++y) {
                int row = y + resolution * z;

                // skip processing if all four rows are entirely empty as that guarantees empty
                // output (even three out of four would be enough but that's more expensive to
                // check)
                if ((rowOffsets[row]
                                & rowOffsets[row + 1]
                                & rowOffsets[row + resolution]
                                & rowOffsets[row + resolution + 1])
                        == -1) {
                    continue;
                }

                int dataOffset = resolution * row;

                // we track each slice as a 8-bit code (matching cube indexing) as we iterate
                // through the row to avoid extra lookups
                int last =
                        (grid[dataOffset + 0] != 0 ? 1 : 0)
                                | ((grid[dataOffset + resolution] != 0 ? 4 : 0))
                                | ((grid[dataOffset + slice] != 0 ? 16 : 0))
                                | ((grid[dataOffset + slice + resolution] != 0 ? 64 : 0));

                for (int x = 0; x < resolution - 1; ++x) {
                    int next =
                            (grid[dataOffset + x + 1] != 0 ? 1 : 0)
                                    | ((grid[dataOffset + x + 1 + resolution] != 0 ? 4 : 0))
                                    | ((grid[dataOffset + x + 1 + slice] != 0 ? 16 : 0))
                                    | ((grid[dataOffset + x + 1 + slice + resolution] != 0
                                            ? 64
                                            : 0));

                    // next slice bits are in position for the next iteration so we need to shift
                    // them to retrieve current cube code
                    int cube = last | (next << 1);
                    last = next;

                    if (cube == 0 || cube == 0xff) {
                        continue;
                    }

                    if (destination == null) {
                        // fast path: we can statically determine the upper bound on triangles the
                        // loop below will output based on cube configuration
                        result += COUNTS[cube];
                        continue;
                    }

                    // deciders are only evaluated for cells with an alternate configuration to
                    // reduce overhead
                    int alt = 0;

                    if (ALTERNATE[cube] == 1) {
                        alt =
                                octantDecider(x, y, z, cube, grid, rowOffsets, voxels, resolution)
                                        ? 1
                                        : 0;
                    } else if (ALTERNATE[cube] == 2 && (options & SOLVE) != 0) {
                        alt =
                                quadricDecider(
                                                x,
                                                y,
                                                z,
                                                cube,
                                                grid,
                                                rowOffsets,
                                                voxels,
                                                resolution,
                                                rscale)
                                        ? 1
                                        : 0;
                    }

                    int[] tris = TRIANGLES[cube][alt];

                    for (int i = 0; tris[i] != 0; ++i) {
                        // note: we only emit the triangle if we have space for it, but we count it
                        // regardless for consistent capacity estimation
                        if (result < maxTriangleCount) {
                            int tri = tris[i];

                            emitVertex(
                                    destination,
                                    result * 9 + 0,
                                    x,
                                    y,
                                    z,
                                    (tri >> 8) & 0xf,
                                    grid,
                                    rowOffsets,
                                    voxels,
                                    resolution,
                                    offset);
                            emitVertex(
                                    destination,
                                    result * 9 + 3,
                                    x,
                                    y,
                                    z,
                                    (tri >> 4) & 0xf,
                                    grid,
                                    rowOffsets,
                                    voxels,
                                    resolution,
                                    offset);
                            emitVertex(
                                    destination,
                                    result * 9 + 6,
                                    x,
                                    y,
                                    z,
                                    (tri >> 0) & 0xf,
                                    grid,
                                    rowOffsets,
                                    voxels,
                                    resolution,
                                    offset);
                        }

                        result++;
                    }
                }
            }
        }

        return result;
    }

    /**
     * Rebuilds the surface into an unindexed triangle list. Passing null returns an upper bound.
     * The return value can exceed the output capacity, in which case only the triangles that fit
     * are emitted.
     */
    public static int remesh(
            float[] destination,
            int maxTriangleCount,
            int[] indices,
            int indexCount,
            float[] vertexPositions,
            int vertexCount,
            int vertexPositionsStride,
            int resolution,
            int options) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        Checks.positions(vertexPositions, vertexCount, vertexPositionsStride);
        require(resolution >= 4 && resolution <= 256, "Invalid voxel resolution");
        require((options & ~(SOLVE | SHELL)) == 0, "Invalid remesh options");
        require(
                maxTriangleCount >= 0
                        && (destination == null
                                ? maxTriangleCount == 0
                                : destination.length >= (long) maxTriangleCount * 9),
                "Invalid remesh destination");
        if (indexCount == 0) {
            return 0;
        }

        // measure voxel grid to compute position => voxel mapping
        float[] offset = new float[3];
        float scale =
                measureGrid(
                        vertexPositions, vertexCount, vertexPositionsStride, resolution, offset);

        // rasterize triangles into the voxel grid: in the first pass, this simply tags occupied
        // voxels
        byte[] grid = new byte[resolution * resolution * resolution];

        voxelize(
                grid,
                null,
                null,
                indices,
                indexCount,
                vertexPositions,
                vertexCount,
                vertexPositionsStride,
                resolution,
                scale,
                offset,
                options);

        // compute row offsets for occupied voxels; also stores -1 for empty rows to accelerate
        // further processing
        int[] rowOffsets = new int[resolution * resolution];
        int voxelCount = packRows(grid, rowOffsets, resolution);

        // allocate additional voxel data for each occupied voxel; this can be filled in the second
        // pass to compute positions
        // note that we only do this if we need to compute output triangles; counting runs skip it
        // for performance
        Voxel[] voxels = null;

        if (destination != null) {
            voxels = new Voxel[voxelCount];
            for (int i = 0; i < voxelCount; i++) {
                voxels[i] = new Voxel();
            }
        }

        // fill in empty voxels that are not reachable from the grid boundary; the inside empty
        // voxels are marked with 0xff
        // note that these voxels do *not* have the associated Voxel data as they were never
        // voxelized
        if ((options & SHELL) == 0) {
            int[] worklist = new int[resolution * resolution];
            boolean[] queued = new boolean[resolution * resolution];

            solidify(grid, rowOffsets, worklist, queued, resolution);
        }

        if (voxels != null) {
            // Accumulate position constraints in a second pass over the triangles.
            voxelize(
                    grid,
                    rowOffsets,
                    voxels,
                    indices,
                    indexCount,
                    vertexPositions,
                    vertexCount,
                    vertexPositionsStride,
                    resolution,
                    scale,
                    offset,
                    options);

            // Polygonization emits one position per surface voxel.
            solve(voxels, voxelCount, scale, options);
        }

        // output triangles from the voxel grid; if destination is null, this still counts the
        // number of triangles that would be generated
        int result =
                polygonize(
                        destination,
                        maxTriangleCount,
                        grid,
                        rowOffsets,
                        voxels,
                        resolution,
                        scale,
                        offset,
                        options);

        return result;
    }
}
