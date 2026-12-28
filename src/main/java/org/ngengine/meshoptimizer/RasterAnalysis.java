package org.ngengine.meshoptimizer;

import java.util.Arrays;

/**
 * Software rasterization of the six orthographic views used for overdraw and coverage.
 */
public final strictfp class RasterAnalysis {
    private static final int VIEWPORT = 256;
    private static final int AREA = VIEWPORT * VIEWPORT;
    private static final int[][] PROJECTIONS = {{2, 1, 0}, {0, 2, 1}, {1, 0, 2}};

    private RasterAnalysis() {}

    /**
     * Covered and shaded pixel totals across the six views.
     */
    public static final class OverdrawStatistics {
        public final long pixelsCovered;
        public final long pixelsShaded;
        public final float overdraw;

        private OverdrawStatistics(int covered, int shaded) {
            pixelsCovered = Integer.toUnsignedLong(covered);
            pixelsShaded = Integer.toUnsignedLong(shaded);
            overdraw = covered == 0 ? 0f : (float) pixelsShaded / pixelsCovered;
        }
    }

    /**
     * Projected coverage along x, y and z, normalized to the largest mesh extent.
     */
    public static final class CoverageStatistics {
        public final float[] coverage = new float[3];
        public final float extent;

        private CoverageStatistics(float extent) {
            this.extent = extent;
        }
    }

    private static final class Surface {
        private final float[] depth = new float[AREA * 2];
        private final int[] shaded = new int[AREA * 2];

        private void clear() {
            Arrays.fill(depth, 0);
            Arrays.fill(shaded, 0);
        }

        // Half-space rasterizer with 28.4 fixed-point positions and a top-left fill rule.
        private void rasterize(
                float ax,
                float ay,
                float az,
                float bx,
                float by,
                float bz,
                float cx,
                float cy,
                float cz) {
            float det = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
            float inverse = det == 0 ? 0 : 1 / det;
            float dzdx = ((bz - az) * (cy - ay) - (by - ay) * (cz - az)) * inverse;
            float dzdy = ((bx - ax) * (cz - az) - (bz - az) * (cx - ax)) * inverse;

            int side = 0;
            if (det > 0) {
                side = AREA;
                float temp = bx;
                bx = cx;
                cx = temp;
                temp = by;
                by = cy;
                cy = temp;
                az = VIEWPORT - az;
                dzdx = -dzdx;
                dzdy = -dzdy;
            }

            int x1 = (int) (16f * ax + 0.5f);
            int x2 = (int) (16f * bx + 0.5f);
            int x3 = (int) (16f * cx + 0.5f);
            int y1 = (int) (16f * ay + 0.5f);
            int y2 = (int) (16f * by + 0.5f);
            int y3 = (int) (16f * cy + 0.5f);
            int minX = Math.max(0, (Math.min(x1, Math.min(x2, x3)) + 7) >> 4);
            int minY = Math.max(0, (Math.min(y1, Math.min(y2, y3)) + 7) >> 4);
            int maxX = Math.min(VIEWPORT, (Math.max(x1, Math.max(x2, x3)) + 7) >> 4);
            int maxY = Math.min(VIEWPORT, (Math.max(y1, Math.max(y2, y3)) + 7) >> 4);
            int dx12 = x1 - x2;
            int dx23 = x2 - x3;
            int dx31 = x3 - x1;
            int dy12 = y1 - y2;
            int dy23 = y2 - y3;
            int dy31 = y3 - y1;
            int tl1 = dy12 < 0 || (dy12 == 0 && dx12 > 0) ? 1 : 0;
            int tl2 = dy23 < 0 || (dy23 == 0 && dx23 > 0) ? 1 : 0;
            int tl3 = dy31 < 0 || (dy31 == 0 && dx31 > 0) ? 1 : 0;
            int fx = (minX << 4) + 8;
            int fy = (minY << 4) + 8;
            int cy1 = dx12 * (fy - y1) - dy12 * (fx - x1) + tl1 - 1;
            int cy2 = dx23 * (fy - y2) - dy23 * (fx - x2) + tl2 - 1;
            int cy3 = dx31 * (fy - y3) - dy31 * (fx - x3) + tl3 - 1;
            float zy = az + (dzdx * (fx - x1) + dzdy * (fy - y1)) * (1 / 16f);

            for (int y = minY; y < maxY; y++) {
                int cx1 = cy1;
                int cx2 = cy2;
                int cx3 = cy3;
                float zx = zy;
                int row = side + y * VIEWPORT;
                for (int x = minX; x < maxX; x++) {
                    int pixel = row + x;
                    if ((cx1 | cx2 | cx3) >= 0 && zx >= depth[pixel]) {
                        depth[pixel] = zx;
                        shaded[pixel]++;
                    }
                    cx1 -= dy12 << 4;
                    cx2 -= dy23 << 4;
                    cx3 -= dy31 << 4;
                    zx += dzdx;
                }
                cy1 += dx12 << 4;
                cy2 += dx23 << 4;
                cy3 += dx31 << 4;
                zy += dzdy;
            }
        }

        private void rasterizeTriangles(float[] triangles, int[] axes) {
            int x = axes[0];
            int y = axes[1];
            int z = axes[2];
            for (int i = 0; i < triangles.length; i += 9) {
                rasterize(
                        triangles[i + x],
                        triangles[i + y],
                        triangles[i + z],
                        triangles[i + 3 + x],
                        triangles[i + 3 + y],
                        triangles[i + 3 + z],
                        triangles[i + 6 + x],
                        triangles[i + 6 + y],
                        triangles[i + 6 + z]);
            }
        }
    }

    private static float transformTriangles(
            float[] triangles,
            int[] indices,
            int indexCount,
            float[] positions,
            int vertexCount,
            int stride) {
        float[] min = new float[3];
        float extent =
                SpatialOrder.computeBounds(positions, vertexCount, stride, min, new float[3]);
        float scale = extent == 0f ? 0f : VIEWPORT / extent;
        for (int i = 0; i < indexCount; i++) {
            int vertex = indices[i] * stride;
            for (int k = 0; k < 3; k++) {
                triangles[i * 3 + k] = (positions[vertex + k] - min[k]) * scale;
            }
        }
        return extent;
    }

    /**
     * Measures overdraw using culling and depth testing in six orthographic directions.
     */
    public static OverdrawStatistics analyzeOverdraw(
            int[] indices, int indexCount, float[] positions, int vertexCount, int positionStride) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        int stride = Checks.positions(positions, vertexCount, positionStride);
        float[] triangles = new float[Math.multiplyExact(indexCount, 3)];
        transformTriangles(triangles, indices, indexCount, positions, vertexCount, stride);
        Surface surface = new Surface();
        int covered = 0;
        int shaded = 0;
        for (int[] projection : PROJECTIONS) {
            surface.clear();
            surface.rasterizeTriangles(triangles, projection);
            for (int fragments : surface.shaded) {
                if (fragments != 0) {
                    covered++;
                }
                shaded += fragments;
            }
        }
        return new OverdrawStatistics(covered, shaded);
    }

    /**
     * Measures double-sided projected coverage of the triangle list.
     */
    public static CoverageStatistics analyzeCoverage(
            int[] indices, int indexCount, float[] positions, int vertexCount, int positionStride) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        int stride = Checks.positions(positions, vertexCount, positionStride);
        float[] triangles = new float[Math.multiplyExact(indexCount, 3)];
        float extent =
                transformTriangles(triangles, indices, indexCount, positions, vertexCount, stride);
        CoverageStatistics result = new CoverageStatistics(extent);
        Surface surface = new Surface();
        for (int axis = 0; axis < 3; axis++) {
            surface.clear();
            surface.rasterizeTriangles(triangles, PROJECTIONS[axis]);
            int covered = 0;
            for (int i = 0; i < AREA; i++) {
                if ((surface.shaded[i] | surface.shaded[i + AREA]) != 0) {
                    covered++;
                }
            }
            result.coverage[axis] = (float) covered / AREA;
        }
        return result;
    }
}
