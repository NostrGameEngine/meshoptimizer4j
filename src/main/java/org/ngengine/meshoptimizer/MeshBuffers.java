package org.ngengine.meshoptimizer;

import java.nio.Buffer;
import java.nio.ByteBuffer;
import java.nio.FloatBuffer;
import java.nio.IntBuffer;
import java.nio.ShortBuffer;

/**
 * Reads standard NIO vertex and index buffers, including those exposed by jMonkeyEngine.
 */
public final class MeshBuffers {
    private MeshBuffers() {}

    /**
     * Copies the remaining floats without moving the buffer position.
     */
    public static float[] copyPositions(FloatBuffer source) {
        float[] result = new float[source.remaining()];
        source.duplicate().get(result);
        return result;
    }

    /**
     * Copies the remaining unsigned byte, unsigned short or 32-bit indices without advancing the buffer.
     *
     * @throws IllegalArgumentException if the buffer is not a {@link ByteBuffer}, {@link ShortBuffer}
     *         or {@link IntBuffer}
     */
    public static int[] copyIndices(Buffer source) {
        int[] result = new int[source.remaining()];
        if (source instanceof IntBuffer) {
            ((IntBuffer) source).duplicate().get(result);
        } else if (source instanceof ShortBuffer) {
            ShortBuffer data = (ShortBuffer) source;
            for (int i = 0; i < result.length; i++) {
                result[i] = Short.toUnsignedInt(data.get(source.position() + i));
            }
        } else if (source instanceof ByteBuffer) {
            ByteBuffer data = (ByteBuffer) source;
            for (int i = 0; i < result.length; i++) {
                result[i] = Byte.toUnsignedInt(data.get(source.position() + i));
            }
        } else {
            throw new IllegalArgumentException("Expected a byte, short or integer index buffer");
        }
        return result;
    }
}
