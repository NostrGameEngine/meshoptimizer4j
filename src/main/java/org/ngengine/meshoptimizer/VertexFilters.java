package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

import java.util.Arrays;
import java.util.Objects;

/**
 * Vertex encoding filters for octahedral vectors, quaternions, exponential values and colors.
 */
public final strictfp class VertexFilters {
    /**
     * Exponent sharing policy for the exponential filter.
     */
    public enum ExponentMode {
        /**
         * Chooses an exponent independently for each value.
         */
        SEPARATE,

        /**
         * Shares one exponent across the components of each vector.
         */
        SHARED_VECTOR,

        /**
         * Shares an exponent across all vectors for each component.
         */
        SHARED_COMPONENT,

        /**
         * Clamps each exponent to zero or higher before accounting for mantissa precision.
         */
        CLAMPED
    }

    private VertexFilters() {}

    private static void validate(byte[] buffer, int count, int stride, int bits, int minBits) {
        require(stride == 4 || stride == 8, "Expected a 4-byte or 8-byte filter stride");
        require(bits >= minBits && bits <= stride * 2, "Invalid filter precision");
        Checks.records(buffer.length, count, stride, stride);
    }

    private static int signed(byte[] bytes, int offset, int width) {
        return width == 1 ? bytes[offset] : (short) unsigned(bytes, offset, width);
    }

    private static int unsigned(byte[] bytes, int offset, int width) {
        int value = bytes[offset] & 255;
        return width == 1 ? value : value | ((bytes[offset + 1] & 255) << 8);
    }

    private static void put(byte[] bytes, int offset, int value, int width) {
        bytes[offset] = (byte) value;
        if (width == 2) {
            bytes[offset + 1] = (byte) (value >>> 8);
        }
    }

    private static int roundSigned(float value, float scale) {
        return (int) (value * scale + (value >= 0 ? 0.5f : -0.5f));
    }

    /**
     * Encodes vector xyz and an independent w into four signed 8- or 16-bit components.
     */
    public static void encodeFilterOct(
            byte[] destination, int count, int stride, int bits, float[] data) {
        validate(destination, count, stride, bits, 2);
        Checks.records(data.length, count, 4, 4);
        int width = stride / 4;
        int one = Quantization.quantizeSnorm(1f, bits);
        for (int i = 0; i < count; i++) {
            int in = i * 4;
            int out = i * stride;
            float x = data[in];
            float y = data[in + 1];
            float z = data[in + 2];
            final float w = data[in + 3];
            float length = Math.abs(x) + Math.abs(y) + Math.abs(z);
            float scale = length == 0 ? 0 : 1f / length;
            x *= scale;
            y *= scale;
            float u = z >= 0 ? x : (1 - Math.abs(y)) * (x >= 0 ? 1f : -1f);
            float v = z >= 0 ? y : (1 - Math.abs(x)) * (y >= 0 ? 1f : -1f);
            put(destination, out, Quantization.quantizeSnorm(u, bits), width);
            put(destination, out + width, Quantization.quantizeSnorm(v, bits), width);
            put(destination, out + width * 2, one, width);
            put(destination, out + width * 3, Quantization.quantizeSnorm(w, stride * 2), width);
        }
    }

    /**
     * Decodes octahedral vectors in place, preserving the fourth component.
     */
    public static void decodeFilterOct(byte[] buffer, int count, int stride) {
        validate(buffer, count, stride, 2, 2);
        int width = stride / 4;
        float max = (1 << (width * 8 - 1)) - 1;
        for (int i = 0; i < count; i++) {
            int out = i * stride;
            float x = signed(buffer, out, width);
            float y = signed(buffer, out + width, width);
            float z = signed(buffer, out + width * 2, width) - Math.abs(x) - Math.abs(y);
            float fold = z >= 0 ? 0 : z;
            x += x >= 0 ? fold : -fold;
            y += y >= 0 ? fold : -fold;
            float scale = max / (float) Math.sqrt(x * x + y * y + z * z);
            put(buffer, out, roundSigned(x, scale), width);
            put(buffer, out + width, roundSigned(y, scale), width);
            put(buffer, out + width * 2, roundSigned(z, scale), width);
        }
    }

    /**
     * Encodes quaternions as four little-endian 16-bit components per record.
     */
    public static void encodeFilterQuat(
            byte[] destination, int count, int stride, int bits, float[] data) {
        require(stride == 8, "Quaternion filter requires an 8-byte stride");
        validate(destination, count, stride, bits, 4);
        Checks.records(data.length, count, 4, 4);
        float rootTwo = (float) Math.sqrt(2);
        int one = Quantization.quantizeSnorm(1f, bits) & ~3;
        for (int i = 0; i < count; i++) {
            int in = i * 4;
            int out = i * stride;
            int largest = 0;
            for (int k = 1; k < 4; k++) {
                if (Math.abs(data[in + k]) > Math.abs(data[in + largest])) {
                    largest = k;
                }
            }
            float sign = data[in + largest] < 0 ? -1f : 1f;
            for (int k = 0; k < 3; k++) {
                float value = data[in + ((largest + k + 1) & 3)] * rootTwo * sign;
                put(destination, out + k * 2, Quantization.quantizeSnorm(value, bits), 2);
            }
            put(destination, out + 6, one | largest, 2);
        }
    }

    /**
     * Decodes quaternion records in place to signed normalized 16-bit components.
     */
    public static void decodeFilterQuat(byte[] buffer, int count, int stride) {
        require(stride == 8, "Quaternion filter requires an 8-byte stride");
        validate(buffer, count, stride, 4, 4);
        float scale = 32767f / (float) Math.sqrt(2);
        for (int i = 0; i < count; i++) {
            int out = i * stride;
            int packed = signed(buffer, out + 6, 2);
            float s = packed | 3;
            float x = signed(buffer, out, 2);
            float y = signed(buffer, out + 2, 2);
            float z = signed(buffer, out + 4, 2);
            float ww = (s * s) * 2f - x * x - y * y - z * z;
            final float w = (float) Math.sqrt(ww >= 0 ? ww : 0f);
            float factor = scale / s;
            int largest = packed & 3;
            put(buffer, out + 2 * ((largest + 1) & 3), roundSigned(x, factor), 2);
            put(buffer, out + 2 * ((largest + 2) & 3), roundSigned(y, factor), 2);
            put(buffer, out + 2 * ((largest + 3) & 3), roundSigned(z, factor), 2);
            put(buffer, out + 2 * largest, (int) (w * factor + 0.5f), 2);
        }
    }

    private static int exponent(float value) {
        return ((Float.floatToRawIntBits(value) >>> 23) & 255) - 126;
    }

    private static float exp2(int value) {
        return Float.intBitsToFloat((value + 127) << 23);
    }

    /**
     * Encodes each input float to a 24-bit signed mantissa and an 8-bit signed exponent.
     */
    public static void encodeFilterExp(
            int[] destination, int count, int stride, int bits, float[] data, ExponentMode mode) {
        require(
                stride > 0 && stride <= 256 && stride % 4 == 0 && bits >= 1 && bits <= 24,
                "Invalid exponential filter layout");
        Objects.requireNonNull(mode, "mode");
        int components = stride / 4;
        Checks.records(destination.length, count, components, components);
        Checks.records(data.length, count, components, components);
        int[] componentExp = new int[components];
        int min = -100;
        Arrays.fill(componentExp, mode == ExponentMode.SEPARATE ? 0 : min);
        if (mode == ExponentMode.SHARED_COMPONENT) {
            for (int i = 0; i < count; i++) {
                for (int k = 0; k < components; k++) {
                    componentExp[k] = Math.max(componentExp[k], exponent(data[i * components + k]));
                }
            }
        }
        for (int i = 0; i < count; i++) {
            int offset = i * components;
            int vectorExp = min;
            if (mode == ExponentMode.SHARED_VECTOR) {
                for (int k = 0; k < components; k++) {
                    vectorExp = Math.max(vectorExp, exponent(data[offset + k]));
                }
            } else if (mode == ExponentMode.SEPARATE) {
                for (int k = 0; k < components; k++) {
                    float value = data[offset + k];
                    if (value != 0f) {
                        componentExp[k] = Math.max(min, exponent(value));
                    }
                }
            } else if (mode == ExponentMode.CLAMPED) {
                for (int k = 0; k < components; k++) {
                    componentExp[k] = Math.max(0, exponent(data[offset + k]));
                }
            }

            for (int k = 0; k < components; k++) {
                int exp =
                        (mode == ExponentMode.SHARED_VECTOR ? vectorExp : componentExp[k])
                                - (bits - 1);
                int mantissa = roundSigned(data[offset + k], exp2(-exp));
                mantissa = Math.min(mantissa, 0x7fffff);
                destination[offset + k] = (mantissa & 0xffffff) | (exp << 24);
            }
        }
    }

    /**
     * Decodes exponential records in place to raw IEEE-754 float bits.
     */
    public static void decodeFilterExp(int[] buffer, int count, int stride) {
        require(stride > 0 && stride % 4 == 0, "Invalid exponential filter stride");
        int components = stride / 4;
        Checks.records(buffer.length, count, components, components);
        int length = count * components;
        for (int i = 0; i < length; i++) {
            int value = buffer[i];
            int mantissa = (value << 8) >> 8;
            buffer[i] = Float.floatToRawIntBits(exp2(value >> 24) * (float) mantissa);
        }
    }

    /**
     * Encodes RGBA as YCoCg-R and a reduced-precision alpha component.
     */
    public static void encodeFilterColor(
            byte[] destination, int count, int stride, int bits, float[] data) {
        validate(destination, count, stride, bits, 2);
        Checks.records(data.length, count, 4, 4);
        int width = stride / 4;
        for (int i = 0; i < count; i++) {
            int in = i * 4;
            int out = i * stride;
            int r = Quantization.quantizeUnorm(data[in], bits);
            int g = Quantization.quantizeUnorm(data[in + 1], bits);
            int b = Quantization.quantizeUnorm(data[in + 2], bits);
            int co = (r - b) / 2;
            int tmp = b + co;
            int cg = (g - tmp) / 2;
            int y = tmp + cg;
            final int a = (Quantization.quantizeUnorm(data[in + 3], bits) >>> 1) | (1 << (bits - 1));
            put(destination, out, y, width);
            put(destination, out + width, co, width);
            put(destination, out + width * 2, cg, width);
            put(destination, out + width * 3, a, width);
        }
    }

    /**
     * Restores RGBA to unsigned normalized 8- or 16-bit components in place.
     */
    public static void decodeFilterColor(byte[] buffer, int count, int stride) {
        validate(buffer, count, stride, 2, 2);
        int width = stride / 4;
        float max = (1 << (width * 8)) - 1;
        for (int i = 0; i < count; i++) {
            int out = i * stride;
            int a = unsigned(buffer, out + width * 3, width);
            int range = a;
            range |= range >>> 1;
            range |= range >>> 2;
            range |= range >>> 4;
            range |= range >>> 8;
            int y = unsigned(buffer, out, width);
            int co = signed(buffer, out + width, width);
            int cg = signed(buffer, out + width * 2, width);
            int r = y + co - cg;
            int g = y + cg;
            final int b = y - co - cg;
            a = ((a << 1) & range) | (a & 1);
            float scale = max / range;
            put(buffer, out, (int) (r * scale + 0.5f), width);
            put(buffer, out + width, (int) (g * scale + 0.5f), width);
            put(buffer, out + width * 2, (int) (b * scale + 0.5f), width);
            put(buffer, out + width * 3, (int) (a * scale + 0.5f), width);
        }
    }
}
