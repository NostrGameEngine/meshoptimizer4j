package org.ngengine.meshoptimizer;

import static org.ngengine.meshoptimizer.Checks.require;

/**
 * Scalar quantization and half-float conversion from meshoptimizer v1.3.
 */
public final strictfp class Quantization {
    private Quantization() {}

    /**
     * Quantizes a value in [0, 1] to an unsigned normalized integer.
     */
    public static int quantizeUnorm(float value, int bits) {
        require(bits >= 1 && bits <= 30, "Invalid unsigned quantization width");
        float scale = (1 << bits) - 1;
        value = value >= 0 ? value : 0;
        value = value <= 1 ? value : 1;
        return (int) (value * scale + 0.5f);
    }

    /**
     * Quantizes a value in [-1, 1] to a signed normalized integer.
     */
    public static int quantizeSnorm(float value, int bits) {
        require(bits >= 2 && bits <= 31, "Invalid signed quantization width");
        float scale = (1 << (bits - 1)) - 1;
        float round = value >= 0 ? 0.5f : -0.5f;
        value = value >= -1 ? value : -1;
        value = value <= 1 ? value : 1;
        return (int) (value * scale + round);
    }

    /**
     * Converts a float to binary16 bits, flushing subnormals and canonicalizing NaNs.
     */
    public static short quantizeHalf(float value) {
        int bits = Float.floatToRawIntBits(value);
        int sign = (bits >>> 16) & 0x8000;
        int magnitude = bits & 0x7fffffff;
        int half = (magnitude - (112 << 23) + (1 << 12)) >> 13;
        if (magnitude < (113 << 23)) {
            half = 0;
        } else if (magnitude > (255 << 23)) {
            half = 0x7e00;
        } else if (magnitude >= (143 << 23)) {
            half = 0x7c00;
        }
        return (short) (sign | half);
    }

    /**
     * Converts binary16 bits to a float, flushing subnormals to signed zero.
     */
    public static float dequantizeHalf(short half) {
        int sign = (half & 0x8000) << 16;
        int magnitude = half & 0x7fff;
        int result = (magnitude + (112 << 10)) << 13;
        if (magnitude < (1 << 10)) {
            result = 0;
        } else if (magnitude >= (31 << 10)) {
            result += 112 << 23;
        }
        return Float.intBitsToFloat(sign | result);
    }

    /**
     * Rounds to the requested mantissa precision and flushes subnormals.
     */
    public static float quantizeFloat(float value, int bits) {
        require(bits >= 0 && bits <= 23, "Invalid mantissa precision");
        int raw = Float.floatToRawIntBits(value);
        int exponent = raw & 0x7f800000;
        int step = 1 << (23 - bits);
        int rounded = (raw + (step >> 1)) & ~(step - 1);
        return Float.intBitsToFloat(exponent == 0 ? 0 : exponent == 0x7f800000 ? raw : rounded);
    }

    /**
     * Selects a position grid exponent for the specified float3 bounds.
     */
    public static int computePositionExponent(
            float[] min, float[] max, int minExponent, int maxBits) {
        require(
                min.length >= 3
                        && max.length >= 3
                        && minExponent >= -126
                        && maxBits >= 2
                        && maxBits <= 24,
                "Invalid position exponent arguments");
        float maxComponent = 0;
        for (int i = 0; i < 3; i++) {
            float a = Math.abs(min[i]);
            float b = Math.abs(max[i]);
            maxComponent = maxComponent < a ? a : maxComponent;
            maxComponent = maxComponent < b ? b : maxComponent;
        }
        int componentExponent = frexpExponent(maxComponent);
        float componentFraction = Math.scalb(maxComponent, -componentExponent);
        int componentOffset = 23 - (componentFraction >= 1f - 0x1.0p-24f ? 1 : 0);
        int exponent = Math.max(minExponent, componentExponent - componentOffset);

        float scale = Math.scalb(1f, -exponent);
        float range = 0;
        for (int i = 0; i < 3; i++) {
            float a = (float) Math.floor(min[i] * scale);
            float b = (float) Math.ceil(max[i] * scale);
            range = range < b - a ? b - a : range;
        }
        int rangeExponent = frexpExponent(range);
        if (rangeExponent > maxBits) {
            exponent += rangeExponent - maxBits;
            if (Math.scalb(range, -rangeExponent) >= 1f - 1f / ((1 << maxBits) - 1)) {
                exponent++;
            }
        }
        return exponent;
    }

    private static int frexpExponent(float value) {
        int exponent = Math.getExponent(value);
        if (exponent == Float.MAX_EXPONENT + 1 || value == 0) {
            return 0;
        }
        return exponent < Float.MIN_EXPONENT
                ? Math.getExponent(value * 0x1p24f) - 23
                : exponent + 1;
    }
}
