package org.ngengine.meshoptimizer;

/**
 * Triangle-strip optimization based on Evans, Skiena and Varshney (1996).
 */
public final class TriangleStrip {
    private TriangleStrip() {}

    private static int findStripFirst(int[] buffer, int bufferSize, byte[] valence) {
        int index = 0;
        int iv = Integer.MAX_VALUE;

        for (int i = 0; i < bufferSize; ++i) {
            int va = valence[buffer[i * 3 + 0]] & 255;
            int vb = valence[buffer[i * 3 + 1]] & 255;
            int vc = valence[buffer[i * 3 + 2]] & 255;
            int v = (va < vb && va < vc) ? va : (vb < vc ? vb : vc);

            if (v < iv) {
                index = i;
                iv = v;
            }
        }

        return index;
    }

    private static int findStripNext(int[] buffer, int bufferSize, int e0, int e1) {
        for (int i = 0; i < bufferSize; ++i) {
            int a = buffer[i * 3 + 0];
            int b = buffer[i * 3 + 1];
            int c = buffer[i * 3 + 2];

            if (e0 == a && e1 == b) {
                return (i << 2) | 2;
            } else if (e0 == b && e1 == c) {
                return (i << 2) | 0;
            } else if (e0 == c && e1 == a) {
                return (i << 2) | 1;
            }
        }

        return -1;
    }

    /**
     * Converts a triangle list into a strip, with zero selecting degenerate connectors.
     */
    public static int stripify(
            int[] destination, int[] indices, int indexCount, int vertexCount, int restartIndex) {
        Checks.triangles(indexCount);
        Checks.indices(indices, indexCount, vertexCount);
        Checks.require(
                destination != indices && destination.length >= stripifyBound(indexCount),
                "Invalid strip destination");
        final int bufferCapacity = 8;
        int[] buffer = new int[bufferCapacity * 3];
        int bufferSize = 0;
        int indexOffset = 0;
        int[] strip = new int[2];
        int parity = 0;
        int stripSize = 0;

        // Eight-bit valence counters affect only the strip start heuristic.
        byte[] valence = new byte[vertexCount];
        for (int i = 0; i < indexCount; ++i) {
            valence[indices[i]]++;
        }

        int next = -1;

        while (bufferSize > 0 || indexOffset < indexCount) {
            assert next < 0 || ((next >> 2) < bufferSize && (next & 3) < 3);

            // fill triangle buffer
            while (bufferSize < bufferCapacity && indexOffset < indexCount) {
                buffer[bufferSize * 3 + 0] = indices[indexOffset + 0];
                buffer[bufferSize * 3 + 1] = indices[indexOffset + 1];
                buffer[bufferSize * 3 + 2] = indices[indexOffset + 2];

                bufferSize++;
                indexOffset += 3;
            }

            assert bufferSize > 0;

            // Continue the strip when possible, otherwise start at a low-valence triangle.
            int i = next >= 0 ? next >> 2 : findStripFirst(buffer, bufferSize, valence);
            int a = buffer[i * 3 + 0];
            int b = buffer[i * 3 + 1];
            int c = buffer[i * 3 + 2];
            valence[a]--;
            valence[b]--;
            valence[c]--;

            // Save the next vertex before removing the triangle. Preserve the order of the others.
            final int v = next >= 0 ? buffer[i * 3 + (next & 3)] : -1;
            System.arraycopy(buffer, (i + 1) * 3, buffer, i * 3, (bufferSize - i - 1) * 3);
            bufferSize--;

            if (next >= 0) {
                // find next triangle (note that edge order flips on every iteration)
                // in some cases we need to perform a swap to pick a different outgoing triangle
                // edge
                // for [a b c], the default strip edge is [b c], but we might want to use [a c]
                int cont =
                        findStripNext(
                                buffer,
                                bufferSize,
                                parity != 0 ? strip[1] : v,
                                parity != 0 ? v : strip[1]);
                int swap =
                        cont < 0
                                ? findStripNext(
                                        buffer,
                                        bufferSize,
                                        parity != 0 ? v : strip[0],
                                        parity != 0 ? strip[0] : v)
                                : -1;

                if (cont < 0 && swap >= 0) {
                    // [a b c] => [a b a c]
                    destination[stripSize++] = strip[0];
                    destination[stripSize++] = v;

                    // next strip has same winding
                    // ? a b => b a v
                    strip[1] = v;

                    next = swap;
                } else {
                    // emit the next vertex in the strip
                    destination[stripSize++] = v;

                    // next strip has flipped winding
                    strip[0] = strip[1];
                    strip[1] = v;
                    parity ^= 1;

                    next = cont;
                }
            } else {
                // we need to pre-rotate the triangle so that we will find a match in the existing
                // buffer on the next iteration
                int ea = findStripNext(buffer, bufferSize, c, b);
                int eb = findStripNext(buffer, bufferSize, a, c);
                int ec = findStripNext(buffer, bufferSize, b, a);

                // Prefer the earliest matching triangle to reduce cache misses and improve strip length.
                int firstMatch = Integer.MAX_VALUE;
                firstMatch = (ea >= 0 && firstMatch > ea) ? ea : firstMatch;
                firstMatch = (eb >= 0 && firstMatch > eb) ? eb : firstMatch;
                firstMatch = (ec >= 0 && firstMatch > ec) ? ec : firstMatch;

                if (ea == firstMatch) {
                    // keep abc
                    next = ea;
                } else if (eb == firstMatch) {
                    // abc -> bca
                    int t = a;
                    a = b;
                    b = c;
                    c = t;

                    next = eb;
                } else if (ec == firstMatch) {
                    // abc -> cab
                    int t = c;
                    c = b;
                    b = a;
                    a = t;

                    next = ec;
                }

                if (restartIndex != 0) {
                    if (stripSize != 0) {
                        destination[stripSize++] = restartIndex;
                    }

                    destination[stripSize++] = a;
                    destination[stripSize++] = b;
                    destination[stripSize++] = c;

                    // new strip always starts with the same edge winding
                    strip[0] = b;
                    strip[1] = c;
                    parity = 1;
                } else {
                    if (stripSize != 0) {
                        // connect last strip using degenerate triangles
                        destination[stripSize++] = strip[1];
                        destination[stripSize++] = a;
                    }

                    // note that we may need to flip the emitted triangle based on parity
                    // we always end up with outgoing edge "cb" in the end
                    int e0 = parity != 0 ? c : b;
                    int e1 = parity != 0 ? b : c;

                    destination[stripSize++] = a;
                    destination[stripSize++] = e0;
                    destination[stripSize++] = e1;

                    strip[0] = e0;
                    strip[1] = e1;
                    parity ^= 1;
                }
            }
        }

        return stripSize;
    }

    /**
     * Returns the worst-case strip index count.
     */
    public static int stripifyBound(int indexCount) {
        Checks.triangles(indexCount);

        // worst case without restarts is 2 degenerate indices and 3 indices per triangle
        // worst case with restarts is 1 restart index and 3 indices per triangle
        return Math.multiplyExact(indexCount / 3, 5);
    }

    /**
     * Expands a strip into a triangle list, skipping degenerate triangles.
     */
    public static int unstripify(
            int[] destination, int[] indices, int indexCount, int restartIndex) {
        Checks.require(
                destination != indices
                        && indexCount >= 0
                        && indexCount <= indices.length
                        && destination.length >= unstripifyBound(indexCount),
                "Invalid triangle-list destination");

        int offset = 0;
        int start = 0;

        for (int i = 0; i < indexCount; ++i) {
            if (restartIndex != 0 && indices[i] == restartIndex) {
                start = i + 1;
            } else if (i - start >= 2) {
                int a = indices[i - 2];
                int b = indices[i - 1];
                int c = indices[i];

                // flip winding for odd triangles
                if (((i - start) & 1) != 0) {
                    int t = a;
                    a = b;
                    b = t;
                }

                // although we use restart indices, strip swaps still produce degenerate triangles,
                // so skip them
                if (a != b && a != c && b != c) {
                    destination[offset + 0] = a;
                    destination[offset + 1] = b;
                    destination[offset + 2] = c;
                    offset += 3;
                }
            }
        }

        return offset;
    }

    /**
     * Returns the worst-case expanded index count.
     */
    public static int unstripifyBound(int indexCount) {
        Checks.require(indexCount >= 0, "Invalid strip count");

        return Math.multiplyExact(Math.max(0, indexCount - 2), 3);
    }
}
