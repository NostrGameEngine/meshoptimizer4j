# meshoptimizer4j

A pure Java 11 port of [meshoptimizer v1.3](https://github.com/zeux/meshoptimizer/tree/v1.3).
It optimizes triangle meshes, generates LODs and meshlets, and compresses vertex and
index buffers. The library has no runtime dependencies.

## Usage

Use the [NGE snapshots repository](https://maven.ngengine.org/snapshots/) for development builds
or Maven Central for [published releases](.github/PUBLISHING.md).

```groovy
repositories {
    mavenCentral()
    maven { url = uri('https://maven.ngengine.org/snapshots/') }
}
dependencies {
    implementation 'org.ngengine:meshoptimizer4j:0.1.0-SNAPSHOT'
}
```

For an opaque triangle mesh, reorder the indices for the vertex cache, then reduce
overdraw. Here `positions` contains tightly packed XYZ floats and the stride is 12 bytes.

```java
int vertexCount = positions.length / 3;
int[] optimized = new int[indices.length];
VertexCache.optimizeVertexCache(optimized, indices, indices.length, vertexCount);
Overdraw.optimizeOverdraw(optimized, optimized, optimized.length, positions, vertexCount, 12, 1.05f);
```

## Verification

Run `./gradlew check` with JDK 21 and a C++11 compiler. To run just the differential
tests, use `./gradlew parityTest`. Gradle verifies the [pinned source archive](https://github.com/zeux/meshoptimizer/tree/9e1f07b159d3cb777f1c67ed31fc11fd117986f4)
and builds the scalar C++ reference for tests only.

The harness runs 1,000 deterministic cases across 86 operations, including experimental
APIs. It compares bytes, indices, counts and raw float bits. Java manages allocation
and selects codec versions per call. Native SIMD paths and command-line tools are
outside the comparison.

[MIT license](LICENSE.md). This port was implemented with AI assistance from OpenAI Codex using GPT-6.2 Sol (`gpt-6.2-sol`).

## Usage with jMonkeyEngine/Nostr Game Engine

For an indexed triangle `Mesh` with a separate float3 position buffer, replace the
index buffer before rendering. `MeshBuffers` leaves the original buffer positions unchanged.

```java
FloatBuffer xyz = (FloatBuffer) mesh.getBuffer(VertexBuffer.Type.Position).getDataReadOnly();
float[] positions = MeshBuffers.copyPositions(xyz);
int[] indices = MeshBuffers.copyIndices(mesh.getBuffer(VertexBuffer.Type.Index).getDataReadOnly());

VertexCache.optimizeVertexCache(indices, indices, indices.length, mesh.getVertexCount());
Overdraw.optimizeOverdraw(indices, indices, indices.length, positions, mesh.getVertexCount(), 12, 1.05f);

mesh.clearBuffer(VertexBuffer.Type.Index);
mesh.setBuffer(VertexBuffer.Type.Index, 3, BufferUtils.createIntBuffer(indices));
mesh.updateCounts();
```
