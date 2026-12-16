# meshoptimizer4j

A Java 11 port of the scalar algorithms in [meshoptimizer v1.3](https://github.com/zeux/meshoptimizer/tree/v1.3), pinned to `9e1f07b159d3cb777f1c67ed31fc11fd117986f4`. The library is pure Java and has no runtime dependencies. The Java API uses primitive arrays for algorithm inputs and outputs, with NIO helpers for integration with engines such as jMonkeyEngine.

This port was implemented with AI assistance from OpenAI Codex using GPT-6.2 Sol (`gpt-6.2-sol`).

| API | Operations |
| --- | --- |
| `VertexRemap`, `IndexTopology` | Vertex deduplication, remap, shadow and filtered indices, adjacency, tessellation and provoking vertices |
| `VertexCache`, `VertexFetch`, `Overdraw`, `TriangleStrip` | Index and vertex ordering, overdraw optimization and triangle strips |
| `MeshAnalysis`, `RasterAnalysis`, `SpatialOrder` | Cache and fetch simulation, projected coverage, overdraw and spatial ordering |
| `IndexCodec`, `VertexCodec`, `MeshletCodec`, `VertexFilters`, `Quantization` | Binary formats, vertex filters and quantization |
| `Simplification` | Quadric simplification, attribute weighting, vertex updates, pruning, grid simplification and point simplification |
| `Meshlets`, `MeshletUtilities`, `ClusterPartition` | Meshlet construction, optimization, indexing, culling bounds and cluster partitioning |
| `TangentSpace`, `OpacityMaps`, `Remeshing` | Per-corner tangent and normal generation, opacity micromaps and experimental voxel remeshing |

Strides are in bytes. Positions use float3 data and index buffers use `int[]`. The binary codecs preserve unsigned index bit patterns in Java primitive types. Allocate output capacity according to the upstream contract or the corresponding `*Bound` method. Simplification returns the number of output indices and writes the error to the first element of an optional `float[]`.

Codec versions are selected per encoding call. Default calls encode version 1. Java allocates scratch storage on the JVM, so the C allocator callback has no corresponding Java API.

## jMonkeyEngine 3.10.0-stable

`MeshBuffers` reads the remaining range of NIO buffers without changing their positions. The integration below assumes an indexed triangle mesh with a tightly packed float3 position buffer.

```java
import com.jme3.scene.Mesh;
import com.jme3.scene.VertexBuffer;
import com.jme3.util.BufferUtils;
import java.nio.FloatBuffer;
import java.nio.IntBuffer;
import org.ngengine.meshoptimizer.MeshBuffers;
import org.ngengine.meshoptimizer.Overdraw;
import org.ngengine.meshoptimizer.VertexCache;

// mesh is a jMonkeyEngine Mesh.
VertexBuffer positions = mesh.getBuffer(VertexBuffer.Type.Position);
VertexBuffer indices = mesh.getBuffer(VertexBuffer.Type.Index);
float[] xyz = MeshBuffers.copyPositions((FloatBuffer) positions.getDataReadOnly());
int[] optimized = MeshBuffers.copyIndices(indices.getDataReadOnly());

VertexCache.optimizeVertexCache(optimized, optimized, optimized.length, mesh.getVertexCount());
Overdraw.optimizeOverdraw(optimized, optimized, optimized.length, xyz, mesh.getVertexCount(), 12, 1.05f);

IntBuffer output = BufferUtils.createIntBuffer(optimized);
mesh.clearBuffer(VertexBuffer.Type.Index);
mesh.setBuffer(VertexBuffer.Type.Index, 3, output);
mesh.updateCounts();
```

The integration test uses `jme3-core:3.10.0-stable`. Applications provide their own engine dependency. Interleaved NIO data can be passed as a remaining byte range through `VertexRemap.Stream` or converted to strided float arrays for position-based algorithms.

## Build and verification

Run Gradle on JDK 21. The Java artifacts are compiled with `--release 11`.

```sh
./gradlew assemble                         # Java artifacts only
./gradlew test                             # JVM tests, including jMonkeyEngine
./gradlew parityTest                       # Differential tests against meshoptimizer C++
./gradlew build -PtestJava11               # All tests on an installed Java 11 toolchain
```

The parity task requires a C++11 compiler on macOS or Linux. It downloads the pinned upstream source archive and verifies its SHA-256 before compiling a scalar reference executable with floating-point contraction disabled. Set `CXX` to choose a compiler. The tests compare index ordering, encoded bytes, raw float bits, and return values across deterministic fixtures. Floating-point parity refers to that scalar reference, including its rounding and ordering choices.

## Publication

The project uses the Maven coordinates `org.ngengine:meshoptimizer4j`. Pushes to the default `main` branch publish the `-SNAPSHOT` version in [gradle.properties](gradle.properties) to the [Central Portal snapshot repository](https://central.sonatype.com/repository/maven-snapshots/). Tags in the form `vMAJOR.MINOR.PATCH` publish signed releases to Maven Central after verification.

The [publication workflow](.github/workflows/publish.yml) expects `MAVEN_CENTRAL_USERNAME` and `MAVEN_CENTRAL_PASSWORD`. Releases also use `MAVEN_SIGNING_KEY` and `MAVEN_SIGNING_PASSWORD`. The Central Portal account must own the Maven namespace and have snapshots enabled. For a local publication check, run `./gradlew publishToMavenLocal`.

## License

MIT. [LICENSE.md](LICENSE.md) contains the original meshoptimizer copyright and license.
