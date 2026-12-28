# Publishing meshoptimizer4j

The workflows target `NostrGameEngine/meshoptimizer4j`. Each publication runs the
Java 11 checks and the pinned C++ parity test first.

| Build | Trigger | Artifact version | Destinations |
| --- | --- | --- | --- |
| Snapshot | Push to `main` with `NGE_PUBLISH_SNAPSHOTS=true` | `VERSION_NAME` in gradle.properties | Central snapshots and NGE `/snapshots/` |
| Candidate | Dispatch `release-candidate.yml` at tag `v1.2.3-RC` with a unique `request` | `1.2.3` | NGE `/staging/` only |
| Release | Publish a stable GitHub release for tag `v1.2.3` | `1.2.3` | Maven Central and NGE `/releases/` |

The leading `v` is optional. A tag push alone does not publish a stable release.
Candidates use the final coordinates so downstream builds can test them in staging.

## Repository configuration

- Enable snapshots for the verified `org.ngengine` namespace in the [Central Portal](https://central.sonatype.org/publish/publish-portal-snapshots/).
  Set the GitHub Actions variable `NGE_PUBLISH_SNAPSHOTS` to `true` for automatic snapshots.
- Set `SONATYPE_USERNAME` and `SONATYPE_PASSWORD` to a Central Portal token pair.
  For signed releases, set `GPG_PRIVATE_KEY` to the ASCII-armored private key and
  `GPG_PASSPHRASE` to its passphrase.
- Set `NGE_MAVEN_PUBLISH_TOKEN` to an `alias:token` pair for [the NGE registry](https://maven.ngengine.org/).
  Without it, the snapshot and release workflow publishes only to Central.
- Restrict the `release-candidate` environment to tags matching `*-RC`. Set
  `NGE_STAGING_USERNAME` and `NGE_STAGING_PASSWORD` there. Missing credentials
  skip staging and block promotion.
- Grant the catalog's publisher and dispatcher GitHub Apps access to this repository.
  The catalog manages their credentials. The receipt workflow uses
  `RELEASE_CATALOG_REPORT_TOKEN` to report successful stable releases.

## Release train

[libs.catalog](https://github.com/NostrGameEngine/libs.catalog/blob/main/release-train.toml)
tracks `org.ngengine:meshoptimizer4j` on `main`. Use the candidate flow for the first
release. The train stages the selected commit and checks the JAR and POM before
promotion. Subsequent direct releases require a published baseline.

`Build` checks pull requests. `Publish` handles snapshots and stable releases.
The receipt workflow listens to `Publish` and reports a stable version for the
catalog to verify against Maven Central.
