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
- In the `release-candidate` environment set `NGE_STAGING_USERNAME` and
  `NGE_STAGING_PASSWORD`. The candidate workflow skips deployment if either is missing.
- For coordinated releases through `NostrGameEngine/libs.catalog`, register the
  project in the catalog and configure `RELEASE_REPOSITORY_APP_CLIENT_ID`,
  `RELEASE_REPOSITORY_APP_PRIVATE_KEY` and `RELEASE_CATALOG_REPORT_TOKEN`.
