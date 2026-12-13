# Releasing Needlestack 2

The [v1.1 release](https://github.com/IARCbioinfo/needlestack/releases/tag/v1.1) used a Nextflow pipeline and an image of its dependencies. A v2 release distributes a compiled program. A Docker tag alone cannot change the version printed by that program.

## Prepare a release candidate

1. Choose a version `X.Y.Z`. In [CMakeLists.txt](CMakeLists.txt) set `project(needlestack VERSION X.Y.Z ...)` and change the default of `NEEDLESTACK_DEV_BUILD` to `OFF` in the release commit. Fresh source builds and the native Docker build then use the same version. The executable and VCF `##source` line both use this setting. Keep it `ON` during development. Do not edit the historical scripts in `bin/` or `needlestack.nf`.
2. Replace the Unreleased heading in [CHANGELOG.md](CHANGELOG.md) with the version and release date. Link to the previous tag comparison, describe any migration steps and update the status and installation instructions in [README.md](README.md). Check [USAGE.md](USAGE.md) against `needlestack --help`. Give the exact tested image name and tag once available.
3. Review the [validation results](benchmarks/README.md), open [validation questions](https://github.com/IARCbioinfo/needlestack/issues/201) and known limitations with the maintainers. Record which assays and inputs were tested. A passing build alone cannot establish sensitivity or false-positive rates.
4. Open a pull request against `master`. Check the [GitHub Actions workflow](.github/workflows/ci.yml) on the proposed revision. The required jobs are Release, ASan and UBSan, TSan and Container. They run tests and build a local image. They do not publish artifacts. No CircleCI deployment, beta branch deletion or change to branch protection is needed.

## Test the exact revision

Start in a clean checkout. Use a fresh build directory so an old CMake cache cannot hide the default version. Install the [build dependencies](README.md#quick-start), Python 3.8+, samtools and bcftools **before** configuring. Install R for the plot test and the separate comparisons.

```sh
set -eu
version=2.0.0  # replace with the proposed version
build=$(mktemp -d)
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$build" -j 4
(cd "$build" && ctest -N | grep 'Test #.*: cli' && ctest --output-on-failure)
cmake --install "$build" --prefix "$build/install"
export PATH="$build/install/bin:$PATH"
test "$(needlestack --version | cut -d' ' -f2)" = "$version"
docker build -f docker/native.Dockerfile -t "needlestack:v$version" .
test "$(docker run --rm "needlestack:v$version" needlestack --version | cut -d' ' -f2)" = "$version"
docker run --rm "needlestack:v$version" bcftools --version
```

Both copies must report the same version without `-dev`. To rehearse on a development branch only, pass `-DNEEDLESTACK_DEV_BUILD=OFF` to CMake and `--build-arg NEEDLESTACK_DEV_BUILD=OFF` to Docker. Repeat the check **without** overrides on the actual release revision.

- Run the [TP53 example](README.md#try-it-on-tp53) and confirm the sample count, site filters and `##source=needlestack-X.Y.Z`. Check `annotate` on an independent VCF with AD. Inspect the input caller's QUAL, FILTER, INFO/AF and genotypes after annotation.
- Run `python3 -B tests/nextflow.py needlestack samtools bcftools` with Nextflow on PATH. Check the [container example](USAGE.md#containers) on the architectures to be distributed. A local Docker build normally covers only the build host's architecture.
- For comparisons, build `build/needlestack` in a clean checkout as in the quick start. Run the [R, alignment and simulation checks](benchmarks/README.md#run-locally). Report the input revisions, versions and BAQ conditions with any new timings.

## Publish after approval

1. After review and merge, check that the exact commit on `master` has passed the required jobs. Repeat the version checks on that commit. Check for existing Git tags, releases and image tags. Resolve any mismatch before publishing. Never move a published tag.
2. Check the registry's build rules before creating a tag. A rule targeting the old `docker/Dockerfile` will fail on v2 because that recipe has moved to the archive. Once the registry is ready, create the annotated Git tag `vX.Y.Z` at the tested commit. Use the same tag for the GitHub release and the native container.
3. Build from the tag with [docker/native.Dockerfile](docker/native.Dockerfile) and the repository root as the build context. Publish to the agreed registry, keeping historical tags intact. Pull the published image by digest on each advertised architecture and repeat the version and TP53 checks. Record the image digest, supported architectures and source commit. If distributing a SIF, verify the converted image on Linux.
4. Publish the release notes with the tested installation command, digest, migration link and limitations. Update the [wiki](https://github.com/IARCbioinfo/needlestack/wiki) and registry description. Check the public links and a fresh checkout. For the next development cycle, advance the CMake version, restore the `ON` default and open a new Unreleased section.
