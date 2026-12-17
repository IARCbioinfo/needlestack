# Releasing Needlestack 2

The [v1.1 release](https://github.com/IARCbioinfo/needlestack/releases/tag/v1.1) used a Nextflow pipeline and an image of its dependencies. A v2 release distributes a compiled program. A Docker tag alone cannot change the version printed by that program.

## Prepare a release candidate

1. Choose a version `X.Y.Z`. In [CMakeLists.txt](CMakeLists.txt) set `project(needlestack VERSION X.Y.Z ...)` and change the default of `NEEDLESTACK_DEV_BUILD` to `OFF` in the release commit. Fresh source builds and the native Docker build then use the same version. The executable and VCF `##source` line both use this setting. Keep it `ON` during development. Do not edit the historical scripts in `bin/` or `needlestack.nf`.
2. Replace the Unreleased heading in [CHANGELOG.md](CHANGELOG.md) with the version and release date. Link to the previous tag comparison, describe any migration steps and update the status and installation instructions in [README.md](README.md). Check [USAGE.md](USAGE.md) against `needlestack --help`. Give the exact tested image name and tag once available.
3. Review the [validation results](benchmarks/README.md), [solver and genotype comparisons](https://github.com/IARCbioinfo/needlestack/issues/201#issuecomment-7788275152) and known limitations with the maintainers. Record which assays and inputs were tested. A passing build alone cannot establish sensitivity or false-positive rates.
4. Open a pull request against `master`. Check the [GitHub Actions workflow](.github/workflows/ci.yml) on the proposed revision. Confirm the changelog date matches the intended publication date. If it changes, update it before tagging and rerun CI. The required jobs are Release, ASan and UBSan, TSan and Container. They run tests and build a local image. They do not publish artifacts. No CircleCI deployment, beta branch deletion or change to branch protection is needed.

## Test the exact revision

Start in a clean checkout. Use a fresh build directory so an old CMake cache cannot hide the default version. Install the [build dependencies](README.md#quick-start), Python 3.10+, samtools and bcftools **before** configuring. Install tabix and bedtools for the validation self-tests. Install R for the plot test and the separate comparisons.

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
- For comparisons, build `build/needlestack` in a clean checkout as in the quick start. Run the [R, alignment and simulation checks](benchmarks/README.md#run-locally) and the biological validation self-tests:

  ```sh
  for script in stage run issue201 evaluate; do
      python3 -B "benchmarks/validation/${script}.py" --self-test
  done
  ```

  Confirm that any biological validation summaries shipped in `benchmarks/validation/results/` correspond to reproducible task definitions and matching binary provenance. Report the input revisions, versions and BAQ conditions with any new timings.

## Publish after approval

1. After review and merge, check that the exact commit on `master` has passed the four CI jobs. Repeat the version checks on that commit. Check the existing [GitHub releases](https://github.com/IARCbioinfo/needlestack/releases), Git tags and [Docker Hub tags](https://hub.docker.com/r/iarcbioinfo/needlestack/tags). Never move a published tag.
2. Create the annotated Git tag `vX.Y.Z` at that commit and push the tag. In GitHub, draft a **stable release** against that tag. Include the migration guide and known limitations. Once approved, click **Publish release**. This starts [Publish to Docker Hub](.github/workflows/dockerhub.yml). Pushing a tag alone, saving a draft or publishing a prerelease leaves Docker Hub unchanged.
3. Check the [workflow run](https://github.com/IARCbioinfo/needlestack/actions/workflows/dockerhub.yml). GitHub builds the tagged commit from [docker/native.Dockerfile](docker/native.Dockerfile) on Linux AMD64, runs the model and CLI tests, checks the installed Needlestack version and runs bcftools. For example, `v2.0.0` must report `2.0.0`. The workflow pushes only `iarcbioinfo/needlestack:v2.0.0` for that release. It leaves `latest` and the v1 tags untouched.
4. Use the pull command in the job summary to fetch the image by digest. Verify its version and repeat the [TP53 example](README.md#try-it-on-tp53) with that image. Add the tested command, digest, platform and source commit to the release notes. If distributing a SIF, verify the converted image on Linux.
5. Update the [wiki](https://github.com/IARCbioinfo/needlestack/wiki) and registry description. Check the public links and a fresh checkout. For the next development cycle, advance the CMake version, restore the `ON` default and open a new Unreleased section.

## Docker Hub access and recovery

The [Docker OIDC connection](https://docs.docker.com/security/authentication/oidc-connections/create-manage/) named `needlestack-releases` lets the job sign in as `iarcbioinfo` with a short-lived token. No personal access token is required. Leave the old Docker Hub automated builds disabled.

- Docker Home checks the [GitHub subject](https://docs.docker.com/security/authentication/oidc-connections/rulesets-claims/) against `repo:IARCbioinfo/needlestack:ref:refs/tags/v*.*.*`. It grants **Image Push** on `iarcbioinfo/needlestack` only. This rule matches tag refs. The workflow restricts publication to [published releases](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows#release) with a stable version. Review who can create version tags and any workflow that requests `id-token: write` on those tags.
- The GitHub Actions repository variable `DOCKERHUB_OIDC_CONNECTIONID` holds the connection ID. If sign-in fails, compare it with Docker Home under **Identity & auth → OIDC connections** and check the connection's **Failures** tab.
- The GitHub release can be public even if the image job fails. Check Docker Hub before retrying. The job stops if the tag already exists or its availability cannot be checked. For a transient failure before the push, rerun the failed job. If the image exists, verify its digest and source revision before updating the release notes. A correction to published code needs a new version.
