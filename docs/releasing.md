# Package versions and releases

This page is about the versions of the Python packages and the web app. For
the versions of the data (resource versions and OmniPath releases), see
[versioning](versioning.md).

## The rule

All packages share one **release series**: the first two numbers of the
version (`major.minor`, for example `0.17`). Packages with the same series
work together.

- A **patch release** (`0.17.0` → `0.17.1`) changes one package. The change
  must be compatible: the package must work with all other packages of the
  series. Other packages do not change.
- A **minor release** (`0.17.x` → `0.18.0`) changes all packages together.
  Make one when a change is not compatible with the packages of the current
  series, for example when the API changes and the client must change too.
  Packages without changes get the new version too.
- A **major release** (`0.x` → `1.0`) follows the same procedure as a minor
  release.

The patch numbers of the packages are independent: `omnipath-client 0.17.3`
and `omnipath-core 0.17.0` can be the latest versions of the same series.

The packages pin each other to the series: `omnipath-core~=0.17.0` means
`>=0.17.0` and `<0.18`. pip and uv can then install the newest patch of each
package, and never a package from another series.

## The tools

| File | What it does |
|---|---|
| `[tool.bumpversion]` in `packages/*/pyproject.toml` | The version of each package and the files that contain it (`pyproject.toml`, `_metadata.py`, `Cargo.toml`) |
| `packages/web/.bumpversion.toml` | The version of the web app (`package.json`) |
| `.bumpversion.toml` | The release series, and the pins between the packages |
| `scripts/release.py` | Runs [bump-my-version](https://callowayproject.github.io/bump-my-version/) with these configs, updates `uv.lock`, commits and tags |
| `.github/workflows/release.yml` | Publishes a package to PyPI when its tag is pushed |

`make check` runs `scripts/release.py check`. It fails when a version is not
in the series, when two files of a package show different versions, or when
a pin between packages is not `~=<series>.0`.

Do not edit the versions by hand, and do not run bump-my-version directly:
use the script.

## Make a release

The working tree must be clean. Show the current versions:

```bash
python3 scripts/release.py show
```

Patch release of one or more packages:

```bash
python3 scripts/release.py patch client --dry-run   # show the changes
python3 scripts/release.py patch client
```

Minor release of all packages:

```bash
python3 scripts/release.py minor
```

The script makes one commit and one annotated tag for each changed package.
The tag has the form `<package>-v<version>`, for example `client-v0.17.1`.
Then push the commit and the tags:

```bash
git push origin HEAD --follow-tags
```

Each tag starts the release workflow. The workflow checks the versions,
builds the package (wheels for each platform for packages with Rust code),
uploads it to PyPI and makes a GitHub release. A minor release pushes one tag
for each package, so it starts one workflow for each package.

The web app has tags too (`web-v0.17.0`), but it is not on PyPI: the
workflow ignores its tags.

## PyPI

The workflow uses trusted publishing: no PyPI token is stored on GitHub.
Each PyPI project must have a trusted publisher with these values:

| Field | Value |
|---|---|
| Owner | `saezlab` |
| Repository | `omnipath` |
| Workflow | `release.yml` |
| Environment | `pypi` |

For a project that does not exist yet, add a "pending publisher" with the
same values on <https://pypi.org/manage/account/publishing/>. The first
upload creates the project.

The PyPI names are `omnipath-<package>`, for example `omnipath-resources`.
The old name of omnipath-resources, `pypath-omnipath`, gets no new releases.
