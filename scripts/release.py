#!/usr/bin/env python3
"""Show, check and bump the versions of the OmniPath packages.

All packages share one release series (major.minor). A patch release
changes one package; a minor release changes all of them together. See
docs/releasing.md.

    python3 scripts/release.py show
    python3 scripts/release.py check
    python3 scripts/release.py patch client [utils ...] [--dry-run] [--no-commit]
    python3 scripts/release.py minor [--dry-run] [--no-commit]

``patch`` and ``minor`` run bump-my-version, update uv.lock, make one commit
and tag each changed package as ``<package>-v<version>``, e.g.
``client-v0.17.1``. They do not push.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PACKAGES = ROOT / "packages"
SERIES_CONFIG = ROOT / ".bumpversion.toml"
SIBLING = re.compile(r"^(omnipath-[a-z]+)(\[[a-z0-9,-]+\])?(.*)$")


def series() -> str:
    """The shared release series, e.g. ``0.17``."""
    return tomllib.loads(SERIES_CONFIG.read_text())["tool"]["bumpversion"]["current_version"]


def config_file(package: str) -> Path:
    """The bump-my-version config of one package."""
    own = PACKAGES / package / ".bumpversion.toml"
    return own if own.exists() else PACKAGES / package / "pyproject.toml"


def packages() -> list[str]:
    """The packages that have a bump-my-version config."""
    found = []
    for directory in sorted(PACKAGES.iterdir()):
        pyproject = directory / "pyproject.toml"
        if (directory / ".bumpversion.toml").exists() or (
            pyproject.exists()
            and "bumpversion" in tomllib.loads(pyproject.read_text()).get("tool", {})
        ):
            found.append(directory.name)
    return found


def version(package: str) -> str:
    """The current version of one package, from its bump-my-version config."""
    return tomllib.loads(config_file(package).read_text())["tool"]["bumpversion"]["current_version"]


def problems() -> list[str]:
    """Everything that breaks the versioning rules."""
    found = []
    current = series()
    names = {f"omnipath-{p}" for p in packages()}
    for package in packages():
        number = version(package)
        if not number.startswith(f"{current}."):
            found.append(f"{package}: version {number} is not in the series {current}")
        pyproject = PACKAGES / package / "pyproject.toml"
        if pyproject.exists():
            project = tomllib.loads(pyproject.read_text()).get("project", {})
            if project.get("version") != number:
                found.append(
                    f"{package}: pyproject.toml has {project.get('version')}, not {number}"
                )
            requirements = list(project.get("dependencies", []))
            for extra in project.get("optional-dependencies", {}).values():
                requirements.extend(extra)
            for requirement in requirements:
                match = SIBLING.match(requirement.replace(" ", ""))
                if (
                    not match
                    or match.group(1) not in names
                    or match.group(1) == project.get("name")
                ):
                    continue
                if match.group(3) != f"~={current}.0":
                    found.append(f"{package}: '{requirement}' must be pinned as '~={current}.0'")
        cargo = PACKAGES / package / "Cargo.toml"
        if cargo.exists():
            cargo_version = tomllib.loads(cargo.read_text())["package"]["version"]
            if cargo_version != number:
                found.append(f"{package}: Cargo.toml has {cargo_version}, not {number}")
        package_json = PACKAGES / package / "package.json"
        if package_json.exists():
            npm_version = json.loads(package_json.read_text())["version"]
            if npm_version != number:
                found.append(f"{package}: package.json has {npm_version}, not {number}")
    return found


def run(*command: str, cwd: Path = ROOT) -> str:
    """Run a command and return its output."""
    return subprocess.run(command, cwd=cwd, check=True, text=True, capture_output=True).stdout


def bump(part: str, config: Path, dry_run: bool) -> None:
    """Run bump-my-version with one config."""
    command = [
        "uvx",
        "--from",
        "bump-my-version>=1.2,<2",
        "bump-my-version",
        "bump",
        part,
        "--config-file",
        str(config),
        "--allow-dirty",
    ]
    if dry_run:
        command += ["--dry-run", "--verbose"]
    print(run(*command, cwd=config.parent), end="")


def release(part: str, selected: list[str], dry_run: bool, commit: bool) -> None:
    """Bump the selected packages, lock, commit and tag."""
    if problems():
        sys.exit("Fix the problems that 'check' shows first.")
    if run("git", "status", "--porcelain", "--untracked-files=no").strip():
        sys.exit("The working tree has changes: commit or stash them first.")
    if part == "minor":
        bump("minor", SERIES_CONFIG, dry_run)
    for package in selected:
        bump(part, config_file(package), dry_run)
    if dry_run:
        return
    run("uv", "lock")
    remaining = problems()
    if remaining:
        sys.exit("After the bump:\n" + "\n".join(remaining))
    released = {package: version(package) for package in selected}
    summary = ", ".join(f"{p} {v}" for p, v in released.items())
    print(f"Bumped: {summary}")
    if not commit:
        return
    changed = run("git", "diff", "--name-only").split()
    run("git", "add", "--", *changed)
    title = f"Release {series()}" if part == "minor" else f"Release {summary}"
    run("git", "commit", "-m", f"{title}\n\n{summary}\n")
    for package, number in released.items():
        tag = f"{package}-v{number}"
        run("git", "tag", "-a", tag, "-m", f"omnipath-{package} {number}")
        print(f"Tagged {tag}")
    print("Push with: git push origin HEAD --follow-tags")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("show", help="list the packages and their versions")
    commands.add_parser("check", help="check that the versions follow the rules")
    patch = commands.add_parser(
        "patch", help="release one or more packages with a compatible change"
    )
    patch.add_argument("packages", nargs="+", choices=packages())
    minor = commands.add_parser("minor", help="start a new release series for all packages")
    for command in (patch, minor):
        command.add_argument(
            "--dry-run", action="store_true", help="show the changes, change nothing"
        )
        command.add_argument(
            "--no-commit", action="store_true", help="change the files, do not commit or tag"
        )
    args = parser.parse_args()

    if args.command == "show":
        print(f"series {series()}")
        for package in packages():
            print(f"{package:12} {version(package)}")
    elif args.command == "check":
        found = problems()
        print("\n".join(found) or f"All versions follow the series {series()}.")
        sys.exit(bool(found))
    elif args.command == "patch":
        release("patch", args.packages, args.dry_run, not args.no_commit)
    else:
        release("minor", packages(), args.dry_run, not args.no_commit)


if __name__ == "__main__":
    main()
