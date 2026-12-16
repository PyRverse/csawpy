# Adapted from PyRverse/saturna add09ff (GPL-3.0-or-later).
"""Verify release artifacts against the Git index before installing them."""

import re
import subprocess
import tarfile
import tomllib
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def index_bytes(path, root=ROOT):
    """Return the staged Git content, ignoring later edits in the working tree."""
    return subprocess.check_output(["git", "show", f":{path}"], cwd=root)


def local_paths():
    # A root directory such as HOME=/ would match every file, so skip it.
    paths = (ROOT, Path.home())
    return [bytes(path) for path in paths if path != Path(path.anchor)]


def check_files(files, expected, read=index_bytes):
    if files.keys() != expected.keys():
        raise ValueError(
            f"Missing: {expected.keys() - files.keys()}, "
            f"unexpected: {files.keys() - expected.keys()}"
        )
    for name, content in files.items():
        source = expected[name]
        if source and content != read(source):
            raise ValueError(f"Content differs from the Git index in {name}")
        if any(path in content for path in local_paths()) or re.search(
            rb"(?:/(?:home|Users)/|[A-Za-z]:\\Users\\)[^/\\\s]+", content
        ):
            raise ValueError(f"Machine-specific path in {name}")


def main():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    stem = f"csawpy-{project['version']}"
    artifacts = {
        path.name
        for path in (ROOT / "dist").iterdir()
        if path.name.endswith((".whl", ".tar.gz"))
    }
    if artifacts != {f"{stem}.tar.gz", f"{stem}-py3-none-any.whl"}:
        raise ValueError(
            f"Expected only the current source and wheel builds, found {artifacts}"
        )
    tracked = (
        subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT)
        .decode()
        .split("\0")
    )
    sources = {f"{stem}/{path}": path for path in tracked if path}
    sources[f"{stem}/PKG-INFO"] = None
    with tarfile.open(ROOT / "dist" / f"{stem}.tar.gz") as archive:
        files = {}
        for member in archive:
            if not member.isfile() or member.name in files:
                raise ValueError(f"Unexpected archive member {member.name}")
            files[member.name] = archive.extractfile(member).read()
        check_files(files, sources)

    info = f"{stem}.dist-info"
    wheel = {path[4:]: path for path in tracked if path.startswith("src/csawpy/")}
    for path in ("LICENSE", "NOTICE"):
        wheel[f"{info}/licenses/{path}"] = path
    for name in ("METADATA", "WHEEL", "RECORD"):
        wheel[f"{info}/{name}"] = None
    with zipfile.ZipFile(ROOT / "dist" / f"{stem}-py3-none-any.whl") as archive:
        if len(archive.namelist()) != len(set(archive.namelist())):
            raise ValueError("Duplicate wheel member")
        check_files({name: archive.read(name) for name in archive.namelist()}, wheel)
    print(f"Verified {len(sources)} source and {len(wheel)} wheel files")


if __name__ == "__main__":
    main()
