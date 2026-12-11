"""What produced a result: version, commit and seed, for every exported run.

A run manifest recorded the Python, platform and Streamlit versions but not
AgriPAM's own version, the commit it was built from, or the seed. A reviewer
holding an exported analysis could therefore not say which release wrote it,
which is the one thing an archived, DOI-cited release has to make answerable.

Nothing here imports a package the project does not already depend on: the seed
is read from the one line of config/project.yaml that declares it, and the
commit is read from the files git keeps, so a deployment without a git
checkout, or without PyYAML, still produces a manifest instead of an error.
"""
from __future__ import annotations

import re
from pathlib import Path

#: Fallback when config/project.yaml cannot be read. Tests assert the two agree.
RANDOM_SEED = 42

_SEED_LINE = re.compile(r"^\s*random_seed\s*:\s*(\d+)\s*(?:#.*)?$", re.MULTILINE)


def package_version() -> str:
    """The installed distribution version, or the version declared in the package."""
    try:  # the installed distribution is authoritative when there is one
        from importlib.metadata import PackageNotFoundError, version
        try:
            return version("agripam")
        except PackageNotFoundError:
            pass
    except ImportError:  # pragma: no cover - Python without importlib.metadata
        pass
    from . import __version__
    return __version__


def declared_seed(root: Path) -> int:
    """The seed declared in config/project.yaml, or the module default."""
    config = Path(root) / "config" / "project.yaml"
    try:
        match = _SEED_LINE.search(config.read_text())
    except OSError:
        return RANDOM_SEED
    return int(match.group(1)) if match else RANDOM_SEED


def git_commit(root: Path) -> str | None:
    """The checked-out commit, read from git's own files; None outside a checkout."""
    # Resolve first: Path(".").parent is Path("."), so a relative root would end
    # the walk below before it started.
    root = Path(root).resolve()
    for _ in range(6):  # the project may sit inside a larger repository
        git_path = root / ".git"
        if git_path.exists():
            break
        if root.parent == root:
            return None
        root = root.parent
    else:
        return None
    try:
        if git_path.is_file():  # a worktree points at the real git directory
            pointer = git_path.read_text().strip()
            if not pointer.startswith("gitdir:"):
                return None
            git_path = Path(pointer.split(":", 1)[1].strip())
        head = (git_path / "HEAD").read_text().strip()
        if not head.startswith("ref:"):
            return head or None
        ref = head.split(":", 1)[1].strip()
        direct = git_path / ref
        if direct.exists():
            return direct.read_text().strip() or None
        packed = git_path / "packed-refs"
        if packed.exists():
            for line in packed.read_text().splitlines():
                if line.endswith(" " + ref):
                    return line.split(" ", 1)[0]
    except OSError:
        return None
    return None


def run_provenance(root: Path) -> dict:
    """The fields that let someone reproduce, or at least identify, this run."""
    commit = git_commit(root)
    return {
        "agripam_version": package_version(),
        "git_commit": commit or "not a git checkout",
        "random_seed": declared_seed(root),
    }
