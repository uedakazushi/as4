#!/usr/bin/env python3
"""Restore the exact AS4 source files cited by nc-cubic-classification."""
import argparse
import json
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import tempfile

from assets import AssetError, digest_file, fetch


ROOT = Path(__file__).resolve().parents[1]
REFERENCES = ROOT / "assets/migration/nc-cubic-source-references.json"
GIT_ID = re.compile(r"[0-9a-f]{40}")


def relative_path(value):
    path = PurePosixPath(value)
    if path.is_absolute() or str(path) != value or not path.parts or any(
            part in {".", "..", ".git"} for part in path.parts):
        raise AssetError(f"invalid historical path: {value}")
    return path


def restore_local_git_blob(blob, destination, expected):
    """Recover the cited bytes after the current working source was edited.

    The inventory already fixes the blob OID, size and SHA-256. A normal clone
    retains the old source blob through its published ancestor commits. Reading
    that object does not change refs, the index, the worktree or the citation pin.
    Missing objects leave the existing pinned-asset fallback in place.
    """
    try:
        result = subprocess.run(
            ["git", "-C", str(ROOT), "cat-file", "blob", blob],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
            timeout=30, check=False,
        )
    except (OSError, subprocess.TimeoutExpired):
        return False
    if result.returncode:
        return False
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_bytes(result.stdout)
    if digest_file(destination) != expected:
        raise AssetError(f"historical Git blob differs from its fixed digest: {blob}")
    return True


def restore(output, commits, data_root):
    if output.exists() or output.is_symlink():
        raise AssetError(f"output must be a new directory: {output}")
    records = json.loads(REFERENCES.read_text(encoding="utf-8"))["records"]
    unknown = set(commits).difference(record["commit"] for record in records)
    if unknown:
        raise AssetError(f"unregistered commits: {', '.join(sorted(unknown))}")
    selected = [record for record in records if not commits or record["commit"] in commits]
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".as4-imports-") as directory:
        scratch = Path(directory)
        staged = scratch / "restored"
        staged.mkdir()
        transfers = set()
        inputs = []
        for record in selected:
            commit, blob = record["commit"], record["blob"]
            if not GIT_ID.fullmatch(commit) or not GIT_ID.fullmatch(blob):
                raise AssetError("invalid historical Git object ID")
            path = relative_path(record["path"])
            expected = record["size"], record["observed_sha256"]
            if record["sha256"] not in ("", None, expected[1]):
                raise AssetError(f"recorded and observed SHA-256 differ: {commit}/{path}")
            if record["location"] == "historical-blob":
                member = f"research_inputs/legacy_as4_imports/by-blob/{blob}"
                transfers.add(member)
                source = scratch / member
            elif record["location"] == "same-blob-in-current-main":
                source = ROOT / path
                if not source.is_file() or digest_file(source) != expected:
                    source = scratch / "git-blobs" / blob
                    if not restore_local_git_blob(blob, source, expected):
                        transfers.add(path.as_posix())
                        source = scratch / path
            else:
                raise AssetError(f"unknown historical source location: {commit}/{path}")
            inputs.append((source, staged / commit / path, expected))
        if transfers:
            (scratch / "assets").mkdir()
            shutil.copyfile(ROOT / "assets/lock.json", scratch / "assets/lock.json")
            result = fetch(scratch, "historical AS4 inputs", data_root=data_root, paths=sorted(transfers))
            if result["status"] != "READY":
                raise AssetError("incomplete historical input restoration")
        for source, destination, expected in inputs:
            if digest_file(source) != expected:
                raise AssetError(f"historical input differs from its source: {destination.relative_to(staged)}")
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, destination)
        staged.rename(output)
    return len(selected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="new directory for SHA/path outputs")
    parser.add_argument("--commit", action="append", default=[], help="historical SHA to select; default is all six")
    parser.add_argument("--data-root", type=Path, help="optional as4-data catalog checkout")
    args = parser.parse_args()
    try:
        count = restore(args.output.absolute(), args.commit, args.data_root)
    except (AssetError, OSError) as error:
        print(f"BLOCKED_INPUT: {error}")
        return 20
    print(f"PASS: restored and verified {count} historical AS4 files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
