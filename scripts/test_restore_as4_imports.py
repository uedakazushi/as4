#!/usr/bin/env python3
"""Offline checks for preserving historical source bytes after editorial edits."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import restore_as4_imports as restoration
from assets import AssetError


@unittest.skipUnless(shutil.which("git"), "Git is required for the isolated object fixture")
class HistoricalSourceRestore(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="as4-source-restore-test-")
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.root = self.directory / "repository"
        subprocess.run(["git", "init", "--quiet", str(self.root)], check=True)
        self.original = b"Original mathematical source.\n"
        self.edited = b"Editorially updated current source.\n"
        self.blob = subprocess.run(
            ["git", "-C", str(self.root), "hash-object", "-w", "--stdin"],
            input=self.original, check=True, stdout=subprocess.PIPE,
        ).stdout.decode().strip()
        self.path = "research/proofs/EXAMPLE.tex"
        self.current = self.root / self.path
        self.current.parent.mkdir(parents=True)
        self.current.write_bytes(self.edited)
        self.expected = len(self.original), hashlib.sha256(self.original).hexdigest()
        self.record = {
            "commit": "1" * 40, "path": self.path, "blob": self.blob,
            "sha256": self.expected[1], "observed_sha256": self.expected[1],
            "location": "same-blob-in-current-main", "size": self.expected[0],
        }
        self.references = self.root / "references.json"
        self.references.write_text(json.dumps({"records": [self.record]}))

    def test_edited_source_restores_fixed_blob_without_assets(self):
        output = self.directory / "restored"
        with patch.object(restoration, "ROOT", self.root), \
                patch.object(restoration, "REFERENCES", self.references), \
                patch.object(restoration, "fetch", side_effect=AssertionError("unexpected asset fetch")):
            self.assertEqual(restoration.restore(output, [], None), 1)
        self.assertEqual((output / self.record["commit"] / self.path).read_bytes(), self.original)
        self.assertEqual(self.current.read_bytes(), self.edited)
        refs = subprocess.run(["git", "-C", str(self.root), "for-each-ref"],
                              check=True, stdout=subprocess.PIPE).stdout
        self.assertEqual(refs, b"")

    def test_matching_worktree_needs_no_git_or_assets(self):
        self.current.write_bytes(self.original)
        output = self.directory / "restored"
        with patch.object(restoration, "ROOT", self.root), \
                patch.object(restoration, "REFERENCES", self.references), \
                patch.object(restoration, "restore_local_git_blob", side_effect=AssertionError("unexpected Git read")), \
                patch.object(restoration, "fetch", side_effect=AssertionError("unexpected asset fetch")):
            self.assertEqual(restoration.restore(output, [], None), 1)
        self.assertEqual((output / self.record["commit"] / self.path).read_bytes(), self.original)

    def test_fixed_digest_mismatch_is_rejected(self):
        destination = self.directory / "bad-digest"
        with patch.object(restoration, "ROOT", self.root):
            with self.assertRaises(AssetError):
                restoration.restore_local_git_blob(self.blob, destination, (self.expected[0], "0" * 64))

    def test_absent_blob_leaves_asset_fallback_available(self):
        destination = self.directory / "absent"
        with patch.object(restoration, "ROOT", self.root):
            self.assertFalse(restoration.restore_local_git_blob("0" * 40, destination, self.expected))
        self.assertFalse(destination.exists())


if __name__ == "__main__":
    unittest.main()
