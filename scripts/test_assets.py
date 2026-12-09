#!/usr/bin/env python3
"""Offline fixtures for selected assets, immutable pins and safe restoration."""
from contextlib import redirect_stdout
import copy
import hashlib
import io
import json
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import Mock, patch
from urllib import request

import assets


def sha(data):
    return hashlib.sha256(data).hexdigest()


def member(path, data):
    return {"path": path, "size": len(data), "sha256": sha(data)}


def archive_bytes(entries):
    output = io.BytesIO()
    with tarfile.open(fileobj=output, mode="w") as archive:
        for name, content, kind in entries:
            entry = tarfile.TarInfo(name)
            entry.type = kind
            entry.size = len(content) if kind == tarfile.REGTYPE else 0
            if kind in {tarfile.SYMTYPE, tarfile.LNKTYPE}:
                entry.linkname = "../../outside"
            archive.addfile(entry, io.BytesIO(content) if entry.isfile() else None)
    return output.getvalue()


class AssetsTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.base = Path(self.temporary.name)
        self.root = self.base / "as4"
        self.data_root = self.base / "as4-data"
        self.cache = self.base / "cache"
        self.lock = {"schema_version": 1, "data_repository": "uedakazushi/as4-data",
                     "catalog_path": "catalog.json", "assets": {}}
        self.catalog = {"schema_version": 1, "repository": "uedakazushi/as4-data", "assets": {}}
        self.profile = {"schema_version": 1, "description": "fixture", "assets": [], "commands": []}
        self.save()

    def tearDown(self):
        self.temporary.cleanup()

    def write_json(self, path, value):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(value) + "\n", encoding="utf-8")

    def save(self):
        self.write_json(self.root / "assets/lock.json", self.lock)
        self.write_json(self.root / "assets/profiles/core.json", self.profile)
        self.write_json(self.data_root / "catalog.json", self.catalog)

    def add(self, key, data, members=None):
        asset = {"release_id": 10, "asset_id": len(self.lock["assets"]) + 100,
                 "name": key, "size": len(data), "sha256": sha(data),
                 "format": "tar" if members is not None else "file",
                 "members": members or [member("certificates/" + key + ".gz", data)]}
        self.lock["assets"][key] = asset
        self.catalog["assets"][key] = copy.deepcopy(asset)
        self.profile["assets"].append(key)
        self.save()
        return asset

    def test_zero_data_profile_needs_no_catalog_or_authentication(self):
        (self.data_root / "catalog.json").unlink()
        with patch.object(assets, "download", side_effect=AssertionError("no network")):
            checked, _ = assets.inspect(self.root, "core")
            self.assertEqual(checked["status"], "READY")
            self.assertEqual(checked["catalog"]["status"], "missing")
            self.assertFalse(checked["transport_verified"])
            self.assertEqual(assets.fetch(self.root, "core", cache_root=self.cache)["status"], "READY")
        self.save()
        self.assertEqual(assets.inspect(self.root, "core")[0]["catalog"]["status"], "recognized")
        output = io.StringIO()
        with patch.object(assets, "__file__", str(self.root / "scripts/assets.py")), redirect_stdout(output):
            self.assertEqual(assets.main(["check", "--profile", "not-registered", "--json"]), 20)
        self.assertEqual(json.loads(output.getvalue())["status"], "BLOCKED_INPUT")

    def test_only_selected_asset_is_fetched_and_cache_is_not_shared_with_output(self):
        chosen = self.add("chosen", b"original compressed bytes")
        self.add("unselected", b"do not fetch")
        self.profile["assets"] = ["chosen"]
        self.save()

        def download(repository, asset, target):
            self.assertEqual(asset, chosen)
            target.write_bytes(b"original compressed bytes")

        with patch.object(assets, "download", side_effect=download) as transfer:
            checked = assets.fetch(self.root, "core", cache_root=self.cache)
        self.assertEqual(transfer.call_count, 1)
        self.assertEqual(checked["downloaded_assets"], ["chosen"])
        self.assertEqual(checked["status"], "READY")
        output = self.root / chosen["members"][0]["path"]
        cached = self.cache / "as4/sha256" / chosen["sha256"]
        self.assertNotEqual(output.stat().st_ino, cached.stat().st_ino)
        self.assertFalse((self.root / "certificates/unselected.gz").exists())
        output.unlink()
        (self.data_root / "catalog.json").unlink()
        with patch.object(assets, "download", side_effect=AssertionError("offline")):
            self.assertEqual(assets.fetch(self.root, "core", cache_root=self.cache)["status"], "READY")
        output.write_bytes(b"changed working certificate")
        self.assertEqual(cached.read_bytes(), b"original compressed bytes")
        self.assertEqual(assets.inspect(self.root, "core")[0]["status"], "BLOCKED_INPUT")
        with self.assertRaises(assets.AssetError), patch.object(assets, "download") as transfer:
            assets.fetch(self.root, "core", cache_root=self.cache)
        transfer.assert_not_called()
        self.assertEqual(output.read_bytes(), b"changed working certificate")

    def test_split_archive_restores_exact_original_parts_and_detects_loss(self):
        parts = [("research_inputs/input.gz.part000", b"part zero"),
                 ("research_inputs/input.gz.part001", b"part one")]
        data = archive_bytes([(p, value, tarfile.REGTYPE) for p, value in parts])
        asset = self.add("split", data, [member(p, value) for p, value in parts])
        manifest = self.root / "research_inputs/input.gz.parts.json"
        manifest.parent.mkdir(parents=True)
        manifest.write_bytes(b"original split contract\n")
        blob = self.base / "archive.tar"
        blob.write_bytes(data)
        assets.restore(self.root, asset, blob)
        self.assertEqual(assets.inspect(self.root, "core")[0]["status"], "READY")
        self.assertEqual(manifest.read_bytes(), b"original split contract\n")
        self.assertFalse((self.root / "research_inputs/input.gz").exists())
        (self.root / parts[1][0]).unlink()
        checked, _ = assets.inspect(self.root, "core")
        self.assertEqual(checked["status"], "BLOCKED_INPUT")
        self.assertIn("missing: " + parts[1][0], checked["problems"])

    def test_path_selection_uses_lock_and_expands_split_manifest(self):
        logical = "research_inputs/input.gz"
        parts = [(logical + ".part000", b"first"), (logical + ".part001", b"second")]
        for key, (path, data) in zip(("first", "second"), parts):
            self.add(key, data)
            self.lock["assets"][key]["members"] = [member(path, data)]
            self.catalog["assets"][key] = self.lock["assets"][key]
        self.add("unrelated", b"extra")
        self.save()
        manifest = {"logical_filename": "input.gz", "chunks": [
            {"filename": Path(path).name, "bytes": len(data), "sha256": sha(data)}
            for path, data in parts
        ]}
        manifest_path = self.root / (logical + ".parts.json")
        self.write_json(manifest_path, manifest)
        result, _ = assets.inspect(self.root, "paths", verify=False, paths=[logical, parts[0][0]])
        self.assertEqual([item["id"] for item in result["inputs"]], ["first", "second"])
        manifest["chunks"][1]["sha256"] = sha(b"other")
        self.write_json(manifest_path, manifest)
        with self.assertRaisesRegex(assets.AssetError, "split manifest differs"):
            assets.inspect(self.root, "paths", paths=[logical])
        with self.assertRaisesRegex(assets.AssetError, "unregistered input path"):
            assets.inspect(self.root, "paths", paths=["certificates/unknown.gz"])

    def test_corrupt_download_and_cache_are_rejected_without_installation(self):
        asset = self.add("proof", b"right")
        opener = Mock()
        opener.open.return_value = io.BytesIO(b"wrong")
        with patch.object(assets, "github_token", return_value=None), \
             patch.object(assets.request, "build_opener", return_value=opener), \
             self.assertRaises(assets.AssetError):
            assets.fetch(self.root, "core", cache_root=self.cache)
        self.assertFalse((self.root / asset["members"][0]["path"]).exists())
        cached = self.cache / "as4/sha256" / asset["sha256"]
        self.assertFalse(cached.exists())
        cached.write_bytes(b"wrong")
        with self.assertRaises(assets.AssetError), patch.object(assets, "download") as transfer:
            assets.fetch(self.root, "core", cache_root=self.cache)
        transfer.assert_not_called()

    def test_unsafe_extra_duplicate_and_missing_archive_members_are_rejected(self):
        good_path = "certificates/proof.gz"
        good = (good_path, b"good", tarfile.REGTYPE)
        variants = [
            [good, ("../outside", b"bad", tarfile.REGTYPE)],
            [good, ("/outside", b"bad", tarfile.REGTYPE)],
            [(good_path, b"", tarfile.SYMTYPE)],
            [(good_path, b"", tarfile.LNKTYPE)],
            [good, ("certificates/extra.gz", b"bad", tarfile.REGTYPE)],
            [good, good],
            [],
        ]
        for entries in variants:
            with self.subTest(entries=entries):
                data = archive_bytes(entries)
                asset = self.add("bad", data, [member(good_path, b"good")])
                blob = self.base / "bad.tar"
                blob.write_bytes(data)
                with self.assertRaises(assets.AssetError):
                    assets.restore(self.root, asset, blob)
                self.assertFalse((self.root / good_path).exists())
        self.assertFalse((self.base / "outside").exists())

    def test_symlinks_and_traversal_in_metadata_cannot_escape_the_repository(self):
        asset = self.add("proof", b"data")
        outside = self.base / "outside"
        outside.mkdir()
        (self.root / "certificates").symlink_to(outside, target_is_directory=True)
        with self.assertRaises(assets.AssetError):
            assets.inspect(self.root, "core")
        self.assertEqual(list(outside.iterdir()), [])
        for path in ("certificates/../outside", "certificates//proof", "certificates/./proof",
                     "/certificates/proof", "certificates\\proof", "code/replaced.py"):
            invalid = copy.deepcopy(asset)
            invalid["members"][0]["path"] = path
            with self.subTest(path=path), self.assertRaises(assets.AssetError):
                assets.validate_asset(invalid)

    def test_pin_is_explicit_and_immutable_but_new_versions_can_be_selected(self):
        first = self.add("proof-v1", b"first")
        self.lock["assets"] = {}
        self.profile["assets"] = []
        self.save()
        assets.pin(self.root, ["proof-v1"])
        self.assertEqual(assets.load_lock(self.root)["assets"]["proof-v1"], first)
        path = self.root / "assets/lock.json"
        before = path.stat().st_mtime_ns
        assets.pin(self.root, ["proof-v1"])
        self.assertEqual(path.stat().st_mtime_ns, before)
        self.catalog["assets"]["proof-v1"]["asset_id"] += 1
        self.write_json(self.data_root / "catalog.json", self.catalog)
        with self.assertRaises(assets.AssetError):
            assets.pin(self.root, ["proof-v1"])
        self.catalog["assets"]["proof-v1"] = first
        second = copy.deepcopy(first)
        second["asset_id"] += 1
        second["sha256"] = sha(b"other")
        second["members"][0]["sha256"] = sha(b"other")
        self.catalog["assets"]["proof-v2"] = second
        self.write_json(self.data_root / "catalog.json", self.catalog)
        assets.pin(self.root, ["proof-v2"])
        self.profile["assets"] = ["proof-v2"]
        self.write_json(self.root / "assets/profiles/core.json", self.profile)
        self.assertEqual(assets.inspect(self.root, "core")[0]["status"], "BLOCKED_INPUT")
        self.profile["assets"].append("proof-v1")
        self.write_json(self.root / "assets/profiles/core.json", self.profile)
        with self.assertRaises(assets.AssetError):
            assets.inspect(self.root, "core")

    def test_redirect_credentials_are_host_bound_and_unknown_hosts_are_blocked(self):
        original = request.Request("https://api.github.com/repos/example/data/releases/assets/1",
                                   headers={"Authorization": "Bearer fixture", "Cookie": "fixture=1"})
        handler = assets.SafeRedirect()
        redirected = handler.redirect_request(original, None, 302, "found", {},
                                               "https://release-assets.githubusercontent.com/payload?fixture=1")
        self.assertFalse(any(k.lower() in {"authorization", "cookie"} for k in redirected.headers))
        for target in ("http://release-assets.githubusercontent.com/payload", "https://example.invalid/payload",
                       "https://fixture@api.github.com/payload", "https://api.github.com:invalid/payload"):
            with self.subTest(target=target), self.assertRaises(assets.AssetError):
                handler.redirect_request(original, None, 302, "found", {}, target)


if __name__ == "__main__":
    unittest.main()
