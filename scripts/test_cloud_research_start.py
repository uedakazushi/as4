#!/usr/bin/env python3
"""Offline Cloud entry integration tests with actual policy/asset/tangent code.

The fixture does not certify the installed Python/native/TeX environment.
"""
from contextlib import redirect_stdout
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from cloud_codex_check import BlockedInput, Checks
from cloud_research_start import entry


ROOT = Path(__file__).resolve().parents[1]


class CloudEntryTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="as4-cloud-entry-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name).resolve() / "as4"
        self.data = self.root.parent / "as4-data"
        for folder in ("scripts", "code", "research", "prompts"):
            (self.root / folder).mkdir(parents=True, exist_ok=True)
        for name in ("check_project.py", "research_progress.py", "check_classification_priority.py",
                     "test_classification_priority.py", "assets.py"):
            shutil.copy2(ROOT / "scripts" / name, self.root / "scripts" / name)
        profiles = self.root / "assets/profiles"
        profiles.mkdir(parents=True)
        for name in ("core.json", "tangent-open.json"):
            shutil.copy2(ROOT / "assets/profiles" / name, profiles / name)
        lock = json.loads((ROOT / "assets/lock.json").read_text())
        lock["assets"] = {}
        (self.root / "assets/lock.json").write_text(json.dumps(lock))
        for name in ("verify_semisimple_direct345_tangent_filtration_obstruction.py",
                     "probe_semisimple_direct345_tangent_hilbert.py"):
            shutil.copy2(ROOT / "code" / name, self.root / "code" / name)
        for name in ("run_all.py", "verify_qv.py", "verify_boundary.py", "verify_spectral.py", "should_not_run.py"):
            (self.root / "code" / name).write_text("raise SystemExit('full/task gate must not run during startup')\n")
        for name in ("research/plan_ja.tex", "AGENTS.md", "research/HANDOFF.md", "prompts/current.md", "requirements.txt"):
            (self.root / name).write_text("fixture\n")
        self.state = {
            "schema_version": 1, "project_id": "as4-classification",
            "primary_goal": "complete_classification", "project_status": "active",
            "priority_policy": {"mode": "classification_first"},
            "next_task_id": "DYNAMIC-TASK", "task_order": ["DYNAMIC-TASK"],
            "tasks": [{"id": "DYNAMIC-TASK", "title": "The current fixture proposition",
                       "status": "ready", "role": "classification", "depends_on": [],
                       "prompt": "prompts/current.md", "alternative_task_ids": [],
                       "validation_commands": [["python3", "code/should_not_run.py", str(i)] for i in range(762)]}],
        }
        (self.root / "research/STATE.json").write_text(json.dumps(self.state))
        self.data.mkdir()
        (self.data / "catalog.json").write_text(json.dumps({
            "schema_version": 1, "repository": "uedakazushi/as4-data", "assets": {}}))
        self.environment = patch.dict(os.environ, {"AS4_DATA_ROOT": str(self.data)})
        self.environment.start()
        self.addCleanup(self.environment.stop)

    def checks(self):
        return Checks(self.root, self.state, SimpleNamespace(
            mode="tangent", task_id=None, timeout=15, data_root=self.data))

    def contracts(self):
        return subprocess.run([sys.executable, str(self.root / "scripts/check_project.py")],
                              cwd=self.root, capture_output=True, text=True, timeout=10)

    def declare_missing_input(self):
        path = "research_inputs/not_materialized.json"
        asset = {"release_id": 1, "asset_id": 2, "name": "fixture.json", "size": 123,
                 "sha256": "a" * 64, "format": "file",
                 "members": [{"path": path, "size": 123, "sha256": "a" * 64}]}
        lock_path = self.root / "assets/lock.json"
        lock = json.loads(lock_path.read_text())
        lock["assets"]["missing-required-input"] = asset
        lock_path.write_text(json.dumps(lock))
        profile_path = self.root / "assets/profiles/tangent-open.json"
        profile = json.loads(profile_path.read_text())
        profile["assets"] = ["missing-required-input"]
        profile_path.write_text(json.dumps(profile))
        return path

    def test_contracts_reject_invalid_lock(self):
        path = self.root / "assets/lock.json"
        lock = json.loads(path.read_text())
        lock["schema_version"] = 999
        path.write_text(json.dumps(lock))
        result = self.contracts()
        self.assertEqual(result.returncode, 1)
        self.assertIn("FAIL: Invalid asset metadata", result.stderr)

    def test_contracts_check_profiles_outside_startup_selection(self):
        (self.root / "assets/profiles/unselected.json").write_text(json.dumps({
            "schema_version": 1, "description": "fixture", "assets": ["unregistered"], "commands": []}))
        result = self.contracts()
        self.assertEqual(result.returncode, 1)
        self.assertIn("FAIL: Invalid asset metadata", result.stderr)

    def test_contracts_allow_declared_but_absent_external_payloads(self):
        path = self.declare_missing_input()
        shutil.rmtree(self.data)
        self.assertFalse((self.root / path).exists())
        result = self.contracts()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("PASS: project contracts", result.stdout)
        self.assertFalse((self.root / path).exists())

    def test_contracts_preserve_fixtures_without_asset_metadata(self):
        shutil.rmtree(self.root / "assets")
        (self.root / "scripts/assets.py").unlink()
        result = self.contracts()
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_dynamic_entry_recognizes_data_without_claiming_auth_or_verification(self):
        before = (self.root / "research/STATE.json").read_bytes()
        result = entry(self.root, self.state)
        self.assertEqual(result["status"], "READY_FOR_CORE_RESEARCH")
        self.assertEqual(result["context"]["task"]["id"], "DYNAMIC-TASK")
        self.assertEqual(result["context"]["registered_validation_count"], 762)
        self.assertEqual(result["read_first"][-1], "prompts/current.md")
        self.assertEqual(result["asset_readiness"]["catalog"]["status"], "recognized")
        for key in ("release_read_verified", "release_write_verified",
                    "mathematical_verification_run", "full_task_gate_satisfied"):
            self.assertFalse(result[key])
        self.assertEqual(before, (self.root / "research/STATE.json").read_bytes())

    def test_explicit_data_root_takes_priority_over_environment(self):
        with patch.dict(os.environ, {"AS4_DATA_ROOT": str(self.root / "missing")}):
            result = entry(self.root, self.state, self.data)
        self.assertEqual(result["asset_readiness"]["catalog"]["status"], "recognized")

    def test_sibling_discovery_and_missing_catalog_do_not_invent_transport_success(self):
        with patch.dict(os.environ):
            os.environ.pop("AS4_DATA_ROOT", None)
            self.assertEqual(entry(self.root, self.state)["asset_readiness"]["catalog"]["status"], "recognized")
            (self.data / "catalog.json").unlink()
            result = entry(self.root, self.state)
        self.assertEqual(result["status"], "READY_FOR_CORE_RESEARCH")
        self.assertEqual(result["asset_readiness"]["catalog"]["status"], "missing")
        self.assertFalse(result["release_read_verified"])

    def test_invalid_catalog_is_blocked(self):
        (self.data / "catalog.json").write_text('{"repository":"wrong"}')
        self.assertEqual(entry(self.root, self.state)["status"], "BLOCKED_INPUT")

    def test_actual_tangent_checks_do_not_execute_registered_full_gate(self):
        checks = self.checks()
        before = (self.root / "research/STATE.json").read_bytes()
        # Dependency installation is separately tested by the actual setup,
        # not simulated as successful by this fixture's result.
        with patch.object(checks, "python_dependencies"), redirect_stdout(io.StringIO()):
            checks.tangent()
        labels = [item["label"] for item in checks.report["commands"]]
        self.assertEqual(labels[-2:], ["tangent_filtration_obstruction", "tangent_hilbert_point"])
        self.assertNotIn("task_validation_1", labels)
        self.assertTrue(all(item["status"] == "passed" for item in checks.report["commands"]))
        self.assertEqual(checks.report["readiness"]["tangent"], "ready")
        for name in ("native", "publication", "release_transport"):
            self.assertEqual(checks.report["readiness"][name], "not_checked")
        self.assertFalse(checks.report["mathematical_completeness_certified"])
        self.assertEqual(before, (self.root / "research/STATE.json").read_bytes())

    def test_missing_profile_input_stops_before_mathematical_checks(self):
        self.declare_missing_input()
        checks = self.checks()
        with patch.object(checks, "python_dependencies"), redirect_stdout(io.StringIO()):
            with self.assertRaises(BlockedInput):
                checks.tangent()
        labels = [item["label"] for item in checks.report["commands"]]
        self.assertNotIn("tangent_filtration_obstruction", labels)
        self.assertEqual(checks.report["readiness"]["tangent"], "not_checked")


if __name__ == "__main__":
    unittest.main(verbosity=2)
