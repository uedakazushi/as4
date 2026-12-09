#!/usr/bin/env python3
"""Diagnose/apply the one observed stale parent-certificate hash in AS4.

Default: verify and report without changing the saved certificate.
--apply: change exactly the independently identified 64-byte hash reference.
Both verifiers run first. Every other JSON value must match exactly. The full
original child and actual parent byte hashes must match the reviewed versions.
This is not a general certificate-regeneration or accept-current-output tool.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import signal
import sys
import tempfile


_helper_path = Path(__file__).resolve().with_name("cloud_codex_check.py")
_spec = importlib.util.spec_from_file_location("as4_cloud_checks", _helper_path)
if _spec is None or _spec.loader is None:
    raise SystemExit("The companion cloud_codex_check.py is required.")
checker = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(checker)

OLD_PARENT = "828525efde91b1576f3e0912880d2296befab9a248b3216bccccea6f09e2011f"
NEW_PARENT = "82fe938aea2fc2ce9f5a9fd14355d6d6fe95160f06d69723f52fb04676a1ea28"
OLD_CHILD = "dc94a19691f5506150c305219b734c4329741f9fc71611ebd6bcfcd03f7329e6"
NEW_CHILD = "2ae1dbd7c012424d900064c4ee68a08f8a74eb9f031874aa01143f813e79daab"


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def reconcile(checks, apply):
    root = checks.root
    parent_path = root / "certificates/finite_cubic_descent.json"
    child_path = root / "certificates/first_I_double_root_rank_zero.json"
    if any(not p.resolve().is_relative_to(root) or p.is_symlink()
           for p in (parent_path, child_path)):
        raise checker.CheckFailed("Certificate paths must be ordinary files inside the checkout.")
    parent_before = parent_path.read_bytes()
    child_before = child_path.read_bytes()
    if sha256(parent_before) != NEW_PARENT:
        raise checker.CheckFailed("Parent has changed since the reviewed baseline; investigate without applying this repair.")
    child_hash = sha256(child_before)
    if child_hash not in (OLD_CHILD, NEW_CHILD):
        raise checker.CheckFailed("Child has changed since the reviewed baseline; this repair will not overwrite it.")
    checks.report["repair"] = {
        "json_path": "inputs.parent_certificate.sha256",
        "parent_actual_sha256": NEW_PARENT, "child_before_sha256": child_hash,
        "apply_requested": apply, "applied": False,
    }
    checks.run("verify_parent", [sys.executable, "code/verify_finite_cubic_descent.py"])
    # --write-certificate is used ONLY for a new candidate in ignored build/.
    # The saved expected certificate is not regenerated or replaced wholesale.
    candidate = checks.directory / "rank_zero_recomputed.json"
    checks.run("recompute_child_to_temporary_file", [
        sys.executable, "code/verify_first_I_double_root_rank_zero.py",
        "--certificate", candidate, "--write-certificate",
    ])
    saved = json.loads(child_before)
    computed = json.loads(candidate.read_text(encoding="utf-8"))
    old_link = saved["inputs"]["parent_certificate"]["sha256"]
    if old_link != (OLD_PARENT if child_hash == OLD_CHILD else NEW_PARENT):
        raise checker.CheckFailed("Unexpected parent-link value.")
    saved["inputs"]["parent_certificate"]["sha256"] = NEW_PARENT
    if saved != computed:
        raise checker.CheckFailed("There are differences beyond the input hash; no repair is permitted.")
    if parent_path.read_bytes() != parent_before or child_path.read_bytes() != child_before:
        raise checker.CheckFailed("Inputs changed during verification; rerun after reconciling concurrent work.")
    if child_hash == NEW_CHILD:
        checks.run("verify_saved_child", [sys.executable, "code/verify_first_I_double_root_rank_zero.py"])
        checks.note("ALREADY UPDATED: parent and saved child both verify; no certificate was changed.")
        return
    if child_before.count(OLD_PARENT.encode("ascii")) != 1:
        raise checker.CheckFailed("The stale hash does not occur exactly once.")
    patched = child_before.replace(OLD_PARENT.encode("ascii"), NEW_PARENT.encode("ascii"), 1)
    if sha256(patched) != NEW_CHILD:
        raise checker.CheckFailed("The proposed byte change is not the reviewed one-line repair.")
    checks.report["repair"]["child_after_sha256"] = NEW_CHILD
    checks.note("IDENTIFIED: only inputs.parent_certificate.sha256 differs; all other result values agree.")
    if not apply:
        checks.note("DIAGNOSIS ONLY: the saved certificate still needs repair. Use --apply to make this exact one-line change.")
        return
    temp_name = None
    try:
        with tempfile.NamedTemporaryFile(dir=child_path.parent, prefix=".as4-link-", delete=False) as output:
            temp_name = output.name
            output.write(patched)
            output.flush()
            os.fsync(output.fileno())
        os.chmod(temp_name, child_path.stat().st_mode & 0o777)
        if child_path.read_bytes() != child_before or parent_path.read_bytes() != parent_before:
            raise checker.CheckFailed("Certificate changed before write; no overwrite performed.")
        os.replace(temp_name, child_path)
        temp_name = None
    finally:
        if temp_name is not None:
            Path(temp_name).unlink(missing_ok=True)
    checks.report["repair"]["applied"] = True
    checks.run("verify_saved_child", [sys.executable, "code/verify_first_I_double_root_rank_zero.py"])
    checks.note("REPAIRED: exactly one parent SHA256 reference changed; parent and child checks pass.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--timeout", type=checker.timeout_value, default=300)
    args = parser.parse_args()
    args.mode, args.task_id = "certificate_link", None
    signal.signal(signal.SIGTERM, checker.interrupt_on_signal)
    checks = None
    exit_code = 1
    try:
        root, state = checker.find_root(args.root)
        checks = checker.Checks(root, state, args)
        reconcile(checks, args.apply)
        checks.report["status"] = "passed"
        exit_code = 0
    except KeyboardInterrupt as interruption:
        if checks is not None:
            checks.report["status"] = "interrupted"
            checks.report["interruption_signal"] = getattr(interruption, "signum", signal.SIGINT)
        exit_code = 128 + getattr(interruption, "signum", signal.SIGINT)
        print("INTERRUPTED: inspect the report before resuming.", file=sys.stderr)
    except Exception as error:
        if checks is not None:
            checks.report["status"] = "failed"
            checks.report["failure_reason"] = str(error)
        print("FAIL: " + str(error), file=sys.stderr)
    finally:
        if checks is not None:
            checks.report["finished_at_jst"] = checker.timestamp()
            checks.save()
            print("Report: " + str(checks.directory / "report.json"))
            print(checker.SCOPE)
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())
