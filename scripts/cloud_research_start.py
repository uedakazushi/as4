#!/usr/bin/env python3
"""Display the current research entry and local data readiness; never start an agent.

No mathematical verifier, download, Git mutation or state update is performed.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys

from cloud_codex_check import CheckFailed, find_root
from research_context import current_context, selected_task


def entry(root, state, data_root=None):
    task = selected_task(state)
    context = current_context(root, state, task)
    for name in ("research/plan_ja.tex", "AGENTS.md", "research/HANDOFF.md", task.get("prompt")):
        if not isinstance(name, str):
            raise CheckFailed("The current task needs a prompt path.")
        path = (root / name).resolve()
        if not path.is_relative_to(root) or not path.is_file():
            raise CheckFailed(f"Missing or external research entry: {name}")
    command = [sys.executable, str(root / "scripts/assets.py"), "check",
               "--profile", "core", "--json"]
    if data_root is not None:
        command.extend(["--data-root", str(data_root)])
    process = subprocess.run(command, cwd=root, capture_output=True, text=True, timeout=30)
    try:
        assets = json.loads(process.stdout)
    except json.JSONDecodeError as error:
        raise CheckFailed("The local asset checker did not return JSON; run scripts/assets.py check --profile core --json.") from error
    if not isinstance(assets, dict) or process.returncode not in (0, 20):
        raise CheckFailed("The local asset checker failed; its readiness is not established.")
    ready = process.returncode == 0 and assets.get("status") == "READY"
    return {
        "schema": "as4-cloud-research-entry-v1",
        "status": "READY_FOR_CORE_RESEARCH" if ready else "BLOCKED_INPUT",
        "root": str(root),
        "context": context,
        "read_first": ["research/plan_ja.tex", "AGENTS.md", "research/HANDOFF.md", task["prompt"]],
        "asset_readiness": assets,
        "release_read_verified": False,
        "release_write_verified": False,
        "mathematical_verification_run": False,
        "full_task_gate_satisfied": False,
        "research_start": "The active agent reads these entries and works on one concrete unresolved proposition; no nested Codex process.",
        "verification": "Select the proposition's required checks and input profile. Preserve all registered validation_commands and existing budgets/stalled gates; a small check does not satisfy the full gate.",
        "saving": "Keep current manuscripts/notes/plan and evidence aligned, save ordinary main commits and push at milestones and about every 15-30 minutes, then update research-hub-okawa. Report each result separately.",
        "instructions": "START_CODEX_ja.txt",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, help="as4 checkout; otherwise AS4_REPO_ROOT or this script's checkout")
    parser.add_argument("--data-root", type=Path, help="as4-data; otherwise AS4_DATA_ROOT or sibling as4-data")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    try:
        root, state = find_root(args.root)
        data_root = args.data_root.expanduser().resolve() if args.data_root is not None else None
        result = entry(root, state, data_root)
    except (CheckFailed, OSError, ValueError, TypeError, subprocess.SubprocessError) as error:
        if args.json:
            print(json.dumps({"status": "BLOCKED_INPUT", "error": str(error)}, ensure_ascii=False))
        else:
            print("BLOCKED_INPUT: " + str(error), file=sys.stderr)
        return 20
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        context = result["context"]
        catalog = result["asset_readiness"].get("catalog", {})
        print(result["status"])
        print("as4: " + result["root"])
        print("as4-data catalog: " + str(catalog.get("status", "unknown")))
        if catalog.get("path"):
            print("catalog: " + str(catalog["path"]))
        print("Current task: " + context["task"]["id"] + " — " + context["task"].get("title", ""))
        print("Read in order: " + " → ".join(result["read_first"]))
        print("Registered task checks: " + str(context["registered_validation_count"]) + " (not executed)")
        print("Read START_CODEX_ja.txt and continue the actual mathematical task in this agent.")
        print("No mathematical check, download, Release authentication test, commit, push or hub update was performed.")
        if catalog.get("status") != "recognized":
            print("The data catalog is not confirmed. Core/local inputs may still be usable; missing required assets must block the affected check.")
    return 0 if result["status"] == "READY_FOR_CORE_RESEARCH" else 20


if __name__ == "__main__":
    raise SystemExit(main())
