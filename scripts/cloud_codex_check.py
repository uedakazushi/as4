#!/usr/bin/env python3
"""Bounded AS4 checks for an already running Cloud Codex agent.

No Codex subprocess, Git mutation, credential change, package installation, or
full historical verification suite is started here. Reports and smoke artifacts
go under the repository's ignored build/cloud-codex directory. Existing task
verifiers retain their own documented output behavior.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timedelta, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time
import uuid


JST = timezone(timedelta(hours=9), "JST")
MODES = ("workflow", "core", "tangent", "doctor", "smoke", "current", "task")
SCOPE = ("Passing these checks does not certify proof completeness, AS regularity "
         "in untested cases, or the complete AS4 classification.")
POLICY_SCRIPTS = {"scripts/check_project.py", "scripts/check_classification_priority.py",
                  "scripts/test_classification_priority.py"}


class CheckFailed(Exception):
    pass


class BlockedInput(CheckFailed):
    """Required inputs are unavailable; no mathematical verdict follows."""


class SignalInterrupted(KeyboardInterrupt):
    def __init__(self, signum):
        self.signum = signum
        super().__init__(f"signal {signum}")


def interrupt_on_signal(signum, _frame):
    raise SignalInterrupted(signum)


def timestamp():
    return datetime.now(JST).isoformat(timespec="seconds")


def timeout_value(value):
    try:
        seconds = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("timeout must be an integer") from exc
    if not 1 <= seconds <= 3600:
        raise argparse.ArgumentTypeError("timeout must be between 1 and 3600 seconds")
    return seconds


def git_read(directory, *arguments):
    if shutil.which("git") is None:
        return None
    process = None
    try:
        process = subprocess.Popen(["git", "-C", str(directory), *arguments],
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                   text=True, start_new_session=(os.name == "posix"))
        output, _ = process.communicate(timeout=10)
    except (OSError, subprocess.TimeoutExpired):
        if process is not None:
            stop_group(process)
        return None
    except KeyboardInterrupt:
        if process is not None:
            stop_group(process)
        raise
    finally:
        if process is not None:
            if process.stdout is not None:
                process.stdout.close()
            if process.stderr is not None:
                process.stderr.close()
    return output.strip() if process.returncode == 0 else None


def load_state(root):
    path = root / "research/STATE.json"
    state = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(state, dict) or state.get("project_id") != "as4-classification":
        raise CheckFailed("Root marker must be STATE.project_id = as4-classification.")
    return state


def find_root(explicit):
    if explicit is None and os.environ.get("AS4_REPO_ROOT"):
        explicit = Path(os.environ["AS4_REPO_ROOT"])
    if explicit is not None:
        root = explicit.expanduser().resolve()
        return root, load_state(root)
    candidates = [Path(__file__).resolve().parents[1], Path.cwd(),
                  Path.cwd() / "as4", Path.cwd().parent / "as4"]
    git_root = git_read(Path.cwd(), "rev-parse", "--show-toplevel")
    if git_root:
        candidates.append(Path(git_root))
    candidates.extend(Path(__file__).resolve().parents)
    for candidate in dict.fromkeys(p.resolve() for p in candidates):
        if (candidate / "research/STATE.json").is_file():
            return candidate, load_state(candidate)
    raise CheckFailed("AS4 root was not found. Pass --root /absolute/path/to/as4.")


def stop_group(process):
    """Terminate the command and its process group, including lingering children."""
    if os.name == "posix":
        try:
            os.killpg(process.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    elif process.poll() is None:
        process.terminate()
    try:
        process.wait(timeout=3)
    except subprocess.TimeoutExpired:
        pass
    if os.name == "posix":
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    elif process.poll() is None:
        process.kill()
    process.wait()


class Checks:
    def __init__(self, root, state, args):
        self.root, self.state, self.args = root, state, args
        base = root / "build/cloud-codex"
        if not base.resolve().is_relative_to(root):
            raise CheckFailed("build/cloud-codex must resolve inside the repository.")
        self.directory = base / (datetime.now(JST).strftime("%Y%m%dT%H%M%S")
                                 + "_" + args.mode + "_" + uuid.uuid4().hex[:8])
        self.directory.mkdir(parents=True, exist_ok=False)
        git_root = git_read(root, "rev-parse", "--show-toplevel")
        commit = (git_read(root, "rev-parse", "HEAD")
                  if git_root and Path(git_root).resolve() == root else None)
        self.report = {
            "schema": "as4-cloud-codex-check-v1", "started_at_jst": timestamp(),
            "mode": args.mode, "root": str(root), "source_commit": commit,
            "state_sha256": hashlib.sha256((root / "research/STATE.json").read_bytes()).hexdigest(),
            "python_executable": sys.executable, "python_version": sys.version.split()[0],
            "per_command_timeout_seconds": args.timeout, "commands": [], "findings": [],
            "status": "running", "scope": SCOPE, "mathematical_completeness_certified": False,
            "readiness": {"core": "not_checked", "tangent": "not_checked",
                          "native": "not_checked", "publication": "not_checked",
                          "release_transport": "not_checked"},
            "asset_profiles": {},
        }
        self.task_id = args.task_id if args.task_id is not None else state.get("next_task_id")
        self.task = next((t for t in (state.get("tasks") or [])
                          if isinstance(t, dict) and t.get("id") == self.task_id), None)
        self.report["selected_task_id"] = self.task_id
        self.report["state_next_task_id"] = state.get("next_task_id")
        self.save()

    def save(self):
        destination = self.directory / "report.json"
        temporary = self.directory / "report.json.tmp"
        temporary.write_text(json.dumps(self.report, ensure_ascii=False, indent=2) + "\n",
                             encoding="utf-8")
        temporary.replace(destination)

    def note(self, message):
        self.report["findings"].append(message)
        print(message, flush=True)

    def run(self, label, command, extra_env=None):
        command = list(map(str, command))
        log = self.directory / (f"{len(self.report['commands']) + 1:02d}_" + label + ".log")
        entry = {"label": label, "argv": command, "cwd": str(self.root),
                 "log": str(log.relative_to(self.root)), "started_at_jst": timestamp(),
                 "status": "running", "exit_code": None, "timed_out": False}
        self.report["commands"].append(entry)
        self.save()
        print("RUN: " + label + " " + json.dumps(command, ensure_ascii=False), flush=True)
        started = time.monotonic()
        process = None
        interrupted = False
        environment = None
        if extra_env:
            environment = os.environ.copy()
            environment.update(extra_env)
        try:
            with log.open("w", encoding="utf-8") as output:
                process = subprocess.Popen(command, cwd=self.root, stdout=output,
                                           stderr=subprocess.STDOUT, env=environment,
                                           start_new_session=(os.name == "posix"))
                deadline = started + self.args.timeout
                while True:
                    remaining = deadline - time.monotonic()
                    if remaining <= 0:
                        entry["timed_out"] = True
                        stop_group(process)
                        break
                    try:
                        process.wait(timeout=min(30, remaining))
                        break
                    except subprocess.TimeoutExpired:
                        if time.monotonic() < deadline:
                            print(f"RUN: {label} still running ({int(time.monotonic() - started)}s)",
                                  flush=True)
        except KeyboardInterrupt:
            interrupted = True
            if process is not None:
                stop_group(process)
            entry["status"] = "interrupted"
            raise
        except OSError as error:
            entry["status"] = "launch_failed"
            entry["error"] = str(error)
            raise CheckFailed(f"Cannot start {label}; see its report.") from error
        finally:
            entry["elapsed_seconds"] = round(time.monotonic() - started, 3)
            entry["finished_at_jst"] = timestamp()
            if process is not None:
                entry["exit_code"] = process.returncode
                if not interrupted:
                    entry["status"] = ("timed_out" if entry["timed_out"] else
                                       "passed" if process.returncode == 0 else "failed")
            self.save()
        if entry["status"] != "passed":
            if entry["exit_code"] == 20 and label.startswith("assets_"):
                raise BlockedInput(f"{label}: BLOCKED_INPUT; log: {log.relative_to(self.root)}")
            raise CheckFailed(f"{label}: {entry['status']}; log: {log.relative_to(self.root)}")
        print(f"PASS: {label} ({entry['elapsed_seconds']}s)", flush=True)
        return entry

    def asset_inputs(self, profile):
        command = [sys.executable, self.root / "scripts/assets.py", "check",
                   "--profile", profile, "--json"]
        if self.args.data_root is not None:
            command.extend(["--data-root", self.args.data_root])
        entry = self.run("assets_" + profile, command)
        result = json.loads((self.root / entry["log"]).read_text(encoding="utf-8"))
        self.report["asset_profiles"][profile] = result
        if result.get("status") != "READY":
            raise BlockedInput(f"Asset profile {profile} is not READY.")
        catalog = result.get("catalog", {})
        self.note(f"Input profile {profile}: READY; data catalog={catalog.get('status', 'unknown')}. "
                  "This is input availability, not mathematical verification.")
        self.note("Release download/upload credentials were not tested by these local checks.")
        self.save()

    def python_dependencies(self):
        if sys.version_info < (3, 10):
            raise CheckFailed("Python 3.10 or newer is required.")
        self.run("python_dependencies", [sys.executable, "-c", "\n".join([
            "import importlib, importlib.metadata as metadata",
            "for distribution, module, expected in [('sympy','sympy','1.14.0'), ('python-flint','flint','0.9.0')]:",
            "    actual = metadata.version(distribution)",
            "    importlib.import_module(module)",
            "    print(distribution + ': ' + actual, flush=True)",
            "    if actual != expected: raise SystemExit('Expected ' + expected)",
        ])])

    def core(self):
        self.python_dependencies()
        self.workflow()
        self.asset_inputs("core")
        self.report["readiness"]["core"] = "ready"
        self.note("Core research entry is ready. Native compilation, Japanese PDF, "
                  "Release transport and the full task validation gate were not run.")

    def tangent(self):
        self.core()
        self.asset_inputs("tangent-open")
        self.run("tangent_filtration_obstruction", [sys.executable,
                 "code/verify_semisimple_direct345_tangent_filtration_obstruction.py"])
        self.run("tangent_hilbert_point", [sys.executable,
                 "code/probe_semisimple_direct345_tangent_hilbert.py",
                 "--point", "2", "--degrees", "3", "4", "5"])
        self.report["readiness"]["tangent"] = "ready"
        self.note("The two bounded tangent checks passed. They do not establish "
                  "all-degree regularity or satisfy the task's full validation gate.")

    def workflow(self):
        for name in ("check_project", "check_classification_priority", "test_classification_priority"):
            self.run(name, [sys.executable, self.root / "scripts" / (name + ".py")])
        if self.task_id is not None and self.task is None:
            raise CheckFailed(f"Task does not exist in STATE: {self.task_id}")
        if self.task is not None:
            self.note(f"Selected task: {self.task_id}; status={self.task.get('status')}; "
                      f"prompt={self.task.get('prompt')}")
        else:
            self.note("STATE has no next task; workflow checks do not certify project completion.")
        self.note("Workflow checks validate task routing and declarations, not mathematical proofs.")

    def doctor(self):
        self.python_dependencies()
        names = ("node", "git", "make", "g++", "lualatex", "kpsewhich", "pdftoppm")
        missing = [name for name in names if shutil.which(name) is None]
        self.report["executables"] = {name: shutil.which(name) for name in names}
        if missing:
            self.note("Missing executables: " + ", ".join(missing))
        if missing:
            raise CheckFailed("Install the missing executables before using doctor/smoke.")
        self.run("node_runtime", ["node", "-e",
                                  "require('node:fs'); console.log('Node ' + process.version);"])
        for index, name in enumerate(("ltjsarticle.cls", "luatexja-fontspec.sty",
                                      "luatexja-preset.sty", "needspace.sty",
                                      "HaranoAjiMincho-Regular.otf", "HaranoAjiGothic-Regular.otf",
                                      "HaranoAjiGothic-Bold.otf"), 1):
            self.run(f"tex_file_{index}", ["kpsewhich", name])
        self.note("Dependencies are available. Codex CLI authentication and model settings were not changed.")

    def smoke(self):
        self.doctor()
        self.workflow()
        cpp = self.directory / "native_smoke.cpp"
        cpp.write_text(r'''#include <gmp.h>
#include <mpfr.h>
#include <flint/fmpz_poly.h>
#include <omp.h>
#include <iostream>
int main() {
    static_assert(__cplusplus >= 201703L, "C++17 required");
    mpz_t z; mpz_init_set_ui(z, 7); mpz_mul_ui(z, z, 6);
    bool ok = mpz_cmp_ui(z, 42) == 0; mpz_clear(z);
    mpfr_t x; mpfr_init2(x, 128); mpfr_set_ui(x, 42, MPFR_RNDN);
    ok = ok && mpfr_cmp_ui(x, 42) == 0; mpfr_clear(x);
    fmpz_poly_t a, b; fmpz_poly_init(a); fmpz_poly_init(b);
    fmpz_poly_set_coeff_si(a, 0, 1); fmpz_poly_set_coeff_si(a, 1, 1);
    fmpz_poly_mul(b, a, a);
    ok = ok && fmpz_poly_degree(b) == 2 && fmpz_poly_get_coeff_si(b, 1) == 2;
    fmpz_poly_clear(a); fmpz_poly_clear(b);
    int sum = 0;
    #pragma omp parallel for reduction(+:sum)
    for (int i = 0; i < 4; ++i) sum += i;
    if (!ok || sum != 6) return 1;
    std::cout << "PASS: C++17/OpenMP/GMP/MPFR/FLINT\n";
}
''', encoding="utf-8")
        executable = self.directory / "native_smoke"
        self.run("native_compile", ["g++", "-std=c++17", "-O2", "-fopenmp", cpp,
                                    "-o", executable, "-lflint", "-lmpfr", "-lgmp"])
        self.run("native_run", [executable])
        self.report["readiness"]["native"] = "ready"
        date = datetime.now(JST)
        stem = "cloud_codex_smoke_" + date.strftime("%Y%m%d_%H%M%S")
        tex = self.directory / (stem + ".tex")
        pdf = tex.with_suffix(".pdf")
        source = r'''\documentclass[10pt,a4paper]{ltjsarticle}
\usepackage[haranoaji]{luatexja-preset}
\usepackage[margin=25mm]{geometry}
\usepackage{amsmath,amssymb,needspace}
\begin{document}
\begin{titlepage}
\centering
\vspace*{25mm}
{\LARGE AS4 Cloud Codex 実行環境確認\par}
\vspace{15mm}
{\large 日本語 LuaLaTeX 組版試験\par}
\vspace{10mm}
作成日時：__TIMESTAMP__ JST\par
\vspace{8mm}
{\small ファイル名：\texttt{\detokenize{__FILENAME__}}\par}
\vspace{15mm}
日本語フォントと数式の表示を確認します。
\[
  (1+t)^2=1+2t+t^2.
\]
これは環境の動作試験であり、AS 正則代数の分類の証明ではありません。
\end{titlepage}
\end{document}
'''
        tex.write_text(source.replace("__TIMESTAMP__", date.strftime("%Y-%m-%d %H:%M:%S"))
                       .replace("__FILENAME__", pdf.name), encoding="utf-8")
        cache = self.directory / "texmf-cache"
        cache.mkdir()
        self.run("japanese_pdf", ["lualatex", "-no-shell-escape", "-interaction=nonstopmode",
                                  "-halt-on-error", "-file-line-error",
                                  "-output-directory=" + str(self.directory), tex],
                 {"TEXMFVAR": str(cache), "TEXMFCACHE": str(cache)})
        tex_log = tex.with_suffix(".log").read_text(encoding="utf-8", errors="replace")
        if not pdf.is_file() or pdf.stat().st_size == 0 or "Output written on" not in tex_log:
            raise CheckFailed("LuaLaTeX did not produce a fresh nonempty smoke PDF.")
        if "Missing character:" in tex_log:
            raise CheckFailed("The smoke PDF has missing glyphs; inspect the TeX log.")
        preview = self.directory / (stem + "_preview")
        self.run("pdf_render", ["pdftoppm", "-f", "1", "-singlefile", "-scale-to", "1600",
                               "-png", pdf, preview])
        self.report["smoke_pdf"] = str(pdf.relative_to(self.root))
        self.report["smoke_preview"] = str(preview.with_suffix(".png").relative_to(self.root))
        self.report["readiness"]["publication"] = "smoke_ready"
        self.note("Smoke artifacts were generated separately; existing manuscript PDFs were not rebuilt.")

    def current(self):
        self.workflow()
        for label, command in (
            ("structural_descent", ["node", "code/audit_first_I_structural_descent.js"]),
            ("finite_cubic_descent", [sys.executable, "code/verify_finite_cubic_descent.py"]),
            ("double_root_rank_zero", [sys.executable, "code/verify_first_I_double_root_rank_zero.py"]),
            ("frobenius_witness_full_tor", [sys.executable, "code/verify_frobenius_witness.py", "--full-tor"]),
        ):
            self.run(label, command)
        self.note("Current checks cover the four named certificates, not the full historical suite.")

    def task_checks(self):
        self.workflow()
        if self.task is None:
            raise CheckFailed("Task mode needs a valid --task-id or STATE.next_task_id.")
        spec = importlib.util.spec_from_file_location("as4_research_progress",
                                                      self.root / "scripts/research_progress.py")
        if spec is None or spec.loader is None:
            raise CheckFailed("Cannot load the repository's validation-command checker.")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        commands = module.validation_commands(self.root, self.task)
        if not commands:
            self.note("No mathematical command is registered for this task; only workflow checks ran.")
            return
        if all(Path(argv[1]).as_posix() in POLICY_SCRIPTS for argv in commands):
            self.note("This task registers only policy checks. Record proof review and needed mathematical checks separately.")
        for index, argv in enumerate(commands, 1):
            if Path(argv[1]).name in {"research_cycle.py", "cloud_codex_check.py"}:
                raise CheckFailed("A research driver or recursive checker cannot be a task validation command.")
            command = list(argv)
            if command[0] in {"python", "python3"}:
                command[0] = sys.executable
            self.run(f"task_validation_{index}", command)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=MODES)
    parser.add_argument("--root", type=Path, help="AS4 repository root")
    parser.add_argument("--data-root", type=Path,
                        help="as4-data checkout; otherwise AS4_DATA_ROOT or sibling as4-data")
    parser.add_argument("--task-id", help="Task to verify, including a completed prior task")
    parser.add_argument("--timeout", type=timeout_value, default=300,
                        help="Per-command seconds, 1..3600 (default: 300)")
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, interrupt_on_signal)
    checks = None
    exit_code = 1
    try:
        root, state = find_root(args.root)
        checks = Checks(root, state, args)
        if args.task_id is not None and checks.task is None:
            raise CheckFailed("The explicit --task-id was not found in STATE.")
        action = checks.task_checks if args.mode == "task" else getattr(checks, args.mode)
        action()
        checks.report["status"] = "passed"
        exit_code = 0
        print("PASS: " + args.mode, flush=True)
    except KeyboardInterrupt as interruption:
        if checks is not None:
            checks.report["status"] = "interrupted"
            checks.report["interruption_signal"] = getattr(interruption, "signum", signal.SIGINT)
        print("INTERRUPTED: outputs and reports are preserved.", file=sys.stderr)
        exit_code = 128 + getattr(interruption, "signum", signal.SIGINT)
    except BlockedInput as error:
        if checks is not None:
            checks.report["status"] = "BLOCKED_INPUT"
            checks.report["failure_reason"] = str(error)
        print("BLOCKED_INPUT: " + str(error), file=sys.stderr, flush=True)
        exit_code = 20
    except Exception as error:
        if checks is not None:
            checks.report["status"] = "failed"
            checks.report["failure_reason"] = str(error)
        print("FAIL: " + str(error), file=sys.stderr, flush=True)
    finally:
        if checks is not None:
            checks.report["finished_at_jst"] = timestamp()
            state_path = checks.root / "research/STATE.json"
            if state_path.is_file():
                checks.report["state_sha256_after"] = hashlib.sha256(state_path.read_bytes()).hexdigest()
            checks.save()
            print("Report: " + str(checks.directory / "report.json"), flush=True)
            print(SCOPE, flush=True)
    return exit_code


if __name__ == "__main__":
    raise SystemExit(main())

