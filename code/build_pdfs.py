"""Build the ten current Japanese documents with LuaLaTeX.

Run from any directory: python code/build_pdfs.py
Select one or more targets: --only finite_cubic_pfaffian_ja research/plan_ja
Repository-relative stems, their .tex names, and absolute paths below the
repository root are also accepted (including LaTeX Workshop's %DOC_EXT%).
PDFs, SyncTeX, auxiliary files and transcripts live under build/.
The six classification papers import one another's auxiliary files. Selecting
any one of them builds the whole series in two to four rounds, including the
initial auxiliary files on a clean build. Other targets need two to four passes
independently. Legacy dated wrappers are not built.
"""
from argparse import ArgumentParser, ArgumentTypeError
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
SERIES_DOCUMENTS = (
    "papers/as4",
    "papers/as4-spectra",
    "papers/as4-calabi-yau",
    "papers/as4-scalar-minus",
    "papers/as4-scalar-quarter",
    "papers/finite_cubic_pfaffian_ja",
)
DOCUMENTS = (
    "research/plan_ja",
    "research/notes_ja",
    *SERIES_DOCUMENTS,
    "papers/nonkoszul_frobenius_ja",
    "papers/as4-moduli",
)
MAX_PASSES = 4
REFERENCE_SUFFIXES = (".aux", ".toc", ".out", ".lof", ".lot")
ERROR_PATTERN = re.compile(
    r"^!|(?:LaTeX|Package\s+\S+|Class\s+\S+)\s+Error:"
    r"|Fatal error occurred|Emergency stop\.|Undefined control sequence\.",
    re.MULTILINE,
)


def target_name(value):
    requested = Path(value).expanduser()
    # Basename aliases are deliberately limited to single path components.
    # An absolute path outside this repository must never match by basename.
    if not requested.is_absolute() and len(requested.parts) == 1:
        stem = requested.as_posix()
        stem = stem[:-4] if stem.endswith(".tex") else stem
        for name in DOCUMENTS:
            if stem == Path(name).name:
                return name
    resolved = (requested if requested.is_absolute() else ROOT / requested).resolve()
    try:
        relative = resolved.relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        raise ArgumentTypeError(f"Target must be inside this repository: {value}") from None
    stem = relative[:-4] if relative.endswith(".tex") else relative
    if stem in DOCUMENTS:
        return stem
    raise ArgumentTypeError("Unknown target; choose " + ", ".join(DOCUMENTS))


def parse_args(argv=None):
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="+", action="extend", type=target_name,
                        metavar="TARGET", help="Build these targets and their linked series; may be repeated")
    args = parser.parse_args(argv)
    return tuple(dict.fromkeys(args.only or DOCUMENTS))


def reference_state(source):
    return tuple(path.read_bytes() if path.is_file() else None
                 for path in (source.with_suffix(suffix) for suffix in REFERENCE_SUFFIXES))


def reference_issues(tex_log):
    # TeX wraps long diagnostic lines, including long reference identifiers.
    text = " ".join(tex_log.split())
    issues = []
    if ("There were undefined references" in text
            or "There were undefined citations" in text
            or re.search(r"(?:Reference|Citation) [`'].*?[`'].*? undefined", text)):
        issues.append("undefined references or citations")
    if "multiply-defined labels" in text or "multiply defined" in text:
        issues.append("multiply-defined labels")
    if any(marker in text for marker in (
        "Label(s) may have changed", "Rerun to get cross-references right",
        "Rerun to get outlines right", "Rerun LaTeX", "rerun LaTeX",
        "Please (re)run Biber", "Please (re)run BibTeX",
    )):
        issues.append("a reference/backend rerun is still requested")
    return issues


def run_pass(command, environment, transcript, name, pass_number):
    print(f"BUILD: {name}, pass {pass_number}/{MAX_PASSES}", flush=True)
    started = time.monotonic()
    with transcript.open("w", encoding="utf-8") as log:
        process = subprocess.Popen(command, cwd=ROOT, env=environment,
                                   stdout=log, stderr=subprocess.STDOUT)
        try:
            while True:
                try:
                    return process.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    elapsed = int(time.monotonic() - started)
                    print(f"BUILD: {name}, pass {pass_number}/{MAX_PASSES} still running ({elapsed}s); "
                          f"log: {transcript.relative_to(ROOT)}", flush=True)
        except KeyboardInterrupt:
            process.terminate()
            try:
                process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
            raise


def compile_pass(name, executable, environment, pass_number, output_dir):
    """Run one pass; reference warnings are checked after the whole series round."""
    output_dir.mkdir(parents=True, exist_ok=True)
    output_base = output_dir / Path(name).name
    destination = output_base.with_suffix(".pdf")
    tex_log_path = output_base.with_suffix(".log")
    transcript = BUILD / f"{name}.pass{pass_number}.txt"
    transcript.parent.mkdir(parents=True, exist_ok=True)
    # A missing fresh log must not be confused with a prior successful run.
    tex_log_path.unlink(missing_ok=True)
    status = run_pass(
        [executable, "-synctex=1", "-interaction=nonstopmode", "-halt-on-error", "-file-line-error",
         f"-output-directory={output_dir}", f"{name}.tex"],
        environment, transcript, name, pass_number,
    )
    tex_log = tex_log_path.read_text(errors="replace") if tex_log_path.is_file() else ""
    if status or not tex_log or ERROR_PATTERN.search(tex_log):
        print(transcript.read_text(errors="replace")[-6000:], file=sys.stderr)
        raise SystemExit(f"LuaLaTeX failed for {name} (exit {status}); log: {transcript}")
    if (not destination.is_file() or destination.stat().st_size == 0
            or "Output written on" not in tex_log):
        raise SystemExit(f"LuaLaTeX did not produce a PDF for {name}; log: {transcript}")
    return tex_log


def build_document(name, executable, environment, output_dir=None):
    output_dir = Path(output_dir) if output_dir is not None else BUILD
    output_base = output_dir / Path(name).name
    destination = output_base.with_suffix(".pdf")
    tex_log_path = output_base.with_suffix(".log")
    previous = reference_state(output_base)
    for pass_number in range(1, MAX_PASSES + 1):
        tex_log = compile_pass(name, executable, environment, pass_number, output_dir)
        current = reference_state(output_base)
        issues = reference_issues(tex_log)
        if current != previous:
            issues.append("reference auxiliary files changed")
        if pass_number >= 2 and not issues:
            print(f"BUILT: {destination.relative_to(ROOT)} "
                  f"({pass_number} passes; references stable)", flush=True)
            return
        print(f"PASS {pass_number}: {name}: "
              + ("; ".join(issues) if issues else "second pass required"), flush=True)
        previous = current
    print(tex_log[-6000:], file=sys.stderr)
    raise SystemExit(f"References did not stabilize for {name} after {MAX_PASSES} passes: "
                     + "; ".join(issues) + f"; log: {tex_log_path}")


def build_series(executable, environment):
    """Seed every aux before resolving cyclic external references as a group."""
    previous = {name: reference_state(BUILD / Path(name).name)
                for name in SERIES_DOCUMENTS}
    for round_number in range(1, MAX_PASSES + 1):
        print(f"SERIES: round {round_number}/{MAX_PASSES}; "
              f"building all {len(SERIES_DOCUMENTS)} linked papers", flush=True)
        issues_by_name = {}
        for name in SERIES_DOCUMENTS:
            tex_log = compile_pass(name, executable, environment, round_number, BUILD)
            output_base = BUILD / Path(name).name
            if not output_base.with_suffix(".aux").is_file():
                raise SystemExit(f"LuaLaTeX did not produce the external-reference aux for {name}; "
                                 f"log: {output_base.with_suffix('.log')}")
            issues_by_name[name] = reference_issues(tex_log)

        current = {name: reference_state(BUILD / Path(name).name)
                   for name in SERIES_DOCUMENTS}
        for name in SERIES_DOCUMENTS:
            if current[name] != previous[name]:
                issues_by_name[name].append("reference auxiliary files changed")
        if round_number >= 2 and not any(issues_by_name.values()):
            for name in SERIES_DOCUMENTS:
                destination = (BUILD / Path(name).name).with_suffix(".pdf")
                print(f"BUILT: {destination.relative_to(ROOT)} "
                      f"({round_number} series rounds; all external references stable)", flush=True)
            return
        for name, issues in issues_by_name.items():
            if issues:
                print(f"ROUND {round_number}: {name}: " + "; ".join(issues), flush=True)
        # Earlier PDFs may have read a later paper's previous aux even when their
        # own labels did not change. Rerun the entire series until no aux changes.
        previous = current

    unresolved = [(name, issues) for name, issues in issues_by_name.items() if issues]
    first_log = (BUILD / Path(unresolved[0][0]).name).with_suffix(".log")
    print(first_log.read_text(errors="replace")[-6000:], file=sys.stderr)
    raise SystemExit(f"Series references did not stabilize after {MAX_PASSES} rounds: "
                     + "; ".join(f"{name}: {', '.join(issues)}" for name, issues in unresolved)
                     + f"; logs: {BUILD}")


def main(argv=None):
    documents = parse_args(argv)
    needs_series = any(name in SERIES_DOCUMENTS for name in documents)
    required = tuple(dict.fromkeys((*documents, *(SERIES_DOCUMENTS if needs_series else ()))))
    for name in required:
        source = ROOT / f"{name}.tex"
        if not source.is_file():
            raise SystemExit(f"Missing canonical source: {source}")
    executable = shutil.which("lualatex")
    if executable is None:
        raise SystemExit("LuaLaTeX is required; the lualatex executable was not found.")
    tex_cache = BUILD / "texmf-cache"
    tex_cache.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["TEXMFVAR"] = str(tex_cache)
    environment["TEXMFCACHE"] = str(tex_cache)
    series_built = False
    for name in documents:
        if name in SERIES_DOCUMENTS:
            if not series_built:
                build_series(executable, environment)
                series_built = True
        else:
            build_document(name, executable, environment)


if __name__ == "__main__":
    main()



