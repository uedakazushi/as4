"""Build the three Japanese documents with LuaLaTeX.

Requirements: TeX Live with ltjsarticle, luatexja-fontspec, IPAexMincho,
IPAexGothic, needspace, and the standard packages listed in common.tex.
Run from any directory: python code/build_pdfs.py
"""
from pathlib import Path
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
DOCUMENTS = (
    "as4_plan_ja_20261024_v1",
    "as4_notes_ja_20261024_v1",
    "as4_paper_ja_20261024_v1",
)


def main():
    if not shutil.which("lualatex"):
        raise SystemExit("LuaLaTeX is required; the lualatex executable was not found.")
    BUILD.mkdir(parents=True, exist_ok=True)
    tex_cache = BUILD / "texmf-cache"
    tex_cache.mkdir(parents=True, exist_ok=True)
    environment = os.environ.copy()
    environment["TEXMFVAR"] = str(tex_cache)
    environment["TEXMFCACHE"] = str(tex_cache)
    for name in DOCUMENTS:
        for pass_number in range(1, 5):
            log_path = BUILD / f"{name}.pass{pass_number}.txt"
            with log_path.open("w", encoding="utf-8") as log:
                result = subprocess.run(
                    ["lualatex", "-interaction=nonstopmode", "-halt-on-error",
                     f"-output-directory={BUILD}", f"{name}.tex"],
                    cwd=ROOT, env=environment, stdout=log, stderr=subprocess.STDOUT,
                )
            if result.returncode:
                print(log_path.read_text(errors="replace")[-6000:], file=sys.stderr)
                raise SystemExit(f"LuaLaTeX failed: {log_path}")
            tex_log = (BUILD / f"{name}.log").read_text(errors="replace")
            rerun = any(marker in tex_log for marker in (
                "Label(s) may have changed", "Rerun to get cross-references right",
                "There were undefined references", "Rerun to get outlines right",
            ))
            if pass_number >= 2 and not rerun:
                break
        else:
            raise SystemExit(f"References did not stabilize after four passes: {name}")
        destination = ROOT / f"{name}.pdf"
        shutil.copy2(BUILD / f"{name}.pdf", destination)
        print(f"BUILT: {destination.name}", flush=True)


if __name__ == "__main__":
    main()
