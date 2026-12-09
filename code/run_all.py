#!/usr/bin/env python3
"""Run the bundle's three exact verification scripts with this interpreter.

verify_qv.py requires SymPy; the other two scripts use only the standard
library. Each script writes its JSON certificate to ../certificates/.
These finite certificates verify the explicitly stated claims and examples;
they do not certify a complete AS-regular classification or general Koszulity.
"""

from pathlib import Path
import subprocess
import sys


def main():
    code_directory = Path(__file__).resolve().parent
    bundle_directory = code_directory.parent
    names = ("verify_qv.py","verify_boundary.py","verify_spectral.py")
    missing = [name for name in names if not (code_directory/name).is_file()]
    if missing:
        raise SystemExit("Missing verifier(s): " + ", ".join(missing))
    for name in names:
        print(f"Running {name}",flush=True)
        subprocess.run([sys.executable,str(code_directory/name)],
                       cwd=bundle_directory,check=True)
    print("PASS: all three verification scripts completed.",flush=True)


if __name__ == "__main__":
    main()
