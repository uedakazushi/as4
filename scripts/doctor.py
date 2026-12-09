#!/usr/bin/env python3
"""Read-only environment diagnosis; never changes credentials or permissions."""
from argparse import ArgumentParser
from importlib import metadata
from pathlib import Path
import shutil
import subprocess
import sys


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--require-tex', action='store_true')
    parser.add_argument('--require-codex', action='store_true')
    args = parser.parse_args()
    failed = False
    print(f'Python: {sys.version.split()[0]}')
    if sys.version_info < (3, 10):
        print('FAIL: Python 3.10 or later is required.')
        failed = True
    try:
        version = metadata.version('sympy')
    except metadata.PackageNotFoundError:
        version = 'missing'
    print(f'SymPy: {version} (pinned requirement: 1.14.0)')
    if version != '1.14.0':
        failed = True
    for name in ('git', 'codex', 'lualatex', 'kpsewhich', 'pdftoppm'):
        present = shutil.which(name) is not None
        print(f'{name}: {"available" if present else "not installed"}')
        if name == 'git' and not present:
            failed = True
        if name == 'codex' and args.require_codex and not present:
            failed = True
        if name in ('lualatex', 'kpsewhich') and args.require_tex and not present:
            failed = True
    if args.require_tex and shutil.which('kpsewhich'):
        for name in ('ltjsarticle.cls', 'luatexja-fontspec.sty', 'needspace.sty'):
            result = subprocess.run(['kpsewhich', name], capture_output=True, text=True)
            print(f'{name}: {"available" if result.returncode == 0 else "missing"}')
            failed |= result.returncode != 0
    root = Path(__file__).resolve().parents[1]
    if shutil.which('git'):
        branch = subprocess.run(['git', 'branch', '--show-current'], cwd=root,
                                capture_output=True, text=True)
        print(f'Git branch: {branch.stdout.strip() if branch.returncode == 0 else "not initialized"}')
    print('Codex authentication, model, approval policy, and global configuration were not inspected or changed.')
    return 1 if failed else 0


if __name__ == '__main__':
    raise SystemExit(main())

