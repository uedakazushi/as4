#!/usr/bin/env python3
"""Build a resumption bundle; no Library upload is performed.

Excludes historical runs, experiments, archives, cached/TeX intermediate files,
and stale PDFs. Include a dated PDF only after its source manifest is checked.
Current manuscripts, proof dependencies and the fixed asset lock are retained.
"""
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import subprocess
from zoneinfo import ZoneInfo
import zipfile

ROOT = Path(__file__).resolve().parents[1]
if __name__ == '__main__':
    now = datetime.now(ZoneInfo('Asia/Tokyo'))
    output = ROOT/'build'/f'as4_resume_{now:%Y%m%d}.zip'
    output.parent.mkdir(exist_ok=True)
    tracked = subprocess.check_output(['git', 'ls-files', '-z'], cwd=ROOT).decode().split('\0')
    selected = []
    for name in tracked:
        if not name:
            continue
        p = Path(name)
        keep = (p.parts[0] in {'assets', 'papers', 'prompts', 'code', 'scripts', 'certificates', 'research_inputs'}
                or p.parts[0] == 'research' and (len(p.parts) == 2 or p.parts[1] in {'proofs', 'notes', 'audits'})
                or len(p.parts) == 1)
        if keep and p.suffix.lower() not in {'.zip', '.pdf', '.aux', '.log', '.out', '.toc', '.pyc'}:
            selected.append(name)
    # Current input tables pin some indispensable source/certificate files
    # under historical checkpoint directories. Preserve their transitive
    # references while avoiding wholesale inclusion of experiment logs.
    tracked_set = set(tracked)
    pending = list(selected)
    selected_set = set(selected)
    pattern = re.compile(r'(?:research|research_inputs|certificates|code|scripts)/[A-Za-z0-9_./-]+')
    while pending:
        name = pending.pop()
        source = ROOT/name
        if source.suffix not in {'.json', '.py', '.tex', '.md', '.cpp', '.txt', '.js', '.sh'}:
            continue
        for dependency in pattern.findall(source.read_text(errors='replace')):
            if (dependency in tracked_set and dependency not in selected_set
                    and (ROOT/dependency).suffix.lower() not in {'.zip', '.pdf', '.aux', '.log', '.out', '.toc', '.pyc'}):
                selected_set.add(dependency)
                pending.append(dependency)
    selected = sorted(selected_set)
    pdf_status = 'not included: no verified dated PDF manifest'
    pdf_manifest = ROOT/'build/dated/BUILD_MANIFEST.json'
    if pdf_manifest.is_file():
        record = json.loads(pdf_manifest.read_text())
        for name, digest in record['source_dependencies'].items():
            assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest() == digest, f'Stale PDF source: {name}'
        for key in ('wrapper', 'pdf'):
            assert hashlib.sha256((ROOT/record[key]).read_bytes()).hexdigest() == record[key+'_sha256']
            selected.append(record[key])
        selected.append(str(pdf_manifest.relative_to(ROOT)))
        pdf_status = 'included: dated first-I manuscript; source/wrapper/PDF hashes verified'
    manifest = {'created_JST': now.isoformat(),
                'commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT).decode().strip(),
                'scope': 'current source, tracked inputs and external asset lock; no cached Release payloads',
                'pdf_status': pdf_status,
                'Library_status': 'not uploaded: no Library save tool available',
                'files': {name: hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in selected}}
    with zipfile.ZipFile(output, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as bundle:
        for name in selected:
            bundle.write(ROOT/name, name)
        bundle.writestr('RESUME_MANIFEST.json', json.dumps(manifest, ensure_ascii=False, indent=2))
    with zipfile.ZipFile(output) as bundle:
        assert bundle.testzip() is None
        assert len(bundle.namelist()) == len(selected)+1
        for name, digest in manifest['files'].items():
            assert hashlib.sha256(bundle.read(name)).hexdigest() == digest
    print(f'PASS ZIP integrity and {len(selected)} file hashes: {output} ({output.stat().st_size} bytes)')
