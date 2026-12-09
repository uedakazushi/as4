#!/usr/bin/env python3
"""Build a dated current first-I manuscript with JST cover metadata."""
from datetime import datetime
import json
import hashlib
import os
from pathlib import Path
import re
import shutil
import sys
from zoneinfo import ZoneInfo

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'code'))
from build_pdfs import build_document

if __name__ == '__main__':
    now = datetime.now(ZoneInfo('Asia/Tokyo'))
    name = f'build/dated/finite_cubic_pfaffian_ja_{now:%Y%m%d}'
    source = ROOT/(name+'.tex')
    source.parent.mkdir(parents=True, exist_ok=True)
    label = Path(name).name.replace('_', r'\_')+'.pdf'
    source.write_text(r'\AtBeginDocument{\let\ASfourOriginalTitle\maketitle'
                     r'\renewcommand{\maketitle}{\ASfourOriginalTitle'
                     r'\begin{center}\small 作成日時：'+now.strftime('%Y-%m-%d %H:%M JST')+
                     r'\\配布ファイル：\texttt{'+label+r'}\end{center}}}'+'\n'+
                     r'\input{papers/finite_cubic_pfaffian_ja.tex}'+'\n')
    pending = [ROOT/'papers/finite_cubic_pfaffian_ja.tex']
    dependencies = {}
    while pending:
        path = pending.pop()
        relative = str(path.relative_to(ROOT))
        if relative in dependencies:
            continue
        dependencies[relative] = hashlib.sha256(path.read_bytes()).hexdigest()
        for item in re.findall(r'\\input\{([^}]+)\}', path.read_text()):
            child = ROOT/item
            if not child.suffix:
                child = child.with_suffix('.tex')
            if not child.is_file():
                raise FileNotFoundError(child)
            pending.append(child)
    env = os.environ.copy()
    env['TEXMFVAR'] = env['TEXMFCACHE'] = str(ROOT/'build/texmf-cache')
    build_document(name, shutil.which('lualatex'), env, output_dir=source.parent)
    pdf = source.with_suffix('.pdf')
    manifest = {'created_JST': now.isoformat(), 'source_dependencies': dependencies,
                'wrapper': str(source.relative_to(ROOT)), 'wrapper_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
                'pdf': str(pdf.relative_to(ROOT)), 'pdf_sha256': hashlib.sha256(pdf.read_bytes()).hexdigest()}
    (source.parent/'BUILD_MANIFEST.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2)+'\n')
    print('PASS dated current-source PDF:', pdf)

