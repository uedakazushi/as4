#!/usr/bin/env python3
"""Bounded split-prime discovery of polynomial source weights, not a proof.

Each native result is checked over its finite field. Characteristic-zero
reconstruction and fresh all-row replay remain separate obligations.
"""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

import sympy
from first_I_cyclotomic_PID_probe import generate, ROOT

HEADER = 'ring R=(0,a),(tau),(lp,c);minpoly=a^2+a+1;'


def body(script):
    return re.sub(r'\s+', '', script.split('module I=', 1)[1].split('"PID', 1)[0])


def run(scratch, count, executable, workers, timeout, templates=None, canonical=False):
    assert 1 <= count <= 128 and 1 <= workers <= 2
    scratch.mkdir(parents=True, exist_ok=True)
    if templates is None:
        templates = {8: generate(scratch/'kernel', 0, operation='lift', order='degree'),
                     9: generate(scratch/'original', 0, operation='lift', order='degree', model='original')}
    texts = {model: path.read_text() for model, path in templates.items()}
    assert all(HEADER in text for text in texts.values())
    p, primes = 2**30, []
    while len(primes) < count:
        p = int(sympy.prevprime(p))
        if p % 3 == 1:
            primes.append(p)
    (scratch/'primes.json').write_text(json.dumps(primes))
    (scratch/'DISCOVERY_PLAN.json').write_text(json.dumps({
        'status': 'MODULAR_DISCOVERY_ONLY_NOT_A_CHARACTERISTIC_ZERO_PROOF',
        'prime_count': count, 'canonical_weights': canonical, 'workers': workers, 'per_process_timeout': timeout,
        'templates': {str(m): {'path': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
                      for m, path in templates.items()}}, indent=2)+'\n')
    def one(prime):
        started, a, g = time.monotonic(), 1, 2
        while a == 1:
            a = pow(g, (prime-1)//3, prime)
            g += 1
        roots = [a, a*a % prime]
        for model in (8, 9):
            for h, omega in enumerate(roots):
                output = (scratch/f'W{model}_{prime}_{h}.txt').resolve()
                script_path = scratch/f'input{model}_{prime}_{h}.sing'
                log_path = scratch/f'run{model}_{prime}_{h}.log'
                valid = ('PID_SOURCE_IDENTITY_ERROR 0', 'PID9_QQ_ERROR 0')
                if script_path.exists() and log_path.exists() and output.exists():
                    old, log = script_path.read_text(), log_path.read_text()
                    if (body(old) == body(texts[model]) and 'number a='+str(omega)+';' in old
                            and any(marker in log for marker in valid) and '   ?' not in log
                            and ('CANONICAL_KERNEL_STD' in old) == canonical):
                        continue
                script = texts[model].replace(HEADER, 'ring R='+str(prime)+',(tau),(lp,c);number a='+str(omega)+';')
                if canonical:
                    nr, nt = (575, 2) if model == 8 else (710, 1)
                    prefix = ('matrix W=lift(I,T);module K=syz(I);attrib(K,\"isSB\",0);K=std(K);'
                              '\"CANONICAL_KERNEL_STD\",size(K);module WW=W;WW=reduce(WW,K);'
                              'matrix WC['+str(nr)+']['+str(nt)+'];int kr,kc;'
                              'for(kr=1;kr<=nrows(WW);kr++){for(kc=1;kc<='+str(nt)+';kc++){WC[kr,kc]=WW[kr,kc];}}W=WC;')
                    assert 'matrix W=lift(I,T);' in script
                    script = script.replace('matrix W=lift(I,T);', prefix)
                script, replaced = re.subn(r'link out=":w [^\"]+";', 'link out=":w '+str(output)+'";', script)
                assert replaced == 1
                script_path.write_text(script)
                if output.exists():
                    output.unlink()
                with log_path.open('w') as log:
                    subprocess.run([executable, '-q', str(script_path.resolve())], cwd=ROOT,
                                   stdout=log, stderr=subprocess.STDOUT, timeout=timeout, check=True)
                log = log_path.read_text()
                assert any(marker in log for marker in valid) and '   ?' not in log, (model, prime, h, log[-1000:])
                with output.open() as f:
                    assert f.readline().strip() == ('575 2' if model == 8 else '710 1')
                print('LIFTED', model, prime, h, 'omega', omega,
                      'seconds', round(time.monotonic()-started, 2), flush=True)
        (scratch/f'roots_{prime}.json').write_text(json.dumps(roots))
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(one, primes))
    print('MODULAR_IDENTITIES_COMPLETE: no characteristic-zero membership asserted', flush=True)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/cyclotomic_integral_discovery')
    parser.add_argument('--primes', type=int, default=8)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--timeout', type=int, default=90)
    parser.add_argument('--singular', default=os.environ.get('AS4_SINGULAR', 'Singular'))
    parser.add_argument('--canonical', action='store_true')
    parser.add_argument('--kernel-template', type=Path)
    parser.add_argument('--original-template', type=Path)
    args = parser.parse_args()
    assert bool(args.kernel_template) == bool(args.original_template)
    templates = ({8: args.kernel_template.resolve(), 9: args.original_template.resolve()}
                 if args.kernel_template else None)
    run(args.scratch.resolve(), args.primes, args.singular, args.workers, args.timeout, templates, args.canonical)
