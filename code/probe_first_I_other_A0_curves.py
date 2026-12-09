#!/usr/bin/env python3
"""Bounded discovery on the two remaining Pf-side A0 denominator curves.

Finite-field ranks and witnesses are NOT characteristic-zero membership,
AS regularity or exclusion proofs. This only selects concrete next sources.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time

from flint import fmpq_mpoly, fmpq_mpoly_ctx
from diagnose_first_I_A0_root import ROOT, evaluate_point, prepare
from first_I_unit_lift_probe import generate


def probe(scratch):
    start = time.monotonic()
    parent = ROOT/'certificates/first_I_A0_source_diagnostic.json'
    source = json.loads(parent.read_text())
    texts = source['Pf_witness_denominator_after_S21']['factor_polynomials'][1:3]
    ctx = fmpq_mpoly_ctx.get(('k', 'tau'))
    prime = 1009
    def terms(text):
        return {e: int(c.numerator)*pow(int(c.denominator), -1, prime) % prime
                for e, c in fmpq_mpoly(text, ctx).to_dict().items()}
    def value(poly, k, tau):
        return sum(c*pow(k,a,prime)*pow(tau,b,prime) for (a,b),c in poly.items()) % prime
    spec = prepare(scratch)
    factors = generate(scratch/'S21_input')['S21_factors']
    units = [terms(t) for t in factors]
    polynomials = [terms(t) for t in texts]
    squares = sorted({a*a % prime for a in range(1,prime)})
    selected = []
    for which in range(2):
        found = None
        for r in range(2,30):
            k = pow(r,3,prime)
            if (k*k+k+1) % prime == 0:
                continue
            for tau in squares:
                if value(polynomials[which],k,tau) == 0 and value(polynomials[1-which],k,tau) != 0 and all(value(f,k,tau) for f in units):
                    found = k,tau
                    break
            if found:
                break
        assert found, 'bounded point search found no admissible point; no proof'
        observation = evaluate_point(ROOT,scratch,*found,factors)
        observation.update(curve_bidegree=[15,7] if which==0 else [38,15])
        selected.append(observation)
    result = {'status':'FINITE_FIELD_DISCOVERY_ONLY_OTHER_A0_CURVES',
              'parent_sha256':hashlib.sha256(parent.read_bytes()).hexdigest(),
              'curve_polynomials':texts,'observations':selected,'seconds':time.monotonic()-start,
              'limits':['No characteristic-zero membership or AS exclusion follows from these ranks.',
                        'The two factors are Pf-side denominator factors, not the complete proof-pole locus.']}
    (scratch/'other_curves_probe.json').write_text(json.dumps(result,indent=2)+'\n')
    print('DISCOVERY_ONLY_OTHER_A0_CURVES',selected,'seconds',result['seconds'],flush=True)
    return result


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_other_A0_curves')
    args = ap.parse_args()
    probe(args.scratch.resolve())
