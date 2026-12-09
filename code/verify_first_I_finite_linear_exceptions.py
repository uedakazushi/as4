#!/usr/bin/env python3
"""Exact reciprocal quotient of the two fixed generic witness denominators.

Checks only denominator algebra, not the parent all-row membership identities.
Integer reconstruction plus a full-degree modular resultant test proves that
the residual coefficient locus is finite in characteristic zero.
"""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
from math import comb
from flint import fmpz_mpoly_ctx, fmpz_mpoly, fmpz_poly, nmod_poly

ROOT = Path(__file__).resolve().parents[1]
STEM = 'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity_target'


def verify():
    ctx = fmpz_mpoly_ctx.get(('k', 'tau'))
    k, tau = ctx.gens()
    paths = [f'{STEM}{i}_integer_witness.json.gz' for i in range(2)]
    den = [fmpz_mpoly(json.load(gzip.open(ROOT/p, 'rt'))['common_denominator'], ctx) for p in paths]
    known = 1920*k**6*(2*k+1)*(tau-4)**2
    d = den[1]//known
    assert known*d == den[1]
    assert den[0] == 6*tau*(tau-2)*den[1]
    assert d.degrees() == (39, 39) and len(d.to_dict()) == 1454
    rho = ctx.from_dict({(39-i, j): c for (i, j), c in d.to_dict().items()})
    qp, qm = (d+rho)//(k+1), (d-rho)//(k-1)
    assert (k+1)*qp == d+rho and (k-1)*qm == d-rho
    zctx = fmpz_mpoly_ctx.get(('z', 'tau'))
    z, tt = zctx.gens()
    cheb = [zctx.constant(2), z]
    for j in range(2, 20):
        cheb.append(z*cheb[-1]-cheb[-2])

    def quotient(q):
        coeffs = q.to_dict()
        assert q.degrees()[0] <= 38
        assert all(coeffs.get((38-i, j), 0) == c for (i, j), c in coeffs.items())
        out = zctx.constant(0)
        for (i, j), c in coeffs.items():
            if i >= 19:
                out += c*tt**j*(1 if i == 19 else cheb[i-19])
        # Independent binomial substitution k^19 f(k+k^-1,tau).
        restored = {}
        for (a, b), c in out.to_dict().items():
            for l in range(a+1):
                key = (19+a-2*l, b)
                restored[key] = restored.get(key, 0)+c*comb(a, l)
        restored = {e: c for e, c in restored.items() if c}
        assert ctx.from_dict(restored) == q
        return out

    fp, fm = quotient(qp), quotient(qm)
    # Remove pure tau content from consideration by certifying each polynomial
    # is primitive over QQ[tau]. Gcd is computed on exact univariate integers.
    contents = []
    for f in (fp, fm):
        content = fmpz_poly([])
        for a in range(f.degrees()[0]+1):
            terms = {b: int(c) for (i, b), c in f.to_dict().items() if i == a}
            row = fmpz_poly([terms.get(b, 0) for b in range(max(terms, default=0)+1)])
            content = content.gcd(row)
        assert content.degree() == 0
        contents.append(str(content))
    prime = 1009
    witnesses = []
    for value in range(3, 50):
        specialized = []
        for f in (fp, fm):
            coefficients = [0]*(f.degrees()[0]+1)
            for (a, b), c in f.to_dict().items():
                coefficients[a] = (coefficients[a]+int(c)*pow(value, b, prime)) % prime
            specialized.append(nmod_poly(coefficients, prime))
        if all(p.degree() == f.degrees()[0] for p, f in zip(specialized, (fp, fm))) and specialized[0].gcd(specialized[1]).degree() == 0:
            witnesses = [value, [list(map(int, p.coeffs())) for p in specialized]]
            break
    assert witnesses
    degrees = [int(max(sum(e) for e in f.to_dict())) for f in (fp, fm)]
    # Store explicit polynomials, not floating point roots or a claimed full
    # classification of the remaining finite set.
    return {'status': 'PASS_EXACT_FINITE_LINEAR_EXCEPTION_LOCUS',
            'inputs': {p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
            'target': 'Z=3*L1+2*y*L2 only; not all three L forms',
            'denominator_factorization': 'D1=1920*k^6*(2*k+1)*(tau-4)^2*D; D0=6*tau*(tau-2)*D1',
            'D': str(d), 'D_reflected': str(rho),
            'f_plus': str(fp), 'f_minus': str(fm),
            'quotient_identity': 'k^19*f_plus(k+k^-1,tau)=(D+D_reflected)/(k+1); similarly f_minus=(D-D_reflected)/(k-1)',
            'degrees_z_tau': [list(map(int, f.degrees())) for f in (fp, fm)],
            'total_degrees': degrees, 'terms': [len(f.to_dict()) for f in (fp, fm)],
            'tau_contents': contents,
            'coprimality_witness': {'prime': prime, 'tau_value': witnesses[0], 'specialized_coefficients': witnesses[1], 'full_z_degree_preserved': True, 'gcd_degree': 0},
            'geometric_point_bound_in_k_tau': 2*degrees[0]*degrees[1],
            'limits': ['Parent rational membership identities and AS S21 exclusion are dependencies, not replayed.',
                       'Finite exceptional points are not eliminated; no AS sufficiency.',
                       'The modular test proves characteristic-zero coprimality, not a finite sample classification.']}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write-certificate', action='store_true')
    args = p.parse_args()
    result = verify()
    target = ROOT/'certificates/first_I_finite_linear_exceptions.json'
    if args.write_certificate:
        target.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert json.loads(target.read_text()) == result
    print(result['status'], 'degrees=', result['degrees_z_tau'], 'terms=', result['terms'],
          'point bound=', result['geometric_point_bound_in_k_tau'])
