#!/usr/bin/env python3
"""Original quartic polynomial modules over Fp[tau] or Q(omega)[tau].

Generation/modular observations alone are not a closed characteristic-zero
proof. Source weights must be replayed against fresh polynomial data. The
original model targets U(tau)^2*P*A0; its A0 kernel targets P*A1,P*A2.
"""
import argparse
import itertools
import json
import os
from pathlib import Path
import subprocess

from flint import nmod_poly
from first_I_cyclotomic_field import ZERO, fold, parse_w
from diagnose_first_I_A0_root import prepare
from verify_first_I_cyclotomic_A0 import sources
from verify_first_I_cyclotomic_closed_poles import extra_source
from verify_first_I_cyclotomic_exclusion import Pullback, multiply

ROOT = Path(__file__).resolve().parents[1]
UNIT_POLYNOMIAL = 'tau*(tau-1)*(tau-2)*(tau-4)*(7*tau^2+24*tau+36)'


def source_data(scratch, model='kernel', quadrics_only=False):
    scratch = Path(scratch).resolve()
    assert model in ('kernel', 'original')
    spec = prepare(scratch)
    data = json.loads((scratch/'work/5889_double_surface_conditional_model.json').read_text())
    rows = json.loads((scratch/'work/5900_conditional_parameter_module.json').read_text())['targets']
    targets = []
    if model == 'kernel':
        variables, priority = 8, [1, 5, 7, 6, 2, 4, 0, 3]
        pullback = Pullback([fold(t) for t in rows[0]['linear_coefficients']])
        quadrics = [pullback.apply(parse_w(t)) for t in data['quadrics']]
        p = pullback.apply(parse_w(data['P']))
        for row in rows[1:]:
            a = {tuple(int(i == j) for i in range(9)): fold(t)
                 for j, t in enumerate(row['linear_coefficients']) if t != '0'}
            targets.append(multiply(p, pullback.apply(a)))
    else:
        variables, priority = 9, [7, 1, 5, 8, 6, 2, 4, 0, 3]
        quadrics = [parse_w(t) for t in data['quadrics']]
    columns = []
    for q in quadrics:
        for i in range(variables):
            for j in range(i, variables):
                shift = [0]*variables
                shift[i] += 1
                shift[j] += 1
                columns.append({tuple(a+b for a, b in zip(m, shift)): c for m, c in q.items()})
    if not quadrics_only or model == 'original':
        pf, target = sources(scratch, spec)
        if not quadrics_only:
            pf.append(extra_source(scratch, [0, 1, 2, 3, 5, 6, 7, 9]))
            columns.extend(pullback.apply(f) for f in pf) if model == 'kernel' else columns.extend(pf)
        if model == 'original':
            unit = fold(UNIT_POLYNOMIAL)
            targets = [{m: c*unit*unit for m, c in target.items()}]
    key = lambda e: (sum(e), tuple(-e[j] for j in reversed(priority)))
    monomials = sorted((tuple(ix.count(j) for j in range(variables))
                        for ix in itertools.combinations_with_replacement(range(variables), 4)),
                       key=key, reverse=True)
    assert len(monomials) == (330 if model == 'kernel' else 495)
    assert len(columns) == (540 if model == 'kernel' else 675)+(0 if quadrics_only else 35)
    assert len(targets) == (2 if model == 'kernel' else 1) and all(targets)
    assert all(c.d.degree() == 0 for polynomial in columns+targets for c in polynomial.values())
    return columns, targets, monomials


def generate(scratch, characteristic=1009, omega=374, quadrics_only=False,
             operation='std', order='component', model='kernel'):
    scratch = Path(scratch).resolve()
    columns, targets, monomials = source_data(scratch, model, quadrics_only)
    def coefficient(c):
        assert c.d.degree() == 0
        if characteristic:
            den = int(c.d[0]) % characteristic
            assert den
            poly = nmod_poly([((int(c.u[j])+omega*int(c.v[j]))*pow(den, -1, characteristic)) % characteristic
                              for j in range(max(len(c.u), len(c.v)))], characteristic)
            return str(poly).replace('x', 'tau')
        return '(('+str(c.u).replace('x', 'tau')+')+a*('+str(c.v).replace('x', 'tau')+'))/('+str(c.d[0])+')'
    def vector(poly):
        return '['+','.join(coefficient(poly.get(m, ZERO)) if poly.get(m, ZERO) else '0' for m in monomials)+']'
    monomial_order = '(lp,c)' if order == 'degree' else '(c,lp)'
    if characteristic:
        assert (omega*omega+omega+1) % characteristic == 0
        header = 'ring R='+str(characteristic)+',(tau),'+monomial_order+';'
    else:
        header = 'ring R=(0,a),(tau),'+monomial_order+';minpoly=a^2+a+1;'
    script = header+'\nmodule I='+','.join(vector(c) for c in columns)+';\nmodule T='+','.join(vector(t) for t in targets)+';\n'
    script += '"PID_INPUT",nrows(I),ncols(I),ncols(T),size(T);\n'
    if operation == 'std':
        script += 'module G=std(I);module rem=reduce(T,G);"PID_STD_SIZE",size(G);"PID_REMAINDER_SIZE",size(rem);quit;\n'
    else:
        weights = str(scratch/'PID_source_weights.txt')
        nr, nt = len(monomials), len(targets)
        script += ('matrix W=lift(I,T);matrix M=I;matrix TT['+str(nr)+']['+str(nt)+'];int i,j;'
                   'for(i=1;i<=nrows(T);i++){for(j=1;j<='+str(nt)+';j++){TT[i,j]=T[i,j];}}'
                   'matrix err=M*W-TT;int nerr=0;for(i=1;i<='+str(nr)+';i++){for(j=1;j<='+str(nt)+';j++){'
                   'if(err[i,j]!=0){nerr++;}}}"PID_SOURCE_IDENTITY_ERROR",nerr;\n')
        script += ('link out=":w '+weights+'";write(out,string(ncols(I))+" '+str(nt)+'");'
                   'for(i=1;i<=ncols(I);i++){for(j=1;j<='+str(nt)+';j++){write(out,string(W[i,j]));}}'
                   'close(out);quit;\n')
    prefix = 'PID' if model == 'kernel' else 'PID_original'
    path = scratch/(prefix+'_'+str(characteristic)+'_'+operation+'.sing')
    path.write_text(script)
    return path

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scratch', type=Path, default=ROOT/'work/first_I_cyclotomic_PID')
    parser.add_argument('--characteristic', type=int, default=1009)
    parser.add_argument('--omega', type=int, default=374)
    parser.add_argument('--quadrics-only', action='store_true')
    parser.add_argument('--operation', choices=['std', 'lift'], default='std')
    parser.add_argument('--order', choices=['component', 'degree'], default='component')
    parser.add_argument('--model', choices=['kernel', 'original'], default='kernel')
    parser.add_argument('--singular', default=os.environ.get('AS4_SINGULAR', 'Singular'))
    parser.add_argument('--run', action='store_true')
    parser.add_argument('--timeout', type=int, default=180)
    args = parser.parse_args()
    path = generate(args.scratch.resolve(), args.characteristic, args.omega,
                    args.quadrics_only, args.operation, args.order, args.model)
    print('GENERATED original polynomial module; generation alone is not a membership proof:', path, flush=True)
    if args.run:
        subprocess.run([args.singular, '-q', str(path)], cwd=ROOT, check=True, timeout=args.timeout)
