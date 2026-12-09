#!/usr/bin/env python3
"""Replay the finite-field parent/conic calculation. This is discovery only."""
import argparse
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import subprocess
import tempfile

from flint import fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat, nmod_mpoly, nmod_mpoly_ctx

from verify_first_I_diagonal_structural_jets import ROOT, SOURCE, SHA256

WIP = ROOT/'research_inputs/first_I_diagonal_structural_modular_conic_WIP.json.gz'
PRIME = 65537
K = 4079
OLD = fmpq_mpoly_ctx.get(('n','s','r','ell','k'))
CTX = nmod_mpoly_ctx.get(('n','s','r'), PRIME, 'degrevlex')
M,S,R = CTX.gens()


def reduced(text):
    terms = fmpq_mpoly(text, OLD).to_dict()
    min_s = min(0,min(s-n for n,s,r,l,k in terms))
    min_r = min(0,min(r-n for n,s,r,l,k in terms))
    out = {}
    for (n,s,r,l,k),c in terms.items():
        assert not l
        idx = int(n),int(s-n-min_s),int(r-n-min_r)
        coefficient = int(c.p)*pow(int(c.q),-1,PRIME)*K**int(k)
        out[idx] = (out.get(idx,0)+coefficient)%PRIME
    return CTX.from_dict(out)


def polynomials():
    assert not (K*K+2*K-1)%PRIME
    raw = SOURCE.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SHA256
    s = json.loads(gzip.decompress(raw))
    key = 'fresh_literal_five_QQ_leading_unit_and_whole_uniform_parent_n_monic_relation'
    f = [reduced(q) for q in s[key]['actual_five_parent_scalar_sources']]
    gate = S*R*(S-1)*(R-1)*(S-R)*(S-R**2)*(M-S*(R**2+R+1))
    der = ROOT/('certificates/first_I_diagonal_qplus_closed_H_actual_phase_Mobius_graph_'
                'cofactor_2672_parent_scalar_Hensel_strict_support_bounded.json.gz')
    raw = der.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == '5d2d72457e1be2b936c6f477117fe1bc98e7adf8d2910263a238cee3ff1b780d'
    src = json.loads(gzip.decompress(raw))
    omega = reduced(src['fresh_original_parent_phase_conic_cofactor_primitive_necessary_scalar']['actual_primitive_necessary_parent_scalar'])
    return f, gate, omega


def staircase_operators(raw):
    lower = {}
    for line in raw.split('\n[')[1].split(']')[0].split(','):
        g = nmod_mpoly(line.strip(),CTX)
        lm = tuple(map(int,g.monoms()[0]))
        tail = g-CTX.from_dict({lm:1})
        assert sum(lm)==8 and all(sum(x)<8 for x in tail.monoms())
        lower[lm] = tail
    std = sorted([v for v in itertools.product(range(8),repeat=3) if sum(v)<8],key=lambda x:(sum(x),x))
    assert len(std)==120 and len(lower)==45
    index = {v:i for i,v in enumerate(std)}
    ops = [nmod_mat(120,120,PRIME) for _ in range(3)]
    for j,op in enumerate(ops):
        for i,v in enumerate(std):
            n = tuple(e+(q==j) for q,e in enumerate(v))
            if n in index:
                op[index[n],i] = 1
            else:
                for e,c in lower[n].to_dict().items():
                    op[index[e],i] = -int(c)
    assert all(x*y == y*x for x,y in itertools.combinations(ops,2))
    return std,ops


def normal_form(g,ops):
    """Nested Horner evaluation on the cyclic vector 1."""
    one = nmod_mat(120,1,[1]+[0]*119,PRIME)
    def evaluate(data,axis):
        if not data:
            return nmod_mat(120,1,PRIME)
        if axis==3:
            return one*int(data[()])
        out = nmod_mat(120,1,PRIME)
        for d in range(max(m[0] for m in data),-1,-1):
            sub = {m[1:]:c for m,c in data.items() if m[0]==d}
            out = ops[axis]*out + evaluate(sub,axis+1)
        return out
    return evaluate(g.to_dict(),0)


def multiplication_rank(g,std,ops):
    images = {std[0]:normal_form(g,ops)}
    for t in std[1:]:
        j = next(i for i,e in enumerate(t) if e)
        prev = tuple(e-(i==j) for i,e in enumerate(t))
        images[t] = ops[j]*images[prev]
    return nmod_mat([list(images[t].entries()) for t in std],PRIME).rank()


def quotient_poly(vec,std):
    return CTX.from_dict({e:int(a) for e,a in zip(std,vec.entries()) if a})


def original_gate(expr):
    # n=m/(sr), ell=-(s-r)(s-r^2)/(sr); the literal common denominator is a unit.
    src = fmpq_mpoly(expr,fmpq_mpoly_ctx.get(('n','s','r','l','k')))
    degree = max(int(n+l) for n,s,r,l,k in src.to_dict())
    ell_num = -(S-R)*(S-R**2)
    out = CTX.constant(0)
    for (n,s,r,l,k),c in src.to_dict().items():
        coef = int(c.p)*pow(int(c.q),-1,PRIME)*K**int(k)
        out += coef*M**n*S**s*R**r*ell_num**l*(S*R)**(degree-n-l)
    return out


def hensel_witnesses(f,omega,std,ops):
    def reduced_poly(q):
        return quotient_poly(normal_form(q,ops),std)
    derivative = [[reduced_poly(src.derivative(j)) for j in range(3)] for src in f[:3]]
    det = CTX.constant(0)
    for i,j,k in itertools.permutations(range(3)):
        sign = 1 if (i,j,k) in ((0,1,2),(1,2,0),(2,0,1)) else -1
        det += sign*reduced_poly(reduced_poly(derivative[0][i]*derivative[1][j])*derivative[2][k])
    assert multiplication_rank(det,std,ops)==120
    der = ROOT/('certificates/first_I_diagonal_qplus_closed_H_actual_phase_Mobius_graph_'
                'cofactor_2672_parent_scalar_Hensel_strict_support_bounded.json.gz')
    src = json.load(gzip.open(der))
    gates = next(v['actual_known_parent_gate_polynomials'] for v in src.values()
                 if isinstance(v,dict) and 'actual_known_parent_gate_polynomials' in v)
    assert len(gates)==23
    target = reduced_poly(omega)
    for g in gates:
        target = reduced_poly(target*reduced_poly(original_gate(g)))
    assert multiplication_rank(target,std,ops)==112
    assert (2*K+2)%PRIME != 0
    print('PASS original Jacobian rank 120 and all 23 original gates with conic have rank 112')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--msolve',type=Path,help='Optional independent F4-Sat run with msolve 0.7.5')
    args = parser.parse_args()
    record = json.load(gzip.open(WIP))
    f,gate,omega = polynomials()
    basis = record['msolve_drl_basis']
    if args.msolve:
        with tempfile.TemporaryDirectory() as tmp:
            input_path, output_path = [Path(tmp)/name for name in ('input','basis')]
            input_path.write_text('n,s,r\n65537\n'+',\n'.join(str(g).replace(' ','') for g in f+[gate])+'\n')
            subprocess.run([str(args.msolve),'-f',str(input_path),'-o',str(output_path),
                            '-S','-s','12','-t','1','-c','0','-g','2','-v','0'],check=True,timeout=120)
            assert output_path.read_text()==basis
    std,ops = staircase_operators(basis)
    assert all(not any(normal_form(g,ops).entries()) for g in f)
    assert multiplication_rank(gate,std,ops)==120
    assert multiplication_rank(omega,std,ops)==120
    print('PASS modular saved algebra: dim 120, five scalar normal forms zero, gate and conic ranks 120')
    hensel_witnesses(f,omega,std,ops)


if __name__ == '__main__':
    main()
