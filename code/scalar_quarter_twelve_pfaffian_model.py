"""Primitive rational model for the full twelve-support chart."""
import json
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring

ROOT=Path(__file__).resolve().parents[1]

def build_model():
    data=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text())
    kernel=s.Matrix([[s.Rational(v)for v in row]for row in data['kernel']])
    indices=[4,5,8,10,11,14,0,1,2,9,12,13,15,16]
    symbols=s.symbols(' '.join('z'+str(j)for j in indices))
    base,*generators=ring(list(symbols),s.QQ)
    z=[s.Integer(0)]*18
    for j,v in zip(indices,symbols):z[j]=v
    for j in[3,6,7,17]:z[j]=s.Integer(1)
    assert s.Matrix.hstack(*[s.Matrix(data['weights'][j])for j in[3,6,7,17]]).det()!=0
    C=[[base.zero for _ in range(12)]for _ in range(12)]
    for(a,b),v in zip(combinations(range(12),2),kernel.T*s.Matrix(z)):
        C[a][b]=base.from_expr(v);C[b][a]=-C[a][b]
    @lru_cache(None)
    def pf(ids):
        if not ids:return base.one
        return sum(((-1)**(j+1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),base.zero)
    polynomials=[];seen=set()
    for ids in combinations(range(12),8):
        p=pf(ids)
        if p:
            p=p.monic();key=tuple(p.terms())
            if key not in seen:seen.add(key);polynomials.append(p)
    assert len(polynomials)==495
    extended,*variables=ring(list(symbols)+[s.Symbol('h')],s.QQ)
    inputs=[p.set_ring(extended)for p in polynomials]
    inputs.append(variables[-1]*pf(tuple(range(6))).set_ring(extended)-1)
    units=[j for j,idx in enumerate(indices)if data['weights'][idx]!=[1,1,1,1]]+[14]
    grades=[1 if data['weights'][idx]==[1,1,1,1]else(1+data['weights'][idx].index(2)-data['weights'][idx].index(0))%4 for idx in indices]+[1]
    return extended,variables,inputs,units,grades
