"""Complete cyclic kernels for explicit finite-length-three projection models."""
import json
from pathlib import Path
from functools import lru_cache
from itertools import combinations,product
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K as wedges
ROOT=Path(__file__).resolve().parents[1]
def build_model(verify_kernel=False,name='simple3_lambda1'):
    records=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_complement_kernels.json').read_text());containing=ROOT/'research_inputs/scalar_quarter_finite_three_containing_kernels.json'
    if containing.exists():records+=json.loads(containing.read_text())
    rec=next(r for r in records if r['name']==name)
    N=s.Matrix([[s.Rational(co)for co in row]for row in rec['kernel']]);assert N.shape==(66,15)
    free=N.T.rref()[1];N=N*N[list(free),:].inv();assert N[list(free),:]==s.eye(15)
    symbols=s.symbols('v:15');base,*variables=ring(list(symbols),s.QQ);pairs=list(combinations(range(12),2));C=[[base.zero for _ in range(12)]for _ in range(12)];matrix=s.zeros(12)
    for j,(a,b)in enumerate(pairs):
        pp=sum((base.domain.from_sympy(N[j,k])*variables[k]for k in range(15)),base.zero);C[a][b]=pp;C[b][a]=-pp;matrix[a,b]=pp.as_expr();matrix[b,a]=-matrix[a,b]
    @lru_cache(None)
    def pf(ids):
        if not ids:return base.one
        return sum(((-1)**(j+1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),base.zero)
    generators={}
    for ids in combinations(range(12),8):
        pp=pf(ids)
        if pp:pp=pp.monic();generators[tuple(pp.terms())]=pp
    qs=[s.sympify(q,locals=dict(zip('abcd',Y)))for q in rec['quadrics']];frame=s.Matrix.hstack(*list(map(tensor_quad,qs)),*[s.I*w for w in wedges]);assert frame.shape==(16,12)
    gw=rec.get('generator_weights') or {'simple3_lambda1':[(2,0,0),(0,2,0),(0,0,1),(1,1,0)],'simple3_lambda2':[(2,0),(0,2),(0,2),(1,1)],'simple3_lambda3':[(1,),(1,),(1,),(1,)],'fat3squarezero_lambda_rank1':[(1,0,0),(0,1,0),(0,0,1),(0,1,0)],'fat3squarezero_lambda_rank2':[(1,0),(0,1),(0,1),(0,1)]}.get(name);width=len(gw[0]);fw=[]
    for q in qs:
        chars={tuple(sum(ex[j]*gw[j][k]for j in range(4))for k in range(width))for ex in s.Poly(q,*Y).monoms()};assert len(chars)==1;fw.append(next(iter(chars)))
    fw +=[tuple(a+b for a,b in zip(gw[i],gw[j]))for i,j in combinations(range(4),2)];weights=[]
    for k in range(15):
        chars={tuple(a+b for a,b in zip(fw[pairs[j][0]],fw[pairs[j][1]]))for j in range(66)if N[j,k]};assert len(chars)==1;weights.append(next(iter(chars)))
    if verify_kernel:
        words=list(product(range(4),repeat=4));lookup={w:j for j,w in enumerate(words)};tensors=s.Matrix.hstack(*[s.kronecker_product(frame[:,a],frame[:,b])-s.kronecker_product(frame[:,b],frame[:,a])for a,b in pairs]);M=s.Matrix([[s.expand(tensors[j,k]+s.I*tensors[lookup[w[1:]+w[:1]],k])for k in range(66)]for j,w in enumerate(words)]);assert M*N==s.zeros(256,15);assert len(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1])==51
    return {'ring':base,'variables':variables,'symbols':symbols,'kernel':N,'free_pairs':[pairs[j]for j in free],'matrix':matrix,'frame':frame,'generators':list(generators.values()),'pfaffian':pf(tuple(range(6))),'bordered_generators':[pf(tuple(range(6))+(a,b))for a,b in combinations(range(6,12),2)],'weights':weights}
