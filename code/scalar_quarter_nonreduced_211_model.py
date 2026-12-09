"""Primitive complete cyclic kernel and principal Pfaffians for the2+1+1 projection."""
import json
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K as wedges
ROOT=Path(__file__).resolve().parents[1]

def build_model(verify_kernel=False,name="curvilinear211"):
    assert name in ("curvilinear211","curvilinear22","noncurvilinear31","curvilinear31","curvilinear4","fat4_edim2_gor","fat4_edim2_nongor","fat4_edim2_splitgor","planar_fat4_gor","planar_curvilinear4","planar_curvilinear31","planar_double22","planar_double211","planar_simple4")
    special_records={"planar_curvilinear4":"scalar_quarter_planar_curvilinear4_kernel.json","planar_fat4_gor":"scalar_quarter_planar_fat4_gor_kernel.json","fat4_edim2_splitgor":"scalar_quarter_fat4_split_gor_kernel.json"}
    if name in special_records:
        rec=json.loads((ROOT/'research_inputs'/special_records[name]).read_text())
    elif name in ('planar_curvilinear31','planar_double22','planar_double211','planar_simple4'):
        rec=next(r for r in json.loads((ROOT/'research_inputs/scalar_quarter_planar_four_projection_kernels.json').read_text())if r['name']==name)
    else:
        rec=next(r for r in json.loads((ROOT/'research_inputs/scalar_quarter_finite_four_projection_kernels.json').read_text())if r['name']==name)
    original=s.Matrix([[s.Rational(c)for c in row]for row in rec['kernel']]);assert original.shape==(66,18)
    free=original.T.rref()[1];kernel=original*original[list(free),:].inv();assert kernel[list(free),:]==s.eye(18)
    symbols=s.symbols('v:18');base,*variables=ring(list(symbols),s.QQ);pairs=list(combinations(range(12),2));C=[[base.zero for _ in range(12)]for _ in range(12)];matrix=s.zeros(12)
    for j,(a,b)in enumerate(pairs):
        pol=sum((base.domain.from_sympy(kernel[j,k])*variables[k]for k in range(18)),base.zero);C[a][b]=pol;C[b][a]=-pol;matrix[a,b]=pol.as_expr();matrix[b,a]=-matrix[a,b]
    @lru_cache(None)
    def pf(ids):
        if not ids:return base.one
        return sum(((-1)**(j+1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),base.zero)
    generators={}
    for ids in combinations(range(12),8):
        pol=pf(ids)
        if pol:pol=pol.monic();generators[tuple(pol.terms())]=pol
    expected_counts={"curvilinear211":495,"curvilinear22":494,"noncurvilinear31":386,"curvilinear31":494,"curvilinear4":490,"fat4_edim2_gor":446,"fat4_edim2_nongor":373,"fat4_edim2_splitgor":446,"planar_fat4_gor":356,"planar_curvilinear4":451,"planar_curvilinear31":454,"planar_double22":448,"planar_double211":458,"planar_simple4":459}
    if name in expected_counts:assert len(generators)==expected_counts[name]
    qs=[s.sympify(q,locals=dict(zip('abcd',Y)))for q in rec['quadrics']];frame=s.Matrix.hstack(*list(map(tensor_quad,qs)),*[s.I*w for w in wedges])
    generator_weights=([(1,0,0),(0,1,0),(-1,2,0),(0,0,1)]if name in('curvilinear31','planar_curvilinear4','planar_curvilinear31')else[(1,0),(0,1),(-1,2),(-2,3)]if name=='curvilinear4'else[tuple(int(i==j)for i in range(4))for j in range(4)])
    if name=="planar_double211":generator_weights=[(1,0,0),(0,1,0),(0,1,0),(0,0,1)]
    if name=="planar_simple4":generator_weights=[(1,0),(1,0),(1,0),(0,1)]
    if name=="fat4_edim2_splitgor":generator_weights=[(1,0,0),(0,1,0),(0,0,1),(-1,1,1)]
    if name=="fat4_edim2_gor":generator_weights=[(1,0),(0,1),(0,1),(-1,2)]
    if name=="fat4_edim2_nongor":generator_weights=[(1,0,0),(0,1,0),(0,0,1),(-1,0,2)]
    width=len(generator_weights[0]);frame_weights=[]
    for q in qs:
        characters={tuple(sum(ex[j]*generator_weights[j][k]for j in range(4))for k in range(width))for ex in s.Poly(q,*Y).monoms()};assert len(characters)==1;frame_weights.append(next(iter(characters)))
    frame_weights +=[tuple(a+b for a,b in zip(generator_weights[i],generator_weights[j]))for i,j in combinations(range(4),2)];weights=[]
    for k in range(18):
        ww={tuple(a+b for a,b in zip(frame_weights[pairs[j][0]],frame_weights[pairs[j][1]]))for j in range(66)if kernel[j,k]};assert len(ww)==1;weights.append(next(iter(ww)))
    if verify_kernel:
        words=list(__import__('itertools').product(range(4),repeat=4));lookup={w:j for j,w in enumerate(words)};tensors=s.Matrix.hstack(*[s.kronecker_product(frame[:,a],frame[:,b])-s.kronecker_product(frame[:,b],frame[:,a])for a,b in pairs]);constraint=s.Matrix([[s.expand(tensors[j,k]+s.I*tensors[lookup[w[1:]+w[:1]],k])for k in range(66)]for j,w in enumerate(words)]);assert constraint*kernel==s.zeros(256,18)
        assert len(DomainMatrix.from_Matrix(constraint).convert_to(s.QQ_I).rref()[1])==48
    return {'ring':base,'variables':variables,'symbols':symbols,'kernel':kernel,'free_pairs':[pairs[j]for j in free],'matrix':matrix,'frame':frame,'generators':list(generators.values()),'pfaffian':pf(tuple(range(6))),'weights':weights}
