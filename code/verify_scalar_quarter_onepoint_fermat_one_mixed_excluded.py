"""All four parameters with exactly one of the ABC mixed graph coefficients active."""
import hashlib,json
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_cas import necessary_chart
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_onepoint_fermat_one_mixed_excluded'
a,b,c,d=Y
# Normalize A=1. For one or two active DEF coordinates, all active characters are independent.
characterA=s.Matrix([[-1,1,1]])
characters=[s.Matrix([[0,0,1]]),s.Matrix([[1,0,0]]),s.Matrix([[0,1,0]])]
finite=[]
for dd,ee,ff in product([0,1],repeat=3):
    support=[dd,ee,ff]
    if sum(support) not in [1,2]:continue
    M=characterA
    for j,value in enumerate(support):
        if value:M=M.col_join(characters[j])
    assert M.rank()==1+sum(support)
    data=reconstruct([a*b+c*d,a*c+dd*c*d,a*d+ee*b*d+ff*c*d,b*b,c*c,d*d],bordered=False)
    record=necessary_chart(data,{},[],'finite_'+''.join(map(str,support)),SLUG,'ONE_MIXED_FINITE_UNIT_PASS',unit=True,timeout=120)
    record['DEF_support']=support;finite.append(record)
x=s.Symbol('x',real=True)
# The determinant is one: A=D=E=1 and F=x!=0 covers the entire remaining torus chart.
assert characterA.col_join(characters[0]).col_join(characters[1]).det()==1
quad=[a*b+c*d,a*c+c*d,a*d+b*d+x*c*d,b*b,c*c,d*d]
data=reconstruct_unit_kernel(quad,[x],[x]);assert data['uniform_constraint_rank']==57 and data['kernel'].cols==9
print('uniform full curve kernel9,all x!=0,unit pivots only PASS',flush=True)
v=s.symbols('v:9');h=s.Symbol('h');field=s.QQ.frac_field(x);base,*vs=ring(v,field)
C=[[base.zero for j in range(12)] for k in range(12)]
for row,(j,k) in enumerate(PAIRS):
    co=sum((field.from_sympy(data['kernel'][row,n])*vs[n] for n in range(9)),base.zero);C[j][k]=co;C[k][j]=-co
@lru_cache(None)
def pf(ix):
    if not ix:return base.one
    return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),base.zero)
allvars=list(v)+[x,h]
def polynomial(expr):
    num,den=s.fraction(s.cancel(expr));assert s.Poly(den,x,domain=s.QQ).is_monomial
    return s.Poly(num,*allvars,domain=s.QQ).clear_denoms()[1].as_expr()
def fmt(expr):return s.sstr(polynomial(expr)).replace('**','^')
borders=[pf(tuple(range(6))+(j,k)) for j,k in combinations(range(6,12),2)]
SS=pf(tuple(range(6))).as_expr();ssnum=polynomial(SS)
# Raw Pfaffians are kept; no division by a parameter leading coefficient is made.
script='ring r=0,('+','.join(map(str,allvars))+'),dp;\nideal I='+','.join(fmt(p.as_expr()) for p in borders if p)+','+fmt(h*x*ssnum-1)+';\n'
script+='ideal G=slimgb(I);if(reduce(poly(1),G)!=0){ERROR("Unit control");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original equation");}}print("ONE_MIXED_WHOLE_CURVE_UNIT_PASS");quit;\n'
curve=replay(script,'whole_curve',SLUG,'ONE_MIXED_WHOLE_CURVE_UNIT_PASS',timeout=180)
path=ROOT/'certificates/scalar_quarter_onepoint_fermat_graph_blocks_excluded_certificate.json';assert json.loads(path.read_text())['status']=='PASS'
report={'status':'PASS','scope':'All Fermat-net graphs with exactly one of A,B,C nonzero,arbitrary D,E,F.',
 'conclusion':'No scalar +/-i,c0 AS-regular objects.',
 'normalization':'Permutation moves the active mixed coefficient to A;torus makes A=1. Six finite DEF supports with1/2active plus curve A=D=E=1,F=x!=0 cover all mixed cases;DEF0 is the earlier ABC block.',
 'finite_strict_QQ_unit_charts':finite,'whole_parameter_curve_strict_QQ_unit':curve,
 'uniform_curve_kernel_dimension':9,'uniform_curve_constraint_rank':57,'allowed_curve_units':['x'],
 'curve_rank_six_constraints':'15 raw bordered8Pfaffians+h*x*SSnum-1 in QQ[v0..v8,x,h],globalunit;no exceptional parameter values omitted.',
 'dependency_certificate':str(path.relative_to(ROOT)),'dependency_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Two or three mixed ABC coefficients active,other one-point projections and global classification remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS whole four-parameter one-mixed Fermat graph locus: six finite QQ units and all-values curve QQ unit',flush=True)
