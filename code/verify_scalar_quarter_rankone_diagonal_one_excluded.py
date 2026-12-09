"""Exclude the entire traceful diagonal D1 type, including both exceptional roots."""
import json,math,hashlib,itertools
from pathlib import Path
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
import verify_scalar_quarter_rankone_traceful_squared_exception_reduction as parent
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_diagonal_one_excluded';R=parent.R;q=R.gens[-1];u=parent.u;N=parent.N;normalize=parent.normalize;v=R.gens;g=q*q+8*q+8
assert parent.report['status']=='PASS'
D=native_pfaffians(N,(u,),());ctx=D['context'];P=D['SS'];C=D['C'];pf=D['pfaffian'];zero=ctx.constant(0);B=[[zero for j in range(6)] for i in range(6)]
for i,j in itertools.combinations(range(6),2):B[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6) if k not in [i,j]));B[j][i]=-B[i][j]
assert all(sum((C[i][k]*B[k][j] for k in range(6)),zero)==(P if i==j else zero) for i in range(6) for j in range(6))
def reducep(pp):return pp.compose(v[1],R.one).rem(g)
sources=[reducep(normalize(pf(tuple(range(6))+(j,k)))) for j,k in itertools.combinations(range(6,12),2)];sources=[pp for pp in sources if pp]
square_targets=[]
for i in range(6,12):
 for j in [0,2]:
  pp=sum((C[i][k]*B[k][j] for k in range(6)),zero);square_targets.append(reducep(normalize(pp)) if pp else R.zero)
P0=reducep(normalize(P));sat=reducep(q*(q+1)*(q+2)*P0)
def fmt(pp):
 den=math.lcm(*[int(co.denominator) for co in pp.values()]);return str(pp*den)
script='ring scalarQuarterRing=0,(v0,v2,v3,v4,v6,v7,v9,v10,u,h),dp;\nideal I='+','.join(fmt(pp) for pp in sources)+','+str(g)+',h*('+fmt(sat)+')-1;\n'
script+='ideal G=slimgb(I);ideal RI=reduce(I,G);for(int i=1;i<=ncols(RI);i++){if(RI[i]!=0){ERROR("Originalsource");}}ideal T='+','.join(fmt(pp) if pp else '0' for pp in square_targets)+';ideal RT=reduce(T,G);for(int j=1;j<=ncols(RT);j++){if(RT[j]!=0){ERROR("Actualsquaretarget");}}print("DIAGONAL_ONE_EXCEPTION_ACTUAL_SQUARE_QQ_PASS");quit;\n'
record=replay(script,'both_exceptional_roots_actual_squares_QQ',SLUG,'DIAGONAL_ONE_EXCEPTION_ACTUAL_SQUARE_QQ_PASS',timeout=60)
from verify_cy_three_commutators_reduction import tensor_quad
import sympy as s
a,b,c,d=parent.Y
for sign in [-1,1]:
 vec=s.Matrix([1,sign*s.I,0,0]);assert tensor_quad(sign*2*s.I*a*b-(b*b-a*a))==s.kronecker_product(vec,vec)
report={'status':'PASS','scope':'ENTIRE D1 diagonal projection type U0minus+<c²+t*d²+a²>, t!=0,+/-1, scalar +/-i,c0; no natural symmetry hypothesis.',
 'conclusion':'No AS4 objects exist. The global QQ reductions force t²+6t+1=0,v1=1,v5=v8=v11=0. On both exceptional roots, original fifteen SS-bordered Pfaffians force actual (a+i*b)² and(a-i*b)² relations. The established finite quadratic-dual necessity excludes them.',
 'global_reduction_certificate':'certificates/scalar_quarter_rankone_traceful_squared_exception_reduction_certificate.json','exception_polynomial':'u²+8u+8, u=t-1','source_border_count':len(sources),'strict_QQ_exception_replay':record,
 'parameter_reduction':'Only polynomial remainder by the already-proved monic exceptional equation; no division by extra parameter factor. Every discarded source/target content is an independently verified QQ unit times powers of u,u+1,u+2.',
 'square_targets':'All12bottomentries(C_KS*B) incolumns0/2 checked zero; C_SS*B=P*I checked inoriginal polynomialring. Symmetric columns ab,b²-a² are actual relations, not just projections.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','global_classification':'OPEN;otherpencils/rankdrops/onepoint/fatdouble/empty/audits remain'}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE D1 DIAGONAL TYPE EXCLUDED WITHOUT SYMMETRY HYPOTHESIS',flush=True)
