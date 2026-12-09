"""Entire D0: nonsymmetric rank-six candidates have actual square relations."""
import json,hashlib
from pathlib import Path
import sympy as s
from flint import fmpq_poly
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_known_unit_polynomial_rows import primitive_with_unit_ratio
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_diagonal_complete';t=s.Symbol('t',real=True);u=s.Symbol('u',real=True);a,b,c,d=Y
original=reconstruct_unit_kernel([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+t*d*d],(t,),(t,));free=[0,2,3,4,10,11,12,13,14,15,16,20];field=s.QQ.frac_field(t);minor=DomainMatrix.from_Matrix(original['kernel'][free,:]).convert_to(field);det=s.factor(minor.det().as_expr());assert field.from_sympy(det)==field.from_sympy(-16384*(t+1))
NN=(original['kernel']*minor.inv().to_Matrix()).applyfunc(s.cancel);assert NN[free,:]==s.eye(12);assert (NN*original['kernel'][free,:]-original['kernel']).applyfunc(s.cancel)==s.zeros(66,12)
N=(NN*t*(t+1)).applyfunc(s.cancel).subs(t,u+1);assert all(s.fraction(co)[1].is_number for co in N);
import math,itertools
from scalar_quarter_nonreduced_211_cas import replay
from scalar_quarter_fixed_projection_kernel import reconstruct
R,*_=ring(list(s.symbols('v:12'))+[u],s.QQ);q=R.gens[-1]
def group(pp):
 dd={}
 for mon,co in pp.to_dict().items():dd.setdefault(tuple(int(e) for e in mon[:12]),{})[int(mon[12])]=co
 out={}
 for wm,cc in dd.items():
  coefficients=[0]*(max(cc)+1)
  for e,co in cc.items():coefficients[e]=co
  out[wm]=fmpq_poly(coefficients)
 return out

def normalize(pp):
 row,ratio=primitive_with_unit_ratio(group(pp));dd={}
 for wm,pp in row.items():
  for e,co in enumerate(pp):
   if co:dd[wm+(int(e),)]=s.QQ.convert(co)
 return R.from_dict(dd)

# Reuse the proved global two-coordinate theorem; verify it afresh.
import verify_scalar_quarter_rankone_diagonal_two_even_reduction as prior
assert prior.report['status']=='PASS'
for j in [4,6]:N[:,j]=s.zeros(66,1)
D=native_pfaffians(N,(u,),());g=D['context'].gens();sw=[2,1,2,1,1,0,2,1,1,1,1,0];ee=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1];vw=[sw[PAIRS[j][0]]+sw[PAIRS[j][1]] for j in free];ve=[ee[PAIRS[j][0]]*ee[PAIRS[j][1]] for j in free];pe=s.prod(ee[:6]);pdeg=sum(sw[:6]);cross=list(itertools.product([0,1,9,11],[3,7,10]));desired={(pdeg+vw[j]+vw[k],pe*ve[j]*ve[k]) for j,k in cross};raw=[]
for row,(i,j) in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert sw[i]+sw[j]==vw[col] and ee[i]*ee[j]==ve[col]
for ix,pp in D['sources']:
 if not pp:continue
 degree=sum(sw[j] for j in ix);char=s.prod(ee[j] for j in ix)
 for j in range(12):
  if j not in [4,6] and (degree+vw[j],char*ve[j]) in desired:raw.append(normalize(pp*g[j]))
sources=[pp*q**e for e in range(2) for pp in raw];labels=[[9,3,0],[9,7,1],[9,10,0],[11,3,0],[11,7,1],[11,10,0]];targets=[normalize(D['SS']*g[j]*g[k])*(q+2)**e for j,k,e in labels]
witness=ROOT/'research_inputs/scalar_quarter_rankone_diagonal_complete_cross_witness.json';verify_polynomial_span(sources,targets,json.loads(witness.read_text()));print('DIAGONAL_SIX_GLOBAL_PRODUCT_IDENTITIES_QQ_PASS',flush=True)
# Some middle coordinate nonzero forces v9=v11=0. Three homogeneous flags cover it.
for j in [9,11]:N[:,j]=s.zeros(66,1)
D=native_pfaffians(N,(u,),());ctx=D['context'];P=D['SS'];C=D['C'];pf=D['pfaffian'];zero=ctx.constant(0);B=[[zero for j in range(6)] for i in range(6)]
for i,j in itertools.combinations(range(6),2):B[i][j]=(-1)**(i+j)*pf(tuple(k for k in range(6) if k not in [i,j]));B[j][i]=-B[i][j]
assert all(sum((C[i][k]*B[k][j] for k in range(6)),zero)==(P if i==j else zero) for i in range(6) for j in range(6))
square_targets=[normalize(pp) if pp else R.zero for pp in [sum((C[i][k]*B[k][j] for k in range(6)),zero) for i in range(6,12) for j in [0,2]]]
raw={}
for ix,pp in D['sources']:
 if pp:
  qq=normalize(pp);raw[str(qq/next(iter(qq.values())))]=qq
P0=normalize(P);h=s.Symbol('h');variables=[s.Symbol('v'+str(j)) for j in [0,1,2,3,5,7,8,10]]+[u,h]
def fmt(pp):
 den=math.lcm(*[int(co.denominator) for co in pp.values()]);return str(pp*den)
records=[]
for chart in range(3):
 extra=['v3-1'] if chart==0 else ['v3','v7-1'] if chart==1 else ['v3','v7','v10-1'];script='ring scalarQuarterRing=0,('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(fmt(pp) for pp in raw.values())+','+','.join(extra)+',h*u*(u+1)*(u+2)*('+fmt(P0)+')-1;\n'
 script+='ideal G=slimgb(I);ideal RI=reduce(I,G);for(int i=1;i<=ncols(RI);i++){if(RI[i]!=0){ERROR("Originalsource");}}\n'
 if chart:script+='if(reduce(poly(1),G)!=0){ERROR("Expectedunit");}\n'
 script+='ideal T='+','.join(fmt(pp) if pp else '0' for pp in square_targets)+';ideal RT=reduce(T,G);for(int j=1;j<=ncols(RT);j++){if(RT[j]!=0){ERROR("Actualsquaretarget");}}print("DIAGONAL_RESIDUAL_ACTUAL_SQUARE_QQ_PASS");quit;\n'
 records.append(replay(script,'residual_flag_'+str(chart),SLUG,'DIAGONAL_RESIDUAL_ACTUAL_SQUARE_QQ_PASS',timeout=60))
# Symmetric columns 0 and 2 are actual relations, hence both (a +/- i*b)^2.
from verify_cy_three_commutators_reduction import tensor_quad
for sign in [-1,1]:
 vec=s.Matrix([1,sign*s.I,0,0]);assert tensor_quad(sign*2*s.I*a*b-(b*b-a*a))==s.kronecker_product(vec,vec)
fchar=[1,-1,1,-1,-1,1,1,-1,-1,-1,-1,1];vc=[fchar[PAIRS[j][0]]*fchar[PAIRS[j][1]] for j in free];assert [j for j in range(12) if vc[j]==1]==[3,4,6,7,10]
for row,(i,j) in enumerate(PAIRS):
 for col in range(12):
  if NN[row,col]:assert fchar[i]*fchar[j]==vc[col]
report={'status':'PASS','scope':'ENTIRE diagonal D0 projection type, without natural F0 lift hypothesis; all t!=0,+/-1 and both geometric parameter charts.',
 'conclusion':'Every AS4 candidate has all five F0-even coordinates zero. Non-F0 rank-six candidates have actual square relations, so are excluded by the established finite quadratic-dual necessity. Thus the prior main/boundary families exhaust D0, with their full isomorphism and automorphism classifications.',
 'compact_free_rows':free,'prior_two_coordinate_certificate':'certificates/scalar_quarter_rankone_diagonal_two_even_reduction_certificate.json','cross_witness':str(witness.relative_to(ROOT)),'cross_witness_sha256':hashlib.sha256(witness.read_bytes()).hexdigest(),'cross_source_count':len(sources),'six_product_labels':labels,'residual_strict_QQ_replays':records,
 'actual_square_argument':'CSS*B=P*I checked in original polynomial ring; all twelve bottom(C*B) entries in columns0/2 reduce tozero in every residual chart. Thus the actual relation graph contains ab and b²-a², hence (a+i*b)² and (a-i*b)². No domain hypothesis used.',
 'global_classification':'OPEN;D1,otherpencils/rankdrops/onepoint/fatdouble/empty/audits remain','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched'}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE D0 CLASSIFICATION WITHOUT SYMMETRY HYPOTHESIS',flush=True)
