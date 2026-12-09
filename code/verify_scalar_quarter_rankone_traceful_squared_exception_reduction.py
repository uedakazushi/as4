"""All D1 candidates reduce to the two conjugate exceptional parameter fibers."""
import json,math,hashlib
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y
from sympy.polys.matrices import DomainMatrix
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_traceful_squared_exception_reduction';t=s.Symbol('t',real=True);a,b,c,d=Y;data0=reconstruct_unit_kernel([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+t*d*d+a*a],(t,),(t,));free=[0,1,2,3,4,5,6,7,10,11,13,15];field=s.QQ.frac_field(t);minor=DomainMatrix.from_Matrix(data0['kernel'][free,:]).convert_to(field);assert s.factor(minor.det().as_expr())==16384/t**3
N=(data0['kernel']*minor.inv().to_Matrix()).applyfunc(s.cancel);assert N[free,:]==s.eye(12);assert (N*data0['kernel'][free,:]-data0['kernel']).applyfunc(s.cancel)==s.zeros(66,12);assert all(s.fraction(co)[1].is_number for co in N)

from flint import fmpq_poly
from sympy.polys.rings import ring
from scalar_quarter_known_unit_polynomial_rows import primitive_with_unit_ratio
from exact_polynomial_span import verify_polynomial_span
u=s.Symbol('u',real=True);N=N.subs(t,u+1);R,*_=ring(list(s.symbols('v:12'))+[u],s.QQ);q=R.gens[-1]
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


prior_path=ROOT/'certificates/scalar_quarter_rankone_traceful_squared_open_reduction_certificate.json';prior=json.loads(prior_path.read_text());assert prior['status']=='PASS'
# The prior theorem proves v5=v8=0 and v1!=0 on the whole D1 domain.
for j in [5,8]:N[:,j]=s.zeros(66,1)
D=native_pfaffians(N,(u,),());g=D['context'].gens();ee=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1];ve=[ee[PAIRS[j][0]]*ee[PAIRS[j][1]] for j in free];pe=s.prod(ee[:6]);assert ve==[1,-1,1,-1,-1,1,-1,1,1,-1,-1,1]
for row,(i,j) in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert ee[i]*ee[j]==ve[col]
def sources_for(desired,excluded,degree):
 raw=[]
 for ix,pp in D['sources']:
  if not pp:continue
  char=s.prod(ee[j] for j in ix)
  for j in range(12):
   if j not in excluded and char*ve[j] in desired:raw.append(normalize(pp*g[j]))
 return [pp*q**e for e in range(degree+1) for pp in raw]
witness_path=ROOT/'research_inputs/scalar_quarter_rankone_traceful_squared_exception_witness.json';witness=json.loads(witness_path.read_text());sources=sources_for({1},[5,8],1);labels=[[11,1,1],[11,4,0],[11,10,1]];targets=[normalize(D['SS']*g[j]*g[k])*(q+2)**e for j,k,e in labels];verify_polynomial_span(sources,targets,witness['products']);print('SQUARED_THREE_GLOBAL_CROSS_IDENTITIES_QQ_PASS',flush=True)
# P and v1 are units, so the first product implies v11=0.
N[:,11]=s.zeros(66,1);D=native_pfaffians(N,(u,),());g=D['context'].gens();sources=sources_for({pe},[5,8,11],3);annihilator=q*q+8*q+8;target=normalize(D['SS']*g[1]**2)*annihilator;verify_polynomial_span(sources,[target],witness['annihilator']);print('SQUARED_GLOBAL_PARAMETER_ANNIHILATOR_QQ_PASS',flush=True)
report={'status':'PASS','scope':'Entire D1 projection type U0minus+<c²+t*d²+a²>, t!=0,+/-1, no natural symmetry hypothesis.',
 'conclusion':'Every rank-six candidate has v1!=0,v5=v8=v11=0 and t²+6t+1=0. Normalize v1=1. Only the two conjugate exceptional fibers remain; this certificate alone does not exclude those fibers.',
 'full_uniform_kernel_dimension':12,'compact_free_rows':free,'compact_basis_minor':'16384/t³','known_parameter_units':'u,u+1,u+2, with u=t-1; D1 domain t!=0,+/-1',
 'product_labels':labels,'annihilator_in_u':'u²+8u+8','original_QQ_annihilator_source_count':len(sources),'witness':str(witness_path.relative_to(ROOT)),'witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),'prior_open_certificate':str(prior_path.relative_to(ROOT)),
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Exceptional fibers and whole AS classification remain to be excluded/classified independently.','Otherpencils/rankdrops/onepoint/fatdouble/empty/globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS WHOLE D1 REDUCED TO TWO CONJUGATE EXCEPTIONAL FIBERS',flush=True)
