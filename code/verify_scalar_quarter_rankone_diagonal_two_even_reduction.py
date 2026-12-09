"""Two global necessary coordinates in D0, without any sign automorphism hypothesis."""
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
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_diagonal_two_even_reduction';t=s.Symbol('t',real=True);u=s.Symbol('u',real=True);a,b,c,d=Y
original=reconstruct_unit_kernel([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+t*d*d],(t,),(t,));free=[0,2,3,4,10,11,12,13,14,15,16,20];field=s.QQ.frac_field(t);minor=DomainMatrix.from_Matrix(original['kernel'][free,:]).convert_to(field);det=s.factor(minor.det().as_expr());assert field.from_sympy(det)==field.from_sympy(-16384*(t+1))
NN=(original['kernel']*minor.inv().to_Matrix()).applyfunc(s.cancel);assert NN[free,:]==s.eye(12);assert (NN*original['kernel'][free,:]-original['kernel']).applyfunc(s.cancel)==s.zeros(66,12)
N=(NN*t*(t+1)).applyfunc(s.cancel).subs(t,u+1);assert all(s.fraction(co)[1].is_number for co in N);native=native_pfaffians(N,(u,),());g=native['context'].gens();sw=[2,1,2,1,1,0,2,1,1,1,1,0];ee=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1];vw=[sw[PAIRS[j][0]]+sw[PAIRS[j][1]] for j in free];ve=[ee[PAIRS[j][0]]*ee[PAIRS[j][1]] for j in free];pe=s.prod(ee[:6]);raw=[]
for row,(j,k) in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert sw[j]+sw[k]==vw[col] and ee[j]*ee[k]==ve[col]
for ix,pp in native['sources']:
 if not pp:continue
 degree=sum(sw[j] for j in ix);char=s.prod(ee[j] for j in ix)
 for j in range(12):
  if degree+vw[j]==11 and char*ve[j]==pe:raw.append(pp*g[j])
assert len(raw)==865;indices=[j for j in range(12) if vw[j]==2];assert indices==[3,4,6,7,10];R,*_=ring(list(s.symbols('v:12'))+[u],s.QQ)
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
 return R.from_dict(dd),ratio
ss=[normalize(pp) for pp in raw];tt=[normalize(native['SS']*g[j]**2) for j in indices];sources=[pp*R.gens[12]**degree for degree in range(2) for pp,ratio in ss];target_indices=[1,2];targets=[tt[j][0]*(R.gens[12]+1)*(R.gens[12]+2) for j in target_indices]
witness_path=ROOT/'research_inputs/scalar_quarter_rankone_diagonal_two_even_span_witness.json';verify_polynomial_span(sources,targets,json.loads(witness_path.read_text()));print('DIAGONAL_TWO_EVEN_ORIGINAL_GLOBAL_QQ_IDENTITIES_PASS',flush=True)
assert [indices[j] for j in target_indices]==[4,6]
assert all(vw[j]==2 and ve[j]==1 for j in [4,6])
report={'status':'PASS','scope':'ENTIRE D0 projection family U0minus+<c²+t*d²>, t!=0,+/-1;NOF0-lifting/symmetryassumption.',
 'conclusion':'Everyrank-sixcycliccandidatehasv4=v6=0inthiscompacteigenbasis. BothareE-even/F0-evenquarticcoordinates;otherthreeF0-evencoordinatesNOTprovedzero.',
 'full_kernel_dimension':12,'compact_free_rows':free,'compact_basis_minor':str(det),'unit_parameter_domain':'t(t-1)(t+1)!=0,u=t-1',
 'native_basis_scaling':'t(t+1),globallyinvertibleonthedeclaredD0domain. Originalfullkernel/bothcycles/freeIandcompletebasischangeverified.',
 'source_count':len(sources),'original_normalized_row_count':len(raw),'target_old_coordinates':[4,6],
 'QQ_witness':str(witness_path.relative_to(ROOT)),'QQ_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),
 'source_unit_normalizations':[ratio for pp,ratio in ss],'target_unit_normalizations':[tt[j][1] for j in target_indices],
 'exact_identity_argument':'Both t(t+1)*normalized(P*vi²) are original QQ polynomial combinations of normalized(viPf)*u^degree0/1. Every source/target normalization ratio independently verified as a QQconstant times powers ofu,u+1,u+2. Punitandallknownparameterunitsforcevi²=0,thusvi=0.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['OnlytwooffiveF0-evencoordinatesforced;nofullD0symmetry/classificationclaim.','D1,otherpencils/rankdrops/onepoint/fatdouble/empty/globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS TWO_GLOBAL_D0_COORDINATES_WITHOUT_SYMMETRY_HYPOTHESIS',flush=True)
