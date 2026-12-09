"""Exact original Pfaffian coefficient modules over Q[xi^+-1,eta^+-1].

Rebuild the full original kernel and all Pfaffians. Replay polynomial identities,
Laurent-unit elimination and two finite Bezout identities; no CAS is invoked.
This certifies coefficient row modules, not candidate completeness.
"""
from pathlib import Path
import json,gzip,hashlib,time,sys,sympy as s
from flint import fmpq,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_laurent_parameter_polynomial import LaurentParameterPolynomialSpace
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['proved_cubic_input','witness_bundle']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
cubic_literal=json.loads((ROOT/literal['proved_cubic_input']).read_text())
for key in ['uniform_kernel_dependency','witness_stream']:assert hashlib.sha256((ROOT/cubic_literal[key]).read_bytes()).hexdigest()==cubic_literal[key+'_sha256']
with gzip.open(ROOT/literal['witness_bundle'],'rt')as stream:witness=json.load(stream)
x,y,u,w,xi,eta=s.symbols('x y u w xi eta',real=True);params=[x,y,u,w];chart=next(c for c in json.loads((ROOT/cubic_literal['uniform_kernel_dependency']).read_text())['charts']if c['chart']=='v_one');original=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:xi/y,u:1,w:0})for c in row]for row in chart['polynomial_kernel']]);N=s.zeros(66,12);ell=cubic_literal['original_coordinate_weights_ell'];weights=cubic_literal['frame_weights']
for row,(a,b)in enumerate(PAIRS):
 for j in range(12):
  co=s.expand(original[row,j]*y**(weights[a]+weights[b]-6+ell[j]));answer=0
  for term in s.Add.make_args(co):
   if not term:continue
   power=int(term.as_powers_dict().get(y,0));assert power%3==0;answer+=term/y**power*eta**(power//3)
  N[row,j]=s.cancel(answer);assert s.cancel(N[row,j].subs(eta,y**3)-co)==0
T=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in cubic_literal['compact_change']]);assert s.cancel(T.det())==1 and list(T[11,:])==[s.Integer(0)]*11+[s.Integer(1)]
for co in T:s.Poly(co,xi,domain=s.QQ)
N=(N*T).applyfunc(s.cancel);native=native_pfaffians(N,(xi,eta),(eta,));assert native['unit_denominator_exponents']==[0,1];ctx=native['context'];g=ctx.gens();raw=[p for ix,p in native['sources']];space=LaurentParameterPolynomialSpace(ctx,12);L=space.element;zero=space.zero;one=space.one;decode=space.from_record
rsource=[];fsource=[];normal=[]
for p in raw:
 r=ctx.from_dict({m:c for m,c in p.to_dict().items()if m[11]==0});assert r;ep=int(min(m[-1]for m in r.to_dict()));r=r//g[-1]**ep;lc=r.leading_coefficient();normal.append((ep,lc));rsource.append(r/lc)
K=max(ep for ep,lc in normal)
for p,(ep,lc)in zip(raw,normal):fsource.append(p*g[-1]**(K-ep)/lc)
zdata=witness['zero_module'];assert zdata['source_common_eta_power']==K;assert zdata['source_normalizations']==[[ep,str(lc)]for ep,lc in normal];R=[];F=[];piv0=[tuple(m)for m in zdata['basis_pivots']]
def scalar(record):
 value=decode(record);assert value.parameter_only();return value
for j,node in enumerate(zdata['basis_DAG']):
 i=node['source'];assert 0<=i<495;r=L(rsource[i]);f=L(fsource[i])
 for k,record in node['reductions']:
  assert 0<=k<j;q=scalar(record);r=r-q*R[k];f=f-q*F[k]
 scale=scalar(node['unit_normalization']);assert scale.unit();r=r*scale;f=f*scale;reference=r.groups();assert not(reference[piv0[j]]-one)and all(not reference.get(m,zero)for m in piv0[:j]);assert sum(piv0[j])==4 and piv0[j][11]==0
 fzero=L(ctx.from_dict({m:c for m,c in f.p.to_dict().items()if m[11]==0}),f.x,f.e);assert not(fzero-r*L(g[-1]**K));R.append(r);F.append(f)
 if j%100==0:print('ORIGINAL_LAURENT_ZERO_MODULE_BASIS_PASS',j,time.monotonic()-start,flush=True)
assert len(R)==len(F)==len(piv0)==464
new_cubes=[];zero_sources=set()
for rec in zdata['necessary_equations']:
 i=rec['source'];zero_sources.add(i);r=L(rsource[i]);f=L(fsource[i])
 for k,record in rec['reductions']:q=scalar(record);r=r-q*R[k];f=f-q*F[k]
 assert not r;q=fmpq_mpoly(rec['divided_equation'],ctx);sv=rec['u11_valuation'];assert sv>=1;expected=L(fmpq(rec['rational_leading_coefficient'])*g[11]**sv*q,rec['full_lift_xi_shift'],rec['full_lift_eta_shift']);assert not(f-expected);new_cubes.append(L(g[11]**(sv-1)*q))
assert len(new_cubes)==27
four_cubes=[];four_sources=set()
for rec in witness['remaining4_sources']:
 i=rec['source'];four_sources.add(i);r=L(rsource[i]);f=L(fsource[i])
 for k,record in rec['reductions']:q=scalar(record);r=r-q*R[k];f=f-q*F[k]
 assert not r
 if f:assert all(m[11]>=1 for m in f.p.to_dict());four_cubes.append(L(f.p//g[11],f.x,f.e))
source_basis={rec['source']for rec in zdata['basis_DAG']};assert len(source_basis)==464 and len(zero_sources)==27 and len(four_sources)==4;assert not(source_basis&zero_sources or source_basis&four_sources or zero_sources&four_sources);assert source_basis|zero_sources|four_sources==set(range(495));print('ALL495_ORIGINAL_ZERO_MODULE_SOURCES_COVERED',time.monotonic()-start,flush=True)
old_cubes=[]
with gzip.open(ROOT/cubic_literal['witness_stream'],'rt')as stream:
 for rec in map(json.loads,stream):
  answer=ctx.constant(0)
  for h,co in rec['relation_witness']:
   i,k=divmod(h,6);a,b=cubic_literal['source_parameter_multipliers'][k];ep,lc=normal[i];answer+=fmpq(co)/lc*g[-2]**a*g[-1]**(K-ep+b)*raw[i]
  q=fmpq_mpoly(rec['divided_equation'],ctx);assert rec['u11_valuation']==1 and rec['cleared_eta_exponent']==K;assert answer==fmpq(rec['removed_rational_leading_coefficient'])*g[-1]**rec['removed_eta_power']*g[11]*q;old_cubes.append(L(q))
assert len(old_cubes)==54
B=[];piv3=[tuple(m)for m in witness['cubic15_module']['pivots']]
def cubic_source_remainder(source,reductions):
 r=old_cubes[source]
 for j,record in reductions:
  assert 0<=j<len(B);q=scalar(record);r=r-q*B[j]
 return r
for j,node in enumerate(witness['cubic15_module']['basis_DAG']):
 if node.get('origin')=='verified_Bezout_column_unit':
  r=zero
  for part in node['pending_source_combinations']:r=r+scalar(part['coefficient'])*cubic_source_remainder(part['source'],part['source_reductions'])
 else:
  r=cubic_source_remainder(node['source'],node['reductions']);scale=scalar(node['unit_normalization']);assert scale.unit();r=r*scale
 assert not(r-decode(witness['expected_cubic15_rows'][j]));reference=r.groups();assert not(reference[piv3[j]]-one)and all(not reference.get(m,zero)for m in piv3[:j]);B.append(r)
assert len(B)==15
rankone=witness['rank_one_completion'];C=decode(rankone['primitive_row']);assert C and all(sum(m[:12])==3 for m in C.p.to_dict());remainder_rows=[];factors=[]
for rec in rankone['factorization_witnesses']:
 r=cubic_source_remainder(rec['source'],rec['reductions']);a=scalar(rec['scalar']);assert not(r-a*C);remainder_rows.append(r);factors.append(a)
unit_record=witness['scalar_Bezout'];assert not(decode(unit_record['coefficient_ideal_generator'])-one);assert not(sum((scalar(q)*factors[i]for i,q in unit_record['factor_witness']),zero)-one);assert not(sum((scalar(q)*remainder_rows[i]for i,q in unit_record['factor_witness']),zero)-C)
functional=witness['functional_Bezout'];assert not(decode(functional['unit']['coefficient_ideal_generator'])-one);functional_weights=[(tuple(functional['monomials'][i]),scalar(q))for i,q in functional['unit']['factor_witness']];assert not(sum((q*C.coefficient(m)for m,q in functional_weights),zero)-one);assert all(not C.coefficient(m)for m in piv3);B.append(C)
def value(row,index):
 if index<15:return row.coefficient(piv3[index])
 return sum((q*row.coefficient(m)for m,q in functional_weights),zero)
def in_cubic_module(row):
 for j in range(16):
  a=value(row,j)
  if a:row=row-a*B[j]
 assert not row
for row in old_cubes+new_cubes+four_cubes:in_cubic_module(row)
print('GLOBAL16_CUBIC_MODULE_AND_ALL_FULL_SOURCE_RESIDUALS_PASS',time.monotonic()-start,flush=True)
# F/eta^K projects to R; S*B has zero S-free projection and a unit-triangular
# 16-column coefficient-functional block. These are a direct 464+16 basis.
assert all(not(value(B[i],i)-one)and all(not value(B[i],j)for j in range(i))for i in range(16))
report={'status':'PASS_GLOBAL_ORIGINAL_PFAFFIAN_COEFFICIENT_MODULES_464_16_480','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_kernel_descent_identities':792,'original_Pfaffians_rebuilt':495,'zero_restriction_module_rank':464,'full_module_rank':480,'cubic_restriction_kernel_rank':16,'all495sources_covered':True,'all54_original_S_times_cubic_Pfaffian_identities':True,'all27_full_syzygy_image_cubics_covered':True,'remaining4_full_source_residuals_covered':True,'basis_pivot_block':'unit upper triangular; the final cubic direction uses a verified parameter-dependent coefficient functional','only_inverted_parameters':['xi','eta'],'P_or_u11_inverted_in_module_statement':False,'specialization':'Coefficient ranks464,16,480 hold at every characteristic-zero closed base point with xi*eta nonzero.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['These are coefficient row modules in fixed compact degrees, not a claim that the full polynomial ideal has finite rank.','Only the degree-three module {q:S*q lies in the degree-four Pfaffian coefficient module} is identified; higher saturation and candidate completeness remain open.','The x=0 and y=0 axes are handled by separate existing classification theorems.','Original general nonzero-chart coverage and global AS4 classification, independent audit and novelty research remain open.'],'seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'])
