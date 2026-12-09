"""Forty-nine independent second-colon cubics on the explicit D L C open.

Replay the fresh original kernel and all finite polynomial identities. No CAS,
sampling or scratch cache is used; only the listed parameter factors are units.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
from flint import fmpq,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['module_verifier','module_input','witness_bundle','arithmetic_helper']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
with gzip.open(ROOT/literal['witness_bundle'],'rt')as stream:witness=json.load(stream)
def decpivot(p):return tuple(p['monomial'])if p['kind']=='coordinate'else{'weights':[(tuple(m),decode(q))for m,q in p['weights']]}
def evaluate(row,pivot):
 if isinstance(pivot,tuple):return row.coefficient(pivot)
 return sum((q*row.coefficient(m)for m,q in pivot['weights']),zerolp)
cp=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules_certificate.json';previous=cp.read_bytes()
try:v=runpy.run_path(str(ROOT/literal['module_verifier']))
finally:cp.write_bytes(previous)
ctx=v['ctx'];g=ctx.gens();Laurent,zerolp,one,decode=make_DLC_Laurent_space(ctx);nn=v['native'];raw=[p for ix,p in nn['sources']];zraw=v['rsource'];fraw=v['fsource'];K=v['K'];oldB=[Laurent(b.p,b.x,b.e)for b in v['B']]
parent={'basis_derivation_DAG':witness['quartic_source_basis_DAG']};assert witness['quartic_Pf_source_common_eta_power']==K;assert witness['quartic_Pf_source_normalizations']==[[ep,str(lc)]for ep,lc in v['normal']];Z=[];F=[]
def origin(n):
 if n['origin']=='original_Pf':return zraw[n['source']],fraw[n['source']]
 i,j=n['parents'];a=fmpq_mpoly(n['first_multiplier'],ctx);b=fmpq_mpoly(n['second_multiplier'],ctx);return a*Z[i]+b*Z[j],a*F[i]+b*F[j]
for i,n in enumerate(parent['basis_derivation_DAG']):
 z,f=origin(n)
 for j,p in n['reductions']:assert 0<=j<i;q=fmpq_mpoly(p,ctx);z=z-q*Z[j];f=f-q*F[j]
 co=fmpq(n['monic_divisor']);z=z/co;f=f/co;assert z and z.leading_coefficient()==1;assert ctx.from_dict({m:c for m,c in f.to_dict().items()if m[11]==0})==g[-1]**K*z;Z.append(z);F.append(f)
extra=[]
for n in witness['selected_quartic_equations']:
 z,f=origin(n['derivation'])
 for j,p in n['derivation']['reductions']:q=fmpq_mpoly(p,ctx);z=z-q*Z[j];f=f-q*F[j]
 p=fmpq_mpoly(n['divided_equation'],ctx);assert not z and n['u11_valuation']==1 and n['compact_degree']==4;assert f==fmpq(n['removed_rational_leading_coefficient'])*g[11]*g[-1]**n['removed_eta_power']*p;extra.append(Laurent(p))
print('FRESH_ORIGINAL_ALL13_S_TIMES_QUARTICS_IN_I5_PASS',len(Z),len(extra),time.monotonic()-start,flush=True)
sources=[]
for p in raw:
 ep=int(p.term_content().monoms()[0][-1]);sources.append(Laurent(p//g[-1]**ep))
for C in oldB:
 for j in range(12):sources.append(C*Laurent(g[j]))
sources.extend(extra);assert len(sources)==700;fullbasis=[]
for i in range(609):
 n=witness['full609_additional_DAG'][i-480]if i>=480 else None
 if i<464:row=Laurent(v['F'][i].p,v['F'][i].x,v['F'][i].e-K)
 elif i<480:row=oldB[i-464]*Laurent(g[11])
 else:
  assert n['origin']in ['source','pair_source_sum'];row=sum((sources[j]for j in n.get('sources',[n.get('source')])),zerolp)
  for j,q in n['reductions']:assert 0<=j<i;co=decode(q);assert all(not any(m[:12])for m in co.p.monoms());row=row-co*fullbasis[j]
  if 'unit_normalization'in n:scale=decode(n['unit_normalization']);assert scale.unit();row=row*scale
  assert not(evaluate(row,decpivot(n['pivot']))-one)
 fullbasis.append(row)
assert len(fullbasis)==609;print('FRESH_ORIGINAL_FULL609_NECESSARY_ROWS_PASS',time.monotonic()-start,flush=True)
zero_full=[];zero_pivots=[]
for i,n in enumerate(witness['zero96_DAG']):
 assert n['origin']in ['source','pair_source_sum'];row=sum((fullbasis[j]for j in n.get('sources',[n.get('source')])),zerolp)
 for j,q in n['reductions']:assert 0<=j<i;row=row-decode(q)*zero_full[j]
 scale=decode(n['normalization']);assert scale.unit();row=row*scale;pivot=decpivot(n['pivot']);assert not(evaluate(row,pivot)-one);zero_full.append(row);zero_pivots.append(pivot)
additional=[]
for n in witness['cubic33_DAG']:
 row=fullbasis[n['source']]
 for j,q in n['reductions']:row=row-decode(q)*zero_full[j]
 assert row and all(m[11]>0 for m in row.p.monoms());additional.append(Laurent(row.p//g[11],row.x,row.e,row.loc))
assert len(additional)==33;print('FRESH_ORIGINAL33_SECOND_COLON_CUBICS_PASS',time.monotonic()-start,flush=True)
basis=[];pivots=[]
for i,n in enumerate(witness['compressed49_DAG']):
 if i<16:row=oldB[i]
 else:
  row=additional[n['source']]
  for j,q in n['reductions']:assert 0<=j<i;row=row-decode(q)*basis[j]
  scale=decode(n['unit_normalization']);assert scale.unit();row=row*scale
 pivot=decpivot(n['pivot']);assert not(evaluate(row,pivot)-one)and all(not evaluate(row,p)for p in pivots)
 expected=witness['expected49_manifest'][i];assert hashlib.sha256(str(row.p).encode()).hexdigest()==expected['polynomial_sha256'];assert row.x==expected['xi_shift']and row.e==expected['eta_shift']and list(row.loc)==expected['localized_parameter_shifts'];assert len(row.p)==expected['terms'];assert all(sum(m[:12])==3 for m in row.p.monoms());basis.append(row);pivots.append(pivot)
 if i%10==0:print('SECOND_SATURATION_UNIT_BLOCK_ROW_PASS',i,time.monotonic()-start,flush=True)
assert len(basis)==49;report={'status':'PASS_FRESH_ORIGINAL_49_INDEPENDENT_SECOND_COLON_CUBICS_ON_DLC_UNITS','scope':'R localized only xi,eta,D=xi²-4eta,L=eta-xi+1,C=9eta-2xi²-xi+1. All49S² cubics in originalI5; old16areoriginalone-colon basis. Necessary for originalS-nonzero candidates, noP inverse. No completeness or exactsecond-colonrank49 claim.','original_kernel_descent_identities':792,'original_Pfaffians':495,'extra_quartic_witness_nodes':len(Z),'selected_S_quartic_I5_identities':len(extra),'full609_DAG_nodes':len(fullbasis),'zero_restriction_nodes':len(zero_full),'new_second_colon_cubics':len(additional),'independent_cubic_unit_block_rank':49,'only_additional_parameter_units':['D','L','C'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
