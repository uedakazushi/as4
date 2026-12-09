"""Complete original second-form discriminant projection curve.

Fresh original necessities, finite unit-only DAGs and ten native polynomial
identities with five coprime two-chart covers. No sampling or external CAS is
used at replay. Existing zero-chart and origin classification theorems are pinned.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
from flint import fmpq,fmpq_mpoly,fmpz_poly,fmpq_poly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'));sys.set_int_max_str_digits(0)
from exact_discriminant_parameter_polynomial import make_discriminant_Laurent_space
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_discriminant_curve_complete'
start=time.monotonic();root=ROOT;ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['conditional_verifier','conditional_input','cubic_verifier','cubic_input','arithmetic_helper','witness_bundle','exceptional_dependency','zero_chart_dependency','origin_dependency']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
for key in ['exceptional_dependency','zero_chart_dependency','origin_dependency']:assert json.loads((ROOT/literal[key]).read_text())['status'].startswith('PASS')
assert json.loads((ROOT/literal['zero_chart_dependency']).read_text())['all_AS_in_original_zero_chart']=='Exactly the known Ay family at x=0, all y; no AS target for x nonzero.'
def replay_preserve(slug):
 p=root/'certificates'/(slug+'_certificate.json');previous=p.read_bytes()
 try:return runpy.run_path(str(root/'code'/('verify_'+slug+'.py')))
 finally:p.write_bytes(previous)
v=replay_preserve('scalar_quarter_two_point_balanced_nondeg_form_II_discriminant_model_plane_obstruction');base=v['base'];ctx=v['ctx'];g=ctx.gens();S=g[11];xi=g[-2];Laurent,zero,one,decode=make_discriminant_Laurent_space(ctx)
cubic=replay_preserve('scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities');assert cubic['n']['SS']==base['native']['SS'];assert [p for ix,p in cubic['n']['sources']]==[p for ix,p in base['native']['sources']]
with gzip.open(root/cubic['literal']['witness_stream'],'rt')as st:rawC=[fmpq_mpoly(json.loads(line)['divided_equation'],ctx)for line in st]
rawC.append(base['decode'](v['v']['witness']['expected_cubic']).p);assert len(rawC)==55
extra=[]
for n in v['witness']['selected_quartic_equations']:
 z,f=v['origin'](n['derivation'])
 for j,p in n['derivation']['reductions']:q=fmpq_mpoly(p,ctx);z=z-q*v['Z'][j];f=f-q*v['F'][j]
 p=fmpq_mpoly(n['divided_equation'],ctx);assert not z and n['u11_valuation']==1 and n['compact_degree']==4
 assert f==fmpq(n['removed_rational_leading_coefficient'])*S*g[-1]**n['removed_eta_power']*p;extra.append(p)
assert len(extra)==13
with gzip.open(ROOT/literal['witness_bundle'],'rt')as st:w=json.load(st)
def discriminant(p):
 d={}
 for m,c in p.to_dict().items():
  mm=m[:12]+(int(m[-2]+2*m[-1]),0);d[mm]=d.get(mm,fmpq(0))+c/fmpq(4)**int(m[-1])
 return ctx.from_dict(d)
raw=[p for ix,p in base['native']['sources']];sources=[]
for descriptor in w['source_descriptors']:
 kind,*args=descriptor['source']
 if kind=='original_Pf':p=raw[args[0]]
 elif kind=='global_cubic_times_variable':i,j=args;p=rawC[i]*g[j]
 else:assert kind=='proved_extra_quartic_from616';p=extra[args[0]]
 p=discriminant(p)
 for F,k in [(xi,descriptor['xi_power_removed']),(xi-2,descriptor['xi_minus2_power_removed']),(xi+2,descriptor['xi_plus2_power_removed'])]:
  assert isinstance(k,int)and k>=0
  if k:
   q,remainder=divmod(p,F**k);assert not remainder;p=q
 p=p*fmpq(descriptor['rational_scale']);assert all(sum(m[:12])==4 and m[-1]==0 for m in p.monoms());sources.append(Laurent(p))
assert len(sources)==964
print('FRESH_ORIGINAL964_D0_NECESSARY_SOURCES_PASS',time.monotonic()-start,flush=True)
from functools import lru_cache
@lru_cache(maxsize=65536)
def cached_scalar(polynomial,x,e,loc):
 q=decode({'polynomial':polynomial,'xi_shift':x,'eta_shift':e,'localized_parameter_shifts':list(loc)});assert all(not any(m[:12])for m in q.p.monoms());return q
def scalar(rec):return cached_scalar(rec['polynomial'],rec['xi_shift'],rec['eta_shift'],tuple(rec.get('localized_parameter_shifts',(0,0,0))))
basis=[]
def reduced_source(rec,bound):
 row=sources[rec['source']]
 for j,c in rec['reductions']:assert 0<=j<bound;row=row-scalar(c)*basis[j]
 return row
for i,n in enumerate(w['basis_DAG']):
 if n['origin']=='source':row=reduced_source(n,i)
 else:
  assert n['origin']=='pending_source_combination';row=zero
  for part in n['parts']:row=row+scalar(part['weight'])*reduced_source(part,i)
 scale=scalar(n['unit_normalization']);assert scale.unit();row=row*scale;assert row and all(sum(m[:12])==4 for m in row.p.monoms());basis.append(row)
 if i%100==0:print('FRESH_D0_NECESSARY_BASIS_ROW_PASS',i,time.monotonic()-start,flush=True)
assert len(basis)==632
P=Laurent(discriminant(base['native']['SS']));forms=[g[3]-g[5],g[1]-g[10]+(3-xi)*g[9]+(xi**2/2+2*xi)*S,g[4]-g[10]+2*g[9]+(xi+xi**2/4)*S,g[7]-g[10]-2*g[9]-3*xi*S,g[8]-(xi-3)*g[9]-(xi**2/2-3*xi)*S];targets=[]
for form,rec in zip(forms,w['targets']):
 assert form==fmpq_mpoly(rec['form'],ctx);row=P*Laurent(form)
 for j,c in rec['reductions']:assert 0<=j<len(basis);row=row-scalar(c)*basis[j]
 assert [row.x,row.e,list(row.loc)]==rec['units'];targets.append(row)
print('FRESH_ORIGINAL_FIVE_P_LINEAR_RESIDUALS_PASS',time.monotonic()-start,flush=True)
def integer_coefficients(row,den):
 p=row.p*int(den);groups={}
 for m,c in p.to_dict().items():
  assert c.denominator==1 and m[-1]==0;groups.setdefault(m[:12],{})[int(m[-2])]=int(c.numerator)
 return {m:fmpz_poly([d.get(k,0)for k in range(1+max(d))])for m,d in groups.items()}
def exact(a,b):
 q,r=divmod(a,b);assert not r;return q
cover_denominators=[]
for cover in w['covers']:
 selected=[]
 for rec in cover['rows']:
  row=reduced_source(rec,len(basis));assert [row.x,row.e,list(row.loc)]==rec['units'];selected.append(integer_coefficients(row,rec['integer_denominator']))
 Ds=[]
 for k,column in enumerate(cover['rational_weights']):
  assert len(column)==len(selected)==14;D=fmpz_poly([1]);weights=[]
  for aa,bb in column:
   a=fmpz_poly(aa);b=fmpz_poly(bb);assert b;weights.append((a,b));D=exact(D,D.gcd(b))*b
  multipliers=[a*exact(D,b)for a,b in weights];target=integer_coefficients(targets[k],cover['target_integer_denominators'][k]);mons=set(target)
  for d in selected:mons.update(d)
  for m in mons:
   lhs=sum((multipliers[i]*selected[i].get(m,fmpz_poly([]))for i in range(14)),fmpz_poly([]));assert lhs==D*target.get(m,fmpz_poly([]))
  Ds.append(D//D.content());print('FRESH_ORIGINAL_ALL_COEFFICIENT_P_LINEAR_IDENTITY_PASS',cover['name'],k,len(mons),time.monotonic()-start,flush=True)
 cover_denominators.append(Ds)
for k in range(5):
 A=fmpq_poly(cover_denominators[0][k].coeffs());B=fmpq_poly(cover_denominators[1][k].coeffs());dd,a,b=A.xgcd(B);assert dd==1 and a*A+b*B==1
 print('FRESH_COPRIME_PARAMETER_COVER_PASS',k,A.degree(),B.degree(),time.monotonic()-start,flush=True)
child=w['restricted_stage'];step={'relations':[child['sixth_plane_identity']]};sub5=list(g);sub5[1]=g[10]-(3-xi)*g[9]-(xi**2/2+2*xi)*S;sub5[3]=g[5];sub5[4]=g[10]-2*g[9]-(xi+xi**2/4)*S;sub5[7]=g[10]+2*g[9]+3*xi*S;sub5[8]=(xi-3)*g[9]+(xi**2/2-3*xi)*S;child_sources=[]
for rec in child['source_descriptors']:
 assert rec['source'][0]=='parent_quartic_after_five_necessary_planes';p=sources[rec['source'][1]].p.compose(*sub5)
 for F,k in [(xi,rec['xi_power_removed']),(xi-2,rec['xi_minus2_power_removed']),(xi+2,rec['xi_plus2_power_removed'])]:
  if k:q,remainder=divmod(p,F**k);assert not remainder;p=q
 child_sources.append(Laurent(p*fmpq(rec['rational_scale'])))
child_basis=[]
for i,n in enumerate(child['basis_DAG']):
 assert n['origin']=='source';row=child_sources[n['source']]
 for j,c in n['reductions']:assert 0<=j<i;row=row-scalar(c)*child_basis[j]
 scale=scalar(n['unit_normalization']);assert scale.unit();child_basis.append(row*scale)
assert len(child_sources)==923 and len(child_basis)==121
T=g[9]+xi*S/2;rel=step['relations'][0];assert Laurent(T).encode()==rel['linear_form'];row=Laurent(discriminant(base['native']['SS']).compose(*sub5))*Laurent(T)
for j,c in rel['P_linear_trace']:assert 0<=j<121;row=row-scalar(c)*child_basis[j]
assert not row;print('FRESH_ORIGINAL_FIVE_PLANES_FORCE_SIXTH_MODEL_PLANE_PASS',time.monotonic()-start,flush=True)
report={'status':'PASS_COMPLETE_ORIGINAL_FORM_II_DISCRIMINANT_CURVE_AS_CLASSIFICATION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'nonzero_original_x':'NoAS, bothS charts covered','origin_AS_classes_per_fixed_scalar_sign':1,'origin_graded_Aut':'Gm x mu3','zero_chart_exclusion':'Pinned original all-x-y u11zero complete theorem611','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','original_sources':964,'necessary_basis_rows':632,'exact_full_coefficient_identities':10,'coprime_two_chart_covers':5,'restricted_source_rows':923,'restricted_necessary_basis_rows':121,'sixth_plane_P_linear_identity':True,'fresh_original_kernel_identities':792,'all54_global_cubic_necessities_replayed':True,'all13_global_quartic_necessities_replayed':True,'externalCAS_or_sampling_at_replay':False,'seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
