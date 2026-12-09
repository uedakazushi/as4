"""Original AS recognition on an explicit nonempty parameter open set.

No model-plane hypotheses. Rebuild the original kernel and all necessary
sources, replay a global unit prefix, five flat identities, and a conditional
five-plane degree-four module with two further flat identities. Every division
is by a stated parameter unit or by H on the explicitly restricted open set.
No external CAS, finite-field inference, or scratch input is used.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['model_verifier','model_input','model_certificate','model_proof','zero_chart_certificate','zero_chart_proof','AS_P_necessity_proof','projection_witness','flat_witness','arithmetic_helper']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
assert json.loads((ROOT/literal['model_certificate']).read_text())['status']=='PASS_ALL_CLOSED_GENERIC_SEVEN_PLANE_CONDITIONAL_RECOGNITION'
assert json.loads((ROOT/literal['zero_chart_certificate']).read_text())['all_AS_in_original_zero_chart']=='Exactly the known Ay family at x=0, all y; no AS target for x nonzero.'
cp=ROOT/literal['model_certificate'];previous=cp.read_bytes()
try:fresh=runpy.run_path(str(ROOT/literal['model_verifier']))
finally:cp.write_bytes(previous)
base=fresh['base'];v=fresh['v'];w=fresh['w'];extra=fresh['extra'];ctx=base['ctx'];g=ctx.gens();LP,lzero,lone,dec=make_DLC_Laurent_space(ctx)
with gzip.open(ROOT/literal['projection_witness'],'rt')as st:pw=json.load(st)
with gzip.open(ROOT/literal['flat_witness'],'rt')as st:proof=json.load(st)
assert [fmpq_mpoly(p,ctx)for p in pw['target_forms'][:5]]==fresh['Phi'][:5]
sources=[]
for ix,p in base['native']['sources']:
 ep=int(p.term_content().monoms()[0][-1]);sources.append(LP(p//g[-1]**ep))
for record in w['old_cubic_rows']:
 c=dec(record)
 for j in range(12):sources.append(c*LP(g[j]))
sources.extend(LP(p)for p in extra);assert len(sources)==700;digest=hashlib.sha256()
for r in sources:
 enc=r.encode();assert enc.pop('localized_parameter_shifts')==[0,0,0];digest.update(json.dumps(enc,sort_keys=True).encode())
assert digest.hexdigest()==pw['source700_sha256'];basis=[];pivots=pw['prefix_pivots']
def scalar(record):
 q=dec(record);assert all(not any(m[:12])for m in q.p.monoms());return q
def value(r,p):
 if p['kind']=='coordinate':return r.coefficient(tuple(p['monomial']))
 assert p['kind']=='functional';return sum((scalar(q)*r.coefficient(tuple(m))for m,q in p['weights']),lzero)
for i,n in enumerate(pw['basis_DAG']):
 if n['origin']=='verified_original_Pfaffian_block_seed':
  assert i==n['seed_index']and i<464;f=base['F'][i];r=LP(f.p,f.x,f.e-base['K'])
 else:
  assert n['origin']=='source';r=sources[n['source']]
  for j,q in n['reductions']:assert 0<=j<i;r=r-scalar(q)*basis[j]
  if 'unit_normalization'in n:co=scalar(n['unit_normalization']);assert co.unit();r=r*co
 assert not(value(r,pivots[i])-lone);basis.append(r)
 if i%100==0:print('FRESH_PORTABLE_ORIGINAL594_BASIS',i,time.monotonic()-start,flush=True)
assert len(basis)==594;print('FRESH_PORTABLE_ORIGINAL700_AND594_DAG_PASS',time.monotonic()-start,flush=True)
raw17=base['decode'](v['witness']['expected_cubic']).p;selected=pw['initial_selected_source_indices'];forms=pw['target_forms'];targets_indices=[0,1,2,3,4,8,9];jobs=[]
for i in selected:
 d=pw['source_pool_descriptors'][i]
 if d['kind']=='old700_source':r=sources[d['index']]
 else:assert d['kind']=='newraw17_times_variable';r=LP(raw17*g[d['index']])
 jobs.append(('source',i,r,pw['expected_projected_sources'][str(i)]))
for j in targets_indices:jobs.append(('target',j,LP(base['native']['SS']*fmpq_mpoly(forms[j],ctx)),pw['expected_projected_targets'][str(j)]))
projected=[]
for i,(kind,index,r,expected)in enumerate(jobs):
 for k,p in enumerate(pivots):
  c=value(r,p)
  if c:r=r-c*basis[k]
 assert not(r-dec(expected)),(kind,index);projected.append(r)
 if i%5==0 or i==len(jobs)-1:print('FRESH_ORIGINAL_PROJECTED_ROW_MATCH',i,kind,index,len(r.p),time.monotonic()-start,flush=True)

assert len(projected)==56
pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');pz=pc.constant(0);po=pc.constant(1)
def exact(a,b):q,r=divmod(a,b);assert not r;return q
def coefficients(p):
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(m[:12],{})[m[-2:]]=c
 return {m:pc.from_dict(v)for m,v in dd.items()}
def native_parameter(p):return ctx.from_dict({(0,)*12+m:c for m,c in p.to_dict().items()})
def verify_flat(record,SS,TT):
 D=fmpq_mpoly(record['common_denominator_D'],pc);H=fmpq_mpoly(record['nonunit_multiplier_H'],pc);assert D and H
 assert LP(native_parameter(exact(D,H))).unit()
 weights=[fmpq_mpoly(p,pc)for p in record['cleared_weights']];assert len(weights)==len(SS)
 answer={m:-D*c for m,c in TT.items()}
 for row,c in zip(SS,weights):
  if not c:continue
  for m,p in row.items():answer[m]=answer.get(m,pz)+c*p
 assert all(not p for p in answer.values());return H,len(answer)
global_sources=[coefficients(r.p)for r in projected[:49]];global_targets=[coefficients(r.p)for r in projected[49:54]];Hs=[];checked=0
assert len(proof['global_flat_identities'])==5
for j,record in enumerate(proof['global_flat_identities']):
 assert record['target']==j and record['source_indices']==selected
 H,count=verify_flat(record,global_sources,global_targets[j]);Hs.append(H);checked+=count
print('FRESH_GLOBAL_FIVE_PARAMETER_CLEARED_PLANE_IDENTITIES_PASS',checked,time.monotonic()-start,flush=True)
# After these five planes have been proved, make a polynomial coordinate
# change on their quotient. The remaining two planes are NOT assumptions.
sub=list(fresh['sub']);sub[6]+=g[6];sub[10]+=g[10]
for j in [1,4,7]:sub[j]+=g[10]
assert all(not p.compose(*sub)for p in fresh['Phi'][:5])
assert fresh['Phi'][5].compose(*sub)==2*g[6] and fresh['Phi'][6].compose(*sub)==2*g[10]
rescale=fresh['rescale'];Xi,Eta=g[-2:];zero=ctx.constant(0);one=ctx.constant(1)
def normalized(p):
 assert p;mon=p.term_content().monoms()[0];p=p//(Xi**int(mon[-2])*Eta**int(mon[-1]));return p/p.leading_coefficient()
def restricted(p):q,k=rescale(p);return q.compose(*sub)
allp=[];seen=set()
def append(p):
 if not p:return
 p=normalized(p)
 if str(p)not in seen:seen.add(str(p));allp.append(p)
for ix,p in base['native']['sources']:append(restricted(p))
for p in fresh['C']:
 p=normalized(restricted(p))
 for j in [None,0,2,5,6,9,10]:append(p if j is None else p*g[j])
for p in extra:append(restricted(p))
order=sorted(range(len(allp)),key=lambda i:(len(allp[i]),int(allp[i].total_degree())));allp=[allp[i]for i in order];assert len(allp)==624
P=normalized(restricted(base['native']['SS']));cw=proof['conditional_input'];ubasis=[];upiv=[]
for i,node in enumerate(cw['parent_unit_DAG']):
 assert 0<=node['source']<624;r=LP(allp[node['source']])
 for p,b in zip(upiv,ubasis):
  c=r.coefficient(p)
  if c:r=r-c*b
 scale=scalar(node['unit_normalization']);assert scale.unit();r=r*scale;p=tuple(node['pivot']);assert not(r.coefficient(p)-lone);ubasis.append(r);upiv.append(p)
assert len(ubasis)==104 and len(cw['parent_selected_source_indices'])==139
conditional_sources=[]
for oldindex,text,shifts in zip(cw['source_residual_indices'],cw['source_polynomials'],cw['source_Runit_shifts']):
 index=cw['parent_selected_source_indices'][oldindex];assert 0<=index<624;r=LP(allp[index])
 for p,b in zip(upiv,ubasis):
  c=r.coefficient(p)
  if c:r=r-c*b
 x,e,loc=shifts;assert not(r-LP(fmpq_mpoly(text,ctx),x,e,tuple(loc)));conditional_sources.append(coefficients(r.p))
conditional_targets=[]
assert len(cw['target_polynomials'])==len(cw['target_Runit_shifts'])==2
for j,text,shifts in zip([6,10],cw['target_polynomials'],cw['target_Runit_shifts']):
 r=LP(P*g[j])
 for p,b in zip(upiv,ubasis):
  c=r.coefficient(p)
  if c:r=r-c*b
 x,e,loc=shifts;assert not(r-LP(fmpq_mpoly(text,ctx),x,e,tuple(loc)));conditional_targets.append(coefficients(r.p))
assert len(conditional_sources)==35
assert len(proof['conditional_flat_identities'])==2
for j,record in enumerate(proof['conditional_flat_identities']):
 assert record['target']==j and record['source_indices']==list(range(35))
 H,count=verify_flat(record,conditional_sources,conditional_targets[j]);Hs.append(H);checked+=count
print('FRESH_CONDITIONAL_FIVE_PLANE_624_SOURCES_104_UNITS_35_ROWS_TWO_IDENTITIES_PASS',time.monotonic()-start,flush=True)
global_H=Hs[0]/Hs[0].leading_coefficient();assert global_H.total_degree()==24 and all(h/h.leading_coefficient()==global_H for h in Hs[:5])
xx,ee=pc.gens();conditional_H=(xx-2)*(xx-ee)*(13*xx-14);conditional_H=conditional_H/conditional_H.leading_coefficient();assert all(h/h.leading_coefficient()==conditional_H for h in Hs[5:])
H=po
for h in Hs:H=exact(H,H.gcd(h))*h;H=H/H.leading_coefficient()
assert H==fmpq_mpoly(proof['combined_parameter_H']['H'],pc) and H.total_degree()==27
factor_product=po
for text,power in proof['combined_parameter_H']['factors']:
 p=fmpq_mpoly(text,pc);assert p and p.total_degree()>0 and isinstance(power,int)and power>0;factor_product*=p**power
assert factor_product/factor_product.leading_coefficient()==H
assert H.gcd(H.derivative(0)).gcd(H.derivative(1)).total_degree()==0
assert H.compose(pc.constant(3),pc.constant(5))
report={'status':'PASS_COMPLETE_ORIGINAL_GENERIC_OPEN_AS_RECOGNITION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_kernel_descent_identities':792,'original_Pfaffians_rebuilt':495,'global_cubic_necessities':17,'global_quartic_necessities':13,'original_source_count':700,'fresh_global_unit_basis_rows':594,'fresh_projected_source_rows':49,'fresh_projected_original_targets':7,'global_flat_plane_identities':5,'conditional_five_plane_source_count':624,'fresh_conditional_unit_basis_rows':104,'fresh_conditional_residual_source_rows':35,'conditional_extra_plane_flat_identities':2,'total_compact_coefficients_checked':checked,'all_seven_planes_necessary_on_explicit_parameter_open':True,'plane_hypotheses_required':0,'H_degree':27,'H_factor_degrees':[int(fmpq_mpoly(p,pc).total_degree())for p,n in proof['combined_parameter_H']['factors']],'H_nonzero_at_xi3_eta5':True,'fixed_projection_AS_classes_per_scalar_sign':2,'all_AS_models':'B(x=xi/y,r=(xi+2t)/y), y^3=eta, t^2+xi*t+eta=0','isomorphism':'(xprime,rprime)=(zeta^2*x,zeta^2*r), zeta^3=1','all_graded_automorphism_groups':'Gm','all_H_zero_parameter_values_classified':False,'all_original_generic_R_closed_values_classified':False,'global_AS4_classification_complete':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
