"""Five-plane recognition at ALL closed R-parameters, without extra H lines.

Fresh original kernel/necessities, generic parameter identities, three exact
line frames and two rational intersection fibers. No external CAS, sampling,
work cache, or model6/model10 plane hypotheses are used.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys,re
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_five_plane_all_closed'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['model_verifier','model_input','model_certificate','generic_verifier','generic_input','generic_certificate','generic_proof','previous_flat_witness','witness_bundle','arithmetic_helper']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
assert json.loads((ROOT/literal['generic_certificate']).read_text())['status']=='PASS_COMPLETE_ORIGINAL_GENERIC_OPEN_AS_RECOGNITION'
cp=ROOT/literal['model_certificate'];previous=cp.read_bytes()
try:fresh=runpy.run_path(str(ROOT/literal['model_verifier']))
finally:cp.write_bytes(previous)
base=fresh['base'];ctx=base['ctx'];g=ctx.gens();extra=fresh['extra'];LP,lzero,lone,dec=make_DLC_Laurent_space(ctx)
with gzip.open(ROOT/literal['previous_flat_witness'],'rt')as st:proof=json.load(st)
with gzip.open(ROOT/literal['witness_bundle'],'rt')as st:witness=json.load(st)
def scalar(record):
 p=dec(record);assert all(not any(m[:12])for m in p.p.monoms());return p
Hs=[];checked=0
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

assert len(Hs)==2
xx,ee=pc.gens();H3=(xx-2)*(xx-ee)*(13*xx-14);H3=H3/H3.leading_coefficient();assert all(h/h.leading_coefficient()==H3 for h in Hs)
# Retain the freshly proved global residuals and their known R-unit factors.
old_residuals={}
for i,text,shifts in zip(cw['source_residual_indices'],cw['source_polynomials'],cw['source_Runit_shifts']):
 x,e,loc=shifts;old_residuals[i]=LP(fmpq_mpoly(text,ctx),x,e,tuple(loc))
target_residuals=[]
for text,shifts in zip(cw['target_polynomials'],cw['target_Runit_shifts']):
 x,e,loc=shifts;target_residuals.append(LP(fmpq_mpoly(text,ctx),x,e,tuple(loc)))
new_indices=sorted({d[1]for case in witness['line_cases']for d in case['input']['source_descriptors']if d[0]=='new_generator'});assert new_indices==[75,84,107,210,486];new_residuals={}
for i in new_indices:
 r=LP(allp[i])
 for p,b in zip(upiv,ubasis):
  c=r.coefficient(p)
  if c:r=r-c*b
 new_residuals[i]=r
Fp=Xi*Eta*(Xi**2-4*Eta)*(Eta-Xi+1)*(9*Eta-2*Xi**2-Xi+1)
def supported(p,B):
 assert p
 while p.total_degree()>0:
  q=p.gcd(B)
  if q.total_degree()==0:return False
  p=exact(p,q)
 return True
def point_poly(text):return fmpq_mpoly(re.sub(r'\bhh\b','v11',text),ctx)
line_count=0;line_coefficients=0
assert [case['line']for case in witness['line_cases']]==['xi2','xi14over13','xi_equals_eta']
for case in witness['line_cases']:
 name=case['line'];data=case['input'];sp=list(g)
 if name=='xi2':sp[-2]=ctx.constant(2);expectedH=ee-2;parameter='eta'
 elif name=='xi14over13':sp[-2]=ctx.constant(fmpq(14,13));expectedH=13*ee-14;parameter='eta'
 else:assert name=='xi_equals_eta';sp[-1]=g[-2];expectedH=(xx-2)*(13*xx-14);parameter='xi'
 expectedH=expectedH/expectedH.leading_coefficient();B=Fp.compose(*sp);B=B/B.leading_coefficient();assert B==fmpq_mpoly(data['unit_base_B'],ctx);Bp=fmpq_mpoly(data['unit_base_B'],pc)
 ss=[]
 for descriptor,text in zip(data['source_descriptors'],data['source_polynomials']):
  kind,i=descriptor
  if kind=='old_residual':r=old_residuals[i]
  else:assert kind=='new_generator';r=new_residuals[i]
  assert LP(ctx.constant(1),r.x,r.e,r.loc).unit();p=r.p.compose(*sp);assert p and p==fmpq_mpoly(text,ctx);ss.append(coefficients(p))
 tt=[]
 for r,text in zip(target_residuals,data['target_polynomials']):
  assert LP(ctx.constant(1),r.x,r.e,r.loc).unit();p=r.p.compose(*sp);assert p==fmpq_mpoly(text,ctx);tt.append(coefficients(p))
 assert len(tt)==2 and len(case['identities'])==2
 for j,identity in enumerate(case['identities']):
  assert identity['target']==j and identity['source_indices']==list(range(len(ss)))
  D=fmpq_mpoly(identity['common_denominator_D'],pc);H=fmpq_mpoly(identity['nonunit_multiplier_H'],pc);assert D and H/H.leading_coefficient()==expectedH;assert supported(exact(D,H),Bp)
  Ni=[fmpq_mpoly(p,pc)for p in identity['cleared_weights']];assert len(Ni)==len(ss)
  assert all(all(m[0 if parameter=='eta'else 1]==0 for m in p.monoms())for p in [D,H,*Ni])
  answer={m:-D*c for m,c in tt[j].items()}
  for row,a in zip(ss,Ni):
   if not a:continue
   for m,p in row.items():answer[m]=answer.get(m,pz)+a*p
  assert all(not p for p in answer.values());line_coefficients+=len(answer);line_count+=1
 print('FRESH_ALL_CLOSED_LINE_OFF_TWO_INTERSECTIONS_IDENTITIES_PASS',name,len(ss),time.monotonic()-start,flush=True)
assert line_count==6
# Complete the two intersections using actual polynomial ideal identities.
raw45=[];seen45=set()
for p in fresh['PF15']+fresh['C']+extra:
 q=restricted(p)
 if not q:continue
 q=normalized(q)
 if str(q)not in seen45:seen45.add(str(q));raw45.append(q)
assert len(raw45)==45 and len(witness['point_cases'])==2
point_count=0
for case,value in zip(witness['point_cases'],[fmpq(2),fmpq(14,13)]):
 assert fmpq(case['xi'])==fmpq(case['eta'])==value;sp=list(g);sp[-2]=ctx.constant(value);sp[-1]=ctx.constant(value);assert Fp.compose(*sp)
 ss=[p.compose(*sp)for p in raw45];indices=[i for i,p in enumerate(ss)if p];ss=[ss[i]for i in indices]+[g[11]*P.compose(*sp)-1];assert indices==case['source_indices'];assert ss==[point_poly(p)for p in case['source_polynomials']]
 tt=[g[6],g[10]];assert tt==[point_poly(p)for p in case['target_polynomials']] and len(case['identities'])==2
 for j,identity in enumerate(case['identities']):
  assert identity['target']==j and identity['power']==1;answer=ctx.constant(0)
  for r in identity['weights']:
   p=point_poly(r['coefficient']);assert all(not m[-2]and not m[-1]for m in p.monoms());assert 0<=r['source']<len(ss);answer+=p*ss[r['source']]
  assert answer==tt[j];point_count+=1
 print('FRESH_RATIONAL_INTERSECTION_BOTH_PLANE_IDENTITIES_PASS',str(value),time.monotonic()-start,flush=True)
assert point_count==4
# The already proved global five identities require only F12*G12, not H3.
H24=fmpq_mpoly(proof['global_flat_identities'][0]['nonunit_multiplier_H'],pc);H24=H24/H24.leading_coefficient();assert H24.total_degree()==24
assert all(fmpq_mpoly(r['nonunit_multiplier_H'],pc)/fmpq_mpoly(r['nonunit_multiplier_H'],pc).leading_coefficient()==H24 for r in proof['global_flat_identities'])
H27=fmpq_mpoly(proof['combined_parameter_H']['H'],pc);assert exact(H27,H24)/exact(H27,H24).leading_coefficient()==H3;assert H24.gcd(H24.derivative(0)).gcd(H24.derivative(1)).total_degree()==0 and H24.compose(pc.constant(3),pc.constant(5))
report={'status':'PASS_ALL_CLOSED_FIVE_PLANE_RECOGNITION_AND_H24_OPEN_AS_CLASSIFICATION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_kernel_descent_identities':792,'original_Pfaffians_rebuilt':495,'global_cubic_necessities':17,'global_quartic_necessities':13,'fresh_conditional_source_count':624,'fresh_unit_basis_rows':104,'old_residual_rows':35,'new_original_generators':new_indices,'generic_two_plane_identities':2,'closed_parameter_lines':3,'line_flat_identities':line_count,'line_compact_coefficients_checked':line_coefficients,'rational_intersection_points':2,'intersection_target_identities':point_count,'all_intersection_targets_first_power':True,'conditional_plane_hypotheses':5,'all_closed_R_candidates_recognized_under_five_planes':True,'unconditional_original_AS_classification_on_H24_open':True,'unconditional_plane_hypotheses_on_H24_open':0,'unconditional_parameter_H_degree':24,'removed_parameter_line_factors':['xi-2','xi-eta','13xi-14'],'fixed_projection_AS_classes_per_scalar_sign_under_stated_conditions':2,'graded_isomorphism':'Known B mu3 action (x,r)->(zeta^2*x,zeta^2*r), zeta^3=1','all_graded_automorphism_groups':'Gm','remaining_unclassified_parameter_factors':'Two degree12 factors F12,G12 in the original unconditioned problem','all_original_R_closed_values_classified':False,'global_AS4_classification_complete':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+chr(10));print(report['status'],report['seconds'],flush=True)
