"""All closed generic-R AS recognition from original necessary equations.

Fresh original replay, restricted additional cubic derivation, exact source
coordinates and scalar changes of frame, then a polynomial resultant cover.
No CAS, finite-field inference, scratch input or extra plane hypotheses.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly,fmpq
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_generic_all_closed'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['finite_verifier','finite_input','finite_certificate','finite_proof','colon_input','colon_witness','colon_proof','recognition_certificate','recognition_proof','witness_bundle','arithmetic_helper']:
 assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
assert json.loads((ROOT/literal['recognition_certificate']).read_text())['status']=='PASS_ALL_CLOSED_FIVE_PLANE_RECOGNITION_AND_H24_OPEN_AS_CLASSIFICATION'
with gzip.open(ROOT/literal['witness_bundle'],'rt')as st:proof=json.load(st)
cp=ROOT/literal['finite_certificate'];previous=cp.read_bytes()
try:ns=runpy.run_path(str(ROOT/literal['finite_verifier']))
finally:cp.write_bytes(previous)
f=ns['f'];ctx=f['ctx'];g=f['g'];LP=f['LP'];dec=f['dec'];zero=LP(ctx.constant(0));one=LP(ctx.constant(1));basis=f['basis'];lit=json.loads((ROOT/literal['colon_input']).read_text())
with gzip.open(ROOT/literal['colon_witness'],'rt')as st:w=json.load(st)
needed=set()
def visit(j):
 if j in needed:return
 needed.add(j)
 for k,q in w['zero96_DAG'][j]['reductions']:assert k<j;visit(k)
for i in range(6):
 for j,q in w['cubic33_DAG'][i]['reductions']:visit(j)
zero_rows={}
for i in sorted(needed):
 n=w['zero96_DAG'][i];indices=n.get('sources',[n.get('source')]);assert all(0<=j<594 for j in indices);r=sum((basis[j]for j in indices),zero)
 for j,q in n['reductions']:r=r-dec(q)*zero_rows[j]
 scale=dec(n['normalization']);assert scale.unit();r=r*scale;assert not(f['value'](r,n['pivot'])-one);zero_rows[i]=r
additional=[]
for n in w['cubic33_DAG'][:6]:
 assert n['source']<594;r=basis[n['source']]
 for j,q in n['reductions']:r=r-dec(q)*zero_rows[j]
 assert r and all(m[11]>0 for m in r.p.monoms());additional.append(LP(r.p//g[11],r.x,r.e,r.loc))
b49=[dec(r)for r in f['w']['old_cubic_rows']]
for i,n in enumerate(w['compressed49_DAG'][16:22],16):
 r=additional[n['source']]
 for j,q in n['reductions']:assert j<i;r=r-dec(q)*b49[j]
 scale=dec(n['unit_normalization']);assert scale.unit();r=r*scale;assert not(f['value'](r,n['pivot'])-one);manifest=w['expected49_manifest'][i];assert hashlib.sha256(str(r.p).encode()).hexdigest()==manifest['polynomial_sha256']and r.x==manifest['xi_shift']and r.e==manifest['eta_shift']and list(r.loc)==manifest['localized_parameter_shifts'];b49.append(r)
C21=b49[21];expected_source=proof['source_C21_record'];assert not(C21-dec(expected_source));r=LP(C21.p*g[9])
for k,p in enumerate(f['pivots']):
 c=f['value'](r,p)
 if c:r=r-c*basis[k]
expected=proof['coordinate_identities']['C21v9']['new_projected_record'];assert not(r-dec(expected));print('FRESH_RESTRICTED_C21_AND_C21V9_PROJECTION_PASS',len(needed),time.monotonic()-start,flush=True)
q=f['sources'][679]
for k,p in enumerate(f['pivots']):
 c=f['value'](q,p)
 if c:q=q-c*basis[k]
expected62=proof['coordinate_identities']['old679']['new_projected_record'];assert not(q-dec(expected62))
new_sources={'raw17v8':ns['r'],'old679':q,'C21v9':r}
pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');pz=pc.constant(0);po=pc.constant(1)
def exact(a,b):
 q,rem=divmod(a,b);assert not rem;return q
def monic(p):assert p;return p/p.leading_coefficient()
def coefficients(p):
 dd={}
 for m,c in p.to_dict().items():dd.setdefault(m[:12],{})[m[-2:]]=c
 return {m:pc.from_dict(d)for m,d in dd.items()}
def native_parameter(p):return ctx.from_dict({(0,)*12+m:c for m,c in p.to_dict().items()})
ss=[coefficients(a.p)for a in f['projected'][:49]];coordinate_data={};compact_checks=0
for key,source in new_sources.items():
 rec=proof['coordinate_identities'][key];assert rec['old_source_pool_indices']==f['pw']['initial_selected_source_indices']
 assert not(source-dec(rec['new_projected_record']))
 D=fmpq_mpoly(rec['common_denominator_D'],pc);assert D
 A=[fmpq_mpoly(p,pc)for p in rec['cleared_coordinates']];assert len(A)==49
 answer={m:-D*c for m,c in coefficients(source.p).items()}
 for a,row in zip(A,ss):
  if a:
   for m,p in row.items():answer[m]=answer.get(m,pz)+a*p
 assert all(not p for p in answer.values());compact_checks+=len(answer);coordinate_data[key]=(D,A)
 print('FRESH_EXTRA_SOURCE_COORDINATE_FULL_QQ_IDENTITY_PASS',key,len(answer),time.monotonic()-start,flush=True)
old_flats=f['proof']['global_flat_identities'];frame_H={};scalar_checks=0
for frame in proof['frames']:
 replacements={int(i):key for i,key in frame['replacements']};allD=po
 for key in replacements.values():allD*=coordinate_data[key][0]
 hs=[]
 for j,rec in enumerate(frame['flat_identities']):
  assert rec['target']==j
  D=fmpq_mpoly(rec['common_denominator_D'],pc);H=fmpq_mpoly(rec['nonunit_multiplier_H'],pc);assert D and H
  assert LP(native_parameter(exact(D,H))).unit()
  N=[fmpq_mpoly(p,pc)for p in rec['cleared_weights']];assert len(N)==49
  old=old_flats[j];oldD=fmpq_mpoly(old['common_denominator_D'],pc);assert oldD
  oldN=[fmpq_mpoly(p,pc)for p in old['cleared_weights']]
  # Coefficient identities establish the new flat polynomial identity after
  # multiplication by nonzero parameter polynomials. Cancel those polynomials
  # in QQ[xi,eta,Z], BEFORE specializing any closed parameter.
  for i in range(49):
   rhs=pz if i in replacements else N[i]*allD
   for pos,key in replacements.items():
    da,aa=coordinate_data[key];rhs+=N[pos]*aa[i]*exact(allD,da)
   assert D*oldN[i]*allD==oldD*rhs;scalar_checks+=1
  hs.append(monic(H))
 assert len(hs)==5 and all(h==hs[0]for h in hs);frame_H[frame['key']]=hs[0]
 print('FIVE_TARGET_FRAME_CONVERSIONS_FULL_QQ_PASS',frame['key'],time.monotonic()-start,flush=True)
F,Q,G,R=[fmpq_mpoly(proof['parameter_factors'][k],pc)for k in ['F','Q','G','R']]
assert all(p.total_degree()==12 for p in [F,Q,G,R])
assert monic(f['global_H'])==monic(F*G)
assert frame_H['old679_replace40']==monic(G*Q)
assert frame_H['raw17v8_replace48']==monic(F*R)
assert frame_H['old679_raw17v8_replace40_48']==monic(Q*R)
H30=ns['H30'];H27=frame_H['raw17v8_replace39'];HC=frame_H['C21v9_replace48']
assert H30.total_degree()==30 and H27.total_degree()==27 and HC.total_degree()==21
xi,eta=pc.gens()
def res(a,b):
 p=a.resultant(b,0);assert p and p.degrees()[0]==0;return p
gF=res(F,Q).gcd(res(F,H30)).gcd(res(F,H27));assert monic(gF)==eta**36
gG=res(G,R).gcd(res(G,HC)).gcd(res(R,HC)).gcd(res(G,H30));assert monic(gG)==eta**4*(eta-1)**32
def univ(p):
 assert p.degrees()[1]==0
 dd={int(m[0]):c for m,c in p.to_dict().items()};co=[fmpq(0)]*(max(dd,default=0)+1)
 for i,c in dd.items():co[i]=c
 return fmpq_poly(co)
eta1=[univ(p.compose(xi,pc.constant(1)))for p in [G,R,HC,H30]];gg=eta1[0]
for p in eta1[1:]:gg=gg.gcd(p)
gg=gg/gg.leading_coefficient();assert gg==fmpq_poly([-2,1])**4
B=univ((xi*eta*(xi**2-4*eta)*(eta-xi+1)*(9*eta-2*xi**2-xi+1)).compose(xi,pc.constant(1)))
while gg.degree()>0:
 divisor=gg.gcd(B);assert divisor.degree()>0;gg,rem=divmod(gg,divisor);assert not rem
print('ALL_CLOSED_R_PARAMETER_COVER_BY_EXACT_RESULTANTS_PASS',time.monotonic()-start,flush=True)
report={'status':'PASS_ORIGINAL_GENERIC_R_ALL_CLOSED_AS_CLASSIFICATION','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_kernel_descent_identities':792,'original_Pfaffians_rebuilt':495,'original_source_count':700,'fresh_unit_prefix':594,'fresh_additional_cubic_C49_index':21,'fresh_zero_DAG_subset_nodes':len(needed),'additional_second_colon_cubics_rebuilt':6,'fresh_compacted_cubic_rows_rebuilt':6,'fresh_new_necessary_projected_sources':3,'source_coordinate_compact_coefficients_checked':compact_checks,'alternative_frames':5,'alternative_flat_target_identities':25,'parameter_scalar_coefficient_identities_checked':scalar_checks,'polynomial_cancellation_before_specialization':True,'scalar_parameter_resultants_recomputed':7,'F_branch_resultant_gcd':'eta^36','G_branch_resultant_gcd':'eta^4*(eta-1)^32','eta1_common_xi_gcd':'(xi-2)^4','last_eta1_common_points_all_outside_R':True,'plane_hypotheses_required':0,'all_original_generic_R_closed_values_classified':True,'previous_finite_generic_R_gap_resolved':True,'fixed_projection_AS_classes_per_scalar_sign':2,'models':'B(x=xi/y,r=(xi+2t)/y), y^3=eta, t^2+xi*t+eta=0','graded_isomorphism':'(xprime,rprime)=(zeta^2*x,zeta^2*r), zeta^3=1','all_graded_automorphism_groups':'Gm','all_original_QII_parameter_charts_glued_here':False,'global_AS4_classification_complete':False,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
