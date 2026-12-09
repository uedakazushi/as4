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
