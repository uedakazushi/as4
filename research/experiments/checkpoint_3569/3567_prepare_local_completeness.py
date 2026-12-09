from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_generic_family_local_completeness';family='scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family';iso='scalar_quarter_two_point_balanced_nondeg_form_I_generic_family_isomorphism';R=json.load(open('work/3566_original_Jacobian_seed_report.json'))
D={'schema_version':1,'scope':'Formal local completeness in the normalized first-form rank-six candidate chart at all twelve known AS seed points; generic constructed points are reduced isolated points of their projection fiber. No exclusion of other disconnected generic candidate components and no global closed-parameter classification.','family_input':'research_inputs/'+family+'.json','family_proof':'research/proofs/'+family.upper()+'.tex','isomorphism_proof':'research/proofs/'+iso.upper()+'.tex','seed_algebra_variables':['af','kk'],'seed_algebra_relations':['af^2-(7/178^2)*(-71+24*kk)','kk^2+5'],'seed_v':['-6*af','(29+9*kk)/89','-12*af','(91-27*kk)/89','(-20+3*kk)/89','-2*af','-3*(-17+7*kk)/178','af','3*(-17+7*kk)/178','-2*af','-6*af','1'],'jacobian_column_variables':list(range(11)),'selected_pf_row_indices':R['selected_pf_rows'],'selected_8sets':R['selected_8sets'],'minor_determinant':R['minor_determinant'],'minor_norm':R['minor_norm'],'normalization':'v11=1; invert P, v4 and the existing family denominators near the seed.'}
for k in ['family_input','family_proof','isomorphism_proof']:D[k+'_sha256']=hashlib.sha256(Path(D[k]).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(D,indent=2)+'\n')
s=Path('work/3566_original_candidate_Jacobian_seed.py').read_text();a=s.index('st=time.monotonic();D=');b=s.index('bc=fmpq_mpoly_ctx',a)
s=s[:a]+'''ROOT=Path(__file__).resolve().parents[1];SLUG='''+repr(slug)+''';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','family_proof','isomorphism_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
D=json.loads((ROOT/inp['family_input']).read_text());import sys;sys.path.insert(0,str(ROOT/'code'));from scalar_quarter_fixed_projection_kernel import PAIRS
'''+s[b:];s=s.replace('import json,itertools,functools,time','import json,itertools,functools,time,hashlib')
s=s.replace('pc=fmpq_mpoly_ctx.get',"assert all(not red(fmpq_mpoly(q,bc)-u)for q,u in zip(inp['seed_v'],V))\npc=fmpq_mpoly_ctx.get",1)
s=s.replace('N0=[[fmpq_mpoly(c,pc)',"N0=[[fmpq_mpoly(c,pc)",1)
mark='# Find and verify an eleven-row minor'
pos=s.index(mark)
s=s[:pos]+'''# Independent recurrence for all 165 derivatives, alongside the cofactor formula.
@functools.cache
def dpf(ix,k):
 if not ix:return z
 return red(sum(((-1 if j%2==0 else 1)*(der[k][ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])+C[ix[0]][ix[j]]*dpf(ix[1:j]+ix[j+1:],k))for j in range(1,len(ix))),z))
assert all(J[i][k]==dpf(ix,k)for i,ix in enumerate(sets)for k in range(11))
'''+s[pos:]
a=s.index('A=[row[:]for row in J]');s=s[:a]+'''assert sets[:11]==[tuple(ix)for ix in inp['selected_8sets']] and inp['selected_pf_row_indices']==list(range(11))
A=[row[:]for row in J[:11]];det=one
for col in range(11):
 pivot=A[col][col];assert unit_norm(pivot);det=red(det*pivot);pinv=inv(pivot)
 for i in range(col+1,11):
  if not A[i][col]:continue
  fac=red(A[i][col]*pinv)
  for j in range(col,11):A[i][j]=red(A[i][j]-fac*A[col][j])
assert str(det)==inp['minor_determinant'] and str(unit_norm(det))==inp['minor_norm'] and unit_norm(det)
assert unit_norm(pf(tuple(range(6)))) and unit_norm(V[4])
# Kernel mu6 covariance transports the rank statement to the other cubic roots.
fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3]
for row,(i,j)in enumerate(PAIRS):
 for col,c in enumerate(D['global_kernel_numerator'][row]):
  for (a,b,c),co in fmpq_mpoly(c,pc).to_dict().items():assert(fw[i]+fw[j]-vc[col]-2*a-4*b-3*c)%6==0
# All four special defining-quadrics/Jacobian and the cubic derivative are units.
s,f=V[4],V[5];assert not red(89*s*s+40*s+5) and not red(7*s*s+5*f*f);assert unit_norm(6*f*(89*s+20));assert fmpq(3)
report={'status':'PASS_FIRST_FORM_ORIGINAL_PF_JACOBIAN11_FORMAL_LOCAL_COMPLETENESS','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','original_border_Pfaffians_vanish_on_full_seed_algebra':15,'Jacobian_entries_checked_by_two_formulas':165,'minor_size':11,'minor_determinant':str(det),'minor_norm':str(unit_norm(det)),'principal_Pf_and_v4_units':True,'mu6_global_kernel_covariance':True,'all_twelve_seed_points_covered':True,'generic_constructed_fiber_reduced_isolated_point_count':12,'limitations':['Formal completeness only at the known seed branches and a corresponding local open neighborhood. Other disjoint generic components are not excluded.','No statement of AS regularity at every closed parameter, global classification, independent audit or novelty.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(s)
