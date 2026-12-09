from pathlib import Path
import json,hashlib,shutil
P='scalar_quarter_two_point_balanced_nondeg_';slug=P+'form_I_xy_one_infinity_Koszul';parent=json.load(open('research_inputs/'+P+'form_I_xy_one_minus9_quarter_constructed_AS.json'));keys=['parent_generic_input','parent_generic_verifier','parent_n_factor_data','semilocal_helper','family_input'];inp={'scope':'Allclosed xy1,t0: two constructed Punit KoszulAS points at v11=0 when q=-1/9 or-25, respectively R n³=-3 andB n³=-5. Four constructed classes not asserted; this proves the two infinity points only.','expected_norms_per_branch':197,'expected_rejected_nonunit_minors_per_branch':0,'pinned_paths':keys.copy()}
for k in keys:inp[k]=parent[k];inp[k+'_sha256']=parent[k+'_sha256']
for branch,idx in [('rational',4313),('quadratic',4314)]:
 p=Path('certificates/'+slug+'_'+branch+'_literal.json.gz');shutil.copy2('work/'+str(idx)+'_'+branch+'_semilocal_literal.json.gz',p);k=branch+'_literal';inp[k]=str(p);inp[k+'_sha256']=hashlib.sha256(p.read_bytes()).hexdigest();inp['pinned_paths'].append(k)
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
s=Path('work/4313_R_infinity_semilocal.py').read_text();s=s.replace('projective_scale=nn**3+3',"projective_scale=nn**3+(3 if branch=='rational'else 5)");a=s.index("    nfactors=json.loads");b=s.index('\n    targetG=',a);s=s[:a]+"    target=[{'polynomial':'n^3 + 3'if branch=='rational'else'n^3 + 5'}]"+s[b:];a=s.index("    (ROOT/'work'/('4313_");s=s[:a]+'''    actual={'points':[[enc4(c.a)+enc4(c.b)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms],'target_n_factors':[r['polynomial']for r in target]}
    expected=json.loads(gzip.decompress((AUDIT_ROOT/auditinp[branch+'_literal']).read_bytes()));assert actual==expected;assert rejected==0
    report['all_literal_points_and_norms_match']=True;report['projective_scale']='n³+3'if branch=='rational'else'n³+5';report['original_v11_scaled_to_zero_on_target']=True;report['infinity_geometric_points_per_fixed_projection']=2
    return report

reports=[run_branch('rational'),run_branch('quadratic')]
report={'status':'PASS_BOTH_ORIGINAL_INFINITY_BRANCHES_PUNIT_KOSZUL_AS','scope':auditinp['scope'],'input_sha256':hashlib.sha256(auditip.read_bytes()).hexdigest(),'branches':reports,'all_source_point_coefficients_regular':True,'all_394_inverse_norms_unit':True,'all_literal_points_and_norms_match':True,'full_ambient_exhaustion':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-auditstart};(AUDIT_ROOT/'certificates'/(AUDIT_SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
''';head="""from pathlib import Path
import json,hashlib,time,sys
AUDIT_ROOT=Path(__file__).resolve().parents[1];AUDIT_SLUG='"""+slug+"""';auditstart=time.monotonic();auditip=AUDIT_ROOT/'research_inputs'/(AUDIT_SLUG+'.json');auditinp=json.loads(auditip.read_text())
for key in auditinp['pinned_paths']:assert hashlib.sha256((AUDIT_ROOT/auditinp[key]).read_bytes()).hexdigest()==auditinp[key+'_sha256']
""";Path('code/verify_'+slug+'.py').write_text(head+s)
