from pathlib import Path
import json,gzip,hashlib,runpy,time
start=time.monotonic();slug='scalar_quarter_two_point_balanced_nondeg_form_II_finite_complement';cp=Path('certificates/'+slug+'_certificate.json');previous=cp.read_bytes()
try:ns=runpy.run_path('code/verify_'+slug+'.py')
finally:cp.write_bytes(previous)
f=ns['f'];ctx=f['ctx'];g=f['g'];LP=f['LP'];dec=f['dec'];zero=LP(ctx.constant(0));one=LP(ctx.constant(1));basis=f['basis'];lit=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49.json').read_text())
with gzip.open(lit['witness_bundle'],'rt')as st:w=json.load(st)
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
C21=b49[21];expected_source=json.loads(Path('work/3269_project_one_new_C21_block.json').read_text())['source_C_record'];assert not(C21-dec(expected_source));r=LP(C21.p*g[9])
for k,p in enumerate(f['pivots']):
 c=f['value'](r,p)
 if c:r=r-c*basis[k]
expected=json.loads(Path('work/3276_exact_C21v9_coordinates.json').read_text())['new_projected_record'];assert not(r-dec(expected));print('FRESH_RESTRICTED_C21_AND_C21V9_PROJECTION_PASS',len(needed),time.monotonic()-start,flush=True)
q=f['sources'][679]
for k,p in enumerate(f['pivots']):
 c=f['value'](q,p)
 if c:q=q-c*basis[k]
expected62=json.loads(Path('work/3237_exact_source62_coordinates.json').read_text())['new_projected_record'];assert not(q-dec(expected62))
report={'status':'FRESH_ORIGINAL_RESTRICTED_C21_CUBIC_AND_TWO_NEW_PROJECTIONS_PASS','original_source_count':700,'unit_basis_prefix':594,'needed_zero96_DAG_nodes':sorted(needed),'additional_cubic33_indices':list(range(6)),'compressed_C49_indices':list(range(16,22)),'fresh_C49_index21_full_manifest_match':True,'fresh_C21_v9_full_LP_projection_match':True,'fresh_old700_source679_projection_match':True,'all_parameter_inversions_only_R_units':True,'no_full609_tail_needed':True,'seconds':time.monotonic()-start};Path('work/3280_fresh_C21v9_from_original.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
