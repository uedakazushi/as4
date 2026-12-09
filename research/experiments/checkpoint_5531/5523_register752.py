from pathlib import Path
import json,hashlib,sys
p=Path('code/first_I_K_deformation_discriminant.py');s=p.read_text().replace('from flint import fmpq_poly','from flint import fmpq_poly,fmpq_mpoly_ctx');at='def build_discriminant_A4_source(root,path):';block='''def verify_discriminant_cover_identities():
 ctx=fmpq_mpoly_ctx.get(('u','Z'));u,Z=ctx.gens();a=(Z-2)**4;b=(Z-3)**2;D=a*(u+1)**2-64*u*b
 assert (2*a-64*b)**2-4*a*a==-256*(Z-3)**2*(Z-4)**2*(Z*Z-8)
 assert D.compose(u,ctx.constant(2))==-64*u
 assert D.compose(u,ctx.constant(4))==16*(u-1)**2
 assert a.gcd(2*a-64*b)==ctx.constant(1)
 return True

''';assert at in s and 'def verify_discriminant_cover_identities'not in s;s=s.replace(at,block+at).replace("st=time.monotonic();m=build_K_deformation(root)","st=time.monotonic();assert verify_discriminant_cover_identities();m=build_K_deformation(root)");p.write_text(s)
sys.path.insert(0,'code');from first_I_K_deformation_discriminant import build_discriminant_A4_source
fresh=build_discriminant_A4_source('.','work/5523_source_recheck.bin');report=json.load(open('work/5522_discriminant_permanent_native.json'));assert fresh['sha256']==report['source']['sha256']=='caf9d3e5973c5c21ab8314baeb27f3251443befa758bfbdecfe6c0da6a0bf15c'
slug='scalar_quarter_two_point_balanced_nondeg_form_I_K_deformation_discriminant_exclusion';parent='scalar_quarter_two_point_balanced_nondeg_form_I_K_deformation_generic_AS';old=json.load(open('research_inputs/'+parent+'.json'));pins=old['pinned_sha256'].copy();parents=old['parents'].copy()
for fn in ['research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/verify_'+parent+'.py','code/first_I_K_deformation_discriminant.py','code/exact_univariate_polynomial_module_rank.cpp','code/exact_gaussian_univariate.py','research/proofs/'+slug.upper()+'.tex']:pins[fn]=hashlib.sha256(Path(fn).read_bytes()).hexdigest()
parents['certificates/'+parent+'_certificate.json']=json.load(open('certificates/'+parent+'_certificate.json'))['status']
d={'schema_version':1,'scope':'Allclosed K-deformation candidates on D_model=0 have original A4 dimension >=37, so not target AS4. Exact char0 generic rank219 from full288complex/576realified sources and integral-curve extension of all220minors. Only this explicit family.','pinned_sha256':pins,'parents':parents,'source_sha256':fresh['sha256'],'limitations':['Only this K-deformation family, not arbitrary firstI discriminant candidates.','AS sufficiency on D_model nonzero and fullAS4 remain open.','Independent audit, novelty and formalization remain pending.']};ip=Path('research_inputs/'+slug+'.json');ip.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
v=Path('code/verify_'+parent+'.py').read_text().replace('from first_I_K_deformation import verify_K_deformation','from first_I_K_deformation_discriminant import verify_K_discriminant').replace(parent,slug).replace('report=verify_K_deformation(ROOT)','report=verify_K_discriminant(ROOT)').replace('Source-bound K deformation candidates, generic AS lifting and conditional AS-member isomorphisms.','Source-bound all-closed K-deformation discriminant exclusion by exact characteristic-zero A4 rank.');Path('code/verify_'+slug+'.py').write_text(v)
# The complete rank call already ran once from this permanent builder and unchanged native engine.
# Replay the fresh source and new elementary cover identities; its byte-identical source binds that run.
for fn,h in pins.items():assert hashlib.sha256(Path(fn).read_bytes()).hexdigest()==h,fn
report.update(scope=d['scope'],input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),pinned_files=len(pins),limitations=d['limitations'],elementary_discriminant_cover_identities_replayed=True,initial_registration_reuses_already_executed_full_native_run_with_identical_fresh_source=True)
Path('certificates/'+slug+'_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
print('FORMAL752_SOURCE_BOUND_NATIVE_REGISTERED',len(pins),report['seconds'])
