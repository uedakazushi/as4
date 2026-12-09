from pathlib import Path
import gzip,hashlib,json,subprocess,sys,shutil,time
root=Path.cwd();start=time.monotonic();old=Path('/tmp/as4-research/7683_actual_exact_fixed_kappa5_QQ_matrix.bin.gz')
if old.exists():
 record={'path':str(old),'bytes':old.stat().st_size,'gzip_file_sha256':hashlib.file_digest(open(old,'rb'),'sha256').hexdigest(),'reason':'Superseded exploratory C2 QQ cache. Verified original PL/PB proofs and physical261/operator inputs retained.','replay':'work/7683_run_actual_exact_fixed_QQ_matrix_export.py','replay_seconds_observed':303}
 Path('work/7748_superseded_cache_reclamation.json').write_text(json.dumps(record,indent=2)+'\n');old.unlink();print('RECLAIMED',record['bytes'],flush=True)
p=Path('work/6319_three_L_residual_source.bin');dest=Path('/tmp/as4-research/7748_generic_original_PL_root.bin.gz');h=hashlib.sha256()
with p.open('rb')as f,gzip.GzipFile(str(dest),'wb',compresslevel=6,mtime=0)as out:
 while data:=f.read(2**20):h.update(data);out.write(data)
assert h.hexdigest()=='c9c9873e392edc0e4b7f754383d4db4bf966fa13582ad702514aefb2e660db53'
report={'raw_sha256':h.hexdigest(),'raw_bytes':p.stat().st_size,'gzip_bytes':dest.stat().st_size,'gzip_sha256':hashlib.file_digest(open(dest,'rb'),'sha256').hexdigest(),'seconds':time.monotonic()-start};Path('work/7748_generic_original_PL_root_preservation.json').write_text(json.dumps(report,indent=2)+'\n');print('ROOT_COMPRESSED',report,flush=True)
scratch=Path('/tmp/as4-research/7748_fresh_global_reflection');scratch.mkdir(exist_ok=False);(scratch/'work').mkdir()
for n in ['code','research_inputs']:(scratch/n).symlink_to(root/n,target_is_directory=True)
source=(root/'research/experiments/checkpoint_6683/6680_original_reflection_full_transport.py').read_text();(scratch/'transport.py').write_text(source)
with (scratch/'positive.log').open('w')as f:r=subprocess.run([sys.executable,'transport.py'],cwd=scratch,stdout=f,stderr=subprocess.STDOUT)
assert r.returncode==0
marker="assert transport==C,'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'";assert source.count(marker)==1
(scratch/'bad_transport.py').write_text(source.replace(marker,'transport[6][7]+=one\n'+marker))
with(scratch/'negative.log').open('w')as f:r=subprocess.run([sys.executable,'bad_transport.py'],cwd=scratch,stdout=f,stderr=subprocess.STDOUT)
assert r.returncode==1 and 'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'in(scratch/'negative.log').read_text()
d=json.load(open(scratch/'work/6680_original_reflection_full_transport.json'));assert all(d[k]for k in ['all192_original_generator_frame_transport_components_equal','all144_original_C_congruence_components_equal','all144_J_swap_J_components_identity','selected_first_six_Pfaffian_identity_verified_directly','rank6_and_selected_Punit_preserved_all_closed_coefficients'])
d.update(fresh_actual_nonselected_C_6_7_plusone_rejected=True,original_model_scope='Universal x,y,t, before L/B/flat-six and before choosing kappa',kappa5_reciprocal='kappa=5 <-> kappa=1/5 for every root r and every T')
Path('work/7748_fresh_global_original_reflection_binding.json').write_text(json.dumps(d,indent=2)+'\n');print('FRESH_REFLECTION_AND_ACTUAL_NEGATIVE_PASS',flush=True)
