from pathlib import Path
import json,gzip,hashlib,subprocess,datetime
archive=Path('research/experiments/checkpoint_7155');assert archive.exists();removed=[]
def sha(p):return hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
def safe(p):
 assert not subprocess.check_output(['git','ls-files',str(p)])and subprocess.run(['git','check-ignore','-q',str(p)]).returncode==0
 for root in ['code','research_inputs']:assert subprocess.run(['rg','-l','-F',p.name,root],capture_output=True).returncode==1
# Exact normalized ORIGINAL witnesses are the permanent arithmetic evidence.
proofs=list(Path('work').glob('7100_original_root_kappa3_all_closed_PL_cover.target*.frame*.normalized.json.gz'))+list(Path('work').glob('7147_original_B_target*_witness*_normalized.json.gz'));assert len(proofs)==15
for p in proofs:assert(archive/p.name).is_file()and sha(p)==sha(archive/p.name)
for prefix in ['7095_original_root_lift_frame0','7097_original_root_lift_frame1','7140_old_B_root_lift_frame0','7141_old_B_root_lift_frame1','7142_full495_B_root_lift_frame2']:
 p=Path('work/'+prefix+'_proposal.txt');r=json.load(open('work/'+prefix+'_report.json'));safe(p);h=sha(p);assert h==r['proposal_sha256'];removed.append({'path':str(p),'bytes':p.stat().st_size,'sha256':h,'normalized_original_coefficients_archived_and_bytechecked':True,'regenerate':'Use saved7089reverseoperatortrace/actualframe/literal/columnunits recipe, or serialize archived normalizedoriginalN/Darrays. Both give sameactualrootidentities; candidateproposalbytes notneededforpermanentproof.'});p.unlink()
r=json.load(open('work/7143_old_B_witness_full_original_embedding.json'))
for q in r['records']:
 p=Path(q['new_embedded_proposal']);safe(p);h=sha(p);assert h==q['new_sha256'];removed.append({'path':str(p),'bytes':p.stat().st_size,'sha256':h,'normalized_original_coefficients_archived_and_bytechecked':True,'regenerate':'Unpad/serialize archived7147actual1203N/D arrays; or7143zeroextension ofregenerated7140/7141proposal.'});p.unlink()
def rawsha(p):
 h=hashlib.sha256()
 with gzip.open(p,'rb')as f:
  while b:=f.read(1<<20):h.update(b)
 return h.hexdigest()
for name,keep in [('work/7115_conditional_B_operator_trace_residual.bin.gz','work/7079_conditional_B_fixed_kappa3_unit_prefix_residual.bin.gz'),('work/7138_full495_conditional_B_operator_trace_residual.bin.gz','work/7122_full495_conditional_B_unit_prefix_residual.bin.gz')]:
 p=Path(name);safe(p);h=rawsha(p);assert h==rawsha(keep);removed.append({'path':name,'bytes':p.stat().st_size,'compressed_sha256':sha(p),'raw_sha256':h,'byte_identical_retained':keep,'regenerate':'Prescribed7087tracefreshreplaywithsavedPVsequence. Alltraces.dat.gzretained.'});p.unlink()
p=Path('work/7128_fresh_original_full_B/work/6602_original_nine_all495_Pf_flat_B_source.bin');keep=Path('work/6602_original_nine_all495_Pf_flat_B_source.bin');safe(p);h=sha(p);assert h==sha(keep)==json.load(open('work/7128_fresh_original_full_B_source_binding.json'))['source_root_sha256'];removed.append({'path':str(p),'bytes':p.stat().st_size,'sha256':h,'byte_identical_retained':str(keep),'regenerate':'RunNEWisolated7128fullN/C/source/Lphase builder. Allsourcecodemetadataandlogsretained.'});p.unlink()
r={'status':'REMOVED_ONLY_REGENERABLE_UNTRUSTED_LIFT_PROPOSALS_AFTER_ALL15_ORIGINAL_NORMALIZED_PROOFS_ARCHIVED_AND_CHECKED_PLUS_BYTE_IDENTICAL_REPLAYS','time_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'removed':removed,'bytes_reclaimed':sum(x['bytes']for x in removed),'all15_verified_normalized_original_witness_files_retained_and_archived':True,'all_operator_traces_and_original_source_matrices_retained':True,'no_frozen_formal_source_or_certificate_changed':True};Path('work/7156_removed_proposals_and_duplicates.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['bytes_reclaimed'])
