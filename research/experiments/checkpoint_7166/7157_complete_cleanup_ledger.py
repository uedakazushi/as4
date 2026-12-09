from pathlib import Path
import json,hashlib,gzip,subprocess,datetime
sha=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest();removed=[]
for prefix in ['7095_original_root_lift_frame0','7097_original_root_lift_frame1','7140_old_B_root_lift_frame0','7141_old_B_root_lift_frame1','7142_full495_B_root_lift_frame2']:
 name='work/'+prefix+'_proposal.txt';assert not Path(name).exists();r=json.load(open('work/'+prefix+'_report.json'));removed.append({'path':name,'sha256_checked_before_unlink':r['proposal_sha256'],'exact_size_not_recovered_after_ledger_error':True})
for r in json.load(open('work/7143_old_B_witness_full_original_embedding.json'))['records']:
 assert not Path(r['new_embedded_proposal']).exists();removed.append({'path':r['new_embedded_proposal'],'sha256_checked_before_unlink':r['new_sha256'],'exact_size_not_recovered_after_ledger_error':True})
for name,keep in [('work/7115_conditional_B_operator_trace_residual.bin.gz','work/7079_conditional_B_fixed_kappa3_unit_prefix_residual.bin.gz'),('work/7138_full495_conditional_B_operator_trace_residual.bin.gz','work/7122_full495_conditional_B_unit_prefix_residual.bin.gz')]:
 assert not Path(name).exists();h=hashlib.sha256()
 with gzip.open(keep,'rb')as f:
  while b:=f.read(1<<20):h.update(b)
 removed.append({'path':name,'raw_sha256_checked_before_unlink_and_recomputed_on_retained':h.hexdigest(),'byte_identical_retained':keep,'compressed_hash_and_exact_size_not_recovered_after_ledger_error':True})
proofs=list(Path('work').glob('7100_original_root_kappa3_all_closed_PL_cover.target*.frame*.normalized.json.gz'))+list(Path('work').glob('7147_original_B_target*_witness*_normalized.json.gz'));assert len(proofs)==15
for p in proofs:assert sha(p)==sha(Path('research/experiments/checkpoint_7155')/p.name)
p=Path('work/7128_fresh_original_full_B/work/6602_original_nine_all495_Pf_flat_B_source.bin');keep=Path('work/6602_original_nine_all495_Pf_flat_B_source.bin');assert not subprocess.check_output(['git','ls-files',str(p)])
for root in ['code','research_inputs']:assert subprocess.run(['rg','-l','-F',str(p),root],capture_output=True).returncode==1
h=sha(p);assert h==sha(keep)==json.load(open('work/7128_fresh_original_full_B_source_binding.json'))['source_root_sha256'];entry={'path':str(p),'bytes':p.stat().st_size,'sha256':h,'byte_identical_retained':str(keep),'full_generated_child_path_absent_from_formal_inputs':True};p.unlink();removed.append(entry)
r={'status':'COMPLETED_PARTIAL_CACHE_CLEANUP_LEDGER_ALL15_PROOF_ARRAYS_AND_ORIGINAL_SOURCES_RETAINED','at_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'previous_7156_error':'Nine validated removals completed, then overly broad basename guard rejected deleting fresh child copy because same basename is referenced as retained ROOT source by formal code. No protected root was touched. Changed guard for duplicate fresh child to exact fullrelativepath; actualSHA equalsretainedrootandfreshPASSreport. Earlierexactremovedsizes/compressedhashesnotrecoveredandnotfabricated.','removed':removed,'all15_normalized_original_proofs_still_archived_byte_identical':True,'no_frozen_formal_source_or_certificate_changed':True};Path('work/7157_completed_cache_cleanup_ledger.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
