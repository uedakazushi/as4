from pathlib import Path
import gzip,json,hashlib,base64,subprocess,datetime
valid=[]
for prefix in ['4731_global_source_rank_stage1','4732_global_source_rank_stage2']:
 report=json.load(open('work/'+prefix+'_report.json'));assert report['state_saved'];p=Path('work/'+prefix+'_state.bin.gz');h=hashlib.sha256();size=0
 with gzip.open(p,'rb') as f:
  while True:
   b=f.read(1<<20)
   if not b:break
   h.update(b);size+=len(b)
 assert size==report['state_bytes'];valid.append({'path':str(p),'uncompressed_sha256':h.hexdigest(),'uncompressed_bytes':size,'gzip_bytes':p.stat().st_size})
removed=[]
for name,log,recipe in [('work/4730_global_source_rank_stage1_state.bin.gz','work/4730_global_source_rank_stage1.txt','Original4177 +4730code; raw350MB output guard'),('work/4733_global_source_rank_stage3_state.bin.incomplete.gz','work/4733_global_source_rank_stage3.txt','Validated4732seed +4733code; intentionally interrupted bloat branch'),('work/4734_global_source_rank_weighted_stage3_state.bin.gz','work/4734_global_source_rank_weighted_stage3.txt','Validated4732seed +4734code; compressed800MB output guard')]:
 p=Path(name);assert p.is_file() and Path(log).is_file();assert subprocess.run(['fuser',str(p)],capture_output=True).returncode==1;h=hashlib.sha256();size=0
 with p.open('rb') as f:
  first=f.read(4096);h.update(first);size+=len(first);last=first
  while True:
   b=f.read(1<<20)
   if not b:break
   h.update(b);size+=len(b);last=(last+b)[-4096:]
 r={'path':name,'bytes':size,'sha256':h.hexdigest(),'first4096_base64':base64.b64encode(first).decode(),'last4096_base64':base64.b64encode(last).decode(),'failure_log_preserved':log,'all_operation_logs_and_source_preserved':True,'regeneration_input_and_recipe':recipe,'scope':'Incomplete resource-limit or interrupted output, never a valid mathematical state or proof','removed_only_after_validated_complete_inputs_and_failure_evidence_preserved':True};removed.append(r);manifest={'status':'RECLAIM_REGENERABLE_INCOMPLETE_OUTPUTS_PRESERVE_FAILURE_EVIDENCE_AND_CRC_VALIDATED_SEEDS','timestamp':datetime.datetime.now(datetime.timezone.utc).isoformat(),'validated_complete_input_states':valid,'removed_incomplete_outputs':removed};Path('work/4739_incomplete_output_cleanup_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');p.unlink();print('REMOVED_INCOMPLETE_TEMP_OUTPUT_PRESERVED_LOG_AND_SHA',name,size,flush=True)
