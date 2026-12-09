from pathlib import Path
import hashlib,json,subprocess,time
started=time.monotonic();base='work/6712_factorized_prescribed_nine';filtered='work/6715_filtered_prescribed_nine';roundtrip='work/6717_factorized_codec_roundtrip'
def sha(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def identical(a,b):
 a,b=Path(a),Path(b);assert a.stat().st_size==b.stat().st_size,(str(a),str(b),'size')
 with a.open('rb')as f,b.open('rb')as g:
  while True:
   x,y=f.read(1048576),g.read(1048576);assert x==y,(str(a),str(b),'actual bytes')
   if not x:break
 return {'retained':str(a),'duplicate':str(b),'bytes':a.stat().st_size,'sha256':sha(a)}
matches=[identical(base+suffix,filtered+suffix)for suffix in ['_factorized.bin','_residual.bin']]
old=json.load(open(base+'_report.json'));new=json.load(open(filtered+'_report.json'));assert old['target_unit_scales']==new['target_unit_scales']
# Reclaim only these freshly checked identical derived files, not frozen inputs.
for m in matches:Path(m['duplicate']).unlink()
negative=Path('work/6713_actual_target_row_negative.bin');negative_record=None
if negative.exists():negative_record={'path':str(negative),'sha256':sha(negative),'bytes':negative.stat().st_size,'reason':'Regenerable actual negative already rejected; all source files and exact mutation code retained.'};negative.unlink()
with open(roundtrip+'.txt','w')as f:p=subprocess.run(['work/6714_filtered_factorized_unit_prefix',base+'_factorized.bin',roundtrip,'0','-'],stdout=f,stderr=subprocess.STDOUT)
assert p.returncode==0
codec=[identical(base+suffix,roundtrip+suffix)for suffix in ['_factorized.bin','_residual.bin']]
meta=json.load(open(roundtrip+'_report.json'));assert meta['unit_pivots']==0 and meta['target_unit_scales']==old['target_unit_scales']
for m in codec:Path(m['duplicate']).unlink()
r={'status':'PASS_FILTER_ON_OFF_FULL_RAW_AND_COMPACT_BYTES_IDENTICAL_AND_ZERO_STEP_COMPACT_CODEC_ROUNDTRIP_ALL_TARGET_SCALES','filter_on_off_actual_byte_matches':matches,'codec_roundtrip_actual_byte_matches':codec,'all_target_export_scales_identical':True,'codec_run_is_zero_steps_not_unit_pivot_exhaustion':True,'baseline_factorized_seconds':old['seconds'],'filtered_factorized_seconds':new['seconds'],'baseline_arithmetic_seconds':old['arithmetic_seconds'],'filtered_arithmetic_seconds':new['arithmetic_seconds'],'removed_regenerable_negative':negative_record,'seconds':time.monotonic()-started,'scope':'Exact arithmetic implementation and compact serialization audit only. No target zero or global necessity.'}
Path('work/6716_factorized_filter_codec_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['baseline_factorized_seconds'],r['filtered_factorized_seconds'],r['seconds'],flush=True)
