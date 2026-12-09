from pathlib import Path
import json,struct,gzip,subprocess,hashlib
records=[]
def write_fixture(path,bad=False):
 raw=bytearray(struct.pack('<IIII',0x41533456,13,2,1))
 for key in [1,2,6000]:
  raw+=struct.pack('<II',key,2)
  for word in [16,256]:
   ep=[0]*13;poly={1:1,256:1}if key==1 else{256:1,0:1}
   if key==6000:poly={0:1};ep[0 if bad and word==256 else 5]=1
   raw+=struct.pack('<QI',word,1)+b'1'+struct.pack('<13q',*ep)+struct.pack('<I',len(poly))
   for e,c in sorted(poly.items(),reverse=True):b=str(c).encode();raw+=struct.pack('<II',e,len(b))+b
 Path(path).write_bytes(raw)
for bad in [False,True]:
 name='changed_target'if bad else'positive';source='work/6942_'+name+'.bin';write_fixture(source,bad);prefix='work/6942_'+name+'_completion'
 with open(prefix+'.txt','w')as log:r=subprocess.run(['work/6941_known_factor_completion_level6',source,prefix,'5','-','compact-only','-','auto'],stdout=log,stderr=subprocess.STDOUT)
 assert r.returncode==0,(name,Path(prefix+'.txt').read_text());q=json.load(open(prefix+'_report.json'));assert q['completion_events']==1 and q['unit_pivots']==1 and q['all_targets_zero']==(not bad)
 witness=json.load(open(prefix+'_auto_unitizer_0_row_witness.json'))['witness'];assert witness['QQ_target_known_factor_index']==5 and witness['QQ_target_is_known_factor_and_source_weights_divided_by_it']
 op=json.load(open(prefix+'_unitizer_0_applied.json'));assert op['source_span_preserved_by_known_unit_determinant']and op['all_column_rows_independent_ZZ_verified']==2 and op['actual_nonpivot_plus_one_rejected']
 raw=gzip.decompress(Path(prefix+'_factorized.bin.gz').read_bytes());magic,units,ns,nt=struct.unpack_from('<IIII',raw);assert(magic,units,nt)==(0x41533456,13,1)
 if not bad:assert ns==0 and struct.unpack_from('<II',raw,16)==(6000,0)and len(raw)==24
 records.append(dict(case=name,all_targets_zero=q['all_targets_zero'],known_factor_index=5,completion_events=1,pivots=1))
# Compression-level change alone preserves ALL compact bytes, using old and new engines at zero steps.
paths=[]
for tag,exe in [('old1','work/6798_thirteen_known_unit_completion_prefix'),('new6','work/6941_known_factor_completion_level6')]:
 prefix='work/6942_codec_'+tag
 with open(prefix+'.txt','w')as log:r=subprocess.run([exe,'work/6942_positive.bin',prefix,'0','-','compact-only','-','auto'],stdout=log,stderr=subprocess.STDOUT)
 assert r.returncode==0;paths.append(Path(prefix+'_factorized.bin.gz'))
a,b=[gzip.decompress(p.read_bytes())for p in paths];assert a==b
bad=bytearray(paths[1].read_bytes());bad[-8]^=1;Path('work/6942_bad_crc.bin.gz').write_bytes(bad)
with open('work/6942_bad_crc.txt','w')as log:r=subprocess.run(['work/6941_known_factor_completion_level6','work/6942_bad_crc.bin.gz','work/6942_bad_crc_result','0','-','compact-only','-','auto'],stdout=log,stderr=subprocess.STDOUT)
assert r.returncode!=0
out=dict(status='PASS_FULL_KNOWN_FACTOR_COMPLETION_TO_ZERO_CHANGED_ACTUAL_TARGET_NONZERO_AND_COMPRESSION6_ALL_BYTES_CRC_CONTROLS',cases=records,compression_only_zero_step_all_uncompressed_bytes_equal=True,compact_raw_sha256=hashlib.sha256(a).hexdigest(),corrupt_crc_rejected=True,scope='End-to-end small exact module controls, not real AS classification. New codec changes output compression level only; old codec and frozen artifacts unchanged.')
Path('work/6942_known_factor_engine_and_codec_controls.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'])
