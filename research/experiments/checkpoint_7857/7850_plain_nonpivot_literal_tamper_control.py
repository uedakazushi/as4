from pathlib import Path
import json,gzip,struct,hashlib,subprocess
prefix='/tmp/as4-research/7850b_plain_twenty';R=json.load(open(prefix+'_report.json'));raw=bytearray(gzip.open(prefix+'_trace.bin.gz','rb').read());at=0
def u32():
 global at
 n=struct.unpack_from('<I',raw,at)[0];at+=4;return n
def skiptext():
 global at
 n=u32();at+=n
assert(u32(),u32())==(0x41533454,23);ns,nt=u32(),u32();skiptext();at+=4*(ns+nt);assert u32()==1;at+=4+8;u32();n=u32();assert n>=2;position=None
for i in range(n):
 at+=8;skiptext();at+=168;terms=u32()
 for t in range(terms):
  at+=4;size=u32()
  if i==1 and t==0:position=(at,size)
  at+=size
pos,n=position;raw[pos+n-1:pos+n]=b'2' if raw[pos+n-1:pos+n]!=b'2' else b'3';bad=prefix+'_nonpivot_literal_changed.gz';Path(bad).write_bytes(gzip.compress(raw,mtime=0));q=subprocess.run(['work/7847_replay_unified_stream_S21_unit_Gauss','/tmp/as4-research/7830_wide_twenty_input.bin.gz',bad,prefix+'_matrix.bin.gz','work/7850_reject_nonpivot_literal',R['input_raw_sha256'],hashlib.sha256(raw).hexdigest(),R['output_raw_sha256'],'verify'],capture_output=True,text=True);assert q.returncode and 'literal actual/constructed pivot integer identity failed' in q.stderr
p=Path('work/7850_plain_stream_Gauss_control_certificate.json');d=json.loads(p.read_text());d['negative_controls'].append('nonpivot_literal_source_coefficient_changed_correct_new_trace_SHA_actual_pivot_row_still_unit');p.write_text(json.dumps(d,indent=2)+'\n');print('PASS_NONPIVOT_LITERAL_SOURCE_COEFFICIENT_TAMPER_REJECTED_BY_ZZ')
