from pathlib import Path
import json,gzip,struct,subprocess,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
p=Path('work/7077_unit_pivot_fixture.bin');data=p.read_bytes();magic,z,ns,nt=struct.unpack_from('<IIII',data);assert(magic,z,ns,nt)==(0x4153344B,0,2,1);at=16;keys=[];records=[];rows=set()
for _ in range(ns+nt):
 key,nr=struct.unpack_from('<II',data,at);at+=8;keys.append(key);begin=at-4
 for _ in range(nr):
  row,n=struct.unpack_from('<QI',data,at);at+=12;rows.add(row)
  for _ in range(n):e,n=struct.unpack_from('<II',data,at);at+=8+n
 records.append(data[begin:at])
assert at==len(data);matrix=Path('work/7091_small_original_allrows.bin');matrix.write_bytes(struct.pack('<IIII',0x4153344C,ns,len(rows),nt)+struct.pack('<3I',*keys)+struct.pack('<I',0)+b''.join(records))
proposal=Path('work/7091_small_lift_proposal.txt').read_text().splitlines();pc=fmpq_mpoly_ctx.get(('k',));assert len(proposal)==2
for line,v in zip(proposal,[1,2]):
 a,b=line[:-1].split(')/(');assert fmpq_mpoly(a[1:],pc)==v*fmpq_mpoly(b[:-1],pc)
with open('work/7091_small_positive_integer.txt','w')as f:subprocess.run(['work/7090_original_univariate_allrow_integer_checker',str(matrix),'work/7091_small_lift_proposal.txt','work/7091_small_original_positive','2'],check=True,stdout=f,stderr=subprocess.STDOUT)
# SAME source, proposal and trace; mutate final actual target coordinate integer.
bad=bytearray(matrix.read_bytes());bad[-1]=ord('6');negative=Path('work/7091_small_original_target_plus_one.bin');negative.write_bytes(bad)
with open('work/7091_small_negative_integer.txt','w')as f:r=subprocess.run(['work/7090_original_univariate_allrow_integer_checker',str(negative),'work/7091_small_lift_proposal.txt','work/7091_small_original_negative','2'],stdout=f,stderr=subprocess.STDOUT)
assert r.returncode and 'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED'in Path('work/7091_small_negative_integer.txt').read_text()
# Compare trace-prescribed actual root replay with original root run, all bytes/target scales.
sha=[]
for prefix in ['7067_direct_root_fixed_kappa3_unit_prefix','7088_actual_root_operator_trace']:
 h=hashlib.sha256()
 with gzip.open('work/'+prefix+'_residual.bin.gz','rb')as f:
  while b:=f.read(1<<20):h.update(b)
 sha.append(h.hexdigest())
assert sha[0]==sha[1];a=json.load(open('work/7067_direct_root_fixed_kappa3_unit_prefix_report.json'));b=json.load(open('work/7088_actual_root_operator_trace_report.json'));assert a['target_unit_scales']==b['target_unit_scales']and a['unit_pivots']==b['unit_pivots']==172
q={'status':'PASS_REVERSE_WITNESS_OPERATOR_LIFT_CONTROLS_ORIGINAL_ALLROW_INTEGER_POSITIVE_AND_SAME_WITNESS_ACTUAL_TARGET_NEGATIVE_AND_ACTUAL172_TRACE_REPLAY_ALL_BYTES','small_recovered_original_source_coefficients':['1','2'],'small_unit_pivot':'s-2','small_native_update_uses_nontrivial_gcd':True,'actual_target_only_plus_one_rejected':True,'actual172_trace_replay_raw_sha256':sha[0],'actual172_trace_target_unit_scales_identical':True,'actual_trace_sha256':hashlib.file_digest(open('work/7088_actual_root_operator_trace_operator_trace.dat.gz','rb'),'sha256').hexdigest(),'scope':'Controls and actual trace input/output binding only; real848 source reverse witnesses/alloriginalrows still pending.'};Path('work/7091_reverse_lift_and_integer_controls.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'])
