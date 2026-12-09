from pathlib import Path
import struct,json,subprocess,hashlib,time
start=time.monotonic();p=Path('work/7049_fixed_kappa3_actual_frame.bin');data=p.read_bytes();magic,ns,nrows,nt=struct.unpack_from('<IIII',data);assert magic==0x41533447 and nt==3;at=16+4*(ns+nt);minor=set(struct.unpack_from('<'+'Q'*ns,data,at));at+=8*ns;chosen=None;source_end=None
for j in range(ns+nt):
 nr,=struct.unpack_from('<I',data,at);at+=4
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',data,at);at+=12
  for t in range(nn):
   e,n=struct.unpack_from('<II',data,at);at+=8
   if j==ns+nt-1 and row not in minor and chosen is None:chosen=(row,at-4,at,n,int(data[at:at+n]),e)
   at+=n
 if j==ns-1:source_end=at
assert at==len(data) and chosen
row,npos,pos,n,c,e=chosen;new=str(c+1).encode();bad=data[:npos]+struct.pack('<I',len(new))+data[npos+4:pos]+new+data[pos+n:];assert bad[:source_end]==data[:source_end]
out=Path('work/7056_actual_nonminor_target_plus_one.bin');out.write_bytes(bad)
with open('work/7056_actual_nonminor_target_negative.txt','w')as f:r=subprocess.run(['work/6099_curve_exact_integer_rows',str(out),'work/7051_fixed_kappa3_nn_proposal.txt','work/7056_actual_nonminor_negative','4'],stdout=f,stderr=subprocess.STDOUT)
log=Path('work/7056_actual_nonminor_target_negative.txt').read_text();assert r.returncode!=0 and 'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=2 row='+str(row)in log
q={'status':'PASS_SAME_ACTUAL_NN_WITNESS_REJECTS_REAL_NONMINOR_TARGET_ONLY_INTEGER_COEFFICIENT_PLUS_ONE','target_key':6002,'nonminor_word':row,'serialized_exponent':e,'all_actual_source_bytes_identical':True,'minor_and_other_targets_identical':True,'proposal_sha256':hashlib.sha256(Path('work/7051_fixed_kappa3_nn_proposal.txt').read_bytes()).hexdigest(),'positive_frame_sha256':hashlib.sha256(data).hexdigest(),'source_bytes_sha256':hashlib.sha256(data[:source_end]).hexdigest(),'negative_exit':r.returncode,'expected_failure_seen':True,'seconds':time.monotonic()-start}
Path('work/7056_actual_nonminor_target_negative.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'])
