from pathlib import Path
import struct,json,hashlib,subprocess,time
start=time.monotonic();path=Path('work/7124_full495_conditional_B_unscaled_kappa3_allrows.bin');data=path.read_bytes();magic,ns,nrows,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344C and(ns,nt)==(1203,3);at=16+4*(ns+nt);nm,=struct.unpack_from('<I',data,at);at+=4;minor=set(struct.unpack_from('<'+'Q'*nm,data,at));at+=8*nm;chosen=None;source_end=None
for j in range(ns+nt):
 nr,=struct.unpack_from('<I',data,at);at+=4
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',data,at);at+=12
  for _ in range(nn):
   e,n=struct.unpack_from('<II',data,at);at+=8
   if j==ns+nt-1 and row not in minor and chosen is None:chosen=(row,at-4,at,n,int(data[at:at+n]),e)
   at+=n
 if j==ns-1:source_end=at
assert at==len(data)and chosen;row,npos,pos,n,c,e=chosen;v=str(c+1).encode();bad=data[:npos]+struct.pack('<I',len(v))+data[npos+4:pos]+v+data[pos+n:];assert bad[:source_end]==data[:source_end];dest=Path('work/7148_full_original_B_target_plus_one.bin');dest.write_bytes(bad)
with open('work/7148_full_original_B_target_negative.txt','w')as f:r=subprocess.run(['work/7090_original_univariate_allrow_integer_checker',str(dest),'work/7143_old_B_frame0_embedded_full1203_proposal.txt','work/7148_full_original_B_negative','4'],stdout=f,stderr=subprocess.STDOUT)
assert r.returncode and 'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=2 row='+str(row)in Path('work/7148_full_original_B_target_negative.txt').read_text()
q={'status':'PASS_SAME_LIFTED_ORIGINAL1203_B_SOURCE_WITNESS_REJECTS_REAL_UNSCALED_ORIGINAL_TARGET_ONLY_INTEGER_COEFFICIENT_PLUS_ONE','target_key':8002,'changed_word_row':row,'changed_serialized_original_tau_exponent':e,'all_original1203_source_bytes_identical':True,'first_two_actual_targets_identical':True,'same_original_root_witness_coefficients':True,'positive_original_matrix_sha256':hashlib.sha256(data).hexdigest(),'proposal_sha256':hashlib.file_digest(open('work/7143_old_B_frame0_embedded_full1203_proposal.txt','rb'),'sha256').hexdigest(),'negative_exit':r.returncode,'expected_word_and_target_rejection_seen':True,'seconds':time.monotonic()-start};Path('work/7148_full_original_B_target_negative.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'])
