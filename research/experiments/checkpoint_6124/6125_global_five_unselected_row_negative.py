from pathlib import Path
import struct,json,time,subprocess,hashlib
start=time.monotonic();path=Path('work/6108_global_five_basis456.bin');data=bytearray(path.read_bytes());magic,n,nr,nt=struct.unpack_from('<IIII',data);assert(magic,n,nr,nt)==(0x41533447,456,495,5)
keys=struct.unpack_from('<'+'I'*(n+nt),data,16);minor=set(struct.unpack_from('<'+'Q'*n,data,16+4*(n+nt)));pos=16+4*(n+nt)+8*n;chosen=None
for j in range(n+nt):
 count=struct.unpack_from('<I',data,pos)[0];pos+=4
 for _ in range(count):
  row,nn=struct.unpack_from('<QI',data,pos);pos+=12
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',data,pos);pos+=8
   if j==n and row not in minor and chosen is None:chosen={'column_key':keys[j],'row':row,'k_exponent':e,'byte_offset':pos+nc-1,'old_digit':data[pos+nc-1]-48}
   pos+=nc
assert pos==len(data)and chosen;assert 0<=chosen['old_digit']<=9;chosen['new_digit']=chosen['old_digit']+1 if chosen['old_digit']<9 else 8
data[chosen['byte_offset']]=48+chosen['new_digit'];bad=Path('work/6125_global_five_corrupt_unselected.bin');bad.write_bytes(data)
proposal=Path('work/6121_frame6109_proposal.txt');positive=json.load(open('work/6118_frame6109_positive.json'));assert positive['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
with Path('work/6125_global_five_negative.txt').open('w')as log:
 p=subprocess.run(['work/6099_curve_exact_integer_rows',str(bad),str(proposal),'work/6125_global_five_negative','2'],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode!=0
assert'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(chosen['row'])in Path('work/6125_global_five_negative.txt').read_text()
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha('work/6125_global_five_negative.target0.literal.json.gz')==sha('work/6118_frame6109_positive.target0.literal.json.gz')
report={'status':'PASS_ACTUAL_GLOBAL_FIVE_SAME_PROPOSALS_AND_IDENTICAL_INTEGER_WITNESS_REJECT_UNSELECTED_TARGET_ROW','source_sha256':sha(path),'negative_sha256':sha(bad),'proposal_sha256':sha(proposal),'negative_control':chosen,'same_target0_literal_sha256':sha('work/6125_global_five_negative.target0.literal.json.gz'),'positive_all495_targets':5,'seconds':time.monotonic()-start}
Path('work/6125_global_five_unselected_row_negative.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
