from pathlib import Path
import json,struct,time,subprocess,hashlib,sys
start=time.monotonic();matrix=sys.argv[1]if len(sys.argv)>1 else'work/6148_axis_combined_constant_matrix.bin';proposal=sys.argv[2]if len(sys.argv)>2 else'work/6151_axis_constant_proposal.txt';positive=sys.argv[3]if len(sys.argv)>3 else'work/6153_axis_seven_linear_positive';prefix=sys.argv[4]if len(sys.argv)>4 else'work/6156_axis_negative';data=Path(matrix).read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert magic==0x41533447;keys=struct.unpack_from('<'+'I'*(n+nt),data,16);minor=set(struct.unpack_from('<'+'Q'*n,data,16+4*(n+nt)));pos=16+4*(n+nt)+8*n;header=data[:pos];records=[];allrows=set();target=None
for j in range(n+nt):
 startpos=pos;count=struct.unpack_from('<I',data,pos)[0];pos+=4;col={}
 for _ in range(count):
  row,nn=struct.unpack_from('<QI',data,pos);pos+=12;assert nn==1;e,nc=struct.unpack_from('<II',data,pos);pos+=8;assert e==0;co=int(data[pos:pos+nc]);pos+=nc;allrows.add(row);col[row]=co
 records.append(data[startpos:pos])
 if j==n:target=col
assert pos==len(data)and target is not None;row=min(allrows-minor);old=target.get(row,0);target[row]=old+1;bad=Path(prefix+'.bin')
with bad.open('wb')as f:
 f.write(header)
 for j,record in enumerate(records):
  if j!=n:f.write(record);continue
  nz=[(r,c)for r,c in sorted(target.items())if c];f.write(struct.pack('<I',len(nz)))
  for r,c in nz:
   ss=str(c).encode();f.write(struct.pack('<QIII',r,1,0,len(ss)));f.write(ss)
assert json.load(open(positive+'.json'))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
with Path(prefix+'.txt').open('w')as log:p=subprocess.run(['work/6099_curve_exact_integer_rows',str(bad),proposal,prefix,'4'],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode!=0 and'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(row)in Path(prefix+'.txt').read_text();sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest();assert sha(prefix+'.target0.literal.json.gz')==sha(positive+'.target0.literal.json.gz')
report={'status':'PASS_ACTUAL_AXIS_UNSELECTED_TARGET_ROW_CORRUPTION_REJECTS_SAME_PROPOSALS_AND_INTEGER_LITERAL','matrix_sha256':sha(matrix),'negative_sha256':sha(bad),'target_key':keys[n],'unselected_monomial_row':row,'old_coefficient':str(old),'new_coefficient':str(old+1),'same_target0_integer_literal_sha256':sha(prefix+'.target0.literal.json.gz'),'seconds':time.monotonic()-start}
Path(prefix+'_control.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
