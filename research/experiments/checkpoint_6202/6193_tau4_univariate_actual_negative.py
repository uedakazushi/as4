from pathlib import Path
import json,struct,time,subprocess,hashlib,sys
st=time.monotonic();matrix=sys.argv[1]if len(sys.argv)>1 else'work/6190_tau4_univariate_matrix.bin';proposal=sys.argv[2]if len(sys.argv)>2 else'work/6191_tau4_univariate_proposals.txt';positive=sys.argv[3]if len(sys.argv)>3 else'work/6191_tau4_univariate_integer_positive';prefix=sys.argv[4]if len(sys.argv)>4 else'work/6193_tau4_univariate_actual_negative';data=Path(matrix).read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert(magic,n,nr,nt)==(0x41533447,1082,1360,8);keys=struct.unpack_from('<'+'I'*(n+nt),data,16);minor=set(struct.unpack_from('<'+'Q'*n,data,16+4*(n+nt)));pos=16+4*(n+nt)+8*n;header=data[:pos];records=[];allrows=set();target=None
for j in range(n+nt):
 begin=pos;count=struct.unpack_from('<I',data,pos)[0];pos+=4;col={}
 for _ in range(count):
  row,nn=struct.unpack_from('<QI',data,pos);pos+=12;dd={}
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',data,pos);pos+=8;dd[e]=int(data[pos:pos+nc]);pos+=nc
  allrows.add(row);col[row]=dd
 records.append(data[begin:pos])
 if j==n:target=col
assert pos==len(data);row=min(allrows-minor);target.setdefault(row,{});old=target[row].get(0,0);target[row][0]=old+1
bad=Path(prefix+'.bin')
with bad.open('wb')as f:
 f.write(header)
 for j,rec in enumerate(records):
  if j!=n:f.write(rec);continue
  nz=[(r,dd)for r,dd in sorted(target.items())if any(dd.values())];f.write(struct.pack('<I',len(nz)))
  for r,dd in nz:
   ts=[(e,c)for e,c in sorted(dd.items())if c];f.write(struct.pack('<QI',r,len(ts)))
   for e,c in ts:
    v=str(c).encode();f.write(struct.pack('<II',e,len(v)));f.write(v)
assert json.load(open(positive+'.json'))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
with Path(prefix+'.txt').open('w')as log:r=subprocess.run(['work/6099_curve_exact_integer_rows',str(bad),proposal,prefix,'4'],stdout=log,stderr=subprocess.STDOUT)
assert r.returncode!=0 and 'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(row)in Path(prefix+'.txt').read_text()
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(prefix+'.target0.literal.json.gz')==sha(positive+'.target0.literal.json.gz')
out={'status':'PASS_ACTUAL_UNIVARIATE_TAU4_UNSELECTED_ROW_CORRUPTION_REJECTS_SAME_PROPOSALS_AND_PRECHECK_INTEGER_LITERAL','source_sha256':sha(matrix),'negative_sha256':sha(bad),'target_key':keys[n],'unselected_row':row,'changed_k_power':0,'old_integer_coefficient':str(old),'new_integer_coefficient':str(old+1),'same_target0_precheck_literal_sha256':sha(prefix+'.target0.literal.json.gz'),'seconds':time.monotonic()-st}
Path(prefix+'_control.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
