from pathlib import Path
import json,struct,time,subprocess,hashlib
st=time.monotonic();matrix='work/6165_gaussian_combined_matrix.bin';proposal='work/6169_gaussian_proposals.txt';positive='work/6169_gaussian_integer_positive';prefix='work/6171_gaussian_actual_negative';data=Path(matrix).read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert magic==0x41533447;keys=struct.unpack_from('<'+'I'*(n+nt),data,16);minor=set(struct.unpack_from('<'+'Q'*n,data,16+4*(n+nt)));pos=16+4*(n+nt)+8*n;header=data[:pos];records=[];allrows=set();target=None
for j in range(n+nt):
 begin=pos;count=struct.unpack_from('<I',data,pos)[0];pos+=4;col={}
 for _ in range(count):
  row,nn=struct.unpack_from('<QI',data,pos);pos+=12;ab=[0,0]
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',data,pos);pos+=8;assert e in[0,1];ab[e]=int(data[pos:pos+nc]);pos+=nc
  allrows.add(row);col[row]=ab
 records.append(data[begin:pos])
 if j==n:target=col
assert pos==len(data);row=min(allrows-minor);old=target.get(row,[0,0])[:];target[row]=[old[0],old[1]+1];bad=Path(prefix+'.bin')
with bad.open('wb')as f:
 f.write(header)
 for j,record in enumerate(records):
  if j!=n:f.write(record);continue
  nz=[(r,ab)for r,ab in sorted(target.items())if any(ab)];f.write(struct.pack('<I',len(nz)))
  for r,ab in nz:
   ts=[(e,c)for e,c in enumerate(ab)if c];f.write(struct.pack('<QI',r,len(ts)))
   for e,c in ts:
    s=str(c).encode();f.write(struct.pack('<II',e,len(s)));f.write(s)
assert json.load(open(positive+'.json'))['status']=='PASS_EXACT_GAUSSIAN_INTEGER_ALL_SOURCE_ROWS'
r=subprocess.run(['work/6168_gaussian_integer_all_rows',str(bad),proposal,prefix],capture_output=True,text=True);Path(prefix+'.txt').write_text(r.stdout+r.stderr)
assert r.returncode!=0 and 'GAUSSIAN_EXACT_IDENTITY_REJECTED target=0 row='+str(row)in r.stderr,r.stderr
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert sha(prefix+'.target0.literal.json.gz')==sha(positive+'.target0.literal.json.gz')
report={'status':'PASS_ACTUAL_GAUSSIAN_UNSELECTED_IMAGINARY_TARGET_ROW_CORRUPTION_REJECTS_SAME_PROPOSAL_AND_INTEGER_LITERAL','matrix_sha256':sha(matrix),'negative_matrix_sha256':sha(bad),'target_key':keys[n],'unselected_row':row,'old_real_imag':list(map(str,old)),'new_real_imag':list(map(str,target[row])),'same_target0_precheck_literal_sha256':sha(prefix+'.target0.literal.json.gz'),'seconds':time.monotonic()-st}
Path(prefix+'_control.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
