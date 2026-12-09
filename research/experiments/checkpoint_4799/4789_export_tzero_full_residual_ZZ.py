from pathlib import Path
import json,time,math,struct,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();path=Path('work/4143_tzero_exact_unit_prefix.json.state.txt');lines=iter(path.read_text().splitlines());head=next(lines).split();assert head==['AS4_QQ_UNIT_STATE','344','3'];pc=fmpq_mpoly_ctx.get(('x','y','z'));p=1009;cols=[];keys=[];values=[];rows=set();records=[];terms=0
for j in range(347):
 kind,key,n=next(lines).split();assert kind=='COL';key=int(key);dd={};vals={};LCM=1
 for k in range(int(n)):
  row,s=next(lines).split('\t',1);row=int(row);poly=fmpq_mpoly(s,pc);d=poly.to_dict();assert all(e[2]==0 for e in d);dd[row]=d;vals[row]=sum(int(c.numerator)*pow(int(c.denominator),-1,p)*2**e[0]*3**e[1] for e,c in d.items())%p
  for c in d.values():LCM=math.lcm(LCM,int(c.denominator))
 if j<344:cols.append(dd);keys.append(key);values.append(vals);rows.update(dd);records.append({'key':key,'integer_column_scale':str(LCM)})
try:next(lines);raise AssertionError('TRAILING_RECORDS')
except StopIteration:pass
out=Path('work/4789_tzero_full_residual_ZZ.bin');
with out.open('wb') as f:
 f.write(struct.pack('<IIII',0x4153344B,0,344,0))
 for col,key,rec in zip(cols,keys,records):
  LCM=int(rec['integer_column_scale']);f.write(struct.pack('<II',key,len(col)))
  for row,d in col.items():
   f.write(struct.pack('<QI',row,len(d)))
   for e,c in d.items():
    assert max(e)<256;co=int(c.numerator)*(LCM//int(c.denominator));s=str(co).encode();f.write(struct.pack('<II',int(e[0])|(int(e[1])<<8),len(s)));f.write(s);terms+=1
rowlist=sorted(rows);M=nmod_mat([[v.get(r,0) for v in values] for r in rowlist],p);R,rk=M.rref();assert rk==78;cp=[next(j for j in range(344) if R[i,j]) for i in range(78)];T=nmod_mat([[M[i,j] for i in range(len(rowlist))] for j in cp],p);RR,rk=T.rref();assert rk==78;rp=[next(j for j in range(len(rowlist)) if RR[i,j]) for i in range(78)];det=int(nmod_mat([[M[i,j] for j in cp] for i in rp],p).det());assert det
record={'status':'PREPARED_FULL_TZERO_RESIDUAL_ZZ_FOR_EXACT_SOURCE_RANK','input_path':str(path),'input_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'columns':344,'rows':len(rowlist),'terms':terms,'cleared_column_scales':records,'positive_78_minor':{'prime':p,'point':[2,3],'row_keys':[rowlist[i] for i in rp],'source_keys':[keys[j] for j in cp],'determinant':det},'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'seconds':time.monotonic()-st};Path('work/4789_tzero_full_residual_ZZ_metadata.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],terms,len(rowlist),record['seconds'],flush=True)
