"""Actual whole-column specialization of the all-Pf H residual at four holes."""
from pathlib import Path
import hashlib,json,math,struct,time
from flint import fmpq
start=time.monotonic();path=Path('work/6634_full_H_inherit_258_residual.bin');data=path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B and nt==3
results=[]
for label,k in [('minus_two',fmpq(-2)),('minus_half',fmpq(-1,2)),('seven',fmpq(7)),('minus_43_over_five',fmpq(-43,5))]:
 assert all(v for v in [k,k-1,k+1,k+5,k-4,k-13,k**3+k*k+17*k+5])
 pos=16;norms=[];out=Path('work/6657_H_PB_'+label+'_source.bin');powers=[k**i for i in range(256)]
 with out.open('wb')as f:
  f.write(data[:16])
  for j in range(ns+nt):
   key,nr=struct.unpack_from('<II',data,pos);pos+=8;col={}
   for _ in range(nr):
    word,nn=struct.unpack_from('<QI',data,pos);pos+=12;v=fmpq(0)
    for _ in range(nn):
     e,nc=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+nc]);pos+=nc;assert e<256;v+=c*powers[e]
    if v:col[word]=v
   den=math.lcm(*(int(v.denominator)for v in col.values()))if col else 1
   g=math.gcd(*(abs(int(v*den))for v in col.values()))if col else 1
   norms.append({'key':key,'QQscale':str(fmpq(den,g)),'zero_without_division':not bool(col)})
   f.write(struct.pack('<II',key,len(col)))
   for word,v in sorted(col.items()):
    bs=str(int(v*den)//g).encode();f.write(struct.pack('<QIII',word,1,0,len(bs)));f.write(bs)
 assert pos==len(data)
 r={'label':label,'kappa':str(k),'tau':str(6*(k-1)/(k+5)),'source_path':str(path),'source_sha256':hashlib.sha256(data).hexdigest(),'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'output_bytes':out.stat().st_size,'all_seven_H_prefix_units_nonzero':True,'whole_column_QQ_unit_scales':norms};results.append(r)
 print('EXACT_SPECIALIZED_H_PB_SOURCE_ONLY',label,r['output_bytes'],time.monotonic()-start,flush=True)
Path('work/6657_H_PB_four_exception_sources.json').write_text(json.dumps({'status':'EXACT_FOUR_H_PB_EXCEPTION_SOURCE_SPECIALIZATIONS_ONLY_NOT_NECESSITY','records':results,'seconds':time.monotonic()-start},indent=2)+'\n')
