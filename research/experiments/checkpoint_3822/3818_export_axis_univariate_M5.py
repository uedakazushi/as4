from pathlib import Path
import struct,json,time
s=Path('work/3636_firstI_x_axis_exact_CAS.py').read_text();s=s[:s.index('for boundary,budget')];exec(compile(s,'axis_QQ_univariate_original_Pf','exec'));st=time.monotonic();prime=1009;odd={0,2,5,7,9,10};sources=[]
def grouped(q):
 out={}
 for m,c in q.to_dict().items():
  vk=sum(int(m[j])<<(4*j)for j in range(12));e=int(m[12]);num,den=int(c.numerator),int(c.denominator);assert e<256 and abs(num)<2**63 and den<2**64;out.setdefault(vk,[]).append((e,num,den))
 return out
for i,ix in enumerate(itertools.combinations(range(12),8)):
 q=pf(ix);dd=q.to_dict();parities={sum(m[j]for j in odd)%2 for m in dd};assert len(parities)==1;parity=int(next(iter(parities)));co=grouped(q)
 for j in range(12):
  if(parity+int(j in odd))%2==1:sources.append((i*12+j,co,1<<(4*j)))
assert len(sources)==2970
Ls=[sum((fmpq_mpoly(c,param).compose(x,z,z)*v[k]for k,c in enumerate(row)),z)for row in D['linear_rows']];targets=[(5940+j,grouped(P*L*v[11]),0)for j,L in enumerate(Ls)]
for exact in[False,True]:
 path=Path('work/3818_axis_M5_'+('QQ'if exact else'GF')+'.bin')
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x41533451 if exact else 0x4153344D,0 if exact else prime,len(sources),3))
  for key,co,shift in sources+targets:
   f.write(struct.pack('<II',key,len(co)))
   for vk,terms in co.items():
    f.write(struct.pack('<QI',vk+shift,len(terms)))
    for e,a,b in terms:f.write(struct.pack('<IqQ',e,a,b)if exact else struct.pack('<II',e,a*pow(b,-1,prime)%prime))
 print('EXPORTED_UNIVARIATE_AXIS_M5',str(path),path.stat().st_size,'seconds',time.monotonic()-st,flush=True)
Path('work/3818_axis_M5_export.json').write_text(json.dumps({'scope':'OriginalPf495*VoddsectorovertheaxisQQ[x];threePLv11targets,no3Lassumption','source_count':len(sources),'source_keys':[key for key,_,_ in sources],'target_count':3,'seconds':time.monotonic()-st},indent=2)+'\n')
