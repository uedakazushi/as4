from pathlib import Path
import struct,io,json,time
st=time.monotonic();inp=io.BytesIO(Path('work/4502_discriminant_M4.bin').read_bytes());rd=lambda:struct.unpack('<I',inp.read(4))[0];rq=lambda:struct.unpack('<Q',inp.read(8))[0];magic,_,ns,nt=[rd()for _ in range(4)];a=[0,1,2,0,2,2,1,1,0];scales=json.load(open('work/4502_discriminant_M4.json'))['column_scales'];meta=[]
with Path('work/4506_discriminant_mu3_M4.bin').open('wb')as out:
 out.write(struct.pack('<IIII',magic,0,ns,nt))
 for j in range(ns+nt):
  key,n=rd(),rd();groups=[];ee=[]
  for z in range(n):
   row,nn=rq(),rd();weight=sum(a[k]*((row>>(4*k))&15)for k in range(9));ts=[]
   for _ in range(nn):
    e,ln=rd(),rd();s=inp.read(ln);en=e+scales[j]['r_power_removed']-weight;ts.append((en,s));ee.append(en)
   groups.append((row,ts))
  emin=min(ee,default=0);assert all((e-emin)%3==0 for e in ee),('MU3_FAILURE',j);out.write(struct.pack('<II',key,n))
  for row,ts in groups:
   out.write(struct.pack('<QI',row,len(ts)))
   for e,s in ts:out.write(struct.pack('<II',(e-emin)//3,len(s)));out.write(s)
  meta.append({'key':key,'r_monomial_removed_after_weight':emin})
assert not inp.read();Path('work/4506_discriminant_mu3_reweight.json').write_text(json.dumps({'variable_weights':a,'q':'r³','column_normalizations':meta,'seconds':time.monotonic()-st},indent=2)+'\n');print('ALL_MU3_WEIGHTS_EXACT',time.monotonic()-st)
