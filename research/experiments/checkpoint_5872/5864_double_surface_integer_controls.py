from pathlib import Path
import sys
binary=sys.argv[1]
base=Path(sys.argv[2]);base.mkdir(parents=True,exist_ok=True)
def path(name):return str(base/name)
import struct,json,gzip,subprocess
from flint import fmpq_mpoly_ctx,fmpq_mpoly
ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));s,q,_=ctx.gens();u=s+q;h=[1+u,s*q+u*u];cols=[[21*(q+1)*v for v in h],[14*(s+1)*v for v in h],[-15*(u+1)*v for v in h]]
def write(path,bad):
 with Path(path).open('wb') as f:
  f.write(struct.pack('<IIII',0x41533447,1,2,2));f.write(struct.pack('<III',1,2,3));f.write(struct.pack('<Q',10))
  for j,col in enumerate(cols):
   f.write(struct.pack('<I',2))
   for i,p in enumerate(col):
    if bad and j==2 and i==1:p=p+1
    dd=p.to_dict();f.write(struct.pack('<QI',10 if i==0 else 12,len(dd)))
    for ex,c in dd.items():
     assert c.denominator==1;b=str(c.numerator).encode();packed=int(ex[0])|(int(ex[1])<<8)|(int(ex[2])<<16);f.write(struct.pack('<II',packed,len(b)));f.write(b)
write(path('positive.bin'),False);write(path('negative.bin'),True);Path(path('proposals.txt')).write_text('(2*k+2)/(3*tau+3);\n(-5*k-5*tau-5)/(7*tau+7);\n')
for kind in ['positive','negative']:
 p=subprocess.run([binary,path(kind+'.bin'),path('proposals.txt'),path(kind),'2'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True);Path(path(kind)+'.txt').write_text(p.stdout)
 if kind=='positive':assert p.returncode==0
 else:assert p.returncode!=0 and 'ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=1 row=12' in p.stdout
for target,D,N in [(0,3*q+3,2*s+2),(1,7*q+7,-5*u-5)]:
 lit=json.loads(gzip.decompress(Path(path('positive.target'+str(target)+'.literal.json.gz')).read_bytes()));assert fmpq_mpoly(lit['common_denominator'],ctx)==D;assert len(lit['cleared_residual_source_numerators'])==1 and fmpq_mpoly(lit['cleared_residual_source_numerators'][0],ctx)==N
r={'status':'PASS_NATIVE_INTEGER_RATIONAL_CONTENT_AND_NONMINOR_NEGATIVE_CONTROLS','coefficients':['(2/3)(s+1)/(q+1)','(-5/7)(u+1)/(q+1)'],'integer_denominators':['3(q+1)','7(q+1)'],'integer_numerators':['2(s+1)','-5(u+1)'],'negative_nonminor_row':12};Path(path('integer_rational_content_controls.json')).write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
