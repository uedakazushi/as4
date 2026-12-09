from pathlib import Path
import struct,json,subprocess,time
from fractions import Fraction
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau'));k,t=ctx.gens();one=ctx.constant(1);delta=k*k-k*t+2*k+1
def write(path,cols,ns):
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,ns,len(cols)-ns))
  for j,col in enumerate(cols):
   f.write(struct.pack('<II',j if j<ns else 3000+j-ns,len(col)))
   for row,p in sorted(col.items()):
    f.write(struct.pack('<QI',row,len(p)))
    for ex,c in p.to_dict().items():
     assert c.denominator==1;v=str(c).encode();f.write(struct.pack('<II',int(ex[0])|(int(ex[1])<<8),len(v)));f.write(v)
def read(path):
 raw=path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;pos=16;out=[]
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={}
  for _ in range(nr):
   row,n=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
   for _ in range(n):
    ex,nc=struct.unpack_from('<II',raw,pos);pos+=8;dd[(ex&255,ex>>8)]=int(raw[pos:pos+nc]);pos+=nc
   col[row]=ctx.from_dict(dd)
  out.append((key,col))
 assert pos==len(raw);return ns,out
F=[{4:t-2,64:k-1},{64:delta,1024:t-4}];a=k+t;b=k*t+1;good={r:a*F[0].get(r,ctx.constant(0))+b*F[1].get(r,ctx.constant(0))for r in [4,64,1024]};bad=dict(good);bad[16384]=one
base=Path('work/6342_curve_unit_fixture');source=Path(str(base)+'.bin');write(source,F+[good,bad],2)
subprocess.run(['work/6340_known_curve_unit_prefix',str(source),str(base),'10'],check=True,stdout=subprocess.DEVNULL)
rep=json.load(open(str(base)+'_report.json'));ns,out=read(Path(str(base)+'_residual.bin'));assert rep['unit_pivots']==2 and ns==0;assert out[0]==(3000,{})and set(out[1][1])=={16384}
u=rep['target_unit_scales'][1];q=Fraction(u['QQscalar']);num=ctx.constant(q.numerator);den=ctx.constant(q.denominator)
for f,e in zip(rep['unit_factors'],u['factor_powers']):
 p=fmpq_mpoly(f,ctx)
 if e>=0:num*=p**e
 else:den*=p**(-e)
assert out[1][1][16384]*den==num
prescribed=Path('work/6342_curve_unit_fixture_replay');subprocess.run(['work/6340_known_curve_unit_prefix',str(source),str(prescribed),'10',str(base)+'_pivots.txt'],check=True,stdout=subprocess.DEVNULL)
assert Path(str(base)+'_residual.bin').read_bytes()==Path(str(prescribed)+'_residual.bin').read_bytes();assert json.load(open(str(base)+'_report.json'))['target_unit_scales']==json.load(open(str(prescribed)+'_report.json'))['target_unit_scales']
outside=Path('work/6342_unlisted_factor_fixture');write(Path(str(outside)+'.bin'),[{4:(k+3)*(t+7),64:(k+3)*(t+11)},{4:one}],1)
subprocess.run(['work/6340_known_curve_unit_prefix',str(outside)+'.bin',str(outside),'10'],check=True,stdout=subprocess.DEVNULL);assert json.load(open(str(outside)+'_report.json'))['unit_pivots']==0
nn,rr=read(Path(str(outside)+'_residual.bin'));assert nn==1 and rr[0][1]=={4:(k+3)*(t+7),64:(k+3)*(t+11)}
report={'status':'PASS_KNOWN_CURVE_UNIT_PREFIX_POSITIVE_NONMEMBER_UNIT_MULTIPLIER_REPLAY_AND_UNLISTED_FACTOR_CONTROLS','checks':['two nonmonomial known-factor pivots','actual known source combination reduces to zero','nonmember target survives','recorded signed factor unit multiplier checked exactly as rational polynomial identity','prescribed replay complete binary and all target scales match','common unlisted factor k+3 is not divided and does not yield a pivot'],'seconds':time.monotonic()-st};Path('work/6342_known_curve_unit_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
