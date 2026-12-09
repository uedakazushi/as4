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
base=Path('work/6356_curve_unit_fixture');source=Path(str(base)+'.bin');write(source,F+[good,bad],2)
subprocess.run(['work/6355_generic_k_known_tau_unit_prefix',str(source),str(base),'10'],check=True,stdout=subprocess.DEVNULL)
rep=json.load(open(str(base)+'_report.json'));ns,out=read(Path(str(base)+'_residual.bin'));assert rep['unit_pivots']==2 and ns==0;assert out[0]==(3000,{})and set(out[1][1])=={16384}
u=rep['target_unit_scales'][1];num=fmpq_mpoly(u['coefficient_k_numerator'],ctx);den=fmpq_mpoly(u['coefficient_k_denominator'],ctx)
for f,e in zip(rep['unit_factors'],u['factor_powers']):
 p=fmpq_mpoly(f,ctx)
 if e>=0:num*=p**e
 else:den*=p**(-e)
assert out[1][1][16384]*den==num
prescribed=Path('work/6356_curve_unit_fixture_replay');subprocess.run(['work/6355_generic_k_known_tau_unit_prefix',str(source),str(prescribed),'10',str(base)+'_pivots.txt'],check=True,stdout=subprocess.DEVNULL)
assert Path(str(base)+'_residual.bin').read_bytes()==Path(str(prescribed)+'_residual.bin').read_bytes();assert json.load(open(str(base)+'_report.json'))['target_unit_scales']==json.load(open(str(prescribed)+'_report.json'))['target_unit_scales']
outside=Path('work/6356_unlisted_factor_fixture');write(Path(str(outside)+'.bin'),[{4:(k+3)*(t+7),64:(k+3)*(t+11)},{4:one}],1)
subprocess.run(['work/6355_generic_k_known_tau_unit_prefix',str(outside)+'.bin',str(outside),'10'],check=True,stdout=subprocess.DEVNULL);assert json.load(open(str(outside)+'_report.json'))['unit_pivots']==0
nn,rr=read(Path(str(outside)+'_residual.bin'));assert nn==1 and rr[0][1]=={4:t+7,64:t+11}
assert any(fmpq_mpoly(v,ctx)==k+3 for v in json.load(open(str(outside)+'_report.json'))['inverted_coefficient_k_polynomials'])
# An unlisted tau factor is retained even when the remaining factors depend only on k.
unlisted=Path('work/6356_unlisted_tau_factor_fixture');original={4:(t+7)*(k+3),64:(t+7)*(k+5)};write(Path(str(unlisted)+'.bin'),[original,{4:one}],1)
subprocess.run(['work/6355_generic_k_known_tau_unit_prefix',str(unlisted)+'.bin',str(unlisted),'10'],check=True,stdout=subprocess.DEVNULL);assert json.load(open(str(unlisted)+'_report.json'))['unit_pivots']==0;nn,rr=read(Path(str(unlisted)+'_residual.bin'));assert rr[0][1]==original
# An actual target division by k+3 must remain in the global inverted-coefficient log.
inverse=Path('work/6356_target_k_inverse_fixture');write(Path(str(inverse)+'.bin'),[{4:one},{16384:(k+3)*(t+7)}],1)
subprocess.run(['work/6355_generic_k_known_tau_unit_prefix',str(inverse)+'.bin',str(inverse),'10'],check=True,stdout=subprocess.DEVNULL);q=json.load(open(str(inverse)+'_report.json'));nn,rr=read(Path(str(inverse)+'_residual.bin'));assert rr[0][1]=={16384:t+7};u=q['target_unit_scales'][0];assert fmpq_mpoly(u['coefficient_k_numerator'],ctx)*(k+3)==fmpq_mpoly(u['coefficient_k_denominator'],ctx);assert any(fmpq_mpoly(v,ctx)==k+3 for v in q['inverted_coefficient_k_polynomials'])
# A k-dependent pivot multiplier is tracked in the numerator of the target unit.
multiplier=Path('work/6356_target_k_multiplier_fixture');F={4:k+3,64:t+7};good={r:(k+t)*p for r,p in F.items()};write(Path(str(multiplier)+'.bin'),[F,good,{4:one,16384:one}],1)
subprocess.run(['work/6355_generic_k_known_tau_unit_prefix',str(multiplier)+'.bin',str(multiplier),'10'],check=True,stdout=subprocess.DEVNULL);q=json.load(open(str(multiplier)+'_report.json'));nn,rr=read(Path(str(multiplier)+'_residual.bin'));assert nn==0 and not rr[0][1]and rr[1][1]=={64:-t-7,16384:k+3};u=q['target_unit_scales'][1];assert fmpq_mpoly(u['coefficient_k_numerator'],ctx)==(k+3)*fmpq_mpoly(u['coefficient_k_denominator'],ctx)
report={'status':'PASS_GENERIC_K_PREFIX_POSITIVE_NONMEMBER_EXACT_RF_UNIT_REPLAY_ALL_K_INVERSE_LOGGING_AND_UNLISTED_TAU_FACTOR_CONTROLS','checks':['known source combination vanishes','nonmember survives','exact k-rational unit multiplier','prescribed replay binary and target units','arbitrary common k+3 admitted and logged from source normalization','unlisted tau+7 not divided or used as pivot','target k+3 inverse explicitly logged even if other units cancel','target k+3 numerator multiplier tracked'],'seconds':time.monotonic()-st};Path('work/6356_generic_k_unit_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
