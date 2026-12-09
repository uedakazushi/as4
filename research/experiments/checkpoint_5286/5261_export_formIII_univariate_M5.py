exec(open('work/5258_formIII_generic_necessary_plane_span.py').read().split('parameter=s.Rational')[0])
import struct,math,hashlib
from flint import fmpq,fmpq_mpoly_ctx
nn=native_pfaffians(N,(ell,),());ctx=nn['context'];gg=ctx.gens();P=nn['SS'];indices=[1,2,3,4,5,7,8,9]
def param(expr):
 return ctx.from_dict({(0,)*12+(m[0],):fmpq(str(c))for m,c in s.Poly(s.cancel(expr),ell,domain=s.QQ).terms()})
# ell^2*Psi is polynomial; only ell will be inverted.
forms=[gg[i]*gg[-1]**2-param(ell**2*vp[0][i])*gg[10]-param(ell**2*slopes[i])*gg[11]for i in indices]
sources=[p*g for ix,p in nn['sources']for g in gg[:12]];targets=[P*f*f for f in forms]
base=Path('work/5261_formIII_QQell_M5');scales=[]
with base.with_suffix('.bin').open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,len(sources),len(targets)))
 for j,poly in enumerate(sources+targets):
  dd=poly.to_dict();lc=math.lcm(*(int(c.denominator)for c in dd.values()));scales.append(lc);groups={}
  for m,c in dd.items():
   row=sum(int(e)<<(4*k)for k,e in enumerate(m[:12]));groups.setdefault(row,[]).append((int(m[-1]),int(c*lc)))
  f.write(struct.pack('<II',j if j<len(sources)else 10000+j-len(sources),len(groups)))
  for row,ts in sorted(groups.items()):
   f.write(struct.pack('<QI',row,len(ts)))
   for e,c in ts:
    assert 0<=e<256;ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
meta={'status':'FRESH_QQell_FORMIII_M5_5940_ORIGINAL_PF_TIMES_V_COLUMNS_EIGHT_P_PSI_SQUARED_TARGETS','source_columns':len(sources),'target_columns':len(targets),'cleared_psi_forms':[str(q)for q in forms],'column_integer_scales':scales,'binary_sha256':hashlib.sha256(base.with_suffix('.bin').read_bytes()).hexdigest(),'bytes':base.with_suffix('.bin').stat().st_size,'seconds':time.monotonic()-st}
base.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n');print({k:v for k,v in meta.items()if k!='column_integer_scales'},flush=True)
