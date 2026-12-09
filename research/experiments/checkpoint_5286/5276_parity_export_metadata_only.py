exec(open('work/5258_formIII_generic_necessary_plane_span.py').read().split('parameter=s.Rational')[0])
from flint import fmpq
import struct,math,hashlib
par=json.load(open('work/5271_formIII_parity_frames.json'));loc={'ell':ell}
NN=s.Matrix([[s.sympify(q,locals=loc)for q in row]for row in par['new_kernel']]);U=s.Matrix([[s.sympify(q,locals=loc)for q in row]for row in par['compact_basis']]);usigns=par['compact_signs'];fs=par['frame_signs']
nn=native_pfaffians(NN,(ell,),(ell,));ctx=nn['context'];gg=ctx.gens();P=nn['SS'];indices=[1,2,3,4,5,7,8,9]
def param(expr):return ctx.from_dict({(0,)*12+(m[0],):fmpq(str(c))for m,c in s.Poly(s.cancel(expr),ell,domain=s.QQ).terms()})
forms=[];formkeys=[]
for i in indices:
 row=(U[i,:]-vp[0][i]*U[10,:]-slopes[i]*U[11,:]).applyfunc(s.cancel)
 for sg in [1,-1]:
  expr=[row[k]if usigns[k]==sg else s.Integer(0)for k in range(12)];denpow=int(max((s.degree(s.fraction(c)[1],ell)for c in expr),default=0))
  form=sum((param(s.cancel(c*ell**denpow))*gg[k]for k,c in enumerate(expr)),ctx.constant(0))
  if form:forms.append(form);formkeys.append([i,sg,denpow])
source_keys=[];sources=[]
for pi,(ix,p)in enumerate(nn['sources']):
 pfsg=math.prod(fs[k]for k in ix)
 assert all(math.prod(usigns[k]**m[k]for k in range(12))==pfsg for m in p.monoms())
 for j in range(12):
  if pfsg*usigns[j]==1:sources.append(p*gg[j]);source_keys.append(pi*12+j)
assert all(math.prod(usigns[k]**m[k]for k in range(12))==1 for m in P.monoms())
targets=[P*f*f for f in forms]
base=Path('work/5273_formIII_parity_M5');scales=[]
scales=[math.lcm(*(int(c.denominator)for c in poly.to_dict().values()))for poly in sources+targets]
meta={'status':'FRESH_REFLECTION_EVEN_QQell_FORMIII_M5','source_columns':len(sources),'source_keys':source_keys,'target_columns':len(targets),'form_keys':formkeys,'cleared_psi_forms':[str(q)for q in forms],'column_integer_scales':scales,'binary_sha256':hashlib.sha256(base.with_suffix('.bin').read_bytes()).hexdigest(),'bytes':base.with_suffix('.bin').stat().st_size,'seconds':time.monotonic()-st};base.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n');print({k:v for k,v in meta.items()if k not in ['column_integer_scales','source_keys']},flush=True)
