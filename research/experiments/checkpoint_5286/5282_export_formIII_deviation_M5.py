exec(open('work/5258_formIII_generic_necessary_plane_span.py').read().split('parameter=s.Rational')[0])
from flint import fmpq
import struct,math,hashlib
par=json.load(open('work/5281_formIII_deviation_coordinates.json'));NN=s.Matrix([[s.sympify(q,locals={'ell':ell})for q in row]for row in par['kernel']]);usigns=par['compact_signs'];fs=par['frame_signs']
nn=native_pfaffians(NN,(ell,),(ell,));ctx=nn['context'];gg=ctx.gens();P=nn['SS'];indices=par['error_coordinates'];forms=[gg[j]for j in indices];formkeys=indices
source_keys=[];sources=[]
for pi,(ix,p)in enumerate(nn['sources']):
 pfsg=math.prod(fs[k]for k in ix)
 assert all(math.prod(usigns[k]**m[k]for k in range(12))==pfsg for m in p.monoms())
 for j in range(12):
  if pfsg*usigns[j]==1:sources.append(p*gg[j]);source_keys.append(pi*12+j)
assert all(math.prod(usigns[k]**m[k]for k in range(12))==1 for m in P.monoms())
targets=[P*f*f for f in forms]
base=Path('work/5282_formIII_deviation_M5');scales=[]
with base.with_suffix('.bin').open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,len(sources),len(targets)))
 for j,poly in enumerate(sources+targets):
  shift=min(m[-1]for m in poly.monoms());poly=poly//gg[-1]**shift;dd=poly.to_dict();lc=math.lcm(*(int(c.denominator)for c in dd.values()));scales.append(lc);groups={}
  for m,c in dd.items():
   assert math.prod(usigns[k]**m[k]for k in range(12))==1
   row=sum(int(e)<<(4*k)for k,e in enumerate(m[:12]));groups.setdefault(row,[]).append((int(m[-1]),int(c*lc)))
  f.write(struct.pack('<II',source_keys[j]if j<len(sources)else 10000+j-len(sources),len(groups)))
  for row,ts in sorted(groups.items()):
   f.write(struct.pack('<QI',row,len(ts)))
   for e,c in ts:
    assert 0<=e<256;ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
meta={'status':'FRESH_REFLECTION_EVEN_DEVIATION_QQell_FORMIII_M5','source_columns':len(sources),'source_keys':source_keys,'target_columns':len(targets),'form_keys':formkeys,'cleared_psi_forms':[str(q)for q in forms],'column_integer_scales':scales,'binary_sha256':hashlib.sha256(base.with_suffix('.bin').read_bytes()).hexdigest(),'bytes':base.with_suffix('.bin').stat().st_size,'seconds':time.monotonic()-st};base.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n');print({k:v for k,v in meta.items()if k not in ['column_integer_scales','source_keys']},flush=True)
