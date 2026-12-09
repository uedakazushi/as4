from pathlib import Path
import json,sys,itertools,time,contextlib,io
from flint import fmpq,nmod_poly
exec(compile(Path('work/4039_t_axis_exact_setup.py').read_text(),'original_tensor_setup','exec'))
lit=json.load(open('work/4041_t_axis_exact_filtration.json'));aux=json.load(open('work/4040_t_axis_auxiliary_quadratic.json'))
def decb(d):
 def pp(ls):return B.context.from_dict({(int(j),):fmpq(c)for j,c in ls})
 return GaussianMultivariateFraction(B,pp(d['real']),pp(d['imag']),pp(d['den']))
def dec4(v):return NativeQuadraticFraction(F,NativeQuadraticFraction(H,decb(v[0]),decb(v[1])),NativeQuadraticFraction(H,decb(v[2]),decb(v[3])))
ppoints=[[(dec4(a),dec4(b))for a,b in row]for row in lit['points']];bq,cq=dec4(aux['b']),dec4(aux['c']);qsquare=bq*bq-4*cq
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),zero)for j in range(16)]for i in range(16)]
class Mod(int):
 def __new__(cls,v=0):return int.__new__(cls,int(v)%prime)
 def __add__(a,b):return Mod(int(a)+int(b))
 __radd__=__add__
 def __sub__(a,b):return Mod(int(a)-int(b))
 def __rsub__(a,b):return Mod(int(b)-int(a))
 def __mul__(a,b):return Mod(int(a)*int(b))
 __rmul__=__mul__
 def __truediv__(a,b):return Mod(int(a)*pow(int(b),-1,prime))
 def __rtruediv__(a,b):return Mod(int(b)*pow(int(a),-1,prime))
 def __neg__(a):return Mod(-int(a))
 def __pow__(a,b):return Mod(pow(int(a),b,prime))
 def norm(a):return a
class GF:
 def __init__(self):self.zero=Mod(0);self.one=Mod(1)
 def __call__(self,c):return Mod(c)
from apolar_native_quadratic_filtration import certify
from exact_multivariate_hilbert import hilbert
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));table={int(j):tuple(v)for j,v in ref['filtration'].items()};fac=list(json.load(open('work/4045_t_axis_exceptions_u.json'))['u_factors'].items());pending={5,7,8,9,10,11,12,13,14,15};records=[]
def rational(c):
 q=fmpq(c);return int(q.numerator)*pow(int(q.denominator)%prime,-1,prime)%prime
def save():Path('work/4118_exception_GF_probe.json').write_text(json.dumps({'status':'FINITE_FIELD_EXPLORATION_ONLY_NOT_CHARACTERISTIC_ZERO_PROOF','records':records,'pending_factor_indices':sorted(pending),'seconds':time.monotonic()-begin},indent=2)+'\n')
for prime in sp.primerange(1009,4000):
 if prime%4!=1:continue
 imod=int(sp.sqrt_mod(-1,prime,all_roots=True)[0]);K=GF()
 for idx in sorted(pending.copy()):
  label,cs=fac[idx]
  try:roots=nmod_poly([rational(c)for c in cs],prime).roots()
  except ValueError:continue
  found=False
  for ur,mult in roots:
   umod=int(ur);troots=sp.sqrt_mod(umod,prime,all_roots=True);droots=sp.sqrt_mod(umod-4,prime,all_roots=True);hroots=sp.sqrt_mod(4*umod-7,prime,all_roots=True)
   if not troots or not droots or not hroots:continue
   tm=int(troots[0]);nm=(-tm+int(droots[0]))*pow(2,-1,prime)%prime
   branch_records=[]
   for dm in hroots:
    dm=int(dm)
    try:eroots=sp.sqrt_mod(sh(F.square),prime,all_roots=True)
    except (ZeroDivisionError,ValueError):continue
    if not eroots:continue
    em=int(eroots[0])
    try:
     qroots=sp.sqrt_mod(sample(qsquare),prime,all_roots=True)
     if not qroots:continue
     qm=int(qroots[0]);points=[[Mod(sample(a)+qm*sample(b))for a,b in row]for row in ppoints];wd=[Mod(sample(c))for row in W for c in row];rr=[[Mod(sample(c))for c in row]for row in R]
    except (ZeroDivisionError,ValueError):
     branch_records.append({'dm':dm,'status':'POINT_COORDINATE_POLE'});continue
    passes=[];fails=[]
    for swap,shift in itertools.product(range(2),range(4)):
     order=([1,0]if swap else[0,1])+[2+(j+shift)%4 for j in range(4)];pts=[points[j]for j in order];spaces={int(j):[pts[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()}
     try:
      with contextlib.redirect_stdout(io.StringIO()):out=certify(wd,K,int,prime,spaces,pts,table,int(ref['full']))
      passes.append({'order':order,'norms':len(out['pivot_norms'])});break
     except (AssertionError,ZeroDivisionError,StopIteration)as exc:fails.append({'order':order,'failure':str(exc)})
    rec={'dm':dm,'em':em,'qm':qm,'point_distinct_count':len({tuple(p)for p in points}),'filtration_passes':passes,'filtration_failures':fails}
    if not passes:
     rels=[[(j//4,j%4,rr[j][k])for j in range(16)if rr[j][k]]for k in range(6)]
     with contextlib.redirect_stdout(io.StringIO()):dims,stages=hilbert(rels,K,5)
     rec['hilbert_dimensions_through_5']=dims
    branch_records.append(rec)
   if len(branch_records)==2:
    records.append({'factor_index':idx,'factor_degree':len(cs)-1,'prime':int(prime),'u':umod,'t':tm,'n':nm,'branches':branch_records});pending.remove(idx);save();print('GF_EXCEPTION_PROBE',idx,prime,umod,[(len(r.get('filtration_passes',[])),r.get('status'),r.get('hilbert_dimensions_through_5'))for r in branch_records],time.monotonic()-begin,flush=True);found=True;break
  if found:continue
 if not pending:break
save();print('GF_PROBE_COMPLETE_PENDING',pending,flush=True)
