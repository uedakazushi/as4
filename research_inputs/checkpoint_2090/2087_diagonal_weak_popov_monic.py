import resource
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
resource.setrlimit(resource.RLIMIT_CORE,(0,0))
import sys,json,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from pathlib import Path
import sympy as s
from flint import fmpq_poly
from scalar_quarter_native_pfaffians import native_pfaffians
from importlib.machinery import SourceFileLoader
Lmod=SourceFileLoader("localized_univariate","work/2076_univariate_localization.py").load_module();L,ZERO,ONE=Lmod.L,Lmod.ZERO,Lmod.ONE

start=time.monotonic();bound=90;u=s.Symbol('u',real=True);t=s.Symbol('t',real=True);rec=json.load(open('work/1943_traceful_compact_chi0.json'));N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,u+1) for co in row] for row in rec['kernel']]);N=(N*(u+1)*(u+2)).applyfunc(s.cancel);assert all(s.fraction(co)[1].is_number for co in N);native=native_pfaffians(N,(u,),());gg=native['context'].gens()
from scalar_quarter_fixed_projection_kernel import PAIRS
sw=[2,1,2,1,1,0,2,1,1,1,1,0];ee=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1];vw=[sw[PAIRS[j][0]]+sw[PAIRS[j][1]] for j in rec['free_rows']];ve=[ee[PAIRS[j][0]]*ee[PAIRS[j][1]] for j in rec['free_rows']];pe=1
for co in ee[:6]:pe*=co
for row,(j,k) in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert sw[j]+sw[k]==vw[col] and ee[j]*ee[k]==ve[col]
raw=[]
for ix,pp in native['sources']:
 if not pp:continue
 degree=sum(sw[j] for j in ix);char=1
 for j in ix:char*=ee[j]
 for j in range(12):
  if degree+vw[j]==11 and char*ve[j]==pe:raw.append(pp*gg[j])
indices=[j for j in range(12) if vw[j]==2];assert len(indices)==5;tt=[native['SS']*gg[j]**2 for j in indices]
def group(pp):
 dd={}
 for mon,co in pp.to_dict().items():
  wm=tuple(int(x) for x in mon[:12]);e=int(mon[12]);rr=dd.setdefault(wm,{});rr[e]=rr.get(e,0)+co
 out={}
 for wm,cc in dd.items():
  p=[0]*(max(cc)+1)
  for e,co in cc.items():p[e]=co
  value=L(fmpq_poly(p))
  if value:out[wm]=value
 return out
from importlib.machinery import SourceFileLoader
Popov=SourceFileLoader('weak_popov_monic','work/2087_weak_popov_monic.py').load_module();Popov.controls()
source=[]
for pp in raw:
 row=group(pp);assert all(co.d==(0,0,0) for co in row.values());source.append({m:co.n for m,co in row.items()})
targets=[]
for pp in tt:
 row=group(pp);assert all(co.d==(0,0,0) for co in row.values());targets.append({m:co.n for m,co in row.items()})
mons=sorted({m for row in source+targets for m in row});mi={m:j for j,m in enumerate(mons)};rows=[{mi[m]:co for m,co in row.items()} for row in source];targets=[{mi[m]:co for m,co in row.items()} for row in targets];print('D0_WEAK_POPOV_START',len(rows),len(mons),indices,flush=True)
try:
 basis,report=Popov.build_basis(rows,bound=90);print('D0_WEAK_POPOV_BASIS_PASS',report,flush=True)
 # Independent checks that all original sources reduce to zero.
 for row in rows:assert not Popov.remainder(row,basis)[0]
 multiplier=fmpq_poly([0,2,3,1]);remaining=targets;members=[];saturation=[]
 for exponent in range(17):
  for j,row in enumerate(remaining):
   if not row:continue
   reduced,steps=Popov.remainder(row,basis);remaining[j]=Popov.primitive(reduced)
  done=[j for j,row in zip(indices,remaining) if not row];print('D0_WEAK_POPOV_SATURATION',exponent,'members',done,'support',[len(row) for row in remaining],flush=True);saturation.append({'power':exponent,'members':done,'support':[len(row) for row in remaining]})
  if len(done)==5:break
  for j,row in enumerate(remaining):remaining[j]={col:co*multiplier for col,co in row.items()}
 report.update({'status':'ALL_GLOBAL_TARGETS_PROVED' if len(done)==5 else'PARTIAL','members':done,'saturation':saturation,'scope':'ExactQQ[u]unitrowoperationsandpolynomialreductions;onlyknownlinearcommonunitfactorsremoved;noASclaimunlessallglobalzerosproved.'});print('D0_WEAK_POPOV_RESULT',report['status'],done,flush=True)
except Exception as error:report={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:],'seconds':time.monotonic()-start};print('D0_WEAK_POPOV_UNRESOLVED',report,flush=True)
Path('work/2087_diagonal_weak_popov_monic.json').write_text(json.dumps(report,indent=2)+'\n')
