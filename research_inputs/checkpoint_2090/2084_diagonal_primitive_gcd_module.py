import resource
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
import sys,json,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from pathlib import Path
import sympy as s
from flint import fmpq_poly
from scalar_quarter_native_pfaffians import native_pfaffians
from importlib.machinery import SourceFileLoader
Lmod=SourceFileLoader("localized_univariate","work/2076_univariate_localization.py").load_module();L,ZERO,ONE=Lmod.L,Lmod.ZERO,Lmod.ONE

start=time.monotonic();bound=120;u=s.Symbol('u',real=True);t=s.Symbol('t',real=True);rec=json.load(open('work/1943_traceful_compact_chi0.json'));N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,u+1) for co in row] for row in rec['kernel']]);N=(N*(u+1)*(u+2)).applyfunc(s.cancel);assert all(s.fraction(co)[1].is_number for co in N);native=native_pfaffians(N,(u,),());gg=native['context'].gens()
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
ss=[group(pp) for pp in raw];targets=[group(pp) for pp in tt];mons=sorted({mon for row in ss+targets for mon in row});mi={m:j for j,m in enumerate(mons)};rows={i:{mi[m]:co for m,co in row.items()} for i,row in enumerate(ss)};targets=[{mi[m]:co for m,co in row.items()} for row in targets];cols={j:set() for j in range(len(mons))};units={}
for i,row in rows.items():
 units[i]={j for j,co in row.items() if co.unit()}
 for j in row:cols[j].add(i)

# All initial coefficients are polynomials; keep source rows polynomial throughout.
for row in rows.values():
 for co in row.values():assert co.d==(0,0,0)
rows={i:{j:co.n for j,co in row.items()} for i,row in rows.items()};targets=[{j:co.n for j,co in row.items()} for row in targets]
def primitive(row):
 # Cancel only a common product of explicitly inverted linear factors.
 row=dict(row);removed=[0,0,0]
 for jj in range(3):
  pp=min(row.values(),key=lambda co:co.degree())
  if pp(-jj):continue
  common=pp.gcd(Lmod.power(jj,pp.degree()))
  for co in row.values():
   common=common.gcd(co)
   if common.degree()==0:break
  if common.degree()>0:
   removed[jj]=common.degree();new={}
   for col,co in row.items():
    qq,rem=divmod(co,common);assert not rem
    if qq:new[col]=qq
   row=new
 return row,removed
rows={i:primitive(row)[0] for i,row in rows.items()}
for ti,row in enumerate(targets):targets[ti]=primitive(row)[0]
Z=fmpq_poly([]);consts={i:{j for j,co in row.items() if co.degree()==0} for i,row in rows.items()};pivots=[];gcd_events=[];target_units=[[0,0,0] for row in targets]
print('PRIMITIVE_GCD_MODULE_START',len(rows),len(mons),'seconds',time.monotonic()-start,flush=True)
def checktime():
 if time.monotonic()-start>bound:raise TimeoutError('boundedpolynomialgcdmodule')
def addrow(row):
 row=primitive(row)[0]
 i=max(rows,default=-1)+1;rows[i]=row;consts[i]={j for j,co in row.items() if co.degree()==0}
 for j in row:cols[j].add(i)
 return i
try:
 while rows and not all(not row for row in targets):
  checktime();choice=None
  for i,uset in consts.items():
   if not uset:continue
   col=min(uset,key=lambda j:len(cols[j]));cost=(len(rows[i])-1)*(len(cols[col])-1)
   if choice is None or cost<choice[0]:choice=cost,i,col
  if choice is None:
   # Construct a column-gcd row over QQ[u], without introducing fractions.
   selected_col=None;selected_order=None;selected_gcd=None
   for col in sorted((j for j,rr in cols.items() if rr),key=lambda j:len(cols[j])):
    order=sorted(cols[col],key=lambda i:(rows[i][col].degree(),len(rows[i])));gg=None
    for i in order:
     checktime();gg=rows[i][col] if gg is None else gg.gcd(rows[i][col])
     if gg.degree()==0:break
    if Lmod.unit_info(tuple(gg)):
     selected_col=col;selected_order=order;selected_gcd=gg;break
   if selected_col is None:break
   col=selected_col;out=None;gg=None;used=[]
   for i in selected_order:
    checktime();pp=rows[i][col]
    if out is None:out=dict(rows[i]);gg=pp;used.append(i)
    else:
     gcd,aa,bb=gg.xgcd(pp)
     if gcd.degree()==gg.degree():continue
     assert aa*gg+bb*pp==gcd
     out={j:aa*out.get(j,Z)+bb*rows[i].get(j,Z) for j in set(out)|set(rows[i])};out={j:co for j,co in out.items() if co};gg=gcd;used.append(i)
    assert out[col]==gg
    if gg.degree()==selected_gcd.degree():break
   assert Lmod.unit_info(tuple(gg));i=addrow(out);choice=len(rows[i]),i,col;gcd_events.append({'rank':len(pivots),'column':col,'sources':used,'gcd':str(gg)});print('PRIMITIVE_GCD_EVENT',len(pivots),gg.degree(),len(used),flush=True)
  _,i,col=choice;row=rows.pop(i);consts.pop(i)
  for j in row:cols[j].remove(i)
  lc=row[col][row[col].degree()];prow={j:co/lc for j,co in row.items()};pivot=prow[col];assert Lmod.unit_info(tuple(pivot))
  for other in list(cols[col]):
   checktime();rr=rows[other];uset=consts[other];factor,rem=divmod(rr[col],pivot);assert not rem
   for count,(j,co) in enumerate(prow.items()):
    if count%100==0:checktime()
    old=j in rr;value=rr.get(j,Z)-factor*co
    if value:
     rr[j]=value
     if not old:cols[j].add(other)
     if value.degree()==0:uset.add(j)
     else:uset.discard(j)
    elif old:del rr[j];cols[j].remove(other);uset.discard(j)
   if not rr:del rows[other];del consts[other]
   else:
    rr,removed=primitive(rr);rows[other]=rr;consts[other]={j for j,co in rr.items() if co.degree()==0}
  for ti,rr in enumerate(targets):
   if col not in rr:continue
   factor,rem=divmod(rr[col],pivot)
   if rem:
    missing=pivot//pivot.gcd(rr[col]);info=Lmod.unit_info(tuple(missing));assert info
    target_units[ti]=[a+b for a,b in zip(target_units[ti],info[1])];rr={j:co*missing for j,co in rr.items()};targets[ti]=rr;factor,rem=divmod(rr[col],pivot);assert not rem
   for j,co in prow.items():
    value=rr.get(j,Z)-factor*co
    if value:rr[j]=value
    else:rr.pop(j,None)
  for ti,rr in enumerate(targets):
   if rr:targets[ti]=primitive(rr)[0]
  pivots.append(col)
  if len(pivots)%25==0:print('PRIMITIVE_GCD_PIVOTS',len(pivots),'active',len(rows),'seconds',round(time.monotonic()-start,2),'support',[len(row) for row in targets],'maxdegree',max((co.degree() for row in rows.values() for co in row.values()),default=-1),flush=True)
 report={'status':'ALL_TARGETS_PROVED' if all(not row for row in targets) else'PARTIAL','pivots':len(pivots),'members':[j for j,row in zip(indices,targets) if not row],'target_unit_exponents':target_units,'remaining_support':[len(row) for row in targets],'gcd_events':gcd_events,'seconds':time.monotonic()-start,'scope':'ExactlocalizedQQ[u]rowoperations;onlyknowncommonunitfactorscancelled;noASclaimunlessnecessityproved.'};print('PRIMITIVE_GCD_RESULT',report,flush=True)
except Exception as error:report={'status':'UNRESOLVED','pivots':len(pivots),'reason':type(error).__name__+':'+str(error)[-350:],'seconds':time.monotonic()-start};print('PRIMITIVE_GCD_UNRESOLVED',report,flush=True)
Path('work/2084_diagonal_primitive_gcd_module.json').write_text(json.dumps(report,indent=2)+'\n')
