import sys,json,time
sys.path.insert(0,'code');sys.path.insert(0,'work')
from pathlib import Path
import sympy as s
from flint import fmpq_poly
from scalar_quarter_native_pfaffians import native_pfaffians
from importlib.machinery import SourceFileLoader
Lmod=SourceFileLoader("localized_univariate","work/2076_univariate_localization.py").load_module();L,ZERO,ONE=Lmod.L,Lmod.ZERO,Lmod.ONE

start=time.monotonic();bound=180;u=s.Symbol('u',real=True);t=s.Symbol('t',real=True);rec=json.load(open('work/1943_traceful_compact_chi0.json'));N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,u+1) for co in row] for row in rec['kernel']]);N=(N*(u+1)*(u+2)).applyfunc(s.cancel);assert all(s.fraction(co)[1].is_number for co in N);native=native_pfaffians(N,(u,),());gg=native['context'].gens()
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
pivots=[];bezout=[];print('EIGEN_V2_D0_START',len(rows),len(mons),indices,'seconds',time.monotonic()-start,flush=True)
def checktime():
 if time.monotonic()-start>bound:raise TimeoutError('boundedlocalizedmodule180seconds_eigenbasis_v2')
def newrow(row):
 ind=max(rows,default=-1)+1
 while ind in rows:ind+=1
 rows[ind]=row;units[ind]={j for j,co in row.items() if co.unit()}
 for j in row:cols[j].add(ind)
 return ind
try:
 while rows and not all(not row for row in targets):
  checktime();choice=None
  for i,uset in units.items():
   if not uset:continue
   col=min(uset,key=lambda j:len(cols[j]));cost=(len(rows[i])-1)*(len(cols[col])-1)
   if choice is None or cost<choice[0]:choice=cost,i,col
  if choice is None:
   found=None
   for col in sorted((j for j,rr in cols.items() if rr),key=lambda j:len(cols[j])):
    selected=sorted(cols[col],key=lambda i:rows[i][col].n.degree());out=None;g=None;parts=[]
    for i in selected:
     checktime();co=rows[i][col];other={j:value*L(co.denominator()) for j,value in rows[i].items()};p=co.n
     if out is None:out=other;g=p;parts.append(i)
     else:
      gcd,aa,bb=g.xgcd(p)
      if gcd.degree()==g.degree():continue
      assert aa*g+bb*p==gcd
      out={j:L(aa)*out.get(j,ZERO)+L(bb)*other.get(j,ZERO) for j in set(out)|set(other)};out={j:co for j,co in out.items() if co};g=gcd;parts.append(i)
     if L(g).unit():found=out,col,parts;break
    if found:break
   if found is None:break
   out,col,parts=found;i=newrow(out);choice=len(out),i,col;bezout.append({'column':col,'source_rows':parts});print('EIGEN_V2_D0_BEZOUT',len(pivots),len(parts),flush=True)
  _,i,col=choice;row=rows.pop(i);units.pop(i)
  for j in row:cols[j].remove(i)
  iv=row[col].inverse();prow={j:co*iv for j,co in row.items()};assert prow[col]==ONE
  for other in list(cols[col]):
   checktime();rr=rows[other];uset=units[other];factor=rr[col]
   for count,(j,co) in enumerate(prow.items()):
    if count%100==0:checktime()
    old=j in rr;value=rr.get(j,ZERO)-factor*co
    if value:
     rr[j]=value
     if not old:cols[j].add(other)
     if value.unit():uset.add(j)
     else:uset.discard(j)
    elif old:del rr[j];cols[j].remove(other);uset.discard(j)
   if not rr:del rows[other];del units[other]
  for rr in targets:
   if col not in rr:continue
   factor=rr[col]
   for j,co in prow.items():
    value=rr.get(j,ZERO)-factor*co
    if value:rr[j]=value
    else:rr.pop(j,None)
  pivots.append(col)
  if len(pivots)%25==0:print('EIGEN_V2_D0_PIVOTS',len(pivots),'active',len(rows),'seconds',round(time.monotonic()-start,2),'targetsupport',[len(row) for row in targets],flush=True)
 result={'status':'ALL_TARGETS_PROVED' if all(not row for row in targets) else'PARTIAL','pivots':len(pivots),'members':[j for j,row in zip(indices,targets) if not row],'remaining_support':[len(row) for row in targets],'Bezout':bezout,'seconds':time.monotonic()-start,'scope':'ExactQQ[u,1/(u(u+1)(u+2))]unitrowoperations,allallowedfibers;noASclaimunlessalltargetsproved.'};print('EIGEN_V2_D0_RESULT',result,flush=True)
except Exception as error:result={'status':'UNRESOLVED','pivots':len(pivots),'reason':type(error).__name__+':'+str(error)[-300:],'seconds':time.monotonic()-start};print('EIGEN_V2_D0_UNRESOLVED',result,flush=True)
Path('work/2080_diagonal_eigen_v2_module.json').write_text(json.dumps(result,indent=2)+'\n')
