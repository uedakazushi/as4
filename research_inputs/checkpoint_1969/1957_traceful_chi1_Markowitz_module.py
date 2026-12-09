import sys,time,json
sys.path.insert(0,'code')
from pathlib import Path
from functools import lru_cache
import sympy as s
from flint import fmpq_poly
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
start=time.monotonic();bound=240;rec=json.load(open('work/1943_traceful_compact_chi1.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(co,locals={'t':t}) for co in row] for row in rec['kernel']]);native=native_pfaffians(N,(t,),());gens=native['context'].gens();K=GaussianMultivariateFunctionField(t);allowed=K(t*(t-1)*(t+1)).real
fw=[(1,0),(1,1),(0,0),(1,1),(0,1),(0,0),(1,0),(0,1),(1,1),(1,1),(0,1),(1,0)];vw=[tuple(fw[PAIRS[j][0]][c]^fw[PAIRS[j][1]][c] for c in range(2)) for j in rec['free_rows']];Pweight=tuple(sum(fw[j][c] for j in range(6))%2 for c in range(2))
for j,(aa,bb) in enumerate(PAIRS):
 for k in range(12):
  if N[j,k]!=0:assert tuple(fw[aa][c]^fw[bb][c] for c in range(2))==vw[k]
raw=[]
for ix,pp in native['sources']:
 if not pp:continue
 weight=tuple(sum(fw[j][c] for j in ix)%2 for c in range(2))
 for j in range(12):
  if tuple(weight[c]^vw[j][c] for c in range(2))==Pweight:raw.append(pp*gens[j])
target_indices=[1,4,5,8,10];target_polys=[native['SS']*gens[j]*gens[j] for j in target_indices]

def realpoly(pp):return GaussianMultivariateFraction(K,pp,K.polynomial_zero,K.polynomial_one,False)
def group(pp):
 out={}
 for mon,co in pp.to_dict().items():out.setdefault(mon[:12],{})[(mon[12],)]=co
 return {wm:realpoly(K.context.from_dict(dd)) for wm,dd in out.items()}
source=[group(pp) for pp in raw];target=[group(pp) for pp in target_polys];mons=sorted({m for row in source+target for m in row});mi={m:j for j,m in enumerate(mons)};rows=[{mi[m]:co for m,co in row.items()} for row in source];targets=[{mi[m]:co for m,co in row.items()} for row in target]
unit_cache={}
def polyunit(pp):
 if not pp:return False
 key=str(pp)
 if key in unit_cache:return unit_cache[key]
 orig=key
 while pp.total_degree()>0:
  g=pp.gcd(allowed)
  if g.total_degree()==0:unit_cache[orig]=False;return False
  pp=pp//g
 
 if len(unit_cache)>50000:unit_cache.clear()
 unit_cache[orig]=True;return True

def unit(co):return not co.imag and polyunit(co.real) and polyunit(co.den)
def fpoly(pp):
 dd=pp.to_dict();aa=[0]*(max((m[0] for m in dd),default=-1)+1)
 for m,co in dd.items():aa[m[0]]=co
 return fmpq_poly(aa)
def gpoly(pp):return realpoly(K.context.from_dict({(j,):co for j,co in enumerate(pp) if co}))
def addrow(a,b,S,T):
 out={}
 for j in set(a)|set(b):
  co=S*a.get(j,K.zero)+T*b.get(j,K.zero)
  if co:out[j]=co
 return out
units=[{j for j,co in row.items() if unit(co)} for row in rows];piv=[];events=[];print('GLOBAL_MODULE_START',len(rows),len(mons),'targets',target_indices,flush=True)
try:
 for rank in range(min(len(rows),len(mons))):
  if time.monotonic()-start>bound:raise TimeoutError('boundedglobalmodule')
  counts={}
  for row in rows[rank:]:
   for column in row:counts[column]=counts.get(column,0)+1
  candidates=[]
  for rowindex in range(rank,len(rows)):
   if not units[rowindex]:continue
   column=min(units[rowindex],key=lambda jj:counts[jj]);cost=(len(rows[rowindex])-1)*(counts[column]-1)
   candidates.append((cost,rowindex,column))
  if not candidates:
   best=None
   for col in sorted({j for row in rows[rank:] for j in row}):
    selected=[];gg=None
    for _,i in sorted((rows[i][col].real.total_degree(),i) for i in range(rank,len(rows)) if col in rows[i]):
     pp=rows[i][col].real;gg=pp if gg is None else gg.gcd(pp);selected.append(i)
     if polyunit(gg):
      score=(len(selected),sum(len(rows[j]) for j in selected))
      if best is None or score<best[0]:best=(score,col,selected)
      break
    if time.monotonic()-start>bound:raise TimeoutError('boundedBezoutsearch')
   if best is None:break
   _,col,selected=best;out=None;gg=None;details=[]
   for i in selected:
    co=rows[i][col];assert not co.imag and polyunit(co.den);factor=realpoly(co.den);other={j:cc*factor for j,cc in rows[i].items()};pp=fpoly(co.real)
    if out is None:out=other;gg=pp;continue
    gcd,ss,tt=gg.xgcd(pp);assert ss*gg+tt*pp==gcd;out=addrow(out,other,gpoly(ss),gpoly(tt));gg=gcd;assert out[col]==gpoly(gg);details.append([str(ss),str(tt),str(gg)])
   assert unit(out[col]);rows.append(out);units.append({j for j,co in out.items() if unit(co)});i=len(rows)-1;candidates=[(len(out),i,col)];events.append({'column':col,'source_rows':selected,'Bezout_steps':details});print('GLOBAL_BEZOUT',rank,len(selected),flush=True)
  _,i,col=min(candidates);assert col not in piv;rows[rank],rows[i]=rows[i],rows[rank];units[rank],units[i]=units[i],units[rank];co=rows[rank][col];assert unit(co);prow={j:cc/co for j,cc in rows[rank].items()};rows[rank]=prow
  for other in range(rank+1,len(rows)):
   if other%50==0 and time.monotonic()-start>bound:raise TimeoutError('boundedinnerelimination')
   if col not in rows[other]:continue
   factor=rows[other][col];row=rows[other];uset=units[other]
   for j,cc in prow.items():
    value=row.get(j,K.zero)-factor*cc
    if value:
     row[j]=value
     if unit(value):uset.add(j)
     else:uset.discard(j)
    else:row.pop(j,None);uset.discard(j)
  piv.append(col)
  if len(piv)%25==0:print('GLOBAL_UNIT_RANK',len(piv),'seconds',round(time.monotonic()-start,2),flush=True)
 for target in targets:
  for rank,col in enumerate(piv):
   if col not in target:continue
   factor=target[col]
   for j,cc in rows[rank].items():
    value=target.get(j,K.zero)-factor*cc
    if value:target[j]=value
    else:target.pop(j,None)
 members=[j for j,row in zip(target_indices,targets) if not row];report={'rank':len(piv),'members':members,'Bezout_events':events,'remaining_target_support':[len(row) for row in targets],'scope':'ExactQQ[t,1/(t(t²-1))]unitoperations;notonlygenericfield','status':'PARTIAL'};print('GLOBAL_MODULE_RESULT',report['rank'],members,report['remaining_target_support'],flush=True)
except Exception as error:report={'status':'UNRESOLVED','rank':len(piv),'reason':type(error).__name__+':'+str(error)[-300:],'elapsed':time.monotonic()-start};print('GLOBAL_MODULE_UNRESOLVED',report,flush=True)
Path('work/1957_traceful_chi1_Markowitz_module.json').write_text(json.dumps(report,indent=2)+'\n')
