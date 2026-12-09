"""Exact sparse QQ[z,z^-1] unit elimination of a selected generic character module."""
import sys,json,gzip,itertools,time,heapq,argparse
from pathlib import Path
sys.path.insert(0,'code')
import sympy as sy
from flint import fmpq,fmpq_poly,nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
parser=argparse.ArgumentParser();parser.add_argument('--character',type=int,choices=[0,1],default=0);parser.add_argument('--seconds',type=int,default=110);args=parser.parse_args();character=args.character;start=time.monotonic();z=sy.Symbol('z',real=True);rec=json.loads(gzip.decompress(Path('work/2555_character_kernel_polynomial_reduction.json.gz').read_bytes()));N=sy.Matrix([[sy.sympify(c,locals={'z':z})for c in row]for row in rec['polynomial_kernel']]);native=native_pfaffians(N,(z,),());ctx=native['context'];weights=rec['kernel_characters'];fw=rec['frame_characters'];gens=ctx.gens();prime=1000000007;at=2
class LP:
 __slots__=('lo','p')
 def __init__(self,p=0,lo=0):
  self.p=p if isinstance(p,fmpq_poly)else fmpq_poly([p]);self.lo=int(lo)
  if not self.p:self.lo=0;return
  k=0
  while not self.p[k]:k+=1
  if k:self.p=self.p.right_shift(k);self.lo+=k
 def __bool__(self):return bool(self.p)
 def __neg__(self):return LP(-self.p,self.lo)
 def __add__(self,other):
  if not self:return other
  if not other:return self
  lo=min(self.lo,other.lo);return LP(self.p.left_shift(self.lo-lo)+other.p.left_shift(other.lo-lo),lo)
 def __sub__(self,other):return self+-other
 def __mul__(self,other):return LP(self.p*other.p,self.lo+other.lo)
 def unit(self):return bool(self)and self.p.degree()==0
 def inverse_unit(self):assert self.unit();return LP(1/self.p[0],-self.lo)
 def enc(self):return[self.lo,[str(self.p[j])for j in range(self.p.degree()+1)]]
ZERO=LP();ONE=LP(1)
def gf(pp):
 out={}
 for m,c in pp.to_dict().items():
  mm=tuple(map(int,m[:12]));cc=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,int(m[-1]),prime)%prime;out[mm]=(out.get(mm,0)+cc)%prime
 return{m:c for m,c in out.items()if c}
mons=[]
for combo in itertools.combinations_with_replacement(range(12),5):
 m=[0]*12
 for j in combo:m[j]+=1
 if sum(weights[j]*m[j]for j in range(12))%2==character:mons.append(tuple(m))
mons.sort();lookup={m:j for j,m in enumerate(mons)};descriptors=[];modrows=[]
for ix,pp in native['sources']:
 parity=sum(fw[j]for j in ix)%2;poly=gf(pp)
 for j in range(12):
  if(parity+weights[j])%2!=character:continue
  row={}
  for m,c in poly.items():mm=list(m);mm[j]+=1;row[lookup[tuple(mm)]]=c
  descriptors.append((ix,j));modrows.append(row)
order=sorted(range(len(modrows)),key=lambda i:len(modrows[i]));dense=[]
for j in order:
 rr=[0]*len(mons)
 for k,c in modrows[j].items():rr[k]=c
 dense.append(rr)
E,rank=nmod_mat(dense,prime).transpose().rref();selected=[order[next(j for j in range(E.ncols())if E[k,j])]for k in range(rank)];del E,dense,modrows
print('CHARACTER_UNIT_MODULE_GF_BASIS',character,'RANK',rank,'COLS',len(mons),'SECONDS',time.monotonic()-start,flush=True)
def exact_row(pp):
 buckets={}
 for m,c in pp.to_dict().items():
  col=lookup[tuple(map(int,m[:12]))];e=int(m[-1]);entry=buckets.setdefault(col,{});entry[e]=entry.get(e,fmpq(0))+c
 out={}
 for col,terms in buckets.items():
  cc=[fmpq(0)]*(max(terms)+1)
  for e,c in terms.items():cc[e]=c
  value=LP(fmpq_poly(cc))
  if value:out[col]=value
 return out
source_descriptors=[descriptors[j]for j in selected];rows=[exact_row(native['pfaffian'](ix)*gens[j])for ix,j in source_descriptors];P=native['SS'];symbols=sy.symbols('v:12');change=sy.Matrix([[sy.sympify(c,locals={'z':z})for c in row]for row in rec['old_to_reduced_top_basis']]);oldvars=change*sy.Matrix(symbols)
def polynomial(expr):
 num,den=sy.cancel(expr).as_numer_denom();assert not set(den.free_symbols)-{z};poly=sy.Poly(num,*symbols,z,domain=sy.QQ);return ctx.from_dict({m:fmpq(int(c.p),int(c.q))for m,c in poly.terms()})
quadexpr=[oldvars[2]**2+oldvars[8]**2-2*oldvars[8]*oldvars[11],oldvars[9]**2]if character==0 else[oldvars[2]*(oldvars[11]-oldvars[8])];target_polys=[P*polynomial(expr)for expr in quadexpr];targets=[exact_row(pp)for pp in target_polys];colrows={}
for i,row in enumerate(rows):
 for col in row:colrows.setdefault(col,set()).add(i)
active=set(range(rank));versions=[0]*rank;histories=[{}for _ in range(rank)];target_histories=[{}for _ in targets];pivots=[];heap=[]
def enqueue(i):
 if any(c.unit()for c in rows[i].values()):heapq.heappush(heap,(len(rows[i]),i,versions[i]))
for i in active:enqueue(i)
while heap and time.monotonic()-start<args.seconds:
 _,i,version=heapq.heappop(heap)
 if i not in active or versions[i]!=version:continue
 unitcols=[col for col,c in rows[i].items()if c.unit()]
 if not unitcols:continue
 col=min(unitcols,key=lambda col:(len(colrows[col]),abs(rows[i][col].lo)));d=rows[i][col];inv=d.inverse_unit();pivot={j:c*inv for j,c in rows[i].items()};assert pivot[col].unit()and pivot[col].lo==0 and pivot[col].p[0]==1;k=len(pivots);pivots.append({'row':i,'column':col,'pivot':d});active.remove(i)
 for j in rows[i]:colrows[j].discard(i)
 affected=list(colrows[col])
 for r in affected:
  factor=rows[r][col];histories[r][k]=factor;del rows[r][col];colrows[col].discard(r)
  for j,c in pivot.items():
   if j==col:continue
   old=rows[r].get(j,ZERO);new=old-factor*c
   if new:
    rows[r][j]=new
    if not old:colrows.setdefault(j,set()).add(r)
   elif old:del rows[r][j];colrows[j].discard(r)
  versions[r]+=1;enqueue(r)
 for t,target in enumerate(targets):
  factor=target.get(col)
  if not factor:continue
  target_histories[t][k]=factor;del target[col]
  for j,c in pivot.items():
   if j==col:continue
   value=target.get(j,ZERO)-factor*c
   if value:target[j]=value
   else:target.pop(j,None)
 if len(pivots)%50==0:print('EXACT_LAURENT_UNIT_PIVOTS',character,len(pivots),'REMAIN',len(active),'NNZ',sum(len(rows[i])for i in active),'TARGET_NNZ',list(map(len,targets)),'SECONDS',time.monotonic()-start,flush=True)
status='UNIT_COMPLETE_TARGETS'if all(not target for target in targets)else'UNIT_REDUCTION_PARTIAL'
report={'status':status,'scope':'Exact QQ[z,z^-1] row operations, selectedGFbasis only; no necessityclaimuntil targetreconstruction certificate verified','character':character,'rank_selected_nonzero_GF_minor':rank,'unit_pivots':len(pivots),'remaining_rows':len(active),'remaining_nonzero_entries':sum(len(rows[i])for i in active),'target_residual_nonzero_entries':list(map(len,targets)),'seconds':time.monotonic()-start};print('EXACT_CHARACTER_UNIT_REDUCTION_RESULT',report,flush=True)
if len(active)>200:
 Path('work/2556_reduced_character_'+str(character)+'_unit_summary.json').write_text(json.dumps(report,indent=2)+chr(10))
else:
 state={'report':report,'monomials':[list(m)for m in mons],'source_descriptors':[[list(ix),j]for ix,j in source_descriptors],'active_rows':{str(i):{str(j):c.enc()for j,c in rows[i].items()}for i in active},'target_residuals':[{str(j):c.enc()for j,c in target.items()}for target in targets],'pivots':[{'row':p['row'],'column':p['column'],'pivot':p['pivot'].enc(),'normalized_row':{str(j):(c*p['pivot'].inverse_unit()).enc()for j,c in rows[p['row']].items()}}for p in pivots],'histories':[{str(k):c.enc()for k,c in h.items()}for h in histories],'target_histories':[{str(k):c.enc()for k,c in h.items()}for h in target_histories]};Path('work/2556_reduced_character_'+str(character)+'_unit_reduction.json.gz').write_bytes(gzip.compress(json.dumps(state,separators=(',',':')).encode(),9,mtime=0))
