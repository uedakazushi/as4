"""Verify four candidate linear necessities from original size-eight Pfaffians."""
import sys,json,gzip,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import fmpq,nmod_mat,fmpq_mat
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();z=s.Symbol('z',real=True);prime=1000000007
literal=json.loads(gzip.decompress(Path('work/2615_reduced_y_line_basis.json.gz').read_bytes()));N=s.Matrix([[s.sympify(c,locals={'z':z})for c in row]for row in literal['polynomial_kernel']]);N[:,10]=N[:,10]+s.Rational(3,4)*N[:,4]+N[:,8]
nn=native_pfaffians(N,(z,),());ctx=nn['context'];g=ctx.gens();P=nn['SS'];fw=[2,1,0,0,2,1,2,2,1,1,0,0]
L=[2*g[11]*g[-1]+2*g[4]-g[8],g[7]*g[-1]+3*g[2]+g[5]-6*g[11],g[3]*g[-1]-g[2]-g[5]-g[6]+2*g[11],g[1]*g[-1]-4*g[4]*g[-1]+2*g[8]*g[-1]-3*g[7]-4*g[9]];chars=[2,1,1,0];records=[]
for char in [0,1,2]:
 sources=[];descriptors=[]
 for ix,p in nn['sources']:
  if not p:continue
  for e in range(4):
   if(sum(fw[i]for i in ix)-2*e)%3==char:sources.append(p*g[-1]**e);descriptors.append([list(ix),e])
 indices=[i for i,c in enumerate(chars)if c==char];targets=[P*L[i]for i in indices]
 mons=sorted({tuple(map(int,m))for p in sources+targets for m in p.to_dict()});lookup={m:j for j,m in enumerate(mons)}
 def row(p,columns=None,mod=False):
  out=[0]*(len(mons)if columns is None else len(columns));where=lookup if columns is None else columns
  for m,c in p.to_dict().items():
   m=tuple(map(int,m))
   if m in where:out[where[m]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime if mod else c
  return out
 MM=nmod_mat([row(p,mod=True)for p in sources],prime);E,rank=MM.rref();cc=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];T=nmod_mat([row(p,mod=True)for p in targets],prime);coeff=nmod_mat([[int(T[i,j])for j in cc]+[0]*(E.nrows()-rank)for i in range(T.nrows())],prime);rem=T-coeff*E
 if any(rem[i,j]for i in range(rem.nrows())for j in range(rem.ncols())):print('NO_DEGREE_BOUND_LINEAR_WITNESS',char,rank,time.monotonic()-start,flush=True);continue
 EE,rrank=MM.transpose().rref();rr=[next(j for j in range(EE.ncols())if EE[i,j])for i in range(rrank)];assert rrank==rank
 collookup={mons[j]:i for i,j in enumerate(cc)};AA=fmpq_mat([row(sources[j],collookup)for j in rr]).transpose();BB=fmpq_mat([row(t,collookup)for t in targets]).transpose();X=AA.solve(BB,algorithm='dixon');assert AA*X==BB;witnesses=[]
 for j,idx in enumerate(indices):
  ans=ctx.constant(0);terms=[]
  for k,si in enumerate(rr):
   co=X[k,j]
   if co:ans+=co*sources[si];terms.append([si,str(co)])
  assert ans==targets[j];witnesses.append({'target_index':idx,'terms':terms});print('ORIGINAL_ALL_PARAMETER_QQ_LINEAR_PASS',idx,str(L[idx]),len(terms),time.monotonic()-start,flush=True)
 records.append({'character':char,'source_descriptors':descriptors,'witnesses':witnesses})
 Path('work/2685_y_line_original_QQ_linear_reduction.json.gz').write_bytes(gzip.compress(json.dumps({'status':'EXACT_QQ_IDENTITIES_FOR_RECORDED_TARGETS_ONLY','targets':[str(p)for p in L],'records':records,'seconds':time.monotonic()-start},separators=(',',':')).encode(),9,mtime=0))
