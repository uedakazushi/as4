"""Bounded parameter-polynomial discovery, never a QQ necessity proof."""
import sys,json,gzip,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat,fmpq
from sympy.polys.modulargcd import _integer_rational_reconstruction
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();z=s.Symbol('z',real=True);prime=1000000007
literal=json.loads(gzip.decompress(Path('work/2615_reduced_y_line_basis.json.gz').read_bytes()))
N=s.Matrix([[s.sympify(c,locals={'z':z}) for c in row] for row in literal['polynomial_kernel']]);N[:,10]=N[:,10]+s.Rational(3,4)*N[:,4]+N[:,8]
native=native_pfaffians(N,(z,),());ctx=native['context'];g=ctx.gens();P=native['SS']
fw=[2,1,0,0,2,1,2,2,1,1,0,0];vc=[0,2,1,0,2,1,1,0,2,0,2,1];records=[]
chars=[int(x) for x in sys.argv[1:]] or [0,1,2]
for char in chars:
 sources=[];descriptors=[]
 for ix,p in native['sources']:
  if not p:continue
  for j in range(12):
   for power in range(3):
    if(sum(fw[i] for i in ix)+vc[j]-2*power)%3==char:
     sources.append(p*g[j]*g[-1]**power);descriptors.append([list(ix),j,power])
 labels=[(i,j,e) for i in range(12) for j in range(i,12) for e in range(3) if (vc[i]+vc[j]-2*e)%3==char]
 quadrics=[g[i]*g[j]*g[-1]**e for i,j,e in labels];targets=[P*q for q in quadrics]
 mons=sorted({tuple(map(int,m)) for p in sources+targets for m in p.to_dict()});lookup={m:j for j,m in enumerate(mons)}
 def row(p):
  out=[0]*len(mons)
  for m,c in p.to_dict().items():out[lookup[tuple(map(int,m))]]=int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
  return out
 print('PARAM_QUAD_SOURCE_MATRIX',char,len(sources),len(mons),'seconds',time.monotonic()-start,flush=True)
 E,rank=nmod_mat([row(p) for p in sources],prime).rref();piv=[next(j for j in range(E.ncols()) if E[k,j]) for k in range(rank)]
 TT=[row(p) for p in targets];coeff=nmod_mat([[rr[j] for j in piv]+[0]*(E.nrows()-rank) for rr in TT],prime);rem=nmod_mat(TT,prime)-coeff*E
 X,nul=rem.transpose().nullspace();K=nmod_mat([[int(X[j,k]) for j in range(len(labels))] for k in range(nul)],prime);KK,rr=K.rref();proposals=[];failed=0
 for k in range(rr):
  cs=[_integer_rational_reconstruction(int(KK[k,j]),prime,s.ZZ) for j in range(len(labels))]
  if any(c is None for c in cs):failed+=1;continue
  q=sum((ctx.constant(fmpq(str(c)))*quadrics[j] for j,c in enumerate(cs) if c),ctx.constant(0))
  proposals.append({'terms':[[list(map(int,m)),str(c)]for m,c in q.to_dict().items()]})
 record={'character':char,'source_count':len(sources),'coefficient_columns':len(mons),'rank':rank,'quad_nullity':nul,'proposals':proposals,'failed_rational_reconstruction':failed}
 records.append(record);print('PARAM_QUAD_DISCOVERY',char,'rank',rank,'quadrics',nul,'reconstructed',len(proposals),'failed',failed,'seconds',time.monotonic()-start,flush=True)
 Path('work/2618_y_line_global_quadrics_discovery.json.gz').write_bytes(gzip.compress(json.dumps({'status':'GF_ONLY_NOT_QQ_NECESSITIES','prime':prime,'records':records,'seconds':time.monotonic()-start},separators=(',',':')).encode(),9,mtime=0))
