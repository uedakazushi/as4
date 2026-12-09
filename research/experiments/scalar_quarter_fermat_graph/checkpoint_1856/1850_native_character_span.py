import sys,json,time
from pathlib import Path
sys.path.insert(0,'code')
prefix=Path('work/1841_three_full_primitive_input.py').read_text();prefix=prefix[:prefix.index("Path('work/1841_three_full_primitive_metadata.json')")];exec(prefix)
from itertools import combinations_with_replacement
from flint import nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS
from sympy.polys.rings import ring
from exact_polynomial_span import certify_polynomial_span,verify_polynomial_span
frameweights=[3,1,2,0,0,0,3,1,2,2,1,3];weights=[frameweights[PAIRS[row][0]]^frameweights[PAIRS[row][1]]^(3 if e%2 else 0) for row,e in zip(rec['free_rows'],exponents)]+[2,3,1]
def character(mon):
 out=0
 for w,e in zip(weights,mon):
  if e%2:out^=w
 return out
for j in range(12):
 for k in range(j+1,12):assert all(character(m)==frameweights[j]^frameweights[k] for m in np['C'][j][k].to_dict())
source_weights=[character(next(iter(p.to_dict()))) for p in sources];target_weights=[character(next(iter(p.to_dict()))) for p in targets];assert all(all(character(m)==target_weights[j] for m in p.to_dict()) for j,p in enumerate(targets))
raw_sources=sources;raw_labels=labels;degree=int(sys.argv[1]);block=int(sys.argv[2]);sources=[];labels=[];jj=[j for j,w in enumerate(target_weights) if w==block];targets=[targets[j] for j in jj]
for dd in range(degree+1):
 for mult in combinations_with_replacement(range(3),dd):
  factor=ctx.constant(1);ww=0
  for j in mult:factor*=gens[9+j];ww^=weights[9+j]
  for w,lab,p in zip(source_weights,raw_labels,raw_sources):
   if w^ww==block:sources.append(p*factor);labels.append(dict(lab,parameter_multiplier=list(mult)))
print('CHARACTER_BLOCK_INPUT',degree,block,'sources',len(sources),'targets',jj,'C_homogeneity_PASS',flush=True);prime=1009;started=time.monotonic();mons=sorted({m for p in sources+targets for m in p.to_dict()});mi={m:j for j,m in enumerate(mons)}
def modrow(p):
 row=[0]*len(mons)
 for m,co in p.to_dict().items():row[mi[m]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
 return row
print('CHARACTER_GF_START',degree,block,len(sources),len(mons),flush=True);M=nmod_mat([modrow(p) for p in sources],prime);E,rank=M.rref();del M;piv=[next(j for j in range(E.ncols()) if E[k,j]) for k in range(rank)];T=[modrow(p) for p in targets];coeff=nmod_mat([[rr[j] for j in piv]+[0]*(E.nrows()-rank) for rr in T],prime);rem=nmod_mat(T,prime)-coeff*E;members=[j for k,j in enumerate(jj) if not any(rem[k,l] for l in range(rem.ncols()))];print('CHARACTER_GF_MEMBERS',degree,block,members,'rank',rank,'seconds',time.monotonic()-started,flush=True);del E,T,coeff,rem
report={'degree':degree,'character_block':block,'variable_weights':weights,'target_indices':jj,'source_labels':labels,'primitive_input_metadata':record,'GF_rank':rank,'GF_monomials':len(mons),'modular_members':members,'status':'discovery_only'}
if members:
 R,*_=ring(list(s.symbols('v:9'))+list(params),s.QQ)
 def poly(p):return R.from_dict({m:s.QQ.convert(co) for m,co in p.to_dict().items()})
 ss=[poly(p) for p in sources];tt=[poly(targets[jj.index(j)]) for j in members];cert=certify_polynomial_span(ss,tt,max_primes=32,prefer_sparse=True);verify_polynomial_span(ss,tt,cert);report['QQ_certificate']=cert;report['status']='partial_global_QQ_identities_PASS';print('CHARACTER_QQ_IDENTITIES_PASS',degree,block,members,flush=True)
Path('work/1850_three_primitive_D'+str(degree)+'_B'+str(block)+'.json').write_text(json.dumps(report,indent=2,default=int)+'\n')
