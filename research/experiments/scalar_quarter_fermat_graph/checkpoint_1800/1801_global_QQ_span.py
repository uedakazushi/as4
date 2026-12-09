import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
from flint import nmod_mat
from exact_polynomial_span import certify_polynomial_span
prefix=Path('work/1791_native_PSS_residue_fast.py').read_text().split('P=pf(tuple(range(6)))',1)[0];prefix=prefix.replace(';params=s.symbols',";rec=json.load(open('work/1800_'+name+'_compact_unit_data.json'));params=s.symbols");exec(prefix)
degree=int(sys.argv[2]) if len(sys.argv)>2 else 0
P=pf(tuple(range(6)));sources0=[];labels0=[]
for ix in combinations(range(12),8):
 pp=pf(ix)
 if pp:sources0.append(pp);labels0.append(list(ix))
unit=ctx.constant(1)
for j,e in enumerate(den_clear):unit*=gens[9+j]**e
power=int(sys.argv[3]) if len(sys.argv)>3 else 1
targets=[P*g*unit**power for g in gens[:9]];sources=[];labels=[]
for d in range(degree+1):
 for mult in combinations_with_replacement(range(len(params)),d):
  factor=ctx.constant(1)
  for j in mult:factor*=gens[9+j]
  for ix,pp in zip(labels0,sources0):sources.append(pp*factor);labels.append({'Pf8_indices':ix,'parameter_multiplier':list(mult)})
mons=sorted({mon for pp in sources+targets for mon in pp.to_dict()});mi={m:j for j,m in enumerate(mons)};prime=1009

def modular(pp):
 row=[0]*len(mons)
 for mon,co in pp.to_dict().items():row[mi[mon]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
 return row
start=time.monotonic();print(name,'GLOBAL_QQ_SPAN_MATRIX',len(sources),len(mons),'degree',degree,'target_unit_power',power,flush=True)
M=nmod_mat([modular(pp) for pp in sources],prime);E,rank=M.rref();del M
piv=[next(j for j in range(E.ncols()) if E[k,j]) for k in range(rank)];T=[modular(pp) for pp in targets];coeff=nmod_mat([[row[j] for j in piv]+[0]*(E.nrows()-rank) for row in T],prime);R=nmod_mat(T,prime)-coeff*E;members=[j for j in range(9) if not any(R[j,k] for k in range(R.ncols()))];print(name,'GLOBAL_GF_MEMBER_COORDS',members,'rank',rank,'seconds',time.monotonic()-start,flush=True)
report={'name':name,'degree':degree,'target_unit_power':power,'modular_members':members,'GF_rank':rank,'source_count':len(sources),'monomial_count':len(mons),'source_labels':labels,'status':'finite_field_discovery_only'}
if members:
 from sympy.polys.rings import ring
 base,*_=ring(list(s.symbols('v:9'))+list(params),s.QQ)
 def poly(pp):return base.from_dict({m:s.QQ.convert(c) for m,c in pp.to_dict().items()})
 cert=certify_polynomial_span([poly(pp) for pp in sources],[poly(targets[j]) for j in members],max_primes=12)
 report['status']='full_QQ_polynomial_identities_PASS';report['exact_certificate']=cert
 print(name,'FULL_QQ_IDENTITIES_PASS',members,flush=True)
Path('work/1801_'+name+'_D'+str(degree)+'_p'+str(power)+'_span.json').write_text(json.dumps(report,indent=2,default=int)+'\n')
