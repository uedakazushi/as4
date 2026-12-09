"""Finite-field discovery only of degree-five necessary quadratic proposals."""
import sys,json,itertools,time,gzip,argparse
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
parser=argparse.ArgumentParser();parser.add_argument('--lambda-value',type=int,required=True);args=parser.parse_args();lambda_value=args.lambda_value;assert lambda_value;tag='2512_fixed_III_lambda_'+str(lambda_value);start=time.monotonic();d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());r=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:lambda_value,u:0,w:0})for c in row]for row in r['polynomial_kernel']]);native=native_pfaffians(N,(x,),());R,*_=ring(s.symbols('v:12'),s.QQ)
def conv(pp):return R.from_dict({tuple(map(int,m[:12])):s.QQ.convert(c)for m,c in pp.to_dict().items()})
P=conv(native['SS']);raw={}
for ix,pp in native['sources']:
 if not pp:continue
 q=conv(pp)
 for vv in R.gens:
  qq=q*vv;items=sorted(qq.items());cc=items[0][1];qq=qq/cc;key=tuple((m,str(c))for m,c in sorted(qq.items()));raw[key]=qq
sources=list(raw.values());labels=[(j,k)for j in range(12)for k in range(j,12)];targets=[P*R.gens[j]*R.gens[k]for j,k in labels];mons=sorted({m for pp in sources+targets for m in pp});mi={m:j for j,m in enumerate(mons)};prime=1000000007
print('FIXED_III_MACAULAY_MATRIX_READY',len(sources),len(mons),len(labels),'SECONDS',time.monotonic()-start,flush=True)
def row(pp):
 out=[0]*len(mons)
 for m,c in pp.items():out[mi[m]]=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime
 return out
E,rank=nmod_mat([row(pp)for pp in sources],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];print('FIXED_III_MACAULAY_RREF',rank,'SECONDS',time.monotonic()-start,flush=True)
TT=[row(pp)for pp in targets];coef=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in TT],prime);rem=nmod_mat(TT,prime)-coef*E;XX,nullity=rem.transpose().nullspace();B=nmod_mat([[XX[j,k]for j in range(len(labels))]for k in range(nullity)],prime);BB,rr=B.rref();relations=[];failed=0
for k in range(rr):
 cc=[_integer_rational_reconstruction(int(BB[k,j]),prime,s.ZZ)for j in range(len(labels))]
 if any(c is None for c in cc):failed+=1;continue
 relations.append(str(sum((R.domain.convert(c)*R.gens[j]*R.gens[k]for c,(j,k)in zip(cc,labels)),R.zero)))
report={'scope':'GF DISCOVERY ONLY, all recovered rationalquadrics still require actual QQoriginalPfaffianidentity witnesses before mathematicaluse','lambda':lambda_value,'prime':prime,'source_count':len(sources),'monomial_count':len(mons),'source_rank':rank,'quadratic_nullity':nullity,'rational_proposals':relations,'failed_reconstructions':failed,'seconds':time.monotonic()-start};Path('work/'+tag+'.json').write_text(json.dumps(report,indent=2)+'\n');print('FIXED_III_QUADRATIC_DISCOVERY_FINISHED',nullity,'RATIONAL_PROPOSALS',len(relations),'SECONDS',time.monotonic()-start,flush=True)
