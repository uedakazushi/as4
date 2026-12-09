"""Exact original candidate growth plus GF-only linear-necessity discovery."""
import sys,json,itertools,time,argparse
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
parser=argparse.ArgumentParser();parser.add_argument('--lambda-value',type=int,required=True);args=parser.parse_args();lambda_value=args.lambda_value;start=time.monotonic();d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());r=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:lambda_value,u:0,w:0})for c in row]for row in r['polynomial_kernel']]);native=native_pfaffians(N,(x,),());R,*_=ring(s.symbols('v:12'),s.QQ)
def conv(pp):return R.from_dict({tuple(map(int,m[:12])):s.QQ.convert(c)for m,c in pp.to_dict().items()})
P=conv(native['SS']);sources=[conv(pp)for ix,pp in native['sources']if pp];targets=[P*vv for vv in R.gens];mons=sorted({m for pp in sources+targets for m in pp});mi={m:j for j,m in enumerate(mons)};prime=1000000007

def row(pp):
 out=[0]*len(mons)
 for m,c in pp.items():out[mi[m]]=int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)%prime
 return out
E,rank=nmod_mat([row(pp)for pp in sources],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(pp)for pp in targets];coef=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in TT],prime);rem=nmod_mat(TT,prime)-coef*E;XX,nullity=rem.transpose().nullspace();B=nmod_mat([[XX[j,k]for j in range(12)]for k in range(nullity)],prime);BB,rr=B.rref();proposals=[]
for k in range(rr):
 cc=[_integer_rational_reconstruction(int(BB[k,j]),prime,s.ZZ)for j in range(12)];assert all(c is not None for c in cc);proposals.append(str(sum((R.domain.convert(c)*vv for c,vv in zip(cc,R.gens)),R.zero)))
report={'scope':'Candidate growth exact; proposed linearnecessities are GFONLY until QQwitness','GF_degree_four_P_times_linear_nullity':nullity,'GF_source_rank':rank,'GF_rational_linear_proposals':proposals};print('FIXED_IV_LINEAR_PROPOSALS',proposals,'RANK',rank,flush=True)

report["lambda"]=lambda_value;Path("work/2518_form_III_linear_"+str(lambda_value)+".json").write_text(json.dumps(report,indent=2)+"\n")
