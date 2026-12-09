"""Exact original candidate growth plus GF-only linear-necessity discovery."""
import sys,json,itertools,time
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
start=time.monotonic();d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());r=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:0,u:0,w:0})for c in row]for row in r['polynomial_kernel']]);native=native_pfaffians(N,(x,),());R,*_=ring(s.symbols('v:12'),s.QQ)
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
v=s.Matrix([0,-1,0,0,-s.Rational(1,2),0,0,0,-1,0,1,0]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=co;C[j,i]=-co
K=s.QQ_I;CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*CSS.inv();assert(CC-TG*CSS*TG.transpose()).is_zero_matrix
a,b,c,d=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*c+a*a]],*[s.I*co for co in WEDGES])).convert_to(K);relations=frame*TG;raw=relations.to_list();primal=[[(i,j,raw[4*i+j][col])for i,j in itertools.product(range(4),repeat=2)if raw[4*i+j][col]]for col in range(6)];HP,_=hilbert(primal,K,4);orth=relations.transpose().nullspace().to_list();dual=[[(i,j,rr[4*i+j])for i,j in itertools.product(range(4),repeat=2)if rr[4*i+j]]for rr in orth];HD,_=hilbert(dual,K,5);WW=frame*CC*frame.transpose();report.update(candidate_v=list(map(str,v)),exact_original_rank=6,primal_H_through4=HP,dual_H_through5=HD,original_relations=[str(relations.to_Matrix()[:,j])for j in range(6)],original_W=list(map(str,WW.to_Matrix())),seconds=time.monotonic()-start);Path('work/2507_fixed_IV_candidate_and_linear_probe.json').write_text(json.dumps(report,indent=2)+'\n');print('FIXED_IV_EXACT_CANDIDATE_GROWTH',HP,HD,'SECONDS',time.monotonic()-start,flush=True)
