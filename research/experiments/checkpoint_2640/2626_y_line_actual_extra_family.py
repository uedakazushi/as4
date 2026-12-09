"""Construct an actual family from conditional guesses; verify original equations."""
import sys,json,gzip,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
start=time.monotonic();r=s.Symbol('r',real=True);z=s.Symbol('z',real=True)
data=json.loads(gzip.decompress(Path('work/2615_reduced_y_line_basis.json.gz').read_bytes()))
N=s.Matrix([[s.sympify(c,locals={'z':z})for c in row]for row in data['polynomial_kernel']]);N[:,10]=N[:,10]+s.Rational(3,4)*N[:,4]+N[:,8]
zz=-r*r/4
v=[0]*12;v[11]=s.Integer(1);v[9]=r;v[2]=s.Integer(1);v[7]=-r
v[10]=zz+r/zz;v[8]=(zz**3-2*zz*r-1)/(2*zz**2);v[4]=(v[8]-2*zz)/2
v[1]=-4*zz+r/zz;v[5]=zz*r+3;v[6]=-(zz*v[5]+v[10])/(4*zz);v[3]=(v[5]+v[6]-1)/zz
v[0]=-(14*v[8]**2+18*v[8]*v[10]+5*v[10]**2+34*v[3]-2*r)/7
v=list(map(s.cancel,v));CC0=s.zeros(12)
for co,(i,j)in zip(N.subs(z,zz)*s.Matrix(v),PAIRS):CC0[i,j]=s.cancel(co);CC0[j,i]=-CC0[i,j]
K=s.QQ_I.frac_field(r);CC=DM.from_Matrix(CC0).convert_to(K);values=CC.to_list()
from functools import lru_cache
@lru_cache(None)
def pf(ix):
 if not ix:return K.one
 return sum(((-1 if j%2==0 else 1)*values[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
P=pf(tuple(range(6)));print('ACTUAL_P',s.factor(K.to_sympy(P)),flush=True);assert P
for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j)),(i,j,s.factor(K.to_sympy(pf(tuple(range(6))+(i,j)))))
A=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*A.inv();assert(CC-TG*A*TG.transpose()).is_zero_matrix
a,b,c,d=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q) for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+zz*a*c]],*[s.I*q for q in WEDGES])).convert_to(K)
relations=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256));print('ACTUAL_ORIGINAL_FAMILY_ALL15PF_RANK6_256CYCLIC_PASS',time.monotonic()-start,flush=True)
mode=sys.argv[1]if len(sys.argv)>1 else 'sample'
raw=relations.to_list()
if mode=='sample':
 assert K.to_sympy(P).subs(r,-2)!=0
 raw=[[K.from_sympy(K.to_sympy(co).subs(r,-2))for co in row]for row in raw]
base=GaussianMultivariateFunctionField(r);primal=[[(i,j,base.from_fraction_field(K,raw[4*i+j][col]))for i,j in itertools.product(range(4),repeat=2)if raw[4*i+j][col]]for col in range(6)]
H,steps=hilbert(primal,base,6);print('ACTUAL_FAMILY_HILBERT',mode,H,time.monotonic()-start,flush=True)
report={'status':'ACTUAL_ORIGINAL_FAMILY_VERIFIED_GROWTH_COMPUTED','mode':mode,'v':list(map(str,v)),'projection_y':str(zz),'P':str(s.factor(K.to_sympy(P))),'original15Pf':True,'original_rank6':True,'original256cyclic':True,'actual_relation_basis':[[str(K.to_sympy(co)) for co in row]for row in relations.to_list()],'H':H,'steps':steps,'seconds':time.monotonic()-start,'limitations':['No ambient coverage; 46 guessed quadrics have not been QQ-certified.','Growth alone is not AS proof if expected H is obtained.']}
Path('work/2626_y_line_actual_extra_family_'+mode+'.json').write_text(json.dumps(report,indent=2)+'\n')
