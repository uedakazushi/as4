"""Exact PBW/Ore AS witness and elementary cover deduction from eleven necessities."""
import sys,json,itertools,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
start=time.monotonic();d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());r=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:0,u:0,w:0})for c in row]for row in r['polynomial_kernel']]);z=s.Symbol('z');v=s.Matrix([z,-1,0,0,-s.Rational(1,2),0,0,0,-1,0,1,0]);CZ=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):CZ[i,j]=co;CZ[j,i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1 if j%2==0 else 1)*CZ[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
P=pf(tuple(range(6)));assert P==1;border=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];nonzero=[(ij,str(p))for ij,p in zip(itertools.combinations(range(6,12),2),border)if p];assert nonzero and s.gcd_list(border)in [z,z*z];print('FIXED_IV_COVER_FINAL_ORIGINAL_BORDER',nonzero,flush=True)
C=CZ.subs(z,0);K=s.QQ_I;CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*CSS.inv();assert(CC-TG*CSS*TG.transpose()).is_zero_matrix
a,b,c,dd=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a]],*[s.I*co for co in WEDGES])).convert_to(K);relations=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256))
# Ordered alphabet b<a<d<c; every right hand side is strictly smaller.
rank={1:0,0:1,3:2,2:3};rules={(0,1):{(1,0):ii},(3,0):{(0,3):ii},(3,1):{(1,3):-ii,(0,0):1+ii},(2,3):{(3,2):ii},(2,0):{(0,2):ii,(3,3):1-ii},(2,1):{(1,2):ii,(0,0):-(1-ii),(0,3):K.convert(2)}}
for word,replacement in rules.items():
 assert rank[word[0]]>rank[word[1]]
 for target in replacement:assert tuple(rank[j]for j in target)<tuple(rank[j]for j in word)

def plus(out,word,co):
 value=out.get(word,K.zero)+co
 if value:out[word]=value
 else:out.pop(word,None)

def reduce(poly):
 out=dict(poly)
 while True:
  bad=next(((word,co,j)for word,co in out.items()for j in range(len(word)-1)if word[j:j+2]in rules),None)
  if bad is None:return out
  word,co,j=bad;out.pop(word)
  for target,coeff in rules[word[j:j+2]].items():plus(out,word[:j]+target+word[j+2:],co*coeff)
raw=relations.to_list()
for col in range(6):assert not reduce({divmod(j,4):raw[j][col]for j in range(16)if raw[j][col]})
# No inclusion ambiguities; all four descending triples are the overlaps.
overlaps=[]
for word in itertools.product(range(4),repeat=3):
 if word[:2]not in rules or word[1:]not in rules:continue
 left={target+(word[2],):co for target,co in rules[word[:2]].items()};right={(word[0],)+target:co for target,co in rules[word[1:]].items()};assert reduce(left)==reduce(right);overlaps.append(word)
assert len(overlaps)==4
# Original apolar perfect pairings: all four flattening ranks are exact.
flattening=[]
for j in range(5):flattening.append(DM([W[row*4**(4-j):(row+1)*4**(4-j)]for row in range(4**j)],(4**j,4**(4-j)),K).rank())
assert flattening==[1,4,6,4,1]
report={'status':'PASS_EXACT_PBW_CANDIDATE_AND_CONDITIONAL_COVER','scope':'One actual original AS4 candidate, exact ordered PBW/Ore presentation; fullcandidatecover uses eleven separately QQcertified necessities.','v':['0','-1','0','0','-1/2','0','0','0','-1','0','1','0'],'original_P':str(P),'final_unconstrained_v0_border_values':nonzero,'candidate_C_rank':6,'ordered_alphabet':['b','a','d','c'],'rules':{str(word):{str(target):str(co)for target,co in rhs.items()}for word,rhs in rules.items()},'overlaps':overlaps,'original_256_scalar_cyclic_identity':True,'original_flattening_ranks':flattening,'AS_argument':'Original six relations equal six ordered PBW rules; all four degree-three overlaps resolve exactly. Therefore PBW=>Koszul and HS4. Actual quadratic dual14641/zero5 from2507 equals apolar Frobenius algebra (all original contraction ranks); Koszul/Frobenius duality=>AS4. Or homogeneous iterated Ore extension with invertible diagonal automorphisms.','full_graded_Aut':'Gm because original fixedprojection stabilizer modulo scalars is trivial (QBN7/8 formIV).','seconds':time.monotonic()-start};Path('work/2509_fixed_IV_exact_PBW_and_cover.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS_FIXED_IV_ORIGINAL_AS4_PBW_FOUR_EXACT_OVERLAPS',time.monotonic()-start,flush=True)
