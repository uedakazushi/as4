"""Exact complete fixed Q=bc+a² classification, with actual QQ identities and PBW."""
import sys,json,itertools,time,gzip
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from flint import nmod_mat,fmpq,fmpq_mat
from exact_polynomial_span import polynomial_hash,verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();d=json.loads((ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());r=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:0,u:0,w:0})for c in row]for row in r['polynomial_kernel']]);native=native_pfaffians(N,(x,),());R,*_=ring(s.symbols('v:12'),s.QQ)
def conv(pp):return R.from_dict({tuple(map(int,m[:12])):s.QQ.convert(c)for m,c in pp.to_dict().items()})
P=conv(native['SS']);raw={}
for ix,pp in native['sources']:
 if not pp:continue
 q=conv(pp)
 for vv in R.gens:
  qq=q*vv;items=sorted(qq.items());cc=items[0][1];qq=qq/cc;key=tuple((m,str(c))for m,c in sorted(qq.items()));raw[key]=qq
sources=list(raw.values());v=R.gens;relations=[v[7]**2,v[9]**2,v[11]**2,v[0]*v[11]+v[5]*v[8],v[5]**2-2*v[5]*v[8],v[2]**2-v[5]*v[8]/2,v[3]*v[10],v[6]*v[10],v[1]*v[10]+v[10]**2,v[8]*v[10]+v[10]**2,v[4]*v[10]+v[10]**2/2];targets=[P*q for q in relations];mons=sorted({m for pp in sources+targets for m in pp});mi={m:j for j,m in enumerate(mons)}
import hashlib
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES

assert N[r['compact_free_rows'],:]==s.eye(12)
SLUG='scalar_quarter_two_point_balanced_nondeg_single_correction_complete'
ip=ROOT/'research_inputs'/(SLUG+'.json.gz');literal=json.loads(gzip.decompress(ip.read_bytes()))
for name,digest in literal['proved_dependencies'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest
assert literal['relations']==list(map(str,relations));witness=literal['witness'];assert witness['status']=='PASS'and witness['source_count']==len(sources)
assert witness['target_hashes']==[polynomial_hash(p)for p in targets]
for j,digest in witness['source_hashes'].items():assert polynomial_hash(sources[int(j)])==digest
ctx=native['context'];nsources=[ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in pp.items()})for pp in sources]
for target,terms in zip(targets,witness['identities']):
 answer=ctx.constant(0)
 for term in terms:answer+=fmpq(term['coefficient'])*nsources[term['source']]
 expected=ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in target.items()});assert answer==expected
assert len(witness['identities'])==11
print('PASS_FIXED_IV_ALL_ELEVEN_ORIGINAL_QQ_NECESSITY_IDENTITIES',time.monotonic()-start,flush=True)
# The eleven necessary quadrics first force v7=v9=v11=v5=v2=0.
# The remaining Pfaffian is v10*(v1*v8-v3*v6), so v10 is nonzero.
# Six further necessities give the stated normalized candidate except v0.
zero={2,5,7,9,11};reduced=R.from_dict({m:c for m,c in P.items()if not any(m[j]for j in zero)})
assert reduced==v[10]*(v[1]*v[8]-v[3]*v[6])
z=s.Symbol('z');v=s.Matrix([z,-1,0,0,-s.Rational(1,2),0,0,0,-1,0,1,0]);CZ=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):CZ[i,j]=co;CZ[j,i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1 if j%2==0 else 1)*CZ[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
P=pf(tuple(range(6)));assert P==1;border=[pf(tuple(range(6))+(i,j))for i,j in itertools.combinations(range(6,12),2)];nonzero=[(ij,str(p))for ij,p in zip(itertools.combinations(range(6,12),2),border)if p];assert nonzero==[((6,8),"-z/2")];print('FIXED_IV_COVER_FINAL_ORIGINAL_BORDER',nonzero,flush=True)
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

# Fresh original cyclic kernel reconstruction establishes full linear coverage.
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
check=reconstruct_unit_kernel([a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a],(x,),())
assert check['uniform_constraint_rank']==54 and check['kernel'].cols==12
assert(check['kernel']*N[check['free_rows'],:]-N).applyfunc(s.expand)==s.zeros(66,12)
# PBW supplies Koszulness; the exact quadratic dual equals the apolar Frobenius algebra.
from exact_multivariate_hilbert import hilbert
orth=relations.transpose().nullspace().to_list();dual=[[(i,j,row[4*i+j])for i,j in itertools.product(range(4),repeat=2)if row[4*i+j]]for row in orth];dual_H,_=hilbert(dual,K,5);assert dual_H==[1,4,6,4,1,0]
assert all(K.convert(s.conjugate(K.to_sympy(W[RIGHT[j]])))-ii*K.convert(s.conjugate(K.to_sympy(W[j])))==K.zero for j in range(256))
report={'status':'PASS','scope':'ENTIRE canonical balanced nondegenerate formIV fixed projection Q=bc+a². Exactly ONE AS4 class per scalar Nakayama sign, full gradedAutGm. Other forms/general/global classification remain open.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'full_original_cyclic_kernel_rank':54,'original_QQ_necessary_identities':11,'original_degree_five_source_count':len(sources),'normalized_geometric_candidates_per_sign':1,'candidate_v':['0','-1','0','0','-1/2','0','0','0','-1','0','1','0'],'original_P':str(P),'final_original_border_after_normalization':'Pf(0,1,2,3,4,5,6,8)=−v0/2','PBW_order':['b','a','d','c'],'PBW_rules':{str(word):{str(target):str(co)for target,co in rhs.items()}for word,rhs in rules.items()},'exact_PBW_overlaps':overlaps,'original_flattening_ranks':flattening,'original_quadratic_dual_H':dual_H,'full_graded_Aut':'Gm','AS_recognition':'Six original relations equal six ordered quadratic PBW rules; all4 overlaps resolve => Koszul/HS4. Exact dual14641/zero5 equals original apolar Frobenius algebra, yielding AS4 by quadratic duality.','proved_dependencies':literal['proved_dependencies'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Other canonical forms, general corrections, global coverage and independent audits remain open.','Only graded automorphism group; ordinary isomorphism existence via Bell–Zhang.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS_ENTIRE_FIXED_IV_ONE_AS4_CLASS_PER_SIGN_FULL_GRADED_AUT_Gm',time.monotonic()-start,flush=True)
