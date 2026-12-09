"""Whole fixed formII base classification with original QQ identities and PBW."""
import sys,json,itertools,time,gzip,argparse
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from flint import nmod_mat,fmpq,fmpq_mat
from exact_polynomial_span import polynomial_hash,verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_base_complete';ip=ROOT/'research_inputs'/(SLUG+'.json.gz');literal=json.loads(gzip.decompress(ip.read_bytes()));vc=[0,2,1,0,2,1,1,0,2,0,2,1];fw=[2,1,0,0,2,1,2,2,1,1,0,0];start=time.monotonic();d=json.loads((ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());r=next(r for r in d['charts']if r['chart']=='v_one');x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:0,y:0,u:1,w:0})for c in row]for row in r['polynomial_kernel']]);native=native_pfaffians(N,(x,),());R,*_=ring(s.symbols('v:12'),s.QQ)
def conv(pp):return R.from_dict({tuple(map(int,m[:12])):s.QQ.convert(c)for m,c in pp.to_dict().items()})
import hashlib
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix as DM
from flint import fmpq_mpoly_ctx
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES

for name,digest in literal['proved_dependencies'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest
assert N[r['compact_free_rows'],:]==s.eye(12)
allrelations=[];sourcecounts=[]
for character,record in enumerate(literal['characters']):
 P=conv(native['SS']);raw={}
 for ix,pp in native['sources']:
  if not pp:continue
  q=conv(pp)
  for j,vv in enumerate(R.gens):
   if(sum(fw[k]for k in ix)+vc[j])%3!=character:continue
   qq=q*vv;items=sorted(qq.items());cc=items[0][1];qq=qq/cc;key=tuple((m,str(c))for m,c in sorted(qq.items()));raw[key]=qq
 sources=list(raw.values());v=R.gens;relations=[R.from_expr(s.sympify(text))for text in record['relations']];targets=[P*q for q in relations]

 witness=record['witness'];assert witness['status']=='PASS'and witness['source_count']==len(sources)
 assert witness['target_hashes']==[polynomial_hash(p)for p in targets]
 for j,digest in witness['source_hashes'].items():assert polynomial_hash(sources[int(j)])==digest
 ctx=native['context'];nsources=[ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in pp.items()})for pp in sources]
 assert len(targets)==len(witness['identities'])==[23,23,20][character]
 for target,terms in zip(targets,witness['identities']):
  answer=sum((fmpq(term['coefficient'])*nsources[term['source']]for term in terms),ctx.constant(0));expected=ctx.from_dict({m+(0,):fmpq(int(c.numerator),int(c.denominator))for m,c in target.items()});assert answer==expected
 allrelations.extend(record['relations']);sourcecounts.append(len(sources));print('PASS_FORM_II_ORIGINAL_QQ_CHARACTER',character,flush=True)
ctx2=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('h',),ordering='lex');vv=s.symbols('v:12');h=s.Symbol('h');variables=vv+(h,)
def convert(expr):return ctx2.from_dict({m:fmpq(int(c.p),int(c.q))for m,c in s.Poly(s.sympify(expr),*variables,domain=s.QQ).terms()})
PP=ctx2.from_dict(native['SS'].to_dict());border=[ctx2.from_dict(native['pfaffian'](tuple(range(6))+(i,j)).to_dict())for i,j in itertools.combinations(range(6,12),2)];quads=[convert(text)for text in allrelations];ideal_sources=border+quads+[ctx2.gens()[-1]*PP-1];cover=literal['cover_ideal_membership'];assert cover['status']=='PASS_ACTUAL_QQ_IDEAL_MEMBERSHIP'and len(ideal_sources)==cover['source_count']==82
for target,terms in zip(cover['normal_conditions'],cover['identities']):
 answer=sum((ideal_sources[term['source']]*convert(term['coefficient_polynomial'])for term in terms),ctx2.constant(0));assert answer==convert(target)
assert len(cover['identities'])==12
print('PASS_ALL12_FULL_CANDIDATE_COVER_IDEAL_IDENTITIES',time.monotonic()-start,flush=True)
assert cover['normal_conditions']==['v11','v9','v8-v10','v7','v6','v5','2*v4-v10','v3','v2','v1+v10','v0','v10**3*h+1']
vvalue=s.Matrix([0,-1,0,0,s.Rational(1,2),0,0,0,1,0,1,0]);a,b,c,dd=Y
C=s.zeros(12)
for co,(i,j)in zip(N*vvalue,PAIRS):C[i,j]=co;C[j,i]=-co
K=s.QQ_I;CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*CSS.inv();assert(CC-TG*CSS*TG.transpose()).is_zero_matrix
a,b,c,dd=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*b+b*c]],*[s.I*co for co in WEDGES])).convert_to(K);relations=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256))
# Ordered alphabet a<b<d<c; every right hand side is strictly smaller.
rank={0:0,1:1,3:2,2:3};rules={(1,0):{(0,1):ii},(3,0):{(0,3):-ii},(3,1):{(1,3):-ii,(0,0):1+ii},(2,0):{(0,2):ii,(3,3):1-ii},(2,1):{(1,2):-ii,(1,1):-(1+ii),(0,3):K.convert(2)},(2,3):{(3,2):-ii,(1,3):K.convert(-2),(0,0):K.convert(2)}}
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
check=reconstruct_unit_kernel([a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*b+b*c],(x,),())
assert check['uniform_constraint_rank']==54 and check['kernel'].cols==12
assert(check['kernel']*N[check['free_rows'],:]-N).applyfunc(s.expand)==s.zeros(66,12)
# PBW supplies Koszulness; the exact quadratic dual equals the apolar Frobenius algebra.
from exact_multivariate_hilbert import hilbert
orth=relations.transpose().nullspace().to_list();dual=[[(i,j,row[4*i+j])for i,j in itertools.product(range(4),repeat=2)if row[4*i+j]]for row in orth];dual_H,_=hilbert(dual,K,5);assert dual_H==[1,4,6,4,1,0]
assert all(K.convert(s.conjugate(K.to_sympy(W[RIGHT[j]])))-ii*K.convert(s.conjugate(K.to_sympy(W[j])))==K.zero for j in range(256))

weights=[0,2,2,1];relation_weights=[2,1,0,0,2,1]
for col in range(6):
 for row,co in enumerate(raw):
  if co[col]:i,j=divmod(row,4);assert(weights[i]+weights[j])%3==relation_weights[col]
Pvalue=native['SS'](*([fmpq(str(co))for co in vvalue]+[fmpq(0)]));assert Pvalue==-1
report={'status':'PASS','scope':'ENTIRE fixed canonical formII base Q=b²+bc, x=y=0. Exactly one AS4 class per scalar Nakayama sign; full gradedAutGm×mu3. General formII/global classification remain open.','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'original_QQ_necessities':66,'source_counts_by_character':sourcecounts,'QQ_cover_identities':12,'cover_coefficient_entries':sum(map(len,cover['identities'])),'full_original_cyclic_kernel_rank':54,'normalized_geometric_candidates_per_sign':1,'candidate_v':list(map(str,vvalue)),'original_P':'-1','PBW_order':['a','b','d','c'],'PBW_rules':{str(word):{str(target):str(co)for target,co in rhs.items()}for word,rhs in rules.items()},'exact_PBW_overlaps':overlaps,'original_flattening_ranks':flattening,'original_quadratic_dual_H':dual_H,'C3_variable_weights':weights,'C3_relation_weights':relation_weights,'full_graded_Aut':'Gm×mu3','proved_dependencies':literal['proved_dependencies'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['General formsI/II, genericIII ambient coverage, other strata/global coverage and independent audits remain open.','Only graded automorphism group; Bell–Zhang only ordinary isomorphism existence.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+chr(10));print('PASS_ENTIRE_FORM_II_BASE_ONE_AS4_PER_SIGN_FULL_GRADED_AUT_Gm_mu3',time.monotonic()-start,flush=True)
