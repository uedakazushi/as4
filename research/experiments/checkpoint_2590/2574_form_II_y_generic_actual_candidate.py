"""Exact actual candidate at formII base, with independent growth and PBW search."""
import sys,json,itertools,time
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_multivariate_hilbert import hilbert
start=time.monotonic();q=s.Symbol('q',real=True);x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(c for c in data['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:0,y:q,u:1,w:0})for c in row]for row in rec['polynomial_kernel']]);v=s.Matrix([0,-1,0,0,s.Rational(1,2),0,0,q,1,0,1,0]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=co;C[j,i]=-co
K=s.QQ_I.frac_field(q);CC=DM.from_Matrix(C).convert_to(K);A=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*A.inv();assert(CC-TG*A*TG.transpose()).is_zero_matrix;a,b,c,d=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+q*a*c]],*[s.I*q for q in WEDGES])).convert_to(K);R=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256));raw=R.to_list();primal=[[(i,j,raw[4*i+j][col])for i,j in itertools.product(range(4),repeat=2)if raw[4*i+j][col]]for col in range(6)];from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
base=GaussianMultivariateFunctionField(q);primal0=[[(i,j,base.from_fraction_field(K,co))for i,j,co in rel]for rel in primal];HP,_=hilbert(primal0,base,6);orth=R.transpose().nullspace().to_list();dual=[[(i,j,row[4*i+j])for i,j in itertools.product(range(4),repeat=2)if row[4*i+j]]for row in orth];dual0=[[(i,j,base.from_fraction_field(K,co))for i,j,co in rel]for rel in dual];HD,_=hilbert(dual0,base,5);pbw=[]
for order in itertools.permutations(range(4)):
 weights={letter:j for j,letter in enumerate(order)};words=sorted(itertools.product(range(4),repeat=2),key=lambda word:tuple(weights[j]for j in word),reverse=True);cols=[4*i+j for i,j in words];EE,piv=R.transpose().extract(range(6),cols).rref();leaders=[words[j]for j in piv];wanted={word for word in words if weights[word[0]]>weights[word[1]]}
 if set(leaders)!=wanted:continue
 rows=EE.to_list();rules={words[piv[j]]:{words[k]:-co for k,co in enumerate(rows[j])if k!=piv[j]and co}for j in range(6)}
 def reduce(poly):
  out=dict(poly)
  while True:
   bad=next(((word,co,j)for word,co in out.items()for j in range(len(word)-1)if word[j:j+2]in rules),None)
   if bad is None:return out
   word,co,j=bad;out.pop(word)
   for target,cq in rules[word[j:j+2]].items():
    ww=word[:j]+target+word[j+2:];value=out.get(ww,K.zero)+co*cq
    if value:out[ww]=value
    else:out.pop(ww,None)
 overlaps=[];okay=True
 for word in itertools.product(range(4),repeat=3):
  if word[:2]not in rules or word[1:]not in rules:continue
  left=reduce({target+(word[2],):co for target,co in rules[word[:2]].items()});right=reduce({(word[0],)+target:co for target,co in rules[word[1:]].items()})
  if left!=right:okay=False;break
  overlaps.append(word)
 if okay:pbw.append({'order':order,'rules':{str(word):{str(target):str(co)for target,co in rhs.items()}for word,rhs in rules.items()},'overlaps':overlaps})
report={'status':'PASS_EXACT_ORIGINAL_CANDIDATE_GROWTH','scope':'Actual rational formII y-family, no ambientcoverageclaim, fullcandidatecover andASproofseparate','v':list(map(str,v)),'original_rank':6,'H_through6':HP,'dual_H_through5':HD,'PBW_witnesses':pbw,'relations':[str(R.to_Matrix()[:,j])for j in range(6)],'seconds':time.monotonic()-start};Path('work/2574_form_II_y_generic_actual_candidate.json').write_text(json.dumps(report,indent=2)+'\n');print('FORM_II_BASE_EXACT_GROWTH',HP,HD,'PBW',len(pbw),'SECONDS',time.monotonic()-start,flush=True)
