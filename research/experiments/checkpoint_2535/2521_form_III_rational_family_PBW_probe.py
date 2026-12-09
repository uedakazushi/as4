"""Original rational formIII family: exact PBW-order search, no ambient-necessity claim."""
import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
start=time.monotonic();q=s.Symbol('q',real=True);x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in d['charts']if r['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:q,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);v=s.Matrix([(3*q*q+1)/(2*q*q),(-q*q-2*q+1)/(2*q),-1,1/q,(-3*q*q+2*q-1)/(4*q),2-q,(q*q+1)**2/(4*q),(-q*q+2*q+1)/2,(-3*q*q+2*q-1)/(2*q),(q*q+1)/2,1,0]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=s.cancel(co);C[j,i]=-C[i,j]
K=s.QQ_I.frac_field(q);CC=DM.from_Matrix(C).convert_to(K);A=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*A.inv();assert(CC-TG*A*TG.transpose()).is_zero_matrix
a,b,c,dd=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(z)for z in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+q*a*c]],*[s.I*z for z in WEDGES])).convert_to(K);relations=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256));cases=[]
for permutation in itertools.permutations(range(4)):
 rank={letter:j for j,letter in enumerate(permutation)};words=sorted(itertools.product(range(4),repeat=2),key=lambda word:tuple(rank[j]for j in word),reverse=True);cols=[4*i+j for i,j in words];RR,piv=relations.transpose().extract(range(6),cols).rref();leaders=[words[j]for j in piv];expected={word for word in words if rank[word[0]]>rank[word[1]]}
 if set(leaders)!=expected:continue
 rows=RR.to_list();rules={words[piv[j]]:{words[k]:-co for k,co in enumerate(rows[j])if k!=piv[j]and co}for j in range(6)}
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
   for target,cq in rules[word[j:j+2]].items():plus(out,word[:j]+target+word[j+2:],co*cq)
 overlaps=[]
 for word in itertools.product(range(4),repeat=3):
  if word[:2]not in rules or word[1:]not in rules:continue
  assert reduce({target+(word[2],):cq for target,cq in rules[word[:2]].items()})==reduce({(word[0],)+target:cq for target,cq in rules[word[1:]].items()}),('Overlap',permutation,word)
  overlaps.append(word)
 case={'permutation':permutation,'rules':{str(word):{str(target):str(s.factor(cq.as_expr()))for target,cq in rhs.items()}for word,rhs in rules.items()},'overlaps':overlaps};cases.append(case);print('GENERIC_FORM_III_EXACT_PBW_PASS',permutation,'SECONDS',time.monotonic()-start,flush=True)
report={'scope':'EXACT original rational rank6 family, PBW order search; no ambient candidate coverage/generalIIIclassification claim','parameter':'q=lambda','v':list(map(str,v)),'P':'-(q-1)^4*(q+1)/(2q²)','cases':cases,'generic_PBW_orders':len(cases),'seconds':time.monotonic()-start};Path('work/2521_form_III_rational_family_PBW_probe.json').write_text(json.dumps(report,indent=2)+'\n');print('FORM_III_RATIONAL_FAMILY_PBW_SEARCH_FINISHED',len(cases),'SECONDS',time.monotonic()-start,flush=True)
