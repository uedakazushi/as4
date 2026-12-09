import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
start=time.monotonic();r=s.Symbol('r',real=True);K=s.QQ_I.frac_field(r)
d=json.loads(Path('work/2626_y_line_actual_extra_family_sample.json').read_text())
K=s.QQ_I
R=DM.from_Matrix(s.Matrix([[s.expand(s.sympify(c,locals={'r':r}).subs(r,-2))for c in row]for row in d['actual_relation_basis']])).convert_to(K)
pbw=[]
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

Path('work/2629_extra_y_sample_PBW.json').write_text(json.dumps({'generic_standard_PBW_orders':pbw,'seconds':time.monotonic()-start},indent=2)+'\n');print('GENERIC_STANDARD_PBW_ORDERS',len(pbw),time.monotonic()-start,flush=True)
