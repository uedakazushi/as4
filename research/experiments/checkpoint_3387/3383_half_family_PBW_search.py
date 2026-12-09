from pathlib import Path
import json,time,itertools,sys
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
st=time.monotonic();rho=s.Symbol('rho');d=json.loads(Path('work/3381_formIII_half_new_family.json').read_text());X=s.Matrix([[s.sympify(c)for c in row]for row in d['normalized_SS_to_wedge_graph']]);a,b,c,dd=Y;F=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+s.Rational(1,2)*a*c]],*[s.I*w for w in WEDGES]);R=F*s.eye(6).col_join(X);field=s.QQ_I.frac_field(rho);words=list(itertools.product(range(4),repeat=2));maps=[('identity',s.eye(4)),('common_wedge',s.Matrix([[1,-2,0,0],[0,1,0,0],[0,0,1,-1],[0,0,0,1]])),('inverse_common',s.Matrix([[1,2,0,0],[0,1,0,0],[0,0,1,1],[0,0,0,1]]))];results=[]
for label,G in maps:
 transformed=s.kronecker_product(G.T,G.T)*R
 for order in itertools.permutations(range(4)):
  weight={j:i for i,j in enumerate(order)};ww=sorted(words,key=lambda w:tuple(weight[i]for i in w),reverse=True);mat=DM.from_Matrix(transformed.T[:,[4*i+j for i,j in ww]]).convert_to(field);rr,piv=mat.rref();lead={ww[k]for k in piv};expected={(order[j],order[i])for i in range(4)for j in range(i+1,4)}
  if lead!=expected:continue
  rows=rr.to_list();rules={ww[piv[i]]:{ww[k]:-co for k,co in enumerate(row)if co and k!=piv[i]}for i,row in enumerate(rows)}
  def reduce(poly):
   poly=dict(poly)
   while True:
    opts=[]
    for w,co in poly.items():
     if co:
      for pos in range(len(w)-1):
       if w[pos:pos+2]in rules:opts.append((tuple(weight[j]for j in w),w,pos));break
    if not opts:return {w:c for w,c in poly.items()if c}
    _,w,pos=max(opts);co=poly.pop(w)
    for v,cc in rules[w[pos:pos+2]].items():
     nw=w[:pos]+v+w[pos+2:];poly[nw]=poly.get(nw,field.zero)+co*cc
     if not poly[nw]:del poly[nw]
  checks=[]
  for i,j,k in itertools.combinations(range(4),3):
   w=(order[k],order[j],order[i]);left={v+(w[2],):co for v,co in rules[w[:2]].items()};right={(w[0],)+v:co for v,co in rules[w[1:]].items()};res=reduce(left)
   for v,co in reduce(right).items():res[v]=res.get(v,field.zero)-co
   checks.append(not any(res.values()))
  rec={'map':label,'order':order,'diamond_checks':checks,'all_diamonds':all(checks),'rules':{str(k):{str(w):str(field.to_sympy(c))for w,c in v.items()}for k,v in rules.items()}};results.append(rec);print('PBW_TRIANGULAR_ORDER',label,order,checks,time.monotonic()-st,flush=True)
Path('work/3383_half_family_PBW_search.json').write_text(json.dumps({'status':'EXACT_GENERIC_PBW_ORDER_SEARCH_NOT_ALL_CLOSED_AS_PROOF','results':results,'maps_tried':[x[0]for x in maps],'seconds':time.monotonic()-st},indent=2,default=int)+'\n');print('PBW_SEARCH_DONE',len(results),time.monotonic()-st,flush=True)
