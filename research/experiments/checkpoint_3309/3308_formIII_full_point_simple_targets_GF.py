from pathlib import Path
import json,itertools,time,sympy as s
from flint import nmod_mat
start=time.monotonic();prime=1000000007;ell=s.Symbol('ell');vv=s.symbols('v:12');mons=list(itertools.combinations_with_replacement(range(12),2));monvec=[]
for i,j in mons:m=[0]*12;m[i]+=1;m[j]+=1;monvec.append(tuple(m))
where={m:i for i,m in enumerate(monvec)};model=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());reports=[]
for point in [3,5,7]:
 data=json.loads(Path('work/3306_lambda3_quadratic_module_GF.json'if point==3 else 'work/3298_lambda'+str(point)+'_quadratic_module_GF.json').read_text());Q=nmod_mat(len(data['quad_relations']),78,prime)
 for i,record in enumerate(data['quad_relations']):
  for m,c in record:Q[i,where[tuple(m)]]=c
 R,rank=Q.rref();piv=[];j=0
 for i in range(rank):
  while not R[i,j]:j+=1
  piv.append(j);j+=1
 results=[]
 for rec in model['ten_linear_conditions_on_both_candidates']:
  i=rec['coordinate'];a=s.sympify(rec['intercept_v10'],locals={'ell':ell}).subs(ell,point);b=s.sympify(rec['slope_v11'],locals={'ell':ell}).subs(ell,point);L=vv[i]-a*vv[10]-b*vv[11];flags=[]
  for T in [vv[10]*L,vv[11]*L,L*L]:
   row=[0]*78
   for m,c in s.Poly(s.expand(T),*vv,domain=s.QQ).terms():row[where[m]]=int(c.p)*pow(int(c.q),-1,prime)%prime
   for h,p in enumerate(piv):
    co=row[p]
    if co:
     for k in range(78):row[k]=(row[k]-co*int(R[h,k]))%prime
   flags.append(not any(row))
  results.append({'coordinate':i,'v10_L_in_quad_span':flags[0],'v11_L_in_quad_span':flags[1],'L_squared_in_quad_span':flags[2]})
 reports.append({'lambda':point,'rank':rank,'results':results});print('FORMIII_SIMPLE_QUADRATIC_TARGETS',point,results,time.monotonic()-start,flush=True)
Path('work/3308_formIII_full_point_simple_targets_GF.json').write_text(json.dumps({'status':'GF_POINT_QUADRATIC_SUBSPACE_TEST_NOT_GLOBAL_QQ_PROOF','reports':reports,'seconds':time.monotonic()-start},indent=2)+'\n')
