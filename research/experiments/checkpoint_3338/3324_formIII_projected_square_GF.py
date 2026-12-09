from pathlib import Path
import json,sympy as s,itertools
from flint import nmod_mat
ell=s.Symbol('ell');v=s.symbols('v:12');prime=1000000007;data=json.loads(Path('work/3321_formIII_full_kernel_involution.json').read_text());T=s.Matrix([[s.sympify(c)for c in row]for row in data['T_normalized']]);model=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());H=s.eye(12)
for r in model['ten_linear_conditions_on_both_candidates']:i=r['coordinate'];H[i,10]=-s.sympify(r['intercept_v10']);H[i,11]=-s.sympify(r['slope_v11'])
J=[1,2,3,4,5,7,8,9];projections=[]
for sign in [1,-1]:
 R=(H.extract(J,range(12))*(s.eye(12)+sign*T)/2).applyfunc(s.cancel)
 for i in R.subs(ell,2).T.rref()[1]:projections.append((sign,J[i],R[i,:]))
qmons=list(itertools.combinations_with_replacement(range(12),2));mvec=[]
for i,j in qmons:m=[0]*12;m[i]+=1;m[j]+=1;mvec.append(tuple(m))
where={m:i for i,m in enumerate(mvec)};reports=[]
for point in [3,5,7]:
 path='work/'+('3306'if point==3 else'3298')+'_lambda'+str(point)+'_quadratic_module_GF.json';d=json.loads(Path(path).read_text());Q=nmod_mat(len(d['quad_relations']),78,prime)
 for i,record in enumerate(d['quad_relations']):
  for m,c in record:Q[i,where[tuple(m)]]=c
 R,rank=Q.rref();piv=[];j=0
 for i in range(rank):
  while not R[i,j]:j+=1
  piv.append(j);j+=1
 flags=[]
 for sign,ix,rr in projections:
  L=(rr*s.Matrix(v))[0].subs(ell,point);row=[0]*78
  for m,c in s.Poly(s.expand(L*L),*v,domain=s.QQ).terms():row[where[m]]=int(c.p)*pow(int(c.q),-1,prime)%prime
  for h,p in enumerate(piv):
   co=row[p]
   if co:
    for k in range(78):row[k]=(row[k]-co*int(R[h,k]))%prime
  flags.append({'sign':sign,'original_index':ix,'square_member':not any(row)})
 reports.append({'lambda':point,'flags':flags});print(point,flags,flush=True)
Path('work/3324_formIII_projected_square_GF.json').write_text(json.dumps({'status':'FINITE_GF_POINT_DISCOVERY_NOT_GLOBAL_PROOF','reports':reports},indent=2)+'\n')
