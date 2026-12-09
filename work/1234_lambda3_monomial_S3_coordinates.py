import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from itertools import permutations
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_lambda3');v=D['symbols'];odd=(2,3,4,5,7,8,9,10,13);free=[v[j]for j in(0,1,6)+odd];Z=D['frame'];rr=Z.T.rref()[1];ZI=Z[list(rr),:].inv();left=s.Matrix(12,16,lambda j,k:ZI[j,rr.index(k)]if k in rr else 0);actions=[]
for perm in permutations(range(3)):
 A=s.zeros(4);A[3,3]=1
 for j,k in enumerate(perm):A[k,j]=1
 T=left*s.kronecker_product(A,A)*Z;C=T*D['matrix']*T.T;cv=[s.expand(C[j,k])for j,k in D['free_pairs']];chi=s.diff(cv[13],v[13]);assert chi in(1,-1);sgn=s.Permutation(perm).signature()if hasattr(s,'Permutation')else(-1)**sum(perm[j]>perm[k]for j in range(3)for k in range(j+1,3));actions.append((perm,cv,int(chi),int(sgn)))
chars=[a[2]for a in actions];trivial=all(a==1 for a in chars);assert trivial or chars==[a[3]for a in actions];extra=s.expand(sum(chi*cv[13]for perm,cv,chi,sgn in actions)/6);N=D['matrix'].extract([2,1,0],[3,4,5]);assert s.expand(sum(N))==0;off=[N[j,k]for j in range(3)for k in range(3)if j!=k];offsum=sum(off);diag=[s.expand(N[j,j]+offsum/3)for j in range(3)];E=[p+extra for p in diag]if trivial else[s.expand(diag[(j+1)%3]-diag[(j+2)%3]+extra)for j in range(3)];coords=[v[0],v[1],v[6],*off,*E];M=s.Matrix([[s.diff(p,x)for x in free]for p in coords]);assert M.det()!=0;x=s.symbols('x:12');V=M.inv()*s.Matrix(x);newactions=[]
for perm,cv,chi,sgn in actions:
 transformed=s.Matrix(coords).subs(dict(zip(v,cv)),simultaneous=True).subs(dict(zip(free,V)),simultaneous=True).applyfunc(s.expand);maps=[];signs=[]
 for p in transformed:
  match=[(j,a)for j,q in enumerate(x)for a in(1,-1)if p==a*q];assert len(match)==1,(perm,p);j,a=match[0];maps.append(j);signs.append(a)
 newactions.append({'permutation':perm,'character_sign':sgn,'maps':maps,'signs':signs})
print('MONOMIAL_S3_COORDINATES_DET',M.det(),'EXTRA_CHARACTER','trivial'if trivial else'sign',flush=True);PR,*px=ring(list(x),s.QQ)

def transform(expr):
 oldR,*ov=ring(list(v),s.QQ);p=oldR.from_expr(expr);images={j:PR.from_expr(V[free.index(v[j])])for j in(0,1,6)+odd};answer=PR.zero
 for mon,co in p.terms():
  pp=PR(co)
  for j,e in enumerate(mon):
   if e:pp*=images[j]**e
  answer+=pp
 return answer
rec=json.loads(Path('work/1223_lambda3_filtered_Schur_derivation_report.json').read_text());loc={str(q):q for q in v};polys=[transform(s.sympify(p,locals=loc))for p in rec['constraints']];P=transform(s.cancel(s.sympify(rec['SS_Pfaffian'],locals=loc)).as_numer_denom()[0])
def act(p,a):
 terms={}
 for mon,co in p.terms():
  mm=[0]*12;c=co
  for j,e in enumerate(mon):mm[a['maps'][j]]+=e;c*=a['signs'][j]**e
  terms[tuple(mm)]=c
 return PR.from_dict(terms)
for a in newactions:assert act(P,a)==a['character_sign']*P
report={'status':'ExactQQmonomialS3coordinatechange','free_original_indices':(0,1,6)+odd,'new_coordinates':list(map(str,coords)),'old_free_coordinates':list(map(str,V)),'determinant':str(M.det()),'extra_character':'trivial'if trivial else'sign','actions':newactions,'Schur_constraints':list(map(str,polys)),'Pfaffian_numerator':str(P),'low_product':'x0*x1*x2!=0'};Path('work/1234_lambda3_monomial_S3_coordinates_report.json').write_text(json.dumps(report,indent=2)+'\n');print('MONOMIAL_S3_SCHUR_READY',[len(p)for p in polys],'PTERMS',len(P),flush=True)
