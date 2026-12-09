import json,itertools,sympy as s
from pathlib import Path
x=s.Symbol('x');B=s.Matrix(json.load(open('work/284_six_line_family.json'))['B']);edges=list(itertools.combinations(range(4),2));h=[1,1,1,1,x,x+1]
def embed(hh):
 T=s.zeros(12,11)
 for j in range(11):T[j+1,j]=1
 for j in range(5):T[0,j]=-hh[j+1]
 return T
T=embed(h);B12=T*B*T.T;out=[]
for perm in itertools.permutations(range(4)):
 emap=[edges.index(tuple(sorted((perm[i],perm[j]))))for i,j in edges]
 for target in[x,1/x]:
  hy=[1,1,1,1,target,target+1];r=[s.sympify(hy[k])for k in emap];kap=s.cancel(r[0]*r[1]/r[3]);ll=list(map(s.cancel,[1,kap/r[0],kap/r[1],kap/r[2]]))
  if any(s.cancel(ll[i]*ll[j]*r[k]-kap*h[k])!=0 for k,(i,j)in enumerate(edges)):continue
  P=s.zeros(12)
  for j,(i,k)in enumerate(edges):P[emap[j],j]=ll[i]*ll[k];P[6+emap[j],6+j]=(1 if perm[i]<perm[k]else -1)*ll[i]*ll[k]
  DD=(P*B12*P.T).applyfunc(s.cancel);TT=embed(hy);targetB=(TT*B.subs(x,target)*TT.T).applyfunc(s.cancel);scale=s.cancel(DD[1,2]);assert scale!=0 and(DD-scale*targetB).applyfunc(s.cancel)==s.zeros(12)
  print(perm,'target',target,'scales',ll,'top',s.factor(scale),flush=True);out.append({'permutation':perm,'target_parameter':str(target),'column_scales':list(map(str,ll)),'top_scale':str(s.factor(scale))})
assert len(out)==8 and sum(r['target_parameter']=='x'for r in out)==4
Path('work/284_six_line_automorphisms.json').write_text(json.dumps(out,indent=2)+'\n')
