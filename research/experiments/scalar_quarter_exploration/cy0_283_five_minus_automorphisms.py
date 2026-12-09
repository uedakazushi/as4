import json,itertools,sympy as s
from pathlib import Path
B=s.Matrix(json.load(open('work/283_five_minus_point.json'))['B']);h=[1,1,1,1,-1,0];edges=list(itertools.combinations(range(4),2));T=s.zeros(12,11)
for j in range(11):T[j+1,j]=1
for j in range(5):T[0,j]=-h[j+1]
B12=T*B*T.T;out=[]
for perm in itertools.permutations(range(4)):
 emap=[edges.index(tuple(sorted((perm[i],perm[j]))))for i,j in edges]
 if emap[5]!=5:continue
 r=[h[k]for k in emap];kap=s.Rational(r[0]*r[1],r[3]);ll=[s.S.One,kap/r[0],kap/r[1],kap/r[2]];assert all(s.expand(ll[i]*ll[j]*r[k]-kap*h[k])==0 for k,(i,j)in enumerate(edges))
 P=s.zeros(12)
 for k,(i,j)in enumerate(edges):P[emap[k],k]=ll[i]*ll[j];P[6+emap[k],6+k]=(1 if perm[i]<perm[j]else -1)*ll[i]*ll[j]
 D=P*B12*P.T;scale=next(s.cancel(D[i,j]/B12[i,j])for i in range(12)for j in range(12)if B12[i,j]);assert D==scale*B12
 print(perm,ll,scale,flush=True);out.append({'permutation':perm,'column_scales':ll,'top_scale':scale})
assert len(out)==4
Path('work/283_five_minus_automorphisms.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
