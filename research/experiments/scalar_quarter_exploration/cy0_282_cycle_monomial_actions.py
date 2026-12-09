import json,itertools,sympy as s
from pathlib import Path
x,z=s.symbols('x z');t=s.symbols('t:7');B=s.Matrix(json.load(open('work/281_cycle_polynomial_B.json'))['B']);edges=list(itertools.combinations(range(4),2));h=[1,0,x,1,0,1];support={0,2,3,5}
def embed(hh):
 T=s.zeros(12,11)
 for j in range(11):T[j+1,j]=1
 for j in range(5):T[0,j]=-hh[j+1]
 return T
T=embed(h);B12=T*B*T.T;out=[]
for perm in itertools.permutations(range(4)):
 emap=[edges.index(tuple(sorted((perm[i],perm[j]))))for i,j in edges]
 if {emap[j]for j in support}!=support:continue
 yy=s.Symbol('y');hy=[1,0,yy,1,0,1];ratio=s.cancel(hy[emap[3]]*hy[emap[2]]/(hy[emap[5]]*hy[emap[0]]));assert ratio in[yy,1/yy];target=x if ratio==yy else 1/x;hy=[s.sympify(v).subs(yy,target)for v in hy];ll=[z,1,s.cancel(z*hy[emap[0]]/hy[emap[3]]),s.cancel(hy[emap[3]]/hy[emap[5]])];P=s.zeros(12)
 for j,(i,k)in enumerate(edges):
  P[emap[j],j]=ll[i]*ll[k];P[6+emap[j],6+j]=(1 if perm[i]<perm[k]else -1)*ll[i]*ll[k]
 DD=(P*B12*P.T)[1:,1:];tp=[DD[0,1]/4,DD[0,2]/4,-DD[1,2]/4,DD[1,4]/4,DD[2,3]/4,-DD[2,4]/(4*target),DD[1,3]/4];tp=list(map(s.cancel,tp));expected=B.subs(x,target).subs(dict(zip(t,tp)),simultaneous=True);assert (DD-expected).applyfunc(s.cancel)==s.zeros(11)
 families=[]
 for ep in[1,-1]:
  v=[s.factor(q.subs(dict(zip(t,[1,ep*x,0,0,-ep*x,0,1])),simultaneous=True))for q in tp];eps2=s.cancel(v[1]/(target*v[0]));assert eps2 in[1,-1]and s.cancel(v[4]+eps2*target*v[6])==0 and [v[j]for j in[2,3,5]]==[0,0,0];condition=s.factor(v[0]-v[6]);families.append({'epsilon':ep,'target_epsilon':int(eps2),'t0_prime':str(v[0]),'t6_prime':str(v[6]),'normalization_equation':str(condition)})
 pp=[s.factor(q.subs({x:-1,**dict(zip(t,[0,0,0,1,0,1,0]))},simultaneous=True))for q in tp];assert [pp[j]for j in[0,1,2,4,6]]==[0]*5 and s.cancel(pp[3]-pp[5])==0 and pp[3]!=0
 print('perm',perm,'xmap',target,'epsmap',[r['target_epsilon']for r in families],'norm',families[0]['normalization_equation'],'pointscale',pp[3],flush=True)
 out.append({'permutation':perm,'target_parameter':str(target),'diagonal_multipliers_with_B1':list(map(str,ll)),'full_coefficient_action':list(map(str,tp)),'families':families,'isolated_point_scale':str(pp[3])})
Path('work/282_cycle_monomial_actions.json').write_text(json.dumps(out,indent=2)+'\n')
