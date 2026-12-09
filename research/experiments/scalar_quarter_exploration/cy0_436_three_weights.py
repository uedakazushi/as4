import json,sympy as s
from pathlib import Path
from itertools import combinations,permutations
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};weights=[tuple(w)for w in D['weights']];ri=[j for j,w in enumerate(weights)if w!=(1,1,1,1)];lookup={w:j for j,w in enumerate(weights)};todo=set(combinations(ri,3));orbits=[]
while todo:
 rep=min(todo);orb={tuple(sorted(lookup[tuple(weights[j][p[k]]for k in range(4))]for j in rep))for p in permutations(range(4))};assert orb<=todo;todo-=orb;orbits.append((rep,len(orb)))
print('ORBITS',orbits,flush=True);Path('work/436_three_orbits.json').write_text(json.dumps(orbits,indent=2)+'\n')
for case,(rep,size)in enumerate(orbits):
 assert s.Matrix([weights[j]for j in rep]).rank()==3
 sub={z[j]:0 for j in ri};sub.update({z[j]:1 for j in rep});vs=[z[j]for j,w in enumerate(weights)if w==(1,1,1,1)];p=s.sympify(D['pf'],locals=ns).subs(sub);es=[s.expand(4*s.sympify(e,locals=ns).subs(sub))for e in D['E'].values()];es=[e for e in es if e];fmt=lambda e:str(e).replace('**','^');out='ring r=32003,('+','.join(map(str,vs))+',h),dp;\nideal J='+','.join(map(fmt,es))+',h*('+fmt(p)+')-1;\nprint("START '+str(case)+' '+str(rep)+'");\nideal G=std(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nwrite("work/436_'+str(case)+'_basis.txt",string(G));\nquit;\n';Path('work/436_'+str(case)+'.sing').write_text(out)
