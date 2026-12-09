import json,sympy as s
from itertools import combinations,permutations
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());ww=[tuple(w)for w in D['weights']];ri=[j for j,w in enumerate(ww)if w!=(1,1,1,1)];lookup={w:j for j,w in enumerate(ww)};orbits=[]
for size in range(5,13):
 todo=set(combinations(ri,size));reps=[]
 while todo:
  rep=min(todo);orb={tuple(sorted(lookup[tuple(ww[j][p[k]]for k in range(4))]for j in rep))for p in permutations(range(4))};assert orb<=todo;todo-=orb;basis=[rep[k]for k in s.Matrix([ww[j]for j in rep]).T.rref()[1]];reps.append({'support_size':size,'case':len(reps),'representative':rep,'orbit_size':len(orb),'basis':basis,'rank':len(basis)})
 orbits+=reps;print(size,'ORBITS',len(reps),'RANK3',sum(r['rank']==3 for r in reps),flush=True)
Path('work/459_higher_orbits.json').write_text(json.dumps(orbits,indent=2)+'\n')
z=s.symbols('z0:18');ns={str(v):v for v in z};h,g=s.symbols('h g');vs=[z[j]for j in[4,5,8,10,11,14]]
for rec in orbits:
 if rec['support_size']not in[5,12]:continue
 rep=rec['representative'];basis=rec['basis'];pars=[z[j]for j in rep if j not in basis];sub={zz:0 for zz in z};sub.update({z[j]:1 for j in basis});sub.update({zz:zz for zz in pars+vs});p=s.expand(s.sympify(D['pf'],locals=ns).subs(sub));es=[s.expand(4*s.sympify(e,locals=ns).subs(sub))for e in D['E'].values()];es=[e for e in es if e];es+=[h*p-1,g*s.prod(pars)-1];variables=vs+pars+[h,g];name='459_'+str(rec['support_size'])+'_'+str(rec['case']);meta=rec|{'generators':list(map(str,es))};Path('work/'+name+'_generators.json').write_text(json.dumps(meta,indent=2)+'\n');fmt=lambda e:str(e).replace('**','^');out='ring r=0,('+','.join(map(str,variables))+'),dp;\nideal J='+','.join(map(fmt,es))+';\nprint("START '+name+'");\nideal G=std(J);\nprint("GBSIZE");size(G);print("DIM");dim(G);\nwrite("work/'+name+'_basis.txt",string(G));\nquit;\n';Path('work/'+name+'.sing').write_text(out)
