import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());orbits=json.loads(Path('work/445_four_orbits.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};l=s.Symbol('l');vs=[z[j]for j in[4,5,8,10,11,14]]
for case,rec in enumerate(orbits):
 rep=rec['representative'];sub={zz:0 for zz in z};sub.update({z[j]:1 for j in rep});
 if rec['rank']==3:sub[z[rep[-1]]]=l
 sub.update({zz:zz for zz in vs});p=s.expand(s.sympify(D['pf'],locals=ns).subs(sub));es=[s.expand(4*s.sympify(e,locals=ns).subs(sub))for e in D['E'].values()];es=[e for e in es if e];fmt=lambda e:str(e).replace('**','^');field='(0,l)'if rec['rank']==3 else'0';out='ring r='+field+',('+','.join(map(str,vs))+',h),dp;\nideal J='+','.join(map(fmt,es))+',h*('+fmt(p)+')-1;\nprint("START '+str(case)+'");\nideal G=std(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nwrite("work/448_'+str(case)+'_basis.txt",string(G));\nif(size(G)==1 && G[1]==1){matrix LL=lift(J,ideal(1));for(int aa=1;aa<=nrows(LL);aa++){print("COEFF "+string(aa));print(string(LL[aa,1]));}}\nquit;\n';Path('work/448_'+str(case)+'.sing').write_text(out)
