import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z}
for mode in ['single','full']:
 sub={z[j]:0 for j,w in enumerate(D['weights'])if tuple(w)!=(1,1,1,1)and j!=0}if mode=='single'else{}
 vs=[v for v in z if v not in sub];p=s.sympify(D['pf'],locals=ns).subs(sub)
 es=[s.expand(4*s.sympify(e,locals=ns).subs(sub))for e in D['E'].values()];es=[e for e in es if e]
 out='ring r=32003,('+','.join(map(str,vs))+',h),dp;\noption(redSB);\nideal J='+','.join(str(e).replace('**','^')for e in es)+',h*('+str(p).replace('**','^')+')-1;\nprint("START '+mode+'");\nideal G=std(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nwrite("work/419_'+mode+'_basis.txt",G);\nquit;\n'
 Path('work/419_'+mode+'.sing').write_text(out)
