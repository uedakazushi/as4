import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z}
for j in[1,2,3,12,17]:
 sub={z[k]:0 for k,w in enumerate(D['weights'])if tuple(w)!=(1,1,1,1)};sub[z[0]]=1;sub[z[j]]=1;vs=[z[k]for k,w in enumerate(D['weights'])if tuple(w)==(1,1,1,1)];p=s.sympify(D['pf'],locals=ns).subs(sub);es=[s.expand(4*s.sympify(e,locals=ns).subs(sub))for e in D['E'].values()];es=[e for e in es if e];out='LIB "primdec.lib";\nring r=(0,i),('+','.join(map(str,vs))+',h),dp;\nminpoly=i^2+1;\noption(redSB);\nideal J='+','.join(str(e).replace('**','^')for e in es)+',h*('+str(p).replace('**','^')+')-1;\nprint("START '+str(j)+'");\nideal G=std(J);\nprint("GBSIZE");size(G);print("DIM");dim(G);\nlist P=minAssGTZ(G);\nprint("COMPONENTS");size(P);\nfor(int jj=1;jj<=size(P);jj++){write("work/426_'+str(j)+'_component_"+string(jj)+".txt",P[jj]);}\nquit;\n';Path('work/426_'+str(j)+'.sing').write_text(out)
