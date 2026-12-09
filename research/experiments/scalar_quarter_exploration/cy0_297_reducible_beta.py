import json,sympy as s
from pathlib import Path
r=json.load(open('work/296_conic_pf.json'))[1];u=s.symbols('u:14');free=[u[j]for j in [0,1,2,4,5,6,7,8,10,11]];out=[]
for name,sub in [('transverse',{u[3]:0,u[9]:0,u[12]:0,u[13]:1-u[10]}),('mixed',{u[3]:0,u[9]:1,u[12]:1,u[13]:-u[10]}),('axis',{u[3]:0,u[9]:1,u[12]:0,u[13]:-u[10]})]:
 pp=[s.Poly(s.sympify(q).subs(sub,simultaneous=True),*free)for q in r['pfaffians']];hh=[s.Poly(s.sympify(q).subs(sub,simultaneous=True),*free)for q in r['H']]
 def sf(p):return '+'.join('('+str(c)+')*'+('*'.join(str(v)+'^'+str(e)for v,e in zip(free,m)if e)or'1')for m,c in p.terms())
 base='LIB "primdec.lib";ring r=0,('+','.join(map(str,free))+'),dp;short=0;option(redSB);ideal I='+','.join(sf(p)for p in pp)+';ideal H='+','.join(sf(p)for p in hh)+';print("BETA_DATA_READY");\n';Path('work/297_'+name+'_data.sing').write_text(base)
 cmd='< "work/297_'+name+'_data.sing";\nideal G=std(I);print("GB_READY "+string(size(G)));print(G);write("work/297_'+name+'_gb.txt",G);print("DIM "+string(dim(G)));int k;ideal J;print("H_NORMAL_FORMS");print(reduce(H,G));for(k=1;k<=6;k++){print("SAT "+string(k));J=sat(I,ideal(H[k]));print(J);write("work/297_'+name+'_sat"+string(k)+".txt",J);}quit;\n';Path('work/297_'+name+'_saturations.sing').write_text(cmd)
 out.append({'case':name,'substitution':{str(k):str(v)for k,v in sub.items()},'free_variables':list(map(str,free)),'pfaffians':[str(p.as_expr())for p in pp],'H':[str(p.as_expr())for p in hh]})
Path('work/297_normalized_beta.json').write_text(json.dumps(out,indent=2)+'\n')
