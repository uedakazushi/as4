import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());orbits=json.loads(Path('work/445_four_orbits.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};l,g,h=s.symbols('l g h');vs=[z[j]for j in[4,5,8,10,11,14]]
for case,rec in enumerate(orbits):
 rep=rec['representative'];sub={zz:0 for zz in z};sub.update({z[j]:1 for j in rep});
 if rec['rank']==3:sub[z[rep[-1]]]=l
 sub.update({zz:zz for zz in vs});p=s.expand(s.sympify(D['pf'],locals=ns).subs(sub));PP=s.Poly(p,*vs);units=[zz for zz in vs if p!=0 and min(ex[vs.index(zz)]for ex,co in PP.terms())>0];es=[]
 for e in D['E'].values():
  ee=s.Poly(s.expand(4*s.sympify(e,locals=ns).subs(sub)),*vs)
  if ee.is_zero:continue
  mon=s.prod(zz**min(ex[vs.index(zz)]for ex,co in ee.terms())for zz in units);es.append(s.cancel(ee.as_expr()/mon))
 es.append(h*p-1)
 if rec['rank']==3:es.append(g*l-1)
 if case==0:targets=[z[11]**2+4*z[14]**2]
 elif case==25:targets=[z[14],z[8],z[4],4*z[5]-z[11],4*z[10]-z[11],z[11]**2-8*(l+1)]
 else:targets=[s.Integer(1)]
 data=rec|{'case':case,'generators':list(map(str,es)),'targets':list(map(str,targets))};Path(f'work/455_{case}_generators.json').write_text(json.dumps(data,indent=2)+'\n');fmt=lambda e:str(e).replace('**','^');variables=vs+[h]+([l,g]if rec['rank']==3 else[]);out='ring r=0,('+','.join(map(str,variables))+'),dp;\nideal J='+','.join(map(fmt,es))+';\nideal T='+','.join(map(fmt,targets))+';\nprint("START '+str(case)+'");\nideal G=std(J);\nprint("GBSIZE");size(G);print("REDUCED");print(reduce(T,G));\nmatrix LL=lift(J,T);\nfor(int aa=1;aa<=nrows(LL);aa++){for(int bb=1;bb<=ncols(LL);bb++){print("COEFF "+string(aa)+" "+string(bb));print(string(LL[aa,bb]));}}\nquit;\n';Path(f'work/455_{case}.sing').write_text(out)
