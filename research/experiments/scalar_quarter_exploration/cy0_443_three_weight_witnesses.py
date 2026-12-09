import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());orbits=json.loads(Path('work/436_three_orbits.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};vs=[z[j]for j in[4,5,8,10,11,14]];h=s.Symbol('h')
for case,(rep,size)in enumerate(orbits):
 for sign in[0,1,-1]if case in[0,6]else[0]:
  sub={zz:0 for zz in z};sub.update({z[j]:1 for j in rep});sub.update({zz:zz for zz in vs});su={z[11]:-2*sign*s.I*z[14]}if sign else{};pv=s.expand(s.sympify(D['pf'],locals=ns).subs(sub).subs(su));PP=s.Poly(pv,*vs);units=[zz for zz in vs if pv!=0 and min(ex[vs.index(zz)]for ex,co in PP.terms())>0];q=[]
  for e in D['E'].values():
   e=s.Poly(s.expand(4*s.sympify(e,locals=ns).subs(sub).subs(su)),*vs)
   if e.is_zero:continue
   mon=s.prod(zz**min(ex[vs.index(zz)]for ex,co in e.terms())for zz in units);q.append(s.cancel(e.as_expr()/mon))
  if case not in[0,6,10]:targets=[s.Integer(1)]
  elif case==10:targets=[z[14],z[8],z[4],4*z[5]-z[11],4*z[10]-z[11],z[11]**2-8]
  elif not sign:targets=[z[11]**2+4*z[14]**2]
  elif case==0:
   ii=sign*s.I;targets=[z[8]+2*ii*z[10],z[5]-ii*z[10]+ii*z[14],z[4]+2*z[10]+2*z[14]]
  else:
   ii=sign*s.I;targets=[z[4]-((1-ii)*z[8]+(2*ii-2)*z[10]-4*z[14])/2,z[5]-((ii-1)*z[8]+(2*ii-2)*z[10]-4*ii*z[14])/4]
  q.append(h*pv-1);name=f'443_{case}_{sign}';meta={'case':case,'representative':rep,'orbit_size':size,'sign':sign,'generators':list(map(str,q)),'targets':list(map(str,targets))};Path(f'work/{name}_generators.json').write_text(json.dumps(meta,indent=2)+'\n');fmt=lambda e:str(e).replace('**','^').replace('I','i');out='ring r=(0,i),('+','.join(map(str,vs))+',h),dp;\nminpoly=i^2+1;\nideal J='+','.join(map(fmt,q))+';\nideal T='+','.join(map(fmt,targets))+';\nideal G=std(J);\nprint("REDUCED");print(reduce(T,G));\nmatrix LL=lift(J,T);\nfor(int aa=1;aa<=nrows(LL);aa++){for(int bb=1;bb<=ncols(LL);bb++){print("COEFF "+string(aa)+" "+string(bb));print(string(LL[aa,bb]));}}\nquit;\n';Path(f'work/{name}.sing').write_text(out)
