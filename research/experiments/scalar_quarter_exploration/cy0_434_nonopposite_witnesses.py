import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};vs=[z[k]for k in[4,5,8,10,11,14]];h=s.Symbol('h')
for jj in[1,2,3,12]:
 for sign in[0,1,-1]if jj!=12 else[0]:
  sub={zz:0 for zz in z};sub[z[0]]=sub[z[jj]]=1;sub.update({zz:zz for zz in vs});su={z[11]:-2*sign*s.I*z[14]}if sign else{};pv=s.sympify(D['pf'],locals=ns).subs(sub).subs(su);q=[]
  for e in D['E'].values():
   e=s.Poly(s.expand(4*s.sympify(e,locals=ns).subs(sub).subs(su)),*vs)
   if e.is_zero:continue
   mon=s.prod(zz**min(ex[vs.index(zz)]for ex,co in e.terms())for zz in[z[4],z[8],z[11]]);ee=s.cancel(e.as_expr()/mon);q.append(ee)
  if jj==12:targets=[s.Integer(1)]
  elif not sign:targets=[z[11]**2+4*z[14]**2]
  elif jj==2:
   ii=sign*s.I;targets=[z[4]-((1-ii)*z[8]+(2*ii-2)*z[10]-4*z[14])/2,z[5]-((ii-1)*z[8]+(2*ii-2)*z[10]-4*ii*z[14])/4]
  else:
   ii=sign*s.I;targets=[z[8]+2*ii*z[10],z[5]-ii*z[10]+ii*z[14],z[4]+2*z[10]+2*z[14]]
  q.append(h*pv-1);name=f'434_{jj}_{sign}';meta={'case':jj,'sign':sign,'generators':list(map(str,q)),'targets':list(map(str,targets))};Path(f'work/{name}_generators.json').write_text(json.dumps(meta,indent=2)+'\n');fmt=lambda e:str(e).replace('**','^').replace('I','i');out='ring r=(0,i),('+','.join(map(str,vs))+',h),dp;\nminpoly=i^2+1;\nideal J='+','.join(map(fmt,q))+';\nideal T='+','.join(map(fmt,targets))+';\nideal G=std(J);\nprint("REDUCED");print(reduce(T,G));\nmatrix LL=lift(J,T);\nfor(int aa=1;aa<=nrows(LL);aa++){for(int bb=1;bb<=ncols(LL);bb++){print("COEFF "+string(aa)+" "+string(bb));print(string(LL[aa,bb]));}}\nquit;\n';Path(f'work/{name}.sing').write_text(out)
