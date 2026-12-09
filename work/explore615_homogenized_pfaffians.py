exec(open('work/explore596_full_pfaffian_generators.py').read().split("p=pf(tuple(range(6)))")[0])
def homogenize(poly,degree):
 terms=[]
 for mon,co in poly.terms():
  power=degree-sum(mon);assert power>=0;term=str(co)+''.join('*'+str(v)+('^'+str(n)if n>1 else'')for v,n in zip(symbols,mon)if n)
  if power:term+='*t'+('^'+str(power)if power>1 else'')
  terms.append(term)
 return'+'.join(terms).replace('+-','-')
p=pf(tuple(range(6)));equations=[homogenize(poly,4)for poly in polys]+['h*('+homogenize(p,3)+')-t^4','g*z0*z1*z2*z9*z12*z13*z15*z16-t^9'];text='ring r=1009,('+','.join(map(str,symbols))+',h,g,t),dp;\nideal J='+','.join(equations)+';\nideal G=slimgb(J);\nprint("SIZE");size(G);\nint firstpower;for(int j=1;j<=64;j++){if(firstpower==0 && reduce(t^j,G)==0){firstpower=j;}}\nprint("FIRST_T_POWER");firstpower;\nwrite("work/615_homogeneous_basis.txt",string(G));\nprint("COMPLETED");quit;\n';Path('work/615_homogeneous.sing').write_text(text)
exec(Path('work/run596_full_pfaffians.py').read_text().replace('596_full_pfaffians.sing','615_homogeneous.sing').replace('596_full_pfaffian_solve.log','615_homogeneous.log').replace('596_solve_report.json','615_solve_report.json'))
