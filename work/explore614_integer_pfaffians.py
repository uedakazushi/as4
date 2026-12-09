exec(open('work/explore596_full_pfaffian_generators.py').read().split("p=pf(tuple(range(6)))")[0])
def clear(pp):
 den=s.ilcm(*[int(co.denominator)for co in pp.values()]);return pp*int(den),int(den)
pp,den=clear(pf(tuple(range(6))));equations=[fmt(clear(poly)[0])for poly in polys]+['h*('+fmt(pp)+')-'+str(den),'g*z0*z1*z2*z9*z12*z13*z15*z16-1'];script='ring r=integer,('+','.join(map(str,symbols))+',h,g),dp;\nideal J='+','.join(equations)+';\nideal G=std(J);\nprint("SIZE");size(G);\nfor(int j=1;j<=ncols(G);j++){if(deg(G[j])==0){print("CONSTANT");G[j];}}\nprint("COMPLETED");quit;\n';Path('work/614_integer_pfaffians.sing').write_text(script)
exec(Path('work/run596_full_pfaffians.py').read_text().replace('596_full_pfaffians.sing','614_integer_pfaffians.sing').replace('596_full_pfaffian_solve.log','614_integer_pfaffians.log').replace('596_solve_report.json','614_solve_report.json').replace("'field_characteristic':1009","'coefficient_ring':'ZZ'"))
