exec(open('work/5099_third_closed_parameter_separation_and_elliptic_points.py').read().split('# S is intrinsic')[0])
# Last exec includes all 5099 if comment changed; definitions available.
assert C[0][6]==F.generator/F(u)
assert F(u*u)*(C[0][4]-2*C[0][7])==F((u*(1+alpha)-delta))*s
for vv,name in [(P,'P')]:
 a,b=complete_norm(vv);print(name,'NORM_FACTORS',[(str(v),e)for v,e in a.factor()[1]],[(str(v),e)for v,e in b.factor()[1]],flush=True)
for formula in ['u^2-6*u+1','u^2-34*u+1']:
 g=qqpoly(formula);rr=-qqpoly(graphs[formula]['critical_r_graph'])%g;v=F.square;a,b=kval(v.a,rr,g),kval(v.b,rr,g);val=(a*a-kval(E.square,rr,g)*b*b)%g;assert val.gcd(g).degree()==0
print('PASS_ETA_SQUARE_UNIT_ON_REMAINING_PUNIT_MINUS_QUADRATIC_GRAPHS',flush=True)
g=qqpoly('u^2-198*u+1');rr=qqpoly('(u-99)/70')%g;a,b=kval(F.square.a,rr,g),kval(F.square.b,rr,g);val=(a*a-kval(E.square,rr,g)*b*b)%g;assert val.gcd(g).degree()==0
print('PASS_ETA_SQUARE_UNIT_ON_NONNODE_COMPLEMENT198_GRAPH',flush=True)
