import json,sympy as s
from pathlib import Path
D=json.loads(Path('work/415_c0_four_points_real.json').read_text());z=s.symbols('z0:18');ns={str(v):v for v in z};sub={z[j]:0 for j,w in enumerate(D['weights'])if tuple(w)!=(1,1,1,1)and j!=0};sub[z[0]]=1
Es={jk:s.factor(s.sympify(e,locals=ns).subs(sub))for jk,e in D['E'].items()};qs=[s.cancel(-4*Es['(0, 5)']/(z[11]*z[8])),s.cancel(-4*Es['(1, 4)']/(z[11]*z[4])),s.cancel(-4*Es['(2, 3)']/(z[4]*z[8])),s.cancel(-4*Es['(0, 1)']/z[11])];vs=[z[j]for j in[4,5,8,10,11,14]]
f=z[11]**2+4*z[14]**2
co=s.symbols('c:4');ans=s.solve(s.Poly(sum(cc*q for cc,q in zip(co,qs))-f,*vs).coeffs(),co);print('DELTA',ans,flush=True)
for sign in[1,-1]:
 ii=sign*s.I;ss={z[11]:-2*ii*z[14]};ps=[s.expand(q.subs(ss))for q in qs];u=z[4]-((1-ii)*z[8]+(2*ii-2)*z[10]-4*z[14])/2;v=z[5]-((ii-1)*z[8]+(2*ii-2)*z[10]-4*ii*z[14])/4
 for name,tar in[('U',z[14]*u),('V',z[14]*v)]:
  aa=s.solve(s.Poly(sum(cc*q for cc,q in zip(co,ps))-tar,*vs).coeffs(),co);print(sign,name,aa,flush=True)
for degree in[1,2,3]:
 from itertools import combinations_with_replacement
 mons=[s.prod(cc)for cc in combinations_with_replacement(vs,degree)];col=[s.Poly(s.expand(m*q),*vs)for q in qs for m in mons];terms=sorted(set().union(*(set(pp.monoms())for pp in col)));M=s.Matrix([[pp.coeff_monomial(tt)for pp in col]for tt in terms]);tar=s.Poly(s.expand(f*z[4]**degree),*vs);T=s.Matrix([tar.coeff_monomial(tt)for tt in terms]);
 try:
  sol,pars=M.gauss_jordan_solve(T);sol=sol.subs({x:0 for x in pars});out=[s.expand(sum(sol[j*len(mons)+k]*m for k,m in enumerate(mons)))for j in range(4)];assert s.expand(sum(g*q for g,q in zip(out,qs))-f*z[4]**degree)==0;print('DELTA_MULT',degree,list(map(str,out)),flush=True);break
 except ValueError:print('NO_IDENTITY',degree,flush=True)
