exec(open('work/cy0_422_single_identities.py').read().split('for degree in[1,2,3]:')[0])
from itertools import combinations_with_replacement
from sympy.polys.matrices import DomainMatrix
for degree in[1,2,3,4]:
 mons=[s.prod(cc)for cc in combinations_with_replacement(vs,degree)];col=[s.Poly(s.expand(m*q),*vs)for q in qs for m in mons];terms=sorted(set().union(*(set(pp.monoms())for pp in col)));M=s.Matrix([[pp.coeff_monomial(tt)for pp in col]for tt in terms]);targets=[vv**degree for vv in[z[4],z[8],z[11]]]+([z[4]*z[8]*z[11]]if degree==3 else[])
 for mult in targets:
  tar=s.Poly(s.expand(f*mult),*vs);T=s.Matrix([tar.coeff_monomial(tt)for tt in terms])
  try:
   sol,pars=M.gauss_jordan_solve(T);sol=sol.subs({x:0 for x in pars});out=[s.expand(sum(sol[j*len(mons)+k]*m for k,m in enumerate(mons)))for j in range(4)];assert s.expand(sum(g*q for g,q in zip(out,qs))-f*mult)==0;print('DELTA_MULT',mult,list(map(str,out)),flush=True);raise SystemExit
  except ValueError:pass
 print('NO_IDENTITY',degree,flush=True)
