import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
x,z=s.symbols('x z');a,b,c,d=Y;qs=[a*c,a*d-x*a*b,b*c-a*b,b*d,c*d-a*b];Z=s.Matrix.hstack(*map(tensor_quad,qs),*K);G=s.Matrix([x*z*c,d,z*a,x*b]).jacobian(Y).T;GG=s.kronecker_product(G,G);rows=Z.T.rref()[1];T=Z[rows,:].inv()*(GG*Z)[rows,:];assert (Z*T-GG*Z).applyfunc(s.expand)==s.zeros(16,11);out=[]
for rec in json.load(open('work/281_cycle_middle_hilbert.json')):
 B=s.Matrix(rec['B']);DD=(T*B*T.T).applyfunc(s.expand);lam=s.factor(DD[0,1]/B[0,1]);eq=[s.factor(e)for e in DD-lam*B if e];common=s.factor(s.polys.polytools.terms_gcd(s.gcd_list(eq)));print('eps',rec['epsilon'],'lambda',lam,'gcd',common,flush=True)
 out.append({'epsilon':rec['epsilon'],'G':G.tolist(),'lambda':str(lam),'equation_gcd':str(common)})
Path('work/281_cycle_automorphism.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
