import sympy as s,json,sys
from pathlib import Path
from itertools import combinations,product
sys.path.insert(0,'code');sys.path.insert(0,'work')
from verify_scalar_large_commutators import K,cyclic,INDEX,WORDS
from verify_cy_three_commutators_reduction import tensor_quad
from rect_minor import rect_minor,ordered_det
k,t,z=s.symbols('k t z');pars=[k,t,z];ij=list(combinations(range(11),2));phase=[s.Integer(1)]*5+[s.I]*6
perm=[INDEX[(w[::-1])[1:]+(w[::-1])[:1]]for w in WORDS]
assert all(perm[perm[j]]==j for j in range(256))
for name,point in [('L1',{k:2,t:3,z:5}),('Kuy',{k:2,t:3,z:5}),('L010',{k:2,t:3,z:5}),('L011',{k:2,t:3,z:5})]:
 rec=json.load(open('work/361_D1_sq_'+name+'_full.json'));U=[s.sympify(q)for q in rec['U']];Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,l])-s.kronecker_product(Z[:,l],Z[:,j]),s.I)*phase[j]*phase[l]for j,l in ij]);bar=M.applyfunc(lambda e:s.expand(e).xreplace({s.I:-s.I}));assert(bar-s.I*M[perm,:]).applyfunc(s.expand)==s.zeros(256,55)
 R=((M+bar)/2).applyfunc(s.expand);assert all(not e.has(s.I)for e in R);assert(M-R+s.I*R[perm,:]).applyfunc(s.expand)==s.zeros(256,55)
 n=len(rec['N']);rr,cc=rect_minor(R,pars,point,55-n);det=ordered_det(R[rr,cc],pars);print('REAL_MINOR',name,s.factor(det),flush=True);rec.update(real_constraint_rows=rr,real_constraint_cols=cc,real_constraint_determinant=str(det),real_constraint_permutation=perm)
 Path('work/365_'+name+'_real.json').write_text(json.dumps(rec,indent=2)+'\n')
