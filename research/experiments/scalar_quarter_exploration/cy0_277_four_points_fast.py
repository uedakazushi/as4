import sys,json,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;x,y=s.symbols('x y');mon=[a*b,a*c,a*d,b*c,b*d,c*d];ZZ=list(map(tensor_quad,mon))+K;pairs=list(itertools.combinations(range(12),2));basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i])for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I)for j in range(66)]);ns=M.nullspace();assert len(ns)==18;N=s.Matrix.hstack(*ns);cc=s.symbols('c:18');co=N*s.Matrix(cc);B0=s.zeros(12)
for val,(i,j)in zip(co,pairs):B0[i,j]=val;B0[j,i]=-val
cases={'edge':[1,0,0,0,0,0],'adjacent':[1,1,0,0,0,0],'matching':[1,0,0,0,0,1],'triangle':[1,1,0,1,0,0],'star':[1,1,1,0,0,0],'path':[1,0,0,1,0,1],'cycle':[1,0,x,1,0,1],'paw':[1,1,1,1,0,0],'five':[1,1,1,1,x,0],'six':[1,1,1,1,x,y]};out=[]
for name,hh in cases.items():
 eq=s.Matrix([hh+[0]*6])*B0;L=s.Matrix(list(eq)).jacobian(cc);DM=DomainMatrix.from_Matrix(L).convert_to(s.QQ_I.frac_field(x,y));rr,piv=DM.rref();rows=DM.extract(range(12),piv).transpose().rref()[1];minor=s.factor(DM.domain.to_sympy(DM.extract(rows,piv).det()));NN=DM.nullspace().to_Matrix().T;ker=[NN[:,j]for j in range(NN.cols)];dim=len(ker);tt=s.symbols('t:'+str(dim));coords=s.Matrix.hstack(*ker)*s.Matrix(tt);BB=B0.subs(dict(zip(cc,coords)),simultaneous=True).applyfunc(s.factor);B=BB[1:,1:];T=s.zeros(12,11)
 for j in range(11):T[j+1,j]=1
 for j in range(5):T[0,j]=-hh[j+1]
 assert (BB-T*B*T.T).applyfunc(s.cancel)==s.zeros(12)
 print(name,'rank',len(piv),'kernel',dim,'minor',minor,flush=True)
 out.append({'case':name,'annihilator_coefficients':list(map(str,hh)),'small_linear_system':[[str(v)for v in row]for row in L.tolist()],'pivot_rows':rows,'pivot_columns':piv,'rank_minor':str(minor),'kernel':[list(map(str,n))for n in ker],'B':[[str(v)for v in row]for row in B.tolist()]});Path('work/277_four_points_fast.json').write_text(json.dumps(out,indent=2)+'\n')
Path('work/277_squarefree_cyclic_kernel.json').write_text(json.dumps({'full18_kernel':[list(map(str,n))for n in ns],'coefficient_matrix':[[str(v)for v in row]for row in B0.tolist()]},indent=2)+'\n')
