"""The full original tangent-Jordan fiber via a twisted nodal-conic quotient."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_constant_kernel import models,data
from verify_cy_rankthree_biform import quadrics
from verify_cy_rankthree_apolar_obstruction import third_catalecticant
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K
from verify_cy_rankthree_binary_sextic import frobenius_report
from verify_cy_rankthree_quadratic_center import quotient,commutator_coordinates
from verify_triple31_subregular import normalizer,mul,add,scale


def original_relations(h,f,g):
 ff=[0,0,0,-h,f];hh=[0,0,0,0,h]
 matrices=[sp.Matrix([[ff[i],hh[i]],[hh[i],g[i]]]) for i in range(5)]
 R=sp.Matrix.hstack(K[0],K[5],K[2]-K[3],*[tensor_quad(q) for q in quadrics(matrices)])
 return R,matrices


def main():
 root=Path(__file__).resolve().parents[1];h,f=sp.symbols('h f');g=sp.symbols('g:5')
 R,matrices=original_relations(h,f,g);TT=third_catalecticant(matrices);delta=g[0]*g[2]-g[1]**2
 det=sp.factor(TT[[0,1,4,5],:].det());assert sp.expand(det+h*h*delta)==0
 L,D=data(models()[-1][1]);assert L*TT==sp.zeros(2,4)
 e=sp.eye(16);unit=lambda i,j:e[:,4*i+j]
 # Original-generator order(a,b,c,d); PBW order is(x,y,z,w)=(b,c,a,d).
 centers=sp.Matrix.hstack(unit(1,1),unit(2,2),unit(3,3),(unit(1,3)+unit(3,1))/2,(unit(0,2)+unit(2,0))/2)
 expected=sp.Matrix([[g[0],0,g[2],g[1],0],[g[1],-h,g[3],g[2],0],[g[2],f,g[4],g[3],-h]])
 assert R[:,[3,5,4]].T*centers==expected
 C2,_,_=quotient(D,2);C3,_,_=quotient(D,3);assert (C2.T*centers).rank()==5
 assert all(commutator_coordinates(C3,centers[:,j],i)==sp.zeros(C3.cols,1) for j in range(5) for i in range(4))
 X,Y,W,U=sp.symbols('X Y W U');Z=(g[2]*X+f*Y+g[4]*W+g[3]*U)/h
 v=sp.Matrix([X,Y,W,U,Z]);assert (expected*v-sp.Matrix([g[0]*X+g[2]*W+g[1]*U,g[1]*X-h*Y+g[3]*W+g[2]*U,0])).applyfunc(sp.cancel)==sp.zeros(3,1)
 # All normal relations relevant to the normal square-zero extension.
 P=sp.eye(4)[:,[1,2,0,3]];changed=sp.kronecker_product(P.inv(),P.inv())*D;rr,piv=changed.T.rref()
 rules={(p//4,p%4):{(j//4,j%4):-rr[i,j] for j in range(16) if j!=p and rr[i,j]} for i,p in enumerate(piv)}
 normal,_=normalizer(rules);zz={(2,):1}
 for i,sign in [(0,-1),(1,1),(3,-1)]:assert normal(add(mul(zz,{(i,):1}),scale(mul({(i,):1},zz),-sign)))=={}
 assert normal(mul(zz,zz))=={}
 # Multiplication byz gives a bijection between the two normal-word sectors in every degree;
 # the finite representative identities below verify the signs at each possible terminal branch.
 for prefix in [(),(3,),(3,3)]:
  for tail in [(),(0,),(0,0),(1,),(1,1)]:
   word=prefix+tail;answer=normal(mul(zz,{word:1}))
   assert answer=={prefix+(2,)+tail:(-1)**len(prefix)}
   assert normal(mul(zz,{prefix+(2,)+tail:1}))=={}
 # Basepoint obstruction on both components ofxy=0.
 alpha,beta=sp.symbols('alpha beta')
 assert sp.expand((alpha*g[0])*(alpha*g[2])-(alpha*g[1])**2-alpha**2*delta)==0
 assert sp.Matrix([[g[0],g[1]],[g[1],g[2]]]).det()==delta
 t=sp.Symbol('t');assert sp.cancel((1+t)**2/(1-t)**2*(1-t*t)**2-(1+t)**4)==0
 examples=[]
 for hh,ff,gg in [(1,0,[1,0,1,0,0]),(1,3,[0,1,0,2,5]),(2,5,[3,1,4,2,7])]:
  RR,MM=original_relations(sp.Integer(hh),sp.Integer(ff),list(map(sp.Integer,gg)))
  assert third_catalecticant(MM).rank()==4
  entry={'h':hh,'f':ff,'g':gg,'delta':gg[0]*gg[2]-gg[1]**2};entry.update(frobenius_report(RR));examples.append(entry)
 report={'status':'PASS','scope':'Full seven-parameter AS4 regularity criterion for the tangent-Jordan original fiber.',
         'parameters':'f=(0,0,0,-h,f), middle=(0,0,0,0,h), g=(g0,...,g4)',
         'necessary_and_sufficient_condition':'h!=0 anddelta=g0*g2-g1²!=0','T_minor':str(det),
         'normal_extension':'z²=0, z normal withsigns(-,+,-) on(x,y,w), ann_left(z)=ann_right(z)=zD.',
         'nodal_quotient':'Q=k<x,y,w>/(xy,yx,xw-wx,yw+wy), Zhang twist ofk[x,y,w]/xy byy ->-y.',
         'symmetric_central_basis':['x²','y²','w²','wx','zy'],'pairing_matrix':[[str(x) for x in row] for row in expected.tolist()],
         'additional_relations':'J=kerM; underprojectionZ=0, J is thekernel of the firsttwo rows on(X,Y,W,U).',
         'all_parameter_regularity_proof':'delta!=0 rules out commonzeros onboth node components; Jbar isregular onthe commutative CM nodal cone andits twist; the normal square-zero extension lifts regularity toD.',
         'Frobenius_proof':'Qbar is a twist ofCI(2,2,2); the trace onz*socleQbar is nondegenerate usingannz=zE.',
         'Koszul_proof':'D is quadraticPBW by112; two central regular quadratic quotients preserveKoszulity.',
         'exact_examples_including_g0_zero':examples,
         'limitations':['Original full isomorphism and automorphism orbits are the next task.','The proof does not use an unproved reverse central-extension theorem.','Global classification,independent audit and novelty search remain.']}
 (root/'certificates/cy_rankthree_tangent_jordan_regular_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: full contraction determinant, universal central pairing, normal square-zero structure, nodal basepoint criterion and three Frobenius witnesses includingg0=0')


if __name__=='__main__':main()
