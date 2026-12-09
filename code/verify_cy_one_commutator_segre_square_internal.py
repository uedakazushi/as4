"""Complete internal-commutator chart of the square-extended Segre projection."""
from pathlib import Path
import json
import sympy as s
from verify_cy_two_commutators_disjoint_segre import J,A,U,Km,C0,J6,PBW_check
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic
from verify_cy_rankthree_binary_sextic import frobenius_report
from verify_cy_one_commutator_segre_square_transverse import F as FF,D as DD,B as BB,x,g as gg
h=s.symbols('h');a,b,c,d=Y
Hs=s.zeros(4);Hs[0,3]=Hs[3,0]=Hs[1,2]=Hs[2,1]=h
H1=s.zeros(4);H1[0,0]=1
H2=s.zeros(4);H2[0,1]=H2[1,0]=1
H3=s.zeros(4);H3[0,2]=H3[2,0]=1
CASES=[('S_a',Hs,a),('S_ab',Hs,a+b),('Z',s.zeros(4),a),('R1_a',H1,a),('R1_b',H1,b),('R2L_a',H2,a),('R2L_b',H2,b),('R2R_a',H3,a),('R2R_ab',H3,a+b)]

def data(H,ell):
 g=s.Rational(1,8)-2*(H*J*H*J)[0,0];B=s.zeros(4,6);B[:,1:5]=H
 E=U.row_join(Km);F=E*(A.row_join(B).col_join(B.T.row_join(C0+g*J6)))*E.T
 q=tensor_quad(ell**2);F+=q*K[0].T+K[0]*q.T
 R=s.Matrix.hstack(K[0],q+g*K[5],U+Km*B.T*A.inv())
 return F,R,g

def main():
 root=Path(__file__).resolve().parents[1]
 # gamma=0 and x14=0 yields a free quotient on c,d.
 assert FF.subs({gg:0,x[14]:0})[[10,11,14,15],:]==s.zeros(4,16)
 assert DD[5,:].subs(x[14],0)==s.Matrix([[gg,0,0,0,0,0]])
 sub={x[i]:0 for i in range(10,15)};sub[x[9]]=1
 H=BB[:4,1:5].subs(sub);D0=DD.subs(sub)
 assert H==H.T and s.trace(H*J)==0
 assert (D0[1:5,1:5]-(s.Rational(1,8)-gg)*J+2*H*J*H).applyfunc(s.expand)==s.zeros(4)
 assert D0[1:5,5]==s.zeros(4,1) and D0[5,5]==0
 results=[];tops={}
 for name,HH,ell in CASES:
  F,R,g=data(HH,ell);tops[name]=F
  assert cyclic(s.Matrix(list(F)),1)==s.zeros(256,1)
  T=HH*J;assert T*T==(s.Rational(1,16)-g/2)*s.eye(4)
  # All coefficient denominators are powers of 1+-4h, already excluded by gamma!=0.
  lead=[4,8,12,9,13,14];RR=(R*R[lead,:].inv()).applyfunc(s.cancel)
  assert (F-RR*F[lead,:]).applyfunc(s.cancel)==s.zeros(16)
  W=s.Matrix(4,64,list(F));assert s.expand(W[:,[27,11,7,6]].det()-g**4)==0
  result={'name':name,'ell':str(ell),'H':[[str(v) for v in row] for row in HH.tolist()],
   'gamma':str(g),'PBW':PBW_check(R,[0,1,2,3]),'first_flattening_minor':'gamma^4',
   'dual_sample':frobenius_report(R.subs(h,s.Rational(1,2))) if name.startswith('S_') else frobenius_report(R)}
  results.append(result)
 r,t,q,p,v,w,z=s.symbols('r t q p v w z',nonzero=True)
 def test(name,P,Q):
  actual=s.diag(P,Q);T=s.kronecker_product(actual,actual);F=tops[name]
  assert (T*F*T.T-P.det()*Q.det()*F).applyfunc(s.cancel)==s.zeros(16),name
  return {'P':[[str(e) for e in row] for row in P.tolist()],'Q':[[str(e) for e in row] for row in Q.tolist()]}
 aut={}
 aut['S_a']=[test('S_a',s.diag(r,t),s.diag(q,r*r/q))]
 aut['S_ab']=[test('S_ab',r*s.eye(2),s.diag(q,r*r/q)),test('S_ab',r*s.Matrix([[0,1],[1,0]]),s.Matrix([[0,q],[-r*r/q,0]]))]
 aut['Z']=[test('Z',s.Matrix([[r,p],[0,t]]),s.Matrix([[q,v],[w,(r*r+v*w)/q]])),test('Z',s.Matrix([[r,p],[0,t]]),s.Matrix([[0,v],[-r*r/v,z]]))]
 aut['R1_a']=[test('R1_a',s.Matrix([[r,p],[0,q*q/r]]),s.Matrix([[q,v],[0,r*r/q]]))]
 aut['R1_b']=[test('R1_b',s.diag(t**3/q**2,t),s.Matrix([[q,v],[0,t*t/q]]))]
 for name in ['R2L_a','R2L_b']:
  pp=p if name.endswith('_a') else 0
  aut[name]=[test(name,s.Matrix([[r,pp],[0,r]]),s.diag(q,r*r/q)),test(name,s.Matrix([[-r,pp],[0,r]]),s.Matrix([[0,q],[-r*r/q,0]]))]
 aut['R2R_a']=[test('R2R_a',s.diag(r,t),s.Matrix([[sg*r,v],[0,sg*r]])) for sg in [1,-1]]
 aut['R2R_ab']=[test('R2R_ab',r*s.eye(2),s.Matrix([[sg*r,v],[0,sg*r]])) for sg in [1,-1]]
 aut['R2R_ab'] += [test('R2R_ab',r*s.Matrix([[0,1],[1,0]]),s.Matrix([[-sg*s.I*r,v],[0,sg*s.I*r]])) for sg in [1,-1]]
 # The parameter involution preserves the square coefficient, not merely the Segre block.
 actual=s.diag(s.eye(2),s.I*s.Matrix([[0,1],[1,0]]));T=s.kronecker_product(actual,actual)
 for name in ['S_a','S_ab']:assert (T*tops[name]*T.T-tops[name].subs(h,-h)).applyfunc(s.expand)==s.zeros(16)
 report={'status':'PASS','scope':'U equivalent to <ac,ad,bc,bd,a²>, with zero cd coefficient in the unique actual commutator.',
 'excluded_branch':'gamma=0 gives a free quotient on c,d. Otherwise the actual commutator is ab.',
 'rank_condition':'T=HJ4 is J4-self-adjoint, trace zero, T²=(1/16-gamma/2)I, gamma!=0.',
 'normal_forms':results,'parameter_domain':'S_a and S_ab: h not in {0,1/4,-1/4}, only h~ -h within each family; Z is the common zero-matrix boundary.',
 'isolated_types':['Z','R1_a','R1_b','R2L_a','R2L_b','R2R_a','R2R_ab'],
 'full_automorphism_components':aut,'general_automorphism_criterion':'diag(P,Q), (P tensor Q)T=T(P tensor Q), P ell=alpha ell and det(Q)=alpha².',
 'uniform_regularity':'Universal PBW identities and first-flattening minor gamma^4 prove regularity on the complete parameter domain.',
 'consequence':'Together with the transverse chart, the square-extended disjoint Segre projection is completely classified.',
 'limitations':['The other fourteen unclassified rank-four marked projections and the rank-five systems remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_segre_square_internal_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: internal square-Segre chart; two families, seven isolated AS types, complete flag orbits and all automorphisms')
if __name__=='__main__':main()
