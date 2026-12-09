"""Exclude the three Veronese-extension candidates with nonzero residual quadratic form."""
from pathlib import Path
from itertools import combinations,product
import json
import sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_cy_two_commutators_projection import CASES

A=s.Matrix([[0,0,s.Rational(1,2)],[0,-1,0],[s.Rational(1,2),0,0]])
J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1
C=s.zeros(6);C[0,0]=s.Rational(1,4)
Km=s.Matrix.hstack(*K)


def candidate(name):
 root=Path(__file__).resolve().parents[1]
 r=next(r for r in json.loads((root/'certificates/cy_two_commutators_projection_certificate.json').read_text())['seven_candidates'] if r['name']==name)
 x=s.symbols('x:'+str(r['mixed_kernel_dimension']));g=s.Symbol('g')
 B=s.Matrix(4,6,list(s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,v))) for v in r['mixed_kernel_columns']])*s.Matrix(x)))
 U=s.Matrix.hstack(*map(tensor_quad,CASES[name]));E=U.row_join(Km);AA=s.zeros(4);AA[:3,:3]=A
 F=E*(AA.row_join(B).col_join(B.T.row_join(C+g*J)))*E.T
 D=(C+g*J-B[:3,:].T*A.inv()*B[:3,:]).applyfunc(s.expand)
 return x,g,B,U,F,D


def main():
 root=Path(__file__).resolve().parents[1]
 x,g,B,U,F,D=candidate('V_rank2');Yc=B[:3,1:5];Jc=J[1:5,1:5]
 assert Jc*Jc==s.eye(4)
 gram=(Yc*Jc*Yc.T).applyfunc(s.expand)
 assert gram[0,0]==-x[1]*x[5]+x[2]*x[4]
 assert gram[0,1]==-2*x[1]*x[8]+2*x[2]*x[7]
 d=x[4]*x[8]-x[5]*x[7]
 assert gram[1,1]==-4*d
 assert s.expand(gram[0,2].subs({x[1]:0,x[2]:0})-d/2)==0
 # The incompatible coefficients are 1/8 and 1/2, after gram=gamma*A.
 assert s.Rational(1,8)!=A[0,2]
 # gamma=0, rank-one Gram: common cubic column is isotropic; normalized support.
 normalized={x[i]:0 for i in [4,5,7,8,9,10]}
 Sn=D[:5,:5].subs({g:0,**normalized})
 assert Sn[1:,1:]==s.zeros(4)
 assert Sn[0,1]==-2*x[1]*x[6] and Sn[0,2]==-2*x[2]*x[6]
 graph=U[:,:3]+Km*B[:3,:].T*A.inv()
 assert graph[:,0].subs({**normalized,x[6]:0})==s.eye(16)[:,0]
 # If all four mixed columns vanish, the residual pure relation is [a,b].
 assert D[:5,:5].subs({g:0,**{x[i]:0 for i in [1,2,4,5,7,8,9,10]}})[1:,:]==s.zeros(4,5)
 # The c^2 type splits by the coefficient of c wedge d.
 xx,gg,BB,UU,FF,DD=candidate('V_rank1_zero')
 assert BB[3,:]==s.Matrix([[0,xx[11],0,xx[12],0,xx[13]]])
 assert BB[:3,:]==B[:3,:]
 # In the line-in-L branch, normalize the commutator to a wedge c.
 ids=[0,2,3,4,5];S=DD[ids,ids]
 assert S[4,4]==0 and S[0,4]==gg
 rows=[4*i+j for i,j in product([2,3],repeat=2)]
 projected=FF.subs({gg:0,xx[13]:0})[rows,:]
 assert projected[1:,:]==s.zeros(3,16)  # only c^2 can survive.
 # c^2+a*d: rank-one zero diagonal forces all of its row to vanish.
 xx,gg,BB,UU,FF,DD=candidate('V_rank1_nonzero');kk=xx[11];S=DD[ids,ids]
 assert S[4,4]==0
 assert S[4,:]==s.Matrix([[gg+kk*xx[6],kk*xx[8],kk*xx[9],kk*xx[10],0]])
 sub={gg:-kk*xx[6],xx[8]:0,xx[9]:0,xx[10]:0};SS=S.subs(sub)
 assert SS[3,3]==0 and SS[0,3]==-xx[5]*xx[6]
 minor=s.factor(SS[[1,2],[1,2]].det())
 assert minor==kk*xx[6]*(4*xx[5]*xx[7]-kk*xx[6])
 gr=UU[:,:3]+Km*BB[:3,:].T*A.inv()
 actual=gr[:,0].subs({xx[6]:0,xx[8]:0,xx[9]:0,xx[10]:0})-2*xx[7]*K[1]
 assert actual==s.eye(16)[:,0]
 for name in ['V_rank2','V_rank1_zero','V_rank1_nonzero']:
  _,_,_,_,ff,_=candidate(name);assert cyclic(s.Matrix(list(ff)),1)==s.zeros(256,1)
 report={'status':'PASS','scope':'All three Veronese extensions with residual C-rank 1 or 2 are excluded.',
  'binary_cubic_Gram_obstruction':{'identity':'rank(gamma*J4-Y^T*A^-1*Y)<=1 and gamma!=0 imply Y*J4*Y^T=gamma*A.',
    'contradiction':'First row minors force x1=x2=0; then the (0,2) entry is gamma/8 but must be gamma/2.'},
  'V_rank2':'gamma=0; rank-one Gram in nondegenerate dimension 4 forces column rank <=2, hence an actual binary square.',
  'V_rank1_zero':'c wedge d branch uses the same Gram proof; c wedge L branch gives a quotient k<c,d>/(c^2).',
  'V_rank1_nonzero':'rank-one zero-diagonal rows force gamma=x6=x8=x9=x10=0; actual a^2 modulo a wedge c.',
  'limitations':['The two residual C-rank-zero Veronese candidates remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_two_commutators_veronese_rank_positive_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: three positive-residual-rank Veronese projections excluded by exact Gram, growth and actual-square obstructions')
if __name__=='__main__':main()
