"""Complete zero-commutator CY double-cover stratum.

Geometric coverage and the full stabilizer argument are written in the proof.
All candidate equations, transformations and finite Koszul/Frobenius checks
below use exact arithmetic, with localization only at h != 0.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K as WEDGES,product_basis,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_cy_rankthree_secant_jordan_regular import UnitLinear

def setup():
 a,b,c,d=Y;qs=[a*a,a*b,b*b,c*c,c*d,d*d];U=s.Matrix.hstack(*map(tensor_quad,qs));Km=s.Matrix.hstack(*WEDGES);A=s.zeros(6)
 for i,j in [(0,2),(3,5)]:A[i,j]=A[j,i]=s.Rational(1,2)
 A[1,1]=A[4,4]=-1
 Cb=product_basis();Cm=s.Matrix.hstack(*[cyclic(Cb[:,j],1) for j in range(21)]);sol,free=Cm.gauss_jordan_solve(-cyclic(s.Matrix(list(U*A*U.T)),1));sol=sol.subs(dict.fromkeys(free,0));C=s.zeros(6)
 for v,(i,j) in zip(sol,combinations_with_replacement(range(6),2)):C[i,j]=C[j,i]=v
 J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1;C-=C[0,5]*J
 assert C==s.diag(s.Rational(1,4),0,0,0,0,s.Rational(1,4))
 mix=s.Matrix.hstack(*[s.kronecker_product(U[:,i],kk)+s.kronecker_product(kk,U[:,i]) for i in range(6) for kk in WEDGES]);lin=s.Matrix.hstack(*[cyclic(mix[:,j],1) for j in range(36)]);ker=s.Matrix.hstack(*lin.nullspace());assert ker.cols==22
 x=s.symbols('x:22');g=s.symbols('g');B=s.Matrix(6,6,ker*s.Matrix(x));D=(C+g*J-B.T*A.inv()*B).applyfunc(s.expand)
 return x,g,U,Km,A,B,C,J,D,ker

def regularity(R,h,kind):
 field=s.QQ_I.frac_field(h);linear=UnitLinear(field,[h]);mat=DomainMatrix.from_Matrix(R.T).convert_to(field);E,_,orth=linear.quotient(mat);EE=E.to_dod()
 relations=[[(i//4,i%4,EE.get(i,{}).get(j,field.zero)) for i in range(16) if EE.get(i,{}).get(j,field.zero)] for j in range(E.shape[1])]
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};history={1:{i:{i:field.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  mult=history[n-1];data={}
  for pre in range(dims[n-2]):
   for j,rel in enumerate(relations):
    row={}
    for i,k,c in rel:
     for jj,val in mult.get(4*pre+i,{}).items():
      key=4*jj+k;row[key]=row.get(key,field.zero)+c*val
    row={j:val for j,val in row.items() if val}
    if row:data[len(relations)*pre+j]=row
  matrix=DomainMatrix(data,(len(relations)*dims[n-2],4*dims[n-1]),field);CC,free,report=linear.quotient(matrix);history[n]=CC.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(report)
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:field.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,val in history[n].get(4*j+i,{}).items():new[kk]=new.get(kk,field.zero)+c*val
   out={j:val for j,val in new.items() if val}
  return out
 pairings=[]
 for n in [1,2,3]:
  pair=s.Matrix([[field.to_sympy(evaluate(x+y).get(0,field.zero)) for y in bases[4-n]] for x in bases[n]]);det=s.factor(pair.det());assert linear.isunit(field.from_sympy(det));pairings.append({'degrees':[n,4-n],'matrix':str(pair),'determinant':str(det)})
 if kind=='I':edges={1:(0,8,0),8:(0,1,3),3:(1,5,1),5:(1,3,2),7:(3,7,2),15:(7,15,3)}
 else:edges={1:(0,4,0),4:(0,1,2),3:(1,9,1),9:(1,3,3),7:(3,7,2),15:(7,15,3)}
 family=[0,*edges];ideals={};checks={};ideal_reports={}
 for mask in family:
  ideals[mask]=[0];checks[mask]={};ideal_reports[mask]=[]
  for n in range(1,5):
   rows=[evaluate((i,)+w) for i in range(4) if mask>>i&1 for w in bases[n-1]];mat=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),field);CC,free,report=linear.quotient(mat);ideals[mask].append(report['rank']);checks[mask][n]=CC;ideal_reports[mask].append(report)
  ideals[mask].append(0)
 for I,(J,KK,x) in edges.items():
  assert J in family and KK in family and I==J|(1<<x) and not J>>x&1
  assert all(ideals[KK][n]==dims[n]-ideals[I][n+1]+ideals[J][n+1] for n in range(5))
  assert all((DomainMatrix({0:evaluate((x,y))},(1,dims[2]),field)*checks[J][2]).is_zero_matrix for y in range(4) if KK>>y&1)
 return {'kind':kind,'localization':'QQ(i)[h,h^-1]','orthogonal_relations':orth,'dimensions':dims,'bases':{str(n):[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'quotient_checks':reports,'Frobenius_pairings':pairings,'ideal_Hilbert_vectors':ideals,'ideal_checks':ideal_reports,'colon_edges':{str(I):{'J':J,'K':KK,'x':'abcd'[x]} for I,(J,KK,x) in edges.items()}}

def main():
 x,g,U,Km,A,B,C,J,D,ker=setup();a,b,c,d=Y;h=s.symbols('h',nonzero=True);base={x[0]:0,x[6]:0,x[13]:0,x[21]:0,x[3]:s.I/2,x[16]:s.I/2,g:0}
 assert D[0,5]==g and s.expand(D[0,0]-(x[3]**2-4*x[0]*x[6]+s.Rational(1,4)))==0
 assert s.expand(D[5,5]-(x[16]**2-4*x[13]*x[21]+s.Rational(1,4)))==0
 # In this normalized internal binary-quadratic chart all external equations
 # are linear and force exactly these eight coefficients to vanish.
 DD=D.subs(base);forced=[x[i] for i in [4,5,7,8,14,15,17,19]];cross=list(DD[0,1:5])+list(DD[5,1:5]);L,rhs=s.linear_eq_to_matrix(cross,forced);assert L.rank()==8 and rhs==s.zeros(8,1)
 base.update(dict.fromkeys(forced,0));DD=D.subs(base).applyfunc(s.expand)
 equations=[x[1]*x[9],x[2]*x[10],x[11]*x[18],x[12]*x[20],x[1]*x[10]+x[11]*x[20],x[12]*x[18]+x[2]*x[9]]
 actual=[DD[i,j] for i,j in combinations_with_replacement(range(6),2) if DD[i,j]];assert set(actual)==set(-2*e for e in equations)
 Rfull=U+Km*B.T*A.inv();normal={};values={};reg=[]
 for kind,ids in [('I',[1,10,11,20]),('II',[2,9,12,18])]:
  vv=dict.fromkeys(x,0);vv.update({x[3]:s.I/2,x[16]:s.I/2,g:0});vv.update(dict(zip([x[i] for i in ids],[1,h,1,-h])));values[kind]=vv;assert D.subs(vv)==s.zeros(6)
  R=Rfull.subs(vv);normal[kind]=R;E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J)).subs(vv)*E.T
  assert (F-R*A*R.T).applyfunc(s.expand)==s.zeros(16);assert cyclic(s.Matrix(list(F)),1)==s.zeros(256,1);assert A.det()!=0
  reg.append(regularity(R,h,kind))
 # Diagonal and block-exchange actions on the entire four-coefficient charts.
 r,ss,t,u=s.symbols('r s t u',nonzero=True);diag=s.diag(r,ss,t,u);scales=s.diag(r*r,r*ss,ss*ss,t*t,t*u,u*u)
 p,q,rr,zz=s.symbols('p q rr zz');generic={};maps={}
 for kind,ids in [('I',[1,10,11,20]),('II',[2,9,12,18])]:
  vv=dict.fromkeys(x,0);vv.update({x[3]:s.I/2,x[16]:s.I/2,g:0});vv.update(dict(zip([x[i] for i in ids],[p,q,rr,zz])));R=Rfull.subs(vv);generic[kind]=R
  vals=([p*r*t/ss**2,q*ss*u/r**2,rr*r*t/u**2,zz*ss*u/t**2] if kind=='I' else [p*r*u/ss**2,q*ss*t/r**2,rr*ss*t/u**2,zz*r*u/t**2]);maps[kind]=vals
  target=R.subs(dict(zip([p,q,rr,zz],vals)),simultaneous=True);assert (s.kronecker_product(diag,diag)*R-target*scales).applyfunc(s.cancel)==s.zeros(16,6)
 W=s.zeros(4)
 for i,j in [(0,2),(1,3),(2,0),(3,1)]:W[i,j]=1
 left=(U.T*U).inv()*U.T
 def defect(R,P,target):
  transformed=s.kronecker_product(P,P)*R;return (transformed-target*(left*transformed)).applyfunc(s.cancel)
 # In both charts the exchange sends (p,q,rr,zz) to (-rr,-zz,-p,-q).
 for kind in ['I','II']:
  target=generic[kind].subs({p:-rr,q:-zz,rr:-p,zz:-q},simultaneous=True)
  assert defect(generic[kind],W,target)==s.zeros(16,6)
 # Universal normalizations in two auxiliary root coordinates R,U.
 Rr,Ur=s.symbols('R U',nonzero=True)
 vals=maps['I'];sub={r:Rr,ss:1,t:1/(p*Rr),u:Ur,rr:p*Ur**2,zz:-q/Ur**2}
 for value,expected in zip(vals,[1,p*q,1,-p*q]):
  num=s.cancel(value.subs(sub,simultaneous=True)-expected).as_numer_denom()[0];assert s.rem(num,Rr**2-Ur/p,Rr)==0
 vals=maps['II'];sub={r:Rr,ss:1,u:1/(p*Rr),t:1/(p*p*Rr**2*rr),zz:-p*q/rr}
 for value,expected in zip(vals,[1,p*q,1,-p*q]):
  num=s.cancel(value.subs(sub,simultaneous=True)-expected).as_numer_denom()[0];assert s.rem(num,Rr**4-1/(p**3*rr),Rr)==0
 # h and -h are isomorphic, with explicit invertible matrices.
 flips={'I':s.diag(1,1,1,-1),'II':s.diag(1,1,-1,-1)*W}
 for kind,P in flips.items():assert defect(normal[kind],P,normal[kind].subs(h,-h))==s.zeros(16,6) and P.det()!=0
 rho=s.symbols('rho',nonzero=True);autos={
  'I':[(s.diag(rho,1,1/rho,rho**2),rho**4-1),(s.diag(rho,1,-1/rho,rho**2)*W,rho**4-1)],
  'II':[(s.diag(rho,1,rho**2,1/rho),rho**4-1),(s.diag(rho,1,rho**2,-1/rho)*W,rho**4+1)]}
 for kind,charts in autos.items():
  for P,pol in charts:
   for v in defect(normal[kind],P,normal[kind]):assert s.rem(s.cancel(v).as_numer_denom()[0],pol,rho)==0
   assert P.det()!=0
 # Finite commutative product checks for the geometric double-cover reduction.
 qs=[a*a,a*b,b*b,c*c,c*d,d*d];mons=[s.prod(Y[i] for i in inds) for inds in combinations_with_replacement(range(4),4)];products=s.Matrix([[s.Poly(qs[i]*qs[j],*Y).coeff_monomial(m) for i,j in combinations_with_replacement(range(6),2)] for m in mons]);assert products.rank()==19
 seven=[a*a,b*b,b*c,b*d,c*c,c*d,d*d];prod7=s.Matrix([[s.Poly(seven[i]*seven[j],*Y).coeff_monomial(m) for i,j in combinations_with_replacement(range(7),2)] for m in mons]);pairs=list(combinations_with_replacement(range(7),2))
 assert all(v[k]==0 for v in prod7.nullspace() for k,(i,j) in enumerate(pairs) if i==0 or j==0)
 report={'status':'PASS','scope':'Complete zero-commutator CY stratum whose quadratic map has generic degree2: two regular families I(h), II(h), h!=0; h is identified exactly with -h within each family; families are disjoint.',
 'geometric_coverage':'Proof: saturation of the Bezout bound implies base-free finite degree2 map; its linear involution forces the two binary-Veronese direct summands.',
 'full_mixed_dimension':22,'full_mixed_matrix':str(B),'normalized_residual_equations':list(map(str,equations)),
 'normal_relations':{kind:str(R) for kind,R in normal.items()},'regularity':reg,
 'diagonal_actions':{kind:list(map(str,v)) for kind,v in maps.items()},'block_exchange':'(p,q,rr,zz) -> (-rr,-zz,-p,-q)',
 'isomorphism':'Same family and hprime^2=h^2; necessity follows from the complete block stabilizer and intrinsic quantum-plane relation in each block.',
 'sign_isomorphisms':{kind:str(P) for kind,P in flips.items()},'automorphisms':{kind:[{'matrix_up_to_common_nonzero_scalar':str(P),'condition':str(pol)+'=0'} for P,pol in charts] for kind,charts in autos.items()},
 'limitations':['Only the double-cover stratum is completed; degree1 projections and all other outstanding global strata remain.','Independent audit and full novelty search remain incomplete.']}
 (Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_double_cover_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all22 mixed coefficients, exhaustive square-free charts, two universal Frobenius/Koszul filtrations, full transformations, sign isomorphisms and automorphisms',flush=True)
if __name__=='__main__':main()
