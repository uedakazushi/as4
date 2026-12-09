"""Complete exceptional imaginary boundary at four simple base points.
All h !=0, both signs; independent audit pending; novelty unsearched.
"""
from pathlib import Path
from itertools import permutations
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert

def custom_filtration(R,K,allowed,edges):
 # Every entry is rational; the unused variable permits UnitLinear's common
 # fraction-field interface. No nonconstant pivot is permitted.
 linear=UnitLinear(K,allowed);E,_,orth=linear.quotient(DomainMatrix.from_Matrix(R.T).convert_to(K));ee=E.to_dod();rels=[[(i//4,i%4,ee.get(i,{}).get(j,K.zero)) for i in range(16) if ee.get(i,{}).get(j,K.zero)] for j in range(10)]
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};hist={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  data={}
  for pre in range(dims[n-2]):
   for j,rel in enumerate(rels):
    row={}
    for i,k,c in rel:
     for jj,val in hist[n-1].get(4*pre+i,{}).items():row[4*jj+k]=row.get(4*jj+k,K.zero)+c*val
    row={j:v for j,v in row.items() if v}
    if row:data[10*pre+j]=row
  M=DomainMatrix(data,(10*dims[n-2],4*dims[n-1]),K);C,free,rep=linear.quotient(M);hist[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(rep)
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,v in hist[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in [1,2,3]:
  M=s.Matrix([[K.to_sympy(evaluate(a+b).get(0,K.zero)) for b in bases[4-n]] for a in bases[n]]);det=M.det();assert det!=0;pairings.append({'degrees':[n,4-n],'matrix':str(M),'determinant':str(det)})
 ideals={};checks={};ireports={}
 for mask in [0,*edges]:
  ideals[mask]=[0];checks[mask]={};ireports[mask]=[]
  for n in range(1,5):
   rows=[evaluate((i,)+w) for i in range(4) if mask>>i&1 for w in bases[n-1]];M=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),K);C,free,rep=linear.quotient(M);checks[mask][n]=C;ideals[mask].append(rep['rank']);ireports[mask].append(rep)
  ideals[mask].append(0)
 for I,(J,KK,x) in edges.items():
  for y in range(4):
   if KK>>y&1:assert (DomainMatrix({0:evaluate((x,y))},(1,dims[2]),K)*checks[J][2]).is_zero_matrix
  for n in range(5):assert ideals[KK][n]==dims[n]-ideals[I][n+1]+ideals[J][n+1]
 return {'ring':'QQ; all pivots nonzero rational constants','dimensions':dims,'bases':{str(n):[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'orthogonal_relations':orth,'quotient_reports':reports,'Frobenius_pairings':pairings,'ideal_Hilbert_vectors':ideals,'ideal_reports':ireports,'colon_edges':edges}

def main():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();h=s.symbols('h');initial={lam:s.I,x[0]:1,x[1]:1,x[2]:1,x[5]:1,x[3]:0,x[4]:0,x[9]:0}
 base,eqs,trace=elimination(D,initial,lam,[x[12],x[15],x[16]]);polys=[s.together(v).as_numer_denom()[0] for v in eqs];vs=[x[12],x[15],x[16],x[17],x[20]];G=s.groebner(polys,*vs,domain=s.QQ_I);target=s.groebner([x[16]+s.I*x[15],32*x[15]**2-s.I,x[17]-s.I*x[12],x[20]+x[12]**2-s.I/32],*vs,domain=s.QQ_I);assert G==target;print('COVERAGE COMPLETE',flush=True)
 normals={};regularity={};bad={};actions={}
 lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
 for eta in [-1,1]:
  vals={**dict.fromkeys(x,0),lam:s.I,g:s.I/8,x[0]:1,x[1]:1,x[2]:1,x[5]:1,x[10]:eta*(1-s.I)/8,x[11]:-eta*(1+s.I)/8,x[12]:h,x[13]:-eta*(1+s.I)*h/4,x[14]:h*h+s.I/32,x[15]:eta*(1+s.I)/8,x[16]:eta*(1-s.I)/8,x[17]:s.I*h,x[18]:eta*(1-s.I)*h/4,x[19]:s.I*(h*h-s.Rational(1,32)),x[20]:-h*h+s.I/32}
  assert all(s.cancel(v.subs(vals,simultaneous=True))==0 for v in D)
  extra={x[12]:h,x[15]:eta*(1+s.I)/8,x[16]:eta*(1-s.I)/8}
  assert all(s.cancel(s.sympify(base.get(k,k)).subs(vals,simultaneous=True)-v)==0 for k,v in vals.items())
  normals[str(eta)]={str(k):str(v) for k,v in vals.items()};RR=R.subs(vals,simultaneous=True).applyfunc(s.cancel);field=s.QQ_I.frac_field(h)
  common={1:(0,1,0),2:(0,2,1),4:(0,4,2),8:(0,8,3),15:(7,15,3)}
  edges={**common,3:(2,9,0),9:(8,5,0),5:(1,6,2),6:(4,3,1),7:(3,7,2)} if eta==1 else {**common,3:(1,6,1),5:(4,9,0),6:(2,5,2),9:(8,3,0),7:(5,7,1)}
  reg=custom_filtration(RR,field,[h],edges);reg['ring']='QQ(i)(h), localized only at h';linear=UnitLinear(field,[h])
  for pair in reg['Frobenius_pairings']:assert linear.isunit(field.from_sympy(s.factor(s.sympify(pair['determinant']))))
  regularity[str(eta)]=reg;print('REGULAR',eta,flush=True)
  R0=RR.subs(h,0);K=GaussianField([s.symbols('unused')]);rels=[[(i//4,i%4,K.from_sympy(R0[i,j])) for i in range(16) if R0[i,j]] for j in range(6)];dims,rep=hilbert(rels,K,5);assert dims==[1,4,10,20,35,58];bad[str(eta)]={'dimensions':dims,'rank_report':rep}
  B0=B.subs(vals,simultaneous=True).applyfunc(s.cancel);perms=[]
  for perm in permutations(range(4)):
   P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;KK=lk*PP*Km;AA=S*A.subs(lam,s.I)*S.T;scale=s.factor(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/scale)
   if lp!=s.I:continue
   BP=(S*B0*KK.T/scale).applyfunc(s.cancel);sol=s.solve(list(B-BP),x,dict=True)[0];beta=sol[x[1]];b0=sol[x[0]];b5=sol[x[5]];res=s.factor(b0*sol[x[2]]-beta*beta)
   if perm!=(0,1,2,3):
    assert b5==0 or (res!=0 and not s.cancel(res/h**2).free_symbols)
    perms.append({'permutation':list(perm),'excluded_by':'x5_zero' if b5==0 else 'nonzero_determinant','determinant_residual':str(res)});continue
   for z in [-1,1]:
    T=s.diag(1,z,z,1);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;actual=(ST*BP*KT.T/s.det(T)).applyfunc(s.cancel);assert (actual-B0.subs(h,z*h)).applyfunc(s.cancel)==s.zeros(6)
   assert s.cancel(sol[x[15]]-eta*(1+s.I)/8)==0
   perms.append({'permutation':list(perm),'parameter_action':'eta fixed, h_prime=+-h; diagonal(1,+-1,+-1,1)'})
  assert len(perms)==4;actions[str(eta)]=perms
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Full normalized boundary lambda=i, x0=x1=x2=x5=1, x3=x4=x9=0, and its full monomial orbit. Other determinant-boundary families remain open.','complete_elimination':trace,'remaining_equations':list(map(str,eqs)),'groebner_basis':list(map(str,G)),'normal_coefficients':normals,'parameter_domain':'eta=+-1, h!=0','regularity':regularity,'excluded_h_zero':bad,'full_isomorphism':'eta_prime=eta and h_prime=+-h','all_parameter_preserving_permutations':actions,'full_automorphism_group':'Gm (scalar matrices only), for every h!=0 and both eta','limitations':['The general-lambda determinant-boundary family remains open.','Other nonzero shared charts, CI(2,3),CI(2,4), independent audit, novelty and global classification incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_imaginary_boundary_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: exceptional imaginary boundary, all h, full isomorphisms and scalar automorphisms')
if __name__=='__main__':main()
