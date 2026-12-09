"""Complete decomposable gamma=1/8 diagonal stratum via two projective-line ideal families."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_double_split_diagonal_nonisotropic import x,g,ss,tt,kk,Q,R,F
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
from verify_x_full22 import exact_hilbert_from_coefficients
zz=s.symbols('zz');t=s.Rational(1,4)-ss;k=ss*t;q=s.Rational(1,4)+k*zz

def normal():
 return {**{xx:0 for xx in x},g:s.Rational(1,8),x[9]:ss,x[10]:1,x[13]:k,x[14]:t,x[0]:1/ss+zz,x[1]:q,x[2]:k*q,x[3]:zz,x[4]:zz,x[5]:ss+k*zz,x[6]:k*q,x[7]:k*zz,x[8]:k*(ss+k*zz)}
RR=R.subs(normal()).applyfunc(s.cancel)

def verify_regular():
 K=s.QQ.frac_field(ss,zz);linear=BezoutLinear(K,[ss,4*ss-1,zz,4*ss**2*zz-ss*zz-1]);mat=DomainMatrix.from_Matrix(RR.T).convert_to(K)
 E,_,rep=linear.quotient(mat);relations=[]
 EE=E.to_dod()
 for ell in range(E.shape[1]):relations.append([(i//4,i%4,EE.get(i,{}).get(ell,K.zero)) for i in range(16) if EE.get(i,{}).get(ell,K.zero)])
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};history={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  mult=history[n-1];data={}
  for pre in range(dims[n-2]):
   for ell,rel in enumerate(relations):
    row={}
    for i,j,c in rel:
     for out_index,v in mult.get(4*pre+i,{}).items():
      key=4*out_index+j;row[key]=row.get(key,K.zero)+c*v
    row={j:v for j,v in row.items() if v}
    if row:data[len(relations)*pre+ell]=row
  matrix=DomainMatrix(data,(len(relations)*dims[n-2],4*dims[n-1]),K)
  C,free,report=linear.quotient(matrix);history[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(report)

 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,v in history[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in range(1,4):
  pair=s.Matrix([[K.to_sympy(evaluate(x+y).get(0,K.zero)) for y in bases[4-n]] for x in bases[n]])
  det=s.factor(pair.det());assert linear.isunit(K.from_sympy(det))
  pairings.append({'degrees':[n,4-n],'matrix':[[str(x) for x in row] for row in pair.tolist()],'determinant':str(det)})
 # The zero ideal, four axes, four two-planes, and the augmentation ideal.
 family=[0,1,2,4,8,3,6,12,9,15];ideals={};checks={};ideal_reports={}
 for mask in family:
  ideals[mask]=[0];checks[mask]={};ideal_reports[mask]=[]
  for n in range(1,5):
   rows=[evaluate((i,)+w) for i in range(4) if mask>>i&1 for w in bases[n-1]]
   mat=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),K)
   C,free,report=linear.quotient(mat);ideals[mask].append(report['rank']);checks[mask][n]=C;ideal_reports[mask].append(report)
  ideals[mask].append(0)


 edges={1:(0,1,0),2:(0,2,1),4:(0,4,2),8:(0,8,3),3:(2,9,0),6:(4,3,1),12:(8,6,2),9:(1,12,3)}
 for I,(J,KK,xx) in edges.items():
  assert I==J|(1<<xx) and not J>>xx&1 and I.bit_count()==J.bit_count()+1
  for y in range(4):
   if KK>>y&1:
    row=DomainMatrix({0:evaluate((xx,y))},(1,dims[2]),K);assert (row*checks[J][2]).is_zero_matrix
  assert all(ideals[KK][n]==dims[n]-ideals[I][n+1]+ideals[J][n+1] for n in range(5))
 # The one-dimensional missing relation for ab and cd has an invertible opposite 2x2 block.
 Mab=s.zeros(4);Mab[2:4,0:2]=s.Matrix([[zz,zz],[q,k*zz]])
 Mcd=s.zeros(4);Mcd[0:2,2:4]=s.Matrix([[q,k*q],[k*zz,k*q]])
 block_reports=[]
 for mask,M,rows,cols,expected in [(3,Mab,[2,3],[0,1],-zz/4),(12,Mcd,[0,1],[2,3],k*q/4)]:
  assert (E.transpose()*DomainMatrix.from_Matrix(s.Matrix(list(M))).convert_to(K)).is_zero_matrix, (mask, (E.transpose()*DomainMatrix.from_Matrix(s.Matrix(list(M))).convert_to(K)).to_Matrix())
  assert all(M[i,j]==0 for i in range(4) if mask>>i&1 for j in range(4))
  det=s.factor(M[rows,cols].det());assert s.cancel(det-expected)==0 and linear.isunit(K.from_sympy(det))
  assert ideals[mask]==[0,2,5,4,1,0]
  block_reports.append({'base_pair_mask':mask,'missing_relation':str(M),'opposite_block_determinant':str(det)})
 # The four extra lines in (EB7) already give a closed cycle of colons.
 a,b,c,d=s.eye(4).columnspace()
 for vector,form,row in [
     (c,Mab,zz*(a+b)),
     (a-b,Mcd,c/4),
     (d,Mab,q*a+k*zz*b),
     (k*zz*a-q*b,Mcd,-k*q*d/4),
 ]:
  assert (form.T*vector-row).applyfunc(s.cancel)==s.zeros(4,1)
 # Every hyperplane containing ab or cd has the same Hilbert vector, by those invertible blocks.
 hp=[0,3,6,4,1,0]
 for mask in [3,12]:assert all(hp[n]==dims[n]-hp[n+1]+ideals[mask][n+1] for n in range(5))
 assert all(ideals[15][n]==dims[n]-ideals[15][n+1]+hp[n+1] for n in range(5))
 return {'localization_units':list(map(str,linear.allowed)),'dimensions':dims,'orthogonal_relations':rep,'degree_quotients':reports,
 'Frobenius_pairings':pairings,'coordinate_ideal_Hilbert_vectors':ideals,'coordinate_ideal_pivots':ideal_reports,'coordinate_colon_edges':edges,
 'projective_line_ideal_families':block_reports,'all_hyperplane_ideal_Hilbert_vector':hp,
 'uniform_colon_argument':'An invertible opposite block sends each nonzero complement line to a nonzero functional on the other pair. Its kernel is a hyperplane containing the opposite base pair. Inclusion and the recorded all-degree dimensions prove equality.',
 'unit_row_combinations':linear.combination_log}

def main():
 root=Path(__file__).resolve().parents[1]
 assert Q.subs({g:s.Rational(1,8),tt:t,kk:k}).subs(normal()).applyfunc(s.cancel)==s.zeros(6)
 regular=verify_regular()
 boundaries=[]
 for ep,n,expected in [(0,4,37),(1,5,57),(2,4,37)]:
  if ep<2:
   sub={**{xx:0 for xx in x},g:s.Rational(1,8),x[9]:ss,x[10]:1,x[13]:k,x[14]:t,x[0]:1/ss,x[4]:ep,x[5]:ss,x[8]:k*ss}
   rp=R.subs(sub).applyfunc(s.cancel)
  else:rp=RR.subs(zz,0)
  K=s.QQ.frac_field(ss);rels=[[(i//4,i%4,K.from_sympy(rp[i,j])) for i in range(16) if rp[i,j]] for j in range(6)]
  dims,steps=exact_hilbert_from_coefficients(rels,K,n);assert dims[-1]==expected
  boundaries.append({'kind':['B=C=D=E=0','B=C=D=0,E=1','main family z=0'][ep],'dimensions':dims,'quotient_steps':steps,
  'uniform_conclusion':'The full polynomial degree-n relation matrix over the irreducible s-line has generic rank 4^n-dim(A_n). Every specialization with s*(1/4-s)!=0 has at least the displayed final dimension.'})
 # The only nontrivial same-positive-sum component is block exchange followed by a diagonal normalization.
 FF=F.subs(normal());S=s.zeros(4)
 for j in range(4):S[j,(j+2)%4]=1
 G=s.diag(1,-1,1,-1)*S;N=s.diag(-k,1,1,-k)*G;Z=s.kronecker_product(N,N)
 target=FF.subs({ss:t,zz:-zz-1/(4*k)},simultaneous=True)
 assert (Z*FF*Z.T-k*k*target).applyfunc(s.cancel)==s.zeros(16)
 assert (N*N+k*s.eye(4)).applyfunc(s.cancel)==s.zeros(4)
 assert s.cancel(t.subs(ss,t)-ss)==0
 assert s.cancel((-zz-1/(4*k)).subs({ss:t,zz:-zz-1/(4*k)},simultaneous=True)-zz)==0
 # A common scalar is the connected stabilizer, and the fixed point is exactly (s,z)=(1/8,-8).
 assert t.subs(ss,s.Rational(1,8))==s.Rational(1,8)
 assert s.cancel((-zz-1/(4*k)-zz).subs({ss:s.Rational(1,8),zz:-8}))==0
 report={'status':'PASS','scope':'All decomposable S4_22 diagonal support at gamma=1/8, both signs of s+t.',
 'normal_form':{str(a):str(v) for a,v in normal().items()},'regularity_iff':'s*(1/4-s)*z*(1/4+s*(1/4-s)*z)!=0',
 'regularity_certificate':regular,'all_excluded_boundaries':boundaries,
 'isomorphism_iff':'(s,z) equals (s_prime,z_prime), or (s_prime,z_prime)=(1/4-s,-z-1/(4*s*(1/4-s))).',
 'nontrivial_generator_matrix':str(N),'normalization':str(k*k),'square_of_generator':str(-k)+'*I',
 'full_automorphisms':'Gm, except at (s,z)=(1/8,-8), where it is Gm x C2.',
 'limitations':['Nondecomposable gamma1/8 points and crossed supports of sizes three and four remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_eighth_decomposable_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete gamma1/8 decomposable diagonal support; two-parameter regular family, two P1 ideal filtrations, all boundary exclusions and full orbits',flush=True)
if __name__=='__main__':main()
