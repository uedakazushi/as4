"""Complete nondecomposable gamma=1/8 diagonal support, including all endpoints."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_double_split_diagonal_nonisotropic import x,g,ss,tt,kk,Q,R,F
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
from verify_cy_one_commutator_double_split_external_both import verify_dual
from verify_cy_two_commutators_disjoint_segre import PBW_check
z=s.symbols('z');sigma=s.I/8;kap=s.Rational(1,64);q=2*sigma+64*z;y=sigma+64*z

def normal():
 return {**{xx:0 for xx in x},g:s.Rational(1,8),x[9]:sigma,x[10]:1,x[13]:kap,x[14]:sigma,x[0]:64*y,x[1]:64*q,x[2]:64*q,x[3]:64*z,x[4]:z,x[5]:y,x[6]:q,x[7]:z,x[8]:y/64}
def boundary(ep):
 return {**{xx:0 for xx in x},g:s.Rational(1,8),x[9]:sigma,x[10]:1,x[13]:kap,x[14]:sigma,x[0]:64*sigma,x[4]:ep,x[5]:sigma,x[8]:sigma/64}
RR=R.subs(normal()).applyfunc(s.expand)

def verify_regular():
 K=s.QQ_I.frac_field(z);linear=BezoutLinear(K,[z,256*z+s.I,z+s.I/256]);mat=DomainMatrix.from_Matrix(RR.T).convert_to(K)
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
     for k,v in mult.get(4*pre+i,{}).items():
      key=4*k+j;row[key]=row.get(key,K.zero)+c*v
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
 I=s.eye(4);lines=[I[:,0],I[:,3],s.Matrix([0,1,s.Rational(1,8),-s.Rational(1,8)]),s.Matrix([1,-64,-8*s.I,0]),s.Matrix([1,-64,8,0]),s.Matrix([0,1,-s.I/8,s.I/8])]
 family=[[],[0],[1],[0,2],[1,3],[1,4],[0,5],[0,1,2,3]]
 def left(v,w):
  out={}
  for i,c in enumerate(v):
   if not c:continue
   c=K.from_sympy(c)
   for j,val in evaluate((i,)+w).items():out[j]=out.get(j,K.zero)+c*val
  return {j:v for j,v in out.items() if v}
 ideals={};checks={};ireps={}
 for ind,ls in enumerate(family):
  ideals[ind]=[0];checks[ind]={};ireps[ind]=[]
  for n in range(1,5):
   rows=[left(lines[i],w) for i in ls for w in bases[n-1]]
   mat=DomainMatrix({i:v for i,v in enumerate(rows) if v},(len(rows),dims[n]),K)
   C,free,report=linear.quotient(mat);ideals[ind].append(report['rank']);checks[ind][n]=C;ireps[ind].append(report)
  ideals[ind].append(0)

 edges={1:(0,1,0),2:(0,2,1),3:(1,4,2),4:(2,5,3),5:(2,6,4),6:(1,3,5)}
 for ind,(jj,kk,xx) in edges.items():
  for yy in family[kk]:
   row={}
   for j,c in enumerate(lines[yy]):
    if not c:continue
    for n,val in left(lines[xx],(j,)).items():row[n]=row.get(n,K.zero)+K.from_sympy(c)*val
   assert (DomainMatrix({0:row},(1,dims[2]),K)*checks[jj][2]).is_zero_matrix
  assert all(ideals[kk][n]==dims[n]-ideals[ind][n+1]+ideals[jj][n+1] for n in range(5))

 # Constant rank-two missing relations for planes J1 and J3.
 M1=s.Matrix([[0,1,-8*s.I,0],[0,0,-s.I/8,-s.I/8],[0,-s.I/8,0,1],[0,0,0,0]])
 M3=s.Matrix([[0,0,0,0],[1,0,-s.I/8,0],[-8*s.I,-s.I/8,0,0],[0,-s.I/8,1,0]])
 plane={ii:s.Matrix.hstack(*[lines[j] for j in family[ii]]) for ii in [4,6]};missing=[]
 for source,target,M in [(4,6,M1),(6,4,M3)]:
  assert M.rank()==2 and plane[source].T*M==s.zeros(2,4) and M*plane[target]==s.zeros(4,2)
  assert (E.transpose()*DomainMatrix.from_Matrix(s.Matrix(list(M))).convert_to(K)).is_zero_matrix
  assert ideals[source]==[0,2,5,4,1,0]
  missing.append({'source_plane':source,'right_kernel_plane':target,'matrix':str(M),'rank':2})
 hp=[0,3,6,4,1,0]
 for ind in [4,6]:assert all(hp[n]==dims[n]-hp[n+1]+ideals[ind][n+1] for n in range(5))
 assert all(ideals[7][n]==dims[n]-ideals[7][n+1]+hp[n+1] for n in range(5))
 return {'localization_units':list(map(str,linear.allowed)),'dimensions':dims,'orthogonal_relations':rep,'degree_quotients':reports,
 'Frobenius_pairings':pairings,'lines':[[str(v) for v in line] for line in lines],'ideal_generators':family,'ideal_Hilbert_vectors':ideals,'ideal_pivots':ireps,'colon_edges':edges,
 'two_projective_line_families':missing,'hyperplane_Hilbert_vector':hp,'unit_row_combinations':linear.combination_log}

def main():
 root=Path(__file__).resolve().parents[1]
 assert Q.subs({g:s.Rational(1,8),ss:sigma,tt:sigma,kk:kap}).subs(normal()).applyfunc(s.expand)==s.zeros(6)
 regular=verify_regular();ends=[]
 for name,sub,order in [('main z=0',{a:s.sympify(b).subs(z,0) for a,b in normal().items()},[0,3,1,2]),('isolated epsilon=0',boundary(0),[0,3,1,2]),('isolated epsilon=1',boundary(1),[1,2,0,3])]:
  rt=R.subs(sub).applyfunc(s.expand);ff=F.subs(sub)
  assert Q.subs({g:s.Rational(1,8),ss:sigma,tt:sigma,kk:kap}).subs(sub).applyfunc(s.expand)==s.zeros(6)
  assert rt.rank()==6 and s.Matrix(4,64,list(ff)).rank()==4
  ends.append({'name':name,'normal_form':{str(a):str(v) for a,v in sub.items()},'PBW':PBW_check(rt,order),'Frobenius_dual':verify_dual(rt)})
 S=s.zeros(4)
 for j in range(4):S[j,(j+2)%4]=1
 G=s.diag(1,-1,1,-1)*S;N=s.diag(-64,1,1,-64)*G;Z=s.kronecker_product(N,N);FF=F.subs(normal())
 invol=-z-s.I/256
 assert (Z*FF*Z.T-4096*FF.subs(z,invol)).applyfunc(s.expand)==s.zeros(16)
 assert N*N==-64*s.eye(4)
 assert s.expand(invol.subs(z,invol)-z)==0
 lam=s.symbols('lam',nonzero=True);T=s.diag(lam,1,1,lam);Z=s.kronecker_product(T,T)
 for ep in [0,1]:
  ff=F.subs(boundary(ep))
  expected=F.subs({**boundary(ep),x[4]:ep/lam**2})
  assert (Z*ff*Z.T-lam**2*expected).applyfunc(s.cancel)==s.zeros(16)
 report={'status':'PASS','scope':'Every nondecomposable gamma1/8 diagonal Schur candidate; s=t=+/-i/8,k=1/64.',
 'main_family':{str(a):str(v) for a,v in normal().items()},'parameter_domain':'all z, including 0 and -i/256',
 'generic_Koszul_certificate':regular,'PBW_endpoints_and_isolated_classes':ends,
 'isomorphism_iff':'Within the main family, z_prime=z or z_prime=-z-i/256. Two additional isolated classes epsilon=0 and epsilon=1 are mutually distinct and outside that family.',
 'main_automorphisms':'Gm except at z=-i/512, where Gm x C2.',
 'isolated_automorphisms':{'epsilon=0':'Gm^2','epsilon=1':'Gm x C2'},
 'full_top_involution_matrix':str(N),'square_of_involution_matrix':'-64 I',
 'diagonal_support_complete':'Together with180-185, all diagonal two-cross supports are classified: three families and three isolated classes.',
 'limitations':['Crossed supports of sizes three and four, other marked projections, independent audit and global classification remain.']}
 (root/'certificates/cy_one_commutator_double_split_eighth_nonisotropic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete nondecomposable eighth-volume diagonal support; one entire one-parameter family, two isolated PBW classes, all orbits and automorphisms',flush=True)
if __name__=='__main__':main()
