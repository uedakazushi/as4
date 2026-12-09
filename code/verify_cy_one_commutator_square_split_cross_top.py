"""S4_12 crossed top row with nonzero ab component: one regular family."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from verify_cy_one_commutator_square_split_transverse import x,g,A,B,D,U,K,Km,F
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank
ss,pp,theta=s.symbols('ss pp theta')
R0=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*s.Matrix(x[9:15]),U[:,4]+g/x[9]*K[5])
def normal(sign=1):
 return {**{xx:0 for xx in x},x[9]:s.Rational(sign,4),x[10]:1,x[11]:1,x[5]:s.Rational(sign,4),x[4]:theta,x[7]:-theta,x[8]:theta,g:s.Rational(1,8)}
R=R0.subs(normal())

def verify_filtration():
 K=s.QQ.frac_field(theta);linear=UnitLinear(K,[theta]);RR=R
 E,_,rep=linear.quotient(DomainMatrix.from_Matrix(RR.T).convert_to(K));relations=[];EE=E.to_dod()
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
  mat=DomainMatrix(data,(len(relations)*dims[n-2],4*dims[n-1]),K);C,free,report=linear.quotient(mat);history[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(report)
 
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
  pair=s.Matrix([[K.to_sympy(evaluate(x+y).get(0,K.zero)) for y in bases[4-n]] for x in bases[n]]);det=s.factor(pair.det());assert linear.isunit(K.from_sympy(det));pairings.append(det)
 I=s.eye(4);lines=[I[:,0],I[:,1],I[:,2],I[:,3],s.Matrix([0,1,0,-s.Rational(1,4)]),s.Matrix([0,0,1,1]),s.Matrix([0,1,-s.Rational(1,4),0])]
 lines=[[K.from_sympy(v) for v in line] for line in lines]
 family=[(),(0,),(4,),(5,),(6,),(1,),(0,1),(0,2),(1,2),(0,1,2),(0,2,3),(1,2,3),(0,1,2,3)]
 edges={1:(0,2,0),2:(0,3,4),3:(0,4,5),4:(0,1,6),5:(0,5,1),6:(1,6,1),7:(1,7,2),8:(5,7,2),9:(6,10,2),10:(7,11,3),11:(8,11,3),12:(9,12,3)}
 def left(line,w):
  out={}
  for i,c in enumerate(line):
   if not c:continue
   for j,v in evaluate((i,)+w).items():out[j]=out.get(j,K.zero)+c*v
  return {j:v for j,v in out.items() if v}
 ideals={};checks={};ireps={}
 for idx,inds in enumerate(family):
  ideals[idx]=[0];checks[idx]={};ireps[idx]=[]
  for n in range(1,5):
   rows=[left(lines[i],w) for i in inds for w in bases[n-1]]
   mat=DomainMatrix({j:r for j,r in enumerate(rows) if r},(len(rows),dims[n]),K)
   C,free,report=linear.quotient(mat);ideals[idx].append(report['rank']);checks[idx][n]=C;ireps[idx].append(report)
  ideals[idx].append(0)
 for ii,(jj,kk,xx) in edges.items():
  for y in family[kk]:
   row={}
   for j,c in enumerate(lines[y]):
    if not c:continue
    for z,v in left(lines[xx],(j,)).items():row[z]=row.get(z,K.zero)+c*v
   mat=DomainMatrix({0:{j:v for j,v in row.items() if v}},(1,dims[2]),K)
   assert (mat*checks[jj][2]).is_zero_matrix,(ii,jj,kk,xx,y)
  for n in range(5):assert ideals[kk][n]==dims[n]-ideals[ii][n+1]+ideals[jj][n+1],(ii,n)
 return {'localization_units':['theta'],'orthogonal_relations':rep,'dimensions':dims,'degree_quotients':reports,'bases':{n:[''.join('abcd'[i] for i in w) for w in bb] for n,bb in bases.items()},'Frobenius_pairing_determinants':list(map(str,pairings)),'linear_forms':['a','b','c','d','b-d/4','c+d','b-c/4'],'ideal_generators':family,'ideal_Hilbert_vectors':ideals,'ideal_component_pivots':ireps,'colon_edges':{ii:{'J':jj,'K':kk,'x_index':xx} for ii,(jj,kk,xx) in edges.items()},'all_colon_inclusions_and_dimensions':True}

def main():
 root=Path(__file__).resolve().parents[1]
 uu,vv,tt=s.symbols('uu vv tt');base={x[9]:ss,x[10]:uu,x[11]:vv,x[12]:0,x[13]:0,x[14]:tt}
 DD=D.subs(base);assert DD[0,:]==s.Matrix([[0,0,0,0,0,g]]) and DD[5,5]==0
 H=B[:4,1:5].subs(base);JJ=2*A
 # When s!=0, Schur forces ell=(gamma/s)e_cd, gamma*t=0, and the conformal equation.
 assert (DD[1:5,1:5]-(s.Rational(1,8)-g)*JJ+2*H.T*JJ*H).applyfunc(s.expand)==s.zeros(4)
 gb=s.groebner(list(DD[1:5,1:5].subs({g:0,tt:1})),*x[:9],ss,domain=s.QQ,order='grevlex');assert list(gb)==[1]
 qq,rr=s.symbols('qq rr');comm={**{xx:0 for xx in x},x[9]:ss,x[10]:uu,x[11]:vv,x[1]:pp,x[5]:qq,x[7]:rr}
 DC=D.subs(comm);assert DC[5,1:5]==s.Matrix([[2*uu*qq,2*vv*qq,2*uu*rr,2*vv*rr]])
 delta=s.Rational(1,16)-g/2
 assert s.cancel((qq*(qq-ss)-delta).subs(qq,g/(2*ss))-(g*g/(4*ss*ss)-s.Rational(1,16)))==0
 exclusions=[]
 for u0,v0 in [(1,0),(1,1)]:
  for ep in [1,-1]:
   sub={**comm,uu:u0,vv:v0}
   sub={xx:s.sympify(z).subs({uu:u0,vv:v0,qq:s.Rational(ep,4),rr:0}) for xx,z in comm.items()}
   sub[g]=ep*ss/2
   rb=R0.subs(sub);bvec=s.Matrix(x[9:15]).subs(sub);ell=s.zeros(6,1);ell[5]=s.Rational(ep,2)
   assert (D.subs(sub)-bvec*ell.T-ell*bvec.T).applyfunc(s.expand)==s.zeros(6)
   assert all(not s.denom(z).free_symbols for z in rb)
   rep=symbolic_relation_rank(rb,3,[ss,pp]);assert rep['uniform_dimension_lower_bound']==21
   exclusions.append({'kind':'nonisotropic','cross_top':[u0,v0],'sign':ep,**rep})
 # Isotropic image a gives zero row, contradicting nonzero cross top; image b gives two linear constraints.
 aa,bb,cc=s.symbols('aa bb cc')
 ha={**{xx:0 for xx in x},x[9]:ss,x[10]:uu,x[11]:vv,x[0]:aa,x[1]:bb,x[2]:cc,g:s.Rational(1,8)}
 hb={**{xx:0 for xx in x},x[9]:ss,x[10]:uu,x[11]:vv,x[5]:ss,x[4]:aa,x[7]:bb,x[8]:cc,g:s.Rational(1,8)}
 assert D.subs(ha)[5,1:5]==s.zeros(1,4)
 assert D.subs(hb)[5,1:5]==s.Matrix([[2*ss*uu,2*ss*vv,2*aa*vv+2*bb*uu,2*bb*vv+2*cc*uu]])
 for ep in [1,-1]:
  sub={xx:s.sympify(z).subs({ss:s.Rational(ep,4),uu:1,vv:0,aa:theta,bb:0,cc:0},simultaneous=True) for xx,z in hb.items()}
  rep=symbolic_relation_rank(R0.subs(sub),4,[theta]);assert rep['uniform_dimension_lower_bound']==37
  exclusions.append({'kind':'isotropic_single_axis','sign':ep,**rep})
 rep=symbolic_relation_rank(R.subs(theta,0),3,[]);assert rep['uniform_dimension_lower_bound']==21
 exclusions.append({'kind':'survivor_zero',**rep})
 # Two exact generators for the stated parameter identifications.
 FF=F.subs(normal());G1=s.diag(1,-1,-1,-1);Z1=s.kronecker_product(G1,G1)
 assert (Z1*FF*Z1.T+FF.subs(theta,-theta)).applyfunc(s.expand)==s.zeros(16)
 G2=s.diag(s.diag(1,-1),s.Matrix([[0,1],[1,0]]));Z2=s.kronecker_product(G2,G2)
 assert (Z2*FF*Z2.T-F.subs(normal(-1))).applyfunc(s.expand)==s.zeros(16)
 proof=verify_filtration()
 report={'status':'PASS','scope':'S4_12, actual commutator s[ab]+u[ac]+v[ad]+t[cd], s!=0 and (u,v)!=(0,0).',
 'Schur_reduction':'gamma!=0, t=0. Nonisotropic solutions have gamma=+/-s/2, q=+/-1/4, r=0. Isotropic solutions have s=+/-1/4 and image bL2.',
 'excluded_branches':exclusions,'normal_form':{str(k):str(v) for k,v in normal().items() if v!=0},
 'regularity_iff':'theta!=0','all_isomorphisms':'theta~-theta','all_graded_automorphisms':'Scalar Gm.',
 'isomorphism_matrices':[str(G1),str(G2)],'universal_finite_Koszul_filtration':proof,
 'limitations':['The same crossed top row with s=0, and crossed bottom-row cases, remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_square_split_cross_top_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: S4_12 crossed top row with s!=0; one family theta!=0 modulo sign, universal thirteen-ideal filtration, all other branches excluded')

if __name__=='__main__':main()

