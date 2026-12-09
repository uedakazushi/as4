"""Complete one-external four-cross family: regularity, high-degree boundaries and full orbits."""
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_double_split_full_zero_external import x,g,ss,tt,hh,kk,Q,R,F
from verify_x_full22 import exact_hilbert_from_coefficients
from pathlib import Path
import json,time
from exact_localized_quotients import FastDomain,FastLinear,quotient_with_unit_minor,quotient_with_any_unit_minor
from exact_multivariate_hilbert import FractionField,hilbert
sig,qq=s.symbols('sig qq');h=s.Rational(1,64)-tt*tt/4
C=1/tt+32*qq+256*tt*tt*sig*qq*qq;delta=16*tt*sig*qq;B=C+delta;A=C+2*delta+sig;V=qq-h*C+2*h/tt
red={x[0]:A,x[1]:B,x[2]:C,x[3]:V+tt-h*(A-C),x[4]:h*h*A,x[5]:V-h*(B-C),x[6]:V,x[7]:h*h*B,x[8]:h*h*C}
external={x[9]:0,x[10]:1,x[11]:1,x[12]:h,x[13]:h,x[14]:tt,g:s.Rational(1,8)}
RR=R.subs({**external,**red},simultaneous=True).applyfunc(s.cancel)

def verify_regular():
 rv,wv=s.symbols('rv wv');change=s.diag(1,64,8,8)
 regular_R=(s.kronecker_product(change,change)*RR.subs({sig:rv/tt,qq:wv/(16*tt)},simultaneous=True)).applyfunc(s.cancel)
 K=FastDomain([tt,rv,wv]);linear=FastLinear(K,[tt,4*tt-1,4*tt+1,rv,wv,wv+1])
 W=s.zeros(6,16)
 for row,(a,b) in enumerate([(0,2),(0,3),(1,2),(1,3),(0,1)]):W[row,4*a+b]=W[row,4*b+a]=1
 W[5,2]=1;W[5,8]=-1
 B0=(W*regular_R).applyfunc(s.cancel);constant_det=s.factor(B0.det());assert constant_det==-17179869184
 L2=(B0.inv()*W).applyfunc(s.cancel);assert (L2*regular_R-s.eye(6)).applyfunc(s.cancel)==s.zeros(6)
 free=[j for j in range(16) if j not in W.rref()[1]]
 ER=(s.eye(16)-L2.T*regular_R.T)[:,free];assert (regular_R.T*ER).applyfunc(s.cancel)==s.zeros(6,10)
 # The projection's kernel is image(W.T), which meets the coordinate complement in zero.
 assert W[:,list(W.rref()[1])].det()!=0
 E=DomainMatrix.from_Matrix(ER).convert_to(K);ee=E.to_dod();relations=[[(i//4,i%4,ee[i][j]) for i in ee if j in ee[i]] for j in range(E.shape[1])]
 dims=[1,4,6];bases={0:[{():K.one}],1:[{(i,):K.one} for i in range(4)],2:[{(i//4,i%4):K.from_sympy(L2[j,i]) for i in range(16) if L2[j,i]} for j in range(6)]}
 history={1:{i:{i:K.one} for i in range(4)},2:DomainMatrix.from_Matrix(regular_R).convert_to(K).to_dod()};reports=[]
 for n in range(3,6):
  mult=history[n-1];data={}
  for pre in range(dims[n-2]):
   for ell,rel in enumerate(relations):
    row={}
    for i,j,c in rel:
     for k,val in mult.get(4*pre+i,{}).items():row[4*k+j]=row.get(4*k+j,K.zero)+c*val
    row={j:val for j,val in row.items() if val}
    if row:data[len(relations)*pre+ell]=row
  mat=DomainMatrix(data,(len(relations)*dims[n-2],4*dims[n-1]),K);C,free,report=linear.quotient(mat)
  history[n]=C.to_dod();bases[n]=[]
  reps=linear.representatives.to_dod()
  for index in range(len(free)):
   row=reps[index]
   out={}
   for j,c in row.items():
    for word,val in bases[n-1][j//4].items():out[word+(j%4,)]=out.get(word+(j%4,),K.zero)+c*val
   bases[n].append({word:val for word,val in out.items() if val})
  assert len(bases[n])==len(free);dims.append(len(free));reports.append(report);print('DUAL DEGREE',n,len(free),flush=True)
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,val in history[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*val
   out={j:val for j,val in new.items() if val}
  return out
 for n in range(6):
  for j,wordcomb in enumerate(bases[n]):
   out={}
   for word,val in wordcomb.items():
    for i,c in evaluate(word).items():out[i]=out.get(i,K.zero)+c*val
   assert {i:c for i,c in out.items() if c}=={j:K.one},(n,j,{i:str(c) for i,c in out.items() if c})
 def pair(left,right):return sum((lc*rc*evaluate(lw+rw).get(0,K.zero) for lw,lc in left.items() for rw,rc in right.items()),K.zero)
 pairings=[]
 for n in range(1,4):
  matrix=s.Matrix([[K.to_sympy(pair(left,right)) for right in bases[4-n]] for left in bases[n]]);det=s.factor(matrix.det());print('PAIR',n,det,flush=True);assert linear.isunit(K.from_sympy(det));pairings.append({'matrix':str(matrix),'determinant':str(det)})
 I=s.eye(4);at=4*tt-1;bt=4*tt+1
 lines=[I[:,i] for i in range(4)]+[s.Matrix([bt,0,-1,1]),s.Matrix([at*at,-1,-at,0])];family=[[],[0],[1],[2],[3],[0,1],[1,4],[2,3],[3,5],[0,1,2,3]]
 def left(vv,wordcomb):
  out={}
  for i,cc in enumerate(vv):
   if not cc:continue
   cc=K.from_sympy(cc)
   for word,coef in wordcomb.items():
    for j,val in evaluate((i,)+word).items():out[j]=out.get(j,K.zero)+cc*coef*val
  return {j:val for j,val in out.items() if val}
 ideals={};checks={};ireps={}
 for ind,ls in enumerate(family):
  ideals[ind]=[0];checks[ind]={};ireps[ind]=[]
  for n in range(1,5):
   rows=[left(lines[i],word) for i in ls for word in bases[n-1]];mat=DomainMatrix({i:val for i,val in enumerate(rows) if val},(len(rows),dims[n]),K)
   if ind==8 and n==2:C,free,report=quotient_with_unit_minor(mat,[0,1,2,6,7],[0,1,2,3,4],linear)
   elif ind==8 and n==3:
    # A Frobenius argument replaces pivot searching here; see the proof.
    assert ideals[4]==[0,1,3,3,1,0] and not evaluate((3,3))
    assert linear.isunit(K.from_sympy(lines[5][0])) and lines[5][3]==0
    C=DomainMatrix({},(dims[3],0),K);free=[]
    report={'shape':mat.shape,'rank':4,'method':'Frobenius common-left-annihilator argument',
    'proof':'dE has Hilbert vector 013310. Frobenius duality makes the left degree1 annihilator of d one-dimensional, hence kd; its right annihilator is also kd. The other generator ell has a unit a coefficient, so d*ell is nonzero. The common left annihilator of {d,ell} is zero; the E1 x E3 perfect pairing forces (d,ell)E2=E3.'}

   else:C,free,report=linear.quotient(mat)
   ideals[ind].append(report['rank']);checks[ind][n]=C;ireps[ind].append(report)
  ideals[ind].append(0);print('IDEAL',ind,ideals[ind],flush=True)
 edges={1:(0,1,0),2:(0,2,1),3:(0,3,2),4:(0,4,3),5:(1,6,1),6:(2,7,4),7:(3,8,3),8:(4,5,5)}
 for ind,(jj,kk,xx) in edges.items():
  for yy in family[kk]:
   row={}
   for j,cc in enumerate(lines[yy]):
    if not cc:continue
    for n,val in left(lines[xx],{(j,):K.one}).items():row[n]=row.get(n,K.zero)+K.from_sympy(cc)*val
   assert (DomainMatrix({0:row},(1,dims[2]),K)*checks[jj][2]).is_zero_matrix
  assert all(ideals[kk][n]==dims[n]-ideals[ind][n+1]+ideals[jj][n+1] for n in range(5))
 Ma=s.zeros(4);Ma[2:4,0:2]=s.Matrix([[(rv/tt)*at*(wv+1)+8,at*at*((rv/tt)*bt*(wv+1)+8)],[(rv/tt)*at*wv+8,at*at*((rv/tt)*bt*wv+8)]])
 Mc=s.zeros(4);Mc[0:2,2:4]=s.Matrix([[(rv/tt)*bt*(wv+1)+8,(rv/tt)*bt*wv+8],[bt*bt*((rv/tt)*at*(wv+1)+8),bt*bt*((rv/tt)*at*wv+8)]])
 for M,rows,cols in [(Ma,[2,3],[0,1]),(Mc,[0,1],[2,3])]:
  assert (E.transpose()*DomainMatrix.from_Matrix(s.Matrix(list(M))).convert_to(K)).is_zero_matrix
  det=s.factor(M[rows,cols].det());assert linear.isunit(K.from_sympy(det));print('MISSING DET',det,flush=True)
 hp=[0,3,6,4,1,0]
 for ind in [5,7]:
  assert ideals[ind]==[0,2,5,4,1,0]
  assert all(hp[n]==dims[n]-hp[n+1]+ideals[ind][n+1] for n in range(5))
 assert all(ideals[9][n]==dims[n]-ideals[9][n+1]+hp[n+1] for n in range(5))
 return {'parameter_change':'r=t*sigma, v=16*t*q','generator_change':str(change),'localization_units':list(map(str,linear.allowed)),
 'canonical_degree2_coordinate_map':'The original 16x6 relation matrix after the stated generator change.','constant_presentation_minor':str(constant_det),
 'degree2_representatives':str(L2),'dimensions':dims,'degree_quotients':reports,'Frobenius_pairings':pairings,
 'ideal_generators':family,'lines':[str(line) for line in lines],'ideal_Hilbert_vectors':ideals,'ideal_eliminations':ireps,'colon_edges':edges,
 'missing_relations':[str(Ma),str(Mc)],'missing_block_determinants':[str(s.factor(Ma[2:4,0:2].det())),str(s.factor(Mc[0:2,2:4].det()))],
 'two_projective_line_families':['all hyperplanes containing ab','all hyperplanes containing cd'],'hyperplane_Hilbert_vector':hp,
 'unit_combinations':linear.combination_log,'all_quotient_representatives_evaluate_to_coordinate_units':True}

def verify_orbits():
 full=F.subs({**external,**red},simultaneous=True).applyfunc(s.cancel)
 P=s.eye(4);P[0,0]=P[1,1]=0;P[0,1]=P[1,0]=1
 Qswap=s.eye(4);Qswap[2,2]=Qswap[3,3]=0;Qswap[2,3]=Qswap[3,2]=1
 NP=s.diag(-1/h,-h,1,1)*P;NQ=s.diag(-1,-1,1,1)*Qswap
 actions=[]
 for name,N,new in [('P',NP,{tt:-tt,sig:-sig,qq:-qq}),('Q',NQ,{tt:tt,sig:-sig,qq:-qq-1/(16*tt)})]:
  Z=s.kronecker_product(N,N);assert (Z*full*Z.T+full.subs(new,simultaneous=True)).applyfunc(s.cancel)==s.zeros(16)
  assert (N*N-s.eye(4)).applyfunc(s.cancel)==s.zeros(4)
  actions.append({'name':name,'generator_matrix':str(N),'top_normalization':-1,'parameter_action':{str(a):str(b) for a,b in new.items()}})
 assert (NP*NQ-NQ*NP).applyfunc(s.cancel)==s.zeros(4)
 invariants=[tt*tt,(tt*sig)**2,(16*tt*qq+s.Rational(1,2))/(tt*sig)]
 for action in [{tt:-tt,sig:-sig,qq:-qq},{tt:tt,sig:-sig,qq:-qq-1/(16*tt)}]:
  assert all(s.cancel(a.subs(action,simultaneous=True)-a)==0 for a in invariants)
 assert s.cancel((4*invariants[1]*invariants[2]**2-1)-64*tt*qq*(16*tt*qq+1))==0
 return {'generators':actions,'all_components':'1,P,Q,PQ; both swaps preserve s=0, while block exchange changes the zero external position.',
 'isomorphism_iff':'The two parameter triples lie in the indicated four-element orbit.',
 'full_automorphisms':'Gm at every regular point: P and PQ change nonzero t; Q changes nonzero sigma.',
 'separating_invariants':list(map(str,invariants)),'quotient_domain':'tau!=0,1/16; kappa!=0; 4*kappa*zeta^2!=1.',
 'completeness_of_invariants':'Choose the two signs of t from tau and the two signs of t*sigma from kappa; zeta determines q. These four choices are exactly the displayed orbit.',
 'boundary_exchange':'Q maps q=0 to q=-1/(16*t), and preserves the open parameter domain.'}

def verify_boundary():
 M=s.Matrix([[1,0,0,0],[-h,1,0,0],[0,0,s.Rational(1,2),s.Rational(1,2)],[-tt/2,0,s.Rational(1,2),-s.Rational(1,2)]])
 P=s.eye(4);P[2,2]=P[3,3]=0;P[2,3]=P[3,2]=1;M=P*M
 assert M.det()==s.Rational(1,2)
 relations=(s.kronecker_product(M,M)*RR.subs(qq,0)).applyfunc(s.cancel)
 relations=DomainMatrix.from_Matrix(relations.T).convert_to(s.QQ.frac_field(tt,sig)).rref()[0].to_Matrix().T
 K=FractionField([tt,sig]);rels=[[(i//4,i%4,K.from_sympy(relations[i,j])) for i in range(16) if relations[i,j]] for j in range(6)]
 started=time.monotonic();dimensions,steps=hilbert(rels,K,7);assert dimensions==[1,4,10,20,35,56,84,121]
 return {'boundary':'q=0','generator_matrix':str(M),'determinant':'1/2','coefficient_field':'QQ(t,sigma)',
 'dimensions':dimensions,'quotient_steps':steps,'elapsed_seconds':time.monotonic()-started,
 'all_specializations':'The original polynomial relation matrix has generic degree7 rank4^7-121; every specialization in the parameter domain has dim A7>=121.',
 'other_boundary':'q=-1/(16*t) is isomorphic to q=0 by Q; sigma=0 was excluded uniformly in192.'}

def main():
 root=Path(__file__).resolve().parents[1]
 regular=verify_regular();print('REGULAR193 PASS',flush=True)
 orbits=verify_orbits();print('ORBITS193 PASS',flush=True)
 boundary=verify_boundary()
 report={'status':'PASS','scope':'All four-cross S4_22 regular algebras with exactly one nonzero external coefficient.',
 'normal_form':{str(a):str(b) for a,b in {**external,**red}.items()},
 'regularity_iff':'t*(4*t-1)*(4*t+1)*sigma*q*(16*t*q+1)!=0, with gamma=1/8.',
 'regularity_certificate':regular,'all_boundary_exclusions':boundary,'full_isomorphisms_and_automorphisms':orbits,
 'limitations':['Four-cross strata with both external coefficients nonzero remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_one_external_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete one-external four-cross family, all late boundaries, full four-element orbit relation and scalar automorphisms',flush=True)
if __name__=='__main__':main()
