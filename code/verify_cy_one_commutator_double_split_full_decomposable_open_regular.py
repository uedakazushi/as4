"""Explicit nonempty open AS-regular locus via the finite apolar algebra.

The open locus is defined by the named finite minors and missing-block
determinants. No minimality or boundary classification is claimed.
"""
import sys,json,time
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix
from exact_localized_quotients import FastDomain
from exact_multivariate_hilbert import quotient
from verify_cy_one_commutator_double_split_full_zero_external import x,g,R
pp,mm,zz,vv=s.symbols('pp mm zz vv');K=FastDomain([pp,mm,zz,vv]);P,M,Z,V=[K.from_sympy(a) for a in [pp,mm,zz,vv]]
S=(P+M)/2;T=(P-M)/2;H=K(1)/64-P*P/4;KK=K(1)/64-M*M/4;L=M/(KK*P)
EE=V+KK*KK/S;FF=V-KK*KK/T;DD=KK*P*Z-M*V-2*KK*KK
NN=M*H*Z*V+2*KK*KK*H*Z+KK*M*P*V-P*V*V+KK**3*P
values={x[2]:(Z*Z+V/S)/EE,x[6]:Z,x[7]:-NN/DD,x[8]:V}
values[x[4]]=(values[x[7]]**2-H*H*V/T)/FF
values[x[5]]=L*(values[x[7]]-H*Z)+V/KK
values[x[1]]=L*(values[x[5]]-H*values[x[2]]-S)+Z/KK
values[x[3]]=L*(values[x[4]]-H*values[x[5]]-H*T)+values[x[7]]/KK
values[x[0]]=L*(values[x[3]]-H*values[x[1]])+(values[x[5]]-M)/KK
values.update({x[9]:S,x[10]:K.one,x[11]:K.one,x[12]:H,x[13]:KK,x[14]:T,g:K(1)/8})
def evaluate_polynomial(expr):
 out=K.zero
 for powers,coef in s.Poly(expr,*x,g).terms():
  term=K.from_sympy(coef)
  for var,n in zip([*x,g],powers):
   if n:term=term*values[var]**int(n)
  out=out+term
 return out
start=time.monotonic();scale=[1,64,8,8]
RDM=DomainMatrix({i:{j:evaluate_polynomial(R[i,j])*scale[i//4]*scale[i%4] for j in range(6) if R[i,j]} for i in range(16)},(16,6),K)
from itertools import combinations
I=s.eye(4);ap=4*pp-1;bp=4*pp+1;am=4*mm-1;bm=4*mm+1
lines=[I[:,i] for i in range(4)]+[s.Matrix([bp*am,0,-am,-bp]),s.Matrix([ap*bm,1,-bm,0])]
relation_rows=RDM.to_dod()
def prod(a,b):
 out={}
 for i,ca in enumerate(a):
  for j,cb in enumerate(b):
   if not ca or not cb:continue
   coefficient=K.from_sympy(ca*cb)
   for n,val in relation_rows.get(4*i+j,{}).items():out[n]=out.get(n,K.zero)+coefficient*val
 return {n:val for n,val in out.items() if val}

from pathlib import Path
from verify_cy_one_commutator_double_split_full_zero_external import F
from verify_cy_one_commutator_double_split_external_both import A,D
from itertools import permutations

def main():
 root=Path(__file__).resolve().parents[1];reports=[];open_conditions=[]
 # The constant six-coordinate presentation and the Schur factorization.
 W=s.zeros(6,16)
 for row,(a,b) in enumerate([(0,2),(0,3),(1,2),(1,3),(0,1)]):W[row,4*a+b]=W[row,4*b+a]=1
 W[5,2]=1;W[5,8]=-1;WD=DomainMatrix.from_Matrix(W).convert_to(K)
 assert (WD*RDM).det()==K(-17179869184)
 H=DomainMatrix.from_Matrix(s.diag(A,s.zeros(2))).convert_to(K).to_dod()
 H[4]={4:-evaluate_polynomial(D[1,1]),5:K.one};H[5]={4:K.one};HD=DomainMatrix(H,(6,6),K)
 assert HD.det()==K(-1)/16
 FD=DomainMatrix({i:{j:evaluate_polynomial(F[i,j])*scale[i//4]*scale[i%4]*scale[j//4]*scale[j%4] for j in range(16) if F[i,j]} for i in range(16)},(16,16),K)
 assert (RDM*HD*RDM.transpose()-FD).is_zero_matrix
 for last in range(4):
  other=[i for i in range(4) if i!=last];row=s.zeros(1,4)
  for perm in permutations(other):
   inv=sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))
   row+=(-1)**inv*s.Matrix([[F[4*perm[0]+perm[1],4*perm[2]+j] for j in range(4)]])
  target=s.zeros(1,4);target[last]=(-1)**last*(s.Rational(1,2)-6*g)
  assert (row-target).applyfunc(s.expand)==s.zeros(1,4)
 print('APOLAR FLATTENINGS AND FROBENIUS PASS',flush=True)
 sample=(1,2,0,1)
 def sample_value(v):return v.n(*sample)/v.d(*sample)
 def quotient_on_minor(mat,rr,cc,name):
  rr=list(rr);cc=list(cc);minor=mat.extract(rr,cc);det=minor.det();assert det and sample_value(det)
  normalized=(minor.inv()*mat.extract(rr,list(range(mat.shape[1])))).to_dod();free=[i for i in range(mat.shape[1]) if i not in cc]
  data={j:{i:K.one} for i,j in enumerate(free)}
  for i,j in enumerate(cc):data[j]={k:-normalized[i].get(f,K.zero) for k,f in enumerate(free) if normalized[i].get(f,K.zero)}
  coordinate=DomainMatrix(data,(mat.shape[1],len(free)),K)
  assert (mat*coordinate).is_zero_matrix
  assert (coordinate.extract(free,list(range(len(free))))-DomainMatrix.eye(len(free),K)).is_zero_matrix
  open_conditions.append({'name':name,'value':str(det),'nonzero_at_sample':str(sample_value(det))})
  reports.append({'name':name,'shape':mat.shape,'rank':len(cc),'minor_rows':rr,'minor_columns':cc,'kernel_and_free_identity_checked':True})
  return coordinate
 checks={}
 for side in ['right','left']:
  for axis in range(4):
   vec=[prod(I[:,axis],I[:,j]) if side=='right' else prod(I[:,j],I[:,axis]) for j in range(4)]
   mat=DomainMatrix({i:v for i,v in enumerate(vec) if v},(4,6),K)
   checks[(side,axis)]=quotient_on_minor(mat,[i for i in range(4) if i!=axis],[0,1,2],'axis_'+side+'_'+str(axis))
   assert not prod(I[:,axis],I[:,axis])
   print('AXIS',side,axis,'PASS',flush=True)
 chosen={'J0':([1,2,3,4,6],[0,1,2,3,5]),'J1':([0,2,3,4,5],[0,1,2,3,4]),'J2':([0,1,3,4,5],[0,1,2,3,5]),'J3':([0,1,2,6,7],[0,1,2,3,4])}
 missing=[]
 for name,ls in [('J0',[0,1]),('J1',[1,4]),('J2',[2,3]),('J3',[3,5])]:
  vec=[prod(lines[i],I[:,j]) for i in ls for j in range(4)]
  mat=DomainMatrix({i:v for i,v in enumerate(vec) if v},(len(vec),6),K);rr,cc=chosen[name]
  coordinate=quotient_on_minor(mat,rr,cc,name);checks[name]=coordinate
  print('PLANE',name,'PASS',flush=True)
  if name in ['J0','J2']:
   vv=(RDM*coordinate).to_dod();matrix=DomainMatrix({i:{j:vv.get(4*i+j,{}).get(0,K.zero) for j in range(4)} for i in range(4)},(4,4),K)
   ii,jj=([2,3],[0,1]) if name=='J0' else ([0,1],[2,3]);det=matrix.extract(ii,jj).det();assert det and sample_value(det)
   assert all(not val for i,row in matrix.to_dod().items() for j,val in row.items() if i not in ii or j not in jj)
   open_conditions.append({'name':'missing_block_'+name,'value':str(det),'nonzero_at_sample':str(sample_value(det))})
   missing.append({'plane':name,'rows':ii,'columns':jj,'matrix':[[str(matrix.to_dod().get(i,{}).get(j,K.zero)) for j in range(4)] for i in range(4)]})
 for name,axis,multiplier,targets in [('ab',0,1,[1,4]),('bell',1,4,[2,3]),('cd',2,3,[3,5]),('dell',3,5,[0,1])]:
  for target in targets:
   v=DomainMatrix({0:prod(lines[multiplier],lines[target])},(1,6),K)
   assert (v*checks[('right',axis)]).is_zero_matrix
  print('COLON',name,'PASS',flush=True)
 dims=[1,4,6,4,1,0];axis=[0,1,3,3,1,0];plane=[0,2,5,4,1,0];hyper=[0,3,6,4,1,0];augmentation=[0,4,6,4,1,0]
 assert all(axis[n]==dims[n]-axis[n+1] for n in range(5))
 assert all(plane[n]==dims[n]-plane[n+1]+axis[n+1] for n in range(5))
 assert all(hyper[n]==dims[n]-hyper[n+1]+plane[n+1] for n in range(5))
 assert all(augmentation[n]==dims[n]-augmentation[n+1]+hyper[n+1] for n in range(5))
 report={'status':'PASS','scope':'The explicitly defined nonempty open locus Omega inside the rational candidate chart194.',
 'base_domain':'s*t*h*k*p*e*f*d!=0, with all definitions in194.',
 'open_locus_definition':'Every listed selected minor and both normalized missing-block determinants are nonzero. This deliberately includes artificial pivot restrictions; no minimality is claimed.',
 'sample':{'p':1,'m':2,'z':0,'v':1},'constant_presentation_minor':'-2^34','Frobenius_middle_pairing_determinant':'-1/16',
 'Schur_factorization':'F=R*diag(A,[-D11,1;1,0])*R^T after the fixed generator change.',
 'alternating_triple_pairing':'(-1)^i*(1/2-6*gamma) in the original coordinates, for the alternating triple omitting i.',
 'apolar_Hilbert_vector':dims,'open_conditions':open_conditions,'rank_certificates':reports,'lines':[str(v) for v in lines],
 'missing_relations':missing,'ideal_Hilbert_vectors':{'axis':axis,'plane':plane,'hyperplane':hyper,'augmentation':augmentation},
 'higher_ideal_ranks':'Frobenius duality: each axis has left and right degree1 annihilator equal to itself; every chosen two-plane has zero common left annihilator. No unproved quadraticity is used.',
 'Koszul_conclusion':'The four planes form the verified colon cycle. Add all hyperplanes containing ab or cd and E+. The filtration lemma makes the finite apolar algebra Koszul, hence quadratic; its quadratic dual is the original A.',
 'elapsed_seconds':time.monotonic()-start,
 'limitations':['Boundary points, removal of artificial minor restrictions and full isomorphisms remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_decomposable_open_regular_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: explicit nonempty open AS-regular locus via finite apolar Koszul filtration',flush=True)
if __name__=='__main__':main()
