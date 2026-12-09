"""Remove artificial pivot restrictions in the apolar regularity proof.

This certifies the explicit sufficient regularity domain, including f=0 in
its polynomially extended rational family. Necessity and the remaining
candidate boundary components are not asserted.
"""
from pathlib import Path
import json,time
import sympy as s
from flint import fmpq
from sympy.polys.matrices import DomainMatrix
from itertools import combinations
from exact_localized_quotients import FastDomain,FastLinear
from verify_cy_one_commutator_double_split_full_zero_external import x,g,R
from verify_cy_one_commutator_double_split_external_both import D,B

pp,mm,zz,vv=s.symbols('pp mm zz vv');K=FastDomain([pp,mm,zz,vv])
P,M,Z,V=[K.from_sympy(a) for a in [pp,mm,zz,vv]]
S=(P+M)/2;T=(P-M)/2;H=K(1)/64-P*P/4;KK=K(1)/64-M*M/4
I=s.eye(4);scale=[1,64,8,8]
lines=[I[:,i] for i in range(4)]+[s.Matrix([(4*pp+1)*(4*mm-1),0,-(4*mm-1),-(4*pp+1)]),s.Matrix([(4*pp-1)*(4*mm+1),1,-(4*mm+1),0])]

def polynomial_value(expr,values):
 out=K.zero
 for powers,coefficient in s.Poly(expr,*x,g).terms():
  term=K.from_sympy(coefficient)
  for var,n in zip([*x,g],powers):
   if n:term=term*values[var]**int(n)
  out=out+term
 return out

def construct(z=Z,v=V):
 e=v+KK*KK/S;f=v-KK*KK/T;d=KK*P*z-M*v-2*KK*KK
 j=M*H*z-P*v+KK*M*T-2*KK*KK
 n=M*H*z*v+2*KK*KK*H*z+KK*M*P*v-P*v*v+KK**3*P
 assert n==H*KK*d/T+f*j
 values={x[2]:(z*z+v/S)/e,x[6]:z,x[7]:-n/d,x[8]:v}
 values[x[4]]=-H*H/T+2*H*KK*j/(T*d)+f*j*j/(d*d)
 assert f*values[x[4]]==values[x[7]]**2-H*H*v/T
 L=M/(KK*P)
 values[x[5]]=L*(values[x[7]]-H*z)+v/KK
 values[x[1]]=L*(values[x[5]]-H*values[x[2]]-S)+z/KK
 values[x[3]]=L*(values[x[4]]-H*values[x[5]]-H*T)+values[x[7]]/KK
 values[x[0]]=L*(values[x[3]]-H*values[x[1]])+(values[x[5]]-M)/KK
 values.update({x[9]:S,x[10]:K.one,x[11]:K.one,x[12]:H,x[13]:KK,x[14]:T,g:K(1)/8})
 mat=DomainMatrix({i:{c:polynomial_value(R[i,c],values)*scale[i//4]*scale[i%4] for c in range(6) if R[i,c]} for i in range(16)},(16,6),K)
 a=S*z-KK;c=32*(P*v-M*H*z)+KK*(1-16*P*M)
 gs=[]
 for eps in [1,-1]:
  b=4*M+eps;u=(4*P-eps)*b*z+64*v
  gs.append(S*u*u+128*KK*KK*u-16*T*b*b*(eps*v+4*KK*KK))
 return values,mat,e,f,d,a,c,gs

def product(mat,a,b):
 data=mat.to_dod();out={}
 for i,ca in enumerate(a):
  for j,cb in enumerate(b):
   if not ca or not cb:continue
   co=K.from_sympy(ca*cb)
   for n,v in data.get(4*i+j,{}).items():out[n]=out.get(n,K.zero)+co*v
 return {i:v for i,v in out.items() if v}

def axis_matrix(mat,axis,side):
 rows=[product(mat,I[:,axis],I[:,j]) if side=='right' else product(mat,I[:,j],I[:,axis]) for j in range(4) if j!=axis]
 return DomainMatrix({i:r for i,r in enumerate(rows)},(3,6),K)

def linear_for(factors):
 allowed=[]
 for a in factors:
  allowed.extend(s.sympify(str(f).replace('^','**')) for f,n in a.n.factor()[1])
 return FastLinear(K,allowed)

def main():
 start=time.monotonic();root=Path(__file__).resolve().parents[1]
 values,mat,e,f,d,a,c,gs=construct();base=[P,S,T,H,KK,e,d];linear=linear_for(base);full=linear_for([*base,a,c,*gs]);reports=[]
 for val in values.values():assert linear.isunit(K.from_sympy(K.to_sympy(val).as_numer_denom()[1]))
 b=B[4,:];Q=D-b.T*D[1,:]-D[:,1]*b+D[1,1]*b.T*b
 assert all(not polynomial_value(q,values) for q in Q)
 print('EXTENDED CANDIDATES AND DENOMINATORS PASS',flush=True)
 # The first minor misses only an explicitly linear secondary factor.
 bc=16*M**3-16*M*M*P-M+32*P*P*Z+P+128*V-2*Z
 secondary=[S*Z+KK,K.one,bc,V-KK*Z]
 for side in ['right','left']:
  for axis in range(4):
   A=axis_matrix(mat,axis,side);first=A.extract([0,1,2],[0,2,4]).det()
   leading=[a,K.one,c,K.one][axis];ratio=first/(leading*secondary[axis]);assert linear.isunit(ratio)
   if axis in [0,2]:
    # These divisibilities also identify the actual rank-drop divisor.
    for cc in combinations(range(6),3):
     dd=A.extract([0,1,2],list(cc)).det()
     if dd:assert (dd.n//leading.n)*leading.n==dd.n
   assert not product(mat,I[:,axis],I[:,axis])
   reports.append({'side':side,'axis':axis,'first_columns':[0,2,4],'first_minor_unit_ratio':str(ratio),'leading_factor':str(leading),'secondary_factor':str(secondary[axis])})
 # On the secondary zero set, another minor is a unit times A^2/C^2 or 1.
 specials=[(0,-KK/S,V,[2,3,4]),(2,-(16*M**3-16*M*M*P-M+P+128*V)/(2*(4*P-1)*(4*P+1)),V,[1,3,4]),(3,Z,KK*Z,[1,3,4])]
 special_reports=[]
 for axis,zval,vval,cols in specials:
  _,mat0,e0,f0,d0,a0,c0,gs0=construct(zval,vval)
  loc=linear_for([P,S,T,H,KK,e0,d0]);leading=[a0,K.one,c0,K.one][axis]
  for side in ['right','left']:
   det=axis_matrix(mat0,axis,side).extract([0,1,2],cols).det();ratio=det/(leading*leading)
   assert loc.isunit(ratio),(axis,side,str(ratio.n.factor()),str(ratio.d.factor()))
   special_reports.append({'side':side,'axis':axis,'z':str(zval),'v':str(vval),'columns':cols,'unit_ratio_after_dividing_leading_squared':str(ratio)})
 print('ALL AXIS RANKS ON e*d*A*C!=0 PASS',flush=True)
 planes=[]
 # Cofactors avoid choosing a nonzero coordinate of the missing relation.
 for name,inds,ii,jj,gindex in [('J0',[1,2,3,6,7],[2,3],[0,1],0),('J2',[8,9,11,12,13],[0,1],[2,3],1)]:
  A=mat.extract(inds,list(range(5)));cofactor_rows=[0,2,3,4]
  q=[(-1)**i*A.extract(cofactor_rows,[j for j in range(5) if j!=i]).det() for i in range(5)]
  coord=DomainMatrix({i:{0:v} for i,v in enumerate(q) if v},(6,1),K)
  assert (mat.extract(list(range(8)) if name=='J0' else list(range(8,16)),list(range(6)))*coord).is_zero_matrix
  missing=(mat*coord).to_dod()
  assert all(not v for r,row in missing.items() for col,v in row.items() if r//4 not in ii or r%4 not in jj)
  block=DomainMatrix({i:{j:missing.get(4*aa+bb,{}).get(0,K.zero) for j,bb in enumerate(jj)} for i,aa in enumerate(ii)},(2,2),K)
  determinant=block.det();assert linear.isunit(determinant/gs[gindex])
  # q!=0 gives rank(A)>=4. The symmetric ab/cd row sum supplies column6,
  # while this nonzero kernel gives rank of the entire plane matrix <=5.
  summed=mat.extract([1],list(range(6)))+mat.extract([4],list(range(6))) if name=='J0' else mat.extract([11],list(range(6)))+mat.extract([14],list(range(6)))
  target=DomainMatrix({0:{5:K(64)}},(1,6),K);assert (summed-target).is_zero_matrix
  planes.append({'name':name,'five_row_indices':inds,'cofactor_rows':cofactor_rows,'missing_rows':ii,'missing_columns':jj,'missing_determinant':str(determinant),'unit_ratio_to_G':str(determinant/gs[gindex]),'kernel_verified':True})
 for name,ls,rr,cc,gindex in [('J1',[1,4],[0,2,3,4,5],[0,1,2,3,4],1),('J3',[3,5],[0,1,2,6,7],[0,1,2,3,4],0)]:
  rows=[product(mat,lines[i],I[:,j]) for i in ls for j in range(4)];A=DomainMatrix({i:r for i,r in enumerate(rows) if r},(8,6),K)
  det=A.extract(rr,cc).det();assert linear.isunit(det/gs[gindex])
  for rows6 in combinations(range(8),6):assert not A.extract(list(rows6),list(range(6))).det()
  planes.append({'name':name,'minor_rows':rr,'minor_columns':cc,'unit_ratio_to_G':str(det/gs[gindex]),'all_six_minors_zero':True})
 print('ALL FOUR PLANES AND MISSING BLOCKS PASS',flush=True)
 # Rank3 plus these polynomial vanishing identities proves inclusion at every
 # point, without assuming that a particular generic pivot stays nonzero.
 for name,axis,multiplier,targets in [('ab',0,1,[1,4]),('bell',1,4,[2,3]),('cd',2,3,[3,5]),('dell',3,5,[0,1])]:
  A=axis_matrix(mat,axis,'right')
  for target in targets:
   row=DomainMatrix({0:product(mat,lines[multiplier],lines[target])},(1,6),K)
   augmented=A.vstack(row)
   for cc in combinations(range(6),4):assert not augmented.extract(list(range(4)),list(cc)).det()
  print('UNIFORM COLON INCLUSION',name,'PASS',flush=True)
 samples=[]
 for point in [(1,2,0,1),(1,2,0,s.Rational(-3969,2048))]:
  native_point=tuple(fmpq(int(s.Rational(v).p),int(s.Rational(v).q)) for v in point)
  factors=[*base,a,c,*gs];vs=[co.n(*native_point)/co.d(*native_point) for co in factors];assert all(vs)
  samples.append({'p_m_z_v':list(map(str,point)),'all_required_factors_nonzero':True,'f':str(f.n(*native_point)/f.d(*native_point))})
 report={'status':'PASS','scope':'An explicit sufficient AS-regular locus in the decomposable both-external four-cross family, with every pivot restriction removed and the displayed family extended across f=0.',
 'domain':'s*t*h*k*p*e*d*A*C*Gplus*Gminus!=0, with s,t,h,k as FD2; e,d as FD4.',
 'new_factors':{'A':'s*z-k','C':'32*(p*v-m*h*z)+k*(1-16*p*m)','B_epsilon':'4*m+epsilon','U_epsilon':'(4*p-epsilon)*(4*m+epsilon)*z+64*v','G_epsilon':'s*U_epsilon^2+128*k^2*U_epsilon-16*t*(4*m+epsilon)^2*(epsilon*v+4*k^2)'},
 'f_zero_extension':{'J':'m*h*z-p*v+k*m*t-2*k^2','N_identity':'N=h*k*d/t+f*J','x4':'-h^2/t+2*h*k*J/(t*d)+f*J^2/d^2','all_Schur_equations_checked':True,'coefficient_denominators':'only factors of s*t*h*k*p*e*d'},
 'axis_ranks':reports,'secondary_zero_checks':special_reports,'planes':planes,'samples':samples,
 'filtration':'Use exactly the axes, four planes and all hyperplanes through ab/cd from195. Every degree2 rank and inclusion is now uniform on the stated domain; apolar Frobenius duality gives all higher ranks, and the filtration proves Koszulity and quadraticity.',
 'axis_rank_drop':'On the extended e*d chart, the a and c multiplication maps have rank3 iff A and C respectively are nonzero; b and d always have rank3, on both sides.',
 'elapsed_seconds':time.monotonic()-start,
 'limitations':['Necessity of A*C*Gplus*Gminus!=0 for AS regularity is not proved.','The extended family is not asserted to exhaust every candidate at e*f*d=0.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_decomposable_regular_extension_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: regularity on the explicit e*d*A*C*Gplus*Gminus open domain, including f=0',flush=True)
if __name__=='__main__':main()
