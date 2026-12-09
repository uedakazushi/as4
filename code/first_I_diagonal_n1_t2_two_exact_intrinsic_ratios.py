"""Exact characteristic-zero parent ratios for all n1,T2 AS representatives.
Uses the original six-field arithmetic representatives and original tensor;
no finite-field specialization is used for the new ratio claim.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive

class CubicGaussian:
 def __init__(self):
  self.g=fmpq_poly([-257939,811,-282,1]);self.z=fmpq_poly([]);self.o=fmpq_poly([1]);self.Z=(self.z,self.z);self.O=(self.o,self.z);self.I=(self.z,self.o);self.products=0;self.maxbits=0;self.maxdegree=0
 def bound(self,p):
  self.maxdegree=max(self.maxdegree,int(p.degree()));assert p.degree()<=100 and len(p)<=100000
  for c in p.coeffs():self.maxbits=max(self.maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert self.maxbits<=40000
  return p
 def scalar(self,c):return(self.bound(fmpq_poly([fmpq(c)])),self.z)
 def add(self,A,B):return(self.bound(A[0]+B[0]),self.bound(A[1]+B[1]))
 def neg(self,A):return(-A[0],-A[1])
 def sub(self,A,B):return self.add(A,self.neg(B))
 def pmul(self,a,b):self.products+=1;assert self.products<=1000000;return self.bound(self.bound(a*b)%self.g)
 def mul(self,A,B):
  if A==self.Z or B==self.Z:return self.Z
  a,b=A;c,d=B;return(self.bound(self.pmul(a,c)-self.pmul(b,d)),self.bound(self.pmul(a,d)+self.pmul(b,c)))
 def inv(self,A):
  assert A!=self.Z;a,b=A;norm=self.bound(self.pmul(a,a)+self.pmul(b,b));g,v,w=norm.xgcd(self.g);assert g.degree()==0;v=self.bound((v/g[0])%self.g);return(self.pmul(a,v),self.bound(-self.pmul(b,v)))
 def total(self,values):
  out=self.Z
  for v in values:out=self.add(out,v)
  return out
 def encode(self,A):return[[str(p[j])for j in range(3)]for p in A]
 def rref(self,matrix):
  R=[list(row)for row in matrix];nr=len(R);nc=len(R[0]);assert nr*nc<=2000000;rank=0;piv=[];which=list(range(nr));selected=[]
  for j in range(nc):
   ii=next((i for i in range(rank,nr)if R[i][j]!=self.Z),None)
   if ii is None:continue
   R[rank],R[ii]=R[ii],R[rank];which[rank],which[ii]=which[ii],which[rank];selected.append(which[rank]);iv=self.inv(R[rank][j]);R[rank]=[self.mul(v,iv)for v in R[rank]]
   for i in range(nr):
    if i==rank or R[i][j]==self.Z:continue
    v=R[i][j];R[i]=[self.sub(c,self.mul(v,w))for c,w in zip(R[i],R[rank])]
   piv.append(j);rank+=1
   if rank==nr:break
  return R,piv,selected

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));F=CubicGaussian();z,o,ii=F.Z,F.O,F.I;data=archive('research_inputs/first_I_simple_tau2_arithmetic_Koszul_seed_discovery.json.gz')['integral_coordinates'];assert data['q_minpoly']==[-257939,811,-282,1]and data['basis']==['1','q','q2','i','i*q','i*q2'];factor=F.g.factor();assert len(factor[1])==1 and factor[1][0][0].degree()==3;values=[(fmpq_poly(list(map(fmpq,row[:3]))),fmpq_poly(list(map(fmpq,row[3:]))))for row in data['coordinates']];raw=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');ctx=fmpq_mpoly_ctx.get(('x','y','t'));b=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1];C=[[z for _ in range(12)]for _ in range(12)]
 for(i,j),row in zip(itertools.combinations(range(12),2),raw['global_kernel_numerator']):
  value=z
  for k,text in enumerate(row):
   for m,c in fmpq_mpoly(text,ctx).to_dict().items():
    e=int(m[2])+b[k]+fw[i]+fw[j];assert e%2==0;value=F.add(value,F.mul(F.scalar(c*2**(e//2)),values[k]))
  C[i][j]=value;C[j][i]=F.neg(value)
 _,pc,_=F.rref([row[:6]for row in C[:6]]);assert len(pc)==6
 frame=[[z for _ in range(16)]for _ in range(12)];specs=[[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,1),(13,1),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,2),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,2),(10,1),(0,1),(2,fmpq(1,2)),(8,fmpq(1,2)),(6,1),(9,1)]]
 for i,row in enumerate(specs):
  for j,c in row:frame[i][j]=F.scalar(c)
 gw=[0,1,0,1]
 for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):
  exponent=gw[a]+gw[b]-fw[i];assert exponent in (0,2);v=F.mul(ii,F.scalar(2**(exponent//2)));frame[i][4*a+b]=v;frame[i][4*b+a]=F.neg(v)
 mid=[[F.total(F.mul(C[i][k],frame[k][j])for k in range(12))for j in range(16)]for i in range(12)];W=[[F.total(F.mul(frame[k][i],mid[k][j])for k in range(12))for j in range(16)]for i in range(16)];tensor=lambda a,b,c,d:W[4*a+b][4*c+d]
 for a,b,c,d in itertools.product(range(4),repeat=4):assert tensor(a,b,c,d)==F.mul(ii,tensor(d,a,b,c))
 records=[]
 for sign in (1,-1):
  # Original generator change is (a,b,c,d)=(A,tB,C,tD).
  # Up to scalar, the two original nils become (0,1,-1+-i,0).
  v=[z,o,F.add(F.neg(o),F.mul(F.scalar(sign),ii)),z]
  assert all(F.total(F.mul(F.mul(v[a],v[b]),tensor(a,b,c,d))for a,b in itertools.product(range(4),repeat=2))==z for c,d in itertools.product(range(4),repeat=2))
  M=[[F.total(F.mul(v[a],F.sub(tensor(a,b,c,d),F.mul(ii,tensor(b,a,c,d))))for a in range(4))for b in range(4)]for c,d in itertools.product(range(4),repeat=2)];R,piv,selected=F.rref(M);assert len(piv)==2;null=[]
  for j in range(4):
   if j in piv:continue
   e=[z for _ in range(4)];e[j]=o
   for k,p in enumerate(piv):e[p]=F.neg(R[k][j])
   assert all(F.total(F.mul(c,w)for c,w in zip(row,e))==z for row in M);null.append(e)
  assert all(F.total(F.mul(c,w)for c,w in zip(row,v))==z for row in M)
  det=F.sub(F.mul(M[selected[0]][piv[0]],M[selected[1]][piv[1]]),F.mul(M[selected[0]][piv[1]],M[selected[1]][piv[0]]));assert det!=z
  Bv=[[F.total(F.mul(F.mul(v[a],v[c]),tensor(a,b,c,d))for a,c in itertools.product(range(4),repeat=2))for d in range(4)]for b in range(4)];_,bp,_=F.rref(Bv);assert len(bp)==2
  S=[[F.total(F.mul(v[a],F.add(tensor(a,b,c,d),tensor(b,a,c,d)))for a in range(4))for b in range(4)]for c,d in itertools.product(range(4),repeat=2)];_,sp,_=F.rref(S);assert len(sp)==3
  for e in null:
   assert all(F.total(F.mul(c,w)for c,w in zip(row,e))==z for row in Bv)
  records.append({'nil_sign':sign,'actual_nil_vector':list(map(F.encode,v)),'actual_parent_ve_minus_i_ev_matrix':[[F.encode(c)for c in row]for row in M],'actual_rank2_pivot_rows':selected,'actual_rank2_pivot_columns':piv,'actual_nonzero2minor':F.encode(det),'actual_parent_plane_kernel_basis':[list(map(F.encode,row))for row in null],'actual_Bv_matrix':[[F.encode(c)for c in row]for row in Bv],'rank_Bv':2,'rank_symmetric_product_derivative':3,'all32_parent_kernel_coefficients_exact':True,'unique_intrinsic_ratio_equals_i':True});print('PASS_N1_T2_EXACT_INTRINSIC_RATIO',sign,'ranks',len(piv),len(bp),len(sp),'products',F.products,'bits',F.maxbits,'seconds',time.monotonic()-st,flush=True)
 out={'status':'N1_T2_ALL_THREE_ARITHMETIC_AS_REPRESENTATIVES_BOTH_INTRINSIC_RATIOS_EXACTLY_I','coefficient_field':'QQ(q,i),q^3-282q^2+811q-257939=0,i^2+1=0;allthreeqembeddingsandretainedJimages','actual_original_changed_tensor':[[F.encode(c)for c in row]for row in W],'all256_original_right_cyclic_coefficients_exact':True,'original_symmetric6_block_rank':6,'both_nil_parent_records':records,'native_polynomial_products':F.products,'native_max_degree_before_reduction':F.maxdegree,'native_max_coefficient_bits':F.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/n1_t2_two_exact_intrinsic_ratios.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_N1_T2_BOTH_INTRINSIC_RATIOS_EXACT_I',F.products,F.maxdegree,F.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
