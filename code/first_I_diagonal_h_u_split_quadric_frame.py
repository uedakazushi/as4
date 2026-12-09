"""Six necessary quadrics over the ALLclosed physical working ring.

No nonunit parameter minor is inverted.  A two-content Bezout identity
completes five working-unit pivots, and the sixth quadric splits over the
same ring.  Native full-coefficient positive and reverse replay is required.
"""
import json, resource, signal, time
from flint import fmpq, fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT

class Arithmetic:
 def __init__(self):
  self.C=fmpq_mpoly_ctx.get(('h','u'));self.h,self.u=self.C.gens();self.z=self.C.constant(0);self.o=self.C.constant(1);self.Z=(self.z,self.o);self.O=(self.o,self.o);self.products=0;self.maxdegrees=[0,0];self.maxbits=0
  h,u=self.h,self.u;self.units=[h,u,h-1,h+1,u-1,u+1,u*u+1,h*h+h+1]
 def bound(self,p):
  dd=p.to_dict();assert len(dd)<=100000
  for j,d in enumerate(p.degrees()):self.maxdegrees[j]=max(self.maxdegrees[j],int(d));assert d<=100
  for q in dd.values():self.maxbits=max(self.maxbits,abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length());assert self.maxbits<=40000
  return p
 def pmul(self,a,b):
  self.products+=1;assert self.products<=1000000;return self.bound(a*b)
 def norm(self,n,d):
  assert d
  if not n:return self.Z
  g=n.gcd(d);n=n//g;d=d//g;lc=d.leading_coefficient();return(self.bound(n/lc),self.bound(d/lc))
 def mul(self,A,B):
  if not A[0]or not B[0]:return self.Z
  a,b=A;c,d=B;g=a.gcd(d);q=c.gcd(b);return self.norm(self.pmul(a//g,c//q),self.pmul(b//q,d//g))
 def neg(self,A):return(-A[0],A[1])
 def add(self,A,B):
  if not A[0]:return B
  if not B[0]:return A
  a,b=A;c,d=B;g=b.gcd(d);return self.norm(self.bound(self.pmul(a,d//g)+self.pmul(c,b//g)),self.pmul(b,d//g))
 def sub(self,A,B):return self.add(A,self.neg(B))
 def inv(self,A):assert A[0];return self.norm(A[1],A[0])
 def poly(self,p):return(p,self.o)
 def unit(self,p):
  assert p
  value=p;out=[]
  for j,f in enumerate(self.units):
   count=0
   while not value.is_constant()and not value%f:value=value//f;count+=1;assert count<=100
   if count:out.append([j,count])
  assert value.is_constant()and value,('NONWORKINGUNIT',str(value));return{'powers':out,'numeric_remainder':str(value)}
 def decode(self,c):
  assert not c['imag'];return self.norm(self.C.from_dict({tuple(m):fmpq(v)for m,v in c['real']}),self.C.from_dict({tuple(m):fmpq(v)for m,v in c['den']}))
 def encode(self,A):return{'real':[[list(map(int,m)),str(q)]for m,q in sorted(A[0].to_dict().items())],'imag':[],'den':[[list(map(int,m)),str(q)]for m,q in sorted(A[1].to_dict().items())]}
 def total(self,values):
  answer=self.Z
  for v in values:answer=self.add(answer,v)
  return answer

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();h,u=a.h,a.u;one=a.o
 source=json.load(open(ROOT/'work/SFU_h_u_original_real_Q_source.json'));frame=json.load(open(ROOT/'work/h_u_quadric_unit_frame_base.json'));assert frame['rank']==5 and not frame['open_known_strata']
 m2=list(map(tuple,frame['actual_phase_monomials']));original=[]
 for row in source['actual_Q_rows']:
  data={tuple(m):a.C.from_dict({(r,s):fmpq(v)for r,s,v in co})for m,co in row};original.append([a.poly(data.get(m,a.z))for m in m2])
 R=[[a.decode(c)for c in row]for row in frame['actual_necessary_quadric_frame']];W=[[a.decode(c)for c in row]for row in frame['actual_positive_original30Q_weights']]
 residual=[[a.decode(c)for c in row]for row in frame['actual_unresolved_rows']];resW=[[a.decode(c)for c in row]for row in frame['actual_unresolved_positive_original30Q_weights']];inds=frame['unresolved_original_row_indices'];ia,ib=inds.index(5),inds.index(22)
 A=h**3-u**4;B=2*h**4-2*h**3*u**2+h**2*u**4-2*h**2*u**2+h**2-2*h*u**2+2*u**4;V=h*(h+1)+2*u**2;D=h**3*(h*h+h+1)*(h-1)**2
 alpha=a.norm(V*(h*h+2)-4*h*(h*h+h+1),D);beta=a.norm(V,D);assert a.total([a.mul(alpha,a.poly(A)),a.mul(beta,a.poly(B))])==a.O
 # The m^2 coefficients are exactly A/B times working units.
 ca=a.mul(residual[ia][14],a.inv(a.poly(A)));cb=a.mul(residual[ib][14],a.inv(a.poly(B)))
 for c in (ca,cb):a.unit(c[0]);a.unit(c[1])
 wa=a.mul(alpha,a.inv(ca));wb=a.mul(beta,a.inv(cb));E=[a.total([a.mul(wa,x),a.mul(wb,y)])for x,y in zip(residual[ia],residual[ib])];WE=[a.total([a.mul(wa,x),a.mul(wb,y)])for x,y in zip(resW[ia],resW[ib])];assert E[14]==a.O
 assert [j for j,v in enumerate(E)if v[0]]==[12,13,14]
 R.append(E);W.append(WE);piv=frame['actual_pivot_columns']+[14]
 # The new binary row has zeroes in all five old pivot columns.
 assert all(not E[p][0]for p in piv[:5])
 # Positive six-from-thirty identities, all90 coefficient equations.
 for i in range(6):
  signal.alarm(120)
  for j in range(15):assert a.total(a.mul(W[i][k],original[k][j])for k in range(30))==R[i][j],('POSITIVE_ORIGINAL_Q',i,j)
 # Subtract the m^2 part of each old pivot row to obtain reduced six-frame.
 for i in range(5):
  c=R[i][14];R[i]=[a.sub(v,a.mul(c,e))for v,e in zip(R[i],E)];W[i]=[a.sub(v,a.mul(c,e))for v,e in zip(W[i],WE)]
 assert all(R[i][piv[j]]==(a.O if i==j else a.Z)for i in range(6)for j in range(6))
 reverse=[]
 for i,row in enumerate(original):
  signal.alarm(120);ww=[row[p]for p in piv];reverse.append(ww)
  for j,c in enumerate(row):assert a.total(a.mul(ww[k],R[k][j])for k in range(6))==c,('ALL450_REVERSE_Q',i,j)
 for i in range(6):
  for j in range(15):assert a.total(a.mul(W[i][k],original[k][j])for k in range(30))==R[i][j],('FINAL_POSITIVE_ORIGINAL_Q',i,j)
 roots=[a.norm(2*((h*h-1)*(u*u+1)+sgn*2*h*(u*u-1)),h-1)for sgn in (1,-1)]
 assert a.neg(a.add(*roots))==E[13]and a.mul(*roots)==E[12];difference=a.sub(*roots);a.unit(difference[0]);a.unit(difference[1])
 for row in R+W+reverse:
  for c in row:a.unit(c[1])
 result={'status':'ALL_CLOSED_ORIGINAL_REAL_Q30_EQUIVALENT_TO_SPLIT_SIX_QUADRIC_FRAME','workingunit_order':list(map(str,a.units)),'actual_phase_monomials':list(map(list,m2)),'actual_pivot_columns':piv,'actual_six_quadric_frame':[[a.encode(v)for v in row]for row in R],'actual_positive_six_from_original30Q_weights':[[a.encode(v)for v in row]for row in W],'actual_reverse_original30Q_from_six_weights':[[a.encode(v)for v in row]for row in reverse],'actual_content_Bezout':{'A':str(A),'B':str(B),'alpha':a.encode(alpha),'beta':a.encode(beta),'unit_denominator':str(D)},'actual_binary_roots':[a.encode(v)for v in roots],'actual_binary_root_difference_unit':a.encode(difference),'all90_positive_and_all450_reverse_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st,'scope':'Allclosed physicalh/u workingring,includingn1. Exactquadraticidealequalityandtwo splitbinarybranches;AS=>planeisnotyetclaimed.'}
 assert time.monotonic()-st<600;signal.alarm(0);(ROOT/'work/h_u_split_six_quadric_frame.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS_ALLCLOSED_SPLIT_SIX_QUADRIC_FRAME',a.products,a.maxdegrees,a.maxbits,result['seconds'],flush=True);return result
if __name__=='__main__':run()
