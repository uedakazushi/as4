"""Complete candidate atlas on e*d!=0, including f=0; affine factor coordinates."""
from pathlib import Path
import json
from exact_multivariate_hilbert import Fraction
from verify_cy_one_commutator_double_split_full_decomposable_regular_extension import (K,P,M,Z,V,S,T,H,KK,x,g,construct,polynomial_value,linear_for)
from verify_cy_one_commutator_double_split_external_both import D,B

def substitute(value,index,replacement):
 def poly_sub(poly):
  groups={}
  for powers,co in poly.to_dict().items():
   at=int(powers[index]);mon=tuple(0 if j==index else n for j,n in enumerate(powers));groups.setdefault(at,{})[mon]=co
  out=K.zero
  for at,terms in groups.items():out=out+Fraction(K,K.ctx.from_dict(terms),K.onepoly)*replacement**at
  return out
 return poly_sub(value.n)/poly_sub(value.d)

def main():
 root=Path(__file__).resolve().parents[1]
 values,mat,e,f,d,a,c,gs=construct()
 J=M*H*Z-P*V+KK*M*T-2*KK*KK
 assert J==-c/32
 assert e==(S*c+32*M*H*a)/(32*P*S)
 assert d==(2*T*a-M*c)/(32*P)
 assert a==S*(d+M*e)/(P*KK)
 assert c==2*(S*T*e-16*M*H*d)/(P*KK)
 assert values[x[2]]==1/S+a*(a+2*KK)/(S*S*e)
 assert values[x[7]]==-H*KK/T+f*c/(32*d)
 assert values[x[4]]==-H*H/T-H*KK*c/(16*T*d)+f*c*c/(1024*d*d)
 # The existing block-swap S has p'=p,m'=-m,z'=-x7/h,v'=-v.
 zp=-values[x[7]]/H;vp=-V
 ep=vp+KK*KK/T;dp=KK*P*zp+M*vp-2*KK*KK
 ap=T*zp-KK;cp=32*(P*vp+M*H*zp)+KK*(1+16*P*M)
 assert ep==-f and dp==-S*T*e*f/(16*H*d)
 assert ap==-T*f*c/(32*H*d) and cp==-2*T*f*a/d
 # f=0: FD11 fixes x2 and x7. Only x4 remains, so shift it by xi=V.
 vf=KK*KK/T;free,mat0,e0,f0,d0,a0,c0,gs0=construct(Z,vf);assert not f0
 free[x[4]]=free[x[4]]+V;L=M/(KK*P)
 free[x[3]]=L*(free[x[4]]-H*free[x[5]]-H*T)+free[x[7]]/KK
 free[x[0]]=L*(free[x[3]]-H*free[x[1]])+(free[x[5]]-M)/KK
 b=B[4,:];Q=D-b.T*D[1,:]-D[:,1]*b+D[1,1]*b.T*b
 quotients={}
 for i in range(6):
  for j in range(i,6):
   value=polynomial_value(Q[i,j],free)
   if value:
    coefficient=value/V
    assert all(mon[3]==0 for poly in [coefficient.n,coefficient.d] for mon in poly.to_dict())
    quotients[i,j]=coefficient
 loc=linear_for([P,S,T,H,KK,e0,d0])
 ratio=quotients[4,4]/(M*M*(Z+KK/T));assert loc.isunit(ratio)
 zero=K.zero
 q_m0=substitute(quotients[0,3],1,zero);d_m0=substitute(d0,1,zero)
 assert q_m0==-4096*d_m0
 q_zminus=substitute(quotients[4,5],2,-KK/T)
 assert q_zminus==-4*M/P
 # These three cases cover every base point; all computations are exact.
 report={'status':'PASS','scope':'All decomposable four-cross both-external candidates with p=s+t!=0 and e*d!=0, including f=0.',
 'complete_atlas':'The polynomially extended family197 gives every candidate uniquely; no vertical candidate components at f=0 are missed on e*d!=0.',
 'f_zero_uniqueness':{'remaining_variable':'xi=x4-x4_extended','every_Schur_entry_linear_in_xi':True,'Q44_over_xi':'unit*m^2*(z+k/t)','unit_ratio':str(ratio),'m_zero_identity':'Q03/xi=-4096*d','z_minus_k_over_t_identity':'Q45/xi=-4*m/p','coverage':'m=0; m!=0,z+k/t!=0; m!=0,z=-k/t.'},
 'affine_coordinates':{'A':'s*z-k','C':'32*(p*v-m*h*z)+k*(1-16*p*m)','J':'-C/32','e':'(s*C+32*m*h*A)/(32*p*s)','d':'(2*t*A-m*C)/(32*p)','A_inverse':'s*(d+m*e)/(p*k)','C_inverse':'2*(s*t*e-16*m*h*d)/(p*k)','z_inverse':'(A+k)/s','v_inverse':'e-k^2/s'},
 'simple_mixed_coefficients':{'x2':'1/s+A*(A+2*k)/(s^2*e)','x7':'-h*k/t+f*C/(32*d)','x4':'-h^2/t-h*k*C/(16*t*d)+f*C^2/(1024*d^2)'},
 'fiber':'Over every admissible p,m, the e*d candidate chart is exactly (Gm)^2 with coordinates e,d.',
 'block_swap_transition':{'p':'p','m':'-m','z':'-x7/h','v':'-v','e':'-f','d':'-s*t*e*f/(16*h*d)','A':'-t*f*C/(32*h*d)','C':'-2*t*f*A/d','domain':'The block-swap image stays in e*d!=0 iff f!=0.'},
 'axis_boundaries':'A=0 means d=-m*e; C=0 means s*t*e=16*m*h*d. Hence neither occurs at m=0 in this chart.',
 'limitations':['The e=0 or d=0 candidates remain outside this atlas.','AS regularity at A*C=0 remains unproved by this verifier.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_decomposable_ed_atlas_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete e*d candidate atlas, f=0 uniqueness and affine factor coordinates',flush=True)
if __name__=='__main__':main()
