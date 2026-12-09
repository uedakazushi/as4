"""Actual generator involution and exact univariate reciprocal pole covers.

No multivariable gcd inference. Positive QQ[z] Bezout is fully replayed.
Native100/40000bit;scalar1600/250000bit;integer24000/40000bit;
100000terms/1mproducts;120s/600s/2GiB remain unchanged.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n h u'));n,h,u=map(K,K.parameters);z,o=K.zero,K.one;vp=[z,o,-1/u,z];e=[h*u,z,-h*h*u-1/(h*u),o];up,hp=1/u,1/h;vprime=[z,o,-1/up,z];eprime=[hp*up,z,-hp*hp*up-1/(hp*up),o];J=lambda v:list(reversed(v));w=h*h*u+1/(h*u)
 assert J(vp)==[-q/u for q in vprime];assert[(J(e)[j]+w*vprime[j])/(h*u)for j in range(4)]==eprime
 # All symmetric quadratic tensors, in the actual original generator basis.
 def sym(i,j,c=o):
  out=[z]*16;out[4*i+j]+=c;out[4*j+i]+=c;return out
 def plus(*rows):return[sum(a,z)for a in zip(*rows)]
 U=[sym(0,1),sym(0,3),plus(sym(1,3),sym(0,0,-o)),sym(2,3),plus(sym(3,3),sym(0,2,-o)),plus(sym(1,1),sym(2,2),sym(0,0,n),sym(0,2,n),sym(1,2,u+1/u))]
 L=[[z]*6 for j in range(6)]
 for old,new,c in[(0,3,o),(1,1,o),(2,4,-o),(3,0,o),(4,2,-o),(5,5,o),(5,2,n),(5,4,n)]:L[new][old]=c
 for j in range(6):assert[U[j][4*(3-a)+(3-b)]for a in range(4)for b in range(4)]==[sum((L[k][j]*U[k][q]for k in range(6)),z)for q in range(16)]
 import itertools
 det=z
 for p in itertools.permutations(range(6)):
  term=K((-1)**sum(p[i]>p[j]for i in range(6)for j in range(i+1,6)))
  for i,j in enumerate(p):term*=L[i][j]
  det+=term
 assert det==1
 F=2*h*h*u*u-(h+1)*(u**4+1);Frec=2*hp*hp*up*up-(hp+1)*(up**4+1);assert h*h*u**4*Frec-F==(1-h*h)*(u*u+1)**2
 C=K.context;B=C.from_dict({(0,*m):fmpq(v)for m,v in __import__('flint').fmpq_mpoly('h^6*u^6 - 3*h^6*u^4 + h^5*u^6 + h^5*u^2 + h^4*u^6 + h^4*u^4 - h^3*u^6 - 3*h^3*u^4 + 3*h^3*u^2 + h^3 - h^2*u^2 - h^2 - h*u^4 - h + 3*u^2 - 1',__import__('flint').fmpq_mpoly_ctx.get(('h','u'))).to_dict().items()});BJ=C.from_dict({(0,6-m[1],6-m[2]):v for m,v in B.to_dict().items()});assert BJ==-B
 covers={};maxbits=0;maxdegree=0;products=0
 def bound(p):
  nonlocal maxbits,maxdegree
  maxdegree=max(maxdegree,int(p.degree()));assert p.degree()<=24000 and len(p.coeffs())<=100000
  for c in p.coeffs():
   b=max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());maxbits=max(maxbits,b);assert b<=40000
  return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def poly(q):
  dd={int(m[0]):fmpq(v)for m,v in q};return bound(fmpq_poly([dd.get(j,0)for j in range(max(dd,default=-1)+1)]))
 for curve in['linear_L','linear_A','quadratic_Mplus','quadratic_Mminus','quadratic_L','quadratic_N']:
  s=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_marker_curve_{curve}_source.json'));r=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_marker_curve_{curve}_P_integer_identity.json'));D=fmpq_poly([1]);unit=fmpq_poly(list(map(fmpq,s['allowed_unit_polynomial'])))
  for row in r['positive_original_Q_times_six_variables']:
   for c in row:
    assert not c['imag'];d=poly(c['den']);D=mul(D,d//D.gcd(d))
  DR=bound(fmpq_poly(list(reversed(D.coeffs()))));g,a,b=D.xgcd(DR);bound(g);bound(a);bound(b);assert bound(mul(a,D)+mul(b,DR))==g;sf=g//g.gcd(g.derivative());assert(sf//sf.gcd(unit)).degree()<=0
  covers[curve]={'actual_weight_denominator_lcm':list(map(str,D.coeffs())),'reciprocal_denominator':list(map(str,DR.coeffs())),'positive_QQ_Bezout_s':list(map(str,a.coeffs())),'positive_QQ_Bezout_t':list(map(str,b.coeffs())),'positive_QQ_Bezout_gcd':list(map(str,g.coeffs())),'exact_positive_Bezout_replay':True,'gcd_root_support_divides_actual_parameter_base_unit_support':True,'original_identity_all56_replay_exact':r['all56_original_coefficient_replays_exact_zero']}
 out={'status':'ACTUAL_GENERATOR_J_AND_ALL_CLOSED_RECIPROCAL_POLE_COVERS_FOR_SIX_RATIONAL_MINUS_I_CURVES','actual_original_generator_J_permutation':[3,2,1,0],'actual_J_symmetric_U_matrix_columns':[[encode(c)for c in row]for row in L],'actual_J_U_matrix_det':encode(det),'actual_J_nil_parent_marker_reciprocity':'u->1/u,h->1/h,n->n;Jv+=-u^-1*v+(1/u);(Je+(h2u+1/(hu))*v+(1/u))/(hu)=e_(1/h)(1/u)','all96_actual_symmetric_tensor_coefficients_exact':True,'all8_nil_parent_reciprocity_coefficients_exact':True,'quartic_reciprocal_unit_difference':encode((1-h*h)*(u*u+1)**2),'quartic_identity':'h2*u4*F(1/h,1/u)-F(h,u)=(1-h2)*(u2+1)^2;F=2h2u2-(h+1)(u4+1)','quadratic_six_six_factor_exact_reciprocal_sign':-1,'six_rational_curve_QQ_positive_Bezout_covers':covers,'integerclearing_max_degree':maxdegree,'integerclearing_max_coefficient_bits':maxbits,'integer_products':products,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_marker_reciprocal_pole_cover.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'degree/bits',maxdegree,maxbits,flush=True);return out


if __name__=='__main__':run()
