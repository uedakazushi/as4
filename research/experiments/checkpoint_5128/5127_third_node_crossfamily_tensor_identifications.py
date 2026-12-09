exec(open('work/5095_third_S_coordinate_and_even_Y_gcd.py').read().split('gcd=None')[0])
from first_I_tzero_resonant_quartic import build_candidate,original_tensors
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import NativeQuadraticFraction
import itertools
r=K.generator;alpha=3+2*r;delta=3-2*r
@functools.cache
def at1leaf(real,imag,den):
 def pp(ss):return sum((K(int(co.numerator))/int(co.denominator)for e,co in fmpq_mpoly(ss,B.context).to_dict().items()),K.zero)
 return(pp(real)+K(S.I)*pp(imag))/pp(den)
def evleaf(v):return at1leaf(str(v.real),str(v.imag),str(v.den))
def evK(v):return evleaf(v.a)+r*evleaf(v.b)
def run(Yval,sign):
 def evE(v):return evK(v.a)+Yval*evK(v.b)
 sq=evE(F.square)
 if sq:J=IteratedQuadraticAlgebra(K,sq);eta=J.generator
 else:J=K;eta=K.zero
 def evF(v):return J(evE(v.a))+eta*J(evE(v.b))
 ww=[evF(v)for v in W];cc=[[evF(v)for v in row]for row in C]
 model=build_candidate(Path('.'),K,delta,r);assert model['x']==K(7)and model['y']==K(7)
 if sign<0:
  assert not sq;target=original_tensors(model,K)[0]['tensor'];assert ww==target
  print('PASS_THIRD_X25_MINUS70R_EQUALS_FZERO_U_DELTA_CUBED_ALL256',time.monotonic()-st,flush=True)
  return
 fam=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'))
 def split(text):
  out={(2,0):K.zero,(1,0):K.zero,(0,2):K.zero,(0,0):K.zero}
  for(es,ef,eh,ey,et),co in fmpq_mpoly(text,qc).to_dict().items():
   if not et:out[(int(es),int(ef))]+=K(int(co.numerator))/int(co.denominator)*delta**int(eh)*7**int(ey)
  return[out[e]for e in[(2,0),(1,0),(0,2),(0,0)]]
 (a1,b1,c1,d1),(a2,b2,c2,d2)=[split(ss)for ss in fam['quadrics']];assert not d2
 A=a1*c2-a2*c1;BB=b1*c2-b2*c1;sother=-BB/A-model['V'][4];f2=((a2*b1-a1*b2)*sother+a2*d1)/A;assert f2==sq and cc[0][5]==J(sother)
 def evalp(text,names,values):
  ctx=fmpq_mpoly_ctx.get(tuple(names));out=J.zero
  for es,co in fmpq_mpoly(text,ctx).to_dict().items():
   v=J(int(co.numerator))/int(co.denominator)
   for j,e in enumerate(es):v*=values[j]**int(e)
   out+=v
  return out
 H=J(delta);ss=J(sother);yy=J(7);xx=J(7);aux=lambda text:evalp(text,['hh','v4','v5','x','y','t'],[H,ss,eta,xx,yy,J.zero]);den=aux(fam['auxiliary_denominator']);uu,gg,jj=[aux(q)/den for q in fam['auxiliary_numerators']];V=[J.zero]*12;V[4]=ss;V[5]=eta;V[7]=gg;V[9]=jj;V[11]=J.one;V[1]=2*H*((yy-2*H)*ss+uu);V[3]=(yy-2*H)*ss-2*uu;V[6]=-uu;V[8]=H*uu
 par=lambda text:evalp(text,['x','y','t'],[xx,yy,J.zero])
 for idx,row in zip(fam['linear_solved_coordinates'],fam['linear_rows']):
  co=[par(q)for q in row];V[idx]=-sum((co[j]*V[j]for j in range(12)if j!=idx),J.zero)/co[idx]
 ct=[[J.zero]*12 for _ in range(12)]
 for row,(i,j)in zip(fam['global_kernel_numerator'],itertools.combinations(range(12),2)):
  ct[i][j]=sum((par(q)*v for q,v in zip(row,V)if q!='0'),J.zero);ct[j][i]=-ct[i][j]
 assert ct==cc
 Z,O=J.zero,J.one;half=O/2;frame=[[Z]*12 for _ in range(16)]
 sym=[[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,xx),(2,yy/2),(8,yy/2)]]
 for col,entries in enumerate(sym):
  for row,co in entries:frame[row][col]=co
 for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=J(S.I);frame[4*j+i][col]=-J(S.I)
 LC=[[sum((frame[i][j]*ct[j][kk]for j in range(12)if frame[i][j]and ct[j][kk]),Z)for kk in range(12)]for i in range(16)]
 target=[sum((LC[i][kk]*frame[j][kk]for kk in range(12)if LC[i][kk]and frame[j][kk]),Z)for i in range(16)for j in range(16)];assert ww==target
 print('PASS_THIRD_X25_PLUS70R_EQUALS_OTHER_S_U_DELTA_CUBED_ALL256',time.monotonic()-st,flush=True)
run(-10*(r-1),-1);run(10*(r-1),1)
Path('work/5127_third_node_crossfamily_tensor_identifications.json').write_text(json.dumps({'status':'PASS_EXACT_TWO_THIRD_NODE_CROSSFAMILY_256_TENSOR_IDENTIFICATIONS','third_X25_minus70r':'fixed_fzero_r_plus_u=delta^3','third_X25_plus70r':'other_s_r_plus_u=delta^3','all256_tensor_equalities':True,'seconds':time.monotonic()-st,'full_crossfamily_exhaustion_proof_written':False},indent=2)+'\n')
