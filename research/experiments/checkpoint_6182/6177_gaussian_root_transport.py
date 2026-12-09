from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('x','y','t','zeta'));x,y,t,zz=ctx.gens();one=ctx.constant(1);zero=ctx.constant(0)
def red(p):
 d={}
 for ex,c in p.to_dict().items():
  r=int(ex[3])%3
  for j,v in ([(r,c)]if r<2 else[(0,-c),(1,-c)]):
   e=tuple(ex[:3])+(j,);d[e]=d.get(e,0)+v
 return ctx.from_dict(d)
assert red(zz**3)==one and not red(zz**2+zz+1)
def symmetric_frame(X,Y,T):
 A=[[zero]*6 for _ in range(16)]
 entries=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,X),(2,Y/2),(8,Y/2),(6,T/2),(9,T/2)]]
 for j,es in enumerate(entries):
  for at,c in es:A[at][j]=c
 return A
A=symmetric_frame(x,y,t);B=symmetric_frame(red(zz**2*x),zz*y,t);weights=[0,2,2,1];factors=[zz**2,zz,one,one,zz**2,zz];checks=0
for w in range(16):
 for j in range(6):assert not red(zz**(weights[w//4]+weights[w%4])*A[w][j]-factors[j]*B[w][j]);checks+=1
altchecks=0
for aa,bb in itertools.combinations(range(4),2):
 factor=zz**(weights[aa]+weights[bb])
 for w in range(16):
  entry=int(w==4*aa+bb)-int(w==4*bb+aa)
  assert not red(zz**(weights[w//4]+weights[w%4])*entry-factor*entry);altchecks+=1
prod=one
for v in factors:prod=red(prod*v)
assert prod==one
# The t sign change also acts diagonally and preserves each symmetric column.
C=symmetric_frame(x,y,-t);diag=[1,-1,1,-1];tscales=[-1,-1,1,-1,1,1]
for w in range(16):
 for j in range(6):assert diag[w//4]*diag[w%4]*A[w][j]==tscales[j]*C[w][j]
out={'status':'PASS_ALL_CUBE_ROOT_CHOICES_AND_T_SIGNS_TRANSPORT_BY_EXACT_DIAGONAL_GENERATOR_CHANGES','cube_root_diagonal_exponents':weights,'symmetric_frame_identity_entries':checks,'alternating_frame_identity_entries':altchecks,'symmetric_frame_diagonal_factors':list(map(str,factors)),'selected_P_six_frame_scale_product':'1','coefficient_transport':'r->zeta*r, x->zeta²*x,y->zeta*y,t->t,k=r³ unchanged,zeta²+zeta+1=0','rank_and_selected_Punit_preserved_by_diagonal_congruence':True,'t_sign_diagonal':[1,-1,1,-1],'both_scalar_Nakayama_signs_commute_with_diagonal':True,'scope':'FullglobalN kernel chart completeness is a frozen parent input; natural tensor change transports it because displayed symmetric/alternating frames transform diagonally. All r³=k roots from r=-k whenk²=-1, and both t roots covered.','seconds':time.monotonic()-st}
Path('work/6177_gaussian_root_transport.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
