"""Complete S3_bd_c2: one two-parameter PBW family, no residual identifications.

The discarded zero-volume bd charts agree with polynomial growth through
fourth degree but fail in degree5; exact generic ranks exclude all their points.
"""
from pathlib import Path
from itertools import permutations
import json,time
import sympy as s
import verify_cy_one_commutator_shared_tangent_product_complete as prev
from verify_cy_one_commutator_rankfour_projections import CASES
from verify_cy_three_commutators_reduction import tensor_quad
from verify_cy_two_commutators_disjoint_segre import PBW_check
from exact_multivariate_hilbert import FractionField,hilbert
from exact_precancelled_fractions import enable
x,g,A,C,J,Km=prev.x,prev.g,prev.A,prev.C,prev.J,prev.Km
u,z,p,t,v,r,w,lam=prev.u,prev.z,prev.p,prev.t,prev.v,prev.r,prev.w,prev.lam
h,m=s.symbols('h m');zero=prev.zero
U=s.Matrix.hstack(*map(tensor_quad,CASES['S3_bd_c2']));B=prev.B.copy();B[2,3]=x[10]-2*x[13];B[3,5]=2*x[15]
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)
E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T
ab_atlas={**zero,x[0]:u,x[1]:-t*(g+4*t)*z/8,x[2]:-t*(g+4*t)/8,x[3]:v,x[4]:t*z,x[5]:t,x[7]:-(g+4*t)/2,x[9]:z,x[10]:4,x[12]:-4/t,x[13]:1}
normal={**zero,g:1,x[0]:lam,x[2]:-h*(1+4*h)/8,x[5]:h,x[7]:-(1+4*h)/2,x[10]:4,x[12]:-4/h,x[13]:1}

def schur(values):
 T=s.Matrix.hstack(*B[4,:].subs(values).nullspace());return (T.T*D.subs(values)*T).applyfunc(s.expand)
def relations(values,pivot):
 R=U[:,:4]+Km*B[:4,:].T*A[:4,:4].inv()
 return R.row_join(Km*B[4,:].T).row_join(U[:,4]+Km*D[:,pivot]).subs(values,simultaneous=True).applyfunc(s.cancel)
def basis(polys,variables):return s.groebner(list(polys),*variables,order='grevlex',domain=s.QQ)
def action(values,N,eta=1):
 ids=list(E.T.rref()[1]);left=E[ids,:].inv();T=s.kronecker_product(N,N)
 return (left*(T*F.subs(values,simultaneous=True)*T.T)[ids,ids]*left.T/eta).applyfunc(s.cancel)
def matrix_of(values):return A.row_join(B).col_join(B.T.row_join(C+g*J)).subs(values,simultaneous=True)
def check_image(values,N,target,eta=1):assert (action(values,N,eta)-matrix_of(target)).applyfunc(s.cancel)==s.zeros(11)
def obstruction(name,values,pivot,variables,expected,gaussian=False):
 fixed={a:values[a] for a in x[13:]};assert schur(fixed).subs(values,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 RR=relations(values,pivot);K=s.QQ_I.frac_field(*variables) if gaussian else FractionField(variables)
 rels=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)]
 dims,steps=hilbert(rels,K,len(expected)-1);assert dims==expected
 return {'name':name,'values':{str(a):str(b) for a,b in values.items()},'field':('QQ(i)' if gaussian else 'QQ')+str(list(map(str,variables))),
  'dimensions':dims,'steps':steps,'uniformity':'All larger minors of the original degree relation matrix vanish identically, so the last dimension is a lower bound at every allowed specialization.'}

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable();bounds=[];audits=[]
 cert=json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())
 entry=next(c for c in cert['candidates'] if c['name']=='S3_bd_c2')
 ker=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,col))) for col in entry['mixed_kernel_columns']]);assert s.Matrix(5,6,ker*s.Matrix(x))==B
 for a in range(4):
  for b in range(4):
   for c in range(4):
    for d in range(4):assert s.expand(F[4*a+b,4*c+d]+F[4*d+a,4*b+c])==0
  for other in [(b,c,d) for b in range(4) for c in range(b+1,4) for d in range(c+1,4)]:
   total=sum((-1)**sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))*F[4*a+perm[0],4*perm[1]+perm[2]] for perm in permutations(other))
   assert s.expand(total-(6*g*(-1)**a if a not in other else 0))==0
 # bd: normalize x11 on the full cyclic coefficient space, before Schur.
 fixed={x[13]:0,x[14]:0,x[15]:1};q,V,Z=s.symbols('q V Z');N=s.eye(4);N[0,2]=q
 image=action(fixed,N);assert s.expand(image[3,7]-x[11]-2*q)==0
 Q=schur(fixed);Y=s.symbols('Y');variables=[g,*x[:13]]
 Gzero=basis(list(Q)+[x[11],g],variables)
 targets=[g,x[0],x[1],x[2],x[5],x[8],x[9],x[10],x[11],x[4]-x[6],x[3]*x[6],x[6]*x[7],x[3]*x[7]+x[6]**2+s.Rational(1,16)]
 assert all(Gzero.reduce(f)[1]==0 for f in targets)
 for label,extra,vs,gaussian,last in [('hyperbolic',{x[3]:r,x[7]:-1/(16*r)},[r,m],False,57),
   ('plus',{x[4]:s.I/4,x[6]:s.I/4},[m],True,60),('minus',{x[4]:-s.I/4,x[6]:-s.I/4},[m],True,60)]:
  vals={**zero,**extra,g:0,x[12]:m,x[15]:1}
  bounds.append(obstruction('bd_zero_volume_'+label,vals,4,vs,[1,4,10,20,35,last],gaussian))
 Gn=basis(list(Q)+[x[11],Y*g-1],[Y,*variables])
 targets=[x[1],x[2],x[4],x[6],x[7],x[8],x[9],x[11],4*x[0]-g,4*g*x[10]-1,x[5]+2*g*g,x[3]-g*g*x[12]]
 assert all(Gn.reduce(f)[1]==0 for f in targets)
 vals={**zero,x[0]:g/4,x[3]:g*g*m,x[5]:-2*g*g,x[10]:1/(4*g),x[12]:m,x[15]:1}
 bounds.append(obstruction('bd_nonzero_volume',vals,4,[g,m],[1,4,10,21]))
 audits.append({'branch':'bd','universal_shear':'c->c+q*a, x11->x11+2q','zero_volume_basis':list(map(str,Gzero)),'nonzero_volume_saturated_basis':list(map(str,Gn))})
 # bc has the same exhaustive coefficient atlas as212, but its actual
 # relation space is changed, so both Hilbert obstructions are recomputed.
 fixed={x[13]:0,x[14]:1,x[15]:0};assert schur(fixed)==prev.schur(fixed)
 for name,extra in [('hyperbolic',{x[3]:r,x[7]:-1/(16*r)}),('diagonal',{x[4]:r,x[6]:-1/(16*r)})]:
  vals={**zero,**extra,g:0,x[9]:z,x[10]:t,x[12]:w,x[14]:1}
  bounds.append(obstruction('bc_'+name,vals,3,[r,z,t,w],[1,4,10,22]))
 # ab gamma0: the quotient on c,d is precisely k<c,d>/(c^2).
 fixed={x[13]:1,x[14]:0,x[15]:0};Q=schur(fixed);assert -4*x[11] in list(Q)
 GB=basis(Q,variables);assert GB.reduce(x[8])[1]==0 and GB.reduce(x[11])[1]==0
 rr=relations({**fixed,g:0,x[8]:0,x[11]:0},0)
 assert rr[[11,14,15],:]==s.zeros(3,6) and rr[10,:]==s.Matrix([[0,0,0,0,0,1]])
 Gn=basis(list(Q)+[Y*g-1],[Y,*variables])
 targets=[x[6],x[8],x[11],x[10]-4,x[12]*x[5]+4,x[4]-x[5]*x[9],x[1]-x[2]*x[9],
  8*x[2]+x[5]*(g+4*x[5]),2*x[7]+g+4*x[5]]
 assert all(Gn.reduce(f)[1]==0 for f in targets)
 assert Q.subs(ab_atlas,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 audits.append({'branch':'ab','basis':list(map(str,GB)),'nonzero_volume_saturated_basis':list(map(str,Gn)),'atlas':{str(a):str(b) for a,b in ab_atlas.items()},'domain':'gamma*t!=0; u,v,z arbitrary. gamma+4t is allowed to vanish.'})
 print('ALL THREE ORBITS, DEGREE5 BOUNDARIES AND CANDIDATE ATLAS PASS',flush=True)
 # Complete transformations: lambda=u+t*v/4 and h=t/gamma survive.
 N=s.eye(4);N[0,2]=q;N[0,3]=V;N[2,3]=Z
 target={**ab_atlas,x[0]:u-q*q-t*(V+q*z)/2,x[3]:v+2*V+2*q*z+4*q*q/t,x[9]:z+Z+4*q/t}
 target[x[4]]=t*target[x[9]];target[x[1]]=-t*(g+4*t)*target[x[9]]/8
 check_image(ab_atlas,N,target)
 assert s.cancel(target[x[0]]+t*target[x[3]]/4-u-t*v/4)==0
 rho=s.symbols('rho',nonzero=True);diag=s.diag(rho,1,rho,rho*rho)
 target={key:s.cancel(s.sympify(value).subs({g:rho*g,t:rho*t,v:v/rho,z:z/rho},simultaneous=True)) for key,value in ab_atlas.items()};target[g]=rho*g
 check_image(ab_atlas,diag,target,rho**3)
 RR=relations(normal,0);FF=F.subs(normal,simultaneous=True);pbw=PBW_check(RR,[0,1,2,3]);assert RR[[4,8,12,9,13,14],:].det()==-4
 for rule in pbw['rules'].values():
  for coeff in rule.values():
   for f,n in s.factor_list(s.fraction(s.cancel(s.sympify(coeff)))[1],h,lam)[1]:assert s.Poly(f,h,lam).monic().as_expr()==h
 H=s.diag(A[:4,:4],s.Matrix([[0,1],[1,0]]));assert H.det()==-s.Rational(1,16)
 assert (RR*H*RR.T-FF).applyfunc(s.cancel)==s.zeros(16)
 Aut=N.subs({V:-2*q*q/h,Z:-4*q/h});check_image(normal,Aut,normal)
 print('UNIFORM PBW/FROBENIUS AND ALL FULL ISOMORPHISMS PASS',flush=True)
 report={'status':'PASS','scope':'Complete S3_bd_c2: one two-parameter family, h!=0 and lambda arbitrary, with no parameter identifications.',
  'projection':['a^2','a*b','a*c','b*c','b*d+c^2'],'mixed_matrix':str(B),'candidate_audits':audits,'uniform_obstructions':bounds,
  'regular_normal_form':{str(a):str(b) for a,b in normal.items()},'PBW':pbw,'PBW_leading_minor':'-4','PBW_denominator_factors':['h'],
  'Frobenius':'Triple alternation6*gamma*volume, gamma1, rank4 first flattening, middle pairing determinant-1/16 and PBW dual Hilbert14641.',
  'orbit_invariants':{'h':'x5/gamma','lambda':'x0+x5*x3/4 after the nonzero-volume atlas; unchanged by every allowed unipotent and diagonal action.'},
  'full_isomorphisms':'(h,lambda)=(h_prime,lambda_prime), with h!=0. In particular h=-1/4 is included without any extra restriction.',
  'automorphisms':'common scalar times [[1,0,q,-2q^2/h],[0,1,0,0],[0,0,1,-4q/h],[0,0,0,1]]; all points have Aut_gr=Gm x Ga.',
  'completed_marked_rankfour_projections':'13 of16','elapsed_seconds':time.monotonic()-start,
  'limitations':['Three remaining shared-Segre rank-four projections and other global strata are open.','Independent audit and novelty search remain incomplete.']}
 (root/'certificates/cy_one_commutator_shared_tangent_square_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete S3_bd_c2; one two-parameter family, thirteen of sixteen marked projections complete',flush=True)
if __name__=='__main__':main()
