"""Exclude every AS-regular candidate in S3_bcd, Ulast=(b+c)d."""
from pathlib import Path
import json,time
import sympy as s
import verify_cy_one_commutator_shared_tangent_product_complete as prev
from verify_cy_one_commutator_rankfour_projections import CASES
from verify_cy_three_commutators_reduction import tensor_quad
from exact_multivariate_hilbert import FractionField,hilbert
from exact_precancelled_fractions import enable
x,g,A,C,J,Km=prev.x,prev.g,prev.A,prev.C,prev.J,prev.Km
r,z,t,w,m=s.symbols('r z t w m');zero=prev.zero
U=s.Matrix.hstack(*map(tensor_quad,CASES['S3_bcd']));B=prev.B.copy()
B[1,5]=x[11]-x[13];B[2,4]=x[11]-x[13];B[2,5]=-x[13];B[3,5]=-x[14]
B[4,:]=s.Matrix([[x[13],x[13],0,x[14],x[15],x[15]]])
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)
E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T

def schur(values):
 T=s.Matrix.hstack(*B[4,:].subs(values).nullspace());return (T.T*D.subs(values)*T).applyfunc(s.expand)
def relations(values,pivot):
 R=U[:,:4]+Km*B[:4,:].T*A[:4,:4].inv()
 return R.row_join(Km*B[4,:].T).row_join(U[:,4]+Km*D[:,pivot]).subs(values,simultaneous=True).applyfunc(s.cancel)
def basis(polys,variables):return s.groebner(list(polys),*variables,order='grevlex',domain=s.QQ)
def obstruction(name,values,pivot,variables,expected,gaussian=False):
 assert schur({a:values[a] for a in x[13:]}).subs(values,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 R=relations(values,pivot);K=s.QQ_I.frac_field(*variables) if gaussian else FractionField(variables)
 rels=[[(i//4,i%4,K.from_sympy(R[i,j])) for i in range(16) if R[i,j]] for j in range(6)]
 dims,steps=hilbert(rels,K,len(expected)-1);assert dims==expected
 return {'name':name,'values':{str(a):str(b) for a,b in values.items()},'field':('QQ(i)' if gaussian else 'QQ')+str(list(map(str,variables))),
  'dimensions':dims,'steps':steps,'uniformity':'Every larger minor of the original degree relation matrix vanishes identically; hence the last dimension is a lower bound at every allowed specialization.'}

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();enable();bounds=[];audits=[]
 cert=json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())
 entry=next(c for c in cert['candidates'] if c['name']=='S3_bcd')
 ker=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,col))) for col in entry['mixed_kernel_columns']]);assert s.Matrix(5,6,ker*s.Matrix(x))==B
 # Full marked action on the actual commutator line, including its
 # symmetric normalization factor. This certifies the four support orbits.
 rho,sigma,delta,P,V=s.symbols('rho sigma delta P V',nonzero=True)
 N=s.diag(rho,sigma,sigma,delta);N[0,1]=P;N[0,2]=-P;N[0,3]=V
 actual=s.kronecker_product(N,N)*Km*B[4,:].T*delta/(rho*rho*sigma)
 out=actual[[1,2,3,6,7,11],:]
 alpha=delta*(rho*x[13]+P*x[14]-V*x[15])/(rho*rho)
 beta=sigma*delta*x[14]/(rho*rho);chi=delta*delta*x[15]/(rho*rho)
 assert (out-s.Matrix([alpha,alpha,0,beta,chi,chi])).applyfunc(s.cancel)==s.zeros(6,1)
 # a(b+c) cannot occur at all: x11=1 and2(x11-1)^2+2=0.
 vals={x[13]:1,x[14]:0,x[15]:0};Q=schur(vals)
 assert 4-4*x[11] in list(Q) and 2*x[11]**2-4*x[11]+4 in list(Q)
 # (b+c)d: x11=0, then either nonzero x5 or nonzero x8 contradicts
 # the constant1/8 equation. Both saturations are over QQ, not a generic
 # coefficient field. The actual symmetric and antisymmetric products remain.
 vals={x[13]:0,x[14]:0,x[15]:1};Q=schur(vals);assert -4*x[11]**2 in list(Q);Y=s.symbols('Y')
 for j in [x[5],x[8]]:
  GB=basis(list(Q.subs(x[11],0))+[Y*j-1],[Y,g,*x[:11],x[12]]);assert list(GB)==[1]
 assert g in list(Q.subs({x[11]:0,x[5]:0,x[8]:0}))
 rr=relations({**vals,x[11]:0,x[5]:0,x[8]:0,g:0},4)
 assert rr[:,4]==Km[:,4]+Km[:,5] and rr[:,5]==U[:,4]
 audits.append({'branch':'ld','x11_squared':0,'x5_nonzero_saturation':['1'],'x8_nonzero_saturation':['1'],'conclusion':'gamma=x5=x8=x11=0, actual ld and dl give a rank-one two-cycle, l=b+c.'})
 # bc: all coefficients reduce to the same two rational charts as212.
 vals={x[13]:0,x[14]:1,x[15]:0};Q=schur(vals);GB=basis(Q,[g,*x[:13]])
 assert all(GB.reduce(f)[1]==0 for f in [g*g,x[1]**2,x[11]**2,x[0]-x[1],x[2],x[5],x[8]])
 for name,extra in [('hyperbolic',{x[3]:r,x[7]:-1/(16*r)}),('diagonal',{x[4]:r,x[6]:-1/(16*r)})]:
  values={**zero,**extra,g:0,x[9]:z,x[10]:t,x[12]:w,x[14]:1}
  bounds.append(obstruction('bc_'+name,values,3,[r,z,t,w],[1,4,10,22]))
 audits.append({'branch':'bc','basis':list(map(str,GB)),'remaining_equations':'x3*x6=x4*x7=0; x3*x7+x4*x6=-1/16; x9,x10,x12 arbitrary.'})
 # bc+ld: the unique shear normalization is valid on the whole cyclic
 # coefficient space, so no candidate is lost before taking its Schur ideal.
 vals={x[13]:0,x[14]:1,x[15]:1};p=s.symbols('p');N=s.eye(4);N[0,1]=p;N[0,2]=-p;N[0,3]=p
 T=s.kronecker_product(N,N);ids=list(E.T.rref()[1]);left=E[ids,:].inv()
 image=left*(T*F.subs(vals)*T.T)[ids,ids]*left.T;assert s.expand(image[3,7]-x[11]-2*p)==0
 Q=schur(vals);GB=basis(list(Q)+[x[11]],[g,*x[:13]])
 targets=[g,x[0],x[1],x[2],x[5],x[8],x[9],x[10],x[11],x[4]-x[6],x[3]*x[6],x[6]*x[7],x[3]*x[7]+x[6]**2+s.Rational(1,16)]
 assert all(GB.reduce(f)[1]==0 for f in targets)
 for label,extra,variables,gaussian,last in [('hyperbolic',{x[3]:r,x[7]:-1/(16*r)},[r,m],False,57),
  ('plus',{x[4]:s.I/4,x[6]:s.I/4},[m],True,60),('minus',{x[4]:-s.I/4,x[6]:-s.I/4},[m],True,60)]:
  values={**zero,**extra,g:0,x[12]:m,x[14]:1,x[15]:1}
  bounds.append(obstruction('bc_ld_'+label,values,3,variables,[1,4,10,20,35,last],gaussian))
 audits.append({'branch':'bc+ld','universal_shear':'b->b+p*a,c->c-p*a,d->d+p*a, x11->x11+2p','normalized_basis':list(map(str,GB))})
 report={'status':'PASS','scope':'Complete exclusion: no AS-regular object has marked projection S3_bcd.',
  'projection':['a^2','a*b','a*c','b*c','(b+c)*d'],'mixed_matrix':str(B),
  'full_stabilizer':'a->r*a,b->p*a+s*b,c->-p*a+s*c,d->V*a+delta*d, r*s*delta!=0, and its b/c interchange.',
  'last_row_action':'(alpha,beta,chi)->(delta*(r*alpha+p*beta-V*chi)/r^2,s*delta*beta/r^2,delta^2*chi/r^2)',
  'complete_commutator_orbits':['a(b+c)','(b+c)d','bc','bc+(b+c)d'],'candidate_audits':audits,'uniform_obstructions':bounds,
  'completed_marked_rankfour_projections':'14 of16','elapsed_seconds':time.monotonic()-start,
  'limitations':['Two remaining shared-Segre rank-four projections and other global strata are open.','Independent audit and novelty search remain incomplete.']}
 (root/'certificates/cy_one_commutator_shared_sum_product_exclusion_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete S3_bcd exclusion; fourteen of sixteen marked projections complete',flush=True)
if __name__=='__main__':main()
