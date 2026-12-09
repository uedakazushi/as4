"""Exclude the entire shared-Segre projection U=<a^2,ab,ac,bc,d^2>.

Three actual-commutator orbits exhaust the candidate locus. Two are excluded
by actual square relations or a two-cycle of decomposable relations. The
remaining orbit has a complete rational atlas after square obstructions;
its zero-volume part has A4>=41 and its two nonzero-volume parts A3>=21.
"""
from pathlib import Path
import json,time
import sympy as s
from verify_cy_one_commutator_rankfour_projections import CASES
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as wedges,cyclic
from exact_multivariate_hilbert import FractionField,hilbert
from exact_precancelled_fractions import enable

x=s.symbols('x:16');g=s.symbols('g');u,z,p,t=s.symbols('u z p t')
U=s.Matrix.hstack(*map(tensor_quad,CASES['S3_d2']));Km=s.Matrix.hstack(*wedges)
A=s.zeros(5);A[0,3]=A[3,0]=s.Rational(1,2);A[1,2]=A[2,1]=-s.Rational(1,2)
B=s.Matrix([[x[0],x[1],x[2],(x[4]-x[6])/2,x[5]/2,x[8]/2],
 [x[3],x[4],x[5],-x[9],0,x[11]],[x[6],x[7],x[8],x[10],x[11],0],
 [x[9],x[10],x[11],x[12],0,0],[0,0,x[13],0,x[14],x[15]]])
C=s.zeros(6);C[0,1]=C[1,0]=s.Rational(1,8)
J=s.zeros(6);J[0,5]=J[5,0]=1;J[1,4]=J[4,1]=-1;J[2,3]=J[3,2]=1
D=(C+g*J-B[:4,:].T*A[:4,:4].inv()*B[:4,:]).applyfunc(s.expand)
E=U.row_join(Km);F=E*A.row_join(B).col_join(B.T.row_join(C+g*J))*E.T
graph=U[:,:4]+Km*B[:4,:].T*A[:4,:4].inv()
branches={'ad':{x[13]:1,x[14]:0,x[15]:0},'bd':{x[13]:0,x[14]:1,x[15]:0},'bd_cd':{x[13]:0,x[14]:1,x[15]:1}}

def schur(values):
 T=s.Matrix.hstack(*B[4,:].subs(values).nullspace())
 return (T.T*D.subs(values)*T).applyfunc(s.expand)
def relations(values,pivot):
 return graph.row_join(Km*B[4,:].T).row_join(U[:,4]+Km*D[:,pivot]).subs(values,simultaneous=True).applyfunc(s.cancel)
def entry_polys(matrix):return sorted(set(matrix)-{s.Integer(0)},key=str)
def assert_member(poly,polys,variables):
 G=s.groebner(polys,*variables,order='grevlex');assert G.reduce(poly)[1]==0
 return list(map(str,G))

def main():
 start=time.monotonic();root=Path(__file__).resolve().parents[1];enable()
 assert cyclic(s.Matrix(list(F)),1)==s.zeros(256,1)
 existing=json.loads((root/'certificates/cy_one_commutator_rankfour_projections_certificate.json').read_text())
 old=next(v for v in existing['candidates'] if v['name']=='S3_d2')
 kernel=s.Matrix.hstack(*[s.Matrix(list(map(s.sympify,col))) for col in old['mixed_kernel_columns']])
 assert s.Matrix(5,6,kernel*s.Matrix(x))==B and old['mixed_kernel_dimension']==16
 # Preserve the marked projection and its normalized SS relation.
 ar,bs,ct,ds,bb,cc=s.symbols('ar bs ct ds bb cc',nonzero=True)
 N=s.Matrix([[ar,bb,cc,0],[0,bs,0,0],[0,0,ct,0],[0,0,0,ds]])
 N2=s.kronecker_product(N,N);topSS=U*A*U.T
 assert (N2*topSS*N2.T-ar**2*bs*ct*topSS).applyfunc(s.expand)==s.zeros(16)
 assert (N2*U[:,4]-ds**2*U[:,4])==s.zeros(16,1)
 # The actual commutator is d wedge ell. Upper triangular changes and b/c
 # exchange give ell=a,b,b+c; nonzero diagonals also normalize its amplitude.
 bbrow=B[4,:];comm=Km*bbrow.T
 actual=(N2*comm).applyfunc(s.expand)
 target=Km*s.Matrix([0,0,ds*(ar*x[13]+bb*x[14]+cc*x[15]),0,ds*bs*x[14],ds*ct*x[15]])
 assert (actual-target).applyfunc(s.expand)==s.zeros(16,1)
 rank_reports=[]
 # ad: x11^2=0. Once x11=0, gamma^2 is a consequence of four displayed equations.
 Q=schur(branches['ad']);assert Q[3,4]==2*x[11]**2
 q=Q.subs(x[11],0);ad_g=assert_member(g*g,entry_polys(q),[g,*x[:11],x[12]])
 q=q.subs(g,0);products=[x[i]*x[j] for i in [9,10,12] for j in [5,8]]
 G=s.groebner(entry_polys(q),*x[:11],x[12],order='grevlex')
 assert all(G.reduce(v)[1]==0 for v in products)
 assert graph[:,0].subs({x[9]:0,x[10]:0,x[11]:0,x[12]:0})==s.eye(16)[:,0]
 val={**branches['ad'],g:0,x[5]:0,x[8]:0,x[11]:0};R0=relations(val,2)
 assert (R0[:,5]+x[2]*R0[:,0]-s.eye(16)[:,15]-x[2]*s.eye(16)[:,0]).applyfunc(s.expand)==s.zeros(16,1)
 assert R0[:,4]==Km[:,2]
 rank_reports.append({'branch':'ad','forced':'x11=gamma=0; x5*xj=x8*xj=0 for j9,10,12',
  'obstruction':'If x5 or x8 is nonzero, a^2 is an actual relation. Otherwise [a,d] and d^2+x2*a^2 are actual relations, giving a square or a two-cycle of rank-one relations.',
  'gamma_squared_basis_after_x11_zero':ad_g})
 # bd+cd: prove x5=x8=0 by separating their possible nonzero cases.
 Q=schur(branches['bd_cd']);assert -4*x[11]**2 in Q
 q=Q.subs(x[11],0);assert 4*x[5]*x[8] in q
 impossible=[]
 for nonzero,forced in [(x[5],{x[8]:0,x[12]:0,x[10]:0,x[9]:0,x[6]:0,x[7]:0,g:0}),
                        (x[8],{x[5]:0,x[12]:0,x[10]:0,x[9]:0,x[3]:0,x[4]:0,g:0})]:
  # Independent full saturation certifies every elementary implication used
  # to reach the constant 1/8; all variables remain polynomial variables.
  Y=s.Symbol('Y');G=s.groebner(entry_polys(q)+[Y*nonzero-1],Y,g,*[v for v in x[:13] if v!=x[11]],order='grevlex')
  assert list(G)==[1];assert s.Rational(1,8) in q.subs(forced)
  impossible.append(str(nonzero))
 val={**branches['bd_cd'],x[11]:0,x[5]:0,x[8]:0,g:0};q=schur(branches['bd_cd']).subs(val)
 G=s.groebner(entry_polys(q),*[v for v in x[:13] if v not in val],order='grevlex')
 assert all(G.reduce(x[2]*x[j])[1]==0 for j in [9,10,12])
 R0=relations({**val,x[2]:0},4);assert R0[:,5]==s.eye(16)[:,15]
 rank_reports.append({'branch':'bd_cd','forced':'x11=x5=x8=gamma=0; x2*xj=0 for j9,10,12',
  'saturated_impossible_nonzero_cases':impossible,'obstruction':'x2!=0 gives a^2; x2=0 gives d^2.'})
 print('TWO COMMUTATOR ORBITS EXCLUDED BY SQUARES OR TWO-CYCLE PASS',flush=True)
 # bd: x8!=0 is inconsistent. Remaining solutions split according to x11.
 Q=schur(branches['bd']);Y=s.Symbol('Y')
 G=s.groebner(entry_polys(Q)+[Y*x[8]-1],Y,g,*x[:13],order='grevlex');assert list(G)==[1]
 q=Q.subs(x[8],0)
 assert all(v in q or -v in q for v in [4*x[11]*x[2],2*x[11]*x[7],2*x[10]*x[11]])
 zero={**branches['bd'],g:0,x[8]:0,x[11]:0}
 R0=relations({**zero,x[5]:0},4);assert R0[:,5]==s.eye(16)[:,15]
 # For x5!=0 set u=x2/x5 and obtain x6=u*x9,x7=u*x10,x10=u*x12.
 substitution={**zero,x[2]:u*x[5],x[6]:u*x[9],x[7]:u*u*x[12],x[10]:u*x[12]}
 reduced=Q.subs(substitution,simultaneous=True).applyfunc(s.expand)
 P0=x[0]-u*x[3];P1=x[1]-u*x[4];P2=x[4]+u*x[9]
 necessary=[x[9]*P0,x[12]*P2,2*x[12]*P0+x[9]*P2,
            x[12]*(2*P1+u*P2),u*x[12]*P0+P1*x[9]-s.Rational(1,16)]
 G=s.groebner(entry_polys(reduced),u,*[x[j] for j in [0,1,3,4,5,9,12]],order='grevlex')
 assert all(G.reduce(v)[1]==0 for v in necessary)
 assert G.reduce(x[12])[1]==0
 zero_values=dict.fromkeys(x,s.Integer(0));zero_values.update({g:0,x[0]:u*p,x[1]:1/(16*z)-u*u*z,x[2]:u*t,x[3]:p,x[4]:-u*z,x[5]:t,x[6]:u*z,x[9]:z,x[14]:1})
 assert Q.subs(zero_values,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
 # x11!=0 forces x2=x7=x10=x1=x12=0, x4=-x6 and x6^2=1/16.
 nonzero_basic={x[8]:0,x[2]:0,x[7]:0,x[10]:0,x[1]:0,x[4]:-x[6],g:-2*x[11]*x[6]}
 assert s.expand(Q[0,1].subs(nonzero_basic)-(-2*x[6]**2+s.Rational(1,8)))==0
 assert 4*x[12]*x[6] in Q.subs(nonzero_basic)
 atlas=[]
 for name,values,variables,degree,expected in [('zero_volume',zero_values,[u,z,p,t],4,[1,4,10,20,41])]:
  RR=relations(values,4);field=FractionField(variables)
  rels=[[(i//4,i%4,field.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)]
  dims,steps=hilbert(rels,field,degree);assert dims==expected
  atlas.append({'name':name,'values':{str(k):str(v) for k,v in values.items()},'domain':'z*t!=0; u,p arbitrary',
                'field':'QQ(u,z,p,t)','dimensions':dims,'steps':steps,'uniform_obstruction':'dim A4>=41 at every allowed specialization'})
 for eps in [1,-1]:
  values=dict.fromkeys(x,s.Integer(0));values.update({x[0]:-t/(8*g),x[3]:eps*t*z/(2*g),x[4]:s.Rational(eps,4),x[5]:t,x[6]:-s.Rational(eps,4),x[9]:z,x[11]:2*eps*g,x[14]:1})
  assert Q.subs(values,simultaneous=True).applyfunc(s.cancel)==s.zeros(5)
  RR=relations(values,4);field=FractionField([g,t,z]);rels=[[(i//4,i%4,field.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)]
  dims,steps=hilbert(rels,field,3);assert dims==[1,4,10,21]
  atlas.append({'name':'nonzero_volume_'+str(eps),'values':{str(k):str(v) for k,v in values.items()},'domain':'gamma!=0; t,z arbitrary',
                'field':'QQ(gamma,t,z)','dimensions':dims,'steps':steps,'uniform_obstruction':'dim A3>=21 at every allowed specialization'})
 print('COMPLETE REMAINING ATLAS AND UNIFORM HILBERT OBSTRUCTIONS PASS',flush=True)
 report={'status':'PASS','scope':'No AS-regular algebra in the entire marked rank-four projection S3_d2.',
  'projection':['a^2','a*b','a*c','b*c','d^2'],'mixed_matrix':str(B),'coefficient_count':17,
  'commutator_orbits':['ad','bd','bd+cd'],'commutator_orbit_coverage':'The stabilizer fixes ka and kd, acts upper triangularly on the two shared factors, and permits b/c exchange. It sends every nonzero d-wedge-ell line to exactly one listed support.',
  'square_and_cycle_branches':rank_reports,'bd_x8_nonzero_saturation':'Groebner basis[1] over QQ with Y*x8-1',
  'bd_zero_volume_atlas_completeness':'If x5=0 then d^2. Otherwise u=x2/x5; the displayed five necessary equations force x12=0, then x9!=0, P0=P2=0, P1*x9=1/16.',
  'bd_nonzero_volume_atlas_completeness':'x11!=0 forces x2=x7=x10=x1=0, x4=-x6, x6^2=1/16, x12=0, and uniquely x0,x3. gamma=-2*x11*x6 is nonzero.',
  'remaining_atlas':atlas,'specialization_logic':'Use the original homogeneous relation matrix at degree3 or4. All one-larger-than-generic-rank minors vanish identically on the displayed localized polynomial parameter rings, so the lower Hilbert bound holds at every allowed point.',
  'completed_rankfour_marked_projections':7,'total_rankfour_marked_projections':16,'elapsed_seconds':time.monotonic()-start,
  'limitations':['Nine shared-Segre rank-four projections, other global strata, independent audit and novelty search remain incomplete.']}
 (root/'certificates/cy_one_commutator_shared_square_exclusion_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: entire S3_d2 excluded; seven of sixteen marked rank-four projections complete',flush=True)
if __name__=='__main__':main()
