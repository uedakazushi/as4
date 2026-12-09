"""Exclude the entire s=0 chart with both lower cross entries and nonzero cd coefficient."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_square_split_lower_single import eqs,R
from verify_cy_one_commutator_square_split_transverse import x,g,F
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank
from verify_x_full22 import exact_hilbert_from_coefficients
vv,kk,ee,tt,uu=s.symbols('vv kk ee tt uu')
def generic():
 return {x[0]:(6*g**4-g**3-2*ee)/(2*g**6),x[1]:(-12*g**4+g**3+4*ee)/(4*g**4),x[2]:(g**4-ee)/g**2,x[3]:0,x[4]:(-8*g**4+g**3+2*ee)/(2*g**4),x[5]:0,x[6]:0,x[7]:(8*g**4-g**3-4*ee)/(4*g**2),x[8]:ee,x[9]:0,x[10]:0,x[11]:0,x[12]:1,x[13]:-g*g,x[14]:1}
def surface():
 return {x[0]:32*(tt+1)**2*uu-64*(tt+1),x[1]:tt-1-(tt*tt-1)*uu/2,x[2]:(tt-1)**2*uu/128-(tt-1)/64,x[3]:0,x[4]:tt,x[5]:0,x[6]:0,x[7]:-tt/64,x[8]:tt/4096,x[9]:0,x[10]:0,x[11]:0,x[12]:1,x[13]:-s.Rational(1,64),x[14]:1,g:s.Rational(1,8)}
def imaginary():
 return {x[0]:-262144*ee-64,x[1]:4096*ee+1,x[2]:-64*ee-s.Rational(3,64),x[3]:-32768*s.I*ee-8*s.I,x[4]:4096*ee,x[5]:512*s.I*ee+s.I/8,x[6]:-8*s.I*ee-s.I/512,x[7]:-64*ee,x[8]:ee,x[9]:0,x[10]:0,x[11]:s.I/4,x[12]:1,x[13]:-s.Rational(1,64),x[14]:1,g:s.Rational(1,8)}
def exact_growth(RT,K,last):
 relations=[[(i//4,i%4,K.from_sympy(RT[i,j])) for i in range(16) if RT[i,j]] for j in range(6)]
 dims,stages=exact_hilbert_from_coefficients(relations,K,last)
 return {'coefficient_field':str(K),'dimensions':dims,'stages':stages,'full_last_matrix_shape':[(last-1)*6*4**(last-2),4**last],'full_last_generic_rank':4**last-dims[-1],'uniform_last_dimension_lower_bound':dims[-1]}
def main():
 root=Path(__file__).resolve().parents[1]
 base={x[9]:0,x[10]:0,x[11]:vv,x[12]:1,x[13]:kk,x[14]:1}
 G0=s.groebner(list(eqs(base)),*x[:9],g,vv,kk,domain=s.QQ,order='grevlex')
 cons=[g*g+kk,vv*(16*vv*vv+1),vv*(8*g-1),vv*(64*kk+1)]
 assert all(G0.reduce(z)[1]==0 for z in cons)
 GV=s.groebner(list(eqs({**base,x[11]:0,x[13]:-g*g,x[8]:ee})),*x[:8],g,ee,domain=s.QQ,order='grevlex')
 linear=[2*g**6*x[0]-6*g**4+g**3+2*ee,4*g**4*x[1]+12*g**4-g**3-4*ee,g*g*x[2]-g**4+ee,2*g**4*x[4]+8*g**4-g**3-2*ee,4*g*g*x[7]-8*g**4+g**3+4*ee]
 assert all(GV.reduce((8*g-1)*z)[1]==0 for z in linear)
 assert all(GV.reduce(z)[1]==0 for z in [x[3],x[5],x[6]])
 # Equal ideals on the remaining v=0,g=1/8 surface, without removing t=+/-1.
 special={**base,x[11]:0,x[13]:-s.Rational(1,64),g:s.Rational(1,8)}
 GS=s.groebner(list(eqs(special)),*x[:9],domain=s.QQ,order='grevlex')
 t=4096*x[8];a=x[0]/64;b=x[1]+1;c=64*x[2]
 simple=[x[3],x[5],x[6],x[4]-t,x[7]+t/64,(t-1)*a+(t+1)*(b-1),(t-1)*(b+1)+(t+1)*c]
 HS=s.groebner(simple,*x[:9],domain=s.QQ,order='grevlex')
 assert all(GS.reduce(z)[1]==0 for z in HS) and all(HS.reduce(z)[1]==0 for z in GS)
 assert s.Matrix([[tt-1,tt+1,0],[0,tt-1,tt+1],[1,2,1]]).det().expand()==4
 ns=surface();assert s.expand((ns[x[0]]/64+2*(ns[x[1]]+1)+64*ns[x[2]])/2-uu)==0
 GP=s.groebner(list(eqs({**base,x[11]:s.I/4,x[13]:-s.Rational(1,64),g:s.Rational(1,8)})),*x[:9],domain=s.QQ_I,order='grevlex')
 np=imaginary();assert all(GP.reduce(x[j]-s.sympify(np[x[j]]).subs(ee,x[8]))[1]==0 for j in range(8))
 for sub in [generic(),surface(),imaginary()]:assert eqs(sub).applyfunc(s.cancel)==s.zeros(6)
 # Actual anti-diagonal equivalence between the two imaginary branches.
 G=s.diag(s.Matrix([[1,16*s.I],[0,1]]),s.Matrix([[0,64],[s.Rational(1,64),0]]));T=s.kronecker_product(G,G);FF=F.subs(np)
 assert G.det()==-1
 assert (T*FF*T.T+FF.xreplace({s.I:-s.I}).subs(ee,-ee)).applyfunc(s.expand)==s.zeros(16)
 generic_growth=symbolic_relation_rank(R.subs(generic()).applyfunc(s.cancel),3,[g,ee]);assert generic_growth['uniform_dimension_lower_bound']==21
 # Rationalize the complex family after the bijective reparameterization e=i*z.
 z=s.symbols('z',real=True);H=s.diag(s.Matrix([[1,-8*s.I],[0,1]]),s.Matrix([[64,64*s.I],[1,-s.I]]));T=s.kronecker_product(H.inv(),H.inv())
 RT=(T*R.subs(np).subs(ee,s.I*z)).applyfunc(s.cancel)
 field=s.QQ_I.frac_field(z);M=DomainMatrix.from_Matrix(RT.T).convert_to(field);ref,piv=M.rref();RN=ref.to_Matrix().T
 assert all(s.simplify(s.im(v))==0 for v in RN)
 assert (RN*RT[list(piv),:]-RT).applyfunc(s.cancel)==s.zeros(16,6)
 assert DomainMatrix.from_Matrix(RT[list(piv),:]).convert_to(field).det()!=0
 im_growth=exact_growth(RN,s.QQ.frac_field(z),5);assert im_growth['dimensions']==[1,4,10,20,35,57]
 print('PASS: full s=0 reductions, global polynomial surface, generic exclusion and imaginary-family degree-five exclusion; verifying polynomial surface',flush=True)
 Gsurf=s.diag(s.diag(8,1),s.Matrix([[1,64],[1,-64]]));RTsurf=(s.kronecker_product(Gsurf,Gsurf)*R.subs(ns)).applyfunc(s.cancel)
 surface_field=s.QQ.frac_field(tt,uu);refsurf,pivsurf=DomainMatrix.from_Matrix(RTsurf.T).convert_to(surface_field).rref();RNsurf=refsurf.to_Matrix().T
 assert (RNsurf*RTsurf[list(pivsurf),:]-RTsurf).applyfunc(s.cancel)==s.zeros(16,6)
 assert DomainMatrix.from_Matrix(RTsurf[list(pivsurf),:]).convert_to(surface_field).det()!=0
 pp=s.symbols('pp');RNlinear=RNsurf.subs(uu,1/pp).applyfunc(s.cancel)
 assert all(s.Poly(v,tt,pp).total_degree()<=1 for v in RNlinear)
 surf_growth=exact_growth(RNlinear,s.QQ.frac_field(tt,pp),5);assert surf_growth['dimensions']==[1,4,10,20,35,57]
 surf_growth['original_parameter_field']='QQ(tt,uu) isomorphic via pp=1/uu; generic matrix rank unchanged, then extended to every point of the original polynomial surface.'
 surf_growth['generator_change']=str(Gsurf);surf_growth['linear_relation_matrix']=[[str(v) for v in RNlinear[:,j]] for j in range(6)]
 report={'status':'PASS','scope':'S4_12 both nonzero crossed lower entries, cd coefficient normalized to 1, ab coefficient zero.',
 'groebner_bases':{'full_s0':list(map(str,G0)),'v0':list(map(str,GV)),'isotropic_surface':list(map(str,GS)),'equivalent_surface_ideal':list(map(str,HS)),'positive_imaginary':list(map(str,GP))},
 'necessary_structural_conditions':list(map(str,cons)),'generic_equations_times_8gamma_minus_1':list(map(str,linear)),
 'normal_charts':{'generic':{str(k):str(v) for k,v in generic().items()},'whole_isotropic_surface':{str(k):str(v) for k,v in ns.items()},'imaginary':{str(k):str(v) for k,v in np.items()}},
 'global_surface_coordinates':'t=4096*x8, u=(x0/64+2*(x1+1)+64*x2)/2; coefficient determinant 4; no omitted t=+/-1 fibers.',
 'generic_growth':generic_growth,'isotropic_surface_growth':surf_growth,'imaginary_family_growth':im_growth,
 'complex_basis_change':str(H),'complex_reparameterization':'ee=I*z; use H inverse on generators; exact normalized relation matrix has coefficients in QQ(z).','complex_conjugate_branch':'Actual anti-diagonal GL(V) equivalence with e sent to -e, verified on full top.',
 'conclusion':'Every candidate excluded: A3>=21 or A5>=57 uniformly, including all boundary parameters.',
 'limitations':['The ab-nonzero t=1 both-bottom-entry chart remains in S4_12.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_square_split_lower_open_zero_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: entire ab-zero open-cd double-lower-entry chart excluded, including both imaginary branches and all surface boundaries',flush=True)

if __name__=='__main__':main()
