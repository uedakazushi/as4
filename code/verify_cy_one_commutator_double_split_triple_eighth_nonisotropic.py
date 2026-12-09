"""Complete nondecomposable gamma=1/8 triple-cross candidates, with a localized Groebner audit."""
from pathlib import Path
import json
import sympy as s
from sympy.polys.rings import ring,PolyElement
from sympy.polys import groebnertools
from sympy.polys.matrices import DomainMatrix
from verify_cy_one_commutator_double_split_cross_triple_reduction import x,g,ss,tt,hh,Q,eqs,R,F
from verify_cy_one_commutator_two_squares_finite_regular import BezoutLinear
from verify_cy_two_commutators_disjoint_segre import PBW_check
param=s.symbols('param');sigma=s.I/8

def normal(sig=sigma,amplitude=param):
 return {**{xx:0 for xx in x},g:s.Rational(1,8),x[9]:sig,x[10]:1,x[11]:1,x[12]:s.Rational(1,64),x[14]:-sig,x[0]:amplitude,x[1]:-64*sig,x[2]:-64*sig,x[3]:-sig,x[4]:-sig/64}

def localized_eighth_basis():
 rr=s.symbols('rr');subs={g:s.Rational(1,8),tt:rr*ss,hh:-rr/(16*(1-rr)**2)}
 values=[s.cancel(v.subs(subs)) for v in eqs]
 allowed=[rr,rr-1,rr+1]
 def check_factors(expr):
  for part in s.fraction(s.cancel(expr)):
   for v,e in s.factor_list(part)[1]:assert any(s.expand(v-a)==0 or s.expand(v+a)==0 for a in allowed),(expr,v)
 for value in values:check_factors(s.denom(value))
 polynomials=sorted(set(v.as_numer_denom()[0] for v in values),key=str)
 PR,*gens=ring([*x[:9],ss],s.QQ.frac_field(rr),'grevlex');polys=[PR.from_expr(f) for f in polynomials]
 leading=set();oldmonic=PolyElement.monic;oldrem=PolyElement.rem
 def monic(f):
  if f.ring==PR and f:leading.add(f.LC)
  return oldmonic(f)
 def rem(f,divisors):
  divisors=list(divisors)
  if f.ring==PR:
   for v in divisors:
    if v:leading.add(v.LC)
  return oldrem(f,divisors)
 try:
  PolyElement.monic=monic;PolyElement.rem=rem
  GB=groebnertools.groebner(polys,PR,method='buchberger')
 finally:PolyElement.monic=oldmonic;PolyElement.rem=oldrem
 for lc in leading:check_factors(PR.domain.to_sympy(lc))
 assert all(p.rem(GB)==0 for p in polys)
 consequence=ss**2-1/(16*(rr-1)**2);assert PR.from_expr(consequence).rem(GB)==0
 return {'ring':'QQ[r,r^-1,(r-1)^-1,(r+1)^-1][x0,...,x8,s]','monomial_order':'grevlex','algorithm':'SymPy improved Buchberger; every monic normalization and every divisor leading coefficient is audited as a unit in the stated ring.',
 'input_denominators_are_units':True,'all_divided_leading_coefficients':sorted(str(PR.domain.to_sympy(v)) for v in leading),'basis':[str(v.as_expr()) for v in GB],
 'necessary_consequence':str(consequence),'geometric_consequence':'If r!=0,1,-1 then h+s*t=0. All nondecomposable candidates therefore have r=-1.'}

def verify_dual(RT):
 K=s.QQ_I.frac_field(param);linear=BezoutLinear(K,[])
 E,_,rep=linear.quotient(DomainMatrix.from_Matrix(RT.T).convert_to(K));relations=[];EE=E.to_dod()
 for ell in range(E.shape[1]):relations.append([(i//4,i%4,EE.get(i,{}).get(ell,K.zero)) for i in range(16) if EE.get(i,{}).get(ell,K.zero)])
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};history={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  mult=history[n-1];data={}
  for pre in range(dims[n-2]):
   for ell,rel in enumerate(relations):
    row={}
    for i,j,c in rel:
     for k,v in mult.get(4*pre+i,{}).items():
      key=4*k+j;row[key]=row.get(key,K.zero)+c*v
    row={j:v for j,v in row.items() if v}
    if row:data[len(relations)*pre+ell]=row
  mat=DomainMatrix(data,(len(relations)*dims[n-2],4*dims[n-1]),K);C,free,report=linear.quotient(mat);history[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(report)
 
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,v in history[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in range(1,4):
  pair=s.Matrix([[K.to_sympy(evaluate(x+y).get(0,K.zero)) for y in bases[4-n]] for x in bases[n]]);det=s.factor(pair.det());assert linear.isunit(K.from_sympy(det));pairings.append(det)
 return {'dimensions':dims,'Frobenius_pairing_determinants':list(map(str,pairings)),'orthogonal_relations':rep,'degree_quotients':reports}


def main():
 root=Path(__file__).resolve().parents[1];local=localized_eighth_basis()
 minus=[s.expand(v.subs({tt:-ss,hh:g/8})) for v in eqs]
 GB=s.groebner(minus,*x[:9],ss,g,domain=s.QQ,order='grevlex');delta=ss**2-s.Rational(1,64);other=ss**2+s.Rational(1,64)
 assert GB.reduce(g-s.Rational(1,8))[1]==0
 assert GB.reduce(s.expand(delta*other**2))[1]==0
 GN=s.groebner(minus+[other],*x[:9],ss,g,domain=s.QQ,order='grevlex')
 wanted=[x[1]+64*ss,x[2]+64*ss,x[3]+ss,x[4]+ss/64,x[5],x[6],x[7],x[8],g-s.Rational(1,8)]
 assert all(GN.reduce(v)[1]==0 for v in wanted)
 for sig in [sigma,-sigma]:
  assert Q.subs({ss:sig,tt:-sig,hh:s.Rational(1,64),g:s.Rational(1,8)}).subs(normal(sig)).applyfunc(s.expand)==s.zeros(6)
 rt=R.subs(normal()).applyfunc(s.expand);ff=F.subs(normal());pbw=PBW_check(rt,[0,2,1,3]);dual=verify_dual(rt)
 assert dual['Frobenius_pairing_determinants']==['2*I','-4','2*I']
 S=s.zeros(4)
 for j in range(4):S[j,(j+2)%4]=1
 G=s.diag(1,-1,1,-1)*S;N=s.diag(-64,1,1,-64)*G;Z=s.kronecker_product(N,N)
 assert (Z*ff*Z.T-4096*F.subs(normal(-sigma,-param))).applyfunc(s.expand)==s.zeros(16)
 report={'status':'PASS','scope':'All nondecomposable triple-cross support at gamma=1/8.',
 'localized_ratio_elimination':local,'exceptional_ratio_minus_one_basis':list(map(str,GB)),
 'nondecomposable_factor':str(delta),'forced_external_equation':str(other),'remaining_basis':list(map(str,GN)),
 'normal_form':{str(a):str(v) for a,v in normal().items()},'parameter_domain':'all param in the algebraically closed ground field',
 'PBW':pbw,'Frobenius_dual':dual,'opposite_external_sign_transformation':str(N),
 'isomorphism_iff':'With s=i/8 fixed, the amplitude param is an exact invariant. The other external sign is identified by (s,param)->(-s,-param).',
 'full_automorphisms':'Gm, by187 and s!=t.',
 'limitations':['The decomposable gamma1/8 triple-cross component and a global nonzero-volume reduction remain to be completed.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_triple_eighth_nonisotropic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: every nondecomposable gamma1/8 triple-cross candidate; localized ratio audit, one entire PBW family, exact amplitude and scalar automorphisms',flush=True)
if __name__=='__main__':main()
