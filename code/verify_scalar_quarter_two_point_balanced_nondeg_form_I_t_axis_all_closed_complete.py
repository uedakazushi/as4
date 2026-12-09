"""Allclosed firstI mixedaxis AS sufficiency and elliptic isomorphism classes."""
from pathlib import Path
import json,gzip,hashlib,time,sys
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_all_closed_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text());sys.path.insert(0,str(ROOT/'code'))
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']

def verify_chart(chart):
    from pathlib import Path
    import sys,json,itertools,time,sympy as sp
    sys.path.insert(0,'code')
    from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
    from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
    begin=time.monotonic();nv=sp.Symbol('n');B=GaussianMultivariateFunctionField(nv);nn=B(nv);tb=-nn-1/nn;db=nn-1/nn
    H=NativeQuadraticFunctionField(B,4*tb*tb-7)
    def lh(c):return NativeQuadraticFraction(H,c,B.zero)
    th=lh(tb);kh=(-th*(2*th*th-5)+3*lh(db)*H.generator)/(2*(th*th-7));eh2=((th*th-6)-2*kh*kh+2*th*kh)/3
    F=NativeQuadraticFunctionField(H,eh2)
    def lf(c):return NativeQuadraticFraction(F,c,H.zero)
    t=lf(th);k=lf(kh);e=F.generator;s=(e-t)/2;f=F.one;r=k-2*e;zero=F.zero;one=F.one
    assert not((t*t-7)*k*k+t*(2*t*t-5)*k+t**4-7*t*t+9)
    V=[-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,-7*s/2-t*f-r/2,s*t+(t*t-1)*f/2+t*r/2,7*s/2+2*t*f+r/2,s*t+(t*t/2+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r]
    D=json.load(open(ROOT/inp['family_input']));pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex')
    def evalt(q):
     out=zero
     for m,c in q.to_dict().items():
      if m[0]or m[1]:continue
      out+=F(sp.Rational(str(c)))*t**int(m[2])
     return out
    C=[[zero]*12 for _ in range(12)]
    for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
     co=sum((evalt(fmpq_mpoly(q,pc))*v for q,v in zip(row,V)),zero);C[i][j]=co;C[j][i]=-co
    frame=[[zero]*12 for _ in range(16)]
    for col,terms in enumerate([[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(6,t/2),(9,t/2)]]):
     for row,c in terms:frame[row][col]=c
    im=lf(lh(B(sp.I)))
    for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=im;frame[4*j+i][col]=-im
    R=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(6)]for i in range(16)]
    prime=1009;nm=625;tm=3;km=845;em=93;imod=469

    def sb(c):
     def ev(q):return sum(int(a.numerator)*pow(int(a.denominator)%prime,-1,prime)*pow(nm,int(m[0]),prime)for m,a in q.to_dict().items())%prime
     return(ev(c.real)+imod*ev(c.imag))*pow(ev(c.den),-1,prime)%prime
    dm=(2*(tm*tm-7)*km+tm*(2*tm*tm-5))*pow(3*sb(db)%prime,-1,prime)%prime
    assert dm*dm%prime==sb(H.square)
    def sh(c):return(sb(c.a)+dm*sb(c.b))%prime
    assert em*em%prime==sh(F.square)
    def sample(c):return(sh(c.a)+em*sh(c.b))%prime
    print('EXACT_T_AXIS_ORIGINAL_RELATIONS_READY',time.monotonic()-begin,'sample',prime,nm,dm,em,flush=True)

    lit=json.loads(gzip.decompress((ROOT/inp[chart['key']+'_literal']).read_bytes()));aux=lit['auxiliary']
    from flint import fmpq
    def decb(d):
     def pp(ls):return B.context.from_dict({(int(j),):fmpq(c)for j,c in ls})
     return GaussianMultivariateFraction(B,pp(d['real']),pp(d['imag']),pp(d['den']))
    def dec4(v):return NativeQuadraticFraction(F,NativeQuadraticFraction(H,decb(v[0]),decb(v[1])),NativeQuadraticFraction(H,decb(v[2]),decb(v[3])))
    bq,cq=dec4(aux['b']),dec4(aux['c']);Q=NativeQuadraticFunctionField(F,bq*bq-4*cq)
    def lq(c):return NativeQuadraticFraction(Q,c,F.zero)
    points=[[NativeQuadraticFraction(Q,dec4(a),dec4(b))for a,b in row]for row in lit['points']]

    from flint import fmpq_poly
    parent=json.load(open(ROOT/inp['open_input']));ids=set(chart['u_factor_indices']);ncoeffs=[cs for cs,ks in zip(parent['expected_n_factor_coefficients'],parent['n_factor_to_u_factor_keys'])if ks and parent['u_factor_keys'].index(ks[0])in ids]
    G=B.polynomial_one
    for cs in ncoeffs:G*=B.context.from_dict({(j,):fmpq(c)for j,c in enumerate(cs)})
    assert ncoeffs==lit['target_n_factor_coefficients'];assert G.degrees()[0]==chart['expected_target_degree'];print('SEMILOCAL_TARGET',chart['key'],len(ncoeffs),G.degrees(),flush=True)
    def regB(v):assert v.den.gcd(G).is_constant(),('NONREGULAR_BASE',str(v.den.gcd(G)))
    def regH(v):regB(v.a);regB(v.b)
    def regF(v):regH(v.a);regH(v.b)
    for val in [F.square.a,F.square.b,H.square]:regB(val)
    for row in C+frame+R:
     for val in row:regF(val)
    regF(Q.square)
    for row in points:
     for val in row:regF(val.a);regF(val.b)
    print('SEMILOCAL_ALL_SOURCE_POINT_COEFFICIENTS_REGULAR',time.monotonic()-begin,flush=True)
    from apolar_semilocal_quadratic_filtration import certify,NonUnitPivotError
    accepted=0;rejected=0

    def unit(v):
     nonlocal accepted,rejected
     z=v.norm().norm();bad=(z.real*z.real+z.imag*z.imag).gcd(G)
     if not bad.is_constant():
      rejected+=1
      if rejected<12:print('SEMILOCAL_REJECTED_MINOR',rejected,bad.degrees(),time.monotonic()-begin,flush=True)
      raise NonUnitPivotError('NONUNIT_TARGET_DEGREE_'+str(bad.degrees()))
     assert z.den.gcd(G).is_constant();accepted+=1

    qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True);assert qroots;qm=int(qroots[0])
    def sampleQ(c):return(sample(c.a)+qm*sample(c.b))%prime
    FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),zero)for j in range(16)]for i in range(16)];wd=[lq(c)for row in W for c in row]
    ref=json.load(open(ROOT/inp['filtration_input']));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}

    # Rebuild the original top tensor and principal Pfaffian before Koszul replay.
    for word in itertools.product(range(4),repeat=4):
     lw=word[1:]+word[:1]
     assert not W[word[0]*4+word[1]][word[2]*4+word[3]]+im*W[lw[0]*4+lw[1]][lw[2]*4+lw[3]]
    from functools import lru_cache
    @lru_cache(None)
    def pf(ix):
     if not ix:return one
     return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
    P=pf(tuple(range(6)));assert P;pn=P.norm().norm();assert pn==decb(lit['principal_Pf_norm'])
    assert pn.den.gcd(G).is_constant()and(pn.real*pn.real+pn.imag*pn.imag).gcd(G).is_constant()

    result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert len(norms)==197


    def enc4(c):
     def eb(c):
      def ep(q):return[[int(m[0]),str(v)]for m,v in q.to_dict().items()]
      return{'real':ep(c.real),'imag':ep(c.imag),'den':ep(c.den)}
     return[eb(c.a.a),eb(c.a.b),eb(c.b.a),eb(c.b.b)]
    assert [enc4(c)for c in norms]==lit['pivot_norms']
    assert accepted==lit['expected_accepted']==197 and rejected==lit['expected_rejected']
    return{'chart':chart['key'],'u_factor_indices':sorted(ids),'target_n_degree':int(G.degrees()[0]),'accepted_norms':accepted,'rejected_nonunit_minors':rejected,'all_original_cyclic_coefficients_verified':True,'principal_Pf_norm_verified_and_unit':True,'all_source_and_point_coefficients_regular':True,'every_inverse_norm_unit_at_all_target_roots':True,'all_literal_norms_match':True,'dimensions':result['dimensions'],'seconds':time.monotonic()-begin}

reports=[verify_chart(chart)for chart in inp['charts']]
import sympy as sp
u,z,Y=sp.symbols('u z Y');g=(u-7)*z*z+u*(2*u-5)*z+u*(u*u-7*u+9);cubic=u*(4*u-7)*(u-4);expr=sp.expand((2*(u-7)*z+u*(2*u-5))**2-9*cubic);assert sp.expand(expr-4*(u-7)*g)==0
zz=(3*Y-u*(2*u-5))/(2*(u-7));num=sp.together(g.subs(z,zz)).as_numer_denom()[0];assert sp.rem(sp.Poly(num,Y),sp.Poly(Y*Y-cubic,Y)).is_zero
assert sp.gcd(cubic,sp.diff(cubic,u))==1
bad=sp.rem(sp.Poly(g.subs(z,(5-u)/2),u),sp.Poly(u*u-8*u+25,u)).as_expr();assert bad==0
assert sp.rem(sp.Poly(((2*(u-7)*z+u*(2*u-5))/3).subs(z,(5-u)/2)-5*(u-4),u),sp.Poly(u*u-8*u+25,u)).is_zero
assert g.subs({u:1,z:-1})==g.subs({u:4,z:2})==0
assert ((2*(u-7)*z+u*(2*u-5))/3).subs({u:1,z:-1})==3
# The finite and infinite u=7 branches map to Y=21,-21 respectively.
assert sp.cancel(-2*u*(u*u-7*u+9)/(3*Y+u*(2*u-5))).subs({u:7,Y:21})==-1
lam=sp.Rational(7,16);j=sp.factor(256*(1-lam+lam**2)**3/(lam**2*(1-lam)**2));assert j==sp.Rational(7189057,3969)

from flint import fmpq,fmpq_poly
parent=json.load(open(ROOT/inp['open_input']));solved={0,1,2,3,4,6};covered=set().union(*(set(chart['u_factor_indices'])for chart in inp['charts']));assert solved.isdisjoint(covered)and solved|covered==set(range(16))
up=[fmpq_poly([fmpq(c)for c in cs])for cs in parent['u_factor_coefficients']]
for i,a in enumerate(up):
 for b in up[:i]:assert a.gcd(b).degree()==0
nv=fmpq_poly([0,1]);n2=nv*nv;numu=(n2+1)**2
for cs,keys in zip(parent['expected_n_factor_coefficients'],parent['n_factor_to_u_factor_keys']):
 fac=fmpq_poly([fmpq(c)for c in cs])
 if not keys:assert fac==nv;continue
 assert len(keys)==1;g=up[parent['u_factor_keys'].index(keys[0])];d=g.degree();composed=sum((g[j]*numu**j*n2**(d-j)for j in range(d+1)),fmpq_poly([]));assert not composed%fac
report={'status':'PASS_ALL_CLOSED_FIRST_I_MIXED_AXIS_AS_CLASSIFICATION_ELLIPTIC_MINUS_FIVE_POINTS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'semilocal_certificates':reports,'remaining_t_axis_AS_sufficiency_factors':0,'all_AS_iff_original_Punit_and_constructed_33quad_model':True,'all_AS_objects_Koszul':True,'elliptic_equation':'Y²=u(4u-7)(u-4)','elliptic_j':'7189057/3969','removed_points':['infinity','(1,3)','(4,0)','u²-8u+25=0,Y=5(u-4):two points'],'isomorphism_classes':'Two disjoint Nak-sign copies of geometric points of E minus five points','all_graded_automorphism_groups':'Gm','coarse_moduli_universal_property_claimed':False,'full_AS4_classification_complete':False,'offaxis_complete':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
