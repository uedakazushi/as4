"""Uniform finite-chart and exact exceptional-point growth on onezero F=0."""
import json,time
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_onezero_model import build_onezero_model,cross_kernel_atlas,specialize_onezero_model,ODD
from exact_gaussian_rational_function import GaussianRationalFunctionField
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic()
D=build_model(True,'simple3_lambda3');v=D['symbols'];r,ell,u,z=s.symbols('r ell u z');atlas=cross_kernel_atlas(D);root=build_onezero_model(D,s.Integer(1),solve_high=False)
fixture=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_onezero_Fzero.json').read_text());loc={str(q):q for q in list(v)+[ell,z]}
K0=s.QQ.frac_field(ell);free=atlas['finite']['free']+[v[j]for j in(11,12,14)];R,*_=ring(free,K0)
finite=specialize_onezero_model(root,atlas['finite'],R,{r:K0.one,ell:K0.from_sympy(ell)})
free_inf=atlas['infinity']['free']+[v[j]for j in(11,12,14)];RI,*_=ring(free_inf,s.QQ)
infinity=specialize_onezero_model(root,atlas['infinity'],RI,{r:s.QQ.one})
RC,*_=ring(list(v),s.QQ_I);RR=D['frame']*D['matrix'][:,:6]
original=[[RC.from_expr(s.expand(RR[word,col]))for word in range(16)]for col in range(6)]
reports=[]

def scalar(K,expr):return K.from_sympy(s.sympify(expr))

def evaluate_field_poly(pp,K,L):
    out=K.zero
    for co in s.Poly(pp,ell,domain=s.QQ).all_coeffs():out=out*L+scalar(K,co)
    return out

def coefficient_image(old,K,L):
    cache={}
    def convert(co):
        if co in cache:return cache[co]
        if old==s.QQ:value=scalar(K,s.QQ.to_sympy(co))
        else:value=evaluate_field_poly(co.numer.as_expr(),K,L)/evaluate_field_poly(co.denom.as_expr(),K,L)
        cache[co]=value;return value
    return convert

def check_growth(case,K,L,free_values,T,inverse_factor,name,regular=None):
    R=case['ring'];convert=coefficient_image(R.domain,K,L)
    def evaluate(pp,parity):
        out=K.zero
        for mon,co in pp.terms():
            degree=sum(e for var,e in zip(R.symbols,mon)if int(str(var)[1:])in ODD)
            assert degree%2==parity
            term=convert(co)*T**((degree-parity)//2)
            for var,e in zip(R.symbols,mon):
                if e:term*=free_values[var]**e
            out+=term
        return out
    for pp in case['constraints']:
        if pp:
            parity=sum(e for var,e in zip(R.symbols,next(iter(pp)))if int(str(var)[1:])in ODD)%2
            assert not evaluate(pp,parity),(name,'Constraint')
    assert not(inverse_factor*evaluate(case['P'],1)-K.one),(name,'PhysicalinversePfaffian')
    values={idx:evaluate(pp,int(idx in ODD))for idx,pp in case['values'].items()}
    def evaluate_original(pp,parity):
        out=K.zero
        for mon,co in pp.terms():
            degree=sum(mon[idx]for idx in ODD);assert degree%2==parity
            term=scalar(K,s.QQ_I.to_sympy(co))*T**((degree-parity)//2)
            for idx,e in enumerate(mon):
                if e:term*=values[idx]**e
            out+=term
        return out
    rows=[]
    for col in range(6):
        row=[]
        for word,pp in enumerate(original[col]):
            count=int(word//4==3)+int(word%4==3);cp=int(col>=3);parity=(count+cp)%2
            co=evaluate_original(pp,parity)*T**((parity-count-cp)//2)
            if regular:regular(co)
            row.append(co)
        rows.append(row)
    if regular:
        for co in values.values():regular(co)
        regular(T);regular(K.one/T)
    relations=[[(word//4,word%4,co)for word,co in enumerate(row)if co]for row in rows]
    dims,stages=hilbert(relations,K,5);assert dims[-1]==59,(name,dims)
    print('ONEZERO_FZERO_GROWTH_PASS',name,dims,flush=True)
    reports.append({'case':name,'H_A':dims,'stages':stages,'all_original_75_constraints_and_physical_inverse_checked':True,'all_original_relation_maps_checked':True,'coefficient_denominators_units_checked':bool(regular)})

# Check the triangular formulas independently against their linear targets.
targets=[s.sympify(text,locals=loc)for text in fixture['whole_QQ_triangular_targets']]
for var in free:
    target=next(q for q in targets[1:]if q.has(var))
    expression=s.sympify(fixture['coordinates'][str(var)],locals=loc)
    assert not s.cancel(target.subs(var,expression))
a,b,c=[s.sympify(fixture[key],locals=loc)for key in('a','b','c')]
assert not s.expand(targets[0]-(a*z**4+b*z*z+c))
assert not s.expand(b*b-4*a*c-s.sympify(fixture['discriminant'],locals=loc))

K=GaussianRationalFunctionField(u);U=scalar(K,u);L=(U*U-4*U+2)/(U*U-2);W=2+U*(L-1)
assert not(W*W-2*(L*L+1))
def univariate(expr):
    num,den=s.cancel(expr).as_numer_denom()
    return evaluate_field_poly(num,K,L)/evaluate_field_poly(den,K,L)
A,B,C=map(univariate,(a,b,c));sd=64*(L-1)**2*(L+1)**9*(L*L+1)**3*(3*L*L+4*L+3)*W;T=(-B+sd)/(2*A)
assert not(A*T*T+B*T+C)
free_values={}
for var in free:
    expr=s.sympify(fixture['coordinates'][str(var)],locals=loc)
    if int(str(var)[1:])in ODD:expr=s.cancel(expr/z)
    num,den=expr.as_numer_denom();assert not den.has(z)
    value=K.zero
    for (power,),co in s.Poly(num,z).terms():
        assert power%2==0;value+=univariate(co/den)*T**(power//2)
    free_values[var]=value
base=(L-1)*(L+1)*(L*L+1)*(L*L+4*L+1)*(3*L*L+4*L+3)
assert not base.imag;unit_base=base.real*base.den
def regular(co):
    den=co.den
    while den.degree()>0:
        common=den.gcd(unit_base);assert common.degree()>0,('Nonunitdenominator',str(den));den=den//common
check_growth(finite,K,L,free_values,T,T,'finite_generic_all_fibers',regular)
reports[-1].update(ell=str(K.to_sympy(L)),w=str(K.to_sympy(W)),scale_squared=str(K.to_sympy(T)),uniform_conclusion='Allfibersoffell=+-1andthethreequadraticexceptionshaveH5>=59>56.')

# All exceptional points are computed separately, including every sign.
for eps in(1,-1):
    K=s.QQ.algebraic_field(s.I,s.sqrt(3));l=-2+eps*s.sqrt(3);L=scalar(K,l)
    for sign in(1,-1):
        j=sign*s.I/2;h=j*(l-1)/4
        exprs={v[8]:j*(3*l+7)/2,v[9]:j*(l+2),v[10]:h,v[13]:j,v[11]:-2,v[12]:-2,v[14]:-(l+2)/8}
        check_growth(finite,K,L,{q:scalar(K,p)for q,p in exprs.items()},K.one,scalar(K,16*j*(l+2)/3),'finite_zero_'+str((eps,sign)))
for eps in(1,-1):
    K=s.QQ.algebraic_field(s.I,s.sqrt(5));l=(-2+eps*s.I*s.sqrt(5))/3;L=scalar(K,l)
    for t_sign in(1,-1):
        t=s.sqrt(5)*(6*t_sign-3*eps*s.I)/20
        for j_sign in(1,-1):
            j=s.Rational(j_sign,2);h=-j*(12*t*l-4*t+27*l+33)/24
            exprs={v[8]:-j*(12*t*l+20*t+45*l+21)/12,v[9]:j*(4*t-9*l-6)/6,v[10]:h,v[13]:j,v[11]:-2,v[12]:-2,v[14]:t}
            check_growth(finite,K,L,{q:scalar(K,p)for q,p in exprs.items()},K.one,scalar(K,-j*(80*t+36*l+24)/15),'finite_disc_'+str((eps,t_sign,j_sign)))
for sign in(1,-1):
    K=s.QQ.algebraic_field(s.I,s.sqrt(2));T=scalar(K,-s.Rational(17,8)+sign*s.Rational(3,2)*s.sqrt(2));h=-(8*T+scalar(K,33))/4;j=-(8*T+scalar(K,35))/3
    values={v[5]:-h,v[9]:2*h,v[10]:h,v[13]:j,v[11]:scalar(K,-2),v[12]:scalar(K,-2),v[14]:K.zero}
    check_growth(infinity,K,None,values,T,T,'infinity_scaled_'+str(sign))

report={'status':'PASS','scope':'EveryonezeroFzeroell!=+-1finitecandidateandallinfinitycandidatesfailH5=56;canonicalcoverseparate.','generic_conic':'w²=2(ell²+1),ell=(u²-4u+2)/(u²-2),w=2+u(ell-1)','triangular_coordinate_and_discriminant_identities_checked':True,'all_four_zero_and_all_eight_disc_points_checked_individually':True,'infinity_four_physical_points':'Twoscale-squaredrootscomputeddirectly;bothoddscalesidentifiedbyd->-dandcheckedgauge.','cases':reports,'limitations':['Cornerregularityandwholeonezerointegrationseparate.','Independent audit pending;novelty unsearched;globalclassificationincomplete;finite-three30/31.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_onezero_Fzero_growth_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:uniformFzerogrowthandallfourteenexceptionalgauges',flush=True)
