"""Every low-open T=0 fiber: ten uniform exact colons, full iso and Aut."""
import json,time
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_simple_lambda3_axis_family import build_family
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();source=build_family(True);old=source['field'];q,t=source['parameters'];K=GaussianMultivariateFunctionField(q);qq=K.from_sympy(q);ss=(1+qq*qq)/(1-qq*qq);rr=2*qq/(1-qq*qq);B=K.from_sympy(q*(q*q-1)*(q*q+1)).real
def polynomial_unit(pp):
    assert pp
    while pp.total_degree()>0:
        common=pp.gcd(B);assert common.total_degree()>0,('Unexpectednonunitfactor',str(pp));pp=pp//common
def regular(co):polynomial_unit(co.den)
def unit(co):
    regular(co);polynomial_unit(co.real*co.real+co.imag*co.imag)
cache={}
def restrict(co):
    if co in cache:return cache[co]
    def polynomial(pp):
        out=K.zero
        for mon,c in pp.terms():out+=K.from_sympy(old.domain.to_sympy(c))*qq**mon[0]*ss**mon[1]
        return out
    value=polynomial(co.numer)/polynomial(co.denom);cache[co]=value;return value
assert not(restrict(source['original_r'])-rr);assert not restrict(source['original_T'])
unit(restrict(source['odd_scale_squared']));unit(restrict(source['PfSS_over_odd_scale']))
w=list(map(restrict,source['W_field']));assert len(w)==256
for co in w:regular(co)
for row in source['relations_field']:
    for co in row:regular(restrict(co))
# The engine stays entirely in its base subfield; no division by the formal
# generator of its square-zero ambient quadratic algebra is performed.
F=NativeQuadraticFunctionField(K,K.zero);p=[F.one,F.one,F.one,F(4*K.from_sympy(s.I)*ss)];qp=p[:3]+[-p[3]];aa=[F.one,F.zero,F.zero,F.zero];bb=[F.zero,F.one,F.zero,F.zero];cc=[F.zero,F.zero,F.one,F.zero];points=[aa,p,qp,bb,cc]
for point in points:
    for co in point:assert not co.b;regular(co.a)
prime=73;ii=27;qvalue=pow(2,-1,prime)
def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(qvalue,mon[0],prime)for mon,co in pp.to_dict().items())%prime
def modbase(co):return(modpoly(co.real)+ii*modpoly(co.imag))*pow(modpoly(co.den),-1,prime)%prime
def sample(co):assert not co.b;return modbase(co.a)
spaces={0:[],1:[aa],2:[p],3:[qp],4:[aa,p],5:[qp,bb],6:[aa,p,qp],7:[aa,p,bb],8:[qp,bb,p],9:[qp,bb,aa],10:[[F(int(i==j))for j in range(4)]for i in range(4)]}
table={1:(0,0,1),2:(0,1,3),3:(0,2,2),4:(1,1,5),5:(3,3,5),6:(4,2,7),7:(4,3,8),8:(5,1,9),9:(5,0,6),10:(6,3,10)}
fil=certify(w,F,sample,prime,spaces,points,table,10,unit_callback=unit);norms=fil.pop('pivot_norms');norm_factors=set()
for co in norms:
    for pp in(co.real*co.real+co.imag*co.imag,co.den):
        _,factors=pp.factor()
        for factor,exponent in factors:norm_factors.add(str(factor))
assert norm_factors=={'q','q - 1','q + 1','q^2 + 1'}
mobius=(q+1)/(q-1);rs=2*q/(1-q*q);ts=(1+q*q)/(1-q*q)
assert not s.cancel(rs.subs(q,mobius)-1/rs)
assert not s.cancel(ts.subs(q,mobius)+ts/rs)
assert not s.cancel(mobius.subs(q,mobius)-q)
assert s.factor(s.together(q-mobius))==(q*q-2*q-1)/(q-1)
report={'status':'PASS','scope':'EverylowproductnonzeroT=0candidateofthelambda3surfaceisKoszulAS4withNakiI;allisoandAutonthiswholecurve.','parameters':{'r':'2*q/(1-q²)','s':'(1+q²)/(1-q²)','T':'0','base':'q*(q²-1)*(q²+1)!=0'},'full_primitive_source_all_Schur_five_Q_256_tau_rebuilt':True,'all_original_W_R_coefficients_regular':True,'odd_scale_and_PfSS_units':True,'filtration':fil,'all_pivot_determinant_norms_verified_as_units':True,'norm_factors':sorted(norm_factors),'quadratic_generation_argument':'Apolaralgebraisgeneratedindegree1;finiteKoszulfiltrationimpliesKoszulandhencequadratic;itsdegree2annihilatorisexactlytheoriginalsixrelationorthogonal.FrobeniusdualitygivesoriginalAS4.','all_isomorphisms':'qprime=q or(q+1)/(q-1);oddsignsidentifiedbydneg','graded_Aut':'Gm x C2 iff q²-2q-1=0; Gm otherwise','iso_dependency':'scalar_quarter_finite_three_simple_lambda3_lowopen_isomorphism_certificate.json','limitations':['Otherlowopenindividualfibersandglobalclassificationremainopen.','Independent audit pending;novelty unsearched;finite-three30/31.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_Tzero_regular_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:wholeTzerocurveuniformKoszulAS4/fullisoAutincludingenhancedautomorphisms',flush=True)
