"""Uniform Koszul regularity on the low-open rational chart away from two point-chart curves.

Generic colons are spread by constant ranks of regular original ideal
presentations. Arbitrary generic elimination pivots are not assumed units.
"""
import json,time
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_simple_lambda3_axis_family import build_family
from scalar_quarter_finite_three_simple_lambda3_apolar_basis import build_symmetric_apolar_basis
from scalar_quarter_finite_three_simple_lambda3_regular_ranks import verify_regular_presentation_ranks
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();source=build_family(True);old=source['field'];q,t=source['parameters'];loc={'q':q,'s':t};K=GaussianMultivariateFunctionField(q,t)
convert=lambda co:K.from_fraction_field(old,co)
w=list(map(convert,source['W_field']));rawR=[[convert(co)for co in row]for row in source['relations_field']];AA=convert(source['odd_scale_squared']);PP=convert(source['PfSS_over_odd_scale'])
J=q*t+q-t+1;H=q*q*t+q*q-2*q*t-2*q+t-1;E=q*t+q+t-1;Rlow=q*q*t+q*q+t-1;Tlow=q*q*t+q*q-t+1;D=q*(t+1)-s.I*(t-1);Dnorm=q*q*(t+1)**2+(t-1)**2
Bexpr=q*t*(t-1)*(t+1)*(q-1)*J*H*E*Rlow*Tlow*Dnorm;B=K.from_sympy(Bexpr).real
def polynomial_unit(pp):
    assert pp
    while pp.total_degree()>0:
        common=pp.gcd(B);assert common.total_degree()>0,('Nonunitfactor',str(pp));pp=pp//common
def regular(co):polynomial_unit(co.den)
def unit(co):
    regular(co);polynomial_unit(co.real*co.real+co.imag*co.imag)
for co in w+sum(rawR,[]):regular(co)
unit(AA);unit(PP)
fixture=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_lowopen_point_cover.json').read_text());L=K.from_sympy(s.sympify(fixture['square'],locals=loc));expected=-((t-1)*J*E*Tlow)/(16*q*q*t*(t+1)*D*D);assert not(L-K.from_sympy(expected));unit(L)
# Tlow=(q²-1)s+(q²+1) is primitive and degree one in s, hence
# irreducible over QQ(i)[q,s]. Its odd valuation in L proves that the
# generic quadratic extension is a field; the localized cover is finite etale.
F=NativeQuadraticFunctionField(K,L)
byname={row['name']:[NativeQuadraticFraction(F,K.from_sympy(s.sympify(co['a'],locals=loc)),K.from_sympy(s.sympify(co['b'],locals=loc)))for co in row['point']]for row in fixture['points']}
p,qp,r,sp=[byname[n]for n in('p','q','r','s')]
assert not(qp[2]-p[2]-F(K.from_sympy(-s.I/(2*t))))
for point in(p,qp,r,sp):
    assert point[3]==F.one
    for co in point:regular(co.a);regular(co.b)
R=[[F(co)for co in row]for row in rawR]
coordinate_data=build_symmetric_apolar_basis(w,K,AA,PP);unit(coordinate_data['symmetric_pairing_Pfaffian'])
Qreps=coordinate_data['representatives'][2]
assert all(not(rawR[word][j]-sum((w[16*word+tail]*co for tail,co in Qreps[j].items()),K.zero))for word in range(16)for j in range(6))
for rows in coordinate_data['coordinates'].values():
    for row in rows:
        for co in row:regular(co)
for reps in coordinate_data['representatives'].values():
    for row in reps:
        for co in row.values():regular(co)
print('LOWOPEN_UNIFORM_GLOBAL_BASIS_AND_ALL_INPUT_UNITS_PASS',time.monotonic()-start,flush=True)
aa=[F.one,F.zero,F.zero,F.zero];bb=[F.zero,F.one,F.zero,F.zero];points=[p,qp,r,sp,aa,bb]
for left,right in[(p,qp),(qp,r),(r,sp),(sp,p),(aa,aa),(bb,bb)]:
    for j in range(6):assert not sum((left[a]*right[b]*R[4*a+b][j]for a in range(4)for b in range(4)),F.zero)
spaces={0:[],1:[p],2:[qp],3:[r],4:[sp],5:[aa],6:[p,bb],7:[aa,qp],8:[r,bb],9:[p,bb,aa],10:[aa,qp,r],11:[aa,qp,sp],12:[bb,r,sp],13:[[F(int(i==j))for j in range(4)]for i in range(4)]}
table={1:(0,0,4),2:(0,1,1),3:(0,2,2),4:(0,3,3),5:(0,4,5),6:(1,5,6),7:(5,1,6),8:(3,5,8),9:(6,4,10),10:(7,2,11),11:(7,3,12),12:(8,3,9),13:(9,1,13)}
prime=73;ii=27
def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*2**mon[0]*3**mon[1]for mon,co in pp.to_dict().items())%prime
def modbase(co):return(modpoly(co.real)+ii*modpoly(co.imag))*pow(modpoly(co.den),-1,prime)%prime
xs=int(s.sqrt_mod(modbase(L),prime));assert xs*xs%prime==modbase(L)
def sample(co):return(modbase(co.a)+xs*modbase(co.b))%prime
generic=certify(w,F,sample,prime,spaces,points,table,13,coordinate_data=coordinate_data);norms=generic.pop('pivot_norms');generic['generic_pivot_norm_count']=len(norms)
rank_witnesses=verify_regular_presentation_ranks(K,F,R,p,qp,r,sp,L,B)
# The checked right annihilator lines and Frobenius pairing give H(I)_3:
# rank3 for every principal ideal; rank4 for the three planes since the
# two right-annihilator lines intersect trivially (one has d=1, the other
# is an axis). Hyperplanes contain those planes. H(I)_4=1 for nonzero S.
expected_dims={1:[0,1,3,3,1],2:[0,1,3,3,1],3:[0,1,3,3,1],4:[0,1,3,3,1],5:[0,1,3,3,1],6:[0,2,5,4,1],7:[0,2,5,4,1],8:[0,2,5,4,1],9:[0,3,6,4,1],10:[0,3,6,4,1],11:[0,3,6,4,1],12:[0,3,6,4,1],13:[0,4,6,4,1]}
expected_dims[0]=[0,0,0,0,0]
assert generic['ideal_dimensions']==expected_dims
report={'status':'PASS','scope':'EveryfiberoftherationallowopenchartontheexplicitbaseBisKoszulAS4,NakiI;thetwopoint-chartboundarycurvesandqchartboundaryareseparate.','base':str(Bexpr),'auxiliary_factors':{'J':str(J),'H':str(H),'E':str(E),'Rlow':str(Rlow),'Tlow':str(Tlow),'point_chart_norm':str(Dnorm)},'full_primitive_source_rebuilt':True,'all_W_R_point_and_global_basis_coefficients_regular':True,'physical_scale_Pfaffian_and_cover_discriminant_units':True,'global_basis_Pfaffian':'PfSS_over_odd_scale/odd_scale_squared','all_original_global_basis_maps_checked':True,'generic_exact_filtration':generic,'all_regular_presentation_rank_witnesses':rank_witnesses,'all_ideal_component_ranks_constant':expected_dims,'uniformity_argument':'Constant-rankidealimagesarelocallysplit;genericcoloninclusionextendstothetorsionfreequotient.Dimensionker=dimE_n-rankI(S)_(n+1)+rankI(U)_(n+1)andallrankconstancyextendseachcolonineveryfiber.FaithfullyflatquadraticetalecoverthenKoszulFrobeniusduality.','limitations':['Point-chartnormzeroandqchartboundarymuststillbeintegrated;Tzerocurveisalreadyfullyregular.','Independent audit pending;novelty unsearched;finite-three30/31;globalclassificationincomplete.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_lowopen_uniform_regular_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:uniformlowopenKoszulregularitybyregularpresentationranksandgenericcolons',flush=True)
