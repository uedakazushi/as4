from pathlib import Path
exec(compile(Path('work/4115_t_axis_alternate_pivot_filtration.py').read_text().split('qroots=')[0],'original_literal_point_setup','exec'))
from flint import fmpq_poly
parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_finite_open_and_closed_constructed_geometry.json'));ids={5,7,8,9,10,12,13,14,15};ncoeffs=[cs for cs,ks in zip(parent['expected_n_factor_coefficients'],parent['n_factor_to_u_factor_keys'])if ks and parent['u_factor_keys'].index(ks[0])in ids]
G=B.polynomial_one
for cs in ncoeffs:G*=B.context.from_dict({(j,):fmpq(c)for j,c in enumerate(cs)})
print('SEMILOCAL_TARGET',len(ncoeffs),G.degrees(),flush=True)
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
ns={};exec(compile(Path('work/4126_apolar_column_search.py').read_text(),'apolar_extra_column_search','exec'),ns);certify=ns['certify'];NonUnitPivotError=ns['NonUnitPivotError']
accepted=0;rejected=0

def unit(v):
 global accepted,rejected
 z=v.norm().norm();bad=(z.real*z.real+z.imag*z.imag).gcd(G)
 if not bad.is_constant():
  rejected+=1
  if rejected<12:print('SEMILOCAL_REJECTED_MINOR',rejected,bad.degrees(),time.monotonic()-begin,flush=True)
  raise NonUnitPivotError('NONUNIT_TARGET_DEGREE_'+str(bad.degrees()))
 assert z.den.gcd(G).is_constant();accepted+=1
qroots=sp.sqrt_mod(sample(Q.square),prime,all_roots=True);assert qroots;qm=int(qroots[0])
def sampleQ(c):return(sample(c.a)+qm*sample(c.b))%prime
FC=[[sum((frame[i][j]*C[j][k]for j in range(12)),zero)for k in range(12)]for i in range(16)];W=[[sum((FC[i][k]*frame[j][k]for k in range(12)),zero)for j in range(16)]for i in range(16)];wd=[lq(c)for row in W for c in row]
ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert len(norms)==197
report={'status':'PASS_EXACT_SEMILOCAL_KOSZUL_FILTRATION_AT_NINE_EXCEPTION_POLYNOMIALS','u_factor_indices':sorted(ids),'target_n_factor_coefficients':ncoeffs,'accepted_minors':accepted,'rejected_minors':rejected,'points':lit['points'],'filtration':result,'pivot_norms':[enc4(c)for c in norms],'principal_Pf_norm':lit['principal_Pf_norm'],'seconds':time.monotonic()-begin};Path('work/4126_semilocal_column_search.json').write_text(json.dumps(report,separators=(',',':'))+'\n');print('PASS_EXACT_SEMILOCAL_NINE_EXCEPTION_FACTORS',report['seconds'],flush=True)
