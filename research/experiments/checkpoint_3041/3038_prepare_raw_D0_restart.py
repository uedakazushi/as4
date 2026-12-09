from pathlib import Path
p=Path('work/3033_D0_height_aware_both_exception_units.py').read_text();a=p.index("with gzip.open('work/2979_native_basis609.binary.gz','rb')as stream:\n original=");b=p.index('def qpoly(');f=p.index('frequencies={}');c=p.index("pending=[{'source':i,'row':p")
setup='''from flint import fmpz
import math
source_definitions=[];sources=[];descriptors=[];seen_sources=set()
def normalize_source(p,definition):
 if not p:return
 content=p.term_content().monoms()[0];ep=int(content[-2]);assert content[-1]==0;p=p//g[-2]**ep if ep else p;removed=[]
 for F in localization_factors[:2]:
  k=0
  while p.total_degree()>0:
   q,r=divmod(p,F)
   if r:break
   p=q;k+=1
  removed.append(k)
 coeffs=p.coeffs();den=fmpz(1)
 for q in coeffs:den=den.lcm(q.denominator)
 common=fmpz(0)
 for q in coeffs:common=common.gcd(q.numerator*(den//q.denominator))
 scale=fmpq(den,common)
 if p.leading_coefficient()<0:scale=-scale
 p=p*scale;assert all(q.denominator==1 for q in p.coeffs());key=str(p)
 if key in seen_sources:return
 seen_sources.add(key);sources.append(Laurent(p));descriptors.append({'source':definition,'xi_power_removed':ep,'xi_minus2_power_removed':removed[0],'xi_plus2_power_removed':removed[1],'rational_scale':str(scale)})
for i,(ix,p0)in enumerate(nn['sources']):normalize_source(transform_polynomial(p0),['original_Pf',i])
cubic_input=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_nonzero_cubic_necessities.json');cubic_literal=json.loads(cubic_input.read_text());witness_stream=Path(cubic_literal['witness_stream']);assert hashlib.sha256(witness_stream.read_bytes()).hexdigest()==cubic_literal['witness_stream_sha256'];raw_cubics=[]
with gzip.open(witness_stream,'rt')as stream:
 for rec in map(json.loads,stream):raw_cubics.append(fmpq_mpoly(rec['divided_equation'],ctx))
strict_literal=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_strict_second_saturation.json').read_text());strict_bundle=Path(strict_literal['witness_bundle']);assert hashlib.sha256(strict_bundle.read_bytes()).hexdigest()==strict_literal['witness_bundle_sha256']
with gzip.open(strict_bundle,'rt')as stream:strict_witness=json.load(stream)
raw_cubics.append(fmpq_mpoly(strict_witness['expected_cubic']['polynomial'],ctx));assert len(raw_cubics)==55
for i,p0 in enumerate(raw_cubics):
 p0=transform_polynomial(p0)
 for j in range(12):normalize_source(p0*g[j],['global_cubic_times_variable',i,j])
module_literal=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49.json').read_text());module_bundle=Path(module_literal['witness_bundle']);assert hashlib.sha256(module_bundle.read_bytes()).hexdigest()==module_literal['witness_bundle_sha256']
with gzip.open(module_bundle,'rt')as stream:module_witness=json.load(stream)
for i,rec in enumerate(module_witness['selected_quartic_equations']):assert rec['u11_valuation']==1;normalize_source(transform_polynomial(fmpq_mpoly(rec['divided_equation'],ctx)),['proved_extra_quartic_from616',i])
basis=[];pivots=[];nodes=[]
'''
p=p[:a]+p[b:f]+setup+p[f:];p=p.replace("'source_count':188","'source_count':len(sources)").replace("print('D0_UNIVARIATE_MODULE_START',480,", "print('D0_UNIVARIATE_RAW_MODULE_START',len(basis),")
# Store target residuals as binary rather than repeating huge rational denominators in JSON.
q=Path('work/3036_augmented_D0_univariate_unit_module.py').read_text();tail=q[q.index("P=Laurent(transform_polynomial(nn['SS']))"):].replace('3036','3038');a=p.index("P=Laurent(transform_polynomial(nn['SS']))");p=p[:a]+tail;p=p.replace('3033','3038')
Path('work/3038_raw_height_aware_D0_univariate_module.py').write_text(p)
