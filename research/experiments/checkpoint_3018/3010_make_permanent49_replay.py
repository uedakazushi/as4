from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49';src=Path('work/3007_fresh_original_49_cubic_replay.py').read_text();start=src.index("cp=Path('certificates/");src=src[start:];src=src.replace("cp=Path('certificates/", "cp=ROOT/'certificates/").replace("_certificate.json');previous=", "_certificate.json';previous=")
src=src.replace("runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules.py')", "runpy.run_path(str(ROOT/literal['module_verifier']))")
src=src.replace("assert ctx==v['ctx'];nn=", "ctx=v['ctx'];g=ctx.gens();Laurent,zerolp,one,decode=make_DLC_Laurent_space(ctx);nn=")
src=src.replace("parent=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());assert parent['source_common_eta_power']==K", "parent={'basis_derivation_DAG':witness['quartic_source_basis_DAG']};assert witness['quartic_Pf_source_common_eta_power']==K;assert witness['quartic_Pf_source_normalizations']==[[ep,str(lc)]for ep,lc in v['normal']]")
src=src.replace("selected=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());extra=[]\nfor rec in selected['selected']:\n n=parent['nonzero_chart_equations'][rec['equation_index']];", "extra=[]\nfor n in witness['selected_quartic_equations']:\n ")
src=src.replace("Q=json.loads(Path('work/2972_functional_quartic_module.json').read_text());fullbasis=[]\nfor i,n in enumerate(Q['basis_DAG']):", "fullbasis=[]\nfor i in range(609):\n n=witness['full609_additional_DAG'][i-480]if i>=480 else None")
src=src.replace("D=json.loads(Path('work/2994_iterated_cubic_extraction.json').read_text());zero_full=[];zero_pivots=[]\nfor i,n in enumerate(D['zero_basis_DAG']):", "zero_full=[];zero_pivots=[]\nfor i,n in enumerate(witness['zero96_DAG']):")
src=src.replace("for n in D['cubic_DAG']:", "for n in witness['cubic33_DAG']:")
a=src.index("Cdata=json.loads(");b=src.index("assert len(basis)==49;report=",a)
src=src[:a]+'''basis=[];pivots=[]
for i,n in enumerate(witness['compressed49_DAG']):
 if i<16:row=oldB[i]
 else:
  row=additional[n['source']]
  for j,q in n['reductions']:assert 0<=j<i;row=row-decode(q)*basis[j]
  scale=decode(n['unit_normalization']);assert scale.unit();row=row*scale
 pivot=decpivot(n['pivot']);assert not(evaluate(row,pivot)-one)and all(not evaluate(row,p)for p in pivots)
 expected=witness['expected49_manifest'][i];assert hashlib.sha256(str(row.p).encode()).hexdigest()==expected['polynomial_sha256'];assert row.x==expected['xi_shift']and row.e==expected['eta_shift']and list(row.loc)==expected['localized_parameter_shifts'];assert len(row.p)==expected['terms'];assert all(sum(m[:12])==3 for m in row.p.monoms());basis.append(row);pivots.append(pivot)
 if i%10==0:print('SECOND_SATURATION_UNIT_BLOCK_ROW_PASS',i,time.monotonic()-start,flush=True)
'''+src[b:]
src=src.replace("Path('work/3007_fresh_original_49_cubic_replay.json')", "(ROOT/'certificates'/(SLUG+'_certificate.json'))")
preamble='''"""Forty-nine independent second-colon cubics on the explicit D L C open.

Replay the fresh original kernel and all finite polynomial identities. No CAS,
sampling or scratch cache is used; only the listed parameter factors are units.
"""
from pathlib import Path
import json,gzip,hashlib,runpy,time,sys
from flint import fmpq,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
SLUG='''+repr(slug)+'''
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for key in ['module_verifier','module_input','witness_bundle','arithmetic_helper']:assert hashlib.sha256((ROOT/literal[key]).read_bytes()).hexdigest()==literal[key+'_sha256']
with gzip.open(ROOT/literal['witness_bundle'],'rt')as stream:witness=json.load(stream)
def decpivot(p):return tuple(p['monomial'])if p['kind']=='coordinate'else{'weights':[(tuple(m),decode(q))for m,q in p['weights']]}
def evaluate(row,pivot):
 if isinstance(pivot,tuple):return row.coefficient(pivot)
 return sum((q*row.coefficient(m)for m,q in pivot['weights']),zerolp)
'''
code=Path('code')/('verify_'+slug+'.py');code.write_text(preamble+src)
p=Path('research_inputs')/(slug+'.json');d=json.loads(p.read_text());d['arithmetic_helper']='code/exact_DLC_parameter_polynomial.py';d['arithmetic_helper_sha256']=hashlib.sha256(Path(d['arithmetic_helper']).read_bytes()).hexdigest();p.write_text(json.dumps(d,indent=2)+'\n');compile(code.read_text(),str(code),'exec');print('PERMANENT49_SYNTAX_PASS')
