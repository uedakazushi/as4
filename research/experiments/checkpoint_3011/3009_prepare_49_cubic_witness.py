from pathlib import Path
import json,gzip,pickle,hashlib,sys
sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx
from importlib import import_module
codec=import_module('2977_native_polynomial_binary');ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['xi','eta']),ordering='lex');slug='scalar_quarter_two_point_balanced_nondeg_form_II_second_saturation_49'
P=json.loads(Path('work/2936_compact5_priority_QQ_Buchberger.json').read_text());S=json.loads(Path('work/2940_selected_new_quartic_basis.json').read_text());Q=json.loads(Path('work/2972_functional_quartic_module.json').read_text());D=json.loads(Path('work/2994_iterated_cubic_extraction.json').read_text());B=json.loads(Path('work/2998_compressed_cubic_module.json').read_text())
def keep(n,keys):return {k:v for k,v in n.items()if k in keys}
fullkeys={'origin','source','sources','reductions','unit_normalization','pivot'};zerokeys={'origin','source','sources','reductions','normalization','pivot'};cubkeys=fullkeys|{'seed_index'}
w={'quartic_Pf_source_common_eta_power':P['source_common_eta_power'],'quartic_Pf_source_normalizations':P['source_normalizations'],'quartic_source_basis_DAG':P['basis_derivation_DAG'],'selected_quartic_equations':[P['nonzero_chart_equations'][r['equation_index']]for r in S['selected']],'full609_additional_DAG':[keep(n,fullkeys)for n in Q['basis_DAG'][480:]],'zero96_DAG':[keep(n,zerokeys)for n in D['zero_basis_DAG']],'cubic33_DAG':D['cubic_DAG'],'compressed49_DAG':[keep(n,cubkeys)for n in B['basis_DAG']],'expected49_manifest':[]}
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as st:
 h=pickle.load(st)
 for i in range(h['basis_count']):
  packed,x,e,loc=pickle.load(st);p=codec.unpack_polynomial(packed,ctx);w['expected49_manifest'].append({'polynomial_sha256':hashlib.sha256(str(p).encode()).hexdigest(),'xi_shift':x,'eta_shift':e,'localized_parameter_shifts':loc,'terms':len(p)})
 assert pickle.load(st)['roundtrips_exact']
wp=Path('research_inputs')/(slug+'_witnesses.json.gz')
with gzip.open(wp,'wt',compresslevel=9)as st:json.dump(w,st,separators=(',',':'))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
dep='code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules.py';inp='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_global_Pfaffian_modules.json';lit={'scope':'Original quartic Pfaffian ideal I over QQ[xi^+-1,eta^+-1,D^-1,L^-1,C^-1], D=xi²-4eta,L=eta-xi+1,C=9eta-2xi²-xi+1. Forty-nine uniformly independent cubics in (I:S²)3, containing original16. Not the full second-colon rank or candidate completeness. No P inverse.','module_verifier':dep,'module_verifier_sha256':sha(dep),'module_input':inp,'module_input_sha256':sha(inp),'witness_bundle':str(wp),'witness_bundle_sha256':sha(wp)};Path('research_inputs',slug+'.json').write_text(json.dumps(lit,indent=2)+'\n');print('49_WITNESS_BYTES',wp.stat().st_size)
# The fixed native arithmetic is closure-bound to its polynomial context.
source=Path('work/2994_DLC_localized_zero_module.py').read_text();a=source.index('localization_factors=');b=source.index('import gzip,hashlib,os,subprocess,itertools',a);part=source[a:b]
# Trim the exploration's following imports/functions: only class and zero/one remain.
part=part[:part.index('zerolp=Laurent(')]+"zerolp=Laurent(ctx.constant(0));one=Laurent(ctx.constant(1))\n"
helper='''"""Exact fixed localization at xi, eta and the three stated parameter factors.

Compact variables are never inverted. Native numerator identities and checked
unit inversion are used by the finite second-saturation replay.
"""\nfrom flint import fmpq_mpoly\n\ndef make_DLC_Laurent_space(ctx):\n g=ctx.gens();assert len(g)==14\n'''+''.join(' '+line+'\n'for line in part.splitlines())+''' def decode(record):
  loc=tuple(record.get('localized_parameter_shifts',(0,0,0)))
  assert len(loc)==3 and all(isinstance(v,int)for v in loc)
  assert isinstance(record['xi_shift'],int)and isinstance(record['eta_shift'],int)
  return Laurent(fmpq_mpoly(record['polynomial'],ctx),record['xi_shift'],record['eta_shift'],loc)
 return Laurent,zerolp,one,decode
'''
Path('code/exact_DLC_parameter_polynomial.py').write_text(helper)
