from pathlib import Path
s=Path('work/4938_resonant_other_s_u_finite_Koszul.py').read_text();s=s[:s.index('errors=[]')];s=s.replace("rec=verify_full_models(Path.cwd())['models'][0]","rec=verify_full_models(Path.cwd())['models'][2]")
start=s.index('Et=IteratedQuadraticAlgebra');end=s.index("Z=F.zero;family=")
s=s[:start]+"Et=IteratedQuadraticAlgebra(K,decode(rec['monic_s_quadratic_discriminant'],K));af=decode(rec['f_square_in_full_rank2_s_algebra'],Et);F=IteratedQuadraticAlgebra(Et,af);V=[decode(v,F)for v in rec['V']];assert V[5]==F.generator and V[11]==F.one;"+s[end:]
s=s.replace("FU=IteratedQuadraticAlgebra(KU,descend_K(F.square/h**2))","EU=IteratedQuadraticAlgebra(KU,descend_K(Et.square))\ndef descend_E(v):return NativeQuadraticFraction(EU,descend_K(v.a),descend_K(v.b))\nFU=IteratedQuadraticAlgebra(EU,descend_E(F.square/Et(h)**2))").replace("NativeQuadraticFraction(FU,descend_K(v.a*h**power),descend_K(v.b*h**(power+1)))","NativeQuadraticFraction(FU,descend_E(v.a*Et(h)**power),descend_E(v.b*Et(h)**(power+1)))")
s=s.replace('OTHER_S_ORIGINAL_MODEL_READY','THIRD_COMPONENT_ORIGINAL_MODEL_READY')
s+='''
def encode(v):
 if isinstance(v,GaussianMultivariateFraction):return {'real':str(v.real),'imag':str(v.imag),'den':str(v.den)}
 return [encode(v.a),encode(v.b)]
cache={'W':[encode(v)for v in W],'R':[[encode(v)for v in row]for row in R],'s_square':encode(EU.square),'f_square':encode(F.square),'seconds':time.monotonic()-st}
Path('work/4997_third_component_exact_u_model.json').write_text(json.dumps(cache,indent=2)+'\\n');print('PASS_THIRD_EXACT_U_MODEL_CACHED',time.monotonic()-st,flush=True)
for chart in [0,3]:
 try:
  Q,psi,up,um=point_quadratic(F,R,chart)
  cache.update(chart=chart,aux_square=None if Q is F else encode(Q.square),psi=[encode(v)for v in psi]);Path('work/4997_third_component_exact_u_points.json').write_text(json.dumps(cache,indent=2)+'\\n');print('PASS_THIRD_GENERIC_POINT_QUADRATIC',chart,Q is F,time.monotonic()-st,flush=True);break
 except(AssertionError,ZeroDivisionError,StopIteration)as exc:print('THIRD_POINT_CHART_FAILURE',chart,repr(exc),flush=True)
'''
Path('work/4997_third_component_u_preparation.py').write_text(s)
