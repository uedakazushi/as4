from pathlib import Path
import subprocess,json,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
X=k+7;Y=t+7
cases=[('unit',[X,Y,X*Y-1],True),('saturated_unit',[X,k*Y,X*Y-(k+1)],True),('proper',[X,Y],False)]
def p(ts):return S.Poly.from_dict({(a,b):S.Rational(c)for a,b,c in ts},k,t,domain='QQ')
for name,polys,positive in cases:
 rows=[dict(source=10+i,q='1',e=[0]*21,N=[[a,b,str(c)]for(a,b),c in S.Poly(v,k,t).terms()])for i,v in enumerate(polys)]
 base='work/8216_control_'+name;inp=base+'_input.json';out=base+'_output.json'
 Path(inp).write_text(json.dumps(dict(input_raw_sha256='control_only',word=16,records=rows)))
 subprocess.run(['.venv/bin/python','work/8216_lifted_S21_row_ideal.py',inp,out],check=True,timeout=15)
 r=json.load(open(out));assert r['status'].startswith('POSITIVE')==positive
 if positive:
  total=sum((p(a['polynomial_weight'])*p(a['actual_N'])for a in r['coefficients']),S.Poly(0,k,t,domain='QQ'));U=p(r['target_unit_N'])
  assert total==U and U==S.Poly(S.prod(f**e for f,e in zip(SF,r['target_known_S21_powers'])),k,t,domain='QQ')
  bad=list(r['coefficients']);bad[0]=dict(bad[0],actual_N=[[0,0,'99']])
  assert sum((p(a['polynomial_weight'])*p(a['actual_N'])for a in bad),S.Poly(0,k,t,domain='QQ'))!=U
Path('work/8216_lifted_row_ideal_certificate.json').write_text(json.dumps(dict(status='PASS_LIFTED_ROW_IDEAL_UNIT_AND_S21_SATURATION_INDEPENDENT_SYMPY_PROPER_IDEAL_NO_FALSE_UNIT_TAMPER_REJECT',cases=3,unknown_polynomial_inverse_used=False,full_module_proof_claimed=False),indent=2)+'\n')
print('LIFTED_S21_ROW_IDEAL_CONTROLS_PASS')
