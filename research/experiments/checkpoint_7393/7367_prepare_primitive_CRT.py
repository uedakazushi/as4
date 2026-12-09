from pathlib import Path
s=Path('work/7364_CRT_prioritized_kernel_columns.py').read_text()
s=s.replace("accepted=[];failures=[]", "scaling=json.load(open('work/7361_primitive_integer_column_scalars.json'));scales=list(map(Fraction,scaling['column_scales']));assert len(scales)==nv\nfor p in primes:\n assert all(q.numerator%p and q.denominator%p for q in scales)\naccepted=[];failures=[]")
s=s.replace("column=dict(d['complete_modular_kernel'][j]);inverse=pow(modulus,-1,p)", "rawcol=dict(d['complete_modular_kernel'][j]);df=scales[signature[j]];column={}\n  for i,v in rawcol.items():\n   ratio=df/scales[i];column[i]=v*(ratio.numerator%p)*pow(ratio.denominator,-1,p)%p\n  inverse=pow(modulus,-1,p)")
s=s.replace("QQ_coefficients=co,", "QQ_coefficients=[str(Fraction(q)*scales[i])for i,q in enumerate(co)],scaled_QQ_coefficients=co,")
s=s.replace("degree=base['degree'],strategy=base['strategy'],variables", "primitive_integer_column_scaling_binding='work/7361_primitive_integer_column_scalars.json',degree=base['degree'],strategy=base['strategy'],variables")
Path('work/7367_primitive_scaled_CRT.py').write_text(s)
import json,subprocess
paths=json.load(open('work/7364_24_prime_input_paths.json'))
assert isinstance(paths,list)
with open('work/7367_primitive_scaled_CRT.txt','w')as f:subprocess.run(['.venv/bin/python','work/7367_primitive_scaled_CRT.py','work/7367_primitive_scaled_CRT','work/7363_nonzero_evaluation_selected_kernel_columns.json',*paths],stdout=f,stderr=subprocess.STDOUT,check=True)
