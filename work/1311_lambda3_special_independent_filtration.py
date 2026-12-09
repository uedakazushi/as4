import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from numberfield_sympy_backend_1311 import certify_apolar_linear_filtration
rec=json.loads(Path('work/1308_lambda3_special_exact_filtration_report.json').read_text());a=s.Symbol('T');mod=a**4+s.Rational(12,5)*a*a+s.Rational(72,5);ip=(-5*a*a-6)/18
assert s.rem(s.together(ip*ip+1).as_numer_denom()[0],mod,a)==0

def conv(c):return s.expand(s.sympify(c,locals={'T':a}).xreplace({s.I:ip}))
W=s.Matrix([[conv(c)for c in row]for row in rec['W']]);spaces={int(j):s.Matrix([[conv(c)for c in row]for row in rows])if rows else s.zeros(0,4)for j,rows in rec['subspaces'].items()};points=[s.Matrix([conv(c)for c in p])for p in rec['points']];table={int(j):tuple(row)for j,row in rec['colon_table'].items()};print('INDEPENDENT_NUMBER_FIELD_START',flush=True);report=certify_apolar_linear_filtration(W,a,spaces,points,table,570,modulus=mod,sample_prime=rec['sample_prime'],sample_a=rec['sample_T']);Path('work/1311_lambda3_special_independent_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');print('INDEPENDENT_NUMBER_FIELD_FILTRATION_PASS',flush=True)
