"""Independent native-SymPy cross-check of the FLINT Q(i)(x) backend."""
import hashlib
import json
from pathlib import Path
import sympy as s
from exact_gaussian_univariate import GaussianUnivariateField

ROOT = Path(__file__).resolve().parents[1]
x = s.Symbol('x')
field = GaussianUnivariateField(x)
reference = s.QQ_I.frac_field(x)
examples = [x+s.I, (x*x+2*s.I)/(x-s.I),
            (1+s.I*x**3)/(x*x+2*x+2), s.Rational(1,3), s.I,
            (x*x+1)/(x*x-2*s.I*x-1)]
count = 0
for a in examples:
    for b in examples:
        aa, bb = field.from_sympy(a), field.from_sympy(b)
        for computed, expected in ((aa+bb,a+b), (aa-bb,a-b), (aa*bb,a*b), (aa/bb,a/b)):
            assert reference.from_sympy(field.to_sympy(computed)) == reference.from_sympy(expected)
            count += 1
certificate = {'status': 'PASS', 'scope': 'Independent rational-function arithmetic comparisons.',
               'identities': count, 'reference': 'Native SymPy QQ_I(x), exact equality.',
               'backend_sha256': hashlib.sha256((ROOT/'code/exact_gaussian_univariate.py').read_bytes()).hexdigest(),
               'limitations': ['A finite arithmetic regression check; mathematical algorithms and each quotient identity are checked separately.']}
(ROOT/'certificates/exact_gaussian_univariate_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n')
print('PASS: 144 independent exact Q(i)(x) arithmetic comparisons')
