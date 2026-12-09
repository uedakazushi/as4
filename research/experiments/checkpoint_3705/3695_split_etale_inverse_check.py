import sys,importlib.util,sympy as s
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
spec=importlib.util.spec_from_file_location('inverse','work/3693_inverse_over_etale_algebra.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
B=GaussianMultivariateFunctionField(s.Symbol('dummy'));F=NativeQuadraticFunctionField(B,B.one);e=(F.one+F.generator)/2;f=(F.one-F.generator)/2;assert not e.norm()and not f.norm()
def unit(n):
 assert n
A=[[e,f],[f,e]];I,det=m.division_free_inverse_rows(A,F,unit);assert I==A and det==F.generator
A3=[[e,f,F.zero],[f,e,F.zero],[F.zero,F.zero,F.one]];I,det=m.division_free_inverse_rows(A3,F,unit);assert I==A3
try:m.division_free_inverse_rows([[e,F.zero],[F.zero,F.one]],F,unit)
except AssertionError:pass
else:raise AssertionError('Nonunit determinant accepted')
print('PASS_SPLIT_ETALE_NO_UNIT_ENTRIES_IN_FIRST_COLUMN_INVERTIBLE_2_AND3_MATRICES_AND_NONUNIT_CONTROL')
