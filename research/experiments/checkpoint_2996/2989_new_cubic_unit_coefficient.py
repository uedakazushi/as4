from pathlib import Path
import sys,json,gzip,pickle
sys.path[:0]=['code','work']
from importlib import import_module
from flint import fmpq_mpoly_ctx
from exact_laurent_parameter_polynomial import LaurentParameterPolynomialSpace
ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['xi','eta']),ordering='lex');sp=LaurentParameterPolynomialSpace(ctx,12);codec=import_module('2977_native_polynomial_binary')
with gzip.open('work/2983_iterated_cubic.binary.gz','rb')as st:h=pickle.load(st);c=codec.read_element(st,sp)
units=[(tuple(map(int,m)),p.encode())for m,p in c.groups().items()if p.unit()];print('NEW_CUBIC_UNIT_COORDINATES',len(units),units[:5],flush=True)
D=json.loads(Path('work/2983_iterated_cubic_extraction.json').read_text());i=D['cubic_DAG'][0]['source'];used=[n['source']for n in D['zero_basis_DAG']];print('CUBIC_SOURCE',i,'SOURCE_NOT_USED_BY_ANY_ZERO_BASIS',i not in used)
Path('work/2989_new_cubic_unit_coefficient.json').write_text(json.dumps({'unit_coefficients':units,'cubic_source':i,'not_selected_zero_basis_source':i not in used},indent=2)+'\n')
