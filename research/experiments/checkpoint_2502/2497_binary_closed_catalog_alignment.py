"""Align the original closed T=1 representative with the uniform binary coordinates."""
import sys,json,runpy,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py',init_globals={'AS4_WRITE_CERTIFICATE':False});record=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_one_kernel.json').read_text());oldN=s.Matrix([[s.Rational(c)for c in row]for row in record['kernel']]);cert=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_binary_one_complete_certificate.json').read_text());oldv=s.Matrix([s.sympify(c)for c in cert['representative_values']]);oldUpper=oldN*oldv;newN=s.Matrix(ns['N']).subs(ns['t'],1);free=ns['rec']['free'];K=s.QQ.algebraic_field(s.I,s.sqrt(6));NN=DM.from_Matrix(newN).convert_to(K);UU=DM.from_Matrix(oldUpper).convert_to(K);newv=NN.extract(free,range(12)).inv()*UU.extract(free,[0]);assert NN*newv==UU;v=[row[0]for row in newv.to_list()];D=3*v[1]+2*v[8];assert D;mu=v[9]/D;eta=(48*mu+18)/6;Y=eta
print('T1_CATALOG_ALIGNMENT','MU',str(K.to_sympy(mu)),'ETA_Y',str(K.to_sympy(Y)),flush=True)
assert mu in [K.zero,K.convert(s.Rational(-3,4))]
report={'status':'PASS','scope':'Exact old full T1 AS representative coordinate change into uniform N(1); fixes elliptic Y sign. Not a new AS theorem.','old_kernel_times_old_v_equals_uniform_kernel_times_new_v':True,'mu':str(K.to_sympy(mu)),'T':1,'Y':str(K.to_sympy(Y)),'D':str(K.to_sympy(D)),'uniform_normalized_v':[str(K.to_sympy(c/D))for c in v],'seconds':time.monotonic()-start};Path('work/2497_binary_closed_catalog_alignment.json').write_text(json.dumps(report,indent=2)+'\n')
