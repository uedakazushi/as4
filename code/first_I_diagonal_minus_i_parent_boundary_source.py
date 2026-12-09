"""Actual parent source on the remaining parameter/parent boundary pieces.

Native100degree/40000bits/100000terms/1mproducts;120s/600s/2GiB.
No AS conclusion without positive identities and endpoint pole audit.
"""
import itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(branch='Bpoint'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n s'if branch=='Bpoint'else's b'));z,o=K.zero,K.one;ii=K('I')
 if branch=='Bpoint':n,s=[K(a)for a in K.parameters];e=[z,o,z,z]
 else:
  s,b=[K(a)for a in K.parameters]
  if branch=='Apole':n=1-s;e=[o,b,z,z]
  else:assert branch=='Cpole';n=1+s;e=[z,b,o,z]
 def par(q):
  p=lambda a:sum((K(v)*n**int(m[0])*s**int(m[1])for m,v in a),z)
  return(p(q['real'])+ii*p(q['imag']))/p(q['den'])
 r=json.load(open(ROOT/'work/first_I_diagonal_full_original_J_descended_source.json'));cr=json.load(open(ROOT/'work/first_I_diagonal_full_original_C_coefficient_frame.json'));F=[[par(q)for q in row]for row in r['actual_descended_frame']];Cb=[[[par(q)for q in row]for row in C]for C in cr['new_C_basis']];v=[z,s-2,z,o];g=[sum((((1+ii)*v[a]*e[b]-(1-ii)*e[a]*v[b])*F[4*a+b][j]for a,b in itertools.product(range(4),repeat=2)),z)/ii for j in range(12)];M=[[sum((Cb[j][a][d]*g[d]for d in range(12)if Cb[j][a][d]and g[d]),z)for j in range(12)]for a in range(12)];N=[[sum((Cb[j][a][d]*g[d]for d in range(6)if Cb[j][a][d]and g[d]),z)for j in range(12)]for a in range(6)];assert all(not q.imag for row in M+N for q in row);out={'status':'EXACT_MINUS_I_PARENT_BOUNDARY_SOURCE_NO_AS_CONCLUSION','branch':branch,'parameters':[str(a)for a in K.parameters],'n':encode(n),'s':encode(s),'parent_e':[encode(q)for q in e],'parent_matrix':[[encode(q)for q in row]for row in M],'CSS_times_symmetric_derivative_rows':[[encode(q)for q in row]for row in N],'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_boundary_{branch}_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'Bpoint')
