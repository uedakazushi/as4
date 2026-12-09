from pathlib import Path
import ast,textwrap,json,gzip,time,sys,hashlib
sys.path.insert(0,'code')
from flint import fmpq,fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
import sympy as sp

def derive_n_inventory(parent_verifier):
    st0=time.monotonic();path=parent_verifier;source=path.read_text();head=source[:source.index('def run_branch')];body=source[source.index('def run_branch'):source.index("reports=[run_branch")];body=body[:body.index('    found=False')]+"    return locals()\n";ns={'__file__':str(path.resolve())};exec(compile(head+body,'closed_open_source_prefix_no_certificate_tail','exec'),ns)
    outputs=[]
    for branch in ['rational','quadratic']:
     data=ns['run_branch'](branch);B,H,F,Q=[data[k]for k in ['B','H','F','Q']];nv=sp.Symbol('n');ctx=B.context;inventory={};seen=set();regular=set();regular_count=0
     def remember(poly,reason):
      assert poly;poly=poly/poly.leading_coefficient();key=str(poly)
      if key in seen:return
      seen.add(key)
      for q,e in poly.factor()[1]:
       if q.is_constant():continue
       q=q/q.leading_coefficient();kk=str(q);rec=inventory.setdefault(kk,{'polynomial':kk,'degree':int(q.degrees()[0]),'reasons':[]})
       if reason not in rec['reasons']:rec['reasons'].append(reason)
     def rb(c,why):
      nonlocal regular_count
      key=str(c.den)
      if key in regular:return
      regular.add(key);remember(c.den,'regular_'+why)
     def rh(c,why):rb(c.a,why);rb(c.b,why)
     def rf(c,why):rh(c.a,why);rh(c.b,why)
     for q in [H.square,F.square.a,F.square.b]:rb(q,'quadratic_coefficient_algebra')
     for row in data['C']+data['frame']+data['R']:
      for c in row:rf(c,'original_tensor_and_relation_coefficients')
     for c in data['V']+[data['bq'],data['cq'],Q.square]:rf(c,'coordinates_and_auxiliary_point_quadratic')
     lit=json.loads(gzip.decompress(Path(ns['newinp'][branch+'_literal']).read_bytes()))
     def db(d):
      def pp(ls):return ctx.from_dict({(int(j),):fmpq(c)for j,c in ls})
      return GaussianMultivariateFraction(B,pp(d['real']),pp(d['imag']),pp(d['den']))
     def df(v):return NativeQuadraticFraction(F,NativeQuadraticFraction(H,db(v[0]),db(v[1])),NativeQuadraticFraction(H,db(v[2]),db(v[3])))
     for row in lit['points']:
      for v in row:rf(df(v[:4]),'literal_point');rf(df(v[4:]),'literal_point')
     for v in lit['pivot_norms']:
      norm=df(v);rf(norm,'inverse_norm_coefficient');z=norm.norm().norm();remember(z.real*z.real+z.imag*z.imag,'inverse_norm_absolute_numerator');remember(z.den,'inverse_norm_absolute_denominator')
     # P-unit, nonzero coordinate and reduced branch conditions.
     for c in [data['initpf'](tuple(range(6))),data['ss'],data['ff']]:
      rf(c,'P_and_normalization');z=c.norm().norm();remember(z.real*z.real+z.imag*z.imag,'P_and_coordinates_unit');remember(z.den,'P_and_coordinates_unit_denominator')
     remember(ctx.from_dict({(1,):fmpq(1)}),'nonzero_parameter')
     out={'branch':branch,'status':'EXACT_FINITE_CLOSED_CONSTRUCTED_AS_OPEN_N_FACTOR_INVENTORY','factors':list(inventory.values()),'factor_count':len(inventory),'total_squarefree_degree':sum(v['degree']for v in inventory.values()),'unique_denominators_checked':len(regular),'inverse_norms_checked':len(lit['pivot_norms'])};outputs.append(out);print('CLOSED_XY_ONE_N_FACTOR_INVENTORY',branch,out['factor_count'],out['total_squarefree_degree'],len(regular),flush=True)
    return {'status':'EXACT_N_PARAMETER_OPEN_INVENTORY_NOT_YET_DESCENDED_TO_Q','records':outputs,'parent_verifier_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'seconds':time.monotonic()-st0}
