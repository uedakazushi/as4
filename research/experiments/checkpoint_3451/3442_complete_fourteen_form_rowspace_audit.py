from pathlib import Path
import json,gzip,time,sympy as s
st=time.monotonic();ell=s.Symbol('ell');v=s.symbols('v0:12');raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));F=s.Matrix([[s.diff(s.sympify(p,locals={'ell':ell}),x)for x in v]for p in raw['forms']]);model=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());H=s.eye(12)
for r in model['ten_linear_conditions_on_both_candidates']:j=r['coordinate'];H[j,10]=-s.sympify(r['intercept_v10']);H[j,11]=-s.sympify(r['slope_v11'])
J=[1,2,3,4,5,7,8,9];HH=H.extract(J,range(12));assert HH[:,J]==s.eye(8);meta=json.loads(Path('work/3323_formIII_double_parity_sparse.json').read_text());prim=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());E=s.Matrix([[s.sympify(c)for c in row]for row in meta['compact_E']]);cf=[s.sympify(c)for c in prim['column_contents']];Mapinv=s.diag(*cf)*E;original=(F*Mapinv).applyfunc(s.cancel);A=original[:,J];res=(original-A*HH).applyfunc(s.cancel);assert res==s.zeros(14,12)
for c in A:
 if not c:continue
 den=s.Poly(s.denom(s.cancel(c)),ell,domain=s.QQ)
 for q in [s.Poly(ell,ell),s.Poly(ell-1,ell),s.Poly(ell+1,ell)]:
  while den.degree()>0 and not den.rem(q):den=den.exquo(q)
 assert den.degree()==0
out={'status':'PASS_FULL_ALL_CLOSED_R_UNIT_FORWARD_ROWSPACE_IDENTITIES','forward_coefficients':[[str(c)for c in row]for row in A.tolist()],'all168_forward_component_identities_zero':True,'coefficient_denominators_only_lambda_lambda_pm_one_units':True,'conclusion':'Completes the converse direction of3371: original eight planes imply all fourteen projected forms over R. Together with3371 recovery, true equivalence on lambda*(lambda²-1) unit open. This is purely linear and does not prove either set necessary in the AS locus.','seconds':time.monotonic()-st};Path('work/3442_complete_fourteen_form_rowspace_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],time.monotonic()-st,flush=True)
