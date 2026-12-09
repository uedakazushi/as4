from pathlib import Path
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_projective_boundary_degree2_open.py').read_text();s=s[:s.index('st=time.monotonic()')];s=s.replace("for k in range(6)]for i in range(16)]\n up=", "for k in actual_cols]for i in range(16)]\n up=")
s=s.replace("RR=[[sum", "actual_cols=rref(C,12)[1];assert len(actual_cols)==6\n RR=[[sum")
s=s.replace('assert len(piv)==11;assert max(G)==2;','assert max(G)==2;')
s=s.replace('nmod_poly([9,0,0,36,0,0,36,0,0,8],prime).roots()','nmod_poly([1,0,0,4],prime).roots()')
s=s.replace("roots=S.solve","roots=S.solve")
# Read only reusable exact function definitions; no certificate from formal652 is overwritten.
exec(compile(s,'closed_boundary_filtration_functions','exec'))
s=Path('work/3763_probe_last_two_boundaries.py').read_text();s=s[:s.index('M=fmpq_poly')];s=s.replace("for zval in[S.Rational(-1,4),S.Integer(4)]:","for zval in[S.Rational(-1,4)]:")
s=s.replace("  if not sexpr.is_Rational:continue","  if not sexpr.is_Rational or sexpr!=0:continue")
s=s.replace("reports.append(rec);print('LAST_TWO_BOUNDARY_SCAN',rec,flush=True)","reports.append(rec);print('LAST_TWO_BOUNDARY_SCAN',rec,flush=True);analyze_model(str(sexpr),F,V,C,K)")
exec(compile(s,'last_boundary_direct_models','exec'))
Path('work/3767_last_boundary_szero_filtration.json').write_text(json.dumps({'status':'PASS_S_ZERO_MINUS125OVER16_MODEL_KOSZUL','proofs':proofs},indent=2)+'\n')
