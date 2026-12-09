from pathlib import Path
import itertools,json,time
s=Path('work/4338_export_boundary_QQ_univariate.py').read_text();s=s[:s.index('Q=[]')];ns={'__file__':str(Path('work/4338_export_boundary_QQ_univariate.py').resolve())};exec(compile(s,'fresh_boundary_C_no_files','exec'),ns);P=ns['pf'](tuple(range(6)));u=ns['u'];ctx=ns['ctx'];zero=ns['zero'];support=[m for m,c in P.to_dict().items()];covers=[]
for size in range(1,9):
 for subset in itertools.combinations(range(8),size):
  if all(any(m[j+1]for j in subset)for m in support):covers.append(subset)
 if covers:break
print('MINIMAL_P_COORDINATE_COVERS',covers,flush=True);odd=[0,4,7];vals=list(ctx.gens())
for j in odd:vals[j+1]=zero
vanishes=not P.compose(*vals);print('P_VANISHES_AT_ODD_COORDINATES_ZERO',vanishes,flush=True);Path('work/4389_boundary_P_coordinate_cover.json').write_text(json.dumps({'P':str(P),'minimal_covers':[list(v)for v in covers],'odd_coordinate_indices':odd,'P_vanishes_with_odd_coordinates_zero':vanishes},indent=2)+'\n')
