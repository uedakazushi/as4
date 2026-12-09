from pathlib import Path
import sys,json,time
sys.path.insert(0,'code')
from diagonal_all_closed_Koszul_cover import replay_generic_branch,replay_local_cover
st=time.monotonic();records=json.load(open('work/4704_generic_diagonal_basis_trace_filtration.json'));local=json.load(open('work/4705_diagonal_local_unit_minor_cover.json'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));out=[]
for rec in records:
 generic,model=replay_generic_branch(Path.cwd(),rec,ref);covers=[replay_local_cover(Path.cwd(),rec,r,generic,model,ref) for r in local if r['branch']==rec['branch']];assert len(covers)==(10 if rec['branch']=='h1' else 11);out.append({'generic':generic,'local_covers':covers});Path('work/4718_permanent_diagonal_cover_report.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS_PERMANENT_GENERIC_DIAGONAL_BOTH_BRANCHES_AND_ALL21_LOCAL_UNIT_NORM_COVERS',time.monotonic()-st,flush=True)
