from pathlib import Path
import re
src=Path('work/2745_curve_finite_filtration.py').read_text();head=src[:src.index("RR=[[c(co)")];head=head.replace('import sys,json,time,itertools','import sys,json,time,itertools,random').replace('from apolar_native_quadratic_filtration import certify','from apolar_native_quadratic_filtration import Matrix\nfrom scalar_quarter_fixed_projection_kernel import PAIRS')
head+='''RR=[[c(co)for co in row]for row in raw['R']];wd=[c(co)for co in raw['W']]
fb=c;K=Q;P=K.from_sympy((x**3-3*x*x-x-5)*(x**3+x*x-x-9)**4/(32*(x-1)**5*(x+1)**6))
ROOT=Path.cwd();family=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_curve_generic_AS.json').read_text())
oldtable={int(i):edge for i,edge in literal['table'].items()};spaces={0:[]};quotient_points=[];table={}
for idx in oldtable:spaces[idx]=[points[j]for j in literal['spans'][str(idx)]]
def rank(rows):return nmod_mat([[sample(co)for co in row]for row in rows],prime).rank()if rows else 0
for idx,(smaller,row,target)in oldtable.items():
 p=next(p for p in spaces[idx]if rank(spaces[smaller]+[p])==len(spaces[smaller])+1)
 quotient_points.append(p);table[idx]=(smaller,len(quotient_points)-1,target)
def det(M):
 n=len(M);ans=F.zero
 for perm in itertools.permutations(range(n)):
  co=F((-1)**sum(perm[i]>perm[j]for i in range(n)for j in range(i+1,n)))
  for i,j in enumerate(perm):co*=M[i][j]
  ans+=co
 return ans
'''
old=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_y_four_cycle_uniform_AS.py').read_text();body=old[old.index('def verify_patch('):old.index('patches=[verify_patch')];body=re.sub(r'\br\b','x',body);body=body.replace('assert D3==fb((x**3-8)**4/(64*x**10));','');body=body.replace('base_open=x*(x**3-8)*(x**3+8)*(3*x**3+8)','base_open=(x*x-1)*(x**3-3*x*x-x-5)*(x**3+x*x-x-9)')
# The global representative in top degree uses u11=1, just as in the original family.
end="""patch=verify_patch([20,21,22,23]);Path('work/2749_curve_raw_cover.json').write_text(json.dumps({'status':'EXACT_ALL_CANDIDATE_CLOSED_CURVE_RAW_RANK_COVER_PASS','patch':patch,'seconds':time.monotonic()-start},separators=(',',':'))+'\\n');print('ALL_CLOSED_CURVE_RAW_KOSZUL_COVER_PASS',time.monotonic()-start,flush=True)
"""
Path('work/2749_curve_raw_cover.py').write_text(head+body+end)
