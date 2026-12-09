from pathlib import Path
import sys,json,gzip,time,itertools,functools
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_third_degree2_Koszul import decode,encode
st=time.monotonic();lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));src=json.load(open('work/5041_fresh_third_source.json'));ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));B=GaussianMultivariateFunctionField(S.Symbol('u'));K=IteratedQuadraticAlgebra(B,2);E=IteratedQuadraticAlgebra(K,decode(lit['s_square'],K));F=IteratedQuadraticAlgebra(E,decode(lit['f_square'],E));Q=IteratedQuadraticAlgebra(F,decode(lit['aux_square'],F));Z=Q.zero;R=[[Q(decode(v,F))for v in row]for row in src['R']];W=[Q(decode(v,F))for v in src['W']];ii=Q(F(S.I));points=[[Z,Q.one,ii,Z],[Z,Q.one,-ii,Z]]+[[decode(v,Q)for v in row]for row in lit['four_cycle_points']];eye=[[Q(int(i==j))for j in range(4)]for i in range(4)]
def mul(a,b):return[sum((R[4*i+j][k]*a[i]*b[j]for i in range(4)for j in range(4)),Z)for k in range(6)]
mp=[[mul(w,p)for w in eye]for p in points];right=[[mul(p,w)for w in eye]for p in points];print('ALL_MATRICES_READY',time.monotonic()-st,flush=True)
def det(rows):
 n=len(rows)
 @functools.cache
 def sub(rr,cc):
  if len(rr)==1:return rows[rr[0]][cc[0]]
  if len(rr)==2:
   i,j=rr;a,b=cc;return rows[i][a]*rows[j][b]-rows[i][b]*rows[j][a]
  pos=min(range(len(rr)),key=lambda k:sum(bool(rows[rr[k]][j])for j in cc));i=rr[pos];rest=rr[:pos]+rr[pos+1:]
  return sum(((-1)**(pos+k)*rows[i][j]*sub(rest,cc[:k]+cc[k+1:])for k,j in enumerate(cc)if rows[i][j]),Z)
 return sub(tuple(range(n)),tuple(range(n)))
def pol(pp):
 d=pp.to_dict();return fmpq_poly([d.get((i,),0)for i in range(max((m[0]for m in d),default=0)+1)])
outpath=Path('work/5043_third_exact_selected_minor_norms.json');out=json.loads(outpath.read_text())if outpath.exists()else{'status':'WIP_EXACT_SELECTED_NORMS','witnesses':{}}
witness=json.load(open('work/5039_fresh_formal722_replay.json'))['positive_full32_norm_witnesses']['witnesses']
for w in witness:
 label=w['label']
 if label in out['witnesses']:continue
 if label.startswith('point_left_'):rows=mp[int(label.split('_')[-1])]
 elif label.startswith('point_right_'):rows=right[int(label.split('_')[-1])]
 elif label.startswith('distinct_points_'):
  a,b=map(int,label.split('_')[-2:]);rows=[points[a],points[b]]
 elif label.startswith('ideal_'):
  ids=ref['ideal_point_subsets'][label.split('_')[1]];rows=[points[j]for j in ids]if label.endswith('degree1')else[v for j in ids for v in mp[j]]
 elif label.startswith('fixed_left_kernel_basis_'):rows=[[decode(v,Q)for v in row]for row in lit['fixed_left_kernels'][label[-1]]]
 elif label=='source_relation_columns':rows=R
 elif label=='outer_first_flattening':rows=[[W[64*i+j]for j in range(64)]for i in range(4)]
 elif label=='outer_second_flattening':rows=[[W[16*i+j]for j in range(16)]for i in range(16)]
 elif label=='outer_top':rows=[[W[w['word']]]]
 elif label.startswith('pair_'):rows=[[decode(lit['pair_left_kernels'][label.split('_')[1]][w['coordinate']],Q)]]
 else:raise ValueError(label)
 selected=[[rows[i][j]for j in w['columns']]for i in w['rows']]if 'rows'in w else rows
 before=time.monotonic();v=det(selected);assert v;print('DETERMINANT_EXACT',label,len(selected),time.monotonic()-before,time.monotonic()-st,flush=True)
 n=full_norm(v);nr=n.real*n.real+n.imag*n.imag;nd=n.den*n.den;g=nr.gcd(nd);nr=nr//g;nd=nd//g;pnum,pden=pol(nr),pol(nd);out['witnesses'][label]={'minor':w,'num':str(pnum),'den':str(pden),'num_coefficients':list(map(str,pnum)),'den_coefficients':list(map(str,pden)),'num_factors':[[str(f),e]for f,e in pnum.factor()[1]],'den_factors':[[str(f),e]for f,e in pden.factor()[1]],'total_seconds':time.monotonic()-st};outpath.write_text(json.dumps(out,indent=2)+'\n');print('NORM_EXACT_FACTORED',label,pnum.degree(),pden.degree(),time.monotonic()-st,flush=True)

for label,row in out['witnesses'].items():
 
 from flint import fmpq
 def oldpoly(txt):
  pc=B.context;pp=__import__('flint').fmpq_mpoly(txt.replace('x','u'),pc);return pol(pp)
 p,q=oldpoly(row['num']),oldpoly(row['den']);prime=65537;cv=lambda v:int(v.numerator)*pow(int(v.denominator),-1,prime)%prime;assert cv(p(63))*pow(cv(q(63)),-1,prime)%prime==row['minor']['full32_norm_mod_p'],('NORM_REDUCTION_MISMATCH',label)
out['status']='PASS_ALL59_SELECTED_EXACT_NORMS_WITH_INDEPENDENT_FINITE_REDUCTION_COMPARISON';outpath.write_text(json.dumps(out,indent=2)+'\n');print(out['status'],time.monotonic()-st,flush=True)
