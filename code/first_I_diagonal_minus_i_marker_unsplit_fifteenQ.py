"""Unsplit original8Q over the regular nil-root/parent-marker cover.

xi=u-1/u is already rational; no even/odd enlargement of the row space.
Native100degree/40000bit/100000terms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run(branch='quadratic'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_tensor_frame.json'));K=Field(*sp.symbols(' '.join(r['parameters'])));z,o=K.zero,K.one
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 n,t=dec(r['n']),dec(r['t']);raw=[[dec(q)for q in row]for row in r['original_global_phase_from_six_tensor_coefficients']];qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');C=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));zm=[tuple(int(i==j)for i in range(6))for j in range(6)];Q=[]
 for index,text in enumerate(qd['known_six_quadrics']+[q['quadric']for q in qd['records']]+[qd['reflected_quadric']]):
  if index>=15:break
  out={}
  for m,c in fmpq_mpoly(text,C).to_dict().items():
   co=K(str(c))*n**int(m[12]+m[13])*t**int(m[14]);a,b=[j for j,e in enumerate(m[:12])for unused in range(int(e))];left=[co*raw[a][j]for j in range(6)]
   for i,j in itertools.product(range(6),repeat=2):
    if left[i]and raw[b][j]:
     mm=tuple(a+b for a,b in zip(zm[i],zm[j]));out[mm]=out.get(mm,z)+left[i]*raw[b][j]
  out={m:c for m,c in out.items()if c};Q.append(out);print('MINUS_I_MARKER_UNSPLIT_ORIGINAL_Q',branch,index,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True)
 report={'status':'EXACT_UNSPLIT_ORIGINAL_FIFTEEN_Q_ON_REGULAR_MARKER_SIX_TENSOR_COORDINATES','branch':branch,'parameters':r['parameters'],'Q_labels':list(range(15)),'Q':[[[list(m),encode(c)]for m,c in sorted(q.items())]for q in Q],'actual_main_P':r['actual_main_P'],'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_unsplit_fifteenQ.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],branch,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return report


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'quadratic')
