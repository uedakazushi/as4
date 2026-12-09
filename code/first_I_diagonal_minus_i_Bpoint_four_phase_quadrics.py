"""Fresh original Q15 in actual six-phase -i parent support coordinates.

Q J-closure (revision140) justifies both xi projections. No exclusion yet.
Native100degree/40000bits/100000terms/1mproducts;120s/600s/2GiB.
"""
import itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def run(branch='linear'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_four_phase_source.json'));d=json.load(open(ROOT/'work/first_I_diagonal_full_original_J_descended_source.json'));f=json.load(open(ROOT/'work/first_I_diagonal_full_original_C_coefficient_frame.json'));K=Field(*sp.symbols(' '.join(r['parameters'])));z,o=K.zero,K.one;ii=K('I')
 def dec(q):
  pol=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,pol(q['real']),pol(q['imag']),pol(q['den'])))
 n,s=dec(r['n']),dec(r['s']);E=NativeQuadraticFunctionField(K,s*s-4)
 def par(q):
  pol=lambda a:sum((K(v)*n**int(m[0])*s**int(m[1])for m,v in a),z)
  return(pol(q['real'])+ii*pol(q['imag']))/pol(q['den'])
 T=[[par(q)for q in row]for row in f['new_phase_to_old_descended_phase']];B=[[dec(q)for q in row]for row in r['parent_kernel_basis']];TB=[[sum((T[i][j]*B[j][h]for j in range(12)if T[i][j]and B[j][h]),z)for h in range(4)]for i in range(12)];phase=[[NativeQuadraticFraction(E,par(q[0]),par(q[1]))for q in row]for row in d['original_phase_to_descended_phase']];raw=[[sum((phase[i][j]*E(TB[j][h])for j in range(12)if phase[i][j]and TB[j][h]),E.zero)for h in range(4)]for i in range(12)];qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');C=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));zm=[tuple(int(i==j)for i in range(4))for j in range(4)];Q=[];labels=[]
 for index,text in enumerate(qd['known_six_quadrics']+[q['quadric']for q in qd['records']]+[qd['reflected_quadric']]):
  if index>=8:break
  out={}
  for m,c in fmpq_mpoly(text,C).to_dict().items():
   co=E(K(str(c))*n**int(m[12]+m[13])*s**int(m[14]));a,b=[j for j,ex in enumerate(m[:12])for unused in range(int(ex))];left=[co*raw[a][j]for j in range(4)]
   for i,j in itertools.product(range(4),repeat=2):
    if left[i]and raw[b][j]:
     mm=tuple(a+b for a,b in zip(zm[i],zm[j]));out[mm]=out.get(mm,E.zero)+left[i]*raw[b][j]
  for parity in range(2):
   q={m:(c.a if parity==0 else c.b)for m,c in out.items()if(c.a if parity==0 else c.b)}
   if q:Q.append(q);labels.append([index,'even'if parity==0 else'odd'])
  print('MINUS_I_SUPPORT_ORIGINAL_Q',branch,index,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True)
 ep=lambda q:[[list(m),encode(c)]for m,c in sorted(q.items())];out={'status':'EXACT_ORIGINAL_Q15_J_EVEN_ODD_IN_MINUS_I_SUPPORT_SIX_PHASE_SOURCE','branch':branch,'parameters':r['parameters'],'actual_original_global_phase_from_six_phase':[[encode(q)for q in row]for row in raw],'Q_labels_original_J_even_odd':labels,'Q':[ep(q)for q in Q],'actual_main_P':r['actual_main_P'],'actual_SchurPf8':r['actual_SchurPf8'],'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_four_phase_quadrics.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'linear')
