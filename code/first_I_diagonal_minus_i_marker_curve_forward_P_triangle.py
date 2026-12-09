"""Small-pivot degree3 originalQ coefficient system for the single target P.

This solves only the necessary P implication, not a full Groebner basis.
Returned coefficients are WIP until independent56coefficient replay.
Scalar1600/250000bits/100000terms/1mproducts,120s/600s/2GiB;matrix2mcells.
"""
import itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode,primitive
from first_I_reflected_regular_points import ROOT


def run(branch='quadratic'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_marker_curve_{branch}_source.json'));K=ScalarField(*map(sp.Symbol,r['parameters']));z,o=K.zero,K.one
 def dec(q):
  p=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,p(q['real']),p(q['imag']),p(q['den'])))
 Qraw=[{tuple(m):dec(c)for m,c in q}for q in r['Q']];Q=[];scales=[]
 for q in Qraw:
  qq,a=primitive(q,K);Q.append(qq);scales.append(a)
 P={tuple(m):dec(c)for m,c in r['actual_main_P']};mons=[tuple(w.count(j)for j in range(6))for w in itertools.combinations_with_replacement(range(6),3)];units=[tuple(int(i==j)for i in range(6))for j in range(6)];labels=[(j,h)for j in range(len(Q))for h in range(6)];rows=[[Q[j].get(tuple(a-b for a,b in zip(m,units[h])),z)for m in mons]for j,h in labels];p=1009;vals=[2]
 def sample(c):
  ev=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*__import__('math').prod(pow(q,int(e),p)for q,e in zip(vals,m))for m,v in a.to_dict().items())%p
  return(ev(c.real)+469*ev(c.imag))*pow(ev(c.den),-1,p)%p
 RR,rank=nmod_mat([[sample(c)for c in row]for row in rows],p).rref();piv=[next(j for j in range(56)if RR[i,j])for i in range(rank)];TR,tr=nmod_mat([[sample(rows[i][j])for i in range(len(rows))]for j in piv],p).rref();assert tr==rank;sel=[next(j for j in range(len(rows))if TR[i,j])for i in range(tr)];A=[[rows[j][h]for j in sel]+[P.get(mons[h],z)]for h in piv];assert len(A)*(len(A)+1)<=2000000;order=list(range(rank))
 def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict())+len(c.den.to_dict()),max(c.real.degrees()+c.imag.degrees()+c.den.degrees()))
 for k in range(rank):
  _,i,col=min((score(A[i][j]),i,j)for i in range(k,rank)for j in range(k,rank)if A[i][j]);A[k],A[i]=A[i],A[k]
  if col!=k:
   for row in A:row[k],row[col]=row[col],row[k]
   order[k],order[col]=order[col],order[k]
  a=A[k][k];A[k]=[c/a for c in A[k]]
  for i in range(k+1,rank):
   if A[i][k]:
    a=A[i][k];A[i]=[v-a*w for v,w in zip(A[i],A[k])]
  if k%5==4:print('MINUS_I_DIRECT_Q3_TARGET_SYSTEM',branch,k,'rank',rank,'seconds',time.monotonic()-st,'scalar',K.max_degrees,flush=True)
 out={'status':'EXACT_FORWARD_ONLY_TARGET_SYSTEM_TRIANGLE_WIP_BACKSUB_AND56_REPLAY_PENDING','branch':branch,'parameters':r['parameters'],'selected_primitive_Q_times_variable_labels':[list(labels[j])for j in sel],'primitive_Q':[[[list(m),encode(c)]for m,c in sorted(q.items())]for q in Q],'primitive_Q_scalars':[encode(a)for a in scales],'actual_main_P':r['actual_main_P'],'source_selected_coefficient_columns':piv,'small_pivot_variable_order':order,'upper_triangle':[[[j,encode(c)]for j,c in enumerate(row)if c]for row in A],'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_marker_curve_{branch}_forward_P_triangle_WIP.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'scalar',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'linear')
