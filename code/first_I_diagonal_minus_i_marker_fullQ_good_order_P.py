"""Positive exact P membership in original Q3 on -i support source.

Primitive Q rows and small degreewise remainders. Scalarproof1600degree/
250000bits/100000terms/1mproducts;source100 unchanged;120s/600s/2GiB.
No closed-pole coverage without separate actual endpoint audit.
"""
import itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode,primitive
from first_I_reflected_regular_points import ROOT


def run(branch='linear'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_unsplit_fifteenQ.json'));K=ScalarField(*sp.symbols(' '.join(r['parameters'])));z,o=K.zero,K.one
 def dec(c):
  pol=lambda a:K.context.from_dict({tuple(m):fmpq(v)for m,v in a});return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
 Qraw=[{tuple(m):dec(c)for m,c in q}for q in r['Q']];P={tuple(m):dec(c)for m,c in r['actual_main_P']};Q=[];scales=[]
 for q in Qraw:
  prim,scale=primitive(q,K);Q.append(prim);scales.append(scale)
 p=1009;vals=[2,3]if branch=='linear'else[3,2]
 def sample(c):
  ev=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*__import__('math').prod(pow(q,int(e),p)for q,e in zip(vals,m))for m,v in a.to_dict().items())%p
  den=ev(c.den);assert den;return(ev(c.real)+469*ev(c.imag))*pow(den,-1,p)%p
 perm=[0,3,5,2,1,4];key=lambda m:tuple(m[j]for j in perm);mons2=sorted([tuple(w.count(j)for j in range(6))for w in itertools.combinations_with_replacement(range(6),2)],key=key,reverse=True);RR,rank=nmod_mat([[sample(q.get(m,z))for q in Q]for m in mons2],p).rref();sel=[next(j for j in range(len(Q))if RR[i,j])for i in range(rank)];assert rank in[14,15];A=[[Q[j].get(m,z)for m in mons2]for j in sel];AR,ar=nmod_mat([[sample(c)for c in row]for row in A],p).rref();piv=[next(j for j in range(21)if AR[i,j])for i in range(ar)];assert ar==rank;T=[[K(int(i==j))for j in range(rank)]for i in range(rank)]
 def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict())+len(c.den.to_dict()),max(c.real.degrees()+c.imag.degrees()+c.den.degrees()))
 for k,col in enumerate(piv):
  _,j=min((score(A[i][col]),i)for i in range(k,rank)if A[i][col]);A[k],A[j]=A[j],A[k];T[k],T[j]=T[j],T[k];a=A[k][col];A[k]=[c/a for c in A[k]];T[k]=[c/a for c in T[k]]
  for j in range(rank):
   if j!=k and A[j][col]:
    a=A[j][col];A[j]=[v-a*w for v,w in zip(A[j],A[k])];T[j]=[v-a*w for v,w in zip(T[j],T[k])]
  print('MINUS_I_SUPPORT_POSITIVE_Q2',branch,k,'seconds',time.monotonic()-st,'scalar',K.max_degrees,flush=True)
 G=[{m:c for m,c in zip(mons2,row)if c}for row in A];heads=[max(q,key=key)for q in G];assert all(G[i][heads[i]]==1 for i in range(rank));units=[tuple(int(i==j)for i in range(6))for j in range(6)];q=dict(P);trace=[];GP=[[z]*6 for i in range(rank)];rem={}
 while q:
  m=max(q,key=key);co=q[m];j=next((j for j,h in enumerate(heads)if all(a<=b for a,b in zip(h,m))),None)
  if j is None:rem[m]=co;del q[m]
  else:
   sh=tuple(b-a for a,b in zip(heads[j],m));var=units.index(sh);GP[j][var]+=co;trace.append([j,var,encode(co)])
   for mm,c in G[j].items():
    nn=tuple(a+b for a,b in zip(mm,sh));q[nn]=q.get(nn,z)-co*c
    if not q[nn]:del q[nn]
 print('MINUS_I_FULL_Q_GOOD_ORDER_P_NF',branch,'G2terms',sum(map(len,G)),'P_remainder_terms',len(rem),'steps',len(trace),'seconds',time.monotonic()-st,flush=True);assert not rem
 TP=[[z]*6 for j in range(len(Qraw))]
 for i in range(rank):
  for h in range(6):
   if GP[i][h]:
    for j in range(rank):
     if T[i][j]:TP[sel[j]][h]+=GP[i][h]*T[i][j]/scales[sel[j]]
 out={'status':'EXACT_FULL_ORIGINAL_Q2_GOOD_MONOMIAL_ORDER_P_DIVISION_WEIGHTS_WIP_AWAITING56_INTEGER_REPLAY','branch':branch,'parameters':r['parameters'],'phase_variable_order':perm,'selected_Q_indices':sel,'positive_primitive_Q2_transform':[[encode(c)for c in row]for row in T],'primitive_Q_scalars':[encode(c)for c in scales],'positive_monic_Q2':[[[list(m),encode(c)]for m,c in sorted(q.items())]for q in G],'P_positive_Q2_division_trace':trace,'P_Q2_remainder_exact_zero':True,'positive_original_Q_times_six_variables':[[encode(c)for c in row]for row in TP],'actual_main_P':r['actual_main_P'],'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_fullQ_good_order_P_weights_WIP.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'scalar',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'linear')
