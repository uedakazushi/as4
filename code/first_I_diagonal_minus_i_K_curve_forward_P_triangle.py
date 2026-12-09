"""Single original P target over the remaining quadratic K function field.

Primitive rows and forward elimination only. Independent56 original
coefficient replay remains required. Scalar1600degree/250000bit;
100000terms/1mproducts;120s/600s/2GiB;matrix2mcells unchanged.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_primitive_tower_rows import encode,primitive,leaves
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_K_curve_original_source.json'));B=ScalarField(sp.Symbol('u'))
 def base(q):
  p=lambda a:B.context.from_dict({tuple(m):fmpq(v)for m,v in a});return B(GaussianMultivariateFraction(B.native,p(q['real']),p(q['imag']),p(q['den'])))
 F=NativeQuadraticFunctionField(B,base(r['base_square']));z,o=F.zero,F.one
 def dec(q):return NativeQuadraticFraction(F,base(q[0]),base(q[1]))
 Qraw=[{tuple(m):dec(c)for m,c in row}for row in r['Q']];P={tuple(m):dec(c)for m,c in r['actual_main_P']};Q=[];scales=[]
 for q in Qraw:
  qq,c=primitive(q,B);Q.append(qq);scales.append(c)
 mons=[tuple(w.count(j)for j in range(6))for w in itertools.combinations_with_replacement(range(6),3)];units=[tuple(int(i==j)for i in range(6))for j in range(6)];labels=[(j,h)for j in range(15)for h in range(6)];rows=[[Q[j].get(tuple(a-b for a,b in zip(m,units[h])),z)for m in mons]for j,h in labels];p=1009;uv=7;tv=(uv+pow(uv,-1,p))%p;dv=(2*452-4+tv*tv)%p
 def ev(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(uv,int(m[0]),p)for m,v in a.to_dict().items())%p
  den=pp(c.den);assert den;return(pp(c.real)+469*pp(c.imag))*pow(den,-1,p)%p
 assert dv*dv%p==ev(F.square)
 def sample(c):return(ev(c.a)+dv*ev(c.b))%p
 RR,rank=nmod_mat([[sample(c)for c in row]for row in rows],p).rref();assert rank==49;piv=[next(j for j in range(56)if RR[i,j])for i in range(rank)];TR,tr=nmod_mat([[sample(rows[i][j])for i in range(len(rows))]for j in piv],p).rref();assert tr==rank;sel=[next(j for j in range(len(rows))if TR[i,j])for i in range(tr)];A=[[rows[j][h]for j in sel]+[P.get(mons[h],z)]for h in piv];assert len(A)*(len(A)+1)<=2000000;order=list(range(rank))
 def score(c):
  ll=leaves(c);return(sum(len(v.real.to_dict())+len(v.imag.to_dict())+len(v.den.to_dict())for v in ll),max(max(v.real.degrees()+v.imag.degrees()+v.den.degrees())for v in ll))
 for k in range(rank):
  _,i,col=min((score(A[i][j]),i,j)for i in range(k,rank)for j in range(k,rank)if A[i][j]);A[k],A[i]=A[i],A[k]
  if col!=k:
   for row in A:row[k],row[col]=row[col],row[k]
   order[k],order[col]=order[col],order[k]
  a=A[k][k];A[k]=[c/a for c in A[k]]
  for i in range(k+1,rank):
   if A[i][k]:
    a=A[i][k];A[i]=[v-a*w for v,w in zip(A[i],A[k])]
  if k%5==4:print('K_CURVE_SINGLE_P_FORWARD',k,'seconds',time.monotonic()-st,'scalar',B.max_degrees,'products',B.multiplications,flush=True)
 out={'status':'EXACT_K_CURVE_SINGLE_TARGET_FORWARD_TRIANGLE_WIP_BACKSUB_AND56_REPLAY_PENDING','parameters':['u'],'base_square':r['base_square'],'selected_primitive_Q_times_variable_labels':[list(labels[j])for j in sel],'primitive_Q_scalars':[encode(c)for c in scales],'small_pivot_variable_order':order,'upper_triangle':[[[j,encode(c)]for j,c in enumerate(row)if c]for row in A],'scalar_max_degree':B.max_degrees,'scalar_products':B.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_K_curve_forward_P_triangle_WIP.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'scalar',B.max_degrees,'products',B.multiplications,flush=True);return out


if __name__=='__main__':run()
