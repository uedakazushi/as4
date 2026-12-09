"""Fourteen positive Q2 rows and two critical cubic residuals for P.

Work in the actual B cubic algebra over QQ(i)(h). Scalar1600degree/
250000bit/100000terms/1mproducts;120s/600s/2GiB;matrix2mcells.
Final coefficients are WIP until independent all56x3 integer replay.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_diagonal_L_zero_remaining_cubic_tensor import Algebra,Element
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode,primitive
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_B_curve_cubic_polynomial_source.json'));B=ScalarField(sp.Symbol('h'))
 def base(c):
  p=lambda a:B.context.from_dict({tuple(m):fmpq(v)for m,v in a});return B(GaussianMultivariateFraction(B.native,p(c['real']),p(c['imag']),p(c['den'])))
 E=Algebra(B,list(map(base,r['actual_monic_cubic'])));z,o=E.zero,E.one
 def dec(c):return Element(E,list(map(base,c)))
 Qraw=[{tuple(m):dec(c)for m,c in row}for row in r['Q']];P={tuple(m):dec(c)for m,c in r['actual_main_P']};Q=[];scales=[]
 for q in Qraw:
  flat={(m,j):v for m,c in q.items()for j,v in enumerate(c.values)};pp,a=primitive(flat,B);Q.append({m:Element(E,[pp[m,j]for j in range(3)])for m in q});scales.append(a)
 p=1009;hv,sv=323,9
 def ev(c):
  pp=lambda a:sum(int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)*pow(hv,int(m[0]),p)for m,v in a.to_dict().items())%p
  den=pp(c.den);assert den;return(pp(c.real)+469*pp(c.imag))*pow(den,-1,p)%p
 def sample(c):return sum(ev(v)*pow(sv,j,p)for j,v in enumerate(c.values))%p
 perm=[0,2,3,1,4,5];key=lambda m:tuple(m[j]for j in perm);mons=sorted([tuple(w.count(j)for j in range(6))for w in itertools.combinations_with_replacement(range(6),2)],key=key,reverse=True);RR,rank=nmod_mat([[sample(q.get(m,z))for q in Q]for m in mons],p).rref();assert rank==14;sel=[next(j for j in range(15)if RR[i,j])for i in range(rank)];A=[[Q[j].get(m,z)for m in mons]for j in sel];RR,rk=nmod_mat([[sample(c)for c in row]for row in A],p).rref();assert rk==rank;piv=[next(j for j in range(21)if RR[i,j])for i in range(rank)];T=[[E(int(i==j))for j in range(rank)]for i in range(rank)]
 def score(c):return(sum(len(v.real.to_dict())+len(v.imag.to_dict())+len(v.den.to_dict())for v in c.values),max(max(v.real.degrees()+v.imag.degrees()+v.den.degrees())for v in c.values))
 for k,col in enumerate(piv):
  _,j=min((score(A[j][col]),j)for j in range(k,rank)if A[j][col]);A[k],A[j]=A[j],A[k];T[k],T[j]=T[j],T[k];ai=E.inverse(A[k][col]);A[k]=[c*ai if c else z for c in A[k]];T[k]=[c*ai if c else z for c in T[k]]
  for j in range(rank):
   if j!=k and A[j][col]:
    a=A[j][col];A[j]=[v-a*w if w else v for v,w in zip(A[j],A[k])];T[j]=[v-a*w if w else v for v,w in zip(T[j],T[k])]
  print('B_CURVE_POSITIVE_Q2',k,'seconds',time.monotonic()-st,'scalar',B.max_degrees,'products',B.multiplications,E.products,flush=True)
 G=[{m:c for m,c in zip(mons,row)if c}for row in A];heads=[max(q,key=key)for q in G];assert all(G[j][heads[j]]==o for j in range(rank));units=[tuple(int(i==j)for i in range(6))for j in range(6)]
 def add(q,g,c=o,sh=(0,0,0,0,0,0)):
  out=dict(q)
  for m,v in g.items():
   loc=tuple(a+b for a,b in zip(m,sh));out[loc]=out.get(loc,z)+c*v
   if not out[loc]:del out[loc]
  return out
 def nf(q):
  q=dict(q);rem={};W=[[z]*6 for j in range(rank)]
  while q:
   m=max(q,key=key);co=q[m];j=next((j for j,h in enumerate(heads)if all(a<=b for a,b in zip(h,m))),None)
   if j is None:rem[m]=co;del q[m]
   else:sh=tuple(b-a for a,b in zip(heads[j],m));var=units.index(sh);W[j][var]+=co;q=add(q,G[j],-co,sh)
  return rem,W
 rp,GP=nf(P);pairs=[(0,1),(0,2)];res=[];SP=[]
 for i,j in pairs:
  lcm=tuple(max(a,b)for a,b in zip(heads[i],heads[j]));assert sum(lcm)==3;si=tuple(a-b for a,b in zip(lcm,heads[i]));sj=tuple(a-b for a,b in zip(lcm,heads[j]));q=add({},G[i],o,si);q=add(q,G[j],-o,sj);rr,WW=nf(q);WW=[[-c for c in row]for row in WW];WW[i][units.index(si)]+=o;WW[j][units.index(sj)]-=o;res.append(rr);SP.append(WW)
  print('B_CURVE_CRITICAL_CUBIC',i,j,'residualterms',len(rr),'seconds',time.monotonic()-st,'scalar',B.max_degrees,flush=True)
 mm=sorted(set(rp)|set(res[0])|set(res[1]),key=key,reverse=True);a,b=next((a,b)for a,b in itertools.combinations(mm,2)if(sample(res[0].get(a,z))*sample(res[1].get(b,z))-sample(res[0].get(b,z))*sample(res[1].get(a,z)))%p);det=res[0].get(a,z)*res[1].get(b,z)-res[0].get(b,z)*res[1].get(a,z);di=E.inverse(det);coeff=[(rp.get(a,z)*res[1].get(b,z)-rp.get(b,z)*res[1].get(a,z))*di,(res[0].get(a,z)*rp.get(b,z)-res[0].get(b,z)*rp.get(a,z))*di];assert all(sum((coeff[j]*res[j].get(m,z)for j in range(2)),z)==rp.get(m,z)for m in mm)
 PG=[[GP[j][h]+sum((coeff[k]*SP[k][j][h]for k in range(2)if SP[k][j][h]),z)for h in range(6)]for j in range(rank)];TP=[[z]*6 for j in range(15)]
 for i in range(rank):
  for h in range(6):
   if PG[i][h]:
    for j in range(rank):
     if T[i][j]:TP[sel[j]][h]+=PG[i][h]*T[i][j]/E(scales[sel[j]])
 out={'status':'EXACT_B_CURVE_TWO_CRITICAL_CUBIC_POSITIVE_P_WEIGHTS_WIP_AWAITING56x3_ORIGINAL_REPLAY','parameters':['h'],'actual_monic_cubic':r['actual_monic_cubic'],'phase_order':perm,'selected_Q_indices':sel,'critical_Spair_labels':pairs,'positive_original_Q_times_six_variables':[[[encode(v)for v in c.values]for c in row]for row in TP],'exact_P_remainder_equals_two_positive_cubic_combination':True,'scalar_max_degree':B.max_degrees,'scalar_products':B.multiplications,'algebra_products':E.products,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_minus_i_B_curve_two_cubic_P_weights_WIP.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'scalar',B.max_degrees,'products',B.multiplications,E.products,flush=True);return out


if __name__=='__main__':run()
