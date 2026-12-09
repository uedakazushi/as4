"""Exact QQ coefficient solve on the final finite B coefficient algebras.

leading:h3+h2+h-1=0,s-quadratic; n5half:2h2-3h+2=0,
B/(s+1) quadratic. All allowed original B points on these poles covered.
Source100/40000bit;QQmatrix2mcells;120s stages/600s whole/2GiB;
100000terms/1mproducts. A successful solve is independently replayed.
"""
import functools,itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq,fmpq_mat,nmod_mat
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_L_zero_remaining_cubic_tensor import Algebra,Element
from first_I_reflected_regular_points import ROOT


def run(case='leading'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B=Field(sp.Symbol('z'));fc=[-1,1,1,1]if case=='leading'else[1,-fmpq(3,2),1];H=Algebra(B,[B(str(c))for c in fc]);h=H.generator;raw=[h**3-h*h-h-1,h**5+3*h**3-h*h+3,-3*h**6+h**4-3*h**3-h,h**6+h**5+h**4-h**3]
 if case=='leading':assert not raw[3];q=[raw[0]/raw[2],raw[1]/raw[2],H.one]
 else:
  assert case=='n5half';a,b=raw[3],raw[2]-raw[3];c=raw[1]-b;assert raw[0]-c==H.zero;q=[c/a,b/a,H.one]
 E=Algebra(H,q);s=E.generator;z,o=E.zero,E.one;lift=lambda c:Element(E,[H(c),H.zero]);hh=lift(h);assert sum((lift(c)*s**j for j,c in enumerate(raw)),z)==z;d=H.d*E.d;r=json.load(open(ROOT/'work/first_I_diagonal_minus_i_B_curve_even_polynomial_source.json'))
 @functools.cache
 def power(j,e):return hh**e if j==0 else s**e
 @functools.cache
 def dec(txt):
  c=json.loads(txt);assert not c['imag']and c['den']==[[[0,0],'1']];return sum((lift(B(v))*power(0,int(m[0]))*power(1,int(m[1]))for m,v in c['real']),z)
 Q=[{tuple(m):dec(json.dumps(c,sort_keys=True))for m,c in row}for row in r['Q']];P={tuple(m):dec(json.dumps(c,sort_keys=True))for m,c in r['actual_main_P']}
 def rat(v):
  assert not v.imag and all(all(e==0 for e in m)for p in[v.real,v.den]for m in p.to_dict());return v.real.to_dict().get((0,),fmpq(0))/v.den.to_dict()[(0,)]
 def flat(c):return[rat(v)for a in c.values for v in a.values]
 basis=[Element(E,[H.basis[j]if k==i else H.zero for k in range(E.d)])for i in range(E.d)for j in range(H.d)];mons=[tuple(w.count(j)for j in range(6))for w in itertools.combinations_with_replacement(range(6),3)];units=[tuple(int(i==j)for i in range(6))for j in range(6)];N=len(mons)*d;M=[];labels=[];product_cache={}
 def basis_product(c,k):
  key=(tuple(flat(c)),k)
  if key not in product_cache:product_cache[key]=flat(c*basis[k])
  return product_cache[key]
 for j,row in enumerate(Q):
  for v in range(6):
   for k,b in enumerate(basis):
    rr=[]
    for m in mons:
     a=row.get(tuple(a-bb for a,bb in zip(m,units[v])),z);rr+=basis_product(a,k)if a else[fmpq(0)]*d
    M.append(rr);labels.append([j,v,k])
  print('B_FINITE_QQ_ORIGINAL_SOURCE',case,j,'seconds',time.monotonic()-st,'products',B.multiplications,H.products,E.products,flush=True)
 pv=[v for m in mons for v in flat(P.get(m,z))];assert len(M)*N<=2000000;signal.alarm(120);p=1009
 def mod(v):return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
 MM=[[mod(v)for v in row]for row in M];RR,rank=nmod_mat(MM,p).rref();cols=[next(j for j in range(N)if RR[i,j])for i in range(rank)];TR,tr=nmod_mat([[MM[i][j]for i in range(len(M))]for j in cols],p).rref();assert tr==rank;sel=[next(j for j in range(len(M))if TR[i,j])for i in range(rank)];A=fmpq_mat([[M[i][j]for i in sel]for j in cols]);V=fmpq_mat([[pv[j]]for j in cols]);print('B_FINITE_QQ_TARGET_SYSTEM',case,'dimension',d,'rank',rank,'seconds',time.monotonic()-st,flush=True);sol=A.solve(V);Full=fmpq_mat([[M[i][j]for i in sel]for j in range(N)]);assert Full*sol==fmpq_mat([[v]for v in pv]),'full original coefficient replay failed;do not infer membership'
 W=[[[fmpq(0)]*d for v in range(6)]for j in range(15)]
 for i,k in enumerate(sel):j,v,b=labels[k];W[j][v][b]+=sol[i,0]
 maxbits=max(max(abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length())for row in W for co in row for v in co);assert maxbits<=40000;total=B.multiplications+H.products+E.products;assert total<1000000;out={'status':'EXACT_FINITE_B_POLE_ORIGINAL_POSITIVE_P_IDENTITY_ALL_QQ_COEFFICIENTS','case':case,'h_monic_polynomial':list(map(str,fc)),'s_monic_quadratic_coefficients_h_basis':[[str(rat(v))for v in c.values]for c in q],'basis_order':'h^j*s^i,i=0,1;j=0,...,degreeh-1','coefficient_algebra_dimension':d,'QQ_original_coefficient_count':N,'QQ_selected_target_rank':rank,'positive_original_Q_times_six_variables_QQ_basis':[[[str(v)for v in co]for co in row]for row in W],'all_QQ_original_coefficient_rows_remultiplied_exact':True,'max_QQ_weight_bits':maxbits,'native_products':B.multiplications,'h_algebra_products':H.products,'s_algebra_products':E.products,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/f'work/first_I_diagonal_minus_i_B_curve_finite_{case}_QQ_identity.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],case,'seconds',time.monotonic()-st,'rank',rank,'bits',maxbits,'products',total,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'leading')
