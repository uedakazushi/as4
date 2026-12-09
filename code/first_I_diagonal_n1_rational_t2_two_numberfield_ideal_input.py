"""Original closed t2=2 conditions in QQ[a]/(a4+1), candidate input.

t=a-a3,xi=a+a3. All four embeddings are retained. Original P remains
an actual polynomial and only base units were removed from Pf/Q/L.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));s=json.load(open(ROOT/'work/first_I_diagonal_n1_rational_descended_t_165Pf_PL_source.json'));qs=json.load(open(ROOT/'work/first_I_diagonal_n1_rational_t_original_fifteenQ.json'));ss=json.load(open(ROOT/'work/first_I_diagonal_n1_rational_descended_t_source.json'));a=fmpq_poly([0,1]);phi=a**4+1;t=a-a**3;xi=a+a**3;z=fmpq_poly([]);assert(t*t-2)%phi==0 and(xi*xi+2)%phi==0
 def evalpoly(co):
  out=z
  for c in reversed(co):out=(out*t+fmpq(c))%phi
  return out
 def enc(c):
  assert not c['imag'];p=lambda row:sum((fmpq(v)*t**m[0]for m,v in row),z)%phi
  den=p(c['den']);g,b,unused=den.xgcd(phi);assert g==1;return p(c['real'])*b%phi
 PF=[{tuple(m):evalpoly(c)for m,c in row if evalpoly(c)}for row in s['actual_unit_normalized_original_Pf']];Q=[{tuple(m):(enc(c[0])+xi*enc(c[1]))%phi for m,c in row if(enc(c[0])+xi*enc(c[1]))%phi}for row in qs['actual_original15Q_even_odd_coefficients']];units=[tuple(int(i==j)for i in range(7))for j in range(7)];L=[{m:enc(c)for m,c in zip(units,row)if enc(c)}for row in ss['actual_cleared_L_target_rows'][:2]];C=[[{m:enc(c)for m,c in zip(units,row)if enc(c)}for row in rr]for rr in ss['actual_cleared_full_C_linear_coefficients']];products=0
 def mul(f,g):
  nonlocal products
  out={}
  for m,c in f.items():
   for n,d in g.items():
    products+=1;assert products<=1000000;mm=tuple(a+b for a,b in zip(m,n));out[mm]=(out.get(mm,z)+c*d)%phi
  return{m:c for m,c in out.items()if c}
 @functools.cache
 def pf(ix):
  if not ix:return{(0,)*7:fmpq_poly([1])}
  out={}
  for j in range(1,len(ix)):
   for m,c in mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])).items():out[m]=(out.get(m,z)+(-1)**(j+1)*c)%phi
  return{m:c for m,c in out.items()if c}
 P=pf(tuple(range(6)));ns=json.load(open(ROOT/'work/first_I_diagonal_n1_rational_t_nil_pairing.json'));beta=[]
 for c in ns['actual_beta12_row']:
  assert c['imag']==[[m,str(-fmpq(v))]for m,v in c['real']];d=dict(c);d['imag']=[];beta.append(enc(d))
 Beta={m:c for m,c in zip(units,beta)if c};pack=lambda row:[[list(m),list(map(str,c.coeffs()))]for m,c in sorted(row.items())];out={'status':'EXACT_ORIGINAL_N1_RATIONAL_T2_TWO_QUARTIC_NUMBERFIELD_CONDITIONS','coefficient_field':'QQ[a]/(a^4+1),t=a-a^3,xi=a+a^3;all four embeddings','actual_Pf':list(map(pack,PF)),'actual_original15Q':list(map(pack,Q)),'actual_P':pack(P),'actual_L':list(map(pack,L)),'actual_beta12_div_one_minus_i':pack(Beta),'actual_P_times_beta12_div_one_minus_i':pack(mul(P,Beta)),'native_products':products,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/first_I_diagonal_n1_rational_t2_two_numberfield_ideal_source.json').write_text(json.dumps(out,indent=2)+'\n')
 def text(row):
  result=[]
  for m,c in sorted(row.items()):
   cc='+'.join('('+str(v)+')'+('*a^'+str(j)if j else'')for j,v in enumerate(c.coeffs())if v);mm='*'.join('z'+str(j)+('^'+str(e)if e>1 else'')for j,e in enumerate(m)if e);result.append('('+cc+')'+('*'+mm if mm else''))
  return '+'.join(result)or'0'
 program='ring R=(0,a),(r,'+','.join('z'+str(j)for j in range(7))+'),dp;minpoly=a^4+1;option(redSB);short=0;\n'
 program+='ideal I='+','.join(map(text,Q+PF))+';poly PP='+text(P)+';poly L0='+text(L[0])+';poly L1='+text(L[1])+';\n'
 program+='print("START_CLOSED_IDEAL");ideal G=std(I);print("CLOSED_IDEAL_SIZE");size(G);print("REDUCED_PL0");reduce(PP*L0,G);print("REDUCED_PL1");reduce(PP*L1,G);print("REDUCED_P2L1");reduce(PP^2*L1,G);print("REDUCED_PL1SQUARE");reduce(PP*L1^2,G);print("START_P_LOCALIZATION");ideal J=I,r*PP-1;ideal H=std(J);print("LOCALIZED_IDEAL_SIZE");size(H);print("REDUCED_LOCAL_L0");reduce(L0,H);print("REDUCED_LOCAL_L1");reduce(L1,H);print("FINISHED");quit;\n'
 (ROOT/'work/n1_rational_t2_two_numberfield_ideal.sing').write_text(program);print(out['status'],'seconds',time.monotonic()-st,'products',products,flush=True);return out

if __name__=='__main__':run()
