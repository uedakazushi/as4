"""Literal original15Q on the actual rational-parent physical n/u source.
No formal component splitting; all225 transformed coefficients replayed.
"""
import itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_linear_parent_n_u_polynomial_source import NUArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=NUArithmetic();n,u=a.h,a.u;z,o=a.Z,a.O;src=json.load(open(ROOT/'work/linear_parent_n_u_polynomial_source.json'));TT=[[a.decode(c)for c in row]for row in src['actual_original_top_five_source']];raw=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');texts=raw['known_six_quadrics']+[r['quadric']for r in raw['records']]+[raw['reflected_quadric']];qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));m2=[tuple(v.count(j)for j in range(5))for v in itertools.combinations_with_replacement(range(5),2)];mi={m:j for j,m in enumerate(m2)};tp=[o];t=a.norm(u*u+1,u)
 for k in range(16):tp.append(a.mul(tp[-1],t))
 scalarrows=[];used=set()
 for text in texts:
  row={}
  for m,q in fmpq_mpoly(text,qc).to_dict().items():
   ids=tuple(i for i in range(12)for _ in range(m[i]));assert len(ids)==2;used.add(ids);v=a.mul(a.poly(a.C.constant(q)*n**(m[12]+m[13])),tp[m[14]]);row[ids]=a.add(row.get(ids,z),v)
  scalarrows.append(row)
 products={}
 for i,j in sorted(used):
  row=[z for _ in m2]
  for k,l in itertools.product(range(5),repeat=2):at=mi[tuple(int(p==k)+int(p==l)for p in range(5))];row[at]=a.add(row[at],a.mul(TT[i][k],TT[j][l]))
  products[i,j]=row
 rows=[];ledgers=[]
 for idx,coeffs in enumerate(scalarrows):
  row=[a.total(a.mul(co,products[ij][j])for ij,co in coeffs.items())for j in range(15)];D=a.o
  for nn,dd in row:D=a.pmul(D,dd//D.gcd(dd))
  a.unit(D);pp=[a.pmul(nn,D//dd)for nn,dd in row];G=a.z
  for p in pp:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  pp=[p//U for p in pp];num=0;den=1
  for p in pp:
   for c in p.to_dict().values():num=math.gcd(num,abs(int(c.numerator)));den=math.lcm(den,int(c.denominator))
  numeric=fmpq(den,num)if num else fmpq(1);pp=[p*numeric for p in pp];unit=a.norm(D*numeric,U);a.unit(unit[0]);a.unit(unit[1])
  for p,v in zip(pp,row):assert a.mul(a.poly(p),a.inv(unit))==v
  rows.append([[list(m),[[int(i),int(j),str(q)]for(i,j),q in sorted(p.to_dict().items())]]for m,p in zip(m2,pp)if p]);ledgers.append(a.encode(unit));print('LINEAR_PARENT_N_U_ACTUAL_ORIGINAL_Q',idx,'nonzero',sum(bool(p)for p in pp),'products',a.products,'seconds',time.monotonic()-st,flush=True)
 out={'status':'ACTUAL_ORIGINAL15Q_ON_RATIONAL_PARENT_PHYSICAL_N_U_FIVE_SOURCE','actual_Q_rows':rows,'actual_unit_new_Q_over_original_substituted_Q':ledgers,'all225_original_Q_transformation_coefficients_exact':True,'workingunit_order':list(map(str,a.units)),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st,'scope':'Actual15originalnecessaryequations,noformalcomponentzeroing. SourcephasealignmentistheactualoriginaltopmapfromphysicalCfive-source. n1retained.'};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/linear_parent_n_u_original_Q_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_LINEAR_PARENT_N_U_ACTUAL_ORIGINAL15Q',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
