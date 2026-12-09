"""Transport ALL30 knownnecessary realQ throughFULL physicalh/u phase map.
No new ycomponent zeroing. Crosscancelled exactQQ[h,u] fractionarithmetic,
100degree/40000bit/100kterms/1mproducts/120s perquad/600swhole/2GiB.
"""
import itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
SFU='certificates/first_I_diagonal_after_threeL_SFU_all_closed_unit_coordinates_and_original_C_source.json.gz'
HU='certificates/first_I_diagonal_after_threeL_SFU_physical_h_u_all_closed_polynomial_five_source.json.gz'
OLD='research_inputs/first_I_diagonal_global_real_Q30_and_Pf15_normalized_phase4_polynomial_source.json.gz'
def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));sf=archive(SFU)['fresh_exact_coordinate_unit_and_source_inverse'];hu=archive(HU)['fresh_actual_h_u_polynomial_five_source'];src=archive(OLD)['record'];oldC=archive('certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz')['fresh_actual_constant_determinant48_adapted_coordinates']['actual_adapted_unit_normalized_polynomial_C'];C=fmpq_mpoly_ctx.get(('h','u'));H,U=C.gens();z,o=C.constant(0),C.constant(1);Z=(z,o);O=(o,o);products=0;maxdeg=[0,0];maxbits=0
 def bound(p):
  nonlocal maxbits
  dd=p.to_dict();assert len(dd)<=100000
  for j,d in enumerate(p.degrees()):maxdeg[j]=max(maxdeg[j],int(d));assert d<=100
  for q in dd.values():maxbits=max(maxbits,abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length());assert maxbits<=40000
  return p
 def pmul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def norm(n,d):
  assert d;bound(n);bound(d)
  if not n:return Z
  g=n.gcd(d);n=n//g;d=d//g;lc=d.leading_coefficient();return(bound(n/lc),bound(d/lc))
 def add(A,B):
  if not A[0]:return B
  if not B[0]:return A
  a,b=A;c,d=B;g=b.gcd(d);return norm(bound(pmul(a,d//g)+pmul(c,b//g)),pmul(b,d//g))
 def mul(A,B):
  if not A[0]or not B[0]:return Z
  a,b=A;c,d=B;g=a.gcd(d);q=c.gcd(b);return norm(pmul(a//g,c//q),pmul(b//q,d//g))
 def inv(A):assert A[0];return norm(A[1],A[0])
 def div(A,B):return mul(A,inv(B))
 def scalar(q):return(C.constant(fmpq(q)),o)
 powers={}
 def power(base,k):
  key=(str(base),k);assert k>=0
  if key not in powers:powers[key]=o if k==0 else pmul(power(base,k-1),base)
  return powers[key]
 cache={}
 def poly_rs(row):
  key=tuple((tuple(m),str(c))for m,c in row)
  if key in cache:return cache[key]
  if not row:return Z
  aa=max(m[0]for m,c in row);bb=max(max(2*m[1]-m[0],0)for m,c in row);cc=max(max(m[0]-2*m[1],0)for m,c in row);num=z
  for(a,b),v in row:
   d=2*b-a;assert d+cc>=0 and bb-d>=0;term=C.constant(fmpq(v))
   for base,k in[(H-1,a),(H+1,aa-a),(U-1,d+cc),(U+1,bb-d)]:term=pmul(term,power(base,k))
   num=bound(num+term)
  den=pmul(pmul(power(H+1,aa),power(U-1,cc)),power(U+1,bb));cache[key]=norm(num,den);return cache[key]
 def dec_rs(co):assert not co['imag'];return div(poly_rs(co['real']),poly_rs(co['den']))
 def dec_hu(co):
  assert not co['imag'];return norm(C.from_dict({tuple(m):fmpq(c)for m,c in co['real']}),C.from_dict({tuple(m):fmpq(c)for m,c in co['den']}))
 def encfrac(A):return{'real':[[list(map(int,m)),str(q)]for m,q in sorted(A[0].to_dict().items())],'imag':[],'den':[[list(map(int,m)),str(q)]for m,q in sorted(A[1].to_dict().items())]}
 y=norm(U-1,U+1);scale=[]
 for j in range(5):
  record=sf['actual_source_column_unit_clearing_ledger'][j];s0=div(dec_rs(record['denominator_working_unit']),dec_rs(record['removed_workingunit_polynomial_content']));scale.append(mul(s0,dec_hu(hu['actual_unit_column_change_from_SFU_source'][j]['actual_hu_column_unit'])))
 change=[]
 for row in sf['actual_five_inverse']:
  vals=[]
  for j,pair in enumerate(row):vals.append(mul(add(dec_rs(pair[0]),mul(y,dec_rs(pair[1]))),scale[j]))
  change.append(vals)
 for a,b in itertools.product(range(12),repeat=2):
  for j in range(5):
   value=Z
   for k in range(5):value=add(value,mul(dec_rs(oldC[a][b][k]),change[k][j]))
   assert value==dec_hu(hu['actual_polynomial_C_columns'][j][12*a+b]),('FULL_Q_PF_PHASE_ALIGNMENT',a,b,j)
 print('PASS_H_U_SFU_FULL720_C_PHASE_ALIGNMENT','products',products,'degrees',maxdeg,'seconds',time.monotonic()-st,flush=True)
 m2=[tuple(v.count(j)for j in range(5))for v in itertools.combinations_with_replacement(range(5),2)];mi={m:j for j,m in enumerate(m2)};sub={}
 for olda,oldb in itertools.combinations_with_replacement(range(5),2):
  row={}
  for a,b in itertools.product(range(5),repeat=2):
   j=mi[tuple(int(k==a)+int(k==b)for k in range(5))];row[j]=add(row.get(j,Z),mul(change[olda][a],change[oldb][b]))
  sub[olda,oldb]=row
 units=[H,U,H-1,H+1,U-1,U+1,U*U+1,H*H+H+1];allowed={str(q)for q in units};result=[];records=[];profiles=[]
 for i in range(30):
  signal.alarm(120);row=[Z for _ in range(15)]
  for at,co in src['actual_columns'][15*i]:
   mon=list(src['phase4_monomials'][at]);mon[0]-=2;assert min(mon)>=0;oldids=[j for j,power0 in enumerate(mon)for _ in range(power0)];assert len(oldids)==2;q=poly_rs([[list((a,b)),c]for a,b,c in co])
   for j,pair in sub[tuple(oldids)].items():row[j]=add(row[j],mul(q,pair))
  D=o
  for pair in row:D=pmul(D,pair[1]//D.gcd(pair[1]))
  factors=[(str(q/q.leading_coefficient()),int(e))for q,e in D.factor()[1]];assert{q for q,e in factors}<=allowed,('Q_hu_extra_pole',i,factors);polys=[pmul(n,D//d)for n,d in row];removed=[];R=o
  for k,f in enumerate(units):
   count=0
   while any(polys)and all(not q%f for q in polys):
    new=[bound(q//f)for q in polys];assert all(pmul(q,f)==old for q,old in zip(new,polys));polys=new;R=pmul(R,f);count+=1;assert count<=100
   removed.append([k,count])
  den=math.lcm(*(int(q.denominator)for p in polys for q in p.to_dict().values()))if any(polys)else 1;content=math.gcd(*(abs(int((q*den).numerator))for p in polys for q in p.to_dict().values()))if any(polys)else 1;number=fmpq(den,content);polys=[pmul(p,C.constant(number))for p in polys];unit=norm(pmul(D,C.constant(number)),R)
  for p,old in zip(polys,row):assert div((p,o),unit)==old,('ALL450_QUADRIC_TRANSPORT_COEFFICIENTS',i)
  result.append([[list(m),[[int(a),int(b),str(c)]for(a,b),c in sorted(p.to_dict().items())]]for m,p in zip(m2,polys)if p]);records.append({'original_real_Q_index':i,'source_denominator_workingunit_factors':factors,'removed_workingunit_powers':removed,'numeric_primitive_scale':str(number),'actual_new_to_old_substituted_Q_unit':encfrac(unit)});profiles.append([max((int(p.degrees()[j])for p in polys if p),default=-1)for j in range(2)]);print('H_U_SFU_ACTUAL_NECESSARY_Q',i,'profile',profiles[-1],'products',products,'seconds',time.monotonic()-st,flush=True);assert time.monotonic()-st<600
 out={'status':'EXACT_ALL30_ORIGINAL_NECESSARY_REAL_QUADRICS_IN_ACTUAL_PHYSICAL_H_U_SFU_PHASES','actual_Q_rows':result,'actual_Q_h_u_degree_profiles':profiles,'actual_Q_workingunit_normalization_records':records,'actual_old_five_to_new_h_u_polynomial_source_phase_map':[[encfrac(c)for c in row]for row in change],'all720_original_C_source_phase_alignment_coefficients_exact':True,'all450_original_Q_transport_coefficients_replayed_exact':True,'parameters':['h','u'],'workingunit_order':list(map(str,units)),'native_polynomial_products':products,'native_max_parameter_degrees':maxdeg,'native_max_coefficient_bits':maxbits,'scope':'ALL30oldrealQnecessary165substitutedthroughFULLactualSFU+h/uunitphaseinverse. PlainQQ[h,u]necessaryquadricsatALLregularphysicalh/u includingn1. No formalnewycomponentzeroing;h2+1notinverted. SamephasesasSFU_h_u_actualPf15_Psource. Recognitionstillneedspositiveproof.','seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/SFU_h_u_original_real_Q_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL30_H_U_SFU_NECESSARY_QUADRICS','products',products,'degrees',maxdeg,'bits',maxbits,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':run()
