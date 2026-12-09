"""Exact ORIGINAL QQ[r,s] positive F*P*ell/m identities.
Full70phase coefficients via injective INTEGER Kronecker,not evaluations.
Only numeric denominators cleared.1mproducts/24000degree/40000bit/
100kterms,120s pertarget/600swhole/2GiB. Expectedweights NEVER modified.
"""
import argparse,hashlib,json,math,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpz,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
SOURCE='research_inputs/first_I_diagonal_global_constructed_plane_real_Q_Pf_four_conic_component_source.json.gz'

def run(path='work/global_plane_conic_parameter_module_rational_weights_candidate.json.gz'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));proper=archive(SOURCE)
 for p,h in proper['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,p
 src=proper['record'];can=archive(path);assert can['proper_source_input']==SOURCE;weights=can['positive_weights'];used=sorted({i for wh in weights for i,co in wh});assert used and all(0<=i<345 for i in used);rows={i:{m:{(a,b):fmpq(c)for a,b,c in co}for m,co in src['actual_columns'][i]}for i in used};C=fmpq_mpoly_ctx.get(('r','s'));r,s=C.gens();factor=(r*r-1)*(r*r*s*s-1)*r*s*(s-1)*(s+1)*(r*r*s-1)*(r*r*s+3)*(s*s-98*s+1)*(s*s+6*s+1);targets=[{m:(C.from_dict({(a,b):fmpq(c)for a,b,c in co})*factor).to_dict()for m,co in row}for row in src['actual_targets']];W=[{i:{(a,b):fmpq(c)for a,b,c in co}for i,co in wh}for wh in weights];maxWs=max(b for wh in W for co in wh.values()for a,b in co);maxFs=max(b for row in rows.values()for co in row.values()for a,b in co);maxTs=max(b for row in targets for co in row.values()for a,b in co);stride=1<<max(maxWs+maxFs,maxTs).bit_length();assert stride>max(maxWs+maxFs,maxTs);D=math.lcm(*(int(c.denominator)for wh in W for co in wh.values()for c in co.values()));L=math.lcm(*(int(c.denominator)for row in rows.values()for co in row.values()for c in co.values()),*(int(c.denominator)for row in targets for co in row.values()for c in co.values()));products=0;maxbits=max(D.bit_length(),L.bit_length());maxdegree=0;maxterms=0;input_support=[0,0]
 def bound(p):
  nonlocal maxbits,maxdegree,maxterms
  maxbits=max(maxbits,int(p.height_bits()));maxdegree=max(maxdegree,int(p.degree()));maxterms=max(maxterms,len(p));assert maxbits<=40000 and maxdegree<=24000 and len(p)<=100000;return p
 def encode(co,scale):
  dd={}
  for(a,b),c in co.items():
   c=fmpq(c)*scale;assert c.denominator==1 and 0<=b<stride and a>=0;input_support[0]=max(input_support[0],a);input_support[1]=max(input_support[1],b);dd[stride*a+b]=int(c.numerator)
  return bound(fmpz_poly([dd.get(k,0)for k in range(max(dd,default=-1)+1)]))
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 F={i:{m:encode(co,L)for m,co in row.items()}for i,row in rows.items()};Wi=[{i:encode(co,D)for i,co in wh.items()}for wh in W];zero=fmpz_poly([]);reports=[]
 for h in range(4):
  signal.alarm(120);sums={}
  for i,Wp in Wi[h].items():
   for m,Fp in F[i].items():sums[m]=bound(sums.get(m,zero)+mul(Wp,Fp))
  for phase in range(21):assert sums.get(phase,zero)==encode(targets[h].get(phase,{}),D*L),('ORIGINAL_QQ_RS_ALL_COEFFICIENT_IDENTITY_FAIL',h,phase)
  print('PASS_GLOBAL_REAL_Q_PARAMETER_MODULE_ALL21_PHASE_ALL_R_S_INTEGER_IDENTITY',h,'products',products,'bits',maxbits,'degree',maxdegree,'seconds',time.monotonic()-st,flush=True);reports.append({'target':h,'all21phase_and_all_r_s_coefficients_exact':True});assert time.monotonic()-st<600
 out={'status':'EXACT_GLOBAL_ON_PLANE_ORIGINAL_REAL_Q_PF_POSITIVE_F_TIMES_P_FOUR_CONIC_COMPONENT_IDENTITIES','proper_source_input':SOURCE,'actual_multiplier_factor':[[a,b,str(c)]for(a,b),c in sorted(factor.to_dict().items())],'multiplier_factorization':'(r2-1)*(r2*s2-1)*r*s*(s-1)*(s+1)*(r2*s-1)*(r2*s+3)*(s2-98s+1)*(s2+6s+1)','positive_weights':weights,'all4times21phase_and_all_r_s_coefficients_exact':True,'native_integer_polynomial_products':products,'maximum_integer_coefficient_bits':maxbits,'maximum_injective_encoded_degree':maxdegree,'maximum_dense_polynomial_length':maxterms,'formal_injective_parameter_stride':stride,'all_s_product_support_below_stride':True,'maximum_input_r_s_support':input_support,'numeric_source_denominator_cleared':str(fmpz(L)),'numeric_weight_denominator_bits':D.bit_length(),'reports':reports,'scope':'ONtheconstructedtopplane,actualnecessaryrealQ/Pf andPunitforcefourREAL/yconiccomponenttargetszerooffL/H/q0. ClosedL/H/q0alreadyfullK4recognized168/165/166. AftergluingthisprovesALLclosed CONDITIONALconicrecognition;doesNOTproveAS=>plane.','pinned_inputs':{SOURCE:hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest()},'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/'work/global_plane_conic_parameter_module_native_integer_replay.json').write_text(json.dumps(out,indent=2)+'\n');return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--candidate',default='work/global_plane_conic_parameter_module_rational_weights_candidate.json.gz');a=ap.parse_args();run(a.candidate)
