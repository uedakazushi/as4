"""AS beta-localized linear consequences without inverting the binary content.
Every S^2 coefficient is divisible by the chosen one over the working ring;
all quotients are checked for working-unit denominators before subtraction.
"""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();a.units.extend([a.parentC,a.u-a.parentC]);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_k_zero_C_unit_three_quadric_unit_frame.json'));assert x['rank']==2;R=[[a.decode(v)for v in row]for row in x['actual_quadric_rows']];W=[[a.decode(v)for v in row]for row in x['actual_positive_original15Q_weights']];base=3;A=R[base][0];lines=[];positive=[];quotients=[];scales=[];g=a.z
 for i in range(2,15):
  q=a.mul(R[i][0],a.inv(A));a.unit(q[1]);row=[a.sub(v,a.mul(q,w))for v,w in zip(R[i],R[base])];weights=[a.sub(v,a.mul(q,w))for v,w in zip(W[i],W[base])];assert all(not v[0]for j,v in enumerate(row)if j not in (2,5));pair=[row[2],row[5]];D=a.o
  for p,d in pair:D=a.pmul(D,d//D.gcd(d))
  a.unit(D);pp=[a.pmul(p,D//d)for p,d in pair];G=pp[0].gcd(pp[1]);U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);line=[a.mul(v,scale)for v in pair];weights=[a.mul(v,scale)for v in weights];lines.append(line);positive.append(weights);quotients.append(q);scales.append(scale);g=g.gcd(line[0][0]);print('A0_K0_CUNIT_LINEAR',i,'Scoef',str(line[0][0].factor())[:600],'bcoef',str(line[1][0].factor())[:600],flush=True)
 # Exact positive b*linear identities against the actual original Q3.
 src=json.load(open(ROOT/'work/A_zero_k_zero_C_unit_AS_three_source.json'));original=[[a.decode(v)for v in row]for row in src['actual_original15Q_three_source']]
 for i,weights in enumerate(positive):
  for j in range(6):assert a.total(a.mul(w,original[h][j])for h,w in enumerate(weights))==(lines[i][0]if j==2 else lines[i][1]if j==5 else z)
 out={'status':'ACTUAL_AS_NECESSARY_LINEAR_S_BETA_SOURCE_WITHOUT_ANY_MIXED_CONTENT_INVERSE','actual_base_binary_row_index':base,'actual_content_elimination_quotients':list(map(a.encode,quotients)),'actual_unit_linear_row_scales':list(map(a.encode,scales)),'actual_S_beta_linear_rows':[[a.encode(v)for v in row]for row in lines],'actual_positive_original15Q_blinear_weights':[[a.encode(v)for v in row]for row in positive],'actual_gcd_S_coefficients':a.encode(a.poly(g)),'all78_original_quadric_phase_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_k_zero_C_unit_two_linear_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_A0_K0_CUNIT_TWO_LINEAR_SOURCE','gcd',str(g.factor()),a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
