"""Actual nil pairing and Pfaffian relations on the split off-plane lines."""
import json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();h,u=a.h,a.u;z,o=a.Z,a.O;data=json.load(open(ROOT/'work/h_u_offplane_split_branches.json'));source=json.load(open(ROOT/'work/SFU_h_u_original_real_Q_source.json'));hinv=archive('certificates/first_I_diagonal_after_threeL_constant_determinant48_constructed_recognition_coordinates.json.gz')['fresh_actual_constant_determinant48_adapted_coordinates']['actual_polynomial_inverse'][4]
 r=a.norm((h-1)*(u+1),(h+1)*(u-1));s=a.norm((u-1)**2,(u+1)**2);rp=[o];sp=[o]
 for j in range(8):rp.append(a.mul(rp[-1],r));sp.append(a.mul(sp[-1],s))
 def subrs(c):
  assert not c['imag']and c['den']==[[[0,0],'1']];return a.total(a.mul(a.poly(a.C.constant(fmpq(v))),a.mul(rp[i],sp[j]))for(i,j),v in c['real'])
 oldbeta=list(map(subrs,hinv));change=[[a.decode(c)for c in row]for row in source['actual_old_five_to_new_h_u_polynomial_source_phase_map']];beta=[a.total(a.mul(oldbeta[j],change[j][k])for j in range(5))for k in range(5)]
 for c in beta:a.unit(c[1])
 outputs=[]
 for branch,record in enumerate(data['branches']):
  cols=[{tuple(m):a.decode(c)for m,c in co}for co in record['actual_offplane_F_ell_columns']];P={tuple(m):a.decode(c)for m,c in record['actual_P_branch_remainder']};pfs=[{tuple(m):a.decode(c)for m,c in row}for row in record['actual_Pf15_branch_remainders']];bb={m:a.total(a.mul(beta[j],cols[j].get(m,z))for j in range(5))for m in ((1,0),(0,1))}
  print('BRANCH',branch,'ACTUAL_BETA',[(m,str(c[0].factor()),str(c[1].factor()))for m,c in bb.items()],flush=True)
  quotients=[]
  for idx,pf in enumerate(pfs):
   lead=a.mul(pf.get((4,0),z),a.inv(P[(3,0)]));second=a.mul(a.sub(pf.get((3,1),z),a.mul(lead,P.get((2,1),z))),a.inv(P[(3,0)]));quot={(1,0):lead,(0,1):second};valid=all(pf.get((j,4-j),z)==a.total(a.mul(P.get((j-n[0],4-j-n[1]),z),v)for n,v in quot.items())for j in range(5))
   print('BRANCH',branch,'PFDIVP',idx,valid,[(m,str(c[0].factor()),str(c[1].factor()))for m,c in quot.items()]if valid else'',flush=True)
   quotients.append({'exact_P_divisibility':valid,'quotient':[[list(m),a.encode(v)]for m,v in quot.items()]if valid else None})
  outputs.append({'actual_beta_on_branch':[[list(m),a.encode(c)]for m,c in bb.items()],'actual_Pf_by_P_divisions':quotients})
 result={'actual_original_beta_up_to_known_unit':list(map(a.encode,beta)),'branches':outputs,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/h_u_offplane_pairing_Pf_recognition.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS_OFFPLANE_PAIRING_PF_AUDIT',a.products,a.maxdegrees,a.maxbits,result['seconds'],flush=True);return result
if __name__=='__main__':run()
