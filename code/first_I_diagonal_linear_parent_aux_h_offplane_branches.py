"""Two rational-parent off-plane lines on the auxiliary h quadratic cover.
The source remains allclosed172; here n=1 is explicitly excluded and must
be glued from its already proved complete original classification.
"""
import itertools,json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();h,u=a.h,a.u;a.units.append(h*h+1);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/linear_parent_n_u_unit_quadric_frame_open_n1.json'));src=json.load(open(ROOT/'work/linear_parent_n_u_Pf15_P_source.json'));assert x['completed_n1_stratum_inverted']and x['rank']==6 and not x['actual_remaining_quadric_rows'];Ccache={};powers={}
 def power(p,j):
  key=(str(p),j)
  if key not in powers:powers[key]=a.o if j==0 else a.pmul(power(p,j-1),p)
  return powers[key]
 def nu_poly(row):
  key=tuple((tuple(m),str(q))for m,q in row)
  if key in Ccache:return Ccache[key]
  deg=max((m[0]for m,q in row),default=0);num=a.z
  for(i,j),q in row:num=a.bound(num+a.pmul(a.pmul(a.C.constant(fmpq(q))*power(h*h+h+1,i),power(h,deg-i)),power(u,j)))
  answer=a.norm(num,power(h,deg));Ccache[key]=answer;return answer
 def decnu(c):assert not c['imag'];return a.mul(nu_poly(c['real']),a.inv(nu_poly(c['den'])))
 R=[[decnu(c)for c in row]for row in x['actual_quadric_frame']];weights=[[decnu(c)for c in row]for row in x['actual_positive_original15Q_weights']];m2=list(map(tuple,x['actual_phase_monomials']));sm=m2.index((1,0,0,0,1));value=R[5][sm];a.unit(value[0]);a.unit(value[1]);iv=a.inv(value);R[5]=[a.mul(v,iv)for v in R[5]];weights[5]=[a.mul(v,iv)for v in weights[5]]
 for i in range(5):
  value=R[i][sm];R[i]=[a.sub(v,a.mul(value,w))for v,w in zip(R[i],R[5])];weights[i]=[a.sub(v,a.mul(value,w))for v,w in zip(weights[i],weights[5])]
 kplus=a.norm(2*(h*h*u**4+1),h);kminus=a.norm(2*(h*h+u**4),h);binary=R[3];assert binary[12]==o and all(not v[0]for j,v in enumerate(binary)if j not in(12,13,14));assert binary[13]==a.neg(a.add(kplus,kminus))and binary[14]==a.mul(kplus,kminus);diff=a.sub(kplus,kminus);a.unit(diff[0]);a.unit(diff[1])
 def decodepoly(row):return[(tuple(m),nu_poly([[list((i,j)),q]for i,j,q in co]))for m,co in row]
 P=decodepoly(src['actual_unit_normalized_mainP']);PF=list(map(decodepoly,src['actual_unit_normalized_Pf_rows']))
 def pprod(A,B):
  out={}
  for m,v in A.items():
   for n,w in B.items():k=tuple(i+j for i,j in zip(m,n));out[k]=a.add(out.get(k,z),a.mul(v,w))
  return{k:v for k,v in out.items()if v[0]}
 def substitute(poly,cols):
  out={}
  for m,v in poly:
   term={(0,0):v}
   for j,power in enumerate(m):
    for repeat in range(power):term=pprod(term,cols[j])
   for k,v in term.items():out[k]=a.add(out.get(k,z),v)
  return{k:v for k,v in out.items()if v[0]}
 def co(row,ij):return row[m2.index(tuple(ij.count(j)for j in range(5)))]
 def encode(poly):return[[list(m),a.encode(v)]for m,v in sorted(poly.items())]
 branches=[]
 for branch,k in enumerate((kplus,kminus)):
  signal.alarm(120);kk=a.mul(k,k)
  def lin(row):return a.add(a.mul(co(row,[1,3]),k),co(row,[1,4]))
  def quad(row):return a.total([a.mul(co(row,[3,3]),kk),a.mul(co(row,[3,4]),k),co(row,[4,4])])
  S={(1,0):a.neg(lin(R[5])),(0,1):a.neg(quad(R[5]))};W={(1,0):a.neg(lin(R[4])),(0,1):a.neg(quad(R[4]))};cols=[S,{(1,0):o},W,{(0,1):k},{(0,1):o}];qsubs=[substitute(list(zip(m2,row)),cols)for row in R];psub=substitute(P,cols);pfsubs=[substitute(row,cols)for row in PF]
  print('RATIONAL_OFFPLANE_BRANCH',branch,'Qremainders',[len(q)for q in qsubs],'Pterms',len(psub),'Pf_terms',[len(q)for q in pfsubs],'products',a.products,'seconds',time.monotonic()-st,flush=True)
  assert not any(qsubs)
  branches.append({'actual_binary_ell_over_m_root':a.encode(k),'actual_offplane_F_m_columns':list(map(encode,cols)),'actual_Q_branch_remainders':list(map(encode,qsubs)),'actual_P_branch_remainder':encode(psub),'actual_Pf15_branch_remainders':list(map(encode,pfsubs))})
 out={'status':'TWO_EXACT_RATIONAL_PARENT_OFFPLANE_LINES_ON_AUXILIARY_H_COVER_N_NOT_ONE','auxiliary_cover':'n=h+h^-1+1;h2+1 invertible corresponds precisely to already classified n1','actual_retargeted_six_quadric_frame':[[a.encode(v)for v in row]for row in R],'actual_retargeted_positive_original15Q_weights':[[a.encode(v)for v in row]for row in weights],'actual_binary_root_difference_unit':a.encode(diff),'branches':branches,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st,'scope':'Necessarysource/branchsubstitutionsonly. NoPnilpotenceororiginalAS=>planeclaimyet; n1requiresknownoriginalclassificationglue.'};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/linear_parent_aux_h_offplane_branches.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_EXACT_RATIONAL_PARENT_AUX_H_OFFPLANE_SUBSTITUTIONS',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
