"""Audit the two binary branches away from ell=m=0, using actual P.
All substitutions use monic Sell and Uell; only ell itself is cancelled
on the explicitly stated off-plane chart. Parameter denominators stay units.
"""
import json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();x=json.load(open(ROOT/'work/h_u_split_six_quadric_frame.json'));src=json.load(open(ROOT/'work/SFU_h_u_adapted_Pf15_P_unit_source.json'));m2=list(map(tuple,x['actual_phase_monomials']));R=[[a.decode(c)for c in row]for row in x['actual_six_quadric_frame']];roots=[a.decode(c)for c in x['actual_binary_roots']];z,o=a.Z,a.O
 def coeff(row,ij):
  m=tuple(ij.count(j)for j in range(5));return row[m2.index(m)]
 def pprod(A,B):
  ans={}
  for m,v in A.items():
   for n,w in B.items():k=tuple(p+q for p,q in zip(m,n));ans[k]=a.add(ans.get(k,z),a.mul(v,w))
  return{k:v for k,v in ans.items()if v[0]}
 def substitute(poly,columns):
  answer={}
  for m,v in poly:
   term={(0,0):v}
   for j,power in enumerate(m):
    for repeat in range(power):term=pprod(term,columns[j])
   for k,w in term.items():answer[k]=a.add(answer.get(k,z),w)
  return{k:v for k,v in answer.items()if v[0]}
 def decodepoly(row):return[(tuple(m),a.poly(a.C.from_dict({(h,u):fmpq(c)for h,u,c in co})))for m,co in row]
 P=decodepoly(src['actual_unit_normalized_mainP']);out=[]
 for branch,k in enumerate(roots):
  kk=a.mul(k,k)
  def lin(row):return a.add(coeff(row,[1,3]),a.mul(k,coeff(row,[1,4])))
  def quad(row):return a.total([coeff(row,[3,3]),a.mul(k,coeff(row,[3,4])),a.mul(kk,coeff(row,[4,4]))])
  S={(1,0):a.neg(lin(R[4])),(0,1):a.neg(quad(R[4]))};U={(1,0):a.neg(lin(R[2])),(0,1):a.neg(quad(R[2]))};columns=[S,{(1,0):o},U,{(0,1):o},{(0,1):k}]
  qsubs=[substitute(list(zip(m2,row)),columns)for row in R];psub=substitute(P,columns);pfsubs=[substitute(decodepoly(row),columns)for row in src['actual_unit_normalized_Pf_rows']]
  assert not any(qsubs)
  for i,pf in enumerate(pfsubs):
   D=a.o
   for n,d in pf.values():D=D*(d//D.gcd(d))
   G=a.z
   for n,d in pf.values():G=G.gcd(n*(D//d))
   print('BRANCH',branch,'PF',i,'content_degrees',list(map(int,G.degrees())),'phase_terms',len(pf),flush=True)
  out.append({'binary_root':a.encode(k),'actual_offplane_F_ell_columns':[[[list(m),a.encode(v)]for m,v in sorted(co.items())]for co in columns],'actual_Q_branch_remainders':[[[list(m),a.encode(v)]for m,v in sorted(co.items())]for co in qsubs],'actual_P_branch_remainder':[[list(m),a.encode(v)]for m,v in sorted(psub.items())],'actual_Pf15_branch_remainders':[[[list(m),a.encode(v)]for m,v in sorted(co.items())]for co in pfsubs]})
 result={'branches':out,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};assert time.monotonic()-st<600;signal.alarm(0);(ROOT/'work/h_u_offplane_split_branches.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS_EXACT_BRANCH_SUBSTITUTIONS',a.products,a.maxdegrees,a.maxbits,result['seconds'],flush=True);return result
if __name__=='__main__':run()
