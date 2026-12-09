from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly,nmod_poly
st=time.monotonic();A=json.load(open('work/4587_diagonal_unit_bad_inventory.json'));B=json.load(open('work/4591_permuted_unit_bad_inventory.json'));d1={tuple(r['coefficients']):r for r in A['factors']};d2={tuple(r['coefficients']):r for r in B['factors']};shared=set(d1)&set(d2);C1=[k for k in d1 if k not in shared];C2=[k for k in d2 if k not in shared];prime=2305843009213693951
assert prime==(1<<61)-1
def balanced(polys,one):
 if not polys:return one
 while len(polys)>1:polys=[polys[j]*polys[j+1]if j+1<len(polys)else polys[j]for j in range(0,len(polys),2)]
 return polys[0]
def gfpoly(k):
 cs=[]
 for c in k:
  c=fmpq(c);assert int(c.denominator)%prime;cs.append(int(c.numerator)*pow(int(c.denominator),-1,prime)%prime)
 p=nmod_poly(cs,prime);assert p.degree()==len(k)-1;return p
P=balanced([gfpoly(k)for k in C1],nmod_poly([1],prime));Q=balanced([gfpoly(k)for k in C2],nmod_poly([1],prime));assert P.degree()==sum(len(k)-1 for k in C1);assert Q.degree()==sum(len(k)-1 for k in C2);res=int(P.resultant(Q));assert res,('MODULAR_RESULTANT_ZERO_NOT_A_COVER',len(shared));E=balanced([fmpq_poly([fmpq(c)for c in k])for k in shared],fmpq_poly([1]));report={'status':'PASS_EXACT_TWO_BASIS_OPEN_COVER_FROM_NONZERO_MODULAR_RESULTANT','basis1_factors':len(d1),'basis2_factors':len(d2),'basis1_D_degree':A['squarefree_D_degree'],'basis2_D_degree':B['squarefree_D_degree'],'common_factor_count':len(shared),'E_degree':int(E.degree()),'E_coefficients':list(map(str,E.coeffs())),'common_factors':[d1[k]for k in sorted(shared,key=lambda k:(len(k),k))],'complement_degrees':[int(P.degree()),int(Q.degree())],'prime':prime,'nonzero_modular_resultant':res,'all_leading_degrees_preserved':True,'exact_gcd_of_squarefree_D1_D2_by_gcd_EC1_EC2_identity':True,'seconds':time.monotonic()-st};Path('work/4592_diagonal_two_basis_cover.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k not in ['E_coefficients','common_factors']},flush=True);print('E_FACTORS',[(r['degree'],r['coefficients']if r['degree']<=2 else '')for r in report['common_factors']],flush=True)
