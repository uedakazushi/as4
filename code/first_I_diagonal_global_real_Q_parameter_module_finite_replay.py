"""NATIVE finite coefficient replay of full moduleweights export.
Finite only,NOT QQ proof. All70phase/r/s coefficients;formalKronecker
withverifiedsupport.2mcells/1mproducts/24000degree/120s/600s/2GiB.
"""
import json,math,re,resource,signal,time
from pathlib import Path
from flint import fmpq,fmpq_mpoly_ctx,nmod_poly
from first_I_reflected_regular_points import ROOT

def parse(text):
 out={}
 if text=='0':return out
 for term in re.findall(r'[+-]?[^+-]+',text):
  sign=-1 if term[0]=='-'else 1;term=term.lstrip('+-');co=sign;mon=[0,0]
  for token in term.split('*'):
   if token[0]in'rs':j=int(token[0]=='s');mon[j]+=int(token.split('^')[1])if'^'in token else 1
   else:co*=int(token)
  out[tuple(mon)]=out.get(tuple(mon),0)+co
 return out

def run(prime=1009,weights_path="work/global_real_Q_parameter_module_pruned_weights.txt"):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));p=prime;assert p.bit_length()<=59;lines=(ROOT/weights_path).read_text().splitlines();assert lines[0]=='135,2'and len(lines)==2;entries=list(map(parse,lines[1].split(',')));assert len(entries)==270;ids=json.load(open(ROOT/'work/global_real_Q_parameter_module_pruned_source_indices.json'));source=json.load(open(ROOT/'work/global_real_Q_weighted_r_actual_source.json'));assert len(ids)==135;maxW=[max((m[j]for co in entries for m in co),default=0)for j in range(2)];maxF=[max(a[j]for i in ids for m,co in source['actual_columns'][i]for a in co)for j in range(2)];stride=1<<(maxW[1]+maxF[1]).bit_length();assert stride>maxW[1]+maxF[1];products=0;maxdegree=0
 def ev(c):q=fmpq(c);assert int(q.denominator)%p;return int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
 def encode(co):
  nonlocal maxdegree
  dd={stride*a+b:ev(c)for(a,b),c in co.items()if c};degree=max(dd,default=-1);assert degree<=24000 and len(dd)<=100000;maxdegree=max(maxdegree,degree);return nmod_poly([dd.get(k,0)for k in range(degree+1)],p)
 def mul(a,b):
  nonlocal products,maxdegree
  products+=1;assert products<=1000000;v=a*b;maxdegree=max(maxdegree,int(v.degree()));assert v.degree()<=24000;return v
 zero=nmod_poly([],p);sums=[[zero for _ in range(70)]for h in range(2)]
 for j,i in enumerate(ids):
  W=[encode(entries[2*j+h])for h in range(2)]
  for phase,co in source['actual_columns'][i]:
   F=encode({(a,b):fmpq(c)for a,b,c in co})
   for h in range(2):sums[h][phase]+=mul(W[h],F)
 C=fmpq_mpoly_ctx.get(('r','s'));r,s=C.gens();factor=(r*r-1)*(r*r*s*s-1)*r*s*(s-1)*(s+1)*(r*r*s-1)*(r*r*s+3)*(s*s-98*s+1)*(s*s+6*s+1)
 for h,raw in enumerate(source['actual_targets_P_ell_m']):
  target={phase:(C.from_dict({(a,b):fmpq(c)for a,b,c in co})*factor).to_dict()for phase,co in raw};assert max((b for co in target.values()for a,b in co),default=0)<stride
  for phase in range(70):assert sums[h][phase]==encode(target.get(phase,{})),('FINITEallphasecoefficient',h,phase)
 out={'status':'FINITE_PRIME_FULL_MODULE_WEIGHT_EXPORT_NATIVE_REPLAY_ONLY_NOT_CHARZERO_PROOF','prime':p,'source_count':135,'all2times70phase_all_r_s_coefficients_exact_mod_p':True,'actual_weight_r_s_maxima':maxW,'actual_source_r_s_maxima':maxF,'formal_integer_encoding_stride':stride,'native_modular_polynomial_products':products,'max_encoded_degree':maxdegree,'seconds':time.monotonic()-st};signal.alarm(0);(ROOT/f'work/global_real_Q_parameter_module_native_finite_replay_prime{p}.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True);return out
if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--prime',type=int,default=1009);ap.add_argument('--weights',default='work/global_real_Q_parameter_module_pruned_weights.txt');a=ap.parse_args();run(a.prime,a.weights)
