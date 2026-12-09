from pathlib import Path
from fractions import Fraction
from flint import nmod_mat
import json,time,hashlib,gzip
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')]);base=json.load(open('work/7519_virtual260_degree4_twenty_point_constraints.json'));P=base['prime'];nv=base['variables'];words=base['word_rows'];nm=len(base['monomials']);dim=base['nullity'];N=nmod_mat(nv,dim,P)
for j,col in enumerate(base['complete_modular_kernel']):
 for i,v in col:N[i,j]=v
assert N.rank()==dim;B=decode('work/7447_actual_delta_squared_virtual_source_virtual_source.bin.gz')[4000000000];L=decode('work/7461_actual_exact_multiplier_prepass_multipliers.bin.gz');pivot=8858374144;binding=json.load(open('work/7532_one_extra_exact_point_bindings.json'));assert binding['status'].startswith('PASS_');blocks=[];cases=[];lambda_checks=0
for c in binding['points']:
 path=c['cache'];assert hashlib.file_digest(gzip.open(path,'rb'),'sha256').hexdigest()==c['raw_sha256'];K,T,ns,nt,C,oldwords=decodepoint(path);sv=[int(F(K,T))for F in sf];assert all(f%P for f in sv)
 def evaluate(a):
  if a is None:return Fraction(0)
  q,e,F=a;v=q*int(F(K,T))
  for f,n in zip(sv,e):v*=Fraction(f)**n
  return v
 def mod(q):q=Fraction(q);assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
 b={w:evaluate(B.get(w))for w in words};ell={key:evaluate(col.get(pivot))for key,col in L.items()}
 for key in C:assert ell[key]==C[key].get(pivot,0)/sv[4]**2;lambda_checks+=1
 A=nmod_mat([[(mod(C[key].get(w,0))-mod(ell[key])*mod(b[w]))%P for w in words]for key in C],P);mv=[pow(K,a,P)*pow(T,b,P)%P for a,b in base['monomials']];E=nmod_mat(len(words),dim,P)
 for j,col in enumerate(base['complete_modular_kernel']):
  for i,v in col:E[i//nm,j]=(int(E[i//nm,j])+v*mv[i%nm])%P
 image=A*E;blocks.extend([[int(image[i,j])for j in range(dim)]for i in range(ns+nt)]);cases.append([K,T]);print('NEW_QUARTIC_KERNEL_POINT',K,T,flush=True)
A=nmod_mat(blocks,P);D,newdim=A.nullspace();small=nmod_mat(dim,newdim,P)
for i in range(dim):
 for j in range(newdim):small[i,j]=D[i,j]
newN=N*small;assert newN.rank()==newdim;r=dict(status='EXACT_VIRTUAL260_DEGREE4_NECESSARY_KERNEL_TWENTYONE_QQ_POINTS_FIFTEEN_SOURCE_ANCHORS',degree=4,prime=P,variables=nv,word_rows=words,monomials=base['monomials'],nullity=newdim,rank=nv-newdim,complete_modular_kernel=[[[i,int(newN[i,j])]for i in range(nv)if newN[i,j]]for j in range(newdim)],base_necessary_kernel_dimension=dim,new_QQ_points=cases,independent_actual_lambda_point_checks=lambda_checks,input_kernel_sha256=hashlib.file_digest(open('work/7519_virtual260_degree4_twenty_point_constraints.json','rb'),'sha256').hexdigest(),new_point_binding='work/7532_one_extra_exact_point_bindings.json',seconds=time.monotonic()-start,scope='Necessary constraints only. Zero rules out the bounded QQ global covector space; positive finite-field kernels require QQ reconstruction and all-source/target exact verification. No classification claim.');out=Path('/tmp/as4-research/7534_virtual260_degree4_twentyone_point_constraints.json');out.write_text(json.dumps(r,indent=2)+'\n');link=Path('work')/out.name;assert not link.exists()and not link.is_symlink();link.symlink_to(out);assert newdim>=6;print('QUARTIC_TWENTYONE_POINT_NECESSARY_KERNEL',newdim,r['seconds'],flush=True)
