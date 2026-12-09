from pathlib import Path
from fractions import Fraction
from flint import nmod_mat
import sys,json,time,hashlib,gzip,struct
start=time.monotonic();basepath=sys.argv[1];outprefix=sys.argv[2];base=json.load(open(basepath));P=base['prime'];words=sorted(map(int,base['known_unit_row_weights']));nv=base['variables'];nm=len(base['monomials']);dim=base['modular_nullity'];assert nv==len(words)*nm and base['strategy']=='unscaled_rows';N=nmod_mat(nv,dim,P)
for j,col in enumerate(base['complete_modular_kernel']):
 for i,v in col:N[i,j]=v
assert N.rank()==dim
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')]);binding=json.load(open('work/7414_three_more_exact_point_bindings.json'));assert binding['status'].startswith('PASS_');paths=[x['cache']for x in binding['points']];all_blocks=[];point_list=[]
def qmod(q):
 assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
for path in paths:
 K,T,ns,nt,values,rows=decodepoint(path);assert[w for w in rows if w in set(words)]==words and(ns,nt)==(634,3);keys=list(values);mv=[pow(K,a,P)*pow(T,b,P)%P for a,b in base['monomials']];B=nmod_mat(len(keys),nv,P)
 for i,w in enumerate(words):
  for j,key in enumerate(keys):
   v=qmod(values[key].get(w,Fraction(0)))
   for mb,m in enumerate(mv):B[j,i*nm+mb]=v*m%P
 image=B*N;all_blocks.extend([[int(image[i,j])for j in range(dim)]for i in range(len(keys))]);point_list.append([K,T]);print('RESTRICT_POINT',K,T,'rows',len(keys),flush=True)
B=nmod_mat(all_blocks,P);D,newdim=B.nullspace();newN=N*D;assert newN.rank()==newdim and not any(int(x)for x in B*D);kernel=[[[i,int(newN[i,j])]for i in range(nv)if int(newN[i,j])]for j in range(newdim)];assert all(x[-1][1]==1 for x in kernel)
r={k:base[k]for k in ['degree','strategy','variables','monomials','known_unit_row_weights','source_anchors','prime']};r.update(status='MODULAR_KERNEL_RESTRICTED_AT_THREE_ADDITIONAL_EXACT_QQ_POINTS_GLOBAL_IDENTITIES_PENDING',base_modular_rank=nv-dim,restriction_rank=dim-newdim,modular_rank=nv-newdim,modular_nullity=newdim,complete_modular_kernel=kernel,closed_points=base['closed_points']+point_list,input_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in [basepath,*paths]},seconds=time.monotonic()-start,proof='For complete full-column-rank modular kernel N of M, rank([M;B])=rank(M)+rank(BN), and its kernel equals N*ker(BN). All B values are reductions of exact QQ all-source/target point caches. Gives only upper bound on characteristic-zero bounded polynomial coefficient space; no global positive identity follows.',scope='Necessary bounded polynomial row-covector constraints only; no classification claim.');Path(outprefix+'.json').write_text(json.dumps(r,indent=2)+'\n');print('RESTRICTED_KERNEL',newdim,'rank',nv-newdim,'seconds',r['seconds'],flush=True)
