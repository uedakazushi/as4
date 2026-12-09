from pathlib import Path
exec(compile(Path('work/3299_formIII_involution_candidates.py').read_text().split('normals=[]')[0],'original_two_models','exec'))
Cs=[];Ks=[]
for v in [v0,v1]:
 CC=s.zeros(12)
 for co,(i,j)in zip(N*v,PAIRS):CC[i,j]=co;CC[j,i]=-co
 CC=CC.applyfunc(s.cancel);Cs.append(CC);A=CC[:6,:6];B=CC[:6,6:];K=(-A.inv()*B).applyfunc(s.cancel).col_join(s.eye(6));assert(CC*K).applyfunc(s.cancel)==s.zeros(12,6);Ks.append(K)
D=(Ks[0][:6,:]-Ks[1][:6,:]).applyfunc(s.cancel);det=s.factor(D.det());rank=D.subs(ell,2).rank();print('PAIR_KERNEL_GRAPH_DIFFERENCE','det',det,'rank_lambda2',rank,time.monotonic()-start,flush=True)
# Exact rank and common radical, with all coordinate denominators exposed.
common=D.nullspace();common=[v.applyfunc(s.cancel)for v in common];common12=[(Ks[0]*v).applyfunc(s.cancel)for v in common];print('EXACT_COMMON_RADICAL',len(common12),'genericrank',6-len(common12),'denoms',[str(s.factor(s.lcm([s.denom(c)for c in v])))for v in common12],flush=True)
rec={'status':'EXACT_QQ_PAIR_KERNEL_GEOMETRY_DISCOVERY_NOT_EXHAUSTION','graph_difference_determinant':str(det),'generic_graph_difference_rank':6-len(common12),'common_kernel_dimension':len(common12),'kernel_graphs':[[[str(c)for c in row]for row in K.tolist()]for K in Ks],'graph_difference':[[str(c)for c in row]for row in D.tolist()],'common_kernel':[[str(c)for c in v]for v in common12],'seconds':time.monotonic()-start};Path('work/3339_formIII_pair_kernel_geometry.json').write_text(json.dumps(rec,indent=2,default=int)+'\n')
