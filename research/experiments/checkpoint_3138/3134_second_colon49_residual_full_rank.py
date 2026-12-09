from pathlib import Path
import gzip,pickle,json,time,sys
from array import array
from flint import nmod_mat
start=time.monotonic();records=[]
with gzip.open('work/3133_second_colon49_full_residual_block.binary.gz','rb')as st:
 header=pickle.load(st);R1bytes=pickle.load(st)['source_pivot_R_rows'];R1=array('I');R1.frombytes(R1bytes);del R1bytes
 while True:
  n=pickle.load(st)
  if n.get('completed'):footer=n;break
  ex=array('H');ex.frombytes(n.pop('exponents'));co=array('I');co.frombytes(n.pop('coefficients'));assert len(ex)==14*len(co)==14*n['terms'];records.append((n['original_column'],ex,co))
assert footer['completed']and header['byteorder']==sys.byteorder;prime=header['prime'];ns=header['source_affine_multiple_count'];oldwidth=header['matrix_width'];sources=[n for n in records if n[0]<ns];targets={n[0]:n for n in records if n[0]>=ns};allcols=sources+[targets.get(j,(j,array('H'),array('I')))for j in range(ns,oldwidth)];universe=set()
for j,ex,co in allcols:
 for h in range(len(co)):universe.add(tuple(ex[14*h:14*h+14]))
mons=sorted(universe);where={m:i for i,m in enumerate(mons)};A=nmod_mat(len(mons),len(allcols),prime)
for col,(j,ex,co)in enumerate(allcols):
 for h,c in enumerate(co):A[where[tuple(ex[14*h:14*h+14])],col]=int(c)
print('FULL_GF_RESIDUAL_COEFFICIENT_MATRIX_READY',len(mons),len(allcols),len(sources),time.monotonic()-start,flush=True);R,rank=A.rref();pc=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 pc.append(j);j+=1
free=[j for j in range(len(sources),len(allcols))if j not in pc];print('FULL_GF_RESIDUAL_RANK_DONE',rank,len(free),time.monotonic()-start,flush=True);relations=[]
chosen=[]
for group in range(5):
 groupfree=[j for j in free if header['target_descriptors'][allcols[j][0]-ns][0]==group]
 unit=[j for j in groupfree if header['target_descriptors'][allcols[j][0]-ns][1][0]!='monomial']
 if groupfree:chosen.append((unit or groupfree)[0])
for jj in chosen:
 w={jj:1}
 for i,col in enumerate(pc):
  if R[i,jj]:w[col]=(-int(R[i,jj]))%prime
 V=nmod_mat(len(allcols),1,prime)
 for j,a in w.items():V[j,0]=a
 assert not any(int(v)for v in (A*V).entries())
 orig={allcols[j][0]:a for j,a in w.items()};base=list(orig.items())
 for i,col in enumerate(header['sample_source_pivot_columns']):
  c=sum(int(R1[i*oldwidth+j])*a for j,a in base)%prime
  if c:orig[col]=(-c)%prime
 relations.append({'free_original_column':allcols[jj][0],'target_descriptor':header['target_descriptors'][allcols[jj][0]-ns],'original_weights':[[j,a]for j,a in sorted(orig.items())],'full_residual_coefficient_vector_zero':True});print('FULL_GF_ORIGINAL_POLYNOMIAL_IDENTITY_FROM_BLOCK_PASS',allcols[jj][0],len(orig),time.monotonic()-start,flush=True)
report={'status':'FULL_GF_SECOND_COLON49_AFFINE_RELATIONS_PASS_NOT_QQ_PROOF'if relations else'NO_GF_TARGET_RELATION_IN_FULL_SECOND_COLON49_AFFINE_ANSATZ','prime':prime,'sample_source_rank':len(header['sample_source_pivot_columns']),'full_residual_shape':[len(mons),len(allcols)],'residual_source_columns':len(sources),'full_residual_rank_with_targets':rank,'full_total_source_rank':len(header['sample_source_pivot_columns'])+sum(j<len(sources)for j in pc),'target_free_columns':[allcols[j][0]for j in free],'target_descriptors':header['target_descriptors'],'original_source_normalizations':header['source_normalizations'],'relations':relations,'full_allambient_coefficients_checked':True,'limitations':'FiniteGF affine-parameter ansatz only. No QQ identity or closed-parameter coverage claimed. Every positive result uses complete residual coefficient space and exact source-column projection identities.','seconds':time.monotonic()-start};Path('work/3134_second_colon49_residual_full_rank.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['full_total_source_rank'],report['seconds'],flush=True)
