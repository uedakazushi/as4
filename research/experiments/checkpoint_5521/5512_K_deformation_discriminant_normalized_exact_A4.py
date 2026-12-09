from pathlib import Path
exec(Path('work/5511_K_deformation_discriminant_exact_A4_Gaussian.py').read_text().split("G,R=GG,RR")[0])
G=GG
def rref(m,n):
 rows=[r[:]for r in m];pivs=[];rank=0
 for pp in range(n):
  hit=next((j for j in range(rank,len(rows))if rows[j][pp]),None)
  if hit is None:continue
  rows[rank],rows[hit]=rows[hit],rows[rank];inv=G.one/rows[rank][pp];rows[rank]=[c*inv for c in rows[rank]]
  for j in range(len(rows)):
   if j!=rank and rows[j][pp]:
    c=rows[j][pp];rows[j]=[a-c*b for a,b in zip(rows[j],rows[rank])]
  pivs.append(pp);rank+=1
  if rank==len(rows):break
 return rows[:rank],pivs
rels,relp=rref(list(map(list,zip(*RR))),16);assert len(relp)==6;R=list(map(list,zip(*rels)));print('RREF_RELATIONS_READY',relp,time.monotonic()-st,flush=True)
rows=[]
for j in range(6):
 for a in range(4):
  left=[G.zero]*64;right=[G.zero]*64
  for word in range(16):left[16*a+word]=R[word][j];right[4*word+a]=R[word][j]
  rows.extend([left,right])
exec(Path('work/5509_K_deformation_discriminant_exact_A4.py').read_text().split('def ech')[1].join(['def ech','']).replace('inv=1/row[pp]','inv=G.one/row[pp]').replace('work/5509_','work/5512_'))
