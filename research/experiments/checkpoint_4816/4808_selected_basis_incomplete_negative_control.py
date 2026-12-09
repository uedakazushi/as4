from pathlib import Path
import json,struct,subprocess,time
from flint import nmod_mat
st=time.monotonic();src=Path('work/4802_parallel_rank_product_controls.py').read_text().split('records=[]')[0];env={'__file__':str(Path('work/4802_parallel_rank_product_controls.py').resolve())};exec(compile(src,'known_rank_product','exec'),env);A,pc,p,ev=env['A'],env['pc'],env['p'],env['ev'];GF=nmod_mat([[ev(a) for a in row] for row in A],p);R,rk=GF.rref();cols=[next(j for j in range(18) if R[i,j]) for i in range(3)];T=nmod_mat([[GF[i,j] for i in range(12)] for j in cols],p);RR,rk=T.rref();rows=[next(j for j in range(12) if RR[i,j]) for i in range(3)];badrow=next(i for i in range(12) if i not in rows);badcol=next(j for j in range(18) if j not in cols);spec=Path('work/4808_rank3_selected_minor.txt');spec.write_text('3 3\n'+' '.join(map(str,cols))+'\n'+' '.join(map(str,rows))+'\n');records=[]
for corruption in [0,1]:
 B=[row[:] for row in A];B[badrow][badcol]+=corruption;rank=int(nmod_mat([[ev(a) for a in row] for row in B],p).rank());assert rank==3+corruption;path=Path('work/4808_selected_'+str(corruption)+'.bin');out='work/4808_selected_'+str(corruption)
 with path.open('wb') as f:
  f.write(struct.pack('<IIII',0x4153344B,0,18,0))
  for j in range(18):
   f.write(struct.pack('<II',j,12))
   for i in range(12):
    d=B[i][j].to_dict();f.write(struct.pack('<QI',i,len(d)))
    for ex,c in d.items():
     assert c.denominator==1;s=str(c.numerator).encode();f.write(struct.pack('<II',int(ex[0])|(int(ex[1])<<8),len(s)));f.write(s)
 with open(out+'.txt','w') as f:subprocess.run(['work/4806_selected_minor_source_rank_engine',str(path),out,'10',str(spec)],stdout=f,stderr=subprocess.STDOUT,check=True)
 r=json.load(open(out+'_report.json'));assert r['new_exact_generic_pivots']==3
 if not corruption:assert r['status']=='ALL_SOURCE_COLUMNS_ZERO_EXACT_GENERIC_RANK'
 else:assert r['status']=='NO_NONZERO_SOURCE_PIVOT' and r['nonzero_residual_source_columns']>0
 records.append(r)
Path('work/4808_selected_basis_negative_control.json').write_text(json.dumps({'status':'PASS_SELECTED_RANK3_BASIS_SPANS_ALL_KNOWN_PRODUCT_BUT_REJECTS_CORRUPTED_RANK4','records':records,'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_SELECTED_RANK3_BASIS_SPANS_ALL_KNOWN_PRODUCT_BUT_REJECTS_CORRUPTED_RANK4',flush=True)
