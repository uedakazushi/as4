from pathlib import Path
import runpy,struct,math,json,time
from flint import fmpq_mat,fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();m=runpy.run_path('work/6041_extract_single_A0_witness_input.py');n=472;keys=m['keys'][:473];minor=list(struct.unpack('<'+'Q'*n,m['minor']));cols=[]
for raw in m['records'][:473]:
 pos=0;count=struct.unpack_from('<I',raw,pos)[0];pos+=4;col={}
 for _ in range(count):
  row,nt=struct.unpack_from('<QI',raw,pos);pos+=12;value=0
  for _ in range(nt):e,ln=struct.unpack_from('<II',raw,pos);pos+=8;c=int(raw[pos:pos+ln]);pos+=ln;value+=c*8**(e&255)*9**((e>>8)&255)
  col[row]=value
 assert pos==len(raw);cols.append(col)
gcds=[math.gcd(*c.values())for c in cols];assert all(gcds);A=fmpq_mat([[cols[j].get(r,0)//gcds[j]for j in range(n)]for r in minor]);b=fmpq_mat([[cols[n].get(r,0)//gcds[n]]for r in minor]);x=A.solve(b);coeff=[x[j,0]*fmpq(gcds[n],gcds[j])for j in range(n)];Path('work/6042_single_A0_point_proposal.txt').write_text('\n'.join(str(c)+';'for c in coeff)+'\n');meta=json.load(open('work/5900_conditional_parameter_module.json'))['targets'][0];pc=fmpq_mpoly_ctx.get(('k','tau'));D0=fmpq_mpoly(meta['denominator'],pc)(8,9)
for j,c in enumerate(coeff[466:]):assert c*D0+fmpq_mpoly(meta['linear_coefficients'][j+3],pc)(8,9)==0
rows=sorted({r for c in cols for r in c});assert len(rows)==495;bad=next(r for r in rows if r not in minor)
def write(path,corrupt=False):
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x41533447,n,495,1));f.write(struct.pack('<'+'I'*473,*keys));f.write(m['minor'])
  for j,col in enumerate(cols):
   col=col.copy()
   if corrupt and j==n:col[bad]=col.get(bad,0)+1
   f.write(struct.pack('<I',len(col)))
   for r,value in sorted(col.items()):
    f.write(struct.pack('<QI',r,int(bool(value))))
    if value:s=str(value).encode();f.write(struct.pack('<II',0,len(s)));f.write(s)
write(Path('work/6042_single_A0_point_positive.bin'));write(Path('work/6042_single_A0_point_bad_unselected_row.bin'),True);report={'status':'SINGLE_A0_POINT_PROPOSALS_AND_CONTROLS_PREPARED_NOT_GENERIC_PROOF','point':[8,9],'functions':472,'all_original_monomial_rows':495,'exact_last6_flag_checks':6,'corrupted_unselected_monomial_row':bad,'seconds':time.monotonic()-st};Path('work/6042_single_A0_point_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
