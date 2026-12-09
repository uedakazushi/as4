from pathlib import Path
import json,struct,time,math,hashlib,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
start=time.monotonic();sourcepath=sys.argv[1]if len(sys.argv)>1 else'work/6146_axis_full_rational_source.json';prefix=sys.argv[2]if len(sys.argv)>2 else'work/6148_axis_combined_constant_matrix';s=json.load(open(sourcepath));ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)));Z=ctx.gens();Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in s['original_all495_Pf8']];P=fmpq_mpoly(s['P'],ctx)
source=[q*Z[i]*Z[j]for q in Q for i in range(12)for j in range(i,12)]+Phi;pw=[P*z for z in Z];assert len(source)==1665
def coeffs(p):
 d={}
 for ex,c in p.to_dict().items():assert sum(ex)==4 and c.denominator==1;d[sum(int(e)<<(4*j)for j,e in enumerate(ex))]=int(c)
 return d
C=list(map(coeffs,source+pw));rows=sorted(set().union(*(set(c)for c in C)));prime=1000000007;V=[[c.get(r,0)%prime for r in rows]for c in C];order=sorted(range(1665),key=lambda j:(len(C[j]),sum(abs(c).bit_length()for c in C[j].values()),j));A=nmod_mat([[V[j][i]for j in order+list(range(1665,1677))]for i in range(len(rows))],prime);R,rank=A.rref();pivot=[next(j for j in range(1677)if R[i,j])for i in range(rank)];sourceidx=[order[j]for j in pivot if j<1665];free=[j-1665 for j in pivot if j>=1665];rhs=[j for j in range(12)if j not in free];chosen=sourceidx+[1665+j for j in free];assert len(chosen)==rank and rhs
RM,rr=nmod_mat([V[j]for j in chosen],prime).rref();assert rr==rank;minor=[rows[next(j for j in range(len(rows))if RM[i,j])]for i in range(rank)];out=Path(prefix+'.bin');outkeys=sourceidx+[3000+j for j in free]+[3000+j for j in rhs]
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,rank,len(rows),len(rhs)));f.write(struct.pack('<'+'I'*len(outkeys),*outkeys));f.write(struct.pack('<'+'Q'*rank,*minor))
 for j in chosen+[1665+j for j in rhs]:
  col=C[j];f.write(struct.pack('<I',len(col)))
  for r,c in sorted(col.items()):
   ss=str(c).encode();f.write(struct.pack('<QIII',r,1,0,len(ss)));f.write(ss)
report={'status':'FINITE_PRIME_AXIS_CONSTANT_COMBINED_ORIGINAL_SOURCE_AND_FREE_PW_PROPOSAL_MATRIX_NOT_NECESSITY_PROOF','prime':prime,'source_rank':len(sourceidx),'combined_rank':rank,'all_rows':len(rows),'original_source_indices':sourceidx,'free_Pw_indices':free,'dependent_Pw_indices':rhs,'source_keys':outkeys[:rank],'target_keys':outkeys[rank:],'minor_rows':minor,'binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'binary_bytes':out.stat().st_size,'scope':'Combinedbasis includesEXPLICITfreePw columns, which areNOToriginalvanishing sources. Exactallrowidentities Pz_dep=sum_originalN*F+sum_freeC*Pz_free implynewlinearnecessities ONLYaftermovingfreePw toleftandPunit. NeedQQconstantcoeffreconstruction+full1360integerrowchecks beforeanyclaim.','seconds':time.monotonic()-start}
Path(prefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k not in ['source_keys','target_keys','minor_rows','original_source_indices']},flush=True)
