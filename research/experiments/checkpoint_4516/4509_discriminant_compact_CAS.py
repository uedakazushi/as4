from pathlib import Path
import sys,json,time
sys.path.insert(0,'code');from univariate_rational_groebner import RationalUnivariateGroebner
from flint import fmpq_mpoly
st=time.monotonic();D=json.load(open('work/4508_discriminant_mu3_sources.json'));A=RationalUnivariateGroebner(tuple('w'+str(j)for j in range(9)));ctx=A.ctx;q,*w=ctx.gens();rows=Path('work/4506_discriminant_mu3_PL_pivots.txt').read_text().splitlines();sel=[int(r.split()[0])-675 for r in rows[1:]if int(r.split()[0])>=675];sources=[A.primitive(fmpq_mpoly(z,ctx))for z in D['Q']+[D['Pf'][j]for j in sel]];P=A.primitive(fmpq_mpoly(D['P'],ctx));assert len(sel)==34
for case,value in [('affine',ctx.constant(1)),('boundary',ctx.constant(0))]:
 sub=[q]+w[:8]+[value];ps=[A.primitive(z.compose(*sub))for z in sources];pp=A.primitive(P.compose(*sub));lines=['ring r=(0,qq),('+','.join('w'+str(j)for j in range(8))+',zz),dp;short=0;option(redSB);','poly PP='+str(pp)+';','ideal I='+','.join(map(str,ps))+',zz*PP-1;','print("COMPACT_'+case.upper()+'_READY");','ideal G=std(I);','print("G_BEGIN");','for(int j=1;j<=size(G);j++){print(string(G[j]));}','print("G_END");','print("DIM="+string(dim(G)));','print("VDIM="+string(vdim(G)));','if(size(reduce(I,G))!=0){print("ERROR_SOURCE_REMAINDER");}','print("COMPACT_'+case.upper()+'_DONE");','quit;'];Path('work/4509_discriminant_compact_'+case+'.sing').write_text('\n'.join(lines)+'\n')
print('COMPACT49_SOURCE_EXPORTED',time.monotonic()-st)
