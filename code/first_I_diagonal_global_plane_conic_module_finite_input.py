"""Finite module for CONDITIONALglobalplaneconicnecessity, notproof."""
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
SOURCE='research_inputs/first_I_diagonal_global_constructed_plane_real_Q_Pf_four_conic_component_source.json.gz'
def create(prime,ids):
 data=archive(SOURCE)['record'];assert ids==data['actual_selected_source_indices']and len(ids)==65;C=fmpq_mpoly_ctx.get(('r','s'));r,s=C.gens();factor=(r*r-1)*(r*r*s*s-1)*r*s*(s-1)*(s+1)*(r*r*s-1)*(r*r*s+3)*(s*s-98*s+1)*(s*s+6*s+1);tag=f'global_plane_conic_primefield_module_{prime}'
 def ev(c):q=fmpq(c);assert int(q.denominator)%prime;return int(q.numerator)%prime*pow(int(q.denominator)%prime,-1,prime)%prime
 def pol(co):return'+'.join(str(ev(c))+(f'*r^{a}'if a else'')+(f'*s^{b}'if b else'')for a,b,c in co if ev(c))or'0'
 def vec(row):dd={m:pol(co)for m,co in row};return'['+','.join(dd.get(j,'0')for j in range(21))+']'
 target=[]
 for row in data['actual_targets']:target.append([[m,[[a,b,str(c)]for(a,b),c in(C.from_dict({(a,b):fmpq(c)for a,b,c in co})*factor).to_dict().items()]]for m,co in row])
 source='ring R='+str(prime)+',(r,s),dp;\noption(redSB);short=0;\nmodule M='+','.join(vec(data['actual_columns'][i])for i in ids)+';\nmodule T='+','.join(vec(row)for row in target)+';\n'+f'''int t=timer;matrix U;module B=liftstd(M,U);
print("PRIMEFIELD_BASIS_DIMENSIONS");print(size(B));print(nrows(U));print(ncols(U));print(timer-t);
matrix Z=lift(B,T);matrix W=U*Z;matrix Ck=matrix(M*W-T);int ok=1;int ii;int jj;
for(ii=1;ii<=nrows(Ck);ii++){{for(jj=1;jj<=ncols(Ck);jj++){{if(Ck[ii,jj]!=0){{ok=0;}}}}}}
print("PRIMEFIELD_ALL_SOURCE_COEFFICIENTS");print(ok);
if(ok==1){{write("work/{tag}_weights.txt",string(nrows(W))+","+string(ncols(W)));write("work/{tag}_weights.txt",string(W));print("PRIMEFIELD_FULL_WEIGHTS_WRITTEN");}}
quit;
''';path=ROOT/f'work/{tag}.sing';path.write_text(source);return tag,path
