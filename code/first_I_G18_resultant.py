#!/usr/bin/env python3
"""Bounded exact next quartic-pole resultant/factorization; no AS claim."""
import argparse,json,math,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpz_poly,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point

def run(curve,pole_index=14):
    label={14:"G18",8:"G24",17:"PF15",18:"PF38"}[pole_index]
    start=time.monotonic();scratch=ROOT/f'work/first_I_{label}_F{curve}';scratch.mkdir(parents=True,exist_ok=True);ctx=fmpz_mpoly_ctx.get(('k','tau'));x=fmpz_poly([0,1])
    H=fmpz_mpoly(archive('research_inputs/first_I_A0_scalar_factors.json')['factors'][pole_index]['polynomial'],ctx);assert tuple(H.degrees())=={14:(18,12),8:(24,14),17:(15,7),18:(38,15)}[pole_index]
    text=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1];F=fmpz_mpoly(text,ctx);dk=int(F.degrees()[0]);F=ctx.from_dict({(dk-int(a),int(b)):c for(a,b),c in F.to_dict().items()})
    RR=F.resultant(H,'tau');assert all(not b for a,b in RR.to_dict());R=fmpz_poly([int(RR.to_dict().get((i,0),0))for i in range(int(RR.degrees()[0])+1)])
    partial={'status':f'EXACT_{label}_RESULTANT_ONLY_NOT_INTERSECTION_CLASSIFICATION','curve':curve,'F_reflected':str(F),'H':str(H),'resultant':list(map(int,R.coeffs()))}
    (scratch/'resultant.json').write_text(json.dumps(partial,indent=2)+'\n');print(label+'_EXACT_RESULTANT',curve,'degree',R.degree(),'seconds',time.monotonic()-start,flush=True)
    content,fs=R.factor();fs=list(fs);assert int(content)*math.prod((h**e for h,e in fs),start=fmpz_poly([1]))==R
    partial.update(status=f'EXACT_{label}_RESULTANT_AND_FULL_FACTORIZATION_NOT_AS',content=str(content),factors=[{'polynomial':list(map(int,h.coeffs())),'degree':h.degree(),'multiplicity':int(e)}for h,e in fs])
    (scratch/'resultant.json').write_text(json.dumps(partial,indent=2)+'\n');print(label+'_FACTOR_DEGREES',curve,[(h.degree(),int(e))for h,e in fs],'seconds',time.monotonic()-start,flush=True)
    m,n=int(F.degrees()[1]),int(H.degrees()[1]);N=m+n;assert N<=32
    # Rows encode multiples of F and H, columns ascending tau powers.
    polynomials=[]
    for P,count in [(F,n),(H,m)]:
        for shift in range(count):polynomials.append({(int(a),int(b)+shift):int(c)for(a,b),c in P.to_dict().items()})
    entries=[(i,b,a,c)for i,dd in enumerate(polynomials)for(a,b),c in dd.items()]
    records=[]
    for ix,(g,e)in enumerate(fs):
        if g in [x,x-1,x+1]or pole_index in [17,18]and g==x*x+x+1:continue
        leading=[]
        for P in [F,H]:
            dt=int(P.degrees()[1]);lead=sum((int(c)*x**int(a)for(a,b),c in P.to_dict().items()if int(b)==dt),fmpz_poly([]));leading.append(lead.gcd(g).degree()==0)
        assert all(leading),'leading-degenerate main factor requires separate treatment'
        found=None
        for prime in [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
            roots=sorted(-int(h[0])*pow(int(h[1]),-1,prime)%prime for h,power in nmod_poly(g.coeffs(),prime).factor()[1]if h.degree()==1)
            for k in roots:
                S=nmod_mat(N,N,prime)
                for i,b,a,c in entries:S[i,b]=(int(S[i,b])+c*pow(k,a,prime))%prime
                right,dim=S.nullspace();left,ldim=S.transpose().nullspace()
                if dim!=1 or ldim!=1 or not right[0,0]:continue
                tau=int(right[1,0])*pow(int(right[0,0]),-1,prime)%prime;col=next(i for i in range(N)if left[i,0]);found={'prime':prime,'k':k,'tau':tau,'adjugate_column':col};break
            if found:break
        assert found,'finite cofactor-witness budget exhausted'
        native=scratch/f'cofactor_{ix}';native.mkdir(exist_ok=True)
        (native/'input.txt').write_text(f'{N} {found["adjugate_column"]} {len(entries)}\n'+''.join(f'{i} {j} {a} {c}\n'for i,j,a,c in entries))
        records.append({'factor_index':ix,'field_degree':g.degree(),'witness':found,'native_directory':str(native.relative_to(ROOT))})
        print(label+'_COFACTOR_INPUT',curve,records[-1],flush=True)
    partial['cofactor_inputs']=records;(scratch/'resultant.json').write_text(json.dumps(partial,indent=2)+'\n')

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--curve',type=int,choices=[15,38],default=15);ap.add_argument('--pole',choices=['G18','G24','PF15','PF38'],default='G18');a=ap.parse_args();run(a.curve,{'G18':14,'G24':8,'PF15':17,'PF38':18}[a.pole])
