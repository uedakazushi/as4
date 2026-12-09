#!/usr/bin/env python3
"""Exact C4 self-cell reduction to z=k+1/k (native input degrees stay<=40)."""
import hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive


def run(folder=None):
    start=time.monotonic();work=folder or ROOT/'work/first_I_C4_self_reciprocal';work.mkdir(parents=True,exist_ok=True)
    def expired(a,b):raise TimeoutError('120-second reciprocal polynomial reduction')
    signal.signal(signal.SIGALRM,expired);signal.alarm(120)
    atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');hs=atlas['finite_residual_factored_polynomial'][27];H=fmpz_mpoly(hs,PC);R=PC.from_dict({(27-a,b):c for(a,b),c in H.to_dict().items()});k,t=PC.gens();plus,rem=divmod(H+R,k+1);assert not rem;minus,rem=divmod(H-R,k-1);assert not rem
    z=fmpz_poly([0,1]);cheb=[fmpz_poly([2]),z]
    for n in range(2,310):cheb.append(z*cheb[-1]-cheb[-2])
    def symmetric(P,D):
        coeff=[int(P[a])for a in range(2*D+1)];assert coeff==coeff[::-1]
        return fmpz_poly([coeff[D]])+sum((coeff[D+n]*cheb[n]for n in range(1,D+1)),fmpz_poly([]))
    def convert(P):
        out={}
        for b in range(18):
            p=fmpz_poly([int(P.to_dict().get((a,b),0))for a in range(27)]);q=symmetric(p,13)
            for a,c in enumerate(q.coeffs()):
                if c:out[a,b]=int(c)
        Q=PC.from_dict(out)
        # independent full polynomial reconstruction, not finite evaluation
        rebuilt=PC.constant(0)
        for(a,b),c in Q.to_dict().items():rebuilt+=int(c)*k**(13-a)*(k*k+1)**a*t**b
        assert rebuilt==P
        return Q
    A,B=convert(plus),convert(minus)
    elim=json.loads((ROOT/'work/first_I_E_pair_27_27/resultant.json').read_text());g=fmpz_poly(next(a['field_polynomial']for a in elim['factors']if a['degree']==618));gz=symmetric(g,309)
    rebuilt=fmpz_poly([]);x=fmpz_poly([0,1])
    for a,c in enumerate(gz.coeffs()):rebuilt+=int(c)*x**(309-a)*(x*x+1)**a
    assert rebuilt==g
    # The two degree17 equations have a32-column linear subresultant.
    lc=[PC.from_dict({(a,0):c for(a,b),c in P.to_dict().items()if b==17})for P in [A,B]]
    extra=lc[1]*A-lc[0]*B;content=fmpz_poly([])
    for b in range(17):content=content.gcd(fmpz_poly([int(extra.to_dict().get((a,b),0))for a in range(max(0,int(extra.degrees()[0])+1))]))
    assert content and content.gcd(gz).degree()==0;cp=PC.from_dict({(a,0):int(c)for a,c in enumerate(content.coeffs())if c});extra,rem=divmod(extra,cp);assert not rem
    entries=[]
    for P,offset in [(A,0),(B,15)]:
        for shift in range(15):entries.extend((offset+shift,b+shift,a,int(c))for(a,b),c in P.to_dict().items())
    entries.extend((30,b+15,a,int(c))for(a,b),c in extra.to_dict().items());assert all(i<31 and j<32 and a<=40 and abs(c).bit_length()<=512 for i,j,a,c in entries)
    input_text=f'32 31 {len(entries)}\n'+''.join(f'{i} {j} {a} {c}\n'for i,j,a,c in entries)
    if(work/'input.txt').exists():assert(work/'input.txt').read_text()==input_text,'changed reciprocal input'
    else:(work/'input.txt').write_text(input_text)
    result={'status':'EXACT_RECIPROCAL_Z309_NATIVE32_INPUT', 'original_H':str(H),'exact_reciprocal_H':str(R),'z_equations':[str(A),str(B)],'z_field_polynomial':list(map(int,gz.coeffs())), 'original_field_polynomial':list(map(int,g.coeffs())), 'reciprocal_degree_reduction':[618,309],'all_original_polynomial_reconstructions_exact':True,'extra_row_content':list(map(int,content.coeffs())),'extra_row_z_degree':int(extra.degrees()[0]),'native_input_sha256':hashlib.sha256((work/'input.txt').read_bytes()).hexdigest(),'limits':['No tau reconstruction or AS exclusion yet.']}
    report_text=json.dumps(result,indent=2)+'\n'
    if(work/'report.json').exists():assert(work/'report.json').read_text()==report_text,'changed reciprocal reduction'
    else:(work/'report.json').write_text(report_text)
    signal.alarm(0);print(result['status'],'z_equation_degrees',A.degrees(),B.degrees(),'extra_degree',extra.degrees(),'seconds',time.monotonic()-start,flush=True);return result
if __name__=='__main__':run()
