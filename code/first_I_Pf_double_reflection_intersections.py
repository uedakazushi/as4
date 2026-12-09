#!/usr/bin/env python3
"""Exact finite remaining Pf-denominator double-reflection intersections.

Enumerates; it does NOT infer AS exclusion for the new1364 pairs.
"""
import argparse,hashlib,json,math,os,subprocess,time
from pathlib import Path
from flint import fmpz_poly,fmpz_mpoly_ctx,fmpz_mpoly,fmpq,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_unit_lift_probe import generate
from first_I_G18_resultant import run as resultant

def compute(scratch):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True);env=os.environ.copy();inc=env.get('AS4_FLINT_INCLUDE','/tmp/as4-singular/usr/include');lib=env.get('AS4_FLINT_LIBRARY','/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0');env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'cofactor';subprocess.run(['g++','-O2','-std=c++17','-I'+inc,str(ROOT/'code/first_I_sylvester_cofactors.cpp'),lib,'-lgmp','-o',str(binary)],check=True,timeout=30,env=env)
    ctx=fmpz_mpoly_ctx.get(('k','tau'));x=fmpz_poly([0,1]);Z=fmpz_poly([]);units=generate(scratch/'units')['S21_factors'];groups=[];records=[];cache={}
    def original_equation(f,A,B,g):
        D=int(f.degrees()[1]);aa=[A**j for j in range(D+1)];bb=[B**j for j in range(D+1)];ab=[aa[j]*bb[D-j]for j in range(D+1)];cc=[Z for j in range(D+1)]
        for(i,j),c in f.to_dict().items():cc[int(j)]+=int(c)*x**int(i)
        cleared=sum((cc[j]*ab[j]for j in range(D+1)),Z);assert cleared.degree()<=20000 and max((abs(int(c)).bit_length()for c in cleared.coeffs()),default=0)<=30000,'finite Pf intersection equation gate';q,r=divmod(cleared,g);assert not r and q*g==cleared
        return cleared.degree()
    for curve,pole in [(15,'PF15'),(15,'PF38'),(38,'PF38')]:
        resultant(curve,{'PF15':17,'PF38':18}[pole]);base=ROOT/f'work/first_I_{pole}_F{curve}';r=json.loads((base/'resultant.json').read_text());groups.append({'source_curve':curve,'direct_Pf_curve':int(pole[2:]),'resultant':r['resultant'],'integer_content':r['content'],'factors':r['factors']})
        for rec in r['cofactor_inputs']:
            factor=r['factors'][rec['factor_index']];g=fmpz_poly(factor['polynomial']);native=ROOT/rec['native_directory'];ih=hashlib.sha256((native/'input.txt').read_bytes()).hexdigest()
            if ih not in cache:
                run=subprocess.run([str(binary),str(native)],capture_output=True,text=True,check=True,timeout=630,env=env);(native/'replay.out').write_text(run.stdout+run.stderr);co=[]
                for line in (native/'cofactors.txt').read_text().splitlines():
                    values=list(map(int,line.split()));assert values[0]==len(values)-1;co.append(fmpz_poly(values[1:]))
                assert len(co)==2;cache[ih]=co
            rawB,rawA=cache[ih];assert rawB.gcd(g).degree()==0;common=rawA.gcd(rawB);assert common.gcd(g).degree()==0;A,B=rawA//common,rawB//common;assert B.gcd(g).degree()==0
            at=rec['witness'];prime,k,tau=at['prime'],at['k'],at['tau'];p=Point(k,tau,prime);op=Point(pow(k,-1,prime),tau,prime);assert int(g(k))%prime==0 and int(B(k))%prime and (int(A(k))-tau*int(B(k)))%prime==0
            lines=(native/'input.txt').read_text().splitlines();n,col,nnz=map(int,lines[0].split());assert nnz==len(lines)-1;S=nmod_mat(n,n,prime)
            for line in lines[1:]:i,j,a,c=map(int,line.split());S[i,j]=(int(S[i,j])+c*pow(k,a,prime))%prime
            assert S.rank()==n-1
            for basis,q in enumerate([rawB,rawA]):
                d=int(nmod_mat([[S[i,j]for j in range(n)if j!=basis]for i in range(n)if i!=col],prime).det());assert int(q(k))%prime==((-1)**(col+basis)*d)%prime
            direct=[original_equation(fmpz_mpoly(r[label],ctx),A,B,g)for label in ['F_reflected','H']]
            for u in units:p.nonzero(u,'reflected_S21');op.nonzero(u,'original_S21')
            entry={'source_curve':curve,'direct_Pf_curve':int(pole[2:]),'field_polynomial':list(map(int,g.coeffs())),'field_degree':g.degree(),
                   'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),
                   'sylvester_size':n,'cofactor_input_sha256':ih,'raw_cofactor_unit':True,'both_cofactor_modular_determinants':True,
                   'direct_original_cleared_degrees':direct,'all_embeddings_both_S21':True,'witness':{'prime':prime,'reflected_point':[k,tau],'original_point':[op.k,tau]},
                   'AS_status':'OPEN'}
            if g.degree()==1:
                kk=-fmpq(g[0])/g[1];tt=A(kk)/B(kk);assert(kk,tt)in[(fmpq(-1,3),fmpq(4,3)),(fmpq(-3),fmpq(4,3))];entry.update(rational_point=[str(kk),str(tt)],AS_status='PREVIOUSLY_EXCLUDED_L2_AND_REFLECTION')
            records.append(entry);print('EXACT_PF_DOUBLE_POLE_GRAPH',curve,pole,g.degree(),'seconds',time.monotonic()-start,flush=True)
    assert sorted(r['field_degree']for r in records)==[1,1,28,62,298,678]
    cross=next(r for r in records if r['field_degree']==298);g=fmpz_poly(cross['field_polynomial']);raw=fmpz_poly(list(reversed(g.coeffs())));content=math.gcd(*(abs(int(c))for c in raw.coeffs()));rg=raw//content
    if rg.leading_coefficient()<0:rg=-rg
    assert g.gcd(rg).degree()==0,'cross pair and its reflection not disjoint'
    A=fmpz_poly(cross['tau_numerator']);B=fmpz_poly(cross['tau_denominator']);D=max(A.degree(),B.degree());ra=sum((int(c)*x**(D-i)for i,c in enumerate(A.coeffs())),Z);rb=sum((int(c)*x**(D-i)for i,c in enumerate(B.coeffs())),Z);assert rb.gcd(rg).degree()==0
    for source,direct in [(38,15)]:
        F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(source)+1],ctx);dk=int(F.degrees()[0]);F=ctx.from_dict({(dk-int(a),int(b)):c for(a,b),c in F.to_dict().items()});H=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1],ctx)
        direct_degrees=[original_equation(f,ra,rb,rg)for f in [F,H]]
    records.append({'source_curve':38,'direct_Pf_curve':15,'field_polynomial':list(map(int,rg.coeffs())),'field_degree':298,'tau_numerator':list(map(int,ra.coeffs())),'tau_denominator':list(map(int,rb.coeffs())),
                    'obtained_by_exact_k_reciprocal_of_cross_graph':True,'reciprocal_main_factor_gcd_degree0':True,'direct_original_cleared_degrees':direct_degrees,'AS_status':'OPEN'})
    assert sum(r['field_degree']for r in records)==1366 and sum(r['field_degree']for r in records if r['AS_status']=='OPEN')==1364
    pins=['research_inputs/first_I_A0_scalar_factors.json','certificates/first_I_A0_source_diagnostic.json','research/proofs/FIRST_I_L2_SCALAR_POLE_CLOSED_POINTS.tex']
    return {'status':'ALL1366_PF_DOUBLE_REFLECTION_COEFFICIENT_PAIRS_ENUMERATED_1364_AS_OPEN','resultant_groups':groups,'records':records,
            'known_rational_AS_exclusions':2,'remaining_AS_open_pairs':1364,
            'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
            'limits':['AS exclusion is NOT proved for the new1364 pairs.','Other rank/pencil residuals and full AS4 coverage remain open.','Cross graph and reciprocal are disjoint by the exact reciprocal-factor gcd.']}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();scratch=ROOT/'work/first_I_Pf_double_reflection_verify';result=compute(scratch);path=ROOT/'research_inputs/first_I_Pf_double_reflection_intersections.json'
    if a.generate:assert not path.exists(),'do not overwrite fixed input';path.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==archive(str(path.relative_to(ROOT))),'Pf double-reflection intersection replay mismatch'
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],flush=True)
