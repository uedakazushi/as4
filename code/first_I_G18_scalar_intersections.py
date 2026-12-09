#!/usr/bin/env python3
"""All G18 intersections from exact Sylvester cofactors and original equations.

Polynomial matrices have size<=32, k-degree<=40 and512-bit inputs; native
cofactor calls have600s internal/630s outer bounds. No large NF solve occurs.
"""
import argparse,hashlib,json,math,os,subprocess,time
from pathlib import Path
from flint import fmpz_poly,fmpz_mpoly_ctx,fmpz_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_unit_lift_probe import generate
from first_I_G18_resultant import run as resultant

def compute(scratch,pole="G18"):
    pole_index={"G18":14,"G24":8}[pole]
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True);env=os.environ.copy();inc=env.get('AS4_FLINT_INCLUDE','/tmp/as4-singular/usr/include');lib=env.get('AS4_FLINT_LIBRARY','/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0');env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','')
    binary=scratch/'cofactor';subprocess.run(['g++','-O2','-std=c++17','-I'+inc,str(ROOT/'code/first_I_sylvester_cofactors.cpp'),lib,'-lgmp','-o',str(binary)],check=True,timeout=30,env=env)
    ctx=fmpz_mpoly_ctx.get(('k','tau'));x=fmpz_poly([0,1]);Z=fmpz_poly([]);units=generate(scratch/'units')['S21_factors'];records=[]
    for curve in [15,38]:
        resultant(curve,pole_index);base=ROOT/f'work/first_I_{pole}_F{curve}';r=json.loads((base/'resultant.json').read_text());assert len(r['cofactor_inputs'])==1;rec=r['cofactor_inputs'][0];g=fmpz_poly(r['factors'][rec['factor_index']]['polynomial']);assert g.degree()=={'G18':{15:180,38:452},'G24':{15:227,38:563}}[pole][curve]
        native=ROOT/rec['native_directory'];proc=subprocess.run([str(binary),str(native)],check=True,capture_output=True,text=True,timeout=630,env=env);(native/'replay.out').write_text(proc.stdout+proc.stderr)
        status=json.loads((native/'cofactor_status.json').read_text());assert status['status']=='EXACT_INTEGER_SYLVESTER_TWO_COFACTORS';co=[]
        for line in (native/'cofactors.txt').read_text().splitlines():
            vals=list(map(int,line.split()));assert vals[0]==len(vals)-1;co.append(fmpz_poly(vals[1:]))
        assert len(co)==2;rawB,rawA=co;assert rawB.gcd(g).degree()==0,'adjugate cofactor vanishes on main field'
        common=rawA.gcd(rawB);assert common.gcd(g).degree()==0;A,B=rawA//common,rawB//common;assert B.gcd(g).degree()==0
        at=rec['witness'];prime,k,t=at['prime'],at['k'],at['tau'];p=Point(k,t,prime);op=Point(pow(k,-1,prime),t,prime)
        assert int(g(k))%prime==0 and int(B(k))%prime and (int(A(k))-t*int(B(k)))%prime==0
        # Independent scalar determinant check for BOTH integer cofactors.
        lines=(native/'input.txt').read_text().splitlines();n,c,nnz=map(int,lines[0].split());assert n==status['matrix_size']and c==status['adjugate_column']and nnz==len(lines)-1;S=nmod_mat(n,n,prime)
        for line in lines[1:]:
            i,j,a,v=map(int,line.split());S[i,j]=(int(S[i,j])+v*pow(k,a,prime))%prime
        assert S.rank()==n-1
        for basis,q in enumerate(co):
            det=int(nmod_mat([[S[i,j]for j in range(n)if j!=basis]for i in range(n)if i!=c],prime).det());assert int(q(k))%prime==((-1)**(c+basis)*det)%prime
        direct=[]
        for label in ['F_reflected','H']:
            f=fmpz_mpoly(r[label],ctx);D=int(f.degrees()[1]);aa=[A**j for j in range(D+1)];bb=[B**j for j in range(D+1)]
            # Share the D+1 products; do not repeat them per k monomial.
            ab=[aa[j]*bb[D-j]for j in range(D+1)];coeffs=[Z for j in range(D+1)]
            for(i,j),v in f.to_dict().items():coeffs[int(j)]+=int(v)*x**int(i)
            cleared=sum((coeffs[j]*ab[j]for j in range(D+1)),Z)
            assert cleared.degree()<=16000 and max((abs(int(v)).bit_length()for v in cleared.coeffs()),default=0)<=20000,'finite cleared-equation gates'
            quot,rem=divmod(cleared,g);assert not rem and quot*g==cleared;direct.append({'equation':label,'cleared_degree':cleared.degree(),'all_integer_coefficients_checked':True})
        for u in units:p.nonzero(u,'reflected_S21');op.nonzero(u,'original_S21')
        changed=(int(A(k))+1)*pow(int(B(k)),-1,prime)%prime
        assert any(sum(int(v)*pow(k,int(i),prime)*pow(changed,int(j),prime)for(i,j),v in fmpz_mpoly(r[label],ctx).to_dict().items())%prime for label in ['F_reflected','H']),'changed tau numerator not rejected'
        records.append({'original_curve':curve,'raw_resultant':r['resultant'],'integer_content':r['content'],'factors':r['factors'],
                        'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),
                        'cofactor_input_sha256':hashlib.sha256((native/'input.txt').read_bytes()).hexdigest(),
                        'both_raw_cofactors_sha256':hashlib.sha256((native/'cofactors.txt').read_bytes()).hexdigest(),
                        'sylvester_size':n,'adjugate_column':c,'raw_cofactor_unit':True,'primitive_denominator_unit':True,
                        'both_cofactors_independent_modular_determinants_checked':True,'direct_original_equations':direct,
                        'all_embeddings_original_and_reflected_S21':True,'changed_tau_numerator_negative':'REJECTED',
                        'witness':{'prime':prime,'reflected_point':[k,t],'original_point':[op.k,t]}})
        print('PASS_'+pole+'_ALL_INTERSECTIONS',curve,'field_degree',g.degree(),'seconds',time.monotonic()-start,flush=True)
    pins=['research_inputs/first_I_A0_scalar_factors.json','certificates/first_I_A0_source_diagnostic.json']
    return {'status':f'ALL{632 if pole=="G18" else 790}_{pole}_CLOSED_COEFFICIENT_PAIRS_ENUMERATED_NOT_AS_CLASSIFIED','pole':r['H'],'records':records,
            'pinned_inputs':{q:hashlib.sha256((ROOT/q).read_bytes()).hexdigest()for q in pins},
            'proof_step':'A nonzero adjugate entry gives Sylvester nullity1 in each irreducible field. Every common root has kernel vector(1,tau,...), hence tau=C1/C0 uniquely. Direct original cleared substitutions prove existence, with no leading-degenerate main factor discarded.',
            'limits':['This enumeration alone does not prove A0 necessity or AS exclusion.','No field-degree gate of the unrelated NF Dixon driver is raised.']}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();scratch=ROOT/'work/first_I_G18_intersection_verify';result=compute(scratch);path=ROOT/'research_inputs/first_I_G18_scalar_pole_intersections.json'
    if args.generate:assert not path.exists(),'do not overwrite fixed input';path.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==archive(str(path.relative_to(ROOT))),'G18 cofactor/original-equation replay mismatch'
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],flush=True)
