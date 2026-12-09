#!/usr/bin/env python3
"""Study the 33-coefficient solve, without inferring characteristic-zero membership.

The exact fixed-frame quotient columns are specialized at one k modulo p.
The small polynomial-matrix solve is cross-checked on ALL62 quotient rows.
Input/output and CPU gates are separate from the earlier column budgets.
"""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_cyclotomic_closed_point_lift import pivots
from first_I_Pf_quotient_inputs import load_columns

def run(k,prime,variable='tau'):
    start=time.monotonic();fixed='k'if variable=='tau'else'tau';scratch=ROOT/f'work/first_I_Pf_quotient_univariate_{fixed}{k}_p{prime}';scratch.mkdir(parents=True,exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat unchanged completed probe'
    source_columns,source_hashes=load_columns()
    ctx=fmpq_mpoly_ctx.get(('k','tau'));Z=nmod_poly([],prime);ONE=nmod_poly([1],prime)
    def polynomial(text):
        p=fmpq_mpoly(text,ctx);d={}
        for(a,b),c in p.to_dict().items():
            if variable=='k':a,b=b,a
            d[int(b)]=(d.get(int(b),0)+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(k,int(a),prime))%prime
        return nmod_poly([d.get(i,0)for i in range(max(d,default=-1)+1)],prime)
    factors=[polynomial(q['polynomial'])for q in archive('research_inputs/first_I_A0_scalar_factors.json')['factors']];assert all(factors)
    def mulpowers(p,e):
        for f,a in zip(factors,e):
            if a:p=p*f**a
        return p
    columns=[];scales=[]
    for kind,index in [('old',i)for i in range(33)]+[('extra',i)for i in range(2)]:
        data=source_columns[f'{kind}_{index:02d}.json'];assert data['status']=='EXACT_FIXED_TRIANGULAR_SUBSPACE_REMAINDER_DISCOVERY_ONLY'
        minimum=[min(c['signed_fixed_factor_valuations'][i]for _,c in data['remainder'])for i in range(19)]
        col={tuple(m):mulpowers(polynomial(c['factor_free_rational_coefficient_core']),[a-b for a,b in zip(c['signed_fixed_factor_valuations'],minimum)])for m,c in data['remainder']}
        content=Z
        for p in col.values():content=content.gcd(p)
        assert content
        columns.append({m:p//content for m,p in col.items()});scales.append((mulpowers(ONE,[-min(e,0)for e in minimum]),mulpowers(content,[max(e,0)for e in minimum])))
    mons=sorted(set().union(*(set(c)for c in columns)));assert len(mons)==62
    point=None
    for tau in range(9,30):
        mat=nmod_mat([[c.get(m,Z)(tau)for c in columns]for m in mons],prime);a=nmod_mat([[mat[i,j]for j in range(33)]for i in range(62)],prime)
        if a.rank()==33:
            assert mat.rank()==33,'extra quotient columns increase generic finite-point rank';point=tau;rows=pivots(a.transpose());break
    assert point is not None and len(rows)==33
    terms=[]
    for i,r in enumerate(rows):
        for j,c in enumerate(columns):
            for a,v in enumerate(c.get(mons[r],Z).coeffs()):
                if v:terms.append(f'{i} {j} {a} {v}')
    assert max((c.get(m,Z).degree()for c in columns for m in mons),default=0)<=128
    (scratch/'input.txt').write_text(f'33 2 {prime} {len(terms)}\n'+'\n'.join(terms)+'\n')
    env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'solve'
    subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_Pf_univariate_quotient_solve.cpp'),lib,'-lgmp','-o',str(binary)],check=True,timeout=30,env=env)
    result=subprocess.run([str(binary),str(scratch)],capture_output=True,text=True,check=True,timeout=150,env=env);(scratch/'native.out').write_text(result.stdout+result.stderr);print(result.stdout,flush=True)
    solutions={}
    for line in(scratch/'solution.txt').read_text().splitlines():
        v=list(map(int,line.split()));i,j=v[:2];n=v[2];nn=nmod_poly(v[3:3+n],prime);dd=nmod_poly(v[4+n:],prime);assert len(v)==4+n+v[3+n] and dd
        a,b=scales[i];c,d=scales[33+j];nn=nn*a*d;dd=dd*b*c;g=nn.gcd(dd);nn//=g;dd//=g;solutions[i,j]=(nn,dd)
    # Return to each polynomial column's scale for a common-denominator check.
    checks=0;negative_controls=[]
    for j in range(2):
        D=ONE
        for i in range(33):
            n,d=solutions[i,j];a,b=scales[i];c,e=scales[33+j];d=d*a*e;D=(D*d)//D.gcd(d)
        nums=[]
        for i in range(33):
            n,d=solutions[i,j];a,b=scales[i];c,e=scales[33+j];nums.append(n*b*c*(D//(d*a*e)))
        for m in mons:
            assert sum((columns[i].get(m,Z)*nums[i]for i in range(33)),Z)==columns[33+j].get(m,Z)*D
            checks+=1
        outside=next(r for r in range(62)if r not in rows);m=mons[outside]
        assert sum((columns[i].get(m,Z)*nums[i]for i in range(33)),Z)!=(columns[33+j].get(m,Z)+ONE)*D
        negative_controls.append({'extra':j,'changed_unselected_row':outside,'rejected':True})
    spec=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json');oldD=polynomial(archive(spec['archive_sources'][5]['archive'])['common_denominator'])
    denominator_tests=[{'source':i,'extra':j,'denominator_divides_old_D':not bool(oldD%d)}for(i,j),(n,d)in sorted(solutions.items())]
    assert time.monotonic()-start<220,'finite220-second univariate discovery completion gate'
    rec={'status':'FINITE_FIELD_UNIVARIATE_ALL62_ROWS_ONLY_NOT_CHARACTERISTIC_ZERO_MEMBERSHIP','prime':prime,'specialized_parameter':fixed,'specialized_value':k,'remaining_parameter_minor_witness':point,'selected_rows':rows,'source_file_hashes':source_hashes,'all_row_cross_products':checks,
         'solutions':[{'source':i,'extra':j,'numerator':list(map(int,n.coeffs())),'denominator':list(map(int,d.coeffs())),'degrees':[n.degree(),d.degree()]}for(i,j),(n,d)in sorted(solutions.items())],
         'actual_unselected_row_changes':negative_controls,'old_D_denominator_tests':denominator_tests,
         'elapsed_seconds':time.monotonic()-start}
    (scratch/'report.json').write_text(json.dumps(rec,indent=2)+'\n');print('ALL62_ROWS_FINITE_FIELD_ONLY',checks,'maxdegrees',max(n.degree()for n,d in solutions.values()),max(d.degree()for n,d in solutions.values()),'seconds',time.monotonic()-start,flush=True)
    return rec

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--k',type=int,default=8,help='value of the specialized parameter');ap.add_argument('--prime',type=int,default=1000000009);ap.add_argument('--variable',choices=['k','tau'],default='tau');a=ap.parse_args();run(a.k,a.prime,a.variable)
