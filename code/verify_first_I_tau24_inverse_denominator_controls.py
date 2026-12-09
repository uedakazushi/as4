#!/usr/bin/env python3
"""Explicit polynomial controls for the tau24 positive-basis inverse maps.

Rebuild actual primitive source pivot matrices,then verify C*A=D*I on
every integer polynomial coefficient. Compact recipes regenerate native
outputs if absent;all identities are freshly checked even with a cache.
"""
import argparse,hashlib,json,os,signal,subprocess,time,itertools
from pathlib import Path
from flint import fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_tau24_A0_probe import source_data,ep,up,Z,ONE
from exact_parameter_fraction import RF
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_tau24_inverse_denominator_controls.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second exact inverse-control stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    scratch=ROOT/'work/first_I_tau24_inverse_denominator_controls_verify';scratch.mkdir(exist_ok=True)
    inp=archive('research_inputs/first_I_tau24_graded_positive_discovery.json.gz')
    sources,target,spec=source_data(scratch);priority=[7,1,5,8,6,2,4,0,3]
    key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))
    mons4=[tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),4)]
    def dec(q):return {tuple(m):RF.decode(c)for m,c in q}
    def clear(q):
        D=ONE
        for c in q.values():d=up(c.den);D=D//D.gcd(d)*d
        a={m:up(c.num)*(D//up(c.den))for m,c in q.items()};g=Z
        for c in a.values():g=g.gcd(c)
        assert g;return {m:c//g for m,c in a.items()},D,g
    q2=[]
    for i in range(15):
        row={}
        for j,c in sources[45*i].items():m=list(mons4[j]);m[0]-=2;row[tuple(m)]=RF(ep(c))
        q2.append(row)
    families=[q2]+[[dec(r['exact_residual'])for r in s['chosen_pairs']]for s in inp['positive_S_stages']]
    monomials=[sorted({tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),2)},key=key,reverse=True)]
    monomials += [[tuple(m)for m in s['normal_monomials']]for s in inp['positive_S_stages']]
    records=[];controls=[];denominators=[];identity_count=0
    env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0'
    env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','')
    for stage,raw,mons in zip(inp['basis_stages'],families,monomials):
        label=stage['label'];basis=[dec(q)for q in stage['basis']];n=len(basis);heads=[max(q,key=key)for q in basis]
        where={m:i for i,m in enumerate(mons)};piv=[where[h]for h in heads];A=[];clears=[]
        D=fmpz_poly(stage['native_denominator']);assert D;denominators.append(D)
        controls.append({'label':label+'_native_denominator','polynomial':list(map(int,D.coeffs()))})
        for i,q in enumerate(raw):
            row,Di,gi=clear(q);A.append([row.get(m,Z)for m in mons]);clears.append((Di,gi))
            assert stage['row_clears'][i]=={'denominator':list(map(int,Di.coeffs())),'content':list(map(int,gi.coeffs()))}
            controls += [{'label':label+'_source_denominator_'+str(i),'polynomial':list(map(int,Di.coeffs()))},
                         {'label':label+'_source_content_'+str(i),'polynomial':list(map(int,gi.coeffs()))}]
        for q in basis:
            for c in q.values():assert not D%up(c.den),'actual basis denominator outside declared nativeD'
        folder=scratch/label;folder.mkdir(exist_ok=True);path=folder/'input.txt';dest=folder/'output.txt'
        def line(q):return str(len(q.coeffs()))+'  '+' '.join(map(str,q.coeffs()))+'\n'
        path.write_text(f'{n} {len(mons)+n}\n'+''.join(line(q)for i,row in enumerate(A)for q in row+[ONE if i==j else Z for j in range(n)]))
        assert hashlib.sha256(path.read_bytes()).hexdigest()==stage['input_sha256']
        original=ROOT/'work/first_I_tau24_graded_linear'/label/'output.txt'
        if original.exists()and hashlib.sha256(original.read_bytes()).hexdigest()==stage['output_sha256']:native=original
        elif dest.exists()and hashlib.sha256(dest.read_bytes()).hexdigest()==stage['output_sha256']:native=dest
        else:
            exe=folder/'rref';subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',
                str(ROOT/'code/first_I_bounded_univariate_rref.cpp'),lib,'-lgmp','-o',str(exe)],env=env,check=True,timeout=30)
            subprocess.run([str(exe),str(path),str(dest)],env=env,check=True,timeout=min(120,600-(time.monotonic()-start)))
            assert hashlib.sha256(dest.read_bytes()).hexdigest()==stage['output_sha256'];native=dest
        def read(s):a=list(map(int,s.split()));assert a[0]==len(a)-1;return fmpz_poly(a[1:])
        C=[]
        with native.open()as f:
            nr,nc,rank=map(int,f.readline().split());assert(nr,nc,rank)==(n,len(mons)+n,n)
            assert read(f.readline())==D
            for i in range(n):
                row=[]
                for j in range(nc):
                    text=f.readline()
                    if j>=len(mons):row.append(read(text))
                C.append(row)
            assert not f.read()
        pivot=[[row[j]for j in piv]for row in A]
        for i in range(n):
            for j in range(n):
                assert sum((C[i][h]*pivot[h][j]for h in range(n)),Z)==(D if i==j else Z),('actual integer inverse identity',label,i,j)
                identity_count+=1
        records.append({'stage':label,'dimension':n,'source_pivot_columns':piv,
                        'native_denominator':list(map(int,D.coeffs())),
                        'all_integer_inverse_entries_exact':n*n,
                        'native_input_sha256':stage['input_sha256'],'native_output_sha256':stage['output_sha256']})
        print('PASS_TAU24_EXACT_INVERSE_CONTROL',label,n,'Ddegree',D.degree(),'seconds',time.monotonic()-start,flush=True)
    allowed=ONE
    for d in denominators:allowed*=d
    def supported(d):
        while d.degree()>0:
            g=d.gcd(allowed)
            if g.degree()<=0:return False
            d//=g
        return bool(d)
    trace_count=0
    for stage in inp['positive_S_stages']:
        for row in stage['chosen_pairs']:
            for j,shift,c in row['reduction_trace']:assert supported(up(RF.decode(c).den));trace_count+=1
    for row in inp['all_original_reduction_traces']['Pf']:
        for j,shift,c in row['trace']:assert supported(up(RF.decode(c).den));trace_count+=1
    for j,shift,c in inp['all_original_reduction_traces']['target_trace']:assert supported(up(RF.decode(c).den));trace_count+=1
    for i,c in enumerate(inp['residual_membership']['actual_original_residual_weights']):controls.append({'label':'actual_Pf_weight_'+str(i),'polynomial':list(map(int,up(RF.decode(c).den).coeffs()))})
    pins=['research_inputs/first_I_tau24_graded_positive_discovery.json.gz',
          'certificates/first_I_tau24_graded_generic_exclusion.json.gz','code/first_I_bounded_univariate_rref.cpp']
    report={'status':'EXPLICIT_TAU24_INVERSE_AND_POSITIVE_IDENTITY_DENOMINATOR_SUPPORT_CONTROLS',
            'records':records,'all_inverse_integer_polynomial_identities':identity_count,
            'all_actual_trace_denominators_supported':trace_count,'polynomial_controls':controls,
            'fresh_original_source_sha256':spec['fresh_source_sha256'],
            'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
            'proof_logic':[
              'The actual primitive source pivot matrices are rebuilt from the fresh original quadrics and the already proved positive S residuals,with every whole-row scalar checked.',
              'Every entry of C*A_pivot=D*I is checked as an exact integer polynomial identity. Combined with the exact reverse-span identities,this gives explicit original-source expressions for each RREF family with denominators supported on nativeD and source contents.',
              'Every actual S/Pf/target reduction coefficient denominator is checked to have support in these three native denominators. Final residual weights add only their explicitly listed physical denominators.',
              'Outside the zero sets of the listed polynomial controls,the composed originalPA0 identity specializes at every closed k. These are sufficient controls,not a claim that every listed zero is a genuine obstruction.'],
            'limits':['PostA0 kernel/source/coverage scalars must be included separately for closedAS exclusion.','Closed control fields and other charts/fullAS4 remain open.']}
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'tau24 inverse control replay mismatch'
