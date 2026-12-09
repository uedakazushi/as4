#!/usr/bin/env python3
"""Specialize the ORIGINAL828 monomial prefix to x=y=1 before elimination.

Different method from the stopped dense augmented graded rref. Both stages
have120 seconds,2GiB;native parameter-degree100/terms2000000 gates retained.
No restart of a timed-out prefix. Native generic arithmetic is discovery until
fresh independent source/positive identity replay is integrated.
"""
import argparse,hashlib,itertools,json,os,resource,signal,struct,subprocess,time
from pathlib import Path
from first_I_reflected_regular_points import ROOT
from first_I_simple_xy_one_source import source_data


def run(value=None):
    begin=time.monotonic();label='generic' if value is None else 'tau'+str(value)
    work=ROOT/('work/first_I_simple_xy_one_prefix_'+label);work.mkdir(exist_ok=True)
    assert not(work/'report.json').exists(),'completed/stopped prefix is immutable'
    def limit():
        resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(130)
    records=[]
    try:
        sources,targets,spec=source_data(work)
        mons=[tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)]
        path=work/'original.bin'
        with path.open('wb') as out:
            out.write(struct.pack('<IIII',0x4153344B,0,len(sources),len(targets)))
            for key,col in enumerate(sources+targets):
                cells={}
                for j,p in col.items():
                    co={e:int(c)for e,c in enumerate(p.coeffs())if c} if value is None else {0:int(p(value))}
                    co={e:c for e,c in co.items()if c}
                    if co:cells[sum(v<<(4*i)for i,v in enumerate(mons[j]))]=co
                out.write(struct.pack('<II',key,len(cells)))
                for row,co in sorted(cells.items()):
                    out.write(struct.pack('<QI',row,len(co)))
                    for e,c in sorted(co.items()):
                        assert 0<=e<256;data=str(c).encode();out.write(struct.pack('<II',e,len(data)));out.write(data)
        lib=Path('/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0');env=os.environ.copy();env['LD_LIBRARY_PATH']=str(lib.parent)+os.pathsep+env.get('LD_LIBRARY_PATH','')
        binary=work/'native'
        subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/native_univariate_QQ_sparse.cpp'),str(lib),'-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
        for stage,pivot in [('prescribed828',str(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_pivots.txt')),('residual','--discover')]:
            dest=work/stage
            with(work/(stage+'.out')).open('w') as out:
                result=subprocess.run([str(binary),str(path),str(dest),'120',pivot],env=env,stdout=out,stderr=subprocess.STDOUT,timeout=130,preexec_fn=limit)
            assert result.returncode==0,('native discovery failed',stage,result.returncode)
            report=json.loads(Path(str(dest)+'_report.json').read_text());records.append({'stage':stage,'native_report':report})
            if report['status']=='ALL_TARGETS_ZERO_EXACT_QQ_RATIONAL_FUNCTION_MEMBERSHIP':break
            if stage=='prescribed828':
                assert report['exact_QQ_pivots']==828 and report['status']=='REPLAY_PREFIX_COMPLETE_NOT_NECESSITY','stopped prefix must not be resumed'
                path=Path(str(dest)+'_state.bin')
        status='DISCOVERY_EXACT_ORIGINAL_ALL_THREE_PL_MEMBERSHIP' if records[-1]['native_report']['status']=='ALL_TARGETS_ZERO_EXACT_QQ_RATIONAL_FUNCTION_MEMBERSHIP' else 'BOUNDED_PREFIX_STOP_NO_ALL_THREE_L_PROOF'
        report={'status':status,'x':1,'y':1,'tau':value,'fresh_source_sha256':spec['fresh_source_sha256'],'input_sha256':hashlib.sha256((work/'original.bin').read_bytes()).hexdigest(),'stages':records,'seconds':time.monotonic()-begin,'limits':['Discovery only until fresh input/positive identity replay and mathematical integration.','Each stage120seconds/2GiB;no timed-out stage resumed;the original native degree100 and term2000000 caps retained.']}
    except BaseException as error:
        report={'status':'BOUNDED_PREFIX_STOP_NO_ALL_THREE_L_PROOF','tau':value,'error':repr(error),'stages':records,'seconds':time.monotonic()-begin}
    (work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],label,'seconds',report['seconds'],flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--tau',type=int);args=p.parse_args();run(args.tau)
