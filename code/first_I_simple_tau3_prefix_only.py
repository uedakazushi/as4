#!/usr/bin/env python3
"""New closed input tau3:completed828 prefix only,then small QQ residual.

No generic timed-out residual is resumed. Native120s/2GiB,degree100,
two-million-term gates unchanged. Residual rank/weights are separate work.
"""
import hashlib,itertools,json,os,resource,signal,struct,subprocess,time
from first_I_reflected_regular_points import ROOT
from first_I_simple_xy_one_source import source_data


def run():
    begin=time.monotonic();work=ROOT/'work/first_I_simple_tau3_prefix';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();sources,targets,spec=source_data(work);mons=[tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];path=work/'original.bin'
    with path.open('wb')as out:
        out.write(struct.pack('<IIII',0x4153344B,0,1665,3))
        for key,col in enumerate(sources+targets):
            cells={sum(int(e)<<(4*i)for i,e in enumerate(mons[j])):int(q(3))for j,q in col.items()if q(3)};out.write(struct.pack('<II',key,len(cells)))
            for row,c in sorted(cells.items()):data=str(c).encode();out.write(struct.pack('<QIII',row,1,0,len(data)));out.write(data)
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';binary=work/'native'
    subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/native_univariate_QQ_sparse.cpp'),lib,'-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(130)
    try:
        with(work/'native.out').open('w')as out:r=subprocess.run([str(binary),str(path),str(work/'prescribed828'),'120',str(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_pivots.txt')],env=env,stdout=out,stderr=subprocess.STDOUT,preexec_fn=limits,timeout=130)
        assert r.returncode==0;report=json.loads((work/'prescribed828_report.json').read_text());assert report['status']=='REPLAY_PREFIX_COMPLETE_NOT_NECESSITY'and report['exact_QQ_pivots']==828
        result={'status':'NEW_TAU3_ORIGINAL_COMPLETED828_PREFIX','native_report':report,'input_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'parent_fresh_source_sha256':spec['fresh_source_sha256']}
    except BaseException as error:result={'status':'NEW_TAU3_PREFIX_BOUNDED_STOP_NO_NECESSITY','error':repr(error)}
    result['seconds']=time.monotonic()-begin;(work/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',result['seconds'],flush=True);return result


if __name__=='__main__':run()
