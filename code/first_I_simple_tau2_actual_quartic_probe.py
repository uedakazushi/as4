#!/usr/bin/env python3
"""Bounded actual quartic relation ranks over the four exact fields.

New linear module calculation,not a repeat of stopped commutative membership.
30s/field,degree<=8,2GiB/64MiB. Native ranks remain discovery until replay.
"""
import itertools,json,os,resource,signal,subprocess,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def run():
    begin=time.monotonic();work=ROOT/'work/first_I_simple_tau2_actual_quartic';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    parent=json.loads((ROOT/'work/first_I_simple_tau2_actual_cubic/report.json').read_text());records=[];env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));resource.setrlimit(resource.RLIMIT_FSIZE,(64*1024**2,64*1024**2));signal.alarm(30)
    for number,field in enumerate(parent['records']):
        folder=work/('field'+str(number));folder.mkdir(exist_ok=True);g=fmpq_poly([fmpq(c)for c in field['field_polynomial']]);d=g.degree();words=list(itertools.product(range(4),repeat=4));where={w:i for i,w in enumerate(words)};columns=[]
        for relation in field['relations']:
            for position in range(3):
                for tail in itertools.product(range(4),repeat=2):
                    col=['0']*256
                    for k,c in enumerate(relation):
                        if c=='0':continue
                        word=tail[:position]+(k//4,k%4)+tail[position:];col[where[word]]=c.replace('x','theta')
                    columns.append(col)
        assert len(columns)==288
        script='ring R=(0,theta),(dummy),dp;minpoly='+str(g).replace('x','theta')+';short=0;module U='+','.join('['+','.join(col)+']'for col in columns)+';module G=std(U);print("RANK="+string(size(G)));\n'
        script+='module E='+','.join('gen('+str(j)+')'for j in range(1,257))+';module NF=reduce(E,G);int i;int j;int count=0;print("NF_START");for(j=1;j<=256;j++){for(i=1;i<=256;i++){if(NF[j][i]!=0){count=count+1;if(count>100000){print("TERM_CAP");quit;}print(string(i-1)+","+string(j-1)+"="+string(NF[j][i]));}}}print("NF_END");quit;\n'
        path=folder/'input.sing';path.write_text(script);out=folder/'native.out'
        try:
            with out.open('w')as fp:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],env=env,stdout=fp,stderr=subprocess.STDOUT,preexec_fn=limits,timeout=35)
            lines=out.read_text().splitlines();ranks=[int(q.split('=')[1])for q in lines if q.startswith('RANK=')];record={'field':number,'degree':d,'native_returncode':r.returncode,'status':'BOUNDED_ACTUAL_QUARTIC_NATIVE_DISCOVERY'}
            if ranks:record.update(native_relation_rank=ranks[0],native_A4_dimension=256-ranks[0])
            if'NF_END'in lines:record['full_normal_projection']={q.split('=',1)[0]:q.split('=',1)[1]for q in lines[lines.index('NF_START')+1:lines.index('NF_END')]}
        except BaseException as error:record={'field':number,'degree':d,'status':'BOUNDED_ACTUAL_QUARTIC_STOP','error':repr(error)}
        records.append(record);(folder/'report.json').write_text(json.dumps(record,indent=2)+'\n');print('ACTUAL_QUARTIC_FIELD',number,d,record.get('native_A4_dimension'),record['status'],'seconds',time.monotonic()-begin,flush=True)
    report={'status':'ACTUAL_QUARTIC_NATIVE_DISCOVERY_NOT_AS_SUFFICIENCY','records':records,'seconds':time.monotonic()-begin,'limits':['All native projection matrices require independent exact original-coefficient replay.','Dimension35 atdegree4 is not AS sufficiency.']};(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
