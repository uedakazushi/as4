#!/usr/bin/env python3
"""Generic lower-degree marker nilpotence,with independent full identities.

Each root: at most180seconds Singular; whole stage600seconds. Arbitrary
denominators are recorded,never declared all-closed units from generic lift.
"""
import argparse,json,math,os,signal,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_cyclotomic_closed_point_lift import pivots

PC=fmpq_mpoly_ctx.get(('k','tau'));Z=PC.constant(0);O=PC.constant(1)
def groups(poly,n):
    out={}
    for e,c in poly.to_dict().items():out.setdefault(e[:n],{})[e[n:]]=c
    return {m:PC.from_dict(d)for m,d in out.items()}
def primitive(poly,n):
    q=groups(poly,n);g=Z
    for c in q.values():g=g.gcd(c)
    if not g:return {},g
    return {m:c//g for m,c in q.items()},g
def embed(p,n,wc):return wc.from_dict({(0,)*n+e:c for e,c in p.to_dict().items()})
def run(resume=False):
    start=time.monotonic();scratch=ROOT/'work/first_I_three_root_marker_powers';scratch.mkdir(parents=True,exist_ok=True);spent=0;records=[]
    if resume:
        previous=json.loads((scratch/'report.json').read_text());assert previous['status']=='BOUNDED_MARKER_POWER_STOP'and previous['error']==''
        assert [(r['root_index'],r['status'])for r in previous['records']]==[(0,'EXACT_GENERIC_MARKER_POWER_ALL_ROWS'),(1,'EXACT_GENERIC_MARKER_POWER_ALL_ROWS')]
        spent=previous['seconds'];records=previous['records'];assert spent<600
        (scratch/'report.json').rename(scratch/'report_before_zero_quadric_fix.json')
    else:assert not(scratch/'report.json').exists(),'do not repeat completed/stopped marker power'
    def expired(a,b):raise TimeoutError('600-second marker-power discovery')
    signal.signal(signal.SIGALRM,expired);signal.alarm(math.ceil(600-spent));geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');literal=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz');ad=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i)for i in range(6))+('k','tau'));pt=Point(4,3)
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    try:
        for ri,rec in enumerate(literal['records']):
            if any(r['root_index']==ri for r in records):continue
            n=rec['kernel_dimension'];degree=2 if ri==1 else 3;names=tuple('v'+str(i)for i in range(n));wc=fmpq_mpoly_ctx.get(names+('k','tau'));im=[fmpq_mpoly(s,wc)for s in rec['kernel_images']];M,gM=primitive(im[1],n);marker=sum((embed(c,n,wc)*wc.from_dict({m+(0,0):1})for m,c in M.items()),wc.constant(0));Q=[];contents=[]
            for text in geom['adapted_quadrics']:
                raw=fmpq_mpoly(text,ad).compose(*(im+list(wc.gens()[-2:])));q,g=primitive(raw,n);Q.append(q);contents.append(g)
            mons=sorted(set(m for q in Q for m in q));A=nmod_mat([[pt.scalar(str(q.get(m,Z)))for q in Q]for m in mons],pt.p);cols=pivots(A);assert len(cols)==[4,5,5][ri];selected=[Q[j]for j in cols]
            def encode(q):return '+'.join('('+str(c)+')*'+'*'.join(names[i]+('^'+str(e)if e!=1 else '')for i,e in enumerate(m)if e)for m,c in q.items())or'0'
            folder=scratch/f'root{ri}';folder.mkdir();out=folder/'weights.txt';maps=[]
            count=n if degree==3 else 1
            for h in range(count):maps.append('map phi'+str(h)+'=R,'+','.join(str(int(j==h and degree==3))for j in range(n))+';')
            script='ring R=(0,k,tau),('+','.join(names)+'),dp;short=0;ideal I='+','.join('('+encode(q)+')'for q in selected)+';poly target=('+encode(M)+')^'+str(degree)+';matrix T;ideal G=liftstd(I,T);if(reduce(target,G)!=0){print("NO_MARKER_POWER_MEMBERSHIP");quit;}matrix U=lift(G,ideal(target));matrix W=T*U;matrix AA[1][size(I)]=I;matrix err=AA*W-matrix(ideal(target));if(size(ideal(err))!=0){print("FAILED_LIFT_IDENTITY");quit;}int i;for(i=1;i<=nrows(W);i++){if(deg(W[i,1])>'+str(degree-2)+'){print("NONHOMOGENEOUS_WEIGHT");quit;}}\n'+'\n'.join(maps)+'\nlink out=":w '+str(out)+'";write(out,string(nrows(W)));write(out,"'+str(count)+'");poly cc,ww;number nn;\n'
            for j in range(len(cols)):
                for h in range(count):script+='ww=W['+str(j+1)+',1];cc=phi'+str(h)+'(ww);nn=leadcoef(cc);write(out,string(numerator(nn)));write(out,string(denominator(nn)));\n'
            script+='close(out);print("EXACT_GENERIC_MARKER_POWER_PROPOSED");quit;';path=folder/'input.sing';path.write_text(script);print('GENERIC_MARKER_POWER_BEGIN',ri,'degree',degree,'source',cols,'seconds',time.monotonic()-start,flush=True)
            try:p=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],env=env,capture_output=True,text=True,timeout=min(180,600-spent-(time.monotonic()-start)));(folder/'output.txt').write_text(p.stdout+p.stderr)
            except subprocess.TimeoutExpired:records.append({'root_index':ri,'status':'180_SECOND_FUNCTION_FIELD_LIFT_TIMEOUT'});continue
            if p.returncode or 'error occurred' in p.stdout or not out.exists():records.append({'root_index':ri,'status':'NO_BOUNDED_NATIVE_POSITIVE_IDENTITY','native_returncode':p.returncode});continue
            assert out.stat().st_size<=64*1024*1024;lines=out.read_text().splitlines();assert int(lines[0])==len(cols)and int(lines[1])==count and len(lines)==2+2*len(cols)*count;coeff=[];D=O
            for h in range(len(cols)*count):
                a=fmpq_mpoly(lines[2+2*h],PC);b=fmpq_mpoly(lines[3+2*h],PC);assert b and len(a)+len(b)<=16384;coeff.append((a,b));D=D*b//D.gcd(b)
            result={}
            for j,q in enumerate(selected):
                for h in range(count):
                    a,b=coeff[j*count+h];w=a*(D//b)
                    for m,c in q.items():ex=tuple(e+int(degree==3 and i==h)for i,e in enumerate(m));result[ex]=result.get(ex,Z)+w*c
            target=groups(marker**degree,n);allmons=set(result)|set(target);assert all(result.get(m,Z)==D*target.get(m,Z)for m in allmons),'independent full marker power identity failed'
            report={'root_index':ri,'status':'EXACT_GENERIC_MARKER_POWER_ALL_ROWS','degree':degree,'kernel_dimension':n,'source_Q_indices':cols,'source_Q_contents':[str(contents[j])for j in cols],'raw_marker_content':str(gM),'primitive_quadrics':[[[list(map(int,m)),str(c)]for m,c in sorted(q.items())]for q in selected],'primitive_marker_coefficients':[[list(map(int,m)),str(c)]for m,c in sorted(M.items())],'weights':[{'numerator':str(a),'denominator':str(b)}for a,b in coeff],'common_denominator':str(D),'full_variable_rows':len(allmons)};records.append(report);(folder/'report.json').write_text(json.dumps(report,indent=2)+'\n');print('EXACT_GENERIC_MARKER_POWER_ALL_ROWS',ri,degree,len(allmons),'seconds',time.monotonic()-start,flush=True)
    except BaseException as e:(scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_MARKER_POWER_STOP','error':str(e),'records':records,'seconds':spent+time.monotonic()-start},indent=2)+'\n');raise
    signal.alarm(0);report={'status':'BOUNDED_GENERIC_MARKER_POWER_DISCOVERY','records':records,'seconds':spent+time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--resume-zero-source',action='store_true');run(ap.parse_args().resume_zero_source)
