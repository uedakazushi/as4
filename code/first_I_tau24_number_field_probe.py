#!/usr/bin/env python3
"""Different finite-number-field PA0 method after sparse QQ(k) fill gate.

Only degree-four positive lift over the degree15/38 closed field. Each
Singular process has90s. This discovery output needs fresh all-row replay.
"""
import argparse,json,itertools,os,subprocess,time
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive,prepare
from first_I_other_curves_rank_bound import raw_pfaffians,extra_pfaffians

def run(scratch,curve):
    start=time.monotonic();spec=prepare(scratch/'source');base=scratch/'source';model=json.loads((base/'work/5889_double_surface_conditional_model.json').read_text());pf=raw_pfaffians(base)+extra_pfaffians(base)
    wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));dest=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k',))
    def sub(text):
        dd={}
        for e,c in fmpq_mpoly(text,wc).to_dict().items():dd[e[:-1]]=dd.get(e[:-1],0)+c*24**e[-1]
        return dest.from_dict(dd)
    Q=[sub(s)for s in model['quadrics']];P=sub(model['P']);names=tuple('w'+str(i)for i in range(9));a0='+'.join('('+c+')*'+w for c,w in zip(spec['A0']['linear_coefficients'],names));target=P*sub(a0)
    curves=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:3];pc=fmpq_mpoly_ctx.get(('k','tau'));f=fmpq_mpoly(curves[[15,38].index(curve)],pc);co={}
    for (a,b),c in f.to_dict().items():co[a]=co.get(a,0)+int(c)*24**b
    g=fmpz_poly([co.get(i,0)for i in range(max(co)+1)]);g//=g.content();cc,ff=g.factor();assert list(ff)==[(g,1)]and int(cc)==1
    text='ring R=(0,k),('+','.join(names)+'),dp;\nminpoly='+str(g).replace('x','k')+';\n'
    text+='ideal I='+','.join('('+str(s)+')'for s in Q+list(map(sub,pf)))+';\npoly target='+str(target)+';\n'
    text+='degBound=4;matrix T;ideal G=liftstd(I,T);\n'
    text+='if(reduce(target,G)!=0){"NOT_YET_MEMBER";quit;}\n"MEMBER_BEFORE_LIFT";matrix Y=lift(G,ideal(target));matrix W=T*Y;matrix II=I;matrix C=II*W;\n'
    text+='if(C[1,1]!=target){"FAILED_POSITIVE_IDENTITY";quit;}\n"WEIGHTS_BEGIN";for(int i=1;i<=nrows(W);i++){string(W[i,1]);}"WEIGHTS_END";"PASS_POSITIVE_NF_PA0";quit;\n'
    script=scratch/'probe.sing';script.write_text(text);env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';env['SINGULARPATH']='/tmp/as4-singular/usr/share/singular/LIB';env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    print('TAU24_NF_BEGIN',curve,'degree',g.degree(),'input_bytes',len(text),'seconds',time.monotonic()-start,flush=True)
    try:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','-q',str(script)],capture_output=True,text=True,env=env,timeout=90);output=r.stdout+r.stderr;status='POSITIVE_DISCOVERY_NEEDS_FRESH_REPLAY'if 'PASS_POSITIVE_NF_PA0'in output and '?'not in output else 'WIP_NO_CERTIFICATE'
    except subprocess.TimeoutExpired as error:output=(error.stdout or b'').decode()if isinstance(error.stdout,bytes)else error.stdout or '';status='WIP_TIMEOUT90'
    (scratch/'probe.out').write_text(output);report={'status':status,'curve':curve,'field_polynomial':list(map(int,g.coeffs())),'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True);return report

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--curve',type=int,default=15,choices=[15,38]);a=ap.parse_args();run(ROOT/('work/first_I_tau24_NF_'+str(a.curve)),a.curve)
