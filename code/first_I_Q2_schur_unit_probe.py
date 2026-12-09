#!/usr/bin/env python3
"""Finite positive Bezout search in the complete Schur-minor rank locus."""
import json,math,os,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_Q2_schur_unit';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'stage_report.json').exists(),'do not repeat unchanged rank-locus ideal search';inp=json.loads((ROOT/'work/first_I_Q2_schur_rank_locus/input.json').read_text());ctx=fmpq_mpoly_ctx.get(('k','tau'));U=math.prod((fmpq_mpoly(s,ctx)for s in inp['S21_unit_atoms']),start=ctx.constant(1));attempts=[]
    try:
        for count in[12,24,64,len(inp['primitive_two_minors'])]:
            assert time.monotonic()-start<550;folder=scratch/f'first{count}';folder.mkdir(exist_ok=True);weights=folder/'weights.txt';assert not weights.exists();polys=[r['polynomial']for r in inp['primitive_two_minors'][:count]];script=folder/'input.sing';script.write_text('ring R=0,(k,tau),dp;short=0;\nideal I='+','.join('('+s+')'for s in polys)+';\nideal G=std(I);\nprint("SCHUR_IDEAL_DIM");dim(G);vdim(G);size(G);\npoly U='+str(U)+';int hit=0;int j;for(j=0;j<=4;j++){if(reduce(U^j,G)==0){hit=j+1;break;}}\nif(hit==0){print("NO_SUPPORTED_UNIT_POWER");quit;}\nideal T=U^(hit-1);matrix W=lift(I,T);matrix AA[1][size(I)]=I;matrix BB=AA*W-matrix(T);if(size(ideal(BB))!=0){print("FAILED_EXACT_UNIT_IDENTITY");quit;}\nlink out=":w '+str(weights)+'";write(out,string(hit-1));write(out,string(nrows(W)));for(j=1;j<=nrows(W);j++){write(out,string(W[j,1]));}close(out);print("POSITIVE_SCHUR_MINOR_UNIT_WITNESS");quit;\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
            try:p=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(script)],capture_output=True,text=True,timeout=120,env=env);(folder/'output.txt').write_text(p.stdout+p.stderr);status='finished'if p.returncode==0 else'exit'+str(p.returncode)
            except subprocess.TimeoutExpired:status='timeout120s'
            attempts.append({'minor_count':count,'status':status,'seconds':time.monotonic()-start});print('Q2_SCHUR_IDEAL_STAGE',attempts[-1],flush=True)
            if status!='finished'or not weights.exists():continue
            assert weights.stat().st_size<=64*1024*1024;lines=weights.read_text().splitlines();power,n=map(int,lines[:2]);assert n==count and len(lines)==n+2;W=[fmpq_mpoly(s,ctx)for s in lines[2:]];assert sum(len(w.to_dict())for w in W)<=5000000;actual=sum((fmpq_mpoly(s,ctx)*w for s,w in zip(polys,W)),ctx.constant(0));assert actual==U**power,'independent char0 Schur-minor identity failed'
            candidate={'status':'EXACT_SCHUR_MINOR_BEZOUT_UNIT_IDENTITY_REQUIRES_ADOPTION','minor_indices':list(range(count)),'weights':list(map(str,W)),'unit_product':str(U),'unit_power':power,'all_polynomial_coefficients_exact':True,'attempts':attempts};(scratch/'candidate.json').write_text(json.dumps(candidate,indent=2)+'\n');(scratch/'stage_report.json').write_text(json.dumps({'status':candidate['status'],'seconds':time.monotonic()-start,'attempts':attempts},indent=2)+'\n');print(candidate['status'],'seconds',time.monotonic()-start,flush=True);return candidate
        raise RuntimeError('four bounded Schur-minor ideal batches exhausted')
    except BaseException as e:(scratch/'stage_report.json').write_text(json.dumps({'status':'NO_UNIFORM_Q2_PROOF','error':str(e),'seconds':time.monotonic()-start,'attempts':attempts},indent=2)+'\n');raise

if __name__=='__main__':run()
