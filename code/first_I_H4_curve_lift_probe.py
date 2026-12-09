#!/usr/bin/env python3
"""Bounded generic H4 curve lift in QQ(k)[tau,v]/(H4).

This is a different five-variable quadratic problem from the stopped
nine-variable quartic computations. Existing300s Singular cap is retained.
"""
import hashlib,json,os,subprocess,time
from first_I_reflected_regular_points import ROOT,archive

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_H4_curve_lift_probe';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'run_status.json').exists(),'do not repeat unchanged completed/stopped curve lift';inp=archive('research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz')['normalized_source_profile']
    def monomial(m):return'*'.join('v'+str(i)+('^'+str(e)if e>1 else'')for i,e in enumerate(m)if e)or'1'
    def polynomial(r):return'+'.join('('+s+')*('+monomial(m)+')'for m,s in r['coefficients'])
    def quoted(path):return'"'+str(path)+'"'
    script='ring R=(0,k),(v0,v1,v2,v3,v4,tau),(dp(5),dp(1));\nshort=0;option(redSB);\n'
    script+='ideal J=('+inp['H4']+'),'+','.join('('+polynomial(r)+')'for r in inp['quadrics'])+';\npoly Target=('+polynomial(inp['target'])+');\n'
    script+='matrix U;ideal G=liftstd(J,U);\nif(matrix(J)*U!=matrix(G)){"FAILED_GB_SOURCE_BINDING";quit;}\n"GB_READY",size(G);\n'
    script+='poly rem=reduce(Target,G);if(rem!=0){write('+quoted(scratch/'target_remainder.txt')+',string(rem));"TARGET_NOT_MEMBER";quit;}\n'
    script+='matrix V=lift(G,ideal(Target));matrix W=U*V;matrix Check=matrix(J)*W;if(Check[1,1]!=Target){"FAILED_POSITIVE_LIFT";quit;}\n'
    script+='write('+quoted(scratch/'gb.txt')+',string(size(G)));int i;for(i=1;i<=size(G);i++){write('+quoted(scratch/'gb.txt')+',string(G[i]));}\n'
    script+='int count=0;ideal Leading=lead(G);\n'
    import itertools
    for ix in itertools.combinations_with_replacement(range(5),4):
        m=tuple(ix.count(i)for i in range(5))
        for power in range(3):
            s=monomial(m)+('*tau^'+str(power)if power else'');script+='if(reduce(('+s+'),Leading)==('+s+')){count++;}\n'
    script+='"STANDARD_V4_OVER_QK",count;write('+quoted(scratch/'standard_count.txt')+',string(count));\n'
    script+='poly cleared;number scale;for(i=1;i<=nrows(W);i++){cleared=cleardenom(W[i,1]);scale=1;if(W[i,1]!=0){scale=leadcoef(cleared)/leadcoef(W[i,1]);}write('+quoted(scratch/'positive_weights.tsv')+',string(i)+"\\t"+string(numerator(scale))+"\\t"+string(denominator(scale))+"\\t"+string(cleared));}\n'
    script+='"EXACT_GENERIC_H4_POSITIVE_LIFT";quit;\n';path=scratch/'input.sing';path.write_text(script);env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD'
    try:
        proc=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','--no-rc','--no-shell','--cpus=1','-q',str(path)],capture_output=True,text=True,timeout=300,env=env);(scratch/'run.out').write_text(proc.stdout+proc.stderr);status='EXACT_CAS_LIFT_REQUIRES_INDEPENDENT_POLYNOMIAL_REPLAY'if'EXACT_GENERIC_H4_POSITIVE_LIFT'in proc.stdout else'NO_GENERIC_TARGET_MEMBERSHIP_CERTIFICATE';print(proc.stdout,flush=True)
    except subprocess.TimeoutExpired as e:
        (scratch/'run.out').write_bytes((e.stdout or b'')+(e.stderr or b''));status='300_SECOND_CURVE_LIFT_BUDGET_EXHAUSTED'
    r={'status':status,'elapsed_seconds':time.monotonic()-start,'source_input_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'budget_seconds':300,'warning':'No characteristic-zero positive lift is adopted until independent coefficient replay and closed unit gates.'};(scratch/'run_status.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True);return r

if __name__=='__main__':run()
