from pathlib import Path
exec(Path('work/5487_general_Sunit_source_probe.py').read_text().split("report={'status'")[0])
Z=p*t+4;B=2*H+t*f;Acomb=3*Q[3]-2*Q[12]+fmpq(3,2)*Q[13];target=2*B*(H+C);L=(t*t-4)*A-2*t*t*D+4*t*j-2*x*(t*t-4)
qa,ra=divmod(Acomb-target,Z);qw,rw=divmod(Q[10]-B*L,Z);assert not ra and not rw
print('PASS_EXACT_GENERAL_THREE_LINEAR_SUNIT_PT4_BRANCH_IDENTITIES',flush=True);print('Acombo = 2(2H+tf)(H+C)+(pt+4)*('+str(qa)+')',flush=True);print('Q10 = (2H+tf)*((t²-4)A-2t²D+4tj-2x(t²-4))+(pt+4)*('+str(qw)+')',flush=True)
