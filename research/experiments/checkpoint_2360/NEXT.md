## 08:04 UTC WIP: generic necessity polynomial-module proposal; exact QQ check is NEXT and NOT YET RUN

ACTIVE /tmp/as4-checkpoint-recovery. Last254d70d4f18087990c1acd0190c41ed2de396237 ACK2026-10-30 07:37:45UTC;deadline08:07:45. PUSH2360WIPthenCONTINUE,nofinal/noagents. All26unrelatedoldcytimingeditsuntouched. ExplicitmanifestGit/mainnormalFFonly. Globalclassification/auditsOPEN,573uniqueclaimsunchanged. PreviousGENERICCONSTRUCTEDASfamilyandthreefixedcompleteASfibersarevalid. NoTeX/PDFchanges/noactivebuilds. Toolshealthytemporaryrepo,cleanSingular4.4.1AS4_SINGULAR=/tmp/as4-cas-clean/root/usr/bin/Singular.

NEXT FIRST ACTION AFTER PUSH: run boundedbackground exact QQ polynomial-module witness computation work/2356_binary_polynomial_module_exact.py (NOTYETRUN). Suggest timeout600s envPYTHONPATH=code .venv/bin/python -u script >work/2361...log. NativeFLINTmonomialQQverificationisfinalacceptance;finitefieldsONLYpivots. Matrixrowbasis4457x4457,rootRAM18GBavailable~16GB;D7GFmodulepeak~3GB. Backgroundexecyields1sec,keepJapaneseprogressupdates<=60sec/next30mincheckpointevenifcalcrunning. Noagents/nofinal.

2350genericQQ(t)all495PfaffiansdegBound5/liftstdand6pureBtargetsTIMEOUT65 (realCPU,notoffline); strictNOproof. Source4.1MBpreservedexact. 2352genericBzero8-topaffineall495Pf+hP CAS TIMEOUT55;2355BzeroONLYdegree4liftstd/P*all8linearsTIMEOUT45. DoNOTrepeatunchanged. 2359fixedt3GFdegree4P*constructedLA/LB/LD ALLNONMEMBERSrank480,sofullgenericdegree4linearmembershipunlikely;notmathcounterexample/nonexistence. Allthesearemethodfailures,notseverestopcondition.

PROMISING NEW QQ[t]POLYNOMIALMODULE METHOD:
2351 buildsoriginal495Pf4(t,v) timesonev, C3character1. Sources1980,eachparameterdegree<=5(originalPdegree2); multiplyt^kwithk<=D,paritychosenbyfullmu6weightsoeverydegree5topmonomialhasglobalweight1mod6. Nativefmpq_mpolys13vars(v0..11,t),sourceprimitiveconstantQQnormalizationONLY,noparameterdivisions. Fourtargetquadrics belowtimesP.
D3:3960sourcecolumns/5028monomials,GF1009rank2481,nomembership.
2353D5,G1:5940rows/6474cols,rank3469;no commonparameterpolynomialmultiplierdegree<=1.
2353D7,G2:7920rows/7920cols,rank4457,~76seconds, commonmultiplierGF1009exactly[-2,1,0], i.e.g(T)=T-2. Individualunmultipliedtargetsnonmembers, but SAMEg(T)clearsallfour. DISCOVERYONLY;noQQ[t]identityyet. 2354fixedt3GF1000000007 source988rank:allfourP*quadraticTARGETSMEMBERS;supportsnecessityatdegree5butnotgenericproof.

FOUR PURE-B QUADRATIC TARGETS (allgenericvariables original12top):
T=t²,A=T²-25T+36,B=T²-23T+40,D=3v1+2v8,ell=-v1+2v8,
LB=4v2+4(T-6)v9+t(T-6)D.
q0=LB*v2;
q1=LB*v9;
q2=16A v9²+8tB v9 D+(T-1)(T²-20T+28)D²;
q3=2A ell²-(T-4)*[(T²-8T+10)D²+4t(T-8)v9D].
Proposed EXACTgoal (T-2)*P*q_i= sum originalPf8*v_j*t^k*constantQQcoeff,k<=7. Ifchecked, allfournecessaryonPunit,T!=2,regardlessD. HomogeneousD0 thenq2=>v9=0,q3=>ell0,LB*v2=>v2=0,D0ell0=>v1=v8=0. Thus Dzero reduceswholecharacterBzero boundary; NOTYETexcludedgenerically. OnDunit normalize1,q2hasnonzeroCmu generically=>v9!=0,LB*v9=>LB0,thenmu/rquadraticconstructedBcurve. No ambientfullfamilyclassificationuntilremainingA/D equationsandBzero handled. T2isexceptionofwitness/gauge,NOTautomaticASexclusion.

EXACT 2356 DESIGN:
RebuildD7sources, GF1009rowspacepick4457pivotmonomialcolumns; pick4457ORIGINALsource rows bysparse-ordertransposeRREF. BuildconstantQQ4457squarematrix(NOQQ(t)fractions);FLINTfmpq_mat.solve(algorithm=dixon)forfourtargetsP*(t²-2)*q. CheckmatrixequalityandALLoriginalnativefmpq_mpolyidentities(overQQ[t,v])beforePASS. Exportsliteralcoeffwitnessgzip+summaryonlyifallidentitiesPASS. Potentialruntime5-10min/memoryfewGB;nofalseproofifGFgwascoincidental orQQrankdifferent:exactfullpolycheckwillFAIL. IfFAIL,genericg(T)needsecondprimeD7moduleandCRT,orhigherdegree;doNOTassertnecessityfromGF. Genericfamilypreviousproofdoesnotdependonthissearch. Literalwitnesssizecheckbeforearchivingiflarge;doNOTcommitgiantmatrixintermediates.

2357 EXACT THREE LINEAR RELATIONS WITHINCONSTRUCTEDGENERICFAMILY (notambientnecessityyet),eachblockrank3:
LA=(T-2)v0+8t v4+(2T-12)v7+4t v11.
LB=(3t³-18t)v1+4v2+(2t³-12t)v8+(4T-24)v9 (sameasabove).
LD=t v3-(2T+6)v5-6t v6+2v10.
Oldq0linearrelationsaretheir t0specializations; Qt1specializationsconsistent. Thesearethreedimension3charblocks,sofull12candidatecoordinates genericallyspanP8,and66degree2necessaryrelationsplausible. P*LA/LB/LD notdegree4membersatfixedt3GF,so degree5P*linear*coordinatewitnessesnecessary. Ourchar1modulecanalsoproveLA*v5,v10 (and t*LA*v3,v6 toadjustmu6weight),LD*v0,v7 (and t*LD*v4,v11) ifextendtargets;coeffparameterdegree2low. Mightreuse4457matrixfactorizationmultipleRHSafterfirstfourQQpass. NeedgenericA/DclosureandD/Bzero casesbeforefullcandidatecover.

SECOND PATH: uniformKoszulfiltrationofF4descendedW tocloseALLspecialfibers. PreviousgenericASproofdoesNOTgiveuniformopenforallclosedKoszulness. F4=QQ(i)(t,eta,r),Wtilde256coefficientsnativequadraticfunctionfields,extra nilpoint sqrt(T-4) likelyneeded;quadraticann4-cycleanotherroot. Nativepolynomialfieldcanhandlefewnestedquadraticsbut__call__cannotcoercebetweenNativeQuadraticFractionstowersautomatically;explicitliftsneeded. ExistingKoszul11template197normsworksfixedq0/q1. GenericpointCASminpolyoverQQ(t)NOTsupportedby simpleSingularring(0,u,t),minpoly=u²-t (controlrejectsonlyunivminpolyallowed);don'tassumesupported. Couldadjoineta/r asringvarsplusdefinitions,butwouldbe5varQQ(t)GB;orfinitefieldpointfiberinterpolationandoriginalnativeexactproof.

No newformalclaimthisWIP. Fullx/yQ,otheruniformB2square/U111/rankdroppencils/onepointFermat/fatdouble/empty/general/globalcoverageandauditsOPEN. Continueafterpush, no final.
