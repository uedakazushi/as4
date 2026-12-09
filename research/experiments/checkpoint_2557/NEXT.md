Checkpoint UTC 2026-10-30T16:12:16.036944+00:00

## WIP: generic formIII kernel split5+/7− and polynomial basis reduced to degree≤1; exact generic necessities still open

ACTIVE /tmp/as4-checkpoint-recovery. Last1b807f32d4c3535bef72807b6dd4d1902bfaaf21 ACK2026-10-30 15:42:31UTC (ENTIREclosedIIIλ2and±1ASempty). Push2557WIPNOWby~16:12:31thenCONTINUE/no final/noagents. GLOBALGOALOPEN/noactualsevereobstacle.589claimsUNCHANGED/noTeX-PDFchanges. AllpreviousbinaryENTIREellipticminus4pts/IVoneAS/Vfamily andclosedIIIλ2±1empty/explicitIIIrationalfamilyuniformNONASremainvalid. Original26cytimingsuntouched/mainnormalFFexplicitmanifestonly. NoactivePDFbuilds. Atcheckpointprep2556boundedunitworkerchar0maystillfinishing, inspectlogbeforecontinuing. Old2554largepartialcacheWORKONLYNOTARCHIVED(58MB), noacceptedproofusesit; script/logreproduces.

EXACT NEW CHARACTER FRAME/KERNEL2549:
BalancedformIII Q=bc+s(aa+ac), λ=s², sunit; torusr=s maps(x,y)=(s,s)to(1,s²). AdditionalQsym=bc+s/2*(aa+ac+dd+bd)=Qstd+s/2*(q2+q4), EXACTJfixed. EigenframeSSfirst6:
Jplus4: q0+q3, q1, q2−q4,Qsym; Jminus2:q0−q3,q2+q4.
Letp0=a+d,p1=b+c,m0=a−d,m1=b−c; wedgeJplus2:p0∧p1,m0∧m1; wedgeminus4:p0∧m0,p0∧m1,p1∧m0,p1∧m1. Allwedgecols multipliedi. Framecharacters[0,0,0,0,1,1,0,0,1,1,1,1]. ExactJ⊗Jframe=frameD.
Maporiginalfull12cyclickernelatx=y=s intoeigenframe bypolynomialunimodularframechange, computeactionM(s)onall12coordsfrom66rowreconstruction; verifyM²I; projectors±chooseindepcolumns EXACT overQQ(s), verifyfullkernelrowcharhomogeneity. ACTUALkernel dimensionsPLUS5/MINUS7 (not6/6; frameitself6/6). Topweights[0,0,0,0,0,1,1,1,1,1,1,1]. Basisdet=s/32, no parameterdenominators(den1). Source255/240Pfaffians even/odd, originalSSPf iseven. ALL originalPfaffianmonomialparitieschecked. FullPASS8.39sec. Datawork2549...json.gz includesactualpolynomialkernel66x12/eigenframe16x12 anddet/weights. Genericonlynecessitiesnotyetproved.

FAMILYCOORDINATESANDGFNECESSITYDISCOVERY2550/51/52/53:
ConstructedNONASfamily atλ=s² pulledbackviaG(s)^−⊗4, originalunbalancedC mappedtoeigenframe, solveactualkernel; ALL66componentsidentityverified. Actualcharacterpointp(s):
p0=−(s8−6s6+2s4−2s2+1)/(4s6);
p1=(s−1)(s+1)(3s4−4s2+3)/(2s4);
p2=s^−2;
p3=−(s−1)²(s+1)²/(2s3);
p4=−(3s4−2s2+1)/(2s4);
p5=(s8+6s6+2s4+2s2+1)/(4s6);
p6=−(s4+2s²−1)/(2s4);
p7=−(s4+6s²+3)/(4s3);
p8=s^−2;p9=0;p10=(2s²+1)/s3;p11=s^−2.
FullJimage iseven+ /odd− vector. Two-pointspananchors5d/7d couldbeanynonzero, usefulSIMPLEanchors2even,8odd (equalp2=p8=s−2). Originaloldunbalancedrootquadratic v11*(v11+λv10) pulledbackthroughALL12kernelcolumns, exactoldN(s²)compatibilityverified. It splitsinto:
R0=(s8/4)*(v2²+v8²−2v8v11), EVEN;
R1=(s8/2)*v2*(v11−v8), ODD.
WeightsandbothpullbacksEXACT; NEED originalQQ(s)P*R identitiesbeforecandidateuse. GFp1e9+7,s=2 confirmsBOTHrootcomponentsinP*quadraticMacaulayspan.
GFmatrixeven2955rows/2129nonzeroevaluatedmons/rank1453;odd2985rows/2183mons/rank1484, sum2937. Generalallmonspaces2156/2212. OptimizedGF evaluates495Pf once thenmultiplymonomials, 17.7s bothblocks.
2550tryingall10linearformsL_i(familyplane)SQUARED+twopointquad: onlyL9square(v9²)GFnecessary; othersFALSE, so doNOTusearbitrarysquaresasnecessities. 2551firstoldrootonlyevenassumptionrejected;2552properbothcharacterschecksPASSmembershipbutGFONLY. 2553simpleanchors2/8 testsv2*Li,v8*Li+roots/v9²; inspectitsJSON/log next (completedorfailedunknownatprep); targetmembershipGFONLY. P atv2=v9=0diagnosticprintedexactly, useifzero toforcev2unitfromv9², butDO NOTassumeuntilread.

EXACTUNITMODULEPROBE2554 (PARTIAL, NOIDENTITYPROOF):
Select1453independentsourceM5rowsbyGFminor(numericalsampleonlychoosesrows; independenceliftssafely), exactQQ[s,s^-1] LaurentPolynomialclassfmpq_poly, sparseunitGaussian/columnindex/heap. UnitpivotsinvertONLYrational*s^k, nootherpolynomial. TargetsqevenR0andv9². After110sec145pivots,1308rows,1,491,803nonzeros (fillGREW), targetsresidualNNZ1338/73. NOTsolved/noQQnecessityclaim. Fullworkingcachedstatework2554_character_0_unit_reduction.json.gz58MB intentionallyNOTcommitted; no needreadwholeunlessreverseproofreconstruction. Allsourcehistories/pivots/targethistoriesstored; canbacksubstituteiflaterresidualsolved. SourcebasisRREFchoosesGF-sparseat2butgenericcoeftdense. Needbetterbasis/preconditioning, notunchangedlongretry.

EXACTCOLUMNBASISREDUCTION2555 — MATERIAL IMPROVEMENT:
Mulders–StorjohannstyleweakPopovcolumnreductionWITHIN5+/7− characters of66x12polynomialkernel; dividecommonpowerssallowedLaurentunits, subtractmonomialshiftedcolumns, total40operations. FullOLDN*CHANGE=NEWNverifiedexactoverQQ(s). detCHANGE=1/s; oldtopbasisdet s/32⇒combined1/32 (globalrankmaybeextend0,butonlysunitclaimneeded). OLDcoldegrees[0,2,2,1,4,0,2,1,2,2,1,2]→NEW[0,1,1,0,1,0,1,1,1,0,0,0]. ALLcoeftslinearorconstant s! NativeoriginalPf monomials 534394+495854→184201+166748 (~3xsmaller), allcharacterparitiesagainverified. FullPASS2.65sec. Datawork2555...json.gz includesNEWpolynomialkernel,actualold_to_reduced_top_basis12x12Laurentfunctionstrings,ops/det/frame/weights.
TargetsMUSTtransformoldcharv=Tnewv viaold_to_reduced_top_basis whenusingnewkernel. OriginalR0,R1,v9²aboveinOLDcharcoords; substituteT andclearparameterdenom(powerss)fornewtargetpolynomials. Candidatepointnew=T^-1 p(s). Thisisexactcoordinatechange, notnewcandidatecover.

LATESTBOUNDEDPROBE2556:
work2556_reduced_character_unit_elimination.py copies2554butuses2555reducedN andtransformsoldR0/v9²byT; --character0 --seconds45 currentworker launched16:10:06. Outputwork2556_reduced_character_0_unit_reduction.txt; ifremaining>200savesONLYsummaryJSON (no58MBcache). Ifsmallresid≤200savesfullstateINCLUDINGnormalizedpivotrows forfurthernewtargetapplications. Inspectresultandadapt; notyetQQnecessityuntilzero+reverseoriginalpolynomialcertificatechecked. Nocharacter1exactprobehasrun. Old2554notrerununchanged.

NEXTMATHOPTIONS:
1 FinishgenericP*R0/R1/v9²necessitiesoverQQ(s). DirectQQ(lambda)495Pf degree5CAS150secfailedprior2544, no unchangedretry. Newdegree≤1kernel maypermitmuchsmaller/coeft-simplerfilteredmodule, sparseunitelimination, or univariatepolynomialmoduleGroebner. CanrepresentM5vectorsinQQ[s]-module withcomponentsdegree5vmon, ratherthan12varPfideal; std module univariateTOP order mayreducepolynomialdegreeswithoutfraction-fieldexplosion. Ifexactunitresidualsmall, solveQQ(s)smallmatrixthenbacksub sourcehistories andverifyactualnativepolynomialidentities. Ifstilldense, usemodulepolynomialPopov/otherpreconditioner.
2 AdditionalcommutingSEMILINEAR symmetryH=diag(1,−1,1,−1) sends balanceds→−s; JH=−HJ onV butcommuteonW4. SymframeHcharacters q0±q3:−,q1:−,q2±q4:+,Qsym(s)→−Qsym(−s). WedgeJplus basispairw(p0,p1)↔−w(m0,m1), take±comb todiagonalizeH. Wedgeminusw(p0,m0)−,w(p1,m1)−, middlew(p0,m1)↔w(p1,m0) +; constant±comb. FurtherfullcolumnPopovcanonicalbasis couldmakekernelHsemilinear diagonal andentriespureeven/odd s, descendtos²parameter anddegree≤2coefts. SuggestionNOTIMPLEMENTED; noadditionalfixed-parameterC2splitfromHbecauseitmovessignofs.
3 Genericcandidatecovercannotinferfromq2/3finitefibers. NeedactualsufficientQQ(s)necessquadset+Punit toforceconstructedfamily/Jpartner (bothuniformNONAS) andhandlefinitepolynomialmultipliers. FullASIIIcouldbeemptybutnotproved. Closedλ±1and2allEMPTYalreadyPROVED, λ0isIVONEASoutsideIII. GenericrootcomponentsareGFmembershiponlynow.
OtherglobalformIIbaseQbb+bc (x=y0) hasC3stabilizer, mightbeindependentresearchifgenericIIIlinearalgebrabottleneck; notstarted. GeneralI x/yonlyfinitejets≤4atoldseed, NOallorders/dominanceclaim. OtherB2square/U111/rankdrops/onepointFermat/fatdouble/empty/globalcoverage/auditsremainOPEN. NeverfinalstopatWIP/milestone.
