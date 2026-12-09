# 曲線的3+1射影の全分類

2026-10-28 17:00 UTC。proof_written、独立監査pending、novelty unsearched。

790 family、793 completeの厳密検証PASS。原始巡回制約rank48/kernel18、494uniquePfaffiansから全八QQchartを再実行した。最初のflagはv11非零を先に証明して正規化、全sqrt3二根の任意二parameter族をQQ(i,sqrt3)(A,B)上のM=A0B0恒等式で三次rank<=42として排除。五つの単位chartに加え、最後のrho1chartで必要零とP=v4v8v11非零を先に得てからv11=1,v12=0と正規化する。canonicalchartの必要四乗零から正確な族座標を復元し、uと2u+1の非零を証明してから除算する。

六PBW規則の四criticalwordは全域で零、分母はu(2u+1)のみ。topのleftminorは定数-i/4、middleはrank6、巡回からrightもrank4。これにKoszul性を合わせてAS正則性を得る。全schemeStabは3+1の成分長とk[t]/t³によって決まり、rhoとv11の相対変換からA=E、v5/v11からu不変を強制する。残るGa3作用がbeta'=beta+(1-2u)(mu-alpha*eta²-delta*eta)であるため、共鳴値u=1/2の全betaを保持する。u+1は反転しないのでu=-1も全被覆。

監査重点:全scheme安定化群の向きと半二次係数、五unit chartの正規化被覆、代数的係数体の共役による二根被覆、因子分解の全特殊値への延長、全Aut群の加法的座標。Singular4.4.1の厳密再実行に依存し、展開済みmultiplier証明書とは称さない。792は未展開表示の構造比較で止まり、expandによる厳密比較に修正して793でPASS。

他三有限fat4モデル、退化・空・正次元基点、全体統合、独立監査は未完。
