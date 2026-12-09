# 半単純基底の自己同型群内の単冪共役

基底BのAS正則性、νBの半単純性、全Aut_gr(B)が証明された一つの族を選ぶ。一般のGL4内のJordan型で代用しない。

Aut_gr(B)がトーラス等で単冪元が恒等だけなら、その事実を証明して非半単純持上げを排除する。そうでなければ関係空間・中山固有空間の積・保存旗を使って全単冪元を覆い、Aut_gr(B)内共役の必要十分条件と中央化群を求める。特殊係数で自己同型群が増大する全境界を含める。

右twist A=B^(G^(1/4))とAut_gr(A)=C_Aut_gr(B)(G)で結果を戻す。Hの関係保存とhdet(H)=1をトップ直線上の単冪作用から確認する。一般CY代表の存在、全twisting system、相対stack同値は主張しない。

2026-11-11 v14の完了範囲：QUANTUM_UNIPOTENT_LIFTS.texにより全量子基底q≠0の単冪共役・全持上げ・全同型・中央化群を処理済み。Q/V全非零係数はトーラス恒等成分により恒等持上げだけ。
verify_quantum_unipotent_lifts.pyは42記号twistと11中央化空間、8境界群、Q/V行列を検査する。既処理の量子/Q/Vを未分類として再起動しない。
SEMISIMPLE-ATLAS-003の元A0全閉必要性を未解決として保持し、他の非量子半単純基底の実Autと単冪が残る。

現在の具体対象はSCALAR_LARGE_COMMUTATORS.texの非量子CY基底 b,c中心、[u,v]=bc。全Autのブロック行列内で単冪G=(I,C;0,U)を分類し、全中央化群とtwistの全同型を決める。
元A0のQQ11596系は1200秒exit124で停止し全行重み未生成。設定した予算・メモリゲートを迂回して同じ計算を再起動しない。

最新v15：CENTRAL_BC_UNIPOTENT_LIFTS.texでb,c中心・[u,v]=bcの全単冪・全持上げ・全同型・全中央化群を七行で完了。既処理のbcを未分類へ戻さない。
現在の具体対象はSCALAR_LARGE_COMMUTATORS.texのb²基底。Autは(L,T;0,M)、L=[[a,b],[0,d]]、detM=a²。
単冪のZ作用と商作用をそれぞれI/J2の四場合に分け、TによるCのSylvester差T N_U-N_Z Tを保って全軌道・中央化群を解く。

最新v16：b²基底もCENTRAL_SQUARE_UNIPOTENT_LIFTS.texで全12型・全係数・全同型・全中央化群を完了した。純交換子五次元以上のスカラー標準半単純基底3種は全持上げまで完了。
次の具体命題は、任意の証明済み半単純基底の6関係から有限の単冪atlasと厳密な共役判定を作ること。
関係Rの10次元annihilatorを使い、(G-I)^4=0とann(R)(G tensor G)R=0で全実単冪を表す。
二つのG,G'に対しXG=G'Xの線型核を先に解き、残る60二次式とz detX-1のcommutative Groebner判定を実装し、実群内の全同型・全中央化群を得る。
AS十分性は基底が全許容値で既にASと証明されたことと標準untwistからのみ使い、低次数検査へ読み替えない。

最新v17：FINITE_UNIPOTENT_ATLAS.texにより任意の証明済み半単純基底から一様な有限単冪atlas・全同型判定・全中央化群を構成済み。
本研究が許す有限atlasという意味で本課題はcomplete。一般の軌道の個別Jordan正規形を追加の完成条件にしない。
CY_COMPLETEの全AS条件を保持して、中山半単純部分Iの全層も完成。旧CY証明の一律独立監査を済ませたとは主張しない。
次はSEMISIMPLE-ATLAS-003の基底AS被覆。新基底はこの有限手続きへ代入できる。
