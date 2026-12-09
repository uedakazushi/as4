# AS4 の概念的構造と証明の簡素化

2026-12-03 / 概念整理版3・運用版21。数学的到達点は現行第477版に従う。

入口は[研究方針](../plan_ja.tex)、実行する課題は[HANDOFF](../HANDOFF.md)、係数表示の入口は[CLASSIFICATION](../CLASSIFICATION.md)である。本書は、分類の構造、再利用できる数学、手法の適用条件を現在形で整理する。指定範囲の分類定理と全許容係数の証明は原稿にある。この整理を全証明の独立監査、新しい完全分類、形式検証、人間の共同研究者の確認としては扱わない。

通常像の被約閉包の分解は[モジュライノート](../MODULI.md)にまとめる。分類主稿から使う大域的な入力は、全AS関係点が有限個の明示的な像の和であり、したがって可構成であること。四次テンソルの定階数層では apolar 代数の各次数はベクトル束になる。内部次数ごとの bar ホモロジーの非消滅が閉であることと可構成性を合わせると、AS点は開となる。関係から四次直線を復元すれば、AS関係点は Grassmann 多様体内で局所閉で、被約基底上の普遍二次代数は各次数で局所自由である。[開性・一様な有限判定・普遍族](../proofs/MODULI_APOLAR_OPENNESS.tex)

固定した半単純中山の通常像の相対成分が全 AS 成分となる必要十分条件は一般射影自己同型群の有限性である。この場合の四十九スペクトルを固有値の位数で調べる。正次元の射影群は六トーラスと四単冪型で覆う。0011では二面の純関係の非退化性から、四次係数を自己随伴行列とその一次分数変換の直交共役に帰着し、全十九成分を得る。[二面の分類](../proofs/MODULI_TORUS_0011_CY_NONPARABOLIC.tex)

余剰接方向が族に沿って残る場合は、滑らかな形式因子に沿って残余方程式の一次微分が消えるかを調べる。一つの非零二次障害があると必要条件スキームはその因子の二重構造になり、被約芽の一意性まで従う。中心二元核第二型では全係数共通の十一語の横断変分がこの仮定を与える。[局所環の計算](../proofs/MODULI_CENTRAL_BINARY_DOUBLE.tex)

二つの余剰接方向がある正符号単冪 (3,1) 第二行では、横断切片の全 Schur 補方程式の jet 商の長さが 3,5,7,9,9 となる。最後の二次数の一致から中山の補題で零次元性が従い、準有限点の開性で標数零へ持ち上がる。一致軸の像 $W_a$ の場合は、像上の一つの正則点がすべての他成分への非包含を同時に与える。[二方向の切片](../proofs/MODULI_JORDAN31_CY.tex)

半単純中山の基底を固定すると、全単冪標識の通常飽和像は一つの既約閉包を持つ。最大単冪群の全作用素の平方が零なら、偏極により全二重積が零か、四次元外積代数の左正則表現となる。後者、三つの全矩形、二つの超平面は独立に処理でき、対角・Jordan 鉛筆は二組の剪断を保つ Ore 変形、共通像は三段鎖、共通核は三変数の Ore 表示で処理できる。追加成分を探索すべき最大単冪作用は一本に限られる。[共通核の三成分](../proofs/MODULI_COMMON_KERNEL_PENCIL.tex)・[Jordan鉛筆](../proofs/MODULI_SHORT_JORDAN_PENCIL.tex)。[標識族](../proofs/MODULI_UNIPOTENT_FIBRES.tex)・[全矩形の被覆](../proofs/MODULI_FULL_TRANSLATION_BLOCKS.tex)

標準14641型の全AS関係閉包は277既約成分で尽きる。次元24から15の順に2,2,1,2,1,7,18,27,69,148。交差する親平面をもつ二基点の残り二族を第一形式成分へ含め、特別な自己同型由来のtwistを含む全域の網羅を証明した。 [全体定理](../proofs/MODULI_COMPLETE.tex)・[有理曲線の復元](../proofs/MODULI_QUARTER_INTERSECTING_PARENTS.tex)

## 1. 何を分類する研究か

対象は、標数零の代数閉体上の連結局所有限・次数一生成のAS正則代数で、大域次元四、Hilbert級数 \(H_A(t)=(1-t)^{-4}\) を持つものである。同型は次数付き \(k\) 代数同型とする。整域性・noetherian性・PBW性を追加仮定にしない。有限階数の自由解消、二次性、Koszul性は、この対象に適用される既知の構造定理から従う。[基本設定と証明](../../papers/sections/as4-preliminaries.tex)

分類の完成形は、**有限個の係数表示、退化値を含む全許容係数、全対象の被覆、表示間の全同型判定**を合わせたものである。重複のある表示を許し、最後に同型判定で比較する。各族に一意の正規形を先に付ける必要はない。

| 対象・同値 | as4との関係 |
| --- | --- |
| 通常の次数付き代数とその同型 | 本研究の対象。生成空間は一つの四次元空間である。 |
| 単一自己同型によるZhang twist | 対象を構成・簡約する操作。同型とは区別する。 |
| 一般のtwisting system、次数付き加群圏の同値 | 単一自己同型の冪に限らないため、別の同値問題である。 |
| indexed \(\mathbb Z\)-algebra、helix | 各位置の生成空間と積を持つ、より広い対象。通常代数は1周期的な場合に対応するが、全体を尽くさない。 |
| 可換点近傍のCY変形、二次Poisson構造 | 特定の変形問題。任意のAS4代数の全閉係数分類とは対象が異なる。 |
| 粗モジュライ、平坦族、既約成分の幾何 | 有限係数被覆から自動的に完成する問題ではない。 |

Z-algebraの一般4周期性、最小周期1・2・4の例、1周期的特殊点を持つ2周期の平坦族は、[周期性研究](../z_periodicity/README.md)の仮定と証明を参照する。nc-p3側の入力として使う場合も、有限最小線型解消などの仮定を照合する。

## 2. 解消から四次トップへ

対象の自明加群の最小解消は

\[
0\longrightarrow A(-4)\longrightarrow A(-3)^4
\longrightarrow A(-2)^6\longrightarrow A(-1)^4
\longrightarrow A\longrightarrow k\longrightarrow0
\]

である。従って \(V=A_1\)、\(R\subset V\otimes V\) として

\[
A=T(V)/(R),\qquad \dim V=4,\quad \dim R=6,\qquad
E=A^!,\quad H_E(t)=(1+t)^4
\]

となり、\(E\) の相補次数の積は完全対合である。\(E_4^*\) に対応するトップ直線 \(kw\subset V^{\otimes4}\) が、関係式と中山自己同型をまとめて記録する。

右巡回 \(\tau(abcd)=dabc\)、行列の列を生成元の像とする規約で

\[
(\nu\otimes I^{\otimes3})\tau(w)=-w,\qquad
\nu^{\otimes4}w=w,\qquad R=\partial^2w.
\]

最後の式は最初の二因子の全収縮の像を取るという意味である。\(\nu\) は代数同型により輸送される内在的な自己同型である。CYの場合は \(\nu=I\)、従って \(\tau(w)=-w\) であり、符号なしの巡回不変性とは異なる。[規約と自然性](../../papers/sections/as4-preliminaries.tex)

逆向きには証明義務がある。twisted cyclicなテンソル、収縮階数、二次双対のFrobenius性だけから、元の代数のKoszul性・AS正則性は従わない。ポテンシャル複体の完全性、Koszul filtration、正規正則列、Ore拡大、融合積等により全次数の十分性を証明する。独立稿[二次Frobenius非Koszul例](../../papers/nonkoszul_frobenius_ja.tex)は、この区別の具体的な障害を記録する。

**必要性・被覆**は、実在する正則代数のトップと中山から有限個の表示へ到達する仕事である。**十分性**は、その表示の各許容閉点が正則代数を与えることを証明する仕事である。前者の列挙を後者の証明として使わず、主論文の完全被覆を詳論の正則性へ逆用しない。

## 3. 二つのtwist帰着を区別する

### 標準的な組 \((B,G)\)

中山の単冪部分を \(G=(\nu_A)_{\mathrm u}\) とする。標数零では単冪元の四乗根が標準的に定まり、

\[
B=A^{G^{-1/4}},\qquad A=B^{G^{1/4}}
\]

により \(B\) の中山は半単純になる。この標準分解では

\[
\operatorname{Aut}_{\rm gr}(A)
=C_{\operatorname{Aut}_{\rm gr}(B)}(G)
\]

が成り立つ。必要なのは実際の \(\operatorname{Aut}_{\rm gr}(B)\) 内の単冪共役であり、\(\mathrm{GL}_4\) 内のJordan型だけの分類ではない。[標準単冪解除](../proofs/UNIPOTENT_UNTWIST.tex)

### 一回のtwistによる終端表示 \((C,H)\)

現行主定理は、任意の対象が

\[
A\simeq C^H,\qquad H\in\operatorname{Aut}_{\rm gr}(C),\qquad
\nu_C^4\in k^\times I
\]

と表示される、というものである。右twistの積は \(a*b=aH^{\deg a}(b)\) とする。各下降に用いる自己同型の中心性が、全操作を一回に合成できる理由である。途中で自己同型群が増大し得ることを無視しない。[全体分類と中心的twistの合成](../proofs/GLOBAL_CLASSIFICATION_ATLAS.tex)

\(\nu_C^4=\alpha I\) なら、\(t^4-\alpha\) に重根がないので \(\nu_C\) は半単純である。また \(\nu_C^{\otimes4}w=w\) より \(\alpha^4=1\)、従って \(\nu_C^{16}=I\) となる。この二条件は四乗のスカラー性からの帰結である。[有限位数の補題](../../papers/sections/as4-consequences.tex)

終端は七つのスペクトル型・38参照に選べる。\(\mathcal T\) はそれらに対応する**六関係の全許容係数族**である。七はスペクトル型、38は参照の数であり、同型類・族・twist類・既約成分の数ではない。位数16以下という条件だけで \(\mathcal T\) の定義を代用しない。

終端 \(C\) の選択は一意ではない。標準組 \((B,G)\) の中央化群公式を任意の \((C,H)\) へ移さず、終端表示の同型は最終関係六平面で比較する。

### CY基底だけへ帰着しない理由

次数一上の行列について、右twistの中山公式は

\[
\nu_{A^g}=\operatorname{hdet}(g)^{-1}g^4\nu_A.
\]

CY化には、\(\mathrm{GL}(V)\) 内で根を取るだけでなく、関係を保つ群の中でこの方程式を解く必要がある。[共通表示のTC例](../proofs/TERMINAL_FAMILY_PRESENTATIONS.tex)では \(\nu_A=iI\) であり、任意の通常自己同型twistの中山がスカラーなら、その値は \(iI\) または \(-iI\) に限られる。従って中山 \(\pm I\) の基底の一回の通常twistだけでは全対象を覆えない。これは38参照の最小性や、一般のtwisting systemによるCY化の可否を決定する主張ではない。

RRZの既知の有限位数化と、本研究の一様な射影位数・明示終端・全許容係数の違いは、[Introduction](../../papers/sections/as4-introduction.tex)と[一次資料比較](../literature/CURRENT_COMPARISONS.md)を参照する。

## 4. 終端の内部を支配する幾何

### CY層：交換子空間と対称二次式系

\[
c(A)=\dim(R\cap\Lambda^2V),\qquad
U=\pi_{\operatorname{Sym}^2V}(R),\qquad \dim U=6-c(A)
\]

は、純交換子として書ける関係と、その補いとなる対称二次式系を分ける。CYトップの対称・対称ブロックを \(SS\)、その階数を \(r\) とすると

\[
6-2c\le r\le6-c.
\]

これはブロック行列の階数からの制約である。\(SS=0\) なら \(c\ge3\) であり、逆向きには低次元二次式系とVeronese例外の排除を用いる。[階数制約](../proofs/CY_COMMUTATOR_SYMMETRIC_RANK_BOUND.tex)・[CY全被覆](../proofs/CY_COMPLETE.tex)

| 交換子層 | 構造と証明の入口 |
| --- | --- |
| \(c=6,5\) | 可換多項式環と二つの \(c=5\) 型。大交換子の構造定理を使う。 |
| \(c=4\) | \(\delta(a)=0,\ \delta(b)=H_c,\ \delta(c)=-H_b\) というHamiltonian導分によるOre拡大。[構造と同型](../proofs/CY_FOUR_COMMUTATORS.tex) |
| \(c=3\) | 最大等方の \(\alpha,\beta\) 型と、外積対の制限階数1・2・3の五型。体積係数が非零なら \(\alpha,\beta\) だけになる。[五型と二認識定理](../proofs/CY_THREE_COMMUTATORS_REDUCTION.tex) |
| \(c=2\) | 対称射影の七候補を巡回条件と組み合わせ、三つの正則射影型へ帰着する。[全被覆](../proofs/CY_COMPLETE.tex) |
| \(c=1\) | \(r=4,5\) が必要。階数5は全排除、階数4は16の標識付き射影で記述する。[全被覆](../proofs/CY_COMPLETE.tex) |
| \(c=0\) | \(r=6\)。六二次式による \(\mathbb P^3\dashrightarrow\mathbb P^5\) の像を使い、最終的に \(CI(2,2)\) の七射影型で記述する。[像への帰着](../proofs/CY_ZERO_COMMUTATORS_IMAGE_REDUCTION.tex)・[七型](../proofs/CY_ZERO_COMMUTATORS_CI22_COMPLETE.tex) |

最後の \(CI(2,2)\) は対称射影 \(U\) が定める有理写像の**像の閉包**である。点スキームや非可換 \(\operatorname{Proj}\) そのものと同一視しない。像への帰着だけでは \(CI(2,3)\)、\(CI(2,4)\) も候補であり、その後の排除が[CY全被覆](../proofs/CY_COMPLETE.tex)の入力となる。

次の三構成は多くの表を統一するが、全終端を尽くすものではない。

1. **発散零二次導分。** \(\delta=P\partial_a+Q\partial_b+S\partial_c\)、\(P_a+Q_b+S_c=0\) による \(k[a,b,c][u;\delta]\) は、十五次元の全係数でCY対象を与える。\(c=6-\dim\langle P,Q,S\rangle\) であり、\(c\ge4\) と \(c=3\) の \(\beta\) 型を尽くす。三変数の発散零導分全体を、固定した二変数のHamiltonian表示と同一視しない。
2. **三次式による中心拡大。** \(a\) を中心的とし、\(\gamma[b,c]=H_d,\ \gamma[c,d]=H_b,\ \gamma[d,b]=H_c\)、\(H\in k[a,b,c,d]_3/(ka^3)\) とする。偏微分の独立性に加え、\(a=0\) の三次ポテンシャルの収縮階数3と四次関係行列の階数66が許容条件である。\(\gamma=0\) を含む \(\alpha\) 型を扱う。
3. **Clifford–Ore型。** 共通式 (CO0), (CO) は位数四・八・十六の複数の終端を含む。一般係数域と、終端として選ぶ係数を区別する。\(e=0\) のOre拡大と、\(e\ne0\) の正規一次拡大による十分性も分ける。

正確な式と全仮定は[終端族の共通表示](../proofs/TERMINAL_FAMILY_PRESENTATIONS.tex)にある。

**交換子次元はtwist不変ではない。** 可換多項式環を \(H=\operatorname{diag}(1,1,-1,-1)\) で右twistすると、同符号の二組は可換、異符号の四組は反可換となる。各二文字支持が独立なので \(c=6\) から \(c=2\) へ変わる。一方 \(\operatorname{hdet}(H)=\det H=1\)、\(H^4=I\) より中山は依然恒等である。この直接計算例からも、七つのCY交換子層をtwist類と読み替えられない。新しい構成や新規性の主張とはしない。

### 負恒等層：中山とは別の補助作用素

中山 \(\nu=-I\) の層では、四次トップの反転奇成分からスカラー加法を除いて作用素 \(T\) が定まる。交代行列上の写像の階数を

\[
m=\operatorname{rank}(K\longmapsto TK-KT^{\mathsf T})
\]

と置く。Jordanブロックの大きさを \(l_{\lambda,a}\) とすると

\[
m=6-\sum_\lambda\sum_{a<b}\min(l_{\lambda,a},l_{\lambda,b}),
\qquad m\le6-c.
\]

ここで分類するJordan型は **\(T\) の型**であり、既に \(-I\) と固定した中山の型ではない。\(m=0,3,4,5,6\) の14ブロック型と交換子次元により有限の分岐が得られる。[負恒等の全終端表](../proofs/SCALAR_MINUS_TERMINAL_COVER.tex)

\(\nu=\pm iI\) の層と第一形式のPfaffian降下は、[Q詳論](../../papers/as4-scalar-quarter.tex)と[F詳論](../../papers/finite_cubic_pfaffian_ja.tex)が担う。CY層の幾何や十分性を、そのまま異なる中山の層へ移さない。

## 5. 全閉係数での正則性が分類の核心である

必要条件の有限列挙や低次数の数値一致は、全次数の解消の完全性を代替しない。

| 使う仕組み | 確認する仮定・境界 |
| --- | --- |
| 三生成元巡回ポテンシャルの有限四次判定 | 非退化な三収縮と \(\dim B_4=15\)。特別な三生成元の既知分類を使う判定である。 |
| 正規一次元拡大 | 商のKoszul/AS正則性、一次までの左右正則性、三次交差空間の持上げ。中心元の存在だけでは足りない。 |
| 正規正則列・中心商 | 正規性と非零因子性を別に証明する。中心元を先に正則と仮定しない。 |
| Koszul filtration | 全許容係数でのcolon等式と生成空間。二対合補題ではFrobenius・中山の仮定を外せるが、六つの全次数colonと完全な交差対合を確認する。ideal族の有限性は不要である。 |
| 融合積 | 通常融合積の存在と正則性を導く自由性を区別する。三対一の三次二族・負三重四次五行はAS3因子と左右階数二自由性から統一できる。非共有二平方の有限チャートでは \(p=0\) に通常融合積がなく、\(p\ne0\) の全二超平面融合積は両因子・両側で非平坦である。 |
| PBW・Ore表示 | 全重なり、自己同型・導分の関係保存。全対象にこの表示の存在を仮定しない。 |

負恒等・四単根の全六辺十二矢では、ある平坦点は次数五まで所定の次元を持つが、次数六の次元は84でなく86となる。[導関数一致曲線](../proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_RANK_ONE_CONIC.tex)・[全十二矢の排除](../proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_COMPLETE.tex)。これは低次数の一致だけで正則性を判定できない具体的障害である。

有限計算を一般閉点へ移すときは、局所化した係数環、飽和、分母、特殊化で保たれる階数の向き、チャートの被覆を明記する。関数体での除外や有限個のスペクトルの成功を全係数の結果にしない。

### 二対合Koszul判定に本当に必要な入力

[二対合補題](../proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex)（`lem:two-perfect-pencils-Koszul`）は、次数一生成の連結代数 \(E\)、\(H_E(z)=(1+z)^4\) に対する判定である。\(0\ne v_\pm\in E_1\)、\(e_\pm,a_\pm\in E_1\) を取り、\(J_\pm=Ev_\pm\)、\(P_\pm=J_\pm+Ee_\pm\)、\(Q_\pm=J_\pm+Ea_\pm\) と置き、

\[
\begin{gathered}
(0:v_\pm)=J_\pm,\\
(J_+:e_+)=Q_+,\quad (J_+:a_+)=P_-,\qquad
(J_-:e_-)=Q_-,\quad (J_-:a_-)=P_+
\end{gathered}
\]

という六つの**全次数**左colon等式を確認する。さらに \(V_\pm=(P_\pm)_1\)、\(E_1=V_+\oplus V_-\) とし、\((P_\pm)_2\) を消す非零汎関数から得る積の双線形形式が、右核 \(V_\pm\)、左核 \(V_\mp\) と完全な交差対合 \(V_\pm\otimes V_\mp\to k\) を持つことが入力である。

四平面のHilbert級数はcolonの循環から、超平面のcolonは包含と各次数の次元一致から得られる。従って、このKoszul判定にはFrobenius性、中山のスカラー性、超平面colonの有限周期を仮定しない。無限のideal族を許す一般判定はPiontkovskiのDefinition 4・Proposition 2.1にあり、Tor次数と一次生成元数の二重帰納である。今回の補題で担うのは、上記の有限入力からそのideal族を構成する含意である。

六つの全次数colonと二つの完全対合は、具体的な係数族ごとに確認する必要がある。一次部分の零積や二対合の存在だけでは適用できない。また、元の六関係代数 \(A\) のAS正則性へ進む際には、\(E\) の有限Frobenius性と \(A\simeq E^!\) を別に確認する。この十分性の入力を、分類対象から既知の必要条件として逆用しない。

### QからFへ渡す線形核と正則種点

Fが使うQ側の入力は、次の二つに分けて再開できる。

| 入力 | 独立に証明する内容と範囲 |
| --- | --- |
| [全域巡回核](../proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex)（`prop:quarter-balanced-split-cyclic-kernel`） | 各多項式係数環上で巡回核は階数12の自由直和因子となり、任意の可換係数拡大と核が可換する。パラメータを反転せず、基底変換の平坦性も仮定しない。これは巡回条件の線形代数であり、AS性を使わない。 |
| [独立正則種点](../proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_BINARY_ZERO_COMPLETE.tex)（`lem:quarter-balanced-independent-seed`） | \(Q=b^2+c^2\) の明示六関係から元の二次双対の次元列 \((1,4,6,4,1,0)\)、apolar代数との一致、Frobenius対合、11非零idealの全colonを確認し、一点のAS正則性を得る。候補全消去・Pfaffian所属証人・Fの結果に依存しない。 |

核の分裂は、\(R_1=\mathbb Q[x,y,u,w]\)、\(R_2=\mathbb Q[x,y]\) に \(i\) を添加した二つの係数環上で、有理係数へ分離した巡回行列を定数ピボットと行列式1の行操作で単位ブロックと零ブロックへ移すことによる。判別式零でもこの線形主張は保たれるが、二被約基点の幾何分類へその値を加えるという意味ではない。Fの全閉係数では、\(t\ne0\) に対して \(Q/t\) の第一チャート、\(t=0\) に対して第二チャートを使う。この二つの閉点の記述から、\(t=0\) をまたぐ任意の非被約係数環上の一つの基底は主張しない。

種点の補助環 \(S\) は \(K_0=\mathbb Q(i,\sqrt5,\sqrt7)\) 上の二次有限étale環である。行列式のnorm非零により必要な小行列式は単元となる。\(S\) が体ならその体上で、分裂するなら各体因子上で濾過判定を適用し、Koszul性は忠実平坦なTor基底変換で降下する。[独立検証器](../../code/verify_scalar_quarter_independent_seed.py)は元の六関係から構成し、外部assetや候補分類のverifierを起動しない。固定射影の唯一同型類と自己同型群には、これとは別に候補被覆とnormalizerの作用を用いる。独立種点の切り出しは、必要な存在証明の依存を減らすものである。

## 6. 再利用する構造と現行証明への入口

### 三対一の三次・四次終端をまとめる階数二融合積

[スペクトル詳論の共通構成](../../papers/sections/spectra-opening.tex)は、次の全係数域を一つの左右階数二融合積定理へ帰着する。

| 族 | 覆った全係数域 | 証明のラベル |
| --- | --- | --- |
| 原始四乗根・三次トップ第一族 | \(h=\pm1,\pm i\)、全 \(v\in k\)。\(v=0\) を含む。 | `prop:as4-quarter-cubic-amalgam` |
| 原始四乗根・三次トップ第二族 | \(n=\alpha^2+i\delta^2\ne0\) の全域、スカラー \(H=hI\), \(h^2=-i\) の両根と反対角 \(H\)。 | `prop:as4-quarter-cubic-second-amalgam` |
| 三重負・単純正・四次トップ | 表(QH2)の五行、全 \(a,d,l\)、\(m\ne0\) と元の \(h,p\) 条件。第二行の \(1+m^2=0\)、第五行の全 \(d\) を含む。 | `prop:as4-negative-quartic-amalgam` |

共通する構成は、量子平面 \(P\) の上に次数二の元を加えた \(B=P[T;\omega]\) と、三生成元の因子 \(C,D\) を用いる \(A=C*_B D\) である。\(B,C,D\) は三次元AS正則、Gorenstein指数はそれぞれ \(4,3,3\)。両因子は共通底上で左右とも \((1,t)\)、\((1,z)\) を自由基底に持つ。

証明の順序は、三次元因子の正則性を量子多項式環へのtwist、または非零平方を含まない対称三関係から独立に示す → 接合元の正規性と左右の生成性を示す → Hilbert級数比較で埋込みと自由性を得る → 階数二融合積定理を適用する、である。既存のAS4十分性を因子の正則性へ逆用しない。第一族の \(h^2=1\) では \(yz-zy+vx^2\)、\(h^2=-1\) では \(yz+zy-vy^2\) が接合元の非零倍となる。第二族では \(a=\alpha x+\delta y\)、\(b=-i\delta x+\alpha y\) に対する \(ibz-zb\) を用いる。

[記号検算](../../code/verify_semisimple_hyperplane_amalgams.py)は元トップと六関係の一致、全チャートで非零な小行列式、対称化、27の接合元交換恒等式を再生する。全次数の自由性とAS正則性は本文の証明に依存する。これは既知の分類族の十分性を統一する構造的結果であり、新しい分類対象の追加ではない。

### 二次双対による通常の二超平面融合積の認識

一般の二次代数 \(A=T(V)/(R)\)、\(\dim V=4\) で、独立な \(\alpha,\beta\in(A^!)_1\) に対して
\[
L=\ker\alpha,\quad M=\ker\beta,\quad S=L\cap M,\qquad
C=\langle L\rangle_A,\quad D=\langle M\rangle_A
\]
と置く。[主論文の認識命題](../../papers/sections/as4-consequences.tex)（`prop:as4-two-hyperplane-pushout-converse`）は
\[
\alpha\beta=\beta\alpha=0
\quad\Longleftrightarrow\quad R\subset L^{\otimes2}+M^{\otimes2}
\quad\Longleftrightarrow\quad
A\simeq C*_B D\ \text{となる}\ S\subset B\subset C\cap D\ \text{が存在する}
\]
を与える。\(B=C\cap D\) を選べ、より小さく \(S\) と
\[
g=\dim R-\dim(R\cap L^{\otimes2})-\dim(R\cap M^{\otimes2})
  +\dim(R\cap S^{\otimes2})
\]
個の次数二の元で生成する共通部分代数を選ぶこともできる。\(g\) はこの固定した二因子に必要な追加二次生成元の最小数である。\(g=0\) は底を \(S\) だけで生成できる条件となる。

これは元代数の二次性と関係空間の線形代数からの認識である。因子のAS正則性、共通底上の自由性・平坦性は別の主張であり、相互零積だけからは従わない。

### 非共有二平方：通常融合積の全対と全ての共通底での非平坦性

[非共有二平方の有限チャート](../proofs/CY_ONE_COMMUTATOR_TWO_SQUARES_FINITE_REGULAR.tex)では
\[
p=Av-2,\qquad t=8v\ne0,\qquad
F_-=p(t-1)^2+2,\quad F_+=p(t+1)^2+2
\]
とし、正則域は \(F_-F_+\ne0\) である。零idealを含む13 ideal・12 colonと、\(t=\pm1\) でも有効な単元行結合による全正則性の証明を保持する。

元の生成元 \((a,b,c,d)\) の双対基底を使うと、独立な相互零積対は、各元の倍率と交換を除いて
\[
\ell_\pm(s)=a^*+8s b^*\pm(c^*-8s^{-1}d^*),\qquad
P_{p,t}(s)=pt(s^2+1)+\bigl[p(t^2+1)+2\bigr]s=0
\]
で**全て**与えられる。[全対分類](../../papers/sections/as4-consequences.tex)（`prop:as4-two-squares-mutual-zero-classification`）。

- \(p=0\) では \(P=2s\) なので独立対はなく、通常の二超平面融合積も存在しない。代数自体は全 \(t\ne0\) で正則である。
- \(p\ne0\) では正則域の二根は非零・相異なり、互いに逆数である。独立な非順序対は正確に二組あり、それぞれ通常融合積を与える。
- 各対の超平面から生成する実部分代数は \(\dim C_2=\dim D_2=8\) かつ \(C_2=D_2\subset A_2\) を満たす。共通一次部分の二次語は四次元で、追加二次生成元の最小数は \(g=6-1-1+0=4\)。因子の高次関係がないという主張ではない。

さらに、自然な \(C*_BD\to A\) が同型となる**任意の**次数付き共通底 \(S\subset B\subset C\cap D\) について
\[
B_1=S,\quad B_2=C_2=D_2,\quad \dim B_1=2,\quad\dim B_2=8,
\]
\[
\dim_k\operatorname{Tor}_1^B(k,C)_2
=\dim_k\operatorname{Tor}_1^B(C,k)_2
=\dim_k\operatorname{Tor}_1^B(k,D)_2
=\dim_k\operatorname{Tor}_1^B(D,k)_2=2.
\]
[非平坦性の系](../../papers/sections/as4-consequences.tex)（`cor:as4-two-squares-amalgam-nonflat`）を参照する。これは因子の有限生成性やAS性を仮定せず、次数零・一・二の最小自由被覆から従う。従って \(p\ne0\) で底を大きく選び直しても左右自由性・平坦性は回復しない。\(p=0\) の不存在と合わせ、有限チャートの全正則域に三次元AS因子の左右階数二構成は適用できない。

二つの非順序対を選ぶ補助空間は \(P_{p,t}(s)=0\) による有限étale二重被覆であり、対合は \(s\mapsto s^{-1}\)、判別式は \(F_-F_+\) である。\(t\ne0\) を固定して \(p\to0\) とすると根は \(s\to0,\infty\) に分かれ、射影的な対はそれぞれ \(([d^*],[d^*])\)、\(([b^*],[b^*])\) へ退化する。貼合せを指定する超平面が一致する現象であり、AS正則性の退化ではない。

以上は \(t=\pm1\) を含む有限チャートの結果である。無限遠チャートはこの認識・非平坦性の検査対象に含めず、新規性も未確認とする。次の簡素化では、通常融合積の自由性をさらに探すのでなく、既存の13 idealを支える右零化イデアルの四周期と全colonの構成へ進む。

### 二対二符号対合の可逆鉛筆

[可逆鉛筆の候補表示](../proofs/SEMISIMPLE_DIRECT345_MIXED_RANK_TWO_PENCILS.tex)の割線パラメータを \((\kappa,a)\)、接線を \(b\) と書く。

\[
\begin{aligned}
U_{\rm sec}&=\{(\kappa,a):\kappa(\kappa+1)(2(\kappa+1)a^2+\kappa)\ne0\},\\
U_{\rm tan}&=\{b:b(2b^2+1)\ne0\}.
\end{aligned}
\]

割線では \(B=(\kappa+1)a\)、\(c^2=(2\kappa+1)(2a^2-1/(\kappa+1))\) であり、二つの平方根は同型である。接線では \(H=\operatorname{diag}(-1,1)\)、\(A=(b^2+1)/(2b)\)、\(c=0\)。これは候補の座標であり、全許容域と同一視しない。接線の \(b=\pm1\) は次数五で排除され、残る閉点には23行の非座標filtrationが働く。[接線の十分性](../proofs/SEMISIMPLE_DIRECT349_TANGENT_FILTRATION.tex)・[割線全域](../proofs/SEMISIMPLE_DIRECT345_SECANT_SURFACE.tex)

### 負恒等・階数三の中心構造

零交換子・混合階数三の半単純型で、双対中心一次線の平方が非零の部分には

\[
vx+xv=a[y,z],\qquad vy+yv=b[z,x],\qquad vz+zv=c[x,y]
\]

と非零の二次中心元 \(Z=v^2-bcx^2-cay^2-abz^2\)、三生成元核がある。[四元数中心](../proofs/SCALAR_MINUS_ZERO_RANK_THREE_QUATERNION_CENTER.tex)・[三元核](../proofs/SCALAR_MINUS_ZERO_RANK_THREE_SEMISIMPLE_TERNARY_CORE.tex)。同稿の \(B=F/(M,q)\) が三次元二次Koszul AS正則であれば、真正性は (SR3-2) の二条件と同値で、第一条件の確認後には導分安定性が従う。商の正則性を省略しない。

(SR3-1) の一平方方向では[交差積型](../proofs/SCALAR_MINUS_ZERO_RANK_THREE_CROSSED_PENCIL.tex)と[接線型](../proofs/SCALAR_MINUS_ZERO_RANK_THREE_TANGENT_PENCIL.tex)が排除される。水平平方方向0〜3を含む全体は後者の被覆系から辿れる。

一交換子・混合階数三の半単純星型では対称射影は \(t\odot L+D\)、\(D\subset\operatorname{Sym}^2L\oplus kt^2\)、\(\dim D=2\) と書ける。\(kt^2\subset D\) は[平方鉛筆](../proofs/SCALAR_MINUS_ONE_ODD_STAR_SQUARE_PENCIL.tex)、\(D\subset\operatorname{Sym}^2L\) は[水平鉛筆](../proofs/SCALAR_MINUS_ONE_ODD_STAR_HORIZONTAL_COMPLETE.tex)、その他は非水平graph束である。結合階数・水平鉛筆・束係数による全分岐、各閉点の正則性、同型と群への入口は[対角表と全被覆](../proofs/SCALAR_MINUS_ONE_ODD_STAR_GRAPH_DIAGONAL_NONZERO.tex)である。零結合・平方結合・非平方結合・対角および反対角の各係数域は、その証明の具体的な依存先から取り出す。

冪零型は \(Tq=x,\ Tx=Ty=Tz=0\)、混合像は \(I=x\odot\ker T\) である。[縦平方と射影階数](../proofs/SCALAR_MINUS_ONE_ODD_NIL_FLAG_VERTICAL.tex)、[横断性と可逆性](../proofs/SCALAR_MINUS_ONE_ODD_NIL_FLAG_PAIRING.tex)、[全正則表示](../proofs/SCALAR_MINUS_ONE_ODD_NIL_FLAG_COMPLETE.tex)により六関係へ移り、融合積で十分性を得る。次数一の正規性候補は \(R+xV=R+Vx\) という行列条件で診断できるが、商の正則性・非零因子性は別である。

### 負恒等・零交換子・階数五

この層の全対象被覆、全特殊係数の正則性、同型と群は原稿にあり、途中の候補域を未解決キューへ戻さない。各族の詳細を次の統合証明から取り出す。

| 構造 | 現行の証明と再利用できる内容 |
| --- | --- |
| 単固有値 \((3,1)\) 型 | [全分類](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_NIL_THREE.tex)。五つの射影から一つが残り、全係数の融合積と対角群を与える。 |
| \(J_2(\lambda)\oplus[\lambda]\oplus[\mu]\) | [十三表](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_XP.tex)、[四空表](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_EMPTY.tex)、[三線型表](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_LINEAR.tex)。残る二次二表は次行へ進む。 |
| 二次二表の全境界 | [自己対合零](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_BOUNDARY_FINAL.tex)、[非零自己対合・交差対合零](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_AXIS_FINAL.tex)、[\(ut\ne0,j=0\)](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_OPEN_ZERO_J.tex)、[一平方](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_OPEN_SINGLE_SQUARE.tex)、[両平方と全層被覆](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_MIXED_QUADRATIC_OPEN_TWO_SQUARES.tex)。最後の曲線では四つの指数成長点を除く。 |
| 重複固有面とJordan補面 | [補面内の型](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_PURE.tex)、[固有面だけの第六形式](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_U_ONLY.tex)、[Jordan補面](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_JORDAN_FINAL.tex)、[偶次数等方二族と十九表被覆](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_EVEN_ISOTROPIC_FINAL.tex)。一般化Weyl表示・中心平方・正規正則列を比較する入口である。 |
| 半単純補面の二・三混合成分 | [対角二成分](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_DIAGONAL_REGULAR.tex)、[三成分の負一比](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_THREE_KOSZUL.tex)、[原始四乗根](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_COMPLEMENT_THREE_FOURTH_REGULAR.tex)、[一般比と四成長点](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_THREE_GENERIC_REGULAR.tex)。 |
| 四成分・自己対合零 | [負一比](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_ZERO_OPPOSITE.tex)、[全係数の同型作用](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_ZERO_CROSS.tex)、[全比の二次式判定](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_ZERO_GENERIC.tex)。一平方零・等平方・四乗根・重根も最後の被覆に含む。 |
| 四成分・自己対合非零・交差対合零 | [混合比の制約](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_NONZERO_SELF_ZERO_CROSS.tex)、[混合比正一の指数成長](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_EQUAL_MIXED_GROWTH.tex)、[負一固有値比](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_NEGATIVE_MIXED_OPPOSITE.tex)、[非共鳴曲線と全分岐](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_NEGATIVE_MIXED_REGULAR.tex)。原始内部係数・例外面・二交換も各依存先に保持される。 |
| 四成分・両対合非零 | [混合比負一の排除](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_NEGATIVE.tex)、[釣合い \(tu=k+1\) の必要性](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_UNBALANCED_FINAL.tex)、[負一比の全直線](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_OPPOSITE.tex)、[原始四乗根の共鳴面](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_SURFACE.tex)、[二つの例外射影](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_POLES.tex)、[全通常射影](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_ALL_ORDINARY.tex)。通常射影の正則域は二一次式と一二次式の非消滅である。 |

曲線を束ねる幾何も再利用できる。[傾き曲線の二重被覆](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_TWO_SQUARES_COVER.tex)は、種数三・種数一・二有理成分への全特殊分岐と、係数の符号反転による反対代数を記す。[有理基底](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_RATIONAL_BASE.tex)では零積対を順序付ける平方根が滑らかな種数一曲線を与え、[楕円被覆の成長二次式](../proofs/SCALAR_MINUS_ZERO_RANK_FIVE_FOUR_BOTH_BALANCED_ELLIPTIC_FLAGS.tex)では重根・零・無限遠・成長点の衝突とLaurent両端の階数一が記録される。これだけで全閉点の十分性が従うとはせず、全通常射影の定理を併用する。

構造認識 [EX339](../proofs/SCALAR_MINUS_EX339_RANK_FIVE_EIGENLINE.tex)、[EX341](../proofs/SCALAR_MINUS_EX341_FOUR_POINT_GRAPH.tex)、[EX344](../proofs/SCALAR_MINUS_EX344_CENTRAL_BINARY_RANK_FIVE.tex)、[EX345](../proofs/SCALAR_MINUS_EX345_RANK_FIVE_WEYL.tex)、[EX346](../proofs/SCALAR_MINUS_EX346_JORDAN_WEYL.tex)を共通化するときは、\(cU=0\)、純積空間の和の次元二、\(\operatorname{tr}(c^2)\operatorname{tr}(czw)\ne0\) 等の適用条件を保持する。同じ中心二次式・正規正則列を共有する部分から比較し、Weyl表示を持たない部分へ無条件に延長しない。一交換子の定理を零交換子へ転用しない。

### 四単根：支持表を支える四つの一致型

負恒等・零交換子・混合階数六の四単根では、巡回語の生係数を \(u_{ij}=\Phi(x_ix_jx_ix_j)\)、三文字項を \(t\) と略記する。\(t=0\) は[符号不変部分](../proofs/SCALAR_MINUS_ZERO_SIMPLE_PARITY.tex)、\(u=0\) と相補固有値対和の非一致は[二文字項零の認識](../proofs/SCALAR_MINUS_ZERO_SIMPLE_NO_BINARY.tex)が扱う。全体は[負恒等終端表](../proofs/SCALAR_MINUS_TERMINAL_COVER.tex)に接合されている。

相異なる根 \(\lambda_i\) を持つ \(p(X)=\prod_i(X-\lambda_i)\) に対して
\[
a_i=p'(\lambda_i),\qquad
F_i=(\Phi(x_ix_jx_ix_k))_{j,k\ne i}
\]
とする。固有基底の体積を一に規格化し、\(\Delta=\prod_{i<j}(\lambda_i-\lambda_j)\)、\(G\) を六つの対称積 \(s_{ij}=x_ix_j+x_jx_i\) のGram行列とする。[PARENT_DISCRIMINANTS](../proofs/SCALAR_MINUS_ZERO_CYCLIC_PARENT_DISCRIMINANTS.tex) の恒等式は
\[
\det F_i\left(\det G-\frac{4^6\Delta^2}{a_i^2}\right)=0,\qquad
\sum_i\frac{\lambda_i^j}{a_i}=0\quad(j=0,1,2).
\]
ここから、四つの \(a_i^2\) の一致分割は次の四種類に限られる。
これはスペクトルの同型類が四つだけという主張ではない。

| 一致分割 | 固有値配置の意味 | 退化する \(F_i\) の保証数 |
| --- | --- | --- |
| \(1+1+1+1\) | 四つの導関数平方が相異なる | 少なくとも三 |
| \(2+1+1\) | 一対のみ一致し、その一対は \(a_i=a_j\) | 少なくとも二 |
| \(2+2\) | 四点が中心対称 | 少なくとも二 |
| \(3+1\) | 平行移動後 \(p(X)=X(X^3-c)\)、\(c\ne0\) | 少なくとも一 |

**補助観察の証明。**
全ての \(a_i^2\) が等しいとすると、留数の零次恒等式で符号は二対二に分かれる。
一次・二次恒等式で両対の和と積が一致し、四根相異に反する。
二対二の一致で平方値が異なる場合、零次恒等式から各対内で符号が逆になり、一次・二次恒等式を組み合わせて二対の固有値和が一致する。
逆に中心を零へ移した根 \(\{\pm r,\pm s\}\) では \(p'\) が奇関数なので二対二になる。
一対だけ一致する場合に \(a_i=-a_j\) なら
\((\lambda_i-\lambda_k)(\lambda_i-\lambda_l)=(\lambda_j-\lambda_k)(\lambda_j-\lambda_l)\)
から相補対和が一致し、二対二になるので、この場合の符号は同じである。
三対一なら三つの符号が混ざると全平方値が一致するため、三つは同じ値 \(a\)、第四は \(-a/3\)。
第四の根を \(r\) とすると \(p'-a=4p/(X-r)\)。
\(r=0\) に平行移動して係数比較すると \(p=X^4-cX\)、\(c\ne0\) を得る。逆も直接従う。
最後に行列式恒等式により、非退化な \(F_i\) は一つの平方一致類にしか属せず、表の個数が従う。

退化する \(F_i\) は既存命題の親関係を与えるが、その相手は固有線とは限らず、片側積零も許される。
したがって親の存在だけでAS十分性を結論しない。
証明簡素化の候補は、複数の親の整合性から
[CYCLIC_MIXED](../proofs/SCALAR_MINUS_ZERO_CYCLIC_MIXED.tex) の binary-filtered 定理の仮定、
既知Ore支持、または明示的な例外集合への被覆を共通に導くことである。現行の全係数分類は後述の支持別定理にある。
binary-filtered 定理では二本の固有線、両積の非零比例、指定された二つの四次係数の非零をそれぞれ確かめる。
中心対称因子を最初に逆にして境界を失わない。

\(t\ne0\) の支持は文字置換で一つの選んだ係数を非零にできるので、そのchartから始める。
固有値はアフィン変換で \((0,1,z,w)\) とし、相異条件を保持する。
係数の規格化はトップ倍率・生成元倍率の作用を同時に追って行い、固定した数値スペクトルを増やすことを既定にしない。

この枝の通常同型・全群・非恒等単冪なしは、既に
prop:scalar-minus-zero-cyclic-eigenpoints の整数格子と有限置換の判定が全候補に対して与えている。
そこを各支持で計算し直す必要はない。


支持と全特殊係数の主要参照は、[三辺以下](../proofs/SCALAR_MINUS_ZERO_SIMPLE_THREE_BINARY_COMPLETE.tex)、[二周期の二同型類](../proofs/SCALAR_MINUS_ZERO_SIMPLE_FOUR_BINARY_PAIRED_CYCLES.tex)、[中心対称全域](../proofs/SCALAR_MINUS_ZERO_SIMPLE_CENTERED_COMPLETE.tex)、[四辺全域](../proofs/SCALAR_MINUS_ZERO_SIMPLE_FOUR_BINARY_PROJECTION.tex)、[五辺全排除](../proofs/SCALAR_MINUS_ZERO_SIMPLE_FIVE_BINARY_COMPLETE.tex)、[六辺十矢](../proofs/SCALAR_MINUS_ZERO_SIMPLE_TEN_COMPLETE.tex)、[十一矢](../proofs/SCALAR_MINUS_ZERO_SIMPLE_ELEVEN_COMPLETE.tex)、[十二矢](../proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_COMPLETE.tex)である。

候補支持の数と正則代数の数は異なる。四辺の支持列挙では中心対称398代表（マスク15・30・39・45で145・48・119・86）、非中心対称128代表（マスク15・30で80・48）があるが、平坦化と正則性を課す前の数である。[支持列挙](../proofs/SCALAR_MINUS_ZERO_SIMPLE_FOUR_BINARY_SUPPORTS.tex)

二周期が二つ現れる部分では、二つの固有二平面内の純関係が両係数非零の二項式で、四混合関係から逆順四語を解けるとき、三次元数20が重なりを解消する。循環四次形式の縮約階数も確認して正則性を得る。[二周期の証明](../proofs/SCALAR_MINUS_ZERO_SIMPLE_FOUR_BINARY_PAIRED_CYCLES.tex)

稠密支持では、[有限スペクトルへの帰着](../proofs/SCALAR_MINUS_ZERO_SIMPLE_DENSE_SPECTRAL_REDUCTION.tex)、[特異な星による復元](../proofs/SCALAR_MINUS_ZERO_SIMPLE_SINGULAR_STARS.tex)、[十二矢の重心排除](../proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_CENTROID_COMPLETE.tex)、[可逆な星の個数制約](../proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_TWO_INVERTIBLE.tex)、[階数一の星の必要性](../proofs/SCALAR_MINUS_ZERO_SIMPLE_TWELVE_RANK_ONE_REQUIRED.tex)が再利用できる。最終的な全十二矢は二つの四次ファイバーに帰着し、次数六の次元86によって排除される。一般スペクトルの排除や終結式だけを、この最終結論の代用にしない。

## 7. 同型と復元を一つの有限問題に戻す

最終的に得た二つの関係六平面を \(R,R'\in\operatorname{Mat}_{16,6}(k)\)、\(R'\) の零化行列を \(D_{R'}\in\operatorname{Mat}_{10,16}(k)\) とする。
制約のない四行四列の行列 \(X\) と一変数 \(z\) について
\[
J(R,R')=
\bigl(\operatorname{entries}D_{R'}(X\otimes X)R,\ z\det X-1\bigr).
\tag{I}
\]
二次表示の次数付き同型が存在することと \(J(R,R')\ne(1)\) は同値である。
可逆な \(X\) による関係六平面の包含が等号になることと零点定理だけによる。
17変数・61生成元以下の可換イデアルで、異なる基底族・異なるtwist表示も直接比較できる。
同一点では零点全体が全次数付き自己同型群を与える。

これは [FINITE_UNIPOTENT_ATLAS](../proofs/FINITE_UNIPOTENT_ATLAS.tex) の (UA4) の関係保存部分である。
既存 [quadratic_unipotent_atlas.py](../../code/quadratic_unipotent_atlas.py) の
query(R, eye(4), R_prime, eye(4), domain=F) を使える。
この呼出しはAS正則性を検査しない。先にその十分性を確定した表示だけに適用する。
一般の代数閉体では (I) は有限の数学的条件であり、実行可能な判定には厳密四則・零判定が可能な入力係数を含む係数体 \(F\subset k\) を指定する。
関数体で一度比較した結果を特殊値の全比較としない。
Bell–Zhangによる非次数付き同型の**存在**と、任意の非次数付き自己同型の群の計算も区別する。

### 復元自己同型を係数として保持する

[UNIPOTENT_UNTWIST](../proofs/UNIPOTENT_UNTWIST.tex) の標準帰着、有限位数参照への帰着、各段の標識は被覆の根拠として保持する。
ただし復元に使う自己同型そのものを係数として残し、最後に (I) で同一視すれば、途中の全軌道の明示表を先に作る必要はない。

任意の次数付き自己同型 \(H\) で右twistすると
\[
D_R(H\otimes H)R=0,\quad u\det H-1=0,\qquad
R_{\rm new}=(I\otimes H^{-1})R,\quad
D_{\rm new}=D_R(I\otimes H).
\]
指定された二次Koszul AS枠でtwistは正則性を保つ。
実際、次数付き加群のtwist同値は線型解消を保ち、元の二次双対を \(E\)、通常の双対写像を \(H^*\) とすると、新しい二次双対は \(E^{(H^*)^{-1}}\) となる。
相補次数のFrobenius対合は、次数 \(i\) の左因子に対して右因子を \(((H^*)^{-1})^i\) で変えるだけなので完全性を保つ。
この保存には元代数のnoetherian性や \(H\) の単冪性を使わない。


有限係数表示と基底変換の像の有限和から、対象の関係平面は \(\operatorname{Gr}(6,16)\) の \(\mathrm{GL}_4\) 不変可構成集合をなす。[可構成性の証明](../../papers/sections/as4-consequences.tex)。これは \(k\) 点の対象と全同型の記述であり、粗モジュライ空間・任意基底上の平坦族・全成分の決定は別である。所属判定の補助変数の数を、二つの固定表示の同型判定における17変数と混同しない。

## 8. 現在の概念的簡素化の課題

分類用キューの完了は維持し、次の作業を公表準備・証明改善として行う。必要な全証明、固定参照、計算資産、927登録検証を保持する。

1. **非共有二平方の四周期から全colonを概念化する。** [有限チャートの現行証明](../proofs/CY_ONE_COMMUTATOR_TWO_SQUARES_FINITE_REGULAR.tex)の右零化イデアル \((0:\alpha)=I_u\)、\((0:u)=I_\chi\)、\((0:\chi)=I_w\)、\((0:w)=I_\alpha\) を出発点とし、13 ideal・12 colonを生成する共通の十分条件を抽出する。全次数等式、対合、Hilbert次元の入力を保ち、\(p=0\) と \(t=\pm1\) も含める。一次零積だけでKoszul性を結論せず、元の全係数証明を残す。
2. **完成した構成の適用範囲を原稿間で揃える。** 三次第一族の全 \(h,v\)、第二族の全非等方係数、負三重四次五行は共通の階数二融合積に統合済みである。通常融合積の認識と非共有二平方の非平坦性を併記し、新しい十分性が覆う範囲と覆わない範囲を明記する。無限遠チャートについては未検査のまま区別する。
3. **他の局所依存を必要に応じて点検する。** Fが使う交換子層への境界同定等、具体的な未確認含意を選ぶ。補助作用素・基点・点スキーム、同型・twist・モジュライ成分を混同せず、全927検証を一律に再起動しない。
4. **簡素化の成否を含意で測る。** ページ数やPASSの再取得ではなく、「別々だった全係数の十分性を一つの補題で証明できたか」「境界の障害も同じ構造で説明できたか」を成果とする。誤り・仮定不足が見つかれば訂正を優先し、依存する結論と状態を更新する。

Pymの六成分は可換点近傍のCY変形の芽の成分であり、CYの七交換子層、終端の七スペクトル型、38参照とは数えるものが異なる。全モジュライの成分・次元・交わり、点・直線加群の幾何、代表系の最小性は、現行分類の直接の結論には含まれない。[文献比較と対象範囲](../../papers/sections/as4-introduction.tex)

## 9. 外部入力と今回の確認範囲

一次元正規拡大の入力は Le Bruyn–Smith–Van den Bergh, *Central extensions of three dimensional Artin–Schelter regular algebras*, Math. Z. 222 (1996), 171–212, Theorem 2.6 / Corollary 2.7（誌面179頁、[著者公開PDF](https://sites.math.washington.edu/~smith/Research/Central-extns.pdf)）である。商の正則性・一次までの左右正則性・三次交差の持上げを照合する。Shelton–Tingey, *On Koszul Algebras and a New Construction of Artin–Schelter Regular Algebras*, [DOI](https://doi.org/10.1006/jabr.2001.8781)は正規正則二次元によるKoszul降下の参照であり、既存比較での外部確認は出版社abstractまでである。今回の整理により全文確認済みへ変更しない。

非可換Koszul濾過の一般判定は Piontkovski, [*Noncommutative Koszul filtrations*, arXiv:math/0301233v1](https://arxiv.org/abs/math/0301233v1), Definition 4・Proposition 2.1（pp.7–8）である。familyの有限性を仮定しないことはQuestion 7.3（p.21）にも現れており、これらの一次本文を確認した。左idealには反対代数を用いる。Jun Zhang, [*Artin-Schelter Regular Algebras, Subalgebras, and Pushouts*, arXiv:0712.2551v2](https://arxiv.org/abs/0712.2551v2)のDefinition 5.1・Theorem 5.10は、三元二次AS3代数と共通の二元三次AS3代数によるtype A pushoutの特定の係数条件を扱う。双対の相互零積はその関係の支持から直接読めるが、全次数annihilator等式や任意のpushoutの正則性を同論文から無条件に得るものではない。今回の構造的証明の新規性は、この限定的な文献確認だけで断定しない。

二対合補題の仮定削減、Q核の分裂と任意係数拡大、候補分類から独立な種点に加え、三対一三次二族・負三重四次五行の全係数融合積、通常融合積の必要十分な認識、非共有二平方の全対と全共通底での非平坦性を、上記の原稿・元の式に接続して整理した。独立種点の専用検証器は元の二次双対・全平坦化・一次核・11非零idealのcolonを再生し、今回の二つの構造検証器は元トップや元六関係からの有限な係数恒等式を確認する。全次数の証明・局所的な論理点検・有限計算・全分類の独立監査は別であり、実行範囲はVALIDATIONに従う。多数の個別パラメータの正則域・例外・同型式と既存13 idealの証明は保持する。

交換子次元がtwistで変わる例は、表示された六関係と中山公式からの直接計算である。概念整理・局所検証、全927検証、外部資産の再生成、形式証明、人間による数学的確認はそれぞれ別の状態である。全稿組版を含む実行済み確認の正本は[VALIDATION](../VALIDATION.md)、文献の実確認範囲は[CURRENT_COMPARISONS](../literature/CURRENT_COMPARISONS.md)に従う。
