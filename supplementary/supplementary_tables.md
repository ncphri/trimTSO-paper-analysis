# 補足資料素材（61・62・63・64 の公開分＋スクリプト・internal evaluation record (2026-12-09) 指示）

内部データとして保持すると決めた 61・62 の解析は「補足資料に載せる分だけ公開」＋
査読対応のためスクリプト込みで収録（supplementary/scripts/・scripts/score/）。

## 1. 陰性対照＋構造（ext62 ＋ ext64 更新）
- 陰性対照: 20220010/11/12 raw 臂 6,551,396 本 → A 型 0・C_suf 1（0.15/百万）・fp 臂 6,578 本 → 全型 0
- 構造: primer25（25bp）で分かれる割合 ＝ A 型 1,039,577/1,559,200 ＝ 66.7%
  ＝ 主張の前提（結合部断片がちょうど primer25 境界で切れる）を支える直接証拠
- 更新後一覧 = supplementary/updated_negcontrol_table.txt（ext64・S13_R1 救済再走込み）
- 実行系 = supplementary/scripts/drv62_all.sh・posseg62.py・segstats62.py・shuffle62.py・
  scripts/score/posclass62.py・posclass62u.py・nochr62.py・supplementary/scripts/rerun64.sh・scripts/score/agg64.py

### S13_R1 注記文案（ext64 確定・補足資料掲載用）
> S13_R1 はファイル破損のため 84.5%（1,025,753/1,213,964 本）のみ解析した。
> 欠損 0.59% を全て対象型と仮定しても A 型率は実データの 1/29 以下で結論に影響ない。
> （raw 自体が回復不能破損・末尾 16MiB ゼロ埋め・最大回収 1,025,753 本・加工データ代替不適・
> 同時期別サンプルは全て既に集計済み）

## 2. cutadapt -O スイープ（ext61・実データ 13 サンプル）＋ x11（ext63・完走）
「cutadapt の -O を下げれば追いつくのでは」という査読指摘への先回り素材。
- ① res13: x10 帯 1.19〜1.24・x11 帯 3.235〜3.310（振れ +2.3% で 2.6〜2.8 倍悪い）＝最良 O5 でも trimTSO の 19.6 倍
- ③ 誤切断: x10 0.576→3.246%（5.6 倍）・x11 0.055→2.796%（**51 倍**）
  TSO 非含有 3L で x10 O12/13 0 → O5 33 本・x11 O8〜13 0 → O5 24 本・**trimTSO は純負性で 0/6,578**
- ②（k4〜k12 組成）＝条件非揃いのため appendix 限定（x10 O5 2.31 < trimTSO 3.69 の k4 組成効果のみ・
  O5 で k5〜12 ≈ 0 は両系）
- 実行系 = supplementary/scripts/drv61_sweep.sh・drv61_score.sh・drv63_sweep.sh・drv63_score.sh・
  scripts/score/{score61,agg61,score63,agg63}.py・scripts/score/run_eb1129.py（md5 7f3384ae…）
- 数値の出所 = internal evaluation record (2026-12-08)・internal evaluation record (2026-12-09)・
  internal evaluation record (2026-12-09) §2（本リポジトリには生データを含めない）

## 3. 合成データの型別精度（ext60 統一・新基準）
- overall（3 pool 新基準 combined%）＝ poolJ: redacted 83.36 = redacted 83.36 > trimTSO 83.23（−0.13pp）> x11 44.03 > x10 37.10
- B 型（内訳）＝ redacted 98.63 / redacted 98.50 / trimTSO 98.52（旧基準 69.91/96.09/98.26）・x10 87.19/87.16/87.09・x11 98.37/98.26/98.23
- a0 分解（補足内訳）＝ redacted over 7,824 = 判別不能 7,467 + 真の過切 357・trimTSO 残存 453・trimTSO が直した 7,371 = 判別不能側のみ
- 実行系 = scripts/synth/{gen60,scan60,c60_score.sh,c60_fp.sh}・scripts/score/score51.py（旧基準・B 型分解スクリプトの原本は内部アーカイブ）
- **合成データでの trimTSO 改善は主張に使わない**（新基準で redacted と差 0）
