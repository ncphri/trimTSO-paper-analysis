# md5 記録一覧（論文実施時点の記録値 ＋ 2026-12-09 収集時検証）

## アダプタ（記録値）
```
584d54435a810348a2c7b03134fa84f2  TSO2.fa
6a62d40cc5965e429d09807f73bd457f  TSO2H2.fa        （TSO2 由来 30mer 先 + 25mer 末尾追加・59 再構築でビット一致確認）
```

> 注記（2026-12-11）：内部開発ビルドのバイナリ・ソース行とビルド等価性記録は
> 作者の依頼により本一覧から削除（記録は内部アーカイブに保持・公開ビルドの md5 は README 参照）。

## スクリプト（記録値 → 収集時ローカル実測で照合）
| ファイル | 記録 md5 | 2026-12-09 収集時照合 |
|---|---|---|
| scripts/score/run_eb1129.py（res13 採点 verbatim） | 7f3384ae362c6b0a1bda1035e5afcf0b | **MATCH** |
| arms/x10.sh（ext24 記録） | 02349d83bc82f5413c265ecf2ee76e66 | **MATCH** |
| arms/adapters/TSO2H2.fa | 6a62d40cc5965e429d09807f73bd457f | **MATCH** |
| arms/adapters/TSO2.fa | 584d54435a810348a2c7b03134fa84f2 | **MATCH** |
| arms/x11.sh（.32:work/ext60 現存分の収集実測） | — （記録値なし） | 実測 7f69b70302a7fcc7e444ce8e60f41d2e |

## 合成トリム出力（解凍ストリーム md5・記録値）
- poolJ2 trimTSO 出力: R1 96a56fea… / R2 01599998…・poolJ3: R1 464e571a… / R2 5c3f9bf0…
  完全一覧 = md5/trim_gzip_md5_60.record（全 arm×pool gzip md5）。

## 生データ（永続 raw・読み取りのみ）
- .32:Documents/230327Fastq（＋ 261014/261029Fastq 系）＝ 所在のみ記録。md5 一覧は各 ARTIFACTS（md5/ARTIFACTS_58.record 等）に baseline_pre/post として収録済み。生 fastq 自体は GitHub に置かない（SRA 登録予定・ヒト由来リード除去後のデータを公開）。

## 収集マニフェスト
- md5/collected_manifest_20261209.txt ＝ 本リポジトリ収集全ファイル（136 件）の 2026-12-09 時点 md5 一覧。
- 各 .record ファイル = .32:work/ext{58,60,61,63,64} 現存分の写し（参照のみ・変更なし）。
