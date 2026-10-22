"""Version-aware catalog links for published pilot aggregates; no data remapping."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
RESULTS=HERE/'results'


def read_rows(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def build_matrix(root=ROOT):
    root=Path(root);here=root/'analysis/compressibility';result=here/'results'
    pointer=json.loads((root/'metadata/CURRENT_DATASET_CATALOG.json').read_text())
    catalog=read_rows(root/pointer['catalog_csv']);registry=read_rows(root/'metadata/dataset_registry.csv')
    uid_for_id={r['task_id']:r['task_uid'] for r in registry}
    if len(uid_for_id)!=len(registry):raise ValueError('Ambiguous registry task ID')
    maps=read_rows(result/'pilot_tasks.csv');source=read_rows(result/'pilot_summary.csv')
    if any(r['family']=='com' for r in maps):raise ValueError('CoM is outside the publication scope')
    pmap={r['task_uid']:r for r in maps};scores={r['dataset_uid']:r for r in source}
    if len(pmap)!=len(maps) or len(scores)!=len(source):raise ValueError('Duplicate pilot identity')
    matrix=[];seen=set()
    for row in catalog:
        if row['task_id'] in seen:raise ValueError('Duplicate current catalog task ID')
        seen.add(row['task_id'])
        item={'task_id':row['task_id'],'legacy_task_id':row['legacy_task_id'],
            'catalog_version':row['version'],'task_scope':row['task_scope'],
            'catalog_cv_rows':row['N_CV'],'catalog_total_rows':row['N_samples'],
            'pilot_dataset_uid':'','pilot_cv_rows':'','pilot_compression_bits_per_nt':'',
            'pilot_compression_ratio':'','pilot_fold_sd_bpn':'','pilot_category':'',
            'pilot_token_budget':'','pilot_source_split_hash':'',
            'cohort_status':'NOT_MEASURED_SUPPLEMENTARY_VIEW',
            'current_release_metric_status':'NOT_COMPUTED_OR_IDENTITY_NOT_VERIFIED',
            'learnability_status':'NOT_PUBLISHED','learnability_value':''}
        if row['task_scope']=='existing81':
            uid=uid_for_id.get(row['legacy_task_id']);mapping=pmap.get(uid)
            if mapping is None:item['cohort_status']='NO_AUTHENTICATED_PILOT_MAP'
            else:
                if mapping['family']!=row['family']:raise ValueError('Family differs across stable-UID mapping')
                score=scores[mapping['dataset_uid']]
                item.update(pilot_dataset_uid=mapping['dataset_uid'],pilot_cv_rows=mapping['pilot_cv_rows'],
                    pilot_compression_bits_per_nt=score['compression_bits_per_nt'],
                    pilot_compression_ratio=score['compression_ratio'],pilot_fold_sd_bpn=score['fold_variability'],
                    pilot_category=score['category'],pilot_token_budget=score['compression_token_budget'],
                    pilot_source_split_hash=mapping['source_split_hash'],
                    cohort_status='PILOT_CV_COUNT_MATCH_ONLY' if int(row['N_CV'])==int(mapping['pilot_cv_rows']) else 'PILOT_CV_COUNT_DIFFERS')
        matrix.append(item)
    return matrix,pointer


def as_csv(rows):
    stream=io.StringIO(newline='');writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows);return stream.getvalue()


def load_characteristics(root=ROOT):
    root=Path(root);here=root/'analysis/compressibility'
    proof=json.loads((here/'provenance.json').read_text())
    if sha(root/proof['target_catalog_csv'])!=proof['target_catalog_sha256'] or sha(root/'metadata/dataset_registry.csv')!=proof['target_registry_sha256']:
        raise ValueError('Catalog changed: explicitly rebuild the version-aware characteristics matrix before rendering')
    rows=read_rows(here/'results/catalog_characteristics.csv')
    return {row['task_id']:row for row in rows}


def cells(row,metric,lang):
    if metric is None or not metric['pilot_dataset_uid']:
        return ['—','—','未计算' if lang=='zh' else 'Not measured']
    if row['version']!=metric['catalog_version']:raise ValueError('Stale catalog version in characteristic table')
    differs=metric['cohort_status']=='PILOT_CV_COUNT_DIFFERS';mark='†' if differs else ''
    return [f"{float(metric['pilot_compression_bits_per_nt']):.6f}{mark}",
            f"{float(metric['pilot_compression_ratio']):.6f}{mark}",
            f"{int(metric['pilot_cv_rows']):,}{mark}"]


INTRO={
'en':'''## Sequence compressibility and future learnability

The task tables include **pilot-reference** coding statistics, not new measurements
of every current catalog release: **81 non-CoM pilot tasks / 243 held-out folds**.
`b₆ pilot` is Huffman bits per consumed nucleotide; `R₆ pilot = b₆ / 2` is the
fraction of the fixed 2-bit/nt baseline (**lower means more compressible**).
`N_pilot` identifies the scored pilot CV pool, not the current table's full N.

**† marks 18 pilot-vs-current CV count differences. Those values are historical
pilot references only, not scores for the current release cohort.** The other
63 count matches do not establish byte-identical sequences/splits either. The
existing release-version QC notes use a different baseline and are not changed.
Six supplementary Rabani views remain unmeasured; a dash never means zero.

See [method, scope and interpretation](docs/SEQUENCE_COMPRESSIBILITY.md),
[all pilot results](analysis/compressibility/results/pilot_summary.csv),
[fold results](analysis/compressibility/results/pilot_folds.csv), and the
[version-aware crosswalk](analysis/compressibility/results/catalog_characteristics.csv).
The [portable code](analysis/compressibility/compute.py) uses numeric labels neither
to fit nor to evaluate the codebook. This descriptor characterizes sequence
redundancy under a fixed protocol, **not task quality or learnability**. Future
learnability will be a separate, cohort/protocol/model-coverage-matched field;
no provisional learnability result is published here. CoM measurements and all
row-level sequence/label/coding arrays remain excluded.

''',
'zh':'''## 序列可压缩性与后续可学习性

各任务表新增的是 **pilot 参考层**统计，不是对每个当前发布版本重新测量：覆盖
**81 个非 CoM pilot 任务、243 个留出折**。`b₆ pilot` 为每个被编码核苷酸的 Huffman
码长，`R₆ pilot = b₆ / 2` 是相对固定 2 bit/nt 基线的比例，**越小表示在该协议下
越可压缩**。`N_pilot` 是被测 pilot 的 CV 队列行数，不是当前表格的全量 N。

**† 标记 18 项 pilot 与当前 CV 队列样本数不同的记录；数值只能作为历史 pilot
参考，不能当成当前发布队列的分数。** 其余 63 项仅样本数相同，也未据此宣称序列与
split 逐字节一致。原有发布版本 QC 说明使用不同的比较基线，本次不改写。6 个 Rabani
补充视图未测量，破折号不表示零值。

详见 [计算原理、范围和解释](docs/SEQUENCE_COMPRESSIBILITY_ZH.md)、
[完整 pilot 汇总](analysis/compressibility/results/pilot_summary.csv)、
[逐折结果](analysis/compressibility/results/pilot_folds.csv) 和
[版本/队列对照表](analysis/compressibility/results/catalog_characteristics.csv)。
[可移植计算脚本](analysis/compressibility/compute.py) 不使用数值标签拟合或评价码本。
引入该变量是为了描述固定协议下的序列统计冗余，**不是判定任务质量或可学习性**。
后续可学习性将作为独立变量接入，须匹配队列、划分、协议和模型覆盖；本次不发布
尚未完成的可学习性分数。CoM 测量值和逐序列编码数组、序列、标签均不在同步范围内。

'''}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    matrix,pointer=build_matrix();target=RESULTS/'catalog_characteristics.csv';text=as_csv(matrix)
    if not args.write:
        with target.open(encoding='utf-8',newline='') as f: current=f.read()
        if current!=text:raise SystemExit('Characteristics matrix is stale')
        print(f'Characteristics matrix current: {len(matrix)} catalog rows');return
    with target.open('w',encoding='utf-8',newline='') as f:f.write(text)
    proof=json.loads((HERE/'provenance.json').read_text());proof.update(target_catalog_csv=pointer['catalog_csv'],target_catalog_sha256=sha(ROOT/pointer['catalog_csv']),target_registry_sha256=sha(ROOT/'metadata/dataset_registry.csv'))
    counts=proof['published_scope'];counts.update(current_catalog_rows=len(matrix),mapped_existing_handles=sum(bool(x['pilot_dataset_uid']) for x in matrix),pilot_cv_count_matches_only=sum(x['cohort_status']=='PILOT_CV_COUNT_MATCH_ONLY' for x in matrix),pilot_cv_count_differences=sum(x['cohort_status']=='PILOT_CV_COUNT_DIFFERS' for x in matrix),unmeasured_supplementary_views=sum(x['cohort_status']=='NOT_MEASURED_SUPPLEMENTARY_VIEW' for x in matrix))
    (HERE/'provenance.json').write_text(json.dumps(proof,indent=2)+'\n');print(f'Rebuilt version-aware matrix: {len(matrix)} rows; no base catalog modified')


if __name__=='__main__':main()
