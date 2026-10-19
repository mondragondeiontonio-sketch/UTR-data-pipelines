#!/usr/bin/env python3
"""
GSE106677 UTR-Seq Decay Label Processing Pipeline
==================================================
Processes GEO time-course 3'UTR reporter expression data to calculate
mRNA stability labels (beta decay rate, half-life) via degradation
dynamics fitting.

Outputs (4 condition-specific training CSVs):
  - GSE106677_embryo_Aplus_decay_labels.csv
  - GSE106677_embryo_Aminus_decay_labels.csv
  - GSE106677_oocyte_Aplus_decay_labels.csv
  - GSE106677_oocyte_Aminus_decay_labels.csv

Usage:
  python gse106677_decay_pipeline.py \
      --raw-data ../raw_data \
      --output ../processed

Dependencies: pandas, numpy
"""

import os
import re
import warnings
import argparse
import sys
import time
from pathlib import Path
from collections import Counter

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

# ============================================================
# CONSTANTS
# ============================================================

# 176 nt oligo structure: 13nt + 20nt + 110nt UTR + 20nt + 13nt
# Python 0-based: utr_110 = full_sequence[33:143]
UTR_START = 33
UTR_END = 143
EXPECTED_FULL_LENGTH = 176
EXPECTED_UTR_LENGTH = 110

# QC thresholds — per source
# embryo: rich timecourses (5−10 timepoints), can detect late onset
# oocyte: only 3 timepoints (1h, 4h, 7h) — must relax to get any labels
QC_CONFIG = {
    'embryo': {
        'min_timepoints': 4,
        'min_timepoints_late': 5,
        'min_r2': 0.70,
    },
    'oocyte': {
        'min_timepoints': 3,    # 3 timepoints → early model only, 1 df
        'min_timepoints_late': 5, # unreachable; late model won't fit with < 5
        'min_r2': 0.70,          # same R² bar but fewer df
    },
}
MIN_DYNAMIC_RANGE_LOG2 = 0.2
MIN_BETA = 1e-6          # beta > 0
MIN_HALF_LIFE = 0.05     # hours
MAX_HALF_LIFE = 100.0    # hours

# BIC model selection
BIC_DELTA = 2.0

# Label confidence thresholds
HIGH_CONF_MIN_REPS = 3
HIGH_CONF_MIN_R2 = 0.80
HIGH_CONF_MAX_CV = 0.5
MED_CONF_MIN_REPS = 2
MED_CONF_MIN_R2 = 0.70

LN2 = np.log(2)


# ============================================================
# STEP 1: SEQUENCE PARSING
# ============================================================

def parse_sequences(seq_path):
    """Parse GSE106677_sequences.txt -> dict id -> {full_176, utr_110}."""
    print("  Reading sequences file...", flush=True)
    df = pd.read_csv(seq_path, sep='\t', dtype=str)

    seq_map = {}
    stats = {'total': 0, 'valid': 0, 'empty_seq': 0, 'bad_length': 0,
             'bad_utr': 0, 'spike_control': 0}

    for _, row in df.iterrows():
        stats['total'] += 1
        id_ = str(row['id']).strip()
        seq_raw = str(row['3UTR']).strip() if pd.notna(row['3UTR']) else ''

        if not seq_raw or seq_raw.lower() in ('nan', 'none', ''):
            stats['empty_seq'] += 1
            continue
        if re.search(r'SPIKE|CONTROL', id_, re.IGNORECASE):
            stats['spike_control'] += 1
            continue
        if len(seq_raw) != EXPECTED_FULL_LENGTH:
            stats['bad_length'] += 1
            continue

        utr = seq_raw[UTR_START:UTR_END]
        if len(utr) != EXPECTED_UTR_LENGTH:
            stats['bad_utr'] += 1
            continue

        seq_map[id_] = {
            'full_sequence_176': seq_raw,
            'utr_110': utr,
        }
        stats['valid'] += 1

    print(f"    Valid sequences: {stats['valid']} / {stats['total']}", flush=True)
    print(f"    Filtered: {stats['empty_seq']} empty, "
          f"{stats['bad_length']} bad length, "
          f"{stats['bad_utr']} bad UTR, "
          f"{stats['spike_control']} spike/control", flush=True)
    return seq_map


# ============================================================
# STEP 2: EXPRESSION DATA PARSING
# ============================================================

def parse_time_column(col):
    """Parse time column -> (hour_float, subgroup_or_None)."""
    col = col.strip().lower()
    m = re.match(r'(\d+(?:\.\d+)?)h\.?(\d+)?', col)
    if m:
        return float(m.group(1)), m.group(2)
    return None, None


def read_and_merge_expression_file(filepath):
    """Read expression file, merge replicate timepoints by median, detect scale.

    Returns: (id_to_values_dict, time_hours_list)
    """
    df = pd.read_csv(filepath, sep='\t', dtype={'id': str})
    df.set_index('id', inplace=True)

    time_cols = [c for c in df.columns if c.lower() != 'id']

    # Parse columns into hour groups
    time_groups = {}
    for col in time_cols:
        hour, subgroup = parse_time_column(col)
        if hour is not None:
            time_groups.setdefault(hour, []).append(col)

    parsed_cols = {c for cols in time_groups.values() for c in cols}
    unparsed = set(time_cols) - parsed_cols
    if unparsed:
        print(f"    Warning: unparsed columns: {unparsed}", flush=True)

    time_hours = sorted(time_groups.keys())
    scale = _detect_scale(df, time_groups, time_hours)

    # Convert all columns to numeric
    df = df.apply(pd.to_numeric, errors='coerce')

    # Build result: for each ID, merge replicate timepoints by median
    result = {}
    for id_ in df.index:
        values = []
        for h in time_hours:
            cols = time_groups[h]
            if len(cols) == 1:
                v = df.loc[id_, cols[0]]
            else:
                v = df.loc[id_, cols].median(skipna=True)
            if pd.isna(v):
                values.append(np.nan)
            else:
                values.append(float(v))

        vals = np.array(values, dtype=float)
        if scale == 'linear':
            vals = np.log2(np.maximum(vals, 1e-10))
        result[id_] = vals

    return result, time_hours


def _detect_scale(df, time_groups, time_hours):
    """Auto-detect linear vs log2 scale."""
    test_ids = ['EMPTY'] if 'EMPTY' in df.index else []
    test_ids.extend(df.index[:5])

    all_vals = []
    for id_ in test_ids:
        for h in time_hours:
            cols = time_groups[h]
            if len(cols) == 1:
                v = df.loc[id_, cols[0]]
            else:
                v = df.loc[id_, cols].median(skipna=True)
            if pd.notna(v):
                all_vals.append(float(v))

    vals = np.array(all_vals)
    if len(vals) == 0:
        return 'log2'
    if np.any(vals < 0):
        return 'log2'
    if np.mean(vals) > 20:
        return 'linear'
    return 'log2'


# ============================================================
# STEP 3: FAST FITTING with numpy
# ============================================================

def _ols_fit(X, y):
    """Fast OLS via numpy lstsq.

    X: (n, k) design matrix with first column already as ones
       or intercept=False means caller handles intercept
    y: (n,) target

    Returns: (coef, rss, r2)
    """
    coef, res_sum, rank, s = np.linalg.lstsq(X, y, rcond=None)
    n = len(y)
    y_mean = np.mean(y)
    # Residuals
    resid = y - X @ coef
    rss = np.sum(resid ** 2)
    ss_tot = np.sum((y - y_mean) ** 2)
    r2 = 1 - rss / ss_tot if ss_tot > 0 else 0.0
    return coef, rss, r2


def bic(n, rss, k):
    """Bayesian Information Criterion."""
    if n <= k or rss <= 0:
        return np.inf
    return n * np.log(rss / n) + k * np.log(n)


def fit_early_model(t, y):
    """Early model: log2X = b + s*t. Returns (b, s, r2, rss)."""
    n = len(t)
    if n < 2:
        return np.nan, np.nan, np.nan, np.nan
    X = np.column_stack([np.ones(n), t])
    coef, rss, r2 = _ols_fit(X, y)
    return coef[0], coef[1], r2, rss


def fit_late_model(t, y, t0_candidates):
    """Late model: log2X = b + s0*t + ds*max(0, t-t0).

    Grid search over t0_candidates.
    Returns: (b, s0, ds, t0, r2, bic_val, rss)
    """
    n = len(t)
    if n < 4:  # need ≥4 obs for 4-param model (b, s0, ds, t0)
        return np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan

    best_bic = np.inf
    best = None

    for t0 in t0_candidates:
        X = np.column_stack([
            np.ones(n),
            t,
            np.maximum(0, t - t0),
        ])
        # Check rank
        if np.linalg.matrix_rank(X) < 3:
            continue
        coef, rss, r2 = _ols_fit(X, y)
        b_ = bic(n, rss, 4)  # 4 params: b, s0, ds, t0
        if b_ < best_bic:
            best_bic = b_
            best = (coef[0], coef[1], coef[2], t0, r2, best_bic, rss)

    return best if best else (np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan)


def fit_single_id(id_, t_hours, abundance, seq_info, file_info, t0_candidates, qc_config):
    """Run early and late model fitting for one ID.

    Returns: dict with all fitting + QC fields.
    """
    result = {
        'id': id_,
        'source': file_info['source'],
        'polyA': file_info['polyA'],
        'file': file_info['file'],
        'full_sequence_176': seq_info['full_sequence_176'],
        'utr_110': seq_info['utr_110'],
    }

    # Remove NaN
    valid = ~np.isnan(abundance)
    t = t_hours[valid]
    y = abundance[valid]
    n_pts = len(t)
    result['n_timepoints'] = n_pts

    if n_pts < 2:
        return _fail_qc(result, 'insufficient_timepoints', y)

    # Dynamic range
    result['dynamic_range_log2'] = float(np.max(y) - np.min(y))

    # ---- Early model ----
    b_e, s_e, r2_e, rss_e = fit_early_model(t, y)
    beta_e = -s_e * LN2 if not np.isnan(s_e) else np.nan
    hl_e = _hl(beta_e)
    bic_e = bic(n_pts, rss_e, 2) if not np.isnan(rss_e) else np.nan

    result.update({
        'r2_early': r2_e, 'beta_early': beta_e, 'half_life_early': hl_e,
        'bic_early': bic_e,
    })

    # ---- Late model ----
    use_late = False
    b_l, s0_l, ds_l, t0_l, r2_l, bic_l, rss_l = fit_late_model(t, y, t0_candidates)

    beta_l = np.nan
    hl_l = np.nan
    slope_after = np.nan

    if not np.isnan(r2_l):
        slope_after = s0_l + ds_l
        beta_l = -slope_after * LN2
        hl_l = _hl(beta_l)

    result.update({
        'r2_late': r2_l, 'beta_late': beta_l, 'half_life_late': hl_l,
        'bic_late': bic_l, 't0': t0_l if not np.isnan(r2_l) else np.nan,
        'slope_before': s0_l if not np.isnan(r2_l) else np.nan,
        'slope_after': slope_after,
    })

    # ---- Model selection ----
    if (not np.isnan(r2_l) and not np.isnan(bic_e) and not np.isnan(bic_l)
            and (bic_e - bic_l) >= BIC_DELTA
            and slope_after < s_e
            and beta_l > MIN_BETA
            and r2_l >= 0.5):
        use_late = True

    if use_late:
        result['class'] = 'late'
        result['beta_source'] = 'late'
        result['beta_final'] = beta_l
        result['r2_final'] = r2_l
    else:
        result['class'] = 'early'
        result['beta_source'] = 'early'
        result['beta_final'] = beta_e
        result['r2_final'] = r2_e

    result['half_life_final'] = _hl(result['beta_final'])

    # ---- QC (source-aware) ----
    return _apply_qc(result, t, use_late, qc_config)


def _hl(beta):
    """Half-life from beta."""
    if np.isnan(beta) or beta <= 0:
        return np.nan
    return LN2 / beta


def _fail_qc(result, reason, y):
    """QC fail for insufficient data."""
    result['dynamic_range_log2'] = float(np.max(y) - np.min(y)) if len(y) >= 2 else np.nan
    for k in ['r2_early', 'r2_late', 'r2_final', 'beta_early', 'beta_late',
              'beta_final', 'half_life_final', 'bic_early', 'bic_late',
              't0', 'slope_before', 'slope_after']:
        result[k] = np.nan
    result['class'] = np.nan
    result['beta_source'] = np.nan
    result['qc_pass'] = False
    result['qc_reason'] = reason
    return result


def _apply_qc(result, t, use_late, qc_config):
    """Apply QC criteria (source-aware thresholds)."""
    reasons = []
    n_pts = len(t)

    min_tp = qc_config.get('min_timepoints', 4)
    min_tp_late = qc_config.get('min_timepoints_late', 5)
    min_r2 = qc_config.get('min_r2', 0.70)

    if n_pts < min_tp:
        reasons.append('insufficient_timepoints')
    if result['dynamic_range_log2'] < MIN_DYNAMIC_RANGE_LOG2:
        reasons.append('low_dynamic_range')
    if np.isnan(result['beta_final']) or result['beta_final'] <= MIN_BETA:
        reasons.append('beta_not_positive')
    hl = result['half_life_final']
    if np.isnan(hl) or hl < MIN_HALF_LIFE or hl > MAX_HALF_LIFE:
        reasons.append('half_life_out_of_range')
    if np.isnan(result['r2_final']) or result['r2_final'] < min_r2:
        reasons.append('low_r2')
    if use_late and n_pts < min_tp_late:
        reasons.append('insufficient_timepoints_late')

    result['qc_pass'] = len(reasons) == 0
    result['qc_reason'] = 'pass' if result['qc_pass'] else '; '.join(reasons)
    return result


# ============================================================
# STEP 4: PER-FILE PROCESSING
# ============================================================

def _compute_t0_candidates(time_hours):
    """Pre-compute candidate t0 values for late model grid search."""
    t = np.array(sorted(set(time_hours)), dtype=float)
    if len(t) < 3:
        return []

    candidates = []
    for i in range(1, len(t) - 1):
        candidates.append(t[i])
        if i < len(t) - 1:
            mid = (t[i] + t[i + 1]) / 2
            if mid not in candidates:
                candidates.append(mid)
    # Filter to candidates strictly between min and max
    candidates = [c for c in candidates if t[0] < c < t[-1]]
    return np.sort(np.unique(candidates))


def process_expression_file(filepath, seq_map, source, polyA):
    """Process one expression file."""
    fname = os.path.basename(filepath)
    file_info = {'source': source, 'polyA': polyA, 'file': fname}
    qc_config = QC_CONFIG.get(source, QC_CONFIG['embryo'])  # source-aware QC

    t0_start = time.time()
    abundance_data, time_hours = read_and_merge_expression_file(filepath)
    t_hours = np.array(time_hours, dtype=float)

    # Pre-compute t0 candidates (same for all IDs in this file)
    t0_candidates = _compute_t0_candidates(t_hours)

    n_ids = len(abundance_data)
    print(f"    {fname}: {len(time_hours)} timepoints, {n_ids} IDs, "
          f"{len(t0_candidates)} t0 candidates", flush=True)

    results = []
    missing_seq = 0
    n_skipped = 0

    for id_, abundance in abundance_data.items():
        if id_ not in seq_map:
            missing_seq += 1
            continue

        abundance_clean = np.where(pd.isna(abundance), np.nan, abundance)
        result = fit_single_id(id_, t_hours, abundance_clean, seq_map[id_],
                                file_info, t0_candidates, qc_config)
        results.append(result)

        # Progress indicator
        n_skipped += 1
        if n_skipped % 20000 == 0:
            print(f"      ... {n_skipped}/{n_ids} done", flush=True)

    if missing_seq:
        print(f"      {missing_seq} IDs not in sequence map", flush=True)

    t1 = time.time()
    print(f"      Done in {t1 - t0_start:.1f}s", flush=True)
    return results


# ============================================================
# STEP 5: QC REPORTING
# ============================================================

def generate_qc_outputs(df_all, out_dir):
    """Generate per_file_fit, qc_summary, qc_fail_reasons."""
    # Per-file decay fit
    per_file_cols = [
        'id', 'source', 'polyA', 'file',
        'full_sequence_176', 'utr_110',
        'n_timepoints', 'dynamic_range_log2',
        'r2_early', 'r2_late', 'r2_final',
        'beta_early', 'beta_late', 'beta_final',
        'half_life_final', 'class', 'beta_source',
        'bic_early', 'bic_late', 't0',
        'qc_pass', 'qc_reason',
    ]
    avail = [c for c in per_file_cols if c in df_all.columns]
    df_per = df_all[avail].copy()
    df_per.to_csv(out_dir / 'per_file_decay_fit.tsv', sep='\t', index=False,
                  float_format='%.6f')
    print(f"  per_file_decay_fit.tsv: {len(df_per)} rows x {len(avail)} cols", flush=True)

    # QC summary per file
    summary_rows = []
    for (src, pa, fn), grp in df_all.groupby(['source', 'polyA', 'file']):
        passed = grp[grp['qc_pass'] == True]
        n_total = len(grp)
        n_pass = len(passed)
        n_early = int((passed['class'] == 'early').sum()) if n_pass else 0
        n_late = int((passed['class'] == 'late').sum()) if n_pass else 0
        med_beta = passed['beta_final'].median() if n_pass else np.nan
        med_hl = passed['half_life_final'].median() if n_pass else np.nan
        summary_rows.append({
            'file': fn, 'source': src, 'polyA': pa,
            'total_ids': n_total, 'qc_pass': n_pass,
            'pass_ratio': round(n_pass / n_total, 4) if n_total else 0,
            'early_count': n_early, 'late_count': n_late,
            'median_beta': med_beta, 'median_half_life': med_hl,
        })
    df_qc = pd.DataFrame(summary_rows)
    df_qc.to_csv(out_dir / 'qc_summary.tsv', sep='\t', index=False, float_format='%.6f')
    print(f"  qc_summary.tsv: {len(df_qc)} rows", flush=True)

    # QC fail reasons
    failed = df_all[df_all['qc_pass'] == False]
    all_reasons = []
    for reasons in failed['qc_reason'].dropna():
        all_reasons.extend(reasons.split('; '))
    reason_counts = Counter(all_reasons)
    df_fr = pd.DataFrame(reason_counts.items(), columns=['qc_reason', 'count'])
    df_fr = df_fr.sort_values('count', ascending=False).reset_index(drop=True)
    df_fr.to_csv(out_dir / 'qc_fail_reasons.tsv', sep='\t', index=False)
    print(f"  qc_fail_reasons.tsv: {len(df_fr)} categories", flush=True)

    return df_per, df_qc, df_fr


# ============================================================
# STEP 6: CONDITION AGGREGATION
# ============================================================

def aggregate_condition(df_all, condition, source, polyA):
    """Aggregate per-ID across replicates within a condition.

    Uses vectorized pandas groupby operations for speed.
    """
    cond_df = df_all[
        (df_all['source'] == source) &
        (df_all['polyA'] == polyA)
    ]

    if cond_df.empty:
        return pd.DataFrame()

    passed = cond_df[cond_df['qc_pass'] == True].copy()
    if passed.empty:
        return pd.DataFrame()

    # Pre-compute n_total per ID (all rows, not just QC-passed)
    n_total_series = cond_df.groupby('id').size()

    # === Vectorized groupby aggregation ===
    agg = passed.groupby('id').agg(
        n_replicates_pass=('beta_final', 'count'),
        beta_final=('beta_final', 'median'),
        beta_sd=('beta_final', lambda x: float(np.std(x, ddof=1)) if len(x) > 1 else 0.0),
        r2_median=('r2_final', 'median'),
        class_=('class', lambda x: x.value_counts().index[0]),
        class_consensus=('class', lambda x: len(x.value_counts()) == 1),
        beta_source=('beta_source', lambda x: x.value_counts().index[0]),
        files_used=('file', lambda x: ','.join(sorted(x.unique()))),
        utr_110=('utr_110', 'first'),
        full_sequence_176=('full_sequence_176', 'first'),
    )

    # Add n_replicates_total
    agg['n_replicates_total'] = n_total_series

    # === Derived columns (vectorized) ===
    agg['beta_cv'] = np.where(
        agg['beta_final'] > 0,
        agg['beta_sd'] / agg['beta_final'],
        np.nan
    )

    agg['half_life_final'] = np.where(
        agg['beta_final'] > 0,
        LN2 / agg['beta_final'],
        np.nan
    )

    agg['stability_label'] = np.log(agg['half_life_final'])
    agg['log_half_life_final'] = agg['stability_label']
    agg['decay_label'] = agg['beta_final'].copy()

    # === Label confidence (vectorized) ===
    high = (
        (agg['n_replicates_pass'] >= HIGH_CONF_MIN_REPS)
        & (agg['r2_median'] >= HIGH_CONF_MIN_R2)
        & ((agg['beta_cv'].isna()) | (agg['beta_cv'] < HIGH_CONF_MAX_CV))
        & (agg['class_consensus'] == True)
    )
    medium = (
        (agg['n_replicates_pass'] >= MED_CONF_MIN_REPS)
        & (agg['r2_median'] >= MED_CONF_MIN_R2)
    )

    agg['label_confidence'] = np.select(
        [high, medium],
        ['high', 'medium'],
        default='low'
    )

    # === Build output DataFrame ===
    df_out = agg.reset_index().rename(columns={'class_': 'class'})
    df_out.insert(0, 'source', source)
    df_out.insert(1, 'polyA', polyA)
    df_out.insert(2, 'condition', condition)

    # Select and order columns
    out_cols = [
        'id', 'utr_110', 'full_sequence_176',
        'source', 'polyA', 'condition',
        'n_replicates_total', 'n_replicates_pass',
        'decay_label', 'stability_label',
        'beta_final', 'half_life_final', 'log_half_life_final',
        'class', 'beta_source',
        'r2_median', 'beta_sd', 'beta_cv',
        'label_confidence', 'files_used',
    ]
    df_out = df_out[[c for c in out_cols if c in df_out.columns]]

    # Check UTR uniqueness
    dups = df_out['utr_110'].duplicated().sum()
    if dups:
        print(f"    ⚠  {dups} duplicate utr_110 sequences!", flush=True)

    return df_out


# ============================================================
# MAIN
# ============================================================

def main():
    parser = argparse.ArgumentParser(
        description='GSE106677 UTR-Seq decay label pipeline')
    parser.add_argument('--raw-data', type=str, default='.',
                        help='Path to raw_data directory')
    parser.add_argument('--output', type=str, default='../processed',
                        help='Output directory')
    parser.add_argument('--force-linear', action='store_true',
                        help='Force linear scale')
    parser.add_argument('--force-log2', action='store_true',
                        help='Force log2 scale')
    parser.add_argument('--max-ids', type=int, default=None,
                        help='Limit IDs per file (testing)')
    args = parser.parse_args()

    raw_dir = Path(args.raw_data).resolve()
    out_dir = Path(args.output).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    t_pipeline_start = time.time()

    print('=' * 70, flush=True)
    print('  GSE106677 UTR-Seq Decay Label Processing Pipeline', flush=True)
    print('=' * 70, flush=True)
    print(f'  Raw data : {raw_dir}', flush=True)
    print(f'  Output   : {out_dir}', flush=True)
    print('=' * 70, flush=True)

    # ---- Step 1: Parse sequences ----
    print('\n[Step 1] Parsing sequences...', flush=True)
    seq_path = raw_dir / 'GSE106677_sequences.txt'
    if not seq_path.exists():
        print(f'  ERROR: {seq_path} not found!', flush=True)
        sys.exit(1)
    seq_map = parse_sequences(seq_path)
    print(f'  Sequence map: {len(seq_map)} IDs', flush=True)

    # ---- Step 2-3: Process expression files ----
    print('\n[Step 2-3] Processing expression files...', flush=True)

    # Build file list
    file_defs = []
    for d, source in [(raw_dir / 'embryo', 'embryo'), (raw_dir / 'oocyte', 'oocyte')]:
        for f in sorted(d.glob('*.txt')):
            if '40A' in f.name:
                pa = 'A+'
            elif '00A' in f.name:
                pa = 'A-'
            else:
                print(f'  Skipping {f.name}: unknown polyA', flush=True)
                continue
            file_defs.append((str(f), source, pa))

    print(f'  Found {len(file_defs)} expression files:', flush=True)
    for fp, src, pa in file_defs:
        print(f'    [{src:8s}] [{pa:3s}] {os.path.basename(fp)}', flush=True)

    all_results = []
    for fp, src, pa in file_defs:
        res = process_expression_file(fp, seq_map, src, pa)
        if args.max_ids:
            res = res[:args.max_ids]
        all_results.extend(res)

    df_all = pd.DataFrame(all_results)
    print(f'\n  Total fit results: {len(df_all)}', flush=True)

    # ---- QC ----
    print('\n[Step 4-5] Running QC and generating reports...', flush=True)
    n_pass_total = int(df_all['qc_pass'].sum())
    n_fail_total = len(df_all) - n_pass_total
    print(f'  QC pass: {n_pass_total}, QC fail: {n_fail_total}', flush=True)
    print(f'  Pass rate: {n_pass_total / len(df_all) * 100:.1f}%', flush=True)

    generate_qc_outputs(df_all, out_dir)

    # ---- Step 6: Aggregate per condition ----
    print('\n[Step 6] Aggregating per condition...', flush=True)

    conditions = [
        ('embryo_A+', 'embryo', 'A+'),
        ('embryo_A-', 'embryo', 'A-'),
        ('oocyte_A+', 'oocyte', 'A+'),
        ('oocyte_A-', 'oocyte', 'A-'),
    ]

    output_files = {
        'embryo_A+': 'GSE106677_embryo_Aplus_decay_labels.csv',
        'embryo_A-': 'GSE106677_embryo_Aminus_decay_labels.csv',
        'oocyte_A+': 'GSE106677_oocyte_Aplus_decay_labels.csv',
        'oocyte_A-': 'GSE106677_oocyte_Aminus_decay_labels.csv',
    }

    condition_stats = []
    for cond, src, pa in conditions:
        out_name = output_files[cond]
        out_path = out_dir / out_name

        df_agg = aggregate_condition(df_all, cond, src, pa)
        if df_agg.empty:
            print(f'  {cond}: no QC-passing data', flush=True)
            condition_stats.append({'condition': cond, 'n_utrs': 0})
            continue

        n_utrs = len(df_agg)
        n_unique_utrs = df_agg['utr_110'].nunique()
        n_dup = n_utrs - n_unique_utrs

        df_agg.to_csv(out_path, index=False)
        print(f'  {cond}: {n_utrs} UTRs -> {out_name}', flush=True)
        if n_dup:
            print(f'    ⚠  {n_dup} IDs share identical utr_110', flush=True)

        n_high = int((df_agg['label_confidence'] == 'high').sum())
        n_med = int((df_agg['label_confidence'] == 'medium').sum())
        n_low = int((df_agg['label_confidence'] == 'low').sum())
        med_beta = df_agg['beta_final'].median()
        med_hl = df_agg['half_life_final'].median()
        n_early = int((df_agg['class'] == 'early').sum())
        n_late = int((df_agg['class'] == 'late').sum())
        print(f'    confidence: high={n_high} medium={n_med} low={n_low}', flush=True)
        print(f'    classes: early={n_early} late={n_late}', flush=True)
        print(f'    median beta={med_beta:.4f}, median HL={med_hl:.2f}h', flush=True)

        condition_stats.append({
            'condition': cond, 'n_utrs': n_utrs,
            'n_unique_utrs': n_unique_utrs,
            'n_high': n_high, 'n_medium': n_med, 'n_low': n_low,
            'n_early': n_early, 'n_late': n_late,
            'median_beta': med_beta, 'median_half_life': med_hl,
            'n_reps': int(df_agg['n_replicates_pass'].max()),
        })

    df_cs = pd.DataFrame(condition_stats)
    df_cs.to_csv(out_dir / 'condition_summary.tsv', sep='\t', index=False)
    print(f'\n  condition_summary.tsv written', flush=True)

    # ---- Summary ----
    elapsed = time.time() - t_pipeline_start
    print('\n' + '=' * 70, flush=True)
    print('  PIPELINE COMPLETE', flush=True)
    print('=' * 70, flush=True)
    print(f'  Elapsed time: {elapsed:.0f}s ({elapsed / 60:.1f}min)', flush=True)
    print(f'  Output: {out_dir}', flush=True)
    print(f'\n  Files:', flush=True)
    for cond, _, _ in conditions:
        fn = output_files[cond]
        fp = out_dir / fn
        if fp.exists():
            print(f'    ✓ {fn}  ({fp.stat().st_size / 1024:.0f} KB)', flush=True)
        else:
            print(f'    ✗ {fn}', flush=True)
    for fn in ['per_file_decay_fit.tsv', 'qc_summary.tsv', 'qc_fail_reasons.tsv',
               'condition_summary.tsv']:
        fp = out_dir / fn
        if fp.exists():
            print(f'    ✓ {fn}', flush=True)

    print('\n  Training recommendations:', flush=True)
    print('    - Primary:  embryo_A+  (5 replicates, rich timepoints)', flush=True)
    print('    - Primary:  embryo_A-  (2 replicates)', flush=True)
    print('    - OOD test: oocyte (1 replicate, 3 timepoints only)', flush=True)
    print('    - Input: utr_110 + source token + polyA token', flush=True)
    print('    - Target: decay_label (beta) or stability_label (log HL)', flush=True)
    print('=' * 70, flush=True)


if __name__ == '__main__':
    main()
