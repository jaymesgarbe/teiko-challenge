"""
analysis.py - Core analytical functions for immune cell population analysis.
"""

import sqlite3
import pandas as pd
import numpy as np
from scipy import stats

DB_PATH = "cell_counts.db"
CELL_POPS = ['b_cell', 'cd8_t_cell', 'cd4_t_cell', 'nk_cell', 'monocyte']


def get_connection():
    return sqlite3.connect(DB_PATH)


# ─── Part 2: Frequency Summary ────────────────────────────────────────────────

def get_frequency_summary():
    """Return long-format DataFrame with relative frequency of each cell population per sample."""
    conn = get_connection()
    df = pd.read_sql("""
        SELECT s.sample_id AS sample,
               cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte
        FROM samples s
        JOIN cell_counts cc ON s.sample_id = cc.sample_id
    """, conn)
    conn.close()

    df['total_count'] = df[CELL_POPS].sum(axis=1)
    rows = []
    for pop in CELL_POPS:
        tmp = df[['sample', 'total_count', pop]].copy()
        tmp.columns = ['sample', 'total_count', 'count']
        tmp['population'] = pop
        tmp['percentage'] = (tmp['count'] / tmp['total_count'] * 100).round(4)
        rows.append(tmp)

    result = pd.concat(rows)[['sample', 'total_count', 'population', 'count', 'percentage']]
    return result.reset_index(drop=True)


# ─── Part 3: Statistical Analysis ─────────────────────────────────────────────

def get_melanoma_miraclib_pbmc():
    """Get frequency summary for melanoma PBMC patients on miraclib."""
    conn = get_connection()
    df = pd.read_sql("""
        SELECT s.sample_id AS sample, sub.response,
               cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte
        FROM samples s
        JOIN subjects sub ON s.subject_id = sub.subject_id
        JOIN cell_counts cc ON s.sample_id = cc.sample_id
        WHERE sub.condition = 'melanoma'
          AND sub.treatment = 'miraclib'
          AND s.sample_type = 'PBMC'
          AND sub.response IN ('yes', 'no')
    """, conn)
    conn.close()

    df['total_count'] = df[CELL_POPS].sum(axis=1)
    for pop in CELL_POPS:
        df[f'{pop}_pct'] = df[pop] / df['total_count'] * 100
    return df


def run_statistical_tests():
    """Mann-Whitney U test comparing responders vs non-responders for each population."""
    df = get_melanoma_miraclib_pbmc()
    responders = df[df['response'] == 'yes']
    non_responders = df[df['response'] == 'no']

    results = []
    for pop in CELL_POPS:
        col = f'{pop}_pct'
        stat, pval = stats.mannwhitneyu(
            responders[col].dropna(),
            non_responders[col].dropna(),
            alternative='two-sided'
        )
        results.append({
            'population': pop,
            'responder_median': responders[col].median(),
            'non_responder_median': non_responders[col].median(),
            'u_statistic': stat,
            'p_value': pval,
            'significant': pval < 0.05
        })
    return pd.DataFrame(results)


# ─── Part 4: Subset Analysis ───────────────────────────────────────────────────

def get_melanoma_baseline_miraclib():
    """Melanoma PBMC samples at baseline (time=0) on miraclib."""
    conn = get_connection()
    df = pd.read_sql("""
        SELECT s.sample_id, sub.subject_id, s.sample_type,
               sub.project_id, sub.response, sub.sex,
               cc.b_cell, cc.cd8_t_cell, cc.cd4_t_cell, cc.nk_cell, cc.monocyte,
               s.time_from_treatment_start
        FROM samples s
        JOIN subjects sub ON s.subject_id = sub.subject_id
        JOIN cell_counts cc ON s.sample_id = cc.sample_id
        WHERE sub.condition = 'melanoma'
          AND sub.treatment = 'miraclib'
          AND s.sample_type = 'PBMC'
          AND s.time_from_treatment_start = 0
    """, conn)
    conn.close()
    return df


def get_subset_summary():
    df = get_melanoma_baseline_miraclib()
    by_project = df.groupby('project_id').size().reset_index(name='sample_count')
    by_response = df.groupby('response').agg(subjects=('subject_id','nunique')).reset_index()
    by_sex = df.groupby('sex').agg(subjects=('subject_id','nunique')).reset_index()
    return by_project, by_response, by_sex


def avg_bcell_melanoma_male_responders():
    df = get_melanoma_baseline_miraclib()
    filtered = df[(df['sex'] == 'M') & (df['response'] == 'yes')]
    return round(filtered['b_cell'].mean(), 2)
