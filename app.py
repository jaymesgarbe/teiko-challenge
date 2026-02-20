"""
app.py - Interactive Dash dashboard for immune cell population analysis.
Run: python app.py
"""

import dash
from dash import dcc, html, dash_table, Input, Output
import plotly.graph_objects as go
import plotly.express as px
import pandas as pd
import numpy as np

# Make sure DB exists
import os
if not os.path.exists("cell_counts.db"):
    import subprocess
    subprocess.run(["python", "load_data.py"], check=True)

from analysis import (
    get_frequency_summary,
    get_melanoma_miraclib_pbmc,
    run_statistical_tests,
    get_subset_summary,
    avg_bcell_melanoma_male_responders,
    CELL_POPS,
)

# ─── Pre-compute data ──────────────────────────────────────────────────────────
freq_df = get_frequency_summary()
stat_df = run_statistical_tests()
by_project, by_response, by_sex = get_subset_summary()
avg_bcell = avg_bcell_melanoma_male_responders()

app = dash.Dash(__name__, title="Loblaw Bio - Immune Cell Analysis")

COLORS = {
    'bg': '#0f1117',
    'card': '#1a1d27',
    'border': '#2d3147',
    'accent': '#6366f1',
    'text': '#e2e8f0',
    'muted': '#94a3b8',
    'yes': '#22d3ee',
    'no': '#f43f5e',
}

POP_COLORS = px.colors.qualitative.Set2

card_style = {
    'backgroundColor': COLORS['card'],
    'border': f"1px solid {COLORS['border']}",
    'borderRadius': '12px',
    'padding': '20px',
    'marginBottom': '20px',
}


def stat_card(title, value, subtitle=""):
    return html.Div([
        html.P(title, style={'color': COLORS['muted'], 'fontSize': '13px', 'marginBottom': '4px'}),
        html.H3(str(value), style={'color': COLORS['accent'], 'margin': '0', 'fontSize': '28px'}),
        html.P(subtitle, style={'color': COLORS['muted'], 'fontSize': '12px', 'marginTop': '4px'}),
    ], style={**card_style, 'textAlign': 'center', 'flex': '1'})


# ─── Build boxplot ─────────────────────────────────────────────────────────────
def build_boxplot():
    df = get_melanoma_miraclib_pbmc()
    fig = go.Figure()
    for pop, color in zip(CELL_POPS, POP_COLORS):
        col = f'{pop}_pct'
        for resp, dash_style, marker in [('yes', 'solid', 'circle'), ('no', 'dot', 'x')]:
            sub = df[df['response'] == resp][col].dropna()
            fig.add_trace(go.Box(
                y=sub,
                name=f"{pop}<br>{'Responder' if resp=='yes' else 'Non-responder'}",
                marker_color=COLORS['yes'] if resp == 'yes' else COLORS['no'],
                line_color=COLORS['yes'] if resp == 'yes' else COLORS['no'],
                fillcolor=f"rgba{tuple(int(COLORS['yes' if resp=='yes' else 'no'].lstrip('#')[i:i+2], 16) for i in (0,2,4)) + (0.2,)}",
                boxmean='sd',
                legendgroup=resp,
                legendgrouptitle_text='Responders' if resp == 'yes' else 'Non-responders',
                showlegend=True,
            ))
    fig.update_layout(
        template='plotly_dark',
        paper_bgcolor=COLORS['bg'],
        plot_bgcolor=COLORS['card'],
        font_color=COLORS['text'],
        title='Cell Population Frequencies: Responders vs Non-Responders<br><sup>Melanoma PBMC patients on miraclib</sup>',
        yaxis_title='Relative Frequency (%)',
        boxmode='group',
        legend=dict(bgcolor='rgba(0,0,0,0)'),
        margin=dict(t=80, b=50),
    )
    return fig


# ─── Build stats table figure ──────────────────────────────────────────────────
def build_stats_table():
    df = stat_df.copy()
    df['p_value'] = df['p_value'].apply(lambda x: f"{x:.4e}")
    df['responder_median'] = df['responder_median'].round(2)
    df['non_responder_median'] = df['non_responder_median'].round(2)
    df['significant'] = df['significant'].map({True: '✓ Yes', False: '✗ No'})
    df.columns = ['Population', 'Responder Median %', 'Non-Responder Median %', 'U Statistic', 'P-Value', 'Significant (p<0.05)']
    return df


# ─── Part 4 charts ────────────────────────────────────────────────────────────
def build_subset_charts():
    fig_proj = px.bar(
        by_project, x='project_id', y='sample_count',
        color_discrete_sequence=[COLORS['accent']],
        labels={'project_id': 'Project', 'sample_count': 'Sample Count'},
        title='Baseline Samples per Project',
        template='plotly_dark',
    )
    fig_proj.update_layout(paper_bgcolor=COLORS['bg'], plot_bgcolor=COLORS['card'])

    fig_resp = px.pie(
        by_response, names='response', values='subjects',
        color='response', color_discrete_map={'yes': COLORS['yes'], 'no': COLORS['no']},
        title='Responders vs Non-Responders',
        template='plotly_dark',
        hole=0.4,
    )
    fig_resp.update_layout(paper_bgcolor=COLORS['bg'], font_color=COLORS['text'])

    fig_sex = px.pie(
        by_sex, names='sex', values='subjects',
        color='sex', color_discrete_sequence=[COLORS['accent'], '#f59e0b'],
        title='Male vs Female Subjects',
        template='plotly_dark',
        hole=0.4,
    )
    fig_sex.update_layout(paper_bgcolor=COLORS['bg'], font_color=COLORS['text'])

    return fig_proj, fig_resp, fig_sex


fig_box = build_boxplot()
stats_table_df = build_stats_table()
fig_proj, fig_resp, fig_sex = build_subset_charts()

# ─── Layout ────────────────────────────────────────────────────────────────────
app.layout = html.Div(style={'backgroundColor': COLORS['bg'], 'minHeight': '100vh', 'fontFamily': 'Inter, system-ui, sans-serif', 'color': COLORS['text'], 'padding': '0'}, children=[

    # Header
    html.Div([
        html.H1("🧬 Immune Cell Population Analysis", style={'color': COLORS['text'], 'margin': '0', 'fontSize': '24px'}),
        html.P("Clinical Trial Dashboard — Loblaw Bio", style={'color': COLORS['muted'], 'margin': '4px 0 0 0', 'fontSize': '14px'}),
    ], style={'backgroundColor': COLORS['card'], 'padding': '20px 32px', 'borderBottom': f"1px solid {COLORS['border']}"}),

    html.Div(style={'padding': '24px 32px'}, children=[

        # ── Section 1: Key Stats ──────────────────────────────────────────────
        html.H2("Overview", style={'color': COLORS['text'], 'fontSize': '18px', 'marginBottom': '12px'}),
        html.Div([
            stat_card("Total Samples", f"{freq_df['sample'].nunique():,}"),
            stat_card("Cell Populations", "5"),
            stat_card("Avg B-Cell (Melanoma Male Responders, t=0)", f"{avg_bcell:,.2f}", "cells"),
        ], style={'display': 'flex', 'gap': '16px'}),

        # ── Section 2: Frequency Table ────────────────────────────────────────
        html.Div([
            html.H2("Part 2 — Cell Population Frequencies", style={'color': COLORS['text'], 'fontSize': '18px', 'marginBottom': '8px'}),
            html.P("Relative frequency of each immune cell population per sample.", style={'color': COLORS['muted'], 'fontSize': '13px', 'marginBottom': '12px'}),

            html.Div([
                html.Label("Filter by Population:", style={'color': COLORS['muted'], 'fontSize': '13px', 'marginRight': '8px'}),
                dcc.Dropdown(
                    id='pop-filter',
                    options=[{'label': 'All', 'value': 'All'}] + [{'label': p, 'value': p} for p in CELL_POPS],
                    value='All',
                    clearable=False,
                    style={'width': '220px', 'backgroundColor': COLORS['card'], 'color': '#000'},
                ),
            ], style={'display': 'flex', 'alignItems': 'center', 'marginBottom': '12px'}),

            dash_table.DataTable(
                id='freq-table',
                columns=[{'name': c, 'id': c} for c in ['sample', 'total_count', 'population', 'count', 'percentage']],
                data=freq_df.head(200).to_dict('records'),
                page_size=15,
                page_action='native',
                sort_action='native',
                filter_action='native',
                style_table={'overflowX': 'auto'},
                style_header={'backgroundColor': COLORS['border'], 'color': COLORS['text'], 'fontWeight': '600', 'border': 'none'},
                style_cell={'backgroundColor': COLORS['card'], 'color': COLORS['text'], 'border': f"1px solid {COLORS['border']}", 'padding': '8px 12px', 'fontSize': '13px'},
                style_data_conditional=[{'if': {'row_index': 'odd'}, 'backgroundColor': '#1e2236'}],
            ),
        ], style=card_style),

        # ── Section 3: Statistical Analysis ──────────────────────────────────
        html.Div([
            html.H2("Part 3 — Responders vs Non-Responders", style={'color': COLORS['text'], 'fontSize': '18px', 'marginBottom': '4px'}),
            html.P("Melanoma patients on miraclib — PBMC samples only. Mann-Whitney U test.", style={'color': COLORS['muted'], 'fontSize': '13px', 'marginBottom': '16px'}),

            dcc.Graph(figure=fig_box, style={'marginBottom': '20px'}),

            html.H3("Statistical Test Results", style={'color': COLORS['text'], 'fontSize': '15px', 'marginBottom': '8px'}),
            dash_table.DataTable(
                data=stats_table_df.to_dict('records'),
                columns=[{'name': c, 'id': c} for c in stats_table_df.columns],
                style_table={'overflowX': 'auto'},
                style_header={'backgroundColor': COLORS['border'], 'color': COLORS['text'], 'fontWeight': '600', 'border': 'none'},
                style_cell={'backgroundColor': COLORS['card'], 'color': COLORS['text'], 'border': f"1px solid {COLORS['border']}", 'padding': '8px 12px', 'fontSize': '13px'},
                style_data_conditional=[
                    {'if': {'row_index': 'odd'}, 'backgroundColor': '#1e2236'},
                    {'if': {'filter_query': '{Significant (p<0.05)} = "✓ Yes"'}, 'color': COLORS['yes'], 'fontWeight': '600'},
                ],
            ),
        ], style=card_style),

        # ── Section 4: Subset Analysis ────────────────────────────────────────
        html.Div([
            html.H2("Part 4 — Melanoma Baseline Subset (miraclib, PBMC, t=0)", style={'color': COLORS['text'], 'fontSize': '18px', 'marginBottom': '16px'}),
            html.Div([
                dcc.Graph(figure=fig_proj, style={'flex': '1'}),
                dcc.Graph(figure=fig_resp, style={'flex': '1'}),
                dcc.Graph(figure=fig_sex, style={'flex': '1'}),
            ], style={'display': 'flex', 'gap': '16px'}),
        ], style=card_style),

    ]),
])


# ─── Callbacks ────────────────────────────────────────────────────────────────
@app.callback(Output('freq-table', 'data'), Input('pop-filter', 'value'))
def filter_table(pop):
    if pop == 'All':
        return freq_df.head(200).to_dict('records')
    return freq_df[freq_df['population'] == pop].head(200).to_dict('records')


if __name__ == '__main__':
    app.run(debug=False, host='0.0.0.0', port=8050)
