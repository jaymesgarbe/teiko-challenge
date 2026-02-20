# Loblaw Bio — Immune Cell Population Analysis

Interactive dashboard analyzing immune cell populations from a clinical trial dataset.

## Setup & Running

```bash
# Install dependencies
pip install pandas plotly dash scipy

# Load data into SQLite (creates cell_counts.db)
python load_data.py

# Launch dashboard
python app.py
# Open http://localhost:8050
```

> **GitHub Codespaces**: Forward port 8050. The app auto-initializes the DB on first run.

## Database Schema

```
projects      (project_id)
subjects      (subject_id, project_id, condition, age, sex, treatment, response)
samples       (sample_id, subject_id, sample_type, time_from_treatment_start)
cell_counts   (id, sample_id, b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte)
```

**Rationale**: The schema is normalized into 4 tables to avoid redundancy and scale well:
- `projects` and `subjects` separate demographic/treatment metadata from sample data, so hundreds of projects with thousands of subjects don't repeat project info per row.
- `samples` is distinct from `subjects` because one patient can have multiple longitudinal samples.
- `cell_counts` is a dedicated table, making it easy to add new cell types as columns or rows without touching patient metadata.
- Foreign keys enforce referential integrity.
- **Scaling**: With hundreds of projects and millions of samples, you'd add indexes on `(condition, treatment, sample_type, time_from_treatment_start)` and `(subject_id)` for fast analytical queries. The schema maps directly to a data warehouse star schema (facts = cell_counts, dims = samples/subjects/projects).

## Code Structure

```
load_data.py   - DB initialization & CSV ingest (standalone script)
analysis.py    - All analytical logic (frequency summary, stats tests, subset queries)
app.py         - Dash dashboard consuming analysis.py functions
cell-count.csv - Source data
cell_counts.db - Generated SQLite DB (after running load_data.py)
```

**Design philosophy**: `load_data.py` is kept minimal and standalone per requirements. `analysis.py` contains pure analytical functions with no UI dependencies, making them independently testable. `app.py` is purely presentation — it calls analysis functions and renders results. This separation means the analysis logic can be reused in notebooks, reports, or other frontends.

## Key Findings

- **Average B cells (Melanoma males, responders, baseline)**: **10401.28**
- Statistical tests (Mann-Whitney U) identify which populations differ significantly between responders and non-responders in melanoma patients on miraclib.
