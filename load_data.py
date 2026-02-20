"""
load_data.py - Initialize SQLite database and load cell-count.csv data.

Schema Design:
- projects: unique project identifiers
- subjects: patient-level data (demographics, treatment, response)
- samples: sample-level metadata linked to subjects
- cell_counts: cell population counts per sample (normalized)

This normalized design scales well: adding projects is just new rows in projects/subjects/samples.
New cell types can be added as columns or via a long-format extension table.
"""

import sqlite3
import pandas as pd
import os

DB_PATH = "cell_counts.db"
CSV_PATH = "cell-count.csv"


def init_db(conn):
    cursor = conn.cursor()
    cursor.executescript("""
        PRAGMA foreign_keys = ON;

        CREATE TABLE IF NOT EXISTS projects (
            project_id TEXT PRIMARY KEY
        );

        CREATE TABLE IF NOT EXISTS subjects (
            subject_id TEXT PRIMARY KEY,
            project_id TEXT NOT NULL REFERENCES projects(project_id),
            condition TEXT,
            age INTEGER,
            sex TEXT,
            treatment TEXT,
            response TEXT
        );

        CREATE TABLE IF NOT EXISTS samples (
            sample_id TEXT PRIMARY KEY,
            subject_id TEXT NOT NULL REFERENCES subjects(subject_id),
            sample_type TEXT,
            time_from_treatment_start INTEGER
        );

        CREATE TABLE IF NOT EXISTS cell_counts (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            sample_id TEXT NOT NULL REFERENCES samples(sample_id),
            b_cell INTEGER,
            cd8_t_cell INTEGER,
            cd4_t_cell INTEGER,
            nk_cell INTEGER,
            monocyte INTEGER
        );
    """)
    conn.commit()


def load_data(conn, csv_path):
    df = pd.read_csv(csv_path)

    cursor = conn.cursor()

    # Projects
    projects = df['project'].unique()
    cursor.executemany("INSERT OR IGNORE INTO projects VALUES (?)", [(p,) for p in projects])

    # Subjects (one row per unique subject)
    subjects = df.groupby('subject').first().reset_index()
    subject_rows = subjects[['subject','project','condition','age','sex','treatment','response']].values.tolist()
    cursor.executemany(
        "INSERT OR IGNORE INTO subjects (subject_id, project_id, condition, age, sex, treatment, response) VALUES (?,?,?,?,?,?,?)",
        subject_rows
    )

    # Samples
    sample_cols = ['sample','subject','sample_type','time_from_treatment_start']
    sample_rows = df[sample_cols].drop_duplicates().values.tolist()
    cursor.executemany(
        "INSERT OR IGNORE INTO samples (sample_id, subject_id, sample_type, time_from_treatment_start) VALUES (?,?,?,?)",
        sample_rows
    )

    # Cell counts
    cell_cols = ['sample','b_cell','cd8_t_cell','cd4_t_cell','nk_cell','monocyte']
    cell_rows = df[cell_cols].values.tolist()
    cursor.executemany(
        "INSERT INTO cell_counts (sample_id, b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte) VALUES (?,?,?,?,?,?)",
        cell_rows
    )

    conn.commit()
    print(f"Loaded {len(df)} rows into {DB_PATH}")


if __name__ == "__main__":
    if os.path.exists(DB_PATH):
        os.remove(DB_PATH)
    conn = sqlite3.connect(DB_PATH)
    init_db(conn)
    load_data(conn, CSV_PATH)
    conn.close()
    print("Database initialized successfully.")
