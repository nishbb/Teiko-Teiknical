"""
Part 1:
This python programm builds  SQLite database file: cell-count.db from cell-count.csv.
THe given csv file is one row per sample, with subject and project metadata repeated
on every row and the five cell counts as separate columns. I wanted to split that
into four normalized tables so metadata isn't duplicated and new cell populations 
or projects don't require schemsa changes.

Run it using the command: python load_data.py
"""
import sqlite3
import pandas as pd

CSV_PATH = "cell-count.csv"
DB_PATH = "cell-count.db"

POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]

SCHEMA = """
DROP TABLE IF EXISTS cell_counts;
DROP TABLE IF EXISTS samples;
DROP TABLE IF EXISTS subjects;
DROP TABLE IF EXISTS projects;

CREATE TABLE projects (
    project_id TEXT PRIMARY KEY
);

CREATE TABLE subjects (
    subject_id TEXT PRIMARY KEY,
    project_id TEXT REFERENCES projects(project_id),
    condition TEXT,
    age INTEGER,
    sex TEXT,
    treatment TEXT,
    response TEXT
);

CREATE TABLE samples (
    sample_id TEXT PRIMARY KEY,
    subject_id TEXT REFERENCES subjects(subject_id),
    sample_type TEXT,
    time_from_treatment_start INTEGER
);

CREATE TABLE cell_counts (
    sample_id TEXT REFERENCES samples(sample_id),
    population TEXT,
    count INTEGER,
    PRIMARY KEY (sample_id, population)
);
"""


def main():
    df = pd.read_csv(CSV_PATH)
    conn = sqlite3.connect(DB_PATH)
    conn.executescript(SCHEMA)

    projects = df[["project"]].drop_duplicates()
    projects.columns = ["project_id"]
    projects.to_sql("projects", conn, if_exists="append", index=False)

    subjects = df[["subject", "project", "condition", "age", "sex", "treatment", "response"]].drop_duplicates()
    subjects.columns = ["subject_id", "project_id", "condition", "age", "sex", "treatment", "response"]
    subjects.to_sql("subjects", conn, if_exists="append", index=False)

    samples = df[["sample", "subject", "sample_type", "time_from_treatment_start"]]
    samples.columns = ["sample_id", "subject_id", "sample_type", "time_from_treatment_start"]
    samples.to_sql("samples", conn, if_exists="append", index=False)

    counts = df.melt(id_vars=["sample"], value_vars=POPULATIONS, var_name="population", value_name="count")
    counts.columns = ["sample_id", "population", "count"]
    counts.to_sql("cell_counts", conn, if_exists="append", index=False)

    conn.close()
    print(f"loaded {len(df)} samples, {len(subjects)} subjects, {len(projects)} projects into {DB_PATH}")


if __name__ == "__main__":
    main()
