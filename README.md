# Immune Cell Population Analysis

Helps Mr. Bob Lablow at Loblaw Bio understand how his drug candidate miraclib affects immune cell populations, using `cell-count.csv`.

## How to run / reproduce outputs

```
make setup       # installs all the dependencies from requirements.txt
make pipeline    # builds cell-count.db, runs Parts 2 to 4, writes output/
make dashboard   # starts the streamlit dashboard at http://localhost:8501
```

`make pipeline` runs `load_data.py` (Part 1: builds the SQLite database) then
`analysis.py` (Parts 2-4: writes tables and plots into `output/`), start to finish, with no manual steps. 
`make dashboard` just reads those output files, so run `make pipeline` at least once first. 


## Output files

Everything analysis.py produces has been named after the part it answers:

| File | Part | What it is |
|---|---|---|
| `cell-count.db` | Part 1 | SQLite database built by `load_data.py` |
| `output/part2_frequencies.csv` | Part 2 | sample, total_count, population, count, percentage |
| `output/part3_boxplot.png` | Part 3 | boxplot of relative frequency by population, responders vs non-responders |
| `output/part3_stats.csv` | Part 3 | statistical analyses table|
| `output/part4_samples_by_project.csv` | Part 4.1 | # baseline samples per project |
| `output/part4_subjects_by_response.csv` | Part 4.2 | # baseline subjects, responders vs non-responders |
| `output/part4_subjects_by_sex.csv` | Part 4.3 | # baseline subjects, male vs female |

### Part 3 stats table

Restricted to melanoma + miraclib + PBMC samples, as asked. For each
population: `n_responder`/`n_non_responder`, `mean_responder_pct`/
`mean_non_responder_pct`, `median_responder_pct`/`median_non_responder_pct`, `mean_diff_pct` (responder mean minus non-responder mean), the Mann-Whitney U `u_statistic` and raw `p_value`, a `p_value_adj` (Benjamini-Hochberg FDR correction across the 5 populations, since we're running 5 tests at once), and a `significant` column (`yes` if `p_value_adj < 0.05`, else `no`).

I used Mann-Whitney U rather than a t-test since cell frequencies aren't guaranteed to be normal and group sizes differ. The adjusted p-value is reported as the basis for `significant` rather than the raw one, since testing all 5 populations at once inflates the false-positive rate; the raw p-value is kept in the table too so a reviewer can see both. On this dataset, `cd4_t_cell` has the lowest raw p-value (0.0134) but none of the 5 populations stay significant after FDR correction.

## Database schema

Four tables, one per level of nesting in the data (project -> subject ->
sample -> cell counts):

- **projects**(project_id)
- **subjects**(subject_id, project_id, condition, age, sex, treatment, response)
- **samples**(sample_id, subject_id, sample_type, time_from_treatment_start)
- **cell_counts**(sample_id, population, count)

The original csv is wide (one column per cell population) and repeats
subject metadata on every row of that subject's samples. Splitting it
this way ensures subject-level facts (condition, treatment, response, age, sex) are stored once per subject instead of once per sample, and cell populations live as rows instead of columns.

**Why this scales:** adding a new project or subject is just new rows, no schema change. Adding a new cell population (a 6th marker, say) is also just new rows in `cell_counts`, not a new column and not a migration.
With hundreds of projects and thousands of samples this matters because
it's the same schema whether there are 5 populations or 50, and you can
index `cell_counts(population)` or `subjects(condition, treatment)` to
keep aggregate queries (like Part 3/4) fast without touching the schema.
A wide table would need an `ALTER TABLE` (and a code change) every time a new population is added, and would duplicate subject metadata across
every sample row, which is wasted space and a data-integrity risk
(same subject's age/sex could disagree across rows). The normalized
version also composes cleanly with new analytics later, e.g. joining in
a new `assays` table or adding per-marker QC flags, without reshaping
what's already there.

## Code structure

- `load_data.py`: Part 1. csv in, `cell-count.db` out. Only job is
  building the schema and loading it. Runs directly with
  `python load_data.py`, no arguments.
- `analysis.py`: Parts 2-4. Reads the db, answers each part, writes
  results into `output/` with part-numbered filenames (see table above).
- `dashboard.py`: Streamlit app that displays what's in `output/`.

Kept as three small scripts, each with one job, so `make pipeline` can
run start to finish with no manual intervention and no interactive
plotting backend (matplotlib is set to the non-interactive `Agg` backend
for exactly this reason). The dashboard is separate from the analysis so
the `make pipeline` run never needs a browser, and the
dashboard never needs to recompute anything but rather just reads the CSVs and PNG that are already sitting in `output/`.

## Dashboard

Run `make dashboard` and open http://localhost:8501.
Here is a link to a running instance: https://friendly-engine-5grjj5g49wjh44rr-8501.app.github.dev/



