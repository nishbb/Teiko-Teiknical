"""
Parts 2 to 4: 
This python program displays a summary table of the relative frequency of each cell population,
responder vs non-responder statisical analysis, and the baseline melanoma/miraclib subset counts. 
It reads from the cell-count.db database (run load_data.py first) and writes everything a reviewer 
needs into output/, with each file named after the part it answers.

Run it using the command: python analysis.py
"""
import os
import sqlite3

import matplotlib
matplotlib.use("Agg")  
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import mannwhitneyu

DB_PATH = "cell-count.db"
OUT_DIR = "output"
ALPHA = 0.05  


def load_long_table(conn):
    """One row per (sample, population), with subject/sample metadata attached."""
    query = """
    SELECT s.sample_id AS sample, sub.subject_id, sub.project_id, sub.condition,
           sub.sex, sub.treatment, sub.response, s.sample_type,
           s.time_from_treatment_start, cc.population, cc.count
    FROM cell_counts cc
    JOIN samples s ON s.sample_id = cc.sample_id
    JOIN subjects sub ON sub.subject_id = s.subject_id
    """
    return pd.read_sql(query, conn)


def benjamini_hochberg(pvals):
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = pvals[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]  # enforce monotonicity
    adjusted = np.empty(n)
    adjusted[order] = np.clip(ranked, 0, 1)
    return adjusted


def part2_frequencies(df):
    totals = df.groupby("sample")["count"].transform("sum")
    freq = df[["sample", "population", "count"]].copy()
    freq["total_count"] = totals
    freq["percentage"] = (freq["count"] / freq["total_count"] * 100).round(2)
    freq = freq[["sample", "total_count", "population", "count", "percentage"]]
    freq.to_csv(f"{OUT_DIR}/part2_frequencies.csv", index=False)
    return freq


def part3_response_stats(freq, df):
    meta = df[["sample", "condition", "treatment", "response", "sample_type"]].drop_duplicates()
    subset = freq.merge(meta, on="sample")
    subset = subset[
        (subset.condition == "melanoma")
        & (subset.treatment == "miraclib")
        & (subset.sample_type == "PBMC")
    ]

    plt.figure(figsize=(9, 5))
    sns.boxplot(data=subset, x="population", y="percentage", hue="response")
    plt.title("Melanoma / miraclib / PBMC: responders vs non-responders")
    plt.ylabel("relative frequency (%)")
    plt.tight_layout()
    plt.savefig(f"{OUT_DIR}/part3_boxplot.png")
    plt.close()

    rows = []
    for pop in sorted(subset.population.unique()):
        yes = subset[(subset.population == pop) & (subset.response == "yes")].percentage
        no = subset[(subset.population == pop) & (subset.response == "no")].percentage
        stat, p = mannwhitneyu(yes, no)
        rows.append(
            {
                "population": pop,
                "n_responder": len(yes),
                "n_non_responder": len(no),
                "mean_responder_pct": round(yes.mean(), 2),
                "mean_non_responder_pct": round(no.mean(), 2),
                "median_responder_pct": round(yes.median(), 2),
                "median_non_responder_pct": round(no.median(), 2),
                "mean_diff_pct": round(yes.mean() - no.mean(), 2),
                "u_statistic": round(stat, 1),
                "p_value": p,
            }
        )

    stats = pd.DataFrame(rows)
    stats["p_value_adj"] = benjamini_hochberg(stats["p_value"])
    stats["p_value"] = stats["p_value"].round(4)
    stats["p_value_adj"] = stats["p_value_adj"].round(4)
    stats["significant"] = np.where(stats["p_value_adj"] < ALPHA, "yes", "no")
    stats = stats.sort_values("p_value_adj").reset_index(drop=True)
    stats.to_csv(f"{OUT_DIR}/part3_stats.csv", index=False)
    return stats


def part4_baseline_subset(conn):
    query = """
    SELECT s.sample_id, sub.project_id, sub.subject_id, sub.sex, sub.response
    FROM samples s
    JOIN subjects sub ON sub.subject_id = s.subject_id
    WHERE sub.condition = 'melanoma'
      AND sub.treatment = 'miraclib'
      AND s.sample_type = 'PBMC'
      AND s.time_from_treatment_start = 0
    """
    baseline = pd.read_sql(query, conn)
    subjects = baseline.drop_duplicates("subject_id")

    by_project = baseline.groupby("project_id").size().rename("n_samples").reset_index()
    by_response = subjects.groupby("response").size().rename("n_subjects").reset_index()
    by_sex = subjects.groupby("sex").size().rename("n_subjects").reset_index()

    by_project.to_csv(f"{OUT_DIR}/part4_samples_by_project.csv", index=False)
    by_response.to_csv(f"{OUT_DIR}/part4_subjects_by_response.csv", index=False)
    by_sex.to_csv(f"{OUT_DIR}/part4_subjects_by_sex.csv", index=False)
    return by_project, by_response, by_sex


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    conn = sqlite3.connect(DB_PATH)

    df = load_long_table(conn)

    freq = part2_frequencies(df)
    print("Part 2: wrote output/part2_frequencies.csv\n", freq.head(), "\n")

    stats = part3_response_stats(freq, df)
    print("Part 3: wrote output/part3_boxplot.png and output/part3_stats.csv\n", stats, "\n")

    by_project, by_response, by_sex = part4_baseline_subset(conn)
    print("Part 4: wrote output/part4_samples_by_project.csv, part4_subjects_by_response.csv, part4_subjects_by_sex.csv")
    print(by_project, "\n", by_response, "\n", by_sex)

    conn.close()


if __name__ == "__main__":
    main()
