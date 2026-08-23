"""
Streamlit dashboard on top of the outputs from analysis.py.

Run it using the command: streamlit run dashboard.py

(Also make sure load_data.py and analysis.py have already been run once, or just run `make pipeline` first)
"""
import pandas as pd
import streamlit as st

st.set_page_config(page_title="Loblaw Bio - Immune Cell Analysis", layout="wide")
st.title("Immune Cell Population Analysis")

freq = pd.read_csv("output/part2_frequencies.csv")
stats = pd.read_csv("output/part3_stats.csv")
by_project = pd.read_csv("output/part4_samples_by_project.csv")
by_response = pd.read_csv("output/part4_subjects_by_response.csv")
by_sex = pd.read_csv("output/part4_subjects_by_sex.csv")

st.header("Part 2: cell population frequencies per sample")
sample_pick = st.selectbox("Sample", sorted(freq["sample"].unique()))
st.dataframe(freq[freq["sample"] == sample_pick], use_container_width=True)

st.header("Part 3: responders vs non-responders (melanoma, miraclib, PBMC)")
st.image("output/part3_boxplot.png")


def highlight_significant(row):
    color = "background-color: #d4edda" if row["significant"] == "yes" else ""
    return [color] * len(row)


st.dataframe(stats.style.apply(highlight_significant, axis=1), use_container_width=True)
st.caption(
    "Mann-Whitney U test per population, p-values FDR-adjusted (Benjamini-Hochberg). "
    "'significant' = adjusted p-value < 0.05."
)

st.header("Part 4: baseline melanoma + miraclib subset (time = 0)")
col1, col2, col3 = st.columns(3)
col1.subheader("Samples per project")
col1.dataframe(by_project, use_container_width=True)
col2.subheader("Subjects per response")
col2.dataframe(by_response, use_container_width=True)
col3.subheader("Subjects per sex")
col3.dataframe(by_sex, use_container_width=True)
