"""LaTeX table of the studies of the glimepiride model.

Writes the overview of the curated studies in `glimepiride_studies.tsv` as the
LaTeX table `glimepiride_studies.tex` next to this script.
"""

from pathlib import Path

import pandas as pd

LATEX_PATH = Path(__file__).parent
#: overview of the curated studies
TSV_PATH = LATEX_PATH / "glimepiride_studies.tsv"
#: the LaTeX table
TEX_PATH = LATEX_PATH / "glimepiride_studies.tex"

# The lines of the preamble and of the end of the table. Some lines end with a
# space, which is kept so that the table does not change.
LATEX_HEADER = "\n".join(
    [
        r"\begin{table}[H]",
        r"\centering",
        r"\tabcolsep=3.5pt\relax",
        r"\scriptsize",
        r"\begin{threeparttable} ",
        "",
        r"\caption{\textbf{Summary of studies for modeling.} ",
        r"Overview of study identifiers, PK-DB IDs, administration routes, "
        r"dosing regimens, doses [mg], co-administered drugs ",
        r"(\emph{Co-admin.}), and participant characteristics, including health "
        r"status, renal impairment (\emph{Ren. imp.}), ",
        r"type 2 diabetes mellitus (\emph{T2DM}), and the studied "
        r"genotypes\alleles (\emph{Alleles}).}",
        r"\label{table:curated_data_overview}",
        "",
        r"\begin{tabularx}{\textwidth}{",
        r"  p{2.8cm}  % Study",
        r"  p{1.7cm}  % PK-DB ID",
        r"  p{1.5cm}  % Route",
        r"  p{1.0cm}  % Dosing",
        r"  p{1.0cm}  % Dose [mg]",
        r"  p{1.8cm}  % Co-Admin",
        r"  p{1.1cm}  % Healthy",
        r"  p{0.8cm}  % Ren. imp.",
        r"  p{1.0cm}  % T2DM",
        r"  p{0.8cm}  % Alleles",
        r"}",
        r"\toprule",
    ]
)
LATEX_FOOTER = "\n".join(
    [
        r"\bottomrule",
        r"\end{tabularx}",
        "",
        r"\begin{tablenotes} ",
        r"\item [1] M1 metabolite was administered. ",
        r"\end{tablenotes}",
        "",
        r"\end{threeparttable} ",
        r"\end{table}",
    ]
)


def create_latex_table(df: pd.DataFrame) -> str:
    """Transform DataFrame into LaTeX table."""
    # Selecting needed columns
    df = df.loc[
        :,
        [
            "Study identifier",
            "PK-DB identifier",
            "dose route",
            "dosing",
            "dose [mg]",
            "co-administration",
            "healthy",
            "renal impairment",
            "diabetes mellitus 2",
            "Genotype",
        ],
    ].copy()

    # Renaming columns
    df = df.rename(
        columns={
            "Study identifier": "Study",
            "PK-DB identifier": "PK-DB ID",
            "dose route": "Route",
            "dosing": "Dosing",
            "dose [mg]": "Dose [mg]",
            "co-administration": "Co-admin.",
            "healthy": "Healthy",
            "renal impairment": "Ren. imp.",
            "diabetes mellitus 2": "T2DM",
            "Genotype": "Alleles",
        }
    )

    # Limit rows
    df = df.drop(df.index[4]).iloc[1:20].copy()

    # Convert True/False to checkmarks
    checkmark_columns = ["Healthy", "Ren. imp.", "T2DM"]
    for col in checkmark_columns:
        df[col] = df[col].apply(
            lambda x: r"\checkmark" if str(x).strip().upper() == "TRUE" else ""
        )

    # Column headers row
    column_names = df.columns.tolist()
    column_headers = " & ".join([f"\\textbf{{{col}}}" for col in column_names]) + r" \\"

    # Genotypes columns "*" -> "\textasteriskcentered"
    if "Alleles" in df.columns:
        df["Alleles"] = df["Alleles"].apply(
            lambda x: (
                x.replace("*", r"\textasteriskcentered") if isinstance(x, str) else x
            )
        )

    # LaTeX body
    latex_body = f"{column_headers}\n\\midrule\n"

    # "Badian1996" footnote
    footnote_marker = r"\tnote{1}"

    for _, row in df.iterrows():
        values = list(row.astype(str).values)

        if "Badian1996" in values[0]:
            values[0] = f"{values[0]} \\cite{{{values[0]}}}{footnote_marker}"
        else:
            values[0] = f"{values[0]} \\cite{{{values[0]}}}"

        # PK-DB ID to clickable link
        values[1] = f"\\href{{https://identifiers.org/pkdb:{values[1]}}}{{{values[1]}}}"

        # Converting leftover "TRUE" or "-" strings
        row_str = (
            " & ".join(
                v.replace("TRUE", r"\checkmark").replace("-", "") for v in values
            )
            + r" \\"
        )
        latex_body += row_str + "\n"

    # Combine all parts
    return LATEX_HEADER + "\n" + latex_body + LATEX_FOOTER


def write_latex_table(latex_path: Path, tsv_path: Path = TSV_PATH) -> None:
    """Write the LaTeX table of the studies.

    Args:
        latex_path: path of the LaTeX table.
        tsv_path: path of the overview of the studies.
    """
    # Load TSV file, NaN values as empty strings
    df = pd.read_csv(tsv_path, sep="\t").fillna("")

    # Save LaTeX table to file
    latex_path.write_text(create_latex_table(df), encoding="utf-8")


def main() -> None:
    """Write the LaTeX table of the studies next to this script."""
    write_latex_table(TEX_PATH)


if __name__ == "__main__":
    main()
