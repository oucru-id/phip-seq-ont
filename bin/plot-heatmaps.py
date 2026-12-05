#!/usr/bin/env python3
"""Interactive heatmaps of virus scores and per-peptide z-scores.

Two subcommands:

  virus-scores   species by sample, from the merged virus score table
  zscores        peptides by sample, one view per organism, chosen from a
                 dropdown

The z-score heatmap used to assume three things it never checked: that the
z-score columns were in sample-table order (it overwrote their names on that
basis), that the peptide table's row number equalled the peptide id (it joined
on row position), and that at least one file and one organism existed (it
indexed [0] into both). Sample names are now read from the matrix itself,
peptides are joined by id, and an empty input is an error with a message.

The caption under the z-score plot used to be hardcoded study text ("B =
Baseline E = Endline neg1 & neg2 = Negative Controls"). It is now an option
with no default.
"""

import argparse
import sys

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="plot", required=True)

    vs = sub.add_parser("virus-scores")
    vs.add_argument("--scores", required=True, help="Merged virus score table")
    vs.add_argument("--zmax", type=float, default=None, help="Top of the colour scale; default is the data maximum")
    vs.add_argument("--output", required=True)

    zs = sub.add_parser("zscores")
    zs.add_argument("--zscore", required=True, help="Wide z-score matrix, columns are samples")
    zs.add_argument("--peptide-table", required=True)
    zs.add_argument("--group-column", default="Organism", help="One dropdown entry per value of this column")
    zs.add_argument("--zmax", type=float, default=None, help="Cap the colour scale; hover still shows the real value")
    zs.add_argument("--caption", default="", help="Optional text under the plot")
    zs.add_argument("--output", required=True)

    return parser.parse_args(argv)


def plot_virus_scores(args):
    scores = pd.read_csv(args.scores, index_col=0)
    if scores.empty:
        print(f"{args.scores}: no virus scores to plot", file=sys.stderr)
        return 1

    zmax = args.zmax if args.zmax is not None else max(1, int(scores.to_numpy().max()))
    fig = px.imshow(
        scores,
        labels=dict(x="Sample", y=scores.index.name or "Group", color="Virus score"),
        color_continuous_scale="Viridis",
        aspect="auto",
        zmin=0,
        zmax=zmax,
    )
    fig.update_layout(
        title="Virus scores",
        height=max(500, 22 * len(scores)),
        width=max(700, 90 * scores.shape[1] + 300),
        yaxis=dict(tickfont=dict(size=10)),
        xaxis=dict(tickangle=35),
    )
    fig.write_html(args.output, include_plotlyjs=True)
    print(f"[plot-heatmaps] virus scores: {scores.shape[0]} groups x {scores.shape[1]} samples")
    return 0


def peptide_label(row):
    parts = [f"peptide {row.peptide_id}"]
    for column in ("Protein", "Prot_Start"):
        value = getattr(row, column, None)
        if value is not None and str(value) not in ("", "nan"):
            parts.append(f"{column.lower()} {value}")
    return ", ".join(parts)


def plot_zscores(args):
    zscores = pd.read_csv(args.zscore, index_col=0).apply(pd.to_numeric, errors="coerce")
    if zscores.empty:
        print(f"{args.zscore}: no z-scores to plot", file=sys.stderr)
        return 1
    samples = list(zscores.columns)

    peptides = pd.read_csv(args.peptide_table, low_memory=False)
    id_column = next((c for c in ("peptide_id", "id") if c in peptides.columns), None)
    if id_column is None:
        print(f"{args.peptide_table}: needs a 'peptide_id' or 'id' column", file=sys.stderr)
        return 1
    if args.group_column not in peptides.columns:
        print(f"{args.peptide_table}: no column '{args.group_column}'", file=sys.stderr)
        return 1
    peptides = peptides.rename(columns={id_column: "peptide_id"})

    # Join on the peptide id, never on row position.
    merged = peptides.merge(zscores, left_on="peptide_id", right_index=True, how="inner")
    if merged.empty:
        print(
            "no peptide ids are shared between the z-score matrix and the peptide table",
            file=sys.stderr,
        )
        return 1

    groups = sorted(merged[args.group_column].dropna().astype(str).unique())
    if not groups:
        print(f"no values in '{args.group_column}' to group peptides by", file=sys.stderr)
        return 1

    traces, buttons = [], []
    for position, group in enumerate(groups):
        block = merged[merged[args.group_column].astype(str) == group]
        labels = [peptide_label(row) for row in block.itertuples(index=False)]
        traces.append(
            go.Heatmap(
                z=block[samples].to_numpy(),
                x=samples,
                y=labels,
                coloraxis="coloraxis",
                visible=position == 0,
                name=group,
                hovertemplate="Sample %{x}<br>%{y}<br>z = %{z:.2f}<extra></extra>",
            )
        )
        buttons.append(
            dict(
                label=group,
                method="update",
                args=[
                    {"visible": [i == position for i in range(len(groups))]},
                    {"title": f"z-scores: {group}"},
                ],
            )
        )

    coloraxis = dict(colorscale="Viridis", colorbar=dict(title="z-score"))
    if args.zmax is not None:
        coloraxis.update(cmin=0, cmax=args.zmax)

    layout = dict(
        title=f"z-scores: {groups[0]}",
        updatemenus=[dict(active=0, buttons=buttons, direction="down", x=0.5,
                          xanchor="center", y=1.12, yanchor="bottom")],
        coloraxis=coloraxis,
        xaxis=dict(title="Sample", tickangle=35),
        yaxis=dict(title="Peptide", automargin=True),
        height=900,
    )
    if args.caption:
        layout["annotations"] = [
            dict(text=args.caption, xref="paper", yref="paper", x=0.5, y=-0.15,
                 showarrow=False, xanchor="center")
        ]

    go.Figure(data=traces, layout=layout).write_html(args.output, include_plotlyjs=True)
    print(
        f"[plot-heatmaps] z-scores: {len(merged)} peptides in {len(groups)} groups x "
        f"{len(samples)} samples"
    )
    return 0


def main(argv=None):
    args = parse_args(argv)
    if args.plot == "virus-scores":
        return plot_virus_scores(args)
    return plot_zscores(args)


if __name__ == "__main__":
    sys.exit(main())
