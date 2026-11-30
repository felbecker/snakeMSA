"""Correlation of the LDDT scores with SP-Score, TC and coverage.

For every tool of one or more runs, correlates each LDDT variant in the
results files with the reference-based SP-Score and TC, with the
structural alignment coverage and with the alignment length (number of
columns, read from the tool's alignment files). Reports Pearson r (with a
95% confidence interval), Spearman rho and Kendall tau-b, each with its
p value; p values below 0.05 are starred. By default only lddt_muscle_conf
and lddt_fm are used (--lddt selects others).

Run from the snakeMSA root directory, like summarize.py:

    python tools/lddt_correlation.py -i <run> [<run> ...]

Only samples a tool aligned successfully are used; -1 (not computed) counts
as missing. Each pair of scores uses the samples where both are present.
"""
import argparse
import glob
import io
import json
import os
import re
import sys
from typing import List, Set

import numpy as np
import pandas as pd
from scipy import stats


#: LDDT variants, current ones first. lddt, lddt_ref and lddt_core only
#: exist in older results.
LDDT_COLS = ["lddt_muscle", "lddt_muscle_L", "lddt_muscle_conf",
             "lddt_muscle_L_conf", "lddt_fm", "lddt", "lddt_ref",
             "lddt_core"]

#: LDDT variants correlated unless --lddt is given.
DEFAULT_LDDT_COLS = ["lddt_muscle_conf", "lddt_fm"]

#: Significance level; p values below it are marked with a star.
ALPHA = 0.05

#: Number of columns of the tool's alignment, read from
#: outputs/<run>/<tool>/alignments/ (not in the .out files).
ALN_LEN_COL = "aln_len"

#: Scores the LDDT variants are correlated with.
TARGET_COLS = ["SP-Score", "TC", "coverage", ALN_LEN_COL]

#: Minimum number of samples for a correlation.
MIN_N = 3

RESULT_COLS = ["n", "pearson_r", "pearson_p", "pearson_ci_low",
               "pearson_ci_high", "spearman_rho", "spearman_p",
               "kendall_tau", "kendall_p"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Correlate the LDDT scores of each tool with SP-Score, "
                    "TC and coverage."
    )
    parser.add_argument(
        '-i', nargs='+', type=str, required=True,
        help="One or more run names (supports wildcards with *)."
    )
    parser.add_argument(
        '--all', action='store_true',
        help="With several runs, use all tools of all runs instead of the "
             "tools common to all runs."
    )
    parser.add_argument(
        '--tools', nargs='+', type=str, metavar='TOOL',
        help="Restrict the output to these tools."
    )
    parser.add_argument(
        '--lddt', nargs='+', type=str, metavar='COL',
        help="LDDT columns to correlate (default: "
             f"{' '.join(DEFAULT_LDDT_COLS)}; available: "
             f"{', '.join(LDDT_COLS)})."
    )
    parser.add_argument(
        '--targets', nargs='+', type=str, metavar='COL',
        help="Columns to correlate the LDDT scores with (default: "
             f"{' '.join(TARGET_COLS)})."
    )
    parser.add_argument(
        '--pool_runs', action='store_true',
        help="Group by tool only, pooling the samples of all runs."
    )
    parser.add_argument(
        '--pooled_tools', action='store_true',
        help="Also report the samples of all tools pooled into one group "
             "(per run, unless --pool_runs)."
    )
    parser.add_argument(
        '--tsv', type=str, metavar='PATH',
        help="Also write all coefficients as a tab-separated table."
    )
    return parser.parse_args()


def expand_run_patterns(patterns: List[str]) -> List[str]:
    """Run names matching the patterns; '*' is matched against the configs
    that have a results directory."""
    runs = []
    for pattern in patterns:
        if '*' not in pattern:
            runs.append(pattern)
            continue
        for path in sorted(glob.glob(os.path.join("configs",
                                                  pattern + ".json"))):
            run = os.path.basename(path)[:-len(".json")]
            if os.path.isdir(os.path.join("results", run)):
                runs.append(run)
    return runs


def validate_run_names(runs: List[str]) -> None:
    for run in runs:
        if (not os.path.isdir(os.path.join("results", run))
                or not os.path.isfile(os.path.join("configs",
                                                   run + ".json"))):
            raise ValueError(f"Run {run} does not exist.")


def find_tools(runs: List[str], intersection: bool) -> Set[str]:
    """Tools of the runs according to their configs."""
    tools: Set[str] | None = None
    for run in runs:
        with open(os.path.join("configs", run + ".json")) as fh:
            run_tools = set(json.load(fh)["tools"].keys())
        if tools is None:
            tools = run_tools
        elif intersection:
            tools &= run_tools
        else:
            tools |= run_tools
    return tools or set()


def read_out_file(filename: str) -> pd.DataFrame:
    """A results/<run>/<tool>.out file as a data frame."""
    with open(filename) as fh:
        content = fh.read()
    # "N day[s], h:m:s" -> "total_h:m:s" keeps the space separated columns
    # aligned; snakemake benchmark columns are tab separated.
    content = re.sub(
        r'(\d+) days?,\s*(\d+):(\d+):(\d+)',
        lambda m: (f"{int(m.group(1)) * 24 + int(m.group(2))}:"
                   f"{m.group(3)}:{m.group(4)}"),
        content
    )
    content = content.replace('\t', ' ')
    return pd.read_csv(io.StringIO(content), index_col=False, sep=' ')


def alignment_length(path: str) -> float:
    """Number of columns of a FASTA alignment: the length of its first
    sequence. NaN if the file has no sequence."""
    length = 0
    in_first = False
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if in_first:
                    break
                in_first = True
            elif in_first:
                length += len(line.strip())
    return float(length) if in_first else np.nan


def alignment_lengths(run: str, tool: str,
                      samples: pd.Series) -> pd.Series:
    """Alignment length of each sample of a tool, NaN where the alignment
    file is missing. The file of a sample is the one whose name without its
    last extension is the sample name (as in summarize.py)."""
    aln_dir = os.path.join("outputs", run, tool, "alignments")
    files = {}
    if os.path.isdir(aln_dir):
        for name in os.listdir(aln_dir):
            files.setdefault(name.rsplit('.', 1)[0], name)
    lengths = [
        alignment_length(os.path.join(aln_dir, files[str(s)]))
        if str(s) in files else np.nan
        for s in samples
    ]
    missing = sum(str(s) not in files for s in samples)
    if missing:
        print(f"Warning: {run} / {tool}: no alignment file for {missing} "
              f"of {len(samples)} samples in {aln_dir}.", file=sys.stderr)
    return pd.Series(lengths, index=samples.index, dtype=float)


def load_results(runs: List[str], tools: Set[str],
                 with_aln_len: bool) -> pd.DataFrame:
    """Successful samples of all runs and tools, -1 replaced by NaN. With
    ``with_aln_len``, adds the alignment length as column ALN_LEN_COL."""
    frames = []
    for run in runs:
        for tool in sorted(tools):
            filename = os.path.join("results", run, f"{tool}.out")
            if not os.path.isfile(filename):
                continue
            df = read_out_file(filename)
            df = df[df["success"] == 1].copy()
            if with_aln_len:
                df[ALN_LEN_COL] = alignment_lengths(run, tool, df["sample"])
            df["tool"] = tool
            df["run_name"] = run
            frames.append(df)
    if not frames:
        raise ValueError("No results files found.")
    df = pd.concat(frames, ignore_index=True)
    for col in LDDT_COLS + TARGET_COLS:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
            df[col] = df[col].replace(-1, np.nan)
    return df


def correlate(x: np.ndarray, y: np.ndarray) -> dict:
    """Pearson, Spearman and Kendall coefficients of the complete pairs."""
    mask = ~(np.isnan(x) | np.isnan(y))
    x, y = x[mask], y[mask]
    res = dict.fromkeys(RESULT_COLS, np.nan)
    res["n"] = len(x)
    if len(x) < MIN_N or np.ptp(x) == 0 or np.ptp(y) == 0:
        return res
    pearson = stats.pearsonr(x, y)
    ci = pearson.confidence_interval(confidence_level=0.95)
    spearman = stats.spearmanr(x, y)
    kendall = stats.kendalltau(x, y)
    res.update(
        pearson_r=pearson.statistic, pearson_p=pearson.pvalue,
        pearson_ci_low=ci.low, pearson_ci_high=ci.high,
        spearman_rho=spearman.statistic, spearman_p=spearman.pvalue,
        kendall_tau=kendall.statistic, kendall_p=kendall.pvalue,
    )
    return res


def correlation_table(df: pd.DataFrame, group_cols: List[str],
                      lddt_cols: List[str],
                      target_cols: List[str]) -> pd.DataFrame:
    """One row per group, LDDT column and target column."""
    rows = []
    for key, group in df.groupby(group_cols, sort=True):
        key = key if isinstance(key, tuple) else (key,)
        for lddt in lddt_cols:
            if group[lddt].isna().all():
                continue
            for target in target_cols:
                if group[target].isna().all():
                    continue
                res = correlate(group[lddt].to_numpy(float),
                                group[target].to_numpy(float))
                rows.append(dict(zip(group_cols, key), lddt=lddt,
                                 target=target, **res))
    return pd.DataFrame(rows, columns=group_cols + ["lddt", "target"]
                        + RESULT_COLS)


def format_p(p: float) -> str:
    """A p value in scientific notation, starred if significant."""
    return f"{p:.2e}" + ("*" if p < ALPHA else " ")


def format_block(table: pd.DataFrame) -> str:
    """A group's coefficients as text, p values in scientific notation."""
    shown = table[["lddt", "target"] + RESULT_COLS].copy()
    shown["n"] = shown["n"].astype(int)
    shown["pearson_ci"] = [
        f"[{lo:.3f}, {hi:.3f}]" if not np.isnan(lo) else "nan"
        for lo, hi in zip(shown["pearson_ci_low"],
                          shown["pearson_ci_high"])
    ]
    shown = shown.drop(columns=["pearson_ci_low", "pearson_ci_high"])
    order = ["lddt", "target", "n", "pearson_r", "pearson_ci", "pearson_p",
             "spearman_rho", "spearman_p", "kendall_tau", "kendall_p"]
    formatters = {c: "{:.3f}".format
                  for c in ["pearson_r", "spearman_rho", "kendall_tau"]}
    formatters.update({c: format_p
                       for c in ["pearson_p", "spearman_p", "kendall_p"]})
    return shown[order].to_string(index=False, formatters=formatters)


def summary_table(table: pd.DataFrame) -> pd.DataFrame:
    """Median, min and max of Pearson r and Spearman rho over the groups."""
    agg = table.groupby(["lddt", "target"], sort=False).agg(
        groups=("n", "size"),
        pearson_median=("pearson_r", "median"),
        pearson_min=("pearson_r", "min"),
        pearson_max=("pearson_r", "max"),
        spearman_median=("spearman_rho", "median"),
        spearman_min=("spearman_rho", "min"),
        spearman_max=("spearman_rho", "max"),
    )
    return agg.reset_index()


def main() -> None:
    args = parse_args()
    runs = expand_run_patterns(args.i)
    if not runs:
        raise ValueError("No matching runs found for the given patterns.")
    validate_run_names(runs)
    print(f"Processing {len(runs)} run(s): {', '.join(runs)}")

    tools = find_tools(runs, intersection=not args.all)
    if args.tools:
        unknown = set(args.tools) - tools
        if unknown:
            print("Warning: ignoring tools not found in the run(s): "
                  f"{', '.join(sorted(unknown))}", file=sys.stderr)
        tools &= set(args.tools)
    if not tools:
        raise ValueError("No tools to analyze.")

    wanted_lddt = args.lddt or DEFAULT_LDDT_COLS
    wanted_targets = args.targets or TARGET_COLS
    df = load_results(runs, tools, ALN_LEN_COL in wanted_targets)
    for col in (args.lddt or []) + (args.targets or []):
        if col not in df.columns:
            print(f"Warning: no column {col} in the results.",
                  file=sys.stderr)
    lddt_cols = [c for c in wanted_lddt
                 if c in df.columns and df[c].notna().any()]
    target_cols = [c for c in wanted_targets
                   if c in df.columns and df[c].notna().any()]
    if not lddt_cols:
        raise ValueError(
            f"None of {', '.join(wanted_lddt)} in the results (missing or "
            f"all -1). Choose others with --lddt from: "
            + ", ".join(c for c in LDDT_COLS
                        if c in df.columns and df[c].notna().any())
            + ".")
    if not target_cols:
        raise ValueError("No target scores in the results (all missing).")

    group_cols = ["tool"] if args.pool_runs else ["run_name", "tool"]
    table = correlation_table(df, group_cols, lddt_cols, target_cols)
    if args.pooled_tools:
        pooled = df.assign(tool="(all tools)")
        table = pd.concat(
            [table, correlation_table(pooled, group_cols, lddt_cols,
                                      target_cols)],
            ignore_index=True,
        )

    n_tests = int(table["pearson_r"].notna().sum())
    print(f"LDDT scores: {', '.join(lddt_cols)}")
    print(f"Targets: {', '.join(target_cols)}")
    print(f"{n_tests} correlations per coefficient; p values are "
          f"two-sided and not adjusted for multiple testing; * p < {ALPHA}.")

    for key, block in table.groupby(group_cols, sort=False):
        key = key if isinstance(key, tuple) else (key,)
        print("\n== " + " / ".join(map(str, key)) + " ==")
        print(format_block(block))

    per_tool = table[table["tool"] != "(all tools)"]
    if len(per_tool.groupby(group_cols)) > 1:
        print("\n== Summary over "
              + ("tools" if args.pool_runs else "runs and tools")
              + " (pooled groups excluded) ==")
        with pd.option_context('display.width', None,
                               'display.max_columns', None,
                               'display.float_format', "{:.3f}".format):
            print(summary_table(per_tool).to_string(index=False))

    if args.tsv:
        table.to_csv(args.tsv, sep="\t", index=False)
        print(f"\nWrote {args.tsv}")


if __name__ == '__main__':
    main()
