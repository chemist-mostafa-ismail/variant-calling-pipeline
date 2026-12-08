#!/usr/bin/env python3
"""
analyze_vcf.py — summarise a run of scripts/run_pipeline.sh.

Reads the raw and filtered VCFs plus the QC / alignment statistics, then writes:
  results/tables/variants_{raw,filtered}.tsv   per-variant tables
  results/tables/variant_counts.tsv            SNP / MNP / indel counts
  results/figures/*.png                        QUAL, DP and genome-position plots
  results/summary.json                         every headline metric in one place
and refreshes the auto-generated blocks in README.md and DATA.md
(the text between <!-- NAME:START --> and <!-- NAME:END --> markers).

Usage:
  python scripts/analyze_vcf.py [--results results] [--no-docs]
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import re
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
COLORS = {"raw": "#9AA5B1", "filtered": "#1F6FB2", "SNP": "#1F6FB2",
          "indel": "#D9822B", "MNP": "#7A4EAB", "threshold": "#C23030"}


# ----------------------------------------------------------------------------- parsing
def read_vcf(path: Path) -> pd.DataFrame:
    """Parse a (b)gzipped or plain VCF into a tidy table, one row per record."""
    opener = gzip.open if path.suffix == ".gz" else open
    rows = []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";"))
            ref, alts = f[3], f[4].split(",")
            if "INDEL" in info or any(len(a) != len(ref) for a in alts):
                vtype = "indel"
            elif len(ref) > 1:
                vtype = "MNP"
            else:
                vtype = "SNP"
            rows.append({
                "CHROM": f[0], "POS": int(f[1]), "REF": ref, "ALT": f[4],
                "QUAL": float(f[5]) if f[5] != "." else math.nan,
                "DP": int(info.get("DP", 0)),
                "MQ": float(info["MQ"]) if "MQ" in info else math.nan,
                "TYPE": vtype,
            })
    return pd.DataFrame(rows, columns=["CHROM", "POS", "REF", "ALT", "QUAL", "DP", "MQ", "TYPE"])


def ts_tv(df: pd.DataFrame) -> float | None:
    ts = tv = 0
    for ref, alt in df.loc[df["TYPE"] == "SNP", ["REF", "ALT"]].itertuples(index=False):
        for a in alt.split(","):
            if (ref, a) in TRANSITIONS:
                ts += 1
            else:
                tv += 1
    return round(ts / tv, 2) if tv else None


def read_kv(path: Path) -> dict:
    """Two-column TSV with a header row -> dict."""
    if not path.exists():
        return {}
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return dict(zip(df.iloc[:, 0], df.iloc[:, 1]))


def parse_flagstat(path: Path) -> dict:
    txt = path.read_text()

    def grab(label: str, pct: bool = False):
        m = re.search(rf"^(\d+) \+ \d+ {label}(?: \(([\d.]+)%)?", txt, re.M)
        if not m:
            return None
        return float(m.group(2)) if pct and m.group(2) else int(m.group(1))

    total = grab("in total")
    dups = grab("duplicates")
    return {
        "total_records": total,
        "mapped_pct": grab("mapped", pct=True),
        "properly_paired_pct": grab("properly paired", pct=True),
        "duplicate_pct": round(100 * dups / total, 2) if total and dups is not None else None,
    }


def parse_coverage(path: Path) -> dict:
    cov = pd.read_csv(path, sep="\t")
    length = cov["endpos"].sum()
    return {
        "genome_length": int(length),
        "mean_depth": round(float((cov["meandepth"] * cov["endpos"]).sum() / length), 2),
        "breadth_ge_1x_pct": round(float((cov["coverage"] * cov["endpos"]).sum() / length), 2),
        "mean_mapq": round(float((cov["meanmapq"] * cov["endpos"]).sum() / length), 1),
    }


def parse_fastp(path: Path) -> dict:
    s = json.loads(path.read_text())["summary"]
    b, a = s["before_filtering"], s["after_filtering"]
    return {
        "pairs_before": b["total_reads"] // 2, "pairs_after": a["total_reads"] // 2,
        "q30_before_pct": round(100 * b["q30_rate"], 2), "q30_after_pct": round(100 * a["q30_rate"], 2),
        "mean_len_before": b["read1_mean_length"], "mean_len_after": a["read1_mean_length"],
    }


def parse_fastqc(qc_dir: Path) -> pd.DataFrame:
    """PASS/WARN/FAIL per FastQC module for every *_fastqc.zip in qc_dir."""
    out = {}
    for z in sorted(qc_dir.glob("*_fastqc.zip")):
        with zipfile.ZipFile(z) as zf:
            name = next(n for n in zf.namelist() if n.endswith("summary.txt"))
            for line in zf.read(name).decode().splitlines():
                status, module, _ = line.split("\t")
                out.setdefault(module, {})[z.name.replace("_fastqc.zip", "")] = status
    return pd.DataFrame(out).T


# ----------------------------------------------------------------------------- plots
def _style(ax, title, xlabel, ylabel):
    ax.set_title(title, loc="left", fontsize=12, fontweight="bold")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.25)


def plot_hist(raw, flt, col, cap, threshold, path, title, xlabel):
    fig, ax = plt.subplots(figsize=(7, 4.2))
    bins = 40
    for df, key, alpha in [(raw, "raw", 0.55), (flt, "filtered", 0.85)]:
        if len(df):
            ax.hist(df[col].clip(upper=cap), bins=bins, range=(0, cap), alpha=alpha,
                    color=COLORS[key], label=f"{key.capitalize()} (n={len(df)})")
    ax.axvline(threshold, color=COLORS["threshold"], ls="--", lw=1.5, label=f"Threshold = {threshold}")
    _style(ax, title, xlabel, "Number of variants")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_positions(flt, genome_length, path, chrom):
    fig, ax = plt.subplots(figsize=(10, 2.6))
    ax.axhline(0, color="#CED4DA", lw=6, solid_capstyle="round", zorder=0)
    for t, y in [("SNP", 0.0), ("MNP", 0.0), ("indel", 0.0)]:
        sub = flt[flt["TYPE"] == t]
        if len(sub):
            ax.scatter(sub["POS"] / 1e6, [y] * len(sub), s=70, marker="|" if t == "SNP" else "v",
                       color=COLORS[t], label=f"{t} (n={len(sub)})", linewidths=2, zorder=2)
    ax.set_xlim(0, genome_length / 1e6)
    ax.set_ylim(-1, 1)
    ax.set_yticks([])
    _style(ax, "Filtered variants along the genome", f"Position on {chrom} (Mb)", "")
    ax.grid(False)
    ax.spines["left"].set_visible(False)
    ax.legend(frameon=False, ncol=3, loc="upper right")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


# ----------------------------------------------------------------------------- docs
def fmt(x, suffix=""):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "n/a"
    if isinstance(x, int):
        return f"{x:,}{suffix}"
    return f"{x}{suffix}"


def replace_block(path: Path, name: str, body: str) -> None:
    if not path.exists():
        return
    text = path.read_text()
    pattern = re.compile(rf"(<!-- {name}:START -->)(.*?)(<!-- {name}:END -->)", re.S)
    if not pattern.search(text):
        print(f"  (no {name} markers in {path.name}; skipped)")
        return
    path.write_text(pattern.sub(lambda m: f"{m.group(1)}\n{body.strip()}\n{m.group(3)}", text))
    print(f"  updated {name} block in {path.name}")


def results_block(s: dict, flt: pd.DataFrame) -> str:
    q, a, c, v = s["trimming"], s["alignment"], s["coverage"], s["variants"]
    lines = [
        f"_Auto-generated by `scripts/analyze_vcf.py` on {s['generated_utc']} · sample `{s['sample']}`._",
        "",
        "| Metric | Value |",
        "|---|---|",
        f"| Read pairs analysed (before → after trimming) | {fmt(q['pairs_before'])} → {fmt(q['pairs_after'])} |",
        f"| Bases ≥ Q30 (before → after trimming) | {q['q30_before_pct']}% → {q['q30_after_pct']}% |",
        f"| Reads mapped | {fmt(a['mapped_pct'], '%')} |",
        f"| Properly paired | {fmt(a['properly_paired_pct'], '%')} |",
        f"| Duplicate reads (marked) | {fmt(a['duplicate_pct'], '%')} |",
        f"| Mean depth (duplicates excluded) | {fmt(c['mean_depth'], '×')} |",
        f"| Genome covered ≥ 1× / ≥ 10× | {fmt(c['breadth_ge_1x_pct'], '%')} / {fmt(c.get('frac_ge_10x_pct'), '%')} |",
        f"| Raw variant records | {fmt(v['raw_total'])} |",
        f"| Filtered variants (QUAL ≥ {s['filters']['min_qual']}, DP ≥ {s['filters']['min_dp']}) "
        f"| **{fmt(v['filtered_total'])}** ({fmt(v['filtered_snp'])} SNPs, {fmt(v['filtered_indel'])} indels"
        + (f", {fmt(v['filtered_mnp'])} MNPs" if v["filtered_mnp"] else "") + ") |",
        f"| Ts/Tv of filtered SNPs | {fmt(v['filtered_tstv'])} |",
        "",
        '<p align="center">',
        '  <img src="results/figures/qual_distribution.png" width="49%" alt="QUAL distribution">',
        '  <img src="results/figures/dp_distribution.png" width="49%" alt="Depth distribution">',
        "</p>",
        '<p align="center"><img src="results/figures/variants_along_genome.png" width="95%" '
        'alt="Filtered variants along the genome"></p>',
    ]
    if 0 < len(flt) <= 100:
        lines += ["", f"<details><summary><b>All {len(flt)} filtered variants</b></summary>", "",
                  "| Position | REF | ALT | Type | QUAL | DP |", "|---:|---|---|---|---:|---:|"]
        for r in flt.itertuples(index=False):
            ref = r.REF if len(r.REF) <= 12 else r.REF[:10] + "…"
            alt = r.ALT if len(r.ALT) <= 12 else r.ALT[:10] + "…"
            lines.append(f"| {r.POS:,} | `{ref}` | `{alt}` | {r.TYPE} | {r.QUAL:.0f} | {r.DP} |")
        lines += ["", "</details>"]
    return "\n".join(lines)


def versions_block(versions: dict) -> str:
    rows = ["| Software | Version |", "|---|---|"]
    rows += [f"| {k} | {v} |" for k, v in versions.items() if v]
    return "\n".join(rows)


def data_block(m: dict) -> str:
    def g(k):
        return m.get(k) or "n/a"

    run_pairs = int(m["run_read_pairs"]) if m.get("run_read_pairs", "").isdigit() else None
    used = int(m["pairs_used"]) if m.get("pairs_used", "").isdigit() else None
    frac = f" ({100 * used / run_pairs:.1f}% of the run)" if run_pairs and used else ""
    seed = f", random sample with seqtk, seed {g('subsample_seed')}" if g("subsample_pairs") != "all" else ""
    return "\n".join([
        "| Item | Value |", "|---|---|",
        f"| Organism (ENA) | *{g('scientific_name')}* |",
        f"| Run accession | [{g('run_accession')}](https://www.ebi.ac.uk/ena/browser/view/{g('run_accession')}) |",
        f"| Instrument / layout | {g('instrument_model')} / {g('library_layout')} |",
        f"| Read pairs in the full run | {fmt(run_pairs)} |",
        f"| Read pairs used | {fmt(used)}{frac}{seed} |",
        f"| FASTQ MD5 (R1 / R2) | `{g('fastq_1_md5')}` / `{g('fastq_2_md5')}` |",
        f"| Reference | {g('reference_header')} |",
        f"| Reference length | {fmt(int(m['reference_length'])) if m.get('reference_length', '').isdigit() else 'n/a'} bp |",
        f"| Reference MD5 | `{g('reference_md5')}` |",
        f"| Downloaded (UTC) | {g('download_date_utc')} |",
    ])


# ----------------------------------------------------------------------------- main
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, default=ROOT / "results")
    ap.add_argument("--manifest", type=Path, default=ROOT / "data" / "metadata" / "manifest.tsv")
    ap.add_argument("--readme", type=Path, default=ROOT / "README.md")
    ap.add_argument("--data-md", type=Path, default=ROOT / "DATA.md")
    ap.add_argument("--no-docs", action="store_true", help="do not modify README.md / DATA.md")
    args = ap.parse_args()

    res = args.results
    (res / "tables").mkdir(parents=True, exist_ok=True)
    (res / "figures").mkdir(parents=True, exist_ok=True)

    params = read_kv(res / "stats" / "run_parameters.tsv")
    sample = params.get("sample", "sample")
    min_qual, min_dp = float(params.get("min_qual", 30)), int(params.get("min_dp", 10))
    min_qual = int(min_qual) if min_qual.is_integer() else min_qual

    raw = read_vcf(res / "vcf" / f"{sample}.raw.vcf.gz")
    flt = read_vcf(res / "vcf" / f"{sample}.filtered.vcf.gz")
    raw.to_csv(res / "tables" / "variants_raw.tsv", sep="\t", index=False)
    flt.to_csv(res / "tables" / "variants_filtered.tsv", sep="\t", index=False)

    counts = pd.DataFrame({"raw": raw["TYPE"].value_counts(), "filtered": flt["TYPE"].value_counts()})
    counts = counts.reindex(["SNP", "MNP", "indel"]).fillna(0).astype(int)
    counts.loc["total"] = counts.sum()
    counts.to_csv(res / "tables" / "variant_counts.tsv", sep="\t")

    coverage = parse_coverage(res / "stats" / "coverage.tsv")
    depth = read_kv(res / "stats" / "depth_summary.tsv")
    if "frac_ge_10x" in depth:
        coverage["frac_ge_10x_pct"] = round(100 * float(depth["frac_ge_10x"]), 2)

    versions = read_kv(res / "stats" / "software_versions.tsv")
    versions["python"] = __import__("platform").python_version()
    versions["pandas"] = pd.__version__
    versions["matplotlib"] = matplotlib.__version__

    summary = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        "sample": sample,
        "filters": {"min_qual": min_qual, "min_dp": min_dp},
        "trimming": parse_fastp(res / "qc" / "fastp_report.json"),
        "alignment": parse_flagstat(res / "stats" / "flagstat.txt"),
        "coverage": coverage,
        "variants": {
            "raw_total": len(raw), "filtered_total": len(flt),
            "filtered_snp": int((flt["TYPE"] == "SNP").sum()),
            "filtered_indel": int((flt["TYPE"] == "indel").sum()),
            "filtered_mnp": int((flt["TYPE"] == "MNP").sum()),
            "filtered_tstv": ts_tv(flt),
        },
        "software_versions": versions,
    }
    (res / "summary.json").write_text(json.dumps(summary, indent=2))

    fastqc = pd.concat([parse_fastqc(res / "qc" / "raw"), parse_fastqc(res / "qc" / "trimmed")], axis=1)
    if not fastqc.empty:
        fastqc.to_csv(res / "tables" / "fastqc_summary.tsv", sep="\t")

    plot_hist(raw, flt, "QUAL", 250, min_qual, res / "figures" / "qual_distribution.png",
              "Variant quality (QUAL)", "QUAL (values > 250 shown at 250)")
    plot_hist(raw, flt, "DP", 100, min_dp, res / "figures" / "dp_distribution.png",
              "Read depth at variant sites (INFO/DP)", "DP (values > 100 shown at 100)")
    chrom = flt["CHROM"].iloc[0] if len(flt) else (raw["CHROM"].iloc[0] if len(raw) else "reference")
    plot_positions(flt, coverage["genome_length"], res / "figures" / "variants_along_genome.png", chrom)

    if not args.no_docs:
        replace_block(args.readme, "RESULTS", results_block(summary, flt))
        replace_block(args.readme, "VERSIONS", versions_block(versions))
        manifest = read_kv(args.manifest)
        if manifest:
            replace_block(args.data_md, "DATA", data_block(manifest))

    print("\n" + counts.to_string())
    print(json.dumps({k: summary[k] for k in ("trimming", "alignment", "coverage", "variants")}, indent=2))


if __name__ == "__main__":
    main()
