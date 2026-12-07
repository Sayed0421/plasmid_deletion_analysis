#!/usr/bin/env python3
"""
Reference-guided Oxford Nanopore verification of the pESBL-EA11 delta-oriT deletion.

Maps wild-type (wt_combined.fastq.gz) and delta-oriT (transformant_combined.fastq.gz)
Nanopore reads to the pESBL-EA11 reference plasmid (GenBank: NC_018659, 88,544 bp)
using minimap2, computes exact base-level coverage across key plasmid loci, and
generates a two-panel verification figure and CSV summary table.

Requirements:
  - minimap2 (>= 2.24) on PATH
  - Python 3.8+ with numpy and matplotlib
"""

import csv
import os
import re
import subprocess
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REF_LEN = 88544

FEATURES = [
    ("Full plasmid (pESBL-EA11, NC_018659)", 0, REF_LEN),
    ("repA (IncI1 replication)", 36524, 37556),
    ("blaCTX-M-15 (ESBL)", 45167, 46043),
    ("ISEcp1 transposase", 46298, 47561),
    ("blaTEM-1 (beta-lactamase)", 48864, 49725),
    ("blaTEM-1 qPCR amplicon (113 bp)", 48918, 49031),
    ("parB (partition protein)", 60098, 62057),
    ("Deleted locus (121 bp, 70316..70436)", 70315, 70436),
    ("oriT core (89 bp, 70348..70436)", 70347, 70436),
    ("nikB (IncI1 relaxase)", 70793, 73493),
    ("traY (conjugal transfer)", 82315, 84484),
]


def run_minimap2(ref_fasta: str, fastq_gz: str, out_sam: str) -> None:
    cmd = ["minimap2", "-ax", "map-ont", "--secondary=no", ref_fasta, fastq_gz]
    with open(out_sam, "w") as out_f:
        subprocess.run(cmd, stdout=out_f, stderr=subprocess.DEVNULL, check=True)


def parse_sam(sam_path: str):
    cov = np.zeros(REF_LEN, dtype=int)
    orit_reads = []
    total_reads = 0
    mapped_reads = 0
    total_bp = 0
    mapped_bp = 0

    with open(sam_path) as f:
        for line in f:
            if line.startswith("@"):
                continue
            parts = line.rstrip("\n").split("\t")
            flag = int(parts[1])
            if flag & 2304:
                continue
            total_reads += 1
            qlen = len(parts[9])
            total_bp += qlen
            if flag & 4 or parts[2] == "*":
                continue

            rpos = int(parts[3]) - 1
            cigar = parts[5]
            qname = parts[0][:8]
            mapq = int(parts[4])
            cur_ref = rpos
            segs = []
            dels = []
            seg_start = cur_ref
            cur_seg_len = 0

            for n_str, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
                n = int(n_str)
                if op in ("M", "=", "X"):
                    cov[cur_ref:min(REF_LEN, cur_ref + n)] += 1
                    mapped_bp += n
                    cur_ref += n
                    cur_seg_len += n
                elif op == "D":
                    if n >= 20:
                        if cur_seg_len > 0:
                            segs.append((seg_start, cur_ref))
                        dels.append((cur_ref, cur_ref + n, n))
                        seg_start = cur_ref + n
                        cur_seg_len = 0
                    cur_ref += n

            if cur_seg_len > 0:
                segs.append((seg_start, cur_ref))
            mapped_reads += 1

            if rpos <= 70450 and cur_ref >= 70330:
                orit_reads.append({
                    "id": qname,
                    "qlen": qlen,
                    "mapq": mapq,
                    "start": rpos,
                    "end": cur_ref,
                    "segs": segs,
                    "dels": dels,
                })

    stats = {
        "total_reads": total_reads,
        "total_bp": total_bp,
        "mapped_reads": mapped_reads,
        "mapped_bp": mapped_bp,
    }
    return cov, orit_reads, stats


def write_summary_csv(out_csv: str, wt_cov: np.ndarray, tr_cov: np.ndarray) -> None:
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "Feature", "Start_1bp", "End_1bp", "Length_bp",
            "WT_Mean_Depth_x", "WT_Breadth_pct",
            "DeltaOriT_Mean_Depth_x", "DeltaOriT_Breadth_pct",
        ])
        for name, s, e in FEATURES:
            wsub = wt_cov[s:e]
            tsub = tr_cov[s:e]
            w.writerow([
                name, s + 1, e, e - s,
                f"{wsub.mean():.2f}", f"{100 * (wsub >= 1).mean():.1f}",
                f"{tsub.mean():.2f}", f"{100 * (tsub >= 1).mean():.1f}",
            ])


def plot_verification(out_png: str, out_pdf: str, wt_cov, wt_orit, tr_cov, tr_orit) -> None:
    plt.rcParams["font.family"] = "DejaVu Sans"
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(10.5, 6.8), gridspec_kw={"height_ratios": [1.15, 1.0]}
    )
    fig.patch.set_facecolor("white")

    bin_size = 200
    nbins = REF_LEN // bin_size
    x_kb = (np.arange(nbins) * bin_size + bin_size / 2) / 1000.0
    wt_bin = wt_cov[: nbins * bin_size].reshape(nbins, bin_size).mean(axis=1)
    tr_bin = tr_cov[: nbins * bin_size].reshape(nbins, bin_size).mean(axis=1)

    ax1.fill_between(
        x_kb, tr_bin, color="#008080", alpha=0.22,
        label=rf"$\Delta\mathit{{oriT}}$ (barcode07, mean {tr_cov.mean():.2f}$\times$)",
    )
    ax1.plot(x_kb, tr_bin, color="#008080", lw=1.2)
    ax1.fill_between(
        x_kb, wt_bin, color="#2c3e50", alpha=0.18,
        label=rf"Wild-Type (barcode08, mean {wt_cov.mean():.2f}$\times$)",
    )
    ax1.plot(x_kb, wt_bin, color="#2c3e50", lw=1.1)

    loci = [
        (36.525, 37.556, "repA", "#7f8c8d", 9.8),
        (45.168, 46.043, "blaCTX-M-15", "#8e44ad", 10.7),
        (48.865, 49.725, "blaTEM-1", "#8e44ad", 9.5),
        (70.316, 70.436, "oriT", "#c0392b", 10.7),
        (70.794, 73.493, "nikB", "#2980b9", 9.5),
        (82.316, 84.484, "traY", "#2980b9", 10.7),
    ]
    for s, e, lbl, col, ypos in loci:
        ax1.axvspan(s, e, color=col, alpha=0.18)
        ax1.text((s + e) / 2, ypos, lbl, ha="center", va="bottom",
                 fontsize=8.5, fontweight="bold", color=col)

    ax1.annotate("", xy=(70.38, 0.2), xytext=(70.38, 3.8),
                 arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.4))
    ax1.set_xlim(0, 88.544)
    ax1.set_ylim(0, 12.2)
    ax1.set_xlabel("Position on pESBL-EA11 reference (NC_018659, kb)", fontsize=10)
    ax1.set_ylabel("Read depth (×)", fontsize=10)
    ax1.set_title("A. Reference-guided Nanopore coverage across pESBL-EA11 (88,544 bp)",
                  loc="left", fontsize=11, fontweight="bold", pad=8)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.9, fontsize=8.8)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="y", linestyle=":", alpha=0.45)

    z_start, z_end = 69800, 71200
    ax2.axvspan(70316, 70436, color="#e74c3c", alpha=0.15)
    ax2.axvspan(70348, 70436, color="#c0392b", alpha=0.20)
    ax2.axvline(70316, color="#c0392b", ls="--", lw=0.9, alpha=0.7)
    ax2.axvline(70436, color="#c0392b", ls="--", lw=0.9, alpha=0.7)
    ax2.text(70376, 10.7, "oriT (89 bp)\n70,348–70,436", ha="center", va="bottom",
             fontsize=8.2, fontweight="bold", color="#c0392b")
    ax2.axvspan(70794, z_end, color="#2980b9", alpha=0.10)
    ax2.text(70990, 10.7, "nikB (relaxase)\n70,794 →", ha="center", va="bottom",
             fontsize=8.2, fontweight="bold", color="#2980b9")

    y = 9.5
    for r in wt_orit:
        for s, e in r["segs"]:
            ss, ee = max(z_start, s), min(z_end, e)
            if ee > ss:
                ax2.plot([ss, ee], [y, y], color="#2c3e50", lw=5.5, solid_capstyle="butt")
        ax2.text(z_start + 15, y + 0.28,
                 f"WT: {r['id']} ({r['qlen']:,} bp, MAPQ={r['mapq']})",
                 fontsize=7.5, color="#2c3e50")
        y -= 1.0

    ax2.axhline(y + 0.45, color="#bdc3c7", lw=0.8)
    y -= 0.15

    for r in tr_orit:
        for s, e in r["segs"]:
            ss, ee = max(z_start, s), min(z_end, e)
            if ee > ss:
                ax2.plot([ss, ee], [y, y], color="#008080", lw=5.5, solid_capstyle="butt")
        for ds, de, _ in r["dels"]:
            if ds >= z_start and de <= z_end:
                ax2.plot([ds, de], [y, y], color="#c0392b", lw=1.4, ls=":")
        lbl_del = f", Δ{r['dels'][0][2]} bp" if r["dels"] else " (flank)"
        ax2.text(z_start + 15, y + 0.28,
                 f"ΔoriT: {r['id']} ({r['qlen']:,} bp{lbl_del})",
                 fontsize=7.5, color="#006666")
        y -= 0.92

    ax2.set_xlim(z_start, z_end)
    ax2.set_ylim(0.2, 11.8)
    ax2.set_yticks([])
    ax2.set_xlabel("Genomic coordinate on pESBL-EA11 (NC_018659, bp)", fontsize=10)
    ax2.set_title("B. Single-read verification of the 121-bp ΔoriT deletion (70,316–70,436 bp)",
                  loc="left", fontsize=11, fontweight="bold", pad=8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.spines["left"].set_visible(False)

    plt.tight_layout(h_pad=1.8)
    plt.savefig(out_png, dpi=300)
    plt.savefig(out_pdf)


def main():
    ref_fasta = sys.argv[1] if len(sys.argv) > 1 else "NC_018659.fasta"
    wt_fq = sys.argv[2] if len(sys.argv) > 2 else "wt_combined.fastq.gz"
    tr_fq = sys.argv[3] if len(sys.argv) > 3 else "transformant_combined.fastq.gz"
    out_dir = sys.argv[4] if len(sys.argv) > 4 else "results"
    os.makedirs(out_dir, exist_ok=True)

    wt_sam = os.path.join(out_dir, "wt_vs_pESBL.sam")
    tr_sam = os.path.join(out_dir, "tr_vs_pESBL.sam")
    run_minimap2(ref_fasta, wt_fq, wt_sam)
    run_minimap2(ref_fasta, tr_fq, tr_sam)

    wt_cov, wt_orit, _ = parse_sam(wt_sam)
    tr_cov, tr_orit, _ = parse_sam(tr_sam)

    write_summary_csv(os.path.join(out_dir, "pESBL_sequencing_summary.csv"), wt_cov, tr_cov)
    plot_verification(
        os.path.join(out_dir, "pESBL_oriT_verification.png"),
        os.path.join(out_dir, "pESBL_oriT_verification.pdf"),
        wt_cov, wt_orit, tr_cov, tr_orit,
    )
    print(f"Done. Outputs written to {out_dir}/")


if __name__ == "__main__":
    main()
