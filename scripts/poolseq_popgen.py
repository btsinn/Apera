#!/usr/bin/env python3
"""
poolseq_popgen.py
=================
Single-Locus Pool-Seq Allele/Haplotype Profiler and Unbiased F_ST Pipeline.

Description:
  1. Parses a multi-sample VCF file to extract fragment allelic depths (FAD),
     exports population-level alternate allele frequencies (TSV) and per-variant
     FAD depth summaries and per-pool counts (TSV), and plots a colorblind-safe
     Okabe-Ito hybrid bar chart (individual bars for biallelic sites; stacked
     bars for multiallelic sites).
  2. Reconstructs full-length phased multi-SNP haplotypes across the target
     locus directly from indexed paired-end BAM alignments by linking forward
     (R1) and reverse (R2) mates by read name (QNAME). Filters sub-singleton
     artifacts (< 0.5 / 2N_i), exports phased haplotype frequencies (TSV), and
     plots a grouped haplotype frequency bar chart by population pool for
     haplotypes meeting the single-individual cutoff (mean frequency >= 1 / 2N).
  3. Estimates unbiased single-locus Pool-seq genetic differentiation (F_ST) at
     both the SNP level and the phased-haplotype level (for haplotypes meeting
     the >= 1 / 2N cutoff) using the analysis-of-variance (ANOVA) method-of-
     moments framework of Hivert et al. (2018, Equations 9-12). Exports per-SNP,
     per-haplotype, and overall locus-level F_ST tables (TSV), lower-triangular
     pairwise F_ST matrices (TSV), and lower-triangular pairwise F_ST heatmaps
     (PNG & PDF) with solid black diagonal blocks for self-self comparisons.

Reference:
  - Hivert, V., Leblois, R., Petit, E. J., Gautier, M., & Vitalis, R. (2018).
    Measuring genetic differentiation from Pool-seq data. Genetics, 210(1), 315-330.

Usage:
  python3 poolseq_popgen.py \
      -v filtered_variants.vcf \
      -b bams/ \
      -s pooling_map.txt \
      -o popgen_results/ \
      [-p 2]

Dependencies:
  pip install numpy pandas matplotlib pysam
"""

import os
import re
import glob
import argparse
from collections import defaultdict, Counter
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

# Export SVG text as editable font elements rather than vector paths for Adobe Illustrator
plt.rcParams["svg.fonttype"] = "none"

try:
    import pysam
    HAS_PYSAM = True
except ImportError:
    HAS_PYSAM = False

# 14-color Okabe-Ito colorblind-safe palette for allele and haplotype bar charts
OKABE_ITO_COLORS = [
    "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
    "#D55E00", "#CC79A7", "#999999", "#E1BE6A", "#40B0A6",
    "#D16103", "#5C5C5C", "#85B22E", "#525252"
]


# =============================================================================
# Utility Functions
# =============================================================================

def natural_sort_key(s):
    """Sorts sample names containing integers in natural order (e.g., sample1..sample10)."""
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r'(\d+)', s)]


def format_pool_labels(pops):
    """Formats sample names as 'Pool 1', 'Pool 2', etc. if numeric suffixes exist."""
    labels = []
    for p in pops:
        m = re.search(r'(\d+)$', p)
        labels.append(f"Pool {int(m.group(1))}" if m else p)
    return labels


def parse_sample_size_file(filepath):
    """
    Reads a whitespace-delimited file mapping population names (Col 1) to the
    number of pooled individuals (Col 2). Skips blank lines, '#' comments, and
    optional header lines.
    """
    n_ind_dict = {}
    with open(filepath, "r") as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            pop_name, count_str = parts[0], parts[1]
            try:
                n_ind = int(float(count_str))
            except ValueError:
                if line_num == 1:
                    continue
                raise ValueError(
                    f"Invalid individual count '{count_str}' for '{pop_name}' "
                    f"on line {line_num} of {filepath}."
                )
            if n_ind <= 0:
                raise ValueError(f"Individual count must be > 0 for '{pop_name}' (got {n_ind}).")
            n_ind_dict[pop_name] = n_ind

    if not n_ind_dict:
        raise ValueError(f"No valid population sample counts found in {filepath}.")
    return n_ind_dict


def find_sample_bam(bam_dir, sample_name):
    """Locates the indexed BAM file matching a VCF sample name in `bam_dir`."""
    exact = os.path.join(bam_dir, f"{sample_name}.bam")
    if os.path.isfile(exact):
        return exact
    matches = sorted(
        glob.glob(os.path.join(bam_dir, f"{sample_name}_*.bam")) +
        glob.glob(os.path.join(bam_dir, f"{sample_name}.*.bam"))
    )
    if not matches:
        raise FileNotFoundError(
            f"No BAM file found for population '{sample_name}' in '{bam_dir}'."
        )
    return matches[0]


# =============================================================================
# 1. Allele & Haplotype Frequency Reconstruction, FAD Depth Export, and Plotting
# =============================================================================

def export_and_plot_fad_allele_frequencies(snp_records, raw_counts_by_snp, pops, pool_sizes, out_dir, prefix):
    """
    Calculates alternate allele frequencies and per-variant fragment allelic
    depths (FAD) across population pools, exports:
      1. {prefix}_fad_allele_frequencies.tsv (FAD alternate allele frequencies)
      2. {prefix}_fad_depth_by_variant.tsv (per-variant FAD summary statistics,
         per-pool total FAD, and per-pool allele-specific FAD counts)
    and plots the Okabe-Ito hybrid bar chart (single bars for biallelic SNPs;
    stacked bars for multiallelic SNPs).
    Returns a DataFrame of per-variant FAD summary statistics.
    """
    n_pops = len(pops)
    expanded_rows = []
    wide_af_rows = []
    fad_depth_rows = []
    variant_fad_summary_rows = []

    for snp_idx, rec in enumerate(snp_records):
        pos = rec["POS"]
        ref = rec["REF"]
        alts = str(rec["ALT"]).split(",")
        wide_af_row = {"CHROM": rec["CHROM"], "POS": pos, "REF": ref, "ALT": rec["ALT"]}
        fad_row = {"CHROM": rec["CHROM"], "POS": pos, "REF": ref, "ALT": rec["ALT"]}

        pool_tot_fads = []
        per_pool_tot_dict = {}
        per_pool_allele_dict = {}

        for p_idx, pop in enumerate(pops):
            counts = raw_counts_by_snp[snp_idx][pop]
            tot = float(counts.sum())
            pool_tot_fads.append(tot)
            per_pool_tot_dict[f"{pop}.Total_FAD"] = int(round(tot))
            per_pool_allele_dict[f"{pop}.Allele_FAD"] = ",".join(str(int(round(x))) for x in counts)

            alt_afs = []
            for a_idx, alt in enumerate(alts):
                af_val = (counts[a_idx + 1] / tot) if tot > 0 else 0.0
                alt_afs.append(f"{af_val:.6f}")
                expanded_rows.append({
                    "POS": pos,
                    "REF": ref,
                    "ALT": alt,
                    "Pop_Index": p_idx + 1,
                    "Population": pop,
                    "AF": af_val
                })
            wide_af_row[f"{pop}.FAD_AF"] = ",".join(alt_afs)

        tot_arr = np.array(pool_tot_fads, dtype=float)
        mean_fad = round(float(np.mean(tot_arr)), 2)
        sd_fad = round(float(np.std(tot_arr, ddof=1)), 2) if len(tot_arr) > 1 else 0.0
        min_fad = int(round(float(np.min(tot_arr))))
        max_fad = int(round(float(np.max(tot_arr))))
        sum_fad = int(round(float(np.sum(tot_arr))))

        wide_af_row["Mean_FAD"] = mean_fad
        wide_af_row["SD_FAD"] = sd_fad
        wide_af_row["Min_Pool_FAD"] = min_fad
        wide_af_row["Max_Pool_FAD"] = max_fad
        wide_af_rows.append(wide_af_row)

        fad_row["Mean_FAD"] = mean_fad
        fad_row["SD_FAD"] = sd_fad
        fad_row["Min_Pool_FAD"] = min_fad
        fad_row["Max_Pool_FAD"] = max_fad
        fad_row["Total_FAD_All_Pools"] = sum_fad
        fad_row.update(per_pool_tot_dict)
        fad_row.update(per_pool_allele_dict)
        fad_depth_rows.append(fad_row)

        variant_fad_summary_rows.append({
            "CHROM": rec["CHROM"],
            "POS": pos,
            "Mean_FAD": mean_fad,
            "SD_FAD": sd_fad,
            "Min_Pool_FAD": min_fad,
            "Max_Pool_FAD": max_fad,
            "Total_FAD_All_Pools": sum_fad
        })

    # 1. Save FAD alternate allele frequency TSV
    fad_af_tsv = os.path.join(out_dir, f"{prefix}_fad_allele_frequencies.tsv")
    pd.DataFrame(wide_af_rows).to_csv(fad_af_tsv, sep="\t", index=False)
    print(f"      Saved FAD allele frequency table to: {fad_af_tsv}")

    # 2. Save per-variant FAD depth table TSV
    fad_depth_df = pd.DataFrame(fad_depth_rows)
    fad_depth_tsv = os.path.join(out_dir, f"{prefix}_fad_depth_by_variant.tsv")
    fad_depth_df.to_csv(fad_depth_tsv, sep="\t", index=False)
    overall_fad_mean = fad_depth_df["Mean_FAD"].mean()
    min_site_mean_fad = fad_depth_df["Mean_FAD"].min()
    max_site_mean_fad = fad_depth_df["Mean_FAD"].max()
    min_cell_fad = fad_depth_df["Min_Pool_FAD"].min()
    max_cell_fad = fad_depth_df["Max_Pool_FAD"].max()
    print(f"      Saved per-variant FAD depth table to: {fad_depth_tsv}")
    print(f"      Variant FAD summary: overall mean = {overall_fad_mean:.2f} fragments/pool "
          f"(per-site mean range: {min_site_mean_fad:.2f}-{max_site_mean_fad:.2f}; "
          f"individual pool-by-site range: {min_cell_fad}-{max_cell_fad})")

    df_expanded = pd.DataFrame(expanded_rows)
    all_positions = sorted(rec["POS"] for rec in snp_records)
    diallelic_pos = sorted(rec["POS"] for rec in snp_records if "," not in str(rec["ALT"]))

    # Map each variant allele to an Okabe-Ito color and label
    allele_color_map = {}
    color_idx = 0
    for rec in sorted(snp_records, key=lambda r: r["POS"]):
        pos = rec["POS"]
        ref = rec["REF"]
        for alt in str(rec["ALT"]).split(","):
            label = f"POS {pos} ({ref}>{alt})"
            color = OKABE_ITO_COLORS[color_idx % len(OKABE_ITO_COLORS)]
            allele_color_map[(pos, alt)] = (color, label)
            color_idx += 1

    # Plot Hybrid Bar Chart
    fig, ax = plt.subplots(figsize=(12, 5.5), dpi=300)
    num_cats = len(all_positions)
    bar_width = min(0.06, 0.75 / max(1, num_cats))
    unique_pools = list(range(1, n_pops + 1))

    for pool_num in unique_pools:
        offsets = np.linspace(
            -bar_width * (num_cats - 1) / 2.0,
            bar_width * (num_cats - 1) / 2.0,
            num_cats
        )
        for cat_idx, pos in enumerate(all_positions):
            x_pos = pool_num + offsets[cat_idx]
            sub = df_expanded[
                (df_expanded["Pop_Index"] == pool_num) & (df_expanded["POS"] == pos)
            ]
            if pos in diallelic_pos:
                row = sub.iloc[0]
                val = row["AF"]
                c, _ = allele_color_map[(pos, row["ALT"])]
                ax.bar(
                    x_pos, val, width=bar_width * 0.85,
                    color=c, edgecolor="black", linewidth=0.4
                )
            else:
                bottom = 0.0
                for _, row in sub.iterrows():
                    val = row["AF"]
                    c, _ = allele_color_map[(pos, row["ALT"])]
                    ax.bar(
                        x_pos, val, bottom=bottom, width=bar_width * 0.85,
                        color=c, edgecolor="black", linewidth=0.4
                    )
                    bottom += val

    # 1-chromosome copy detection threshold (1 / median 2N)
    med_2N = float(np.median(pool_sizes))
    thresh_val = 1.0 / med_2N
    thresh_label = f"1 Indiv. Threshold ({100.0 * thresh_val:.2f}%)"
    ax.axhline(thresh_val, color="darkred", linestyle="--", linewidth=1, label=thresh_label)

    legend_elements = [
        mpatches.Patch(facecolor=color, edgecolor="black", label=label)
        for (pos, alt), (color, label) in allele_color_map.items()
    ]
    legend_elements.append(
        Line2D([0], [0], color="darkred", linestyle="--", linewidth=1, label=thresh_label)
    )

    ax.legend(
        handles=legend_elements,
        loc="upper left",
        fontsize=6.5,
        title="Variant Alleles",
        title_fontsize=7.5,
        ncol=2,
        framealpha=0.9
    )

    ax.set_xticks(unique_pools)
    ax.set_xticklabels(format_pool_labels(pops), fontsize=8)
    ax.set_xlabel("Population Pool", fontsize=9, labelpad=8)
    ax.set_ylabel("Alternate Allele Frequency (FAD)", fontsize=9, labelpad=8)
    ax.set_ylim(0, 0.85)

    plt.tight_layout()
    png_path = os.path.join(out_dir, f"{prefix}_fad_allele_frequency_chart.png")
    pdf_path = os.path.join(out_dir, f"{prefix}_fad_allele_frequency_chart.pdf")
    svg_path = os.path.join(out_dir, f"{prefix}_fad_allele_frequency_chart.svg")
    plt.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.savefig(pdf_path, bbox_inches="tight")
    plt.savefig(svg_path, bbox_inches="tight")
    plt.close(fig)
    print(f"      Saved FAD Allele Frequency chart to: {png_path} (and .pdf, .svg)")

    return pd.DataFrame(variant_fad_summary_rows)


def plot_haplotype_frequency_chart(hap_df, pops, pool_sizes, out_dir, prefix):
    """
    Plots a grouped bar chart of phased multi-SNP haplotypes meeting the
    single-individual frequency cutoff (mean frequency >= 1 / 2N) across
    population pools using the Okabe-Ito palette.
    """
    if hap_df.empty:
        return

    n_pops = len(pops)
    seq_col = hap_df.columns[1]
    med_2N = float(np.median(pool_sizes))
    thresh_val = 1.0 / med_2N

    # Retain haplotypes meeting the single-individual cutoff (mean frequency >= 1 / 2N)
    mean_freqs = hap_df[pops].mean(axis=1)
    plot_df = hap_df[mean_freqs >= thresh_val].copy()
    if plot_df.empty:
        plot_df = hap_df.iloc[:len(OKABE_ITO_COLORS)].copy()

    num_cats = len(plot_df)

    hap_color_map = {}
    for idx, (_, row) in enumerate(plot_df.iterrows()):
        hid = row["Haplotype_ID"]
        hseq = row[seq_col]
        color = OKABE_ITO_COLORS[idx % len(OKABE_ITO_COLORS)]
        label = f"{hid} ({hseq})"
        hap_color_map[hid] = (color, label)

    fig, ax = plt.subplots(figsize=(12, 5.5), dpi=300)
    bar_width = min(0.06, 0.78 / max(1, num_cats))
    unique_pools = list(range(1, n_pops + 1))

    for p_idx, pop in enumerate(pops):
        pool_num = p_idx + 1
        offsets = np.linspace(
            -bar_width * (num_cats - 1) / 2.0,
            bar_width * (num_cats - 1) / 2.0,
            num_cats
        )
        for cat_idx, (_, row) in enumerate(plot_df.iterrows()):
            hid = row["Haplotype_ID"]
            val = float(row[pop])
            c, _ = hap_color_map[hid]
            x_pos = pool_num + offsets[cat_idx]
            ax.bar(
                x_pos, val, width=bar_width * 0.85,
                color=c, edgecolor="black", linewidth=0.4
            )

    thresh_label = f"1 Indiv. Threshold ({100.0 * thresh_val:.2f}%)"
    ax.axhline(thresh_val, color="darkred", linestyle="--", linewidth=1, label=thresh_label)

    legend_elements = [
        mpatches.Patch(facecolor=color, edgecolor="black", label=label)
        for hid, (color, label) in hap_color_map.items()
    ]
    legend_elements.append(
        Line2D([0], [0], color="darkred", linestyle="--", linewidth=1, label=thresh_label)
    )

    # Automatically position legend away from the tallest haplotype bars
    half = max(1, n_pops // 2)
    left_max = plot_df[pops[:half]].to_numpy().max()
    right_max = plot_df[pops[half:]].to_numpy().max()
    legend_loc = "upper right" if left_max > right_max else "upper left"

    ax.legend(
        handles=legend_elements,
        loc=legend_loc,
        fontsize=6.5,
        title="Phased Haplotypes",
        title_fontsize=7.5,
        ncol=2,
        framealpha=0.9
    )

    ax.set_xticks(unique_pools)
    ax.set_xticklabels(format_pool_labels(pops), fontsize=8)
    ax.set_xlabel("Population Pool", fontsize=9, labelpad=8)
    ax.set_ylabel("Phased Haplotype Frequency", fontsize=9, labelpad=8)
    ax.set_ylim(0, 0.85)

    plt.tight_layout()
    png_path = os.path.join(out_dir, f"{prefix}_haplotype_frequency_chart.png")
    pdf_path = os.path.join(out_dir, f"{prefix}_haplotype_frequency_chart.pdf")
    svg_path = os.path.join(out_dir, f"{prefix}_haplotype_frequency_chart.svg")
    plt.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.savefig(pdf_path, bbox_inches="tight")
    plt.savefig(svg_path, bbox_inches="tight")
    plt.close(fig)
    print(f"      Saved Phased Haplotype Frequency chart to: {png_path} (and .pdf, .svg)")


def reconstruct_phased_haplotypes(bam_dir, contig, vcf_positions, pops, pool_sizes, out_dir, prefix):
    """
    Links paired-end reads by QNAME in each population's BAM file to reconstruct
    physical multi-SNP haplotypes across all VCF variant positions, filters out
    sub-singleton haplotypes (< 0.5 / 2N_i), and exports:
      1. Phased haplotype frequency table (TSV)
      2. Phased haplotype frequency bar chart (PNG & PDF)
    Returns the haplotype DataFrame, cleaned per-pool fragment counts, and total
    phased fragment depths per pool for downstream haplotype F_ST estimation.
    """
    if not HAS_PYSAM:
        raise ImportError("Python package 'pysam' is required to read BAM files (pip install pysam).")

    print(f"\n[2/4] Reconstructing phased haplotypes from BAM alignments in: {bam_dir}")
    pos_0based = [p - 1 for p in vcf_positions]
    pos_set = set(pos_0based)
    pop_hap_counts = {}

    for idx, sample in enumerate(pops):
        bam_path = find_sample_bam(bam_dir, sample)
        frag_bases = defaultdict(dict)

        with pysam.AlignmentFile(bam_path, "rb") as bam:
            for read in bam.fetch(contig):
                if read.is_unmapped or read.mapping_quality < 30 or read.is_secondary or read.is_supplementary:
                    continue
                qname = read.query_name
                seq = read.query_sequence
                quals = read.query_qualities

                for qpos, refpos in read.get_aligned_pairs(matches_only=True):
                    if refpos in pos_set:
                        b = seq[qpos]
                        q = quals[qpos]
                        if q >= 20 and b in "ACGT":
                            # Retain the higher Phred-quality base call where R1 and R2 overlap
                            if refpos not in frag_bases[qname] or q > frag_bases[qname][refpos][1]:
                                frag_bases[qname][refpos] = (b, q)

        # Retain only complete fragments spanning all variant coordinates
        hap_counter = Counter()
        for qname, pos_dict in frag_bases.items():
            if len(pos_dict) == len(pos_0based):
                hap_str = "".join(pos_dict[p][0] for p in pos_0based)
                hap_counter[hap_str] += 1

        pop_hap_counts[sample] = hap_counter
        print(f"      {sample} (2N={int(pool_sizes[idx])}): "
              f"{sum(hap_counter.values())} complete phased fragments")

    # Filter out sub-singleton haplotypes (< 0.5 / 2N_i) within each pool and re-normalize
    clean_counts = {s: {} for s in pops}
    clean_totals = {}
    clean_freqs = {s: {} for s in pops}
    all_valid_haps = set()

    for idx, sample in enumerate(pops):
        total = sum(pop_hap_counts[sample].values())
        if total == 0:
            clean_totals[sample] = 0.0
            continue
        min_freq = 0.5 / float(pool_sizes[idx])
        kept = {h: c for h, c in pop_hap_counts[sample].items() if (c / total) >= min_freq}
        kept_total = float(sum(kept.values()))
        clean_totals[sample] = kept_total
        for h, c in kept.items():
            clean_counts[sample][h] = float(c)
            clean_freqs[sample][h] = c / kept_total
            all_valid_haps.add(h)

    sorted_haps = sorted(
        all_valid_haps,
        key=lambda h: sum(clean_freqs[s].get(h, 0.0) for s in pops),
        reverse=True
    )
    hap_ids = [f"Hap_{i:02d}" for i in range(1, len(sorted_haps) + 1)]

    # 1. Export phased haplotype frequencies TSV
    hap_tsv = os.path.join(out_dir, f"{prefix}_phased_haplotypes_by_pop.tsv")
    pos_label = f"Alleles_at_{'_'.join(map(str, vcf_positions))}"
    hap_rows = []
    for hid, hseq in zip(hap_ids, sorted_haps):
        row = {"Haplotype_ID": hid, pos_label: hseq}
        for s in pops:
            row[s] = round(clean_freqs[s].get(hseq, 0.0), 4)
        hap_rows.append(row)
    hap_df = pd.DataFrame(hap_rows)
    hap_df.to_csv(hap_tsv, sep="\t", index=False)
    print(f"      Saved phased haplotype frequencies to: {hap_tsv}")

    # 2. Plot Phased Haplotype Frequency Bar Chart
    plot_haplotype_frequency_chart(hap_df, pops, pool_sizes, out_dir, prefix)

    return hap_df, pos_label, clean_counts, clean_totals


# =============================================================================
# 2. Unbiased Single-Locus Pool-Seq F_ST Estimation & Heatmap Visualization
# =============================================================================

def compute_hivert_fst(allele_counts_list, pool_sizes_haploid):
    """
    Computes unbiased Pool-seq F_ST using the ANOVA method-of-moments estimator
    of Hivert et al. (2018), Genetics 210:315-330 (Equations 9-12).
    Accounts for unequal haploid pool sizes (n_i = 2N_i) and coverage variance.
    """
    n_i = np.asarray(pool_sizes_haploid, dtype=float)
    num_sum, den_sum = 0.0, 0.0
    per_item_fst = []

    for counts in allele_counts_list:
        counts = np.asarray(counts, dtype=float)
        C_1i = counts.sum(axis=1)
        C_1 = C_1i.sum()
        if C_1 == 0 or np.any(C_1i <= 1):
            per_item_fst.append(np.nan)
            continue

        C_2 = np.sum(C_1i ** 2)
        D_2 = np.sum((C_1i + n_i - 1.0) / n_i)
        D_2_star = np.sum(C_1i * (C_1i + n_i - 1.0) / n_i) / C_1

        if (D_2 - D_2_star) <= 0 or (C_1 - D_2) <= 0:
            per_item_fst.append(np.nan)
            continue

        n_c = (C_1 - C_2 / C_1) / (D_2 - D_2_star)
        p_ik = counts / C_1i[:, None]
        p_k = np.sum(C_1i[:, None] * p_ik, axis=0) / C_1

        # Mean Squares Within Pools (MSI, Eq. 10) and Between Pools (MSP, Eq. 11)
        ssi = np.sum(C_1i[:, None] * p_ik * (1.0 - p_ik))
        ssp = np.sum(C_1i[:, None] * ((p_ik - p_k[None, :]) ** 2))

        MSI = ssi / (C_1 - D_2)
        MSP = ssp / (D_2 - D_2_star)

        num = MSP - MSI
        den = MSP + (n_c - 1.0) * MSI
        per_item_fst.append(num / den if den > 0 else 0.0)

        num_sum += num
        den_sum += den

    locus_fst = num_sum / den_sum if den_sum > 0 else 0.0
    return locus_fst, per_item_fst


def plot_fst_heatmap(pw_df, locus_fst, contig, out_dir, out_stem, title_prefix="Pairwise Pool-Seq SNP Genetic Differentiation"):
    """
    Plots a lower-triangular pairwise F_ST heatmap:
      - Lower triangle (i > j) displays color-scaled pairwise F_ST once per pair.
      - Diagonal (i == j) is rendered as solid black blocks (#000000).
      - Upper triangle (i < j) is left blank.
    """
    pops = list(pw_df.index)
    mat = pw_df.values.astype(float).copy()
    n = len(pops)

    mask = np.triu(np.ones((n, n), dtype=bool), k=0)
    masked_mat = np.ma.masked_where(mask, mat)

    fig, ax = plt.subplots(figsize=(8.5, 7.2), dpi=300)
    cmap = plt.cm.YlOrRd.copy()
    cmap.set_bad(color="white")

    off_diag_vals = mat[np.tril_indices(n, k=-1)]
    vmax = max(0.15, float(np.nanmax(off_diag_vals)) * 1.05) if len(off_diag_vals) > 0 else 0.15
    im = ax.imshow(masked_mat, cmap=cmap, vmin=0.0, vmax=vmax)

    for i in range(n):
        for j in range(n):
            if i == j:
                ax.add_patch(Rectangle(
                    (j - 0.5, i - 0.5), 1, 1,
                    facecolor="#000000", edgecolor="white", linewidth=1.5
                ))
            elif i > j:
                ax.add_patch(Rectangle(
                    (j - 0.5, i - 0.5), 1, 1,
                    facecolor="none", edgecolor="white", linewidth=1.5
                ))
                val = mat[i, j]
                text_color = "white" if val > (vmax * 0.58) else "#222222"
                ax.text(j, i, f"{val:.3f}", ha="center", va="center",
                        color=text_color, fontsize=9, fontweight="bold")

    ax.set_xticks(np.arange(n))
    ax.set_yticks(np.arange(n))
    ax.set_xticklabels(pops, fontsize=10, fontweight="bold", rotation=45, ha="right")
    ax.set_yticklabels(pops, fontsize=10, fontweight="bold")
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(n - 0.5, -0.5)

    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(top=False, right=False, bottom=True, left=True)

    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label(r"Locus-level $\hat{F}_{\mathrm{ST}}^{\mathrm{pool}}$",
                   fontsize=11, fontweight="bold")

    ax.set_title(
        f"{title_prefix} ({contig})\n"
        f"Locus-level $\\hat{{F}}_{{\\mathrm{{ST}}}}^{{\\mathrm{{pool}}}} = {locus_fst:.4f}$",
        fontsize=12, fontweight="bold", pad=14
    )

    plt.tight_layout()
    png_path = os.path.join(out_dir, f"{out_stem}.png")
    pdf_path = os.path.join(out_dir, f"{out_stem}.pdf")
    svg_path = os.path.join(out_dir, f"{out_stem}.svg")
    plt.savefig(png_path, dpi=300)
    plt.savefig(pdf_path)
    plt.savefig(svg_path)
    plt.close(fig)
    print(f"      Saved lower-triangular F_ST heatmap to: {png_path} (and .pdf, .svg)")


def compute_and_export_haplotype_fst(hap_df, seq_col, clean_counts, clean_totals, pops, pool_sizes, contig, out_dir, prefix):
    """
    Computes unbiased Pool-seq F_ST (Hivert et al., 2018, Equations 9-12) for
    phased haplotypes meeting the single-individual cutoff (mean frequency >= 1 / 2N):
      1. Per-haplotype F_ST table (evaluating each haplotype k against all other
         phased fragments [r_ik, C_1i - r_ik] across pools, plus the overall
         locus-level haplotype F_ST column).
      2. Overall single-locus multiallelic haplotype F_ST and lower-triangular
         pairwise haplotype F_ST matrix (TSV) and heatmap (PNG & PDF).
    Returns the overall locus haplotype F_ST and number of retained haplotypes.
    """
    print("\n[4/4] Computing Unbiased Haplotype F_ST (>= 1/2N cutoff) and pairwise heatmap...")
    n_pops = len(pops)
    med_2N = float(np.median(pool_sizes))
    cutoff = 1.0 / med_2N

    # Filter to haplotypes meeting the single-individual cutoff (mean frequency >= 1 / 2N)
    mean_freqs = hap_df[pops].mean(axis=1)
    kept_hap_df = hap_df[mean_freqs >= cutoff].copy()
    if kept_hap_df.empty:
        print("      WARNING: No haplotypes met the >= 1/2N cutoff for haplotype F_ST.")
        return np.nan, 0

    kept_seqs = list(kept_hap_df[seq_col])
    kept_ids = list(kept_hap_df["Haplotype_ID"])
    print(f"      Retained {len(kept_ids)} haplotypes with mean frequency >= {cutoff:.4f} (1/{int(med_2N)})")

    # 1. Compute per-haplotype F_ST: binary [r_ik, C_1i - r_ik] for each haplotype k
    per_hap_fst = []
    for hseq in kept_seqs:
        bin_mat = np.zeros((n_pops, 2), dtype=float)
        for p_idx, pop in enumerate(pops):
            c_ik = clean_counts[pop].get(hseq, 0.0)
            tot_i = clean_totals[pop]
            bin_mat[p_idx, 0] = c_ik
            bin_mat[p_idx, 1] = max(0.0, tot_i - c_ik)
        hap_fst_val, _ = compute_hivert_fst([bin_mat], pool_sizes)
        per_hap_fst.append(max(0.0, hap_fst_val))

    # 2. Construct multiallelic count matrix (n_pops x K_kept) for single-locus Equation 12
    multiallelic_hap_mat = np.zeros((n_pops, len(kept_seqs)), dtype=float)
    for p_idx, pop in enumerate(pops):
        for k_idx, hseq in enumerate(kept_seqs):
            multiallelic_hap_mat[p_idx, k_idx] = clean_counts[pop].get(hseq, 0.0)

    overall_hap_fst, _ = compute_hivert_fst([multiallelic_hap_mat], pool_sizes)
    overall_hap_fst = max(0.0, float(overall_hap_fst))
    print(f"      Overall Single-Locus Haplotype Pool-Seq F_ST: {overall_hap_fst:.4f}")

    hap_fst_df = pd.DataFrame({
        "Haplotype_ID": kept_ids,
        seq_col: kept_seqs,
        "Mean_Frequency": np.round(kept_hap_df[pops].mean(axis=1).values, 4),
        "Min_Frequency": np.round(kept_hap_df[pops].min(axis=1).values, 4),
        "Max_Frequency": np.round(kept_hap_df[pops].max(axis=1).values, 4),
        "Unbiased_Haplotype_Pool_FST": np.round(per_hap_fst, 4),
        "Overall_Locus_Haplotype_Pool_FST": round(overall_hap_fst, 4)
    })
    hap_fst_tsv = os.path.join(out_dir, f"{prefix}_per_haplotype_Fst.tsv")
    hap_fst_df.to_csv(hap_fst_tsv, sep="\t", index=False)
    print(f"      Saved per-haplotype and overall locus haplotype F_ST table to: {hap_fst_tsv}")

    # 3. Compute lower-triangular pairwise haplotype F_ST matrix (each pair once)
    pw_hap_fst_mat = np.full((n_pops, n_pops), np.nan)
    for i in range(1, n_pops):
        for j in range(i):
            pair_mat = [multiallelic_hap_mat[[i, j], :]]
            pair_fst, _ = compute_hivert_fst(pair_mat, pool_sizes[[i, j]])
            pw_hap_fst_mat[i, j] = round(max(0.0, pair_fst), 4)

    pw_hap_df = pd.DataFrame(pw_hap_fst_mat, index=pops, columns=pops)
    pw_hap_tsv = os.path.join(out_dir, f"{prefix}_pairwise_haplotype_pool_Fst_lower_triangle.tsv")
    pw_hap_df.to_csv(pw_hap_tsv, sep="\t", na_rep="")
    print(f"      Saved lower-triangular pairwise Haplotype F_ST matrix to: {pw_hap_tsv}")

    # 4. Plot lower-triangular pairwise Haplotype F_ST heatmap
    plot_fst_heatmap(
        pw_df=pw_hap_df,
        locus_fst=overall_hap_fst,
        contig=contig,
        out_dir=out_dir,
        out_stem=f"{prefix}_pairwise_haplotype_pool_Fst_heatmap",
        title_prefix="Pairwise Haplotype Genetic Differentiation"
    )

    return overall_hap_fst, len(kept_ids)


# =============================================================================
# Main Pipeline Execution
# =============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Single-Locus Pool-Seq Allele/Haplotype Profiler and Unbiased F_ST Pipeline."
    )
    parser.add_argument("-v", "--vcf", required=True,
                        help="Path to input multi-sample VCF file (must contain FORMAT/FAD)")
    parser.add_argument("-b", "--bam-dir", required=True,
                        help="Directory containing indexed BAM files for each population")
    parser.add_argument("-s", "--sample-file", required=True,
                        help="Whitespace-delimited text file: Col 1 = population name, "
                             "Col 2 = number of pooled individuals")
    parser.add_argument("-o", "--out-dir", required=True,
                        help="Output directory for all tables and figures")
    parser.add_argument("-p", "--ploidy", type=int, default=2,
                        help="Organism ploidy level (default: 2 for diploids -> haploid 2N = 2 * N_ind)")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    prefix = os.path.splitext(os.path.basename(args.vcf))[0]
    if prefix.endswith(".vcf"):
        prefix = os.path.splitext(prefix)[0]

    # Load per-population individual counts
    n_ind_dict = parse_sample_size_file(args.sample_file)

    # Step 1: Parse VCF and strictly extract FORMAT/FAD counts
    print(f"\n[1/4] Parsing VCF and extracting fragment allelic depths (FAD) from: {args.vcf}")
    sample_cols = []
    snp_records = []
    raw_counts_by_snp = []

    with open(args.vcf, "r") as f:
        for line in f:
            if line.startswith("#CHROM"):
                sample_cols = line.strip().split("\t")[9:]
            elif not line.startswith("#") and line.strip():
                fields = line.strip().split("\t")
                chrom, pos, _, ref, alt, _, _, _, fmt_str = fields[:9]

                fmt_keys = fmt_str.split(":")
                if "FAD" not in fmt_keys:
                    raise ValueError(
                        f"Variant at {chrom}:{pos} in '{args.vcf}' does not contain the required "
                        f"FORMAT/FAD field (found FORMAT='{fmt_str}'). This pipeline strictly "
                        f"requires Fragment Allelic Depth (FAD) and does not fall back to AD."
                    )
                depth_idx = fmt_keys.index("FAD")

                counts_dict = {}
                for s_name, s_val in zip(sample_cols, fields[9:]):
                    c_vals = [int(x) for x in s_val.split(":")[depth_idx].split(",")]
                    counts_dict[s_name] = np.array(c_vals, dtype=float)

                snp_records.append({"CHROM": chrom, "POS": int(pos), "REF": ref, "ALT": alt})
                raw_counts_by_snp.append(counts_dict)

    pops = sorted(sample_cols, key=natural_sort_key)
    missing_pops = [p for p in pops if p not in n_ind_dict]
    if missing_pops:
        raise KeyError(
            f"Populations in VCF missing from '{args.sample_file}': {', '.join(missing_pops)}"
        )

    n_pops = len(pops)
    n_snps = len(snp_records)
    n_individuals = np.array([n_ind_dict[p] for p in pops], dtype=int)
    pool_sizes = (n_individuals * args.ploidy).astype(float)  # Haploid chromosomes per pool (2N_i)
    contig = snp_records[0]["CHROM"]
    vcf_positions = [r["POS"] for r in snp_records]

    variant_fad_summary_df = export_and_plot_fad_allele_frequencies(
        snp_records=snp_records,
        raw_counts_by_snp=raw_counts_by_snp,
        pops=pops,
        pool_sizes=pool_sizes,
        out_dir=args.out_dir,
        prefix=prefix
    )

    # Step 2: Reconstruct phased haplotypes from BAMs and export TSV & chart
    hap_df, seq_col, clean_hap_counts, clean_hap_totals = reconstruct_phased_haplotypes(
        bam_dir=args.bam_dir,
        contig=contig,
        vcf_positions=vcf_positions,
        pops=pops,
        pool_sizes=pool_sizes,
        out_dir=args.out_dir,
        prefix=prefix
    )

    # Step 3: Compute unbiased SNP-level Pool-seq F_ST (per-SNP, overall locus, and pairwise)
    print("\n[3/4] Computing Unbiased SNP-Level Pool-Seq F_ST (Hivert et al., 2018) and pairwise heatmap...")
    clean_allele_counts = []
    for snp_idx in range(n_snps):
        mat = []
        for p_idx, pop in enumerate(pops):
            counts = raw_counts_by_snp[snp_idx][pop].copy()
            tot = counts.sum()
            if tot > 0:
                # Zero out sub-singleton noise (< 0.5 / 2N_i) in each pool
                counts[(counts / tot) < (0.5 / pool_sizes[p_idx])] = 0.0
            mat.append(counts)
        clean_allele_counts.append(np.vstack(mat))

    locus_fst, per_snp_fst = compute_hivert_fst(clean_allele_counts, pool_sizes)
    locus_fst = max(0.0, float(locus_fst))
    print(f"      Overall Locus SNP Unbiased Pool-Seq F_ST: {locus_fst:.4f}")

    snp_df = pd.DataFrame(snp_records)
    snp_df = pd.merge(snp_df, variant_fad_summary_df, on=["CHROM", "POS"], how="left")
    snp_df["Unbiased_Pool_FST"] = np.round(per_snp_fst, 4)
    snp_df["Overall_Locus_SNP_Pool_FST"] = round(locus_fst, 4)
    snp_fst_tsv = os.path.join(args.out_dir, f"{prefix}_per_snp_Fst.tsv")
    snp_df.to_csv(snp_fst_tsv, sep="\t", index=False)
    print(f"      Saved per-SNP F_ST, overall locus SNP F_ST, and variant FAD table to: {snp_fst_tsv}")

    # Populate ONLY the lower triangle (i > j) so each pairwise comparison is computed once
    pw_fst_mat = np.full((n_pops, n_pops), np.nan)
    for i in range(1, n_pops):
        for j in range(i):
            pair_counts = [c[[i, j], :] for c in clean_allele_counts]
            pair_fst, _ = compute_hivert_fst(pair_counts, pool_sizes[[i, j]])
            pw_fst_mat[i, j] = round(max(0.0, pair_fst), 4)

    pw_df = pd.DataFrame(pw_fst_mat, index=pops, columns=pops)
    pw_tsv = os.path.join(out_dir := args.out_dir, f"{prefix}_pairwise_unbiased_pool_Fst_lower_triangle.tsv")
    pw_df.to_csv(pw_tsv, sep="\t", na_rep="")
    print(f"      Saved lower-triangular pairwise SNP F_ST matrix to: {pw_tsv}")

    plot_fst_heatmap(
        pw_df=pw_df,
        locus_fst=locus_fst,
        contig=contig,
        out_dir=args.out_dir,
        out_stem=f"{prefix}_pairwise_pool_Fst_heatmap",
        title_prefix="Pairwise Pool-Seq SNP Genetic Differentiation"
    )

    # Step 4: Compute unbiased Haplotype-level Pool-seq F_ST (>= 1/2N cutoff) & heatmap
    overall_hap_fst, n_kept_haps = compute_and_export_haplotype_fst(
        hap_df=hap_df,
        seq_col=seq_col,
        clean_counts=clean_hap_counts,
        clean_totals=clean_hap_totals,
        pops=pops,
        pool_sizes=pool_sizes,
        contig=contig,
        out_dir=args.out_dir,
        prefix=prefix
    )

    # Export locus-level F_ST and FAD summary table
    locus_summary_df = pd.DataFrame([{
        "CHROM": contig,
        "Num_Populations": n_pops,
        "Num_Variant_Positions": n_snps,
        "Overall_Mean_Variant_FAD": round(float(variant_fad_summary_df["Mean_FAD"].mean()), 2),
        "Min_Variant_Mean_FAD": round(float(variant_fad_summary_df["Mean_FAD"].min()), 2),
        "Max_Variant_Mean_FAD": round(float(variant_fad_summary_df["Mean_FAD"].max()), 2),
        "Min_Pool_By_Variant_FAD": int(variant_fad_summary_df["Min_Pool_FAD"].min()),
        "Max_Pool_By_Variant_FAD": int(variant_fad_summary_df["Max_Pool_FAD"].max()),
        "Overall_Locus_SNP_Pool_FST": round(locus_fst, 4),
        "Num_Haplotypes_Above_1_2N": int(n_kept_haps),
        "Overall_Locus_Haplotype_Pool_FST": round(overall_hap_fst, 4) if not np.isnan(overall_hap_fst) else np.nan
    }])
    locus_summary_tsv = os.path.join(args.out_dir, f"{prefix}_locus_Fst_and_FAD_summary.tsv")
    locus_summary_df.to_csv(locus_summary_tsv, sep="\t", index=False)
    print(f"      Saved locus-level F_ST and FAD summary table to: {locus_summary_tsv}")
    print("\nPipeline complete.\n")


if __name__ == "__main__":
    main()