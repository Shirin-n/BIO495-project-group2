#!/usr/bin/env python3
"""Regenerate the post-v1 candidate shortlist and exploratory follow-up figures."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyBboxPatch
import numpy as np
import pandas as pd

from run_nlr_pilot import fasta


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/exploratory_followup"
NLR = ROOT / "data/processed/nlr_v1"
COHORT = ROOT / "data/processed/primary_strict_mito_agree"
CANDIDATE_IDS = ["jaAcrHyac4__g6192.t1", "jaPocDami1__g11040.t1"]


def write_candidate_shortlist():
    candidates = pd.read_csv(NLR / "canonical_candidates.tsv", sep="\t")
    if not candidates["candidate_id"].is_unique:
        raise ValueError("Candidate IDs must be unique")
    selected = candidates.set_index("candidate_id").loc[CANDIDATE_IDS]
    sequences = fasta(NLR / "canonical_candidates.faa")
    required = ["canonical", "is_representative", "eligible_for_count", "nacht"]
    flags = [
        "missing_gtf_start_codon",
        "missing_gtf_stop_codon",
        "multiple_core_domains",
        "mixed_core_models",
        "overlapping_core_models",
    ]
    if (
        not selected[required].all().all()
        or selected[flags].any().any()
        or not selected[["internal_stop_count", "ambiguous_residues"]].eq(0).all().all()
        or not selected["nacht_domains"].eq(1).all()
        or not selected["lrr_domains"].gt(0).all()
    ):
        raise ValueError("A shortlisted protein no longer meets the selection criteria")
    for candidate_id, row in selected.iterrows():
        if len(sequences[candidate_id]) != row["length"]:
            raise ValueError(f"FASTA length differs from the candidate table for {candidate_id}")
    columns = ["species", "length", "nacht_domains", "lrr_domains", "domains"]
    selected[columns].to_csv(OUT / "structure_candidate_shortlist.tsv", sep="\t")


def simkaniaceae_samples():
    counts = pd.read_csv(COHORT / "counts.tsv.gz", sep="\t", dtype={0: str}, index_col=0)
    taxonomy = pd.read_csv(
        COHORT / "taxonomy.tsv", sep="\t", dtype={"feature_id": str}
    ).set_index("feature_id")
    metadata = pd.read_csv(COHORT / "sample_metadata.tsv", sep="\t").set_index(
        "sample_id"
    )
    if not all(index.is_unique for index in (counts.index, counts.columns, taxonomy.index, metadata.index)):
        raise ValueError("Cohort OTU IDs and sample IDs must be unique")
    if set(counts.index) != set(taxonomy.index) or set(counts.columns) != set(metadata.index):
        raise ValueError("Cohort counts, taxonomy and metadata have inconsistent IDs")

    labels = taxonomy.loc[counts.index, "taxonomy"].str.split(";").map(
        lambda ranks: {rank.strip() for rank in ranks}
    )
    family = labels.map(lambda ranks: "f__Simkaniaceae" in ranks)
    genus = labels.map(lambda ranks: "g__Simkania" in ranks)
    if (genus & ~family).any():
        raise ValueError("A Simkania source label falls outside the recorded Simkaniaceae family")

    depth = counts.sum(axis=0).reindex(metadata.index)
    if not depth.gt(0).all() or not depth.eq(metadata["postfilter_depth"]).all():
        raise ValueError("Count totals differ from the recorded post-filter depths")
    family_reads = counts.loc[family].sum(axis=0)
    genus_reads = counts.loc[genus].sum(axis=0)
    samples = metadata[["canonical_species"]].rename(columns={"canonical_species": "species"})
    samples = samples.assign(
        filtered_reads=depth,
        simkaniaceae_reads=family_reads,
        simkaniaceae_relative_abundance=family_reads / depth,
        simkania_labeled_reads=genus_reads,
    ).reset_index().sort_values(["species", "sample_id"])
    samples.to_csv(OUT / "simkaniaceae_samples.tsv", sep="\t", index=False, float_format="%.12g")
    taxonomy.loc[family, ["taxonomy"]].assign(
        simkania_genus_label=genus.loc[family]
    ).rename_axis("feature_id").to_csv(OUT / "simkaniaceae_otu_labels.tsv", sep="\t")
    return samples


def plot_samples(samples):
    fig, ax = plt.subplots(figsize=(9.0, 4.8), layout="constrained")
    yticks = []
    for y, (species, group) in enumerate(samples.groupby("species", sort=True)):
        percent = group["simkaniaceae_relative_abundance"] * 100
        offsets = np.linspace(-0.31, 0.31, len(group)) if len(group) > 1 else [0]
        ax.axhline(y, color="#e4eaf0", linewidth=0.8, zorder=0)
        ax.scatter(percent, y + np.asarray(offsets), s=34, color="#126977",
                   edgecolor="white", linewidth=0.6, zorder=2, clip_on=False)
        yticks.append(f"{species}  (n = {len(group)})")
    ax.set(yticks=range(len(yticks)), yticklabels=yticks,
           xlabel="Simkaniaceae reads (% of filtered reads, symlog scale)")
    ax.invert_yaxis()
    ax.set_xscale("symlog", linthresh=0.01)
    ax.set_xticks([0, 0.01, 0.1, 1, 10], ["0", "0.01", "0.1", "1", "10"])
    ax.set_xlim(left=0)
    ax.set_title("Simkaniaceae in the primary coral tissue cohort", loc="left", weight="bold", pad=14)
    ax.tick_params(axis="both", length=0, pad=7)
    ax.spines[["right", "left", "top"]].set_visible(False)
    fig.savefig(OUT / "simkaniaceae_abundance.png", dpi=180, facecolor="white")
    plt.close(fig)


def plot_fish_schematic():
    fig, panels = plt.subplots(1, 2, figsize=(9.5, 3.9), facecolor="white")
    fig.subplots_adjust(left=0.035, right=0.965, top=0.74, bottom=0.15, wspace=0.12)
    ink = "#172d3c"
    fig.text(0.037, 0.91, "Published FISH observations in coral tissue", fontsize=17, weight="bold", color=ink)
    fig.text(0.037, 0.84, "Conceptual schematic of published observations", fontsize=10, color="#536676")
    for ax in panels:
        ax.set(xlim=(0, 1), ylim=(0, 1))
        ax.axis("off")
        ax.add_patch(FancyBboxPatch((0.025, 0.07), 0.95, 0.79, boxstyle="round,pad=0.02",
                                    facecolor="#eff5f8", edgecolor="#d4e1e8"))
    left, right = panels
    left.text(0.06, 0.90, r"$\it{Acropora\ hyacinthus}$", fontsize=13, color=ink)
    left.text(0.08, 0.73, "Coral tissue", fontsize=10, color=ink)
    for x, y in [(0.23, 0.43), (0.53, 0.33), (0.75, 0.54)]:
        left.add_patch(Ellipse((x, y), 0.13, 0.16, facecolor="#6a7886", edgecolor="#394958"))
    left.text(0.08, 0.14, "Bacterial aggregates across tissue regions", fontsize=10, color=ink)
    right.text(0.06, 0.90, r"$\it{Pocillopora\ acuta}$", fontsize=13, color=ink)
    right.text(0.08, 0.73, "Tentacle tip tissue", fontsize=10, color=ink)
    right.add_patch(Ellipse((0.40, 0.49), 0.25, 0.26, facecolor="#f2bf62", edgecolor="#8e620e"))
    right.add_patch(Ellipse((0.63, 0.49), 0.13, 0.14, facecolor="#c06c96", edgecolor="#843d65"))
    right.text(0.08, 0.26, "Gold: Endozoicomonadaceae signal", fontsize=9.7, color=ink)
    right.text(0.08, 0.16, r"Purple: Chlamydiae signal linked to $\it{Simkania}$", fontsize=9.7, color=ink)
    fig.text(0.055, 0.10, "Wada et al. (2019)", fontsize=9.5, color="#536676")
    fig.text(0.54, 0.10, "Maire et al. (2023), Figure 3D–G", fontsize=9.5, color="#536676")
    fig.text(0.055, 0.042, "Shapes are schematic and omit host cell boundaries.", fontsize=9, color="#536676")
    fig.savefig(OUT / "fish_literature_schematic.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    write_candidate_shortlist()
    plot_samples(simkaniaceae_samples())
    plot_fish_schematic()
