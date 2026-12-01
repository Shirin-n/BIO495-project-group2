#!/usr/bin/env python3
"""Import rank-0 AlphaFold Server models and render the coral NLR comparison."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import shlex
from zipfile import ZipFile

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np
import pandas as pd

from prepare_exploratory_followup import CANDIDATE_IDS, NLR, OUT
from run_nlr_pilot import fasta


MODELS = OUT / "structures"
AA3 = dict(zip(
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    "ACDEFGHIKLMNPQRSTVWY",
    strict=True,
))
COLORS = {"NACHT": "#15758b", "LRR": "#b34864", "Other": "#b8c1ca"}


def read_ca_trace(cif):
    """Read the atom_site loop written by AlphaFold Server, retaining C-alpha atoms."""
    lines = iter(cif.splitlines())
    for line in lines:
        if line.strip().startswith("_atom_site."):
            break
    else:
        raise ValueError("Model is missing the mmCIF atom_site table")

    columns = []
    while line.strip().startswith("_atom_site."):
        columns.append(line.strip().split(".", 1)[1])
        line = next(lines)
    index = {column: i for i, column in enumerate(columns)}
    if not line.strip() or line.lstrip().startswith("#"):
        line = next(lines)
    rows = []
    while line.strip() and not line.lstrip().startswith(("#", "loop_", "_")):
        fields = shlex.split(line)
        if len(fields) != len(columns):
            raise ValueError("Unexpected row format in AlphaFold Server atom_site table")
        if fields[index["label_atom_id"]] == "CA":
            rows.append((fields[index["label_asym_id"]],
                         int(fields[index["label_seq_id"]]),
                         AA3[fields[index["label_comp_id"]]],
                         tuple(float(fields[index[f"Cartn_{xyz}"]]) for xyz in "xyz"),
                         float(fields[index["B_iso_or_equiv"]])))
        line = next(lines, "")
    return rows


def import_archive(archive, candidate_id, sequence):
    with ZipFile(archive) as zf:
        members = zf.namelist()

        def member(suffix):
            matches = [name for name in members if name.endswith(suffix)]
            if len(matches) != 1:
                raise ValueError(f"Expected one {suffix} member of {archive.name}")
            return zf.read(matches[0])

        cif = member("_model_0.cif")
        full = json.loads(member("_full_data_0.json"))
        summary = json.loads(member("_summary_confidences_0.json"))
        request, = json.loads(member("_job_request.json"))
        entry, = request["sequences"]
        protein = entry["proteinChain"]
        if protein["sequence"] != sequence or protein["count"] != 1:
            raise ValueError(f"Job request differs from the single-chain FASTA for {candidate_id}")

    rows = read_ca_trace(cif.decode())
    chain, positions, residues, coordinates, plddt = zip(*rows, strict=True)
    if len(set(chain)) != 1 or tuple(range(1, len(sequence) + 1)) != positions or "".join(residues) != sequence:
        raise ValueError(f"Model residues do not match the FASTA for {candidate_id}")
    if full["token_chain_ids"] != list(chain) or full["token_res_ids"] != list(positions):
        raise ValueError(f"PAE token order differs from model residue order for {candidate_id}")
    xyz = np.asarray(coordinates, dtype=np.float32)
    plddt = np.asarray(plddt, dtype=np.float32)
    pae = np.asarray(full["pae"], dtype=np.float32)
    validate_arrays(xyz, plddt, pae, len(sequence))
    MODELS.mkdir(parents=True, exist_ok=True)
    (MODELS / f"{candidate_id}.cif").write_bytes(cif)
    np.savez_compressed(MODELS / f"{candidate_id}.npz", xyz=xyz, plddt=plddt, pae=pae)
    info = {
        "candidate_id": candidate_id,
        "source": "Google DeepMind AlphaFold Server (AlphaFold 3)",
        "job_name": request["name"],
        "model_seeds": request["modelSeeds"],
        "rank": 0,
        "ptm": summary["ptm"],
        "ranking_score": summary["ranking_score"],
        "model_has_clash": bool(summary["has_clash"]),
        "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        "mmcif_sha256": hashlib.sha256(cif).hexdigest(),
        "archive_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
    }
    (MODELS / f"{candidate_id}.json").write_text(json.dumps(info, indent=2) + "\n")


def validate_arrays(xyz, plddt, pae, length):
    if xyz.shape != (length, 3) or plddt.shape != (length,) or pae.shape != (length, length):
        raise ValueError("Structure and confidence dimensions do not match the input sequence")
    if not all(np.isfinite(array).all() for array in (xyz, plddt, pae)):
        raise ValueError("Model outputs contain non-finite coordinates or confidence values")
    if not ((0 <= plddt) & (plddt <= 100)).all() or (pae < 0).any():
        raise ValueError("Model confidence values fall outside their valid ranges")


def draw_model(axes, coordinates, plddt, pae, intervals, species):
    trace, confidence, matrix = axes
    x = np.arange(1, len(plddt) + 1)
    labels = np.full(len(plddt), "Other", dtype=object)
    for region, start, end in intervals:
        labels[start - 1:end] = region
        confidence.axvspan(start - 0.5, end + 0.5, color=COLORS[region], alpha=0.24, linewidth=0)
    # Orthographic view oriented along principal axes, with equal spatial scaling.
    centered = coordinates - coordinates.mean(axis=0)
    _, _, rotation = np.linalg.svd(centered, full_matrices=False)
    xyz = centered @ rotation.T
    trace.add_collection3d(Line3DCollection(
        np.stack([xyz[:-1], xyz[1:]], axis=1),
        colors=[COLORS[region] for region in labels[:-1]],
        linewidths=np.where(labels[:-1] == "Other", 0.85, 1.65),
    ))
    limit = float(np.abs(xyz).max()) * 1.04
    trace.set(xlim=(-limit, limit), ylim=(-limit, limit), zlim=(-limit, limit))
    trace.set_box_aspect((1, 1, 1), zoom=1.15)
    trace.set_proj_type("ortho")
    trace.view_init(elev=23, azim=53)
    trace.set_axis_off()
    species_label = species.replace(" ", r"\ ")
    trace.set_title(f"$\\it{{{species_label}}}$\nPredicted Cα trace", fontsize=11)

    confidence.plot(x, plddt, color="#263545", linewidth=0.85)
    confidence.axhline(70, color="#77838f", linestyle="--", linewidth=0.7)
    confidence.set(xlim=(0.5, len(x) + 0.5), ylim=(0, 103),
                   xlabel="Residue", ylabel="Cα pLDDT", title="Local confidence")
    confidence.spines[["top", "right"]].set_visible(False)

    image = matrix.imshow(pae, origin="upper", cmap="magma_r", vmin=0, vmax=32,
                          interpolation="nearest", extent=(0.5, len(x) + 0.5, len(x) + 0.5, 0.5))
    matrix.set(xlabel="Scored residue", ylabel="Alignment residue", title="Predicted aligned error")
    return image, labels


def compare_models(shortlist, sequences):
    fig = plt.figure(figsize=(11, 7), layout="constrained")
    grid = fig.add_gridspec(2, 4, width_ratios=(1.06, 1.15, 1, 0.055))
    records = []
    for i, row in enumerate(shortlist.itertuples(index=False)):
        name = row.candidate_id
        info = json.loads((MODELS / f"{name}.json").read_text())
        if info["sequence_sha256"] != hashlib.sha256(sequences[name].encode()).hexdigest():
            raise ValueError(f"Saved model has a different input sequence for {name}")
        cif = (MODELS / f"{name}.cif").read_bytes()
        if hashlib.sha256(cif).hexdigest() != info["mmcif_sha256"]:
            raise ValueError(f"Saved coordinates do not match the AlphaFold Server model for {name}")
        with np.load(MODELS / f"{name}.npz", allow_pickle=False) as arrays:
            coordinates, plddt, pae = (arrays[key] for key in ("xyz", "plddt", "pae"))
        validate_arrays(coordinates, plddt, pae, row.length)
        intervals = [("NACHT" if name == "NACHT" else "LRR", int(start), int(end))
                     for name, start, end in re.findall(r"([^;:]+):(\d+)-(\d+)", row.domains)]
        if len(intervals) != row.nacht_domains + row.lrr_domains or not all(
            1 <= start <= end <= row.length for _, start, end in intervals
        ):
            raise ValueError(f"Domain coordinates do not match the shortlist for {name}")

        axes = (fig.add_subplot(grid[i, 0], projection="3d"),
                fig.add_subplot(grid[i, 1]), fig.add_subplot(grid[i, 2]))
        image, labels = draw_model(axes, coordinates, plddt, pae, intervals, row.species)
        nacht, lrr = labels == "NACHT", labels == "LRR"
        records.append({
            "candidate_id": name,
            "species": row.species,
            "length": row.length,
            "pTM": info["ptm"],
            "model_has_clash": info["model_has_clash"],
            "whole_chain_median_plddt": np.median(plddt),
            "nacht_median_plddt": np.median(plddt[nacht]),
            "lrr_median_plddt": np.median(plddt[lrr]),
            "nacht_within_median_pae_A": np.median(pae[np.ix_(nacht, nacht)]),
            "lrr_within_median_pae_A": np.median(pae[np.ix_(lrr, lrr)]),
            "align_nacht_score_lrr_median_pae_A": np.median(pae[np.ix_(nacht, lrr)]),
            "align_lrr_score_nacht_median_pae_A": np.median(pae[np.ix_(lrr, nacht)]),
        })
    fig.colorbar(image, cax=fig.add_subplot(grid[:, 3]), label="PAE (Å)")
    fig.legend(handles=[Line2D([0], [0], color=color, linewidth=3, label=region)
                        for region, color in COLORS.items()], loc="outside lower center",
               ncols=3, frameon=False)
    fig.suptitle("AlphaFold 3 predictions for two coral NLR candidates", weight="bold", fontsize=15)
    fig.savefig(OUT / "predicted_nlr_structures.png", dpi=175, facecolor="white")
    plt.close(fig)
    pd.DataFrame.from_records(records).to_csv(
        OUT / "predicted_structure_confidence.tsv", sep="\t", index=False, float_format="%.3f"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archives", type=Path, nargs=2, metavar=("AHY_ZIP", "PDAM_ZIP"),
        help="Import original AlphaFold Server ZIPs in shortlist order before plotting.",
    )
    args = parser.parse_args()
    shortlist = pd.read_csv(OUT / "structure_candidate_shortlist.tsv", sep="\t")
    if shortlist["candidate_id"].tolist() != CANDIDATE_IDS:
        raise ValueError("Unexpected structural candidate shortlist")
    sequences = fasta(NLR / "canonical_candidates.faa")
    if args.archives:
        for candidate_id, archive in zip(CANDIDATE_IDS, args.archives, strict=True):
            import_archive(archive, candidate_id, sequences[candidate_id])
    compare_models(shortlist, sequences)


if __name__ == "__main__":
    main()
