#!/usr/bin/env python3
"""Alignment-based coverage and conservation around the supplied EfaFRG reference.

Does not run a domain predictor, aligner, structure predictor, or tree inference.
Requires Python >=3.9, numpy, matplotlib and biopython.

Default coordinates are 1-based and inclusive on EfaFRG: proposed region
7-275 and reported Pfam match 22-104. The supplied 393-aa sequence matches
positions 1-393 of WP_002382833.1, which ends with two additional residues (RI).
"""

import argparse
import csv
import hashlib
import json
import math
import platform
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path


VERSION = "1.3.0"
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
EFA_SEQUENCE = (
    "MIHIESVSKFLSELQALGGNKEFFFRGENREFSKRSPSIYQKEQLVKNSDKYYSRLIAENPSALRSNPFETLSNLQHYGARTRLLDITSNPLIALFFAVIEPNDEPGYVYVYESEDIKFDTNHTAIMKAAINFLPGDMVMNFIKEEDSEDQDENFLQKLNEKTNLREQLCNPESIRKDLKKAHIVISTKKTDRIIRQSGNFIMPAFEYEEDSVSKSIEDLSVIDKENQVPILFEIDSRKKQKILNELSSLGINEGSVYPDVEHQTKYLERFFGEQSSITQKFSESEDKKKFIIEHYENENRIFGPKSFFVPDSMESNLSNEERLFLNGFHTTNSTFVKEEDNYFVGIRADYFVVEIGTTENPIDKQDTIDTEFAVVTANHKGSRYVTVIRLDN"
)
COLOURS = {
    "DUF6452": "#1B9E77", "DUF6782 + M78": "#D95F02",
    "HNH_4": "#7570B3", "KwaB": "#E7298A", "LRS4": "#66A61E",
    "NACHT_N": "#E6AB02", "Phage_DsbA": "#A6761D", "pYEATS": "#1F78B4",
    "RNase_T": "#E31A1C", "SpoIIID": "#6A3D9A",
    "Stephen original FRG": "#111111", "EfaFRG reference": "#111111",
}


def arguments():
    repository = Path(__file__).resolve().parents[1]
    run = repository / "work"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alignment", type=Path,
                        default=run / "alignment" / "frg_super5.afa")
    parser.add_argument("--tree", type=Path, default=None,
                        help="Newick tree; default: existing midpoint-rooted full tree, then IQ-TREE tree.")
    parser.add_argument("--annotations", type=Path,
                        default=repository / "inputs" /
                        "original_candidate_tree_annotations.tsv")
    parser.add_argument("--synthesized-annotations", type=Path,
                        help="TSV of the synthesis selections and optional EfaFRG reference, in display order. Requires protein_id; family, role, and colour are optional.")
    parser.add_argument("--no-annotations", action="store_true",
                        help="Highlight only the reference; no candidate table required.")
    parser.add_argument("--reference-id", default=None,
                        help="Optional accession of the supplied EfaFRG sequence or the verified full-length WP_002382833.1.")
    parser.add_argument("--reference-only", action="store_true",
                        help="The --reference-id row is an added coordinate template, not a dataset protein. Exclude only this row from statistics and tree matching.")
    parser.add_argument("--write-reference-fasta", type=Path, default=None,
                        help="Write the supplied EfaFRG as >EfaFRG_coordinate_reference, then exit without reading/analyzing the alignment.")
    parser.add_argument("--larger-start", type=int, default=7)
    parser.add_argument("--larger-end", type=int, default=275)
    parser.add_argument("--pfam-start", type=int, default=22)
    parser.add_argument("--pfam-end", type=int, default=104)
    parser.add_argument("--include-lrs4", action="store_true",
                        help="Include the LRS4-labelled candidate in the candidate strip.")
    parser.add_argument("--min-unique-count", type=int, default=10,
                        help="Minimum distinct full protein sequences represented at a position for conservation (default 10).")
    parser.add_argument("--outdir", type=Path,
                        default=run / "efa_extended_region_analysis")
    parser.add_argument("--overwrite", action="store_true",
                        help="Allow writing into an existing nonempty output directory.")
    parser.add_argument("--version", action="version", version=VERSION)
    args = parser.parse_args()
    if args.tree is None:
        rooted = run / "figures" / "frg_current_midpoint_rooted.treefile"
        args.tree = rooted if rooted.is_file() else (
            run / "iqtree" / "frg_trimal_gt50_LG_F_G4.treefile")
    if not (1 <= args.larger_start <= args.pfam_start <= args.pfam_end
            <= args.larger_end <= len(EFA_SEQUENCE)):
        parser.error("Require: 1 <= larger-start <= pfam-start <= pfam-end <= larger-end <= EfaFRG length.")
    if args.min_unique_count < 1:
        parser.error("--min-unique-count must be positive")
    if args.reference_only and not args.reference_id:
        parser.error("--reference-only requires an explicit --reference-id")
    return args


def log(message):
    print(message, flush=True)


def write_tsv(path, rows, fields=None):
    rows = list(rows)
    if fields is None:
        if not rows:
            raise ValueError("Need explicit column names for an empty table")
        fields = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_alignment(path, SeqIO):
    sequences, hashes, lengths = {}, {}, {}
    width = None
    allowed = set(AMINO_ACIDS + "-BXZJUO?*")
    for record in SeqIO.parse(str(path), "fasta"):
        protein_id = record.id
        if protein_id in sequences:
            raise ValueError("Duplicate alignment accession: " + protein_id)
        seq = str(record.seq).upper().replace(".", "-")
        if not seq:
            raise ValueError("Empty sequence: " + protein_id)
        unexpected = set(seq) - allowed
        if unexpected:
            raise ValueError("Unexpected characters in %s: %s" %
                             (protein_id, sorted(unexpected)))
        if width is None:
            width = len(seq)
        elif len(seq) != width:
            raise ValueError("Input is not rectangular: " + protein_id)
        ungapped = seq.replace("-", "")
        sequences[protein_id] = seq
        lengths[protein_id] = len(ungapped)
        hashes[protein_id] = hashlib.sha256(ungapped.encode("ascii")).hexdigest()
    if not sequences:
        raise ValueError("No sequences in alignment")
    return sequences, hashes, lengths, width


def choose_reference(sequences, requested):
    matches = sorted(protein_id for protein_id, seq in sequences.items()
                     if seq.replace("-", "") == EFA_SEQUENCE)
    preferred = "WP_002382833.1"
    compatible = set(matches)
    if sequences.get(preferred, "").replace("-", "") == EFA_SEQUENCE + "RI":
        compatible.add(preferred)
    if requested:
        if requested not in sequences:
            raise ValueError("Requested reference accession absent: " + requested)
        if requested not in compatible:
            raise ValueError("The requested row does not match either verified EfaFRG reference.")
        return requested, matches
    if not compatible:
        raise ValueError("No verified EfaFRG reference row found in the untrimmed alignment.")
    return (preferred if preferred in compatible else matches[0]), matches


def ordered_accessions(tree_path, sequence_ids, Phylo, allowed_panel_ids=()):
    tree = Phylo.read(str(tree_path), "newick")
    order, stack = [], [tree.root]
    while stack:
        node = stack.pop()
        if node.clades:
            stack.extend(reversed(node.clades))
        elif node.name is None:
            raise ValueError("Unnamed tip in input tree")
        else:
            order.append(node.name)
    if len(order) != len(set(order)):
        raise ValueError("Duplicate tip names in tree")
    alignment_ids, tree_ids = set(sequence_ids), set(order)
    missing = sorted(alignment_ids - tree_ids - set(allowed_panel_ids))
    extra = sorted(tree_ids - alignment_ids)
    if missing or extra:
        raise ValueError(
            "Tree/alignment accession sets differ. Alignment IDs absent from tree: "
            "%d (%s); tree IDs absent from alignment: %d (%s). No rows are silently dropped."
            % (len(missing), ", ".join(missing[:10]), len(extra), ", ".join(extra[:10])))
    return order


def synthesized_candidates(path, sequences):
    selected, seen = [], set()
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "protein_id" not in (reader.fieldnames or []):
            raise ValueError("Synthesized-candidate table needs a protein_id column")
        for record in reader:
            protein_id = (record["protein_id"] or "").strip()
            if not protein_id or protein_id in seen:
                raise ValueError("Empty or duplicate synthesized-candidate accession: " + protein_id)
            seen.add(protein_id)
            label = (record.get("family") or "").strip()
            colour = (record.get("colour") or "").strip()
            role = (record.get("role") or "Selected for synthesis").strip()
            selected.append(dict(protein_id=protein_id, label=label, role=role,
                                 colour=colour or COLOURS.get(label, "#444444")))
    if not selected:
        raise ValueError("Synthesized-candidate table has no protein rows")
    missing = sorted(seen - set(sequences))
    if missing:
        raise ValueError("Synthesized candidates absent from the alignment: " +
                         ", ".join(missing) +
                         ". Add their exact sequences to a copy of the alignment for the strip.")
    return selected


def candidates(args, order, reference_id):
    row_by_id = {protein_id: i for i, protein_id in enumerate(order)}
    selected, status = [], []
    if not args.no_annotations:
        with args.annotations.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if "protein_id" not in (reader.fieldnames or []):
                raise ValueError("Candidate table needs a protein_id column")
            seen = set()
            for record in reader:
                protein_id = record["protein_id"].strip()
                if protein_id in seen:
                    raise ValueError("Duplicate candidate accession: " + protein_id)
                seen.add(protein_id)
                family = record.get("family", protein_id).strip()
                marker_id = record.get("marker_id", "").strip()
                excluded = (protein_id == "WP_058304293.1" and not args.include_lrs4
                            and protein_id != reference_id)
                state = ("excluded_LRS4" if excluded else
                         "present" if protein_id in row_by_id else "absent_from_dataset")
                status.append(dict(protein_id=protein_id, historical_label=family,
                                   marker_id=marker_id, status=state))
                if state == "present":
                    name = ((marker_id + ". ") if marker_id else "") + family
                    selected.append(dict(protein_id=protein_id, label=name,
                                         colour=COLOURS.get(family, "#444444"),
                                         row=row_by_id[protein_id]))
    if reference_id not in row_by_id:
        status.append(dict(protein_id=reference_id, historical_label="EfaFRG coordinate template",
                           marker_id="", status="coordinate_reference_only_not_counted"))
    elif reference_id not in {item["protein_id"] for item in selected}:
        selected.append(dict(protein_id=reference_id, label="EfaFRG reference",
                             colour="#111111", row=row_by_id[reference_id]))
        status.append(dict(protein_id=reference_id, historical_label="EfaFRG reference",
                           marker_id="", status="present_added_reference"))
    return selected, status


def column_statistics(matrix, weights, lookup, ref_codes, minimum, np):
    codes = lookup[matrix]
    present = codes > 0
    raw_counts = np.stack([(codes == i).sum(axis=0) for i in range(1, 21)])
    weighted_counts = np.stack([
        np.sum((codes == i) * weights[:, None], axis=0) for i in range(1, 21)])
    raw_total = raw_counts.sum(axis=0)
    weighted_total = weighted_counts.sum(axis=0)
    probabilities = np.divide(
        weighted_counts, weighted_total[None, :],
        out=np.zeros_like(weighted_counts), where=weighted_total[None, :] > 0)
    logs = np.zeros_like(probabilities)
    np.log2(probabilities, out=logs, where=probabilities > 0)
    conservation = 1.0 + np.sum(probabilities * logs, axis=0) / math.log2(20)
    enough = weighted_total + 1e-8 >= minimum
    conservation[~enough] = np.nan
    consensus_index = weighted_counts.argmax(axis=0)
    consensus = np.array(list(AMINO_ACIDS))[consensus_index]
    consensus[weighted_total == 0] = "?"
    consensus_frequency = probabilities[consensus_index, np.arange(matrix.shape[1])]
    identity_reference = probabilities[ref_codes - 1, np.arange(matrix.shape[1])]
    consensus_frequency[~enough] = np.nan
    identity_reference[~enough] = np.nan
    return dict(
        present=present, raw_total=raw_total, weighted_total=weighted_total,
        coverage=raw_total / matrix.shape[0],
        weighted_coverage=weighted_total / weights.sum(),
        conservation=conservation, consensus=consensus,
        consensus_frequency=consensus_frequency, identity_reference=identity_reference,
        gap_count=(matrix == ord("-")).sum(axis=0),
        ambiguity_count=((matrix != ord("-")) & ~present).sum(axis=0),
    )


def windows(args, np):
    positions = np.arange(1, len(EFA_SEQUENCE) + 1)
    large = (positions >= args.larger_start) & (positions <= args.larger_end)
    pfam = (positions >= args.pfam_start) & (positions <= args.pfam_end)
    result = {
        "larger_region": large, "pfam_segment": pfam,
        "outside_pfam_within_larger": large & ~pfam,
        "n_terminal_flank": large & (positions < args.pfam_start),
        "c_terminal_flank": large & (positions > args.pfam_end),
    }
    return {name: mask for name, mask in result.items() if mask.any()}


def longest_missing_run(row, np):
    bounds = np.flatnonzero(np.concatenate(([True], row, [True])))
    return int(np.max(np.diff(bounds) - 1))


def format_number(value):
    return "NA" if not math.isfinite(float(value)) else "%.8g" % value


def make_plots(args, matrix, stats, window_masks, coverages, selected, panel, panel_matrix,
               plt, np, ListedColormap, Patch, Rectangle):
    out = args.outdir
    length, n = matrix.shape[1], matrix.shape[0]
    pos = np.arange(1, length + 1)
    states = np.zeros(matrix.shape, dtype=np.uint8)
    states[(matrix != ord("-")) & ~stats["present"]] = 1
    states[stats["present"]] = 2
    cmap = ListedColormap(["#FFFFFF", "#BDBDBD", "#247BA0"])
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8,
        "axes.titlesize": 10, "axes.labelsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
        "svg.fonttype": "none", "pdf.compression": 9,
    })
    fig = plt.figure(figsize=(12, 13), constrained_layout=True)
    grid = fig.add_gridspec(7, 1, height_ratios=[0.65, 1.05, 1.05, 4.2, 1.5, 0.12, 1.6])
    track = fig.add_subplot(grid[0])
    cov = fig.add_subplot(grid[1], sharex=track)
    cons = fig.add_subplot(grid[2], sharex=track)
    heat = fig.add_subplot(grid[3], sharex=track)
    strip = fig.add_subplot(grid[4], sharex=track)
    distribution = fig.add_subplot(grid[6])

    track.set_xlim(0.5, length + 0.5)
    track.set_ylim(0, 1.5)
    for start, end, y, colour, title in [
        (args.larger_start, args.larger_end, 0.92, "#008577", "Proposed region"),
        (args.pfam_start, args.pfam_end, 0.28, "#D9822B", "Reported Pfam match"),
    ]:
        track.add_patch(Rectangle((start - 0.5, y), end - start + 1, 0.32,
                                  facecolor=colour, alpha=0.85))
        track.text((start + end) / 2, y + 0.16,
                   "%s: %d-%d (%d aa)" % (title, start, end, end - start + 1),
                   ha="center", va="center", color="white", fontsize=8)
    track.set_title("A  Coverage and conservation in EfaFRG reference coordinates", loc="left")
    track.axis("off")

    for ax in (cov, cons):
        ax.axvspan(args.larger_start - 0.5, args.larger_end + 0.5,
                   color="#008577", alpha=0.055, zorder=0)
        ax.axvspan(args.pfam_start - 0.5, args.pfam_end + 0.5,
                   color="#D9822B", alpha=0.13, zorder=0)
        ax.grid(axis="y", alpha=0.16, linewidth=0.5)
        ax.tick_params(axis="x", labelbottom=False)
    cov.plot(pos, 100 * stats["coverage"], color="#247BA0", lw=1.2,
             label="All proteins")
    cov.plot(pos, 100 * stats["weighted_coverage"], color="#555555", lw=1,
             linestyle="--", label="Exact-duplicate-corrected")
    cov.set_ylabel("Residue coverage (%)")
    cov.set_ylim(-2, 103)
    cov.legend(loc="lower right", frameon=False, fontsize=7, ncol=2)

    cons.plot(pos, stats["conservation"], color="#6A3D9A", lw=1.1,
              label="1 - H / log2(20)")
    cons.plot(pos, stats["identity_reference"], color="#008577", lw=0.9,
              label="Identity to EfaFRG among observed residues")
    cons.set_ylabel("Conservation / identity")
    cons.set_ylim(-0.02, 1.03)
    cons.legend(loc="lower right", frameon=False, fontsize=7)
    cons.set_title("B  Exact-duplicate-corrected residue statistics; gaps excluded", loc="left")

    heat.imshow(states, cmap=cmap, vmin=0, vmax=2, aspect="auto",
                interpolation="none", extent=(0.5, length + 0.5, n + 0.5, 0.5))
    for start, end in [(args.pfam_start, args.pfam_end)]:
        heat.axvline(start - 0.5, color="#D9822B", lw=0.7, linestyle="--")
        heat.axvline(end + 0.5, color="#D9822B", lw=0.7, linestyle="--")
    ticks = np.unique(np.rint(np.linspace(1, n, 6)).astype(int))
    heat.set_yticks(ticks)
    heat.set_yticklabels(["%s" % format(int(x), ",") for x in ticks])
    heat.set_ylabel("Proteins in input-tree tip order")
    heat.tick_params(axis="x", labelbottom=False)
    heat.set_title("C  All %s dataset proteins; no dataset proteins excluded" % format(n, ","), loc="left")
    for item in selected:
        heat.scatter([1.5], [item["row"] + 1], marker="*", s=24,
                     color=item["colour"], edgecolor="black", linewidth=0.25,
                     zorder=4)
    heat.legend(handles=[Patch(facecolor="#247BA0", label="Standard amino acid"),
                         Patch(facecolor="white", edgecolor="#888888", label="Gap"),
                         Patch(facecolor="#BDBDBD", label="Ambiguous / nonstandard")],
                loc="upper right", fontsize=7, framealpha=0.95, ncol=3)

    panel_states = np.zeros(panel_matrix.shape, dtype=np.uint8)
    panel_states[panel_matrix != ord("-")] = 1
    panel_states[np.isin(panel_matrix, list(AMINO_ACIDS.encode("ascii")))] = 2
    strip.imshow(panel_states, cmap=cmap, vmin=0, vmax=2, aspect="auto",
                 interpolation="none",
                 extent=(0.5, length + 0.5, len(panel) + 0.5, 0.5))
    strip.set_yticks(np.arange(1, len(panel) + 1))
    strip.set_yticklabels([" | ".join(filter(None, (item["label"], item["protein_id"])))
                          for item in panel], fontsize=6.5)
    for tick, item in zip(strip.get_yticklabels(), panel):
        tick.set_color(item["colour"])
    if not args.synthesized_annotations:
        panel_title = "Highlighted proteins (candidate names are historical labels)"
    elif any(item["role"] == "Reference" for item in panel):
        panel_title = "EfaFRG and Stephen's synthesis selections (original construct labels)"
    else:
        panel_title = "Stephen's synthesized FRG proteins (original construct labels)"
    strip.set_title(panel_title, loc="left", fontsize=8)
    strip.set_xlabel("EfaFRG amino-acid position (1-based)")
    for start in (args.pfam_start - 0.5, args.pfam_end + 0.5):
        strip.axvline(start, color="#D9822B", lw=0.7, linestyle="--")

    display_names = {"larger_region": "Larger region",
                     "pfam_segment": "Reported Pfam segment",
                     "outside_pfam_within_larger": "Flanks outside Pfam"}
    legend_names = {name: "%s (%d aa)" % (display_names[name], int(mask.sum()))
                    for name, mask in window_masks.items() if name in display_names}
    for name, colour in [("larger_region", "#008577"),
                         ("pfam_segment", "#D9822B"),
                         ("outside_pfam_within_larger", "#6A3D9A")]:
        if name not in coverages:
            continue
        values, counts = np.unique(100 * coverages[name], return_counts=True)
        distribution.step(np.r_[0, values], np.r_[0, 100 * np.cumsum(counts) / n],
                          where="post", lw=1.4, color=colour, label=legend_names[name])
    distribution.axvline(90, color="#777777", lw=0.8, linestyle="--")
    distribution.set_xlim(0, 101)
    distribution.set_ylim(0, 102)
    distribution.set_xlabel("Reference positions covered per protein (%)")
    distribution.set_ylabel("Cumulative proteins (%)")
    distribution.set_title("D  Per-protein coverage; denominator includes every dataset protein", loc="left")
    distribution.grid(alpha=0.16, linewidth=0.5)
    distribution.legend(loc="upper left", frameon=False, fontsize=7)
    fig.suptitle("How far does aligned FRG sequence extend beyond the reported Pfam match?",
                 fontsize=13, fontweight="bold")
    for extension in ("pdf", "svg", "png"):
        fig.savefig(out / ("frg_extended_region_figure." + extension), dpi=600)
    plt.close(fig)
    plt.imsave(out / "heatmap_native_resolution.png", states,
               cmap=cmap, vmin=0, vmax=2, origin="upper")


def main():
    args = arguments()
    if args.write_reference_fasta is not None:
        path = args.write_reference_fasta
        contents = ">EfaFRG_coordinate_reference\n" + EFA_SEQUENCE + "\n"
        if path.exists():
            if path.read_text() != contents:
                raise ValueError("Refusing to overwrite a different reference file: " + str(path))
            log("Reference FASTA already exists and matches the supplied sequence: " + str(path))
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("x") as handle:
                handle.write(contents)
            log("Wrote supplied EfaFRG reference (%d aa): %s" % (len(EFA_SEQUENCE), path))
        return
    try:
        import numpy as np
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import ListedColormap
        from matplotlib.patches import Patch, Rectangle
        import Bio
        from Bio import Phylo, SeqIO
    except ImportError as error:
        raise SystemExit("Missing dependency: %s\nInstall numpy matplotlib biopython in your active environment." % error)

    inputs = [args.alignment, args.tree]
    if args.synthesized_annotations:
        inputs.append(args.synthesized_annotations)
    elif not args.no_annotations:
        inputs.append(args.annotations)
    for path in inputs:
        if not path.is_file():
            raise ValueError("Input file not found: " + str(path))
    if args.outdir.exists() and any(args.outdir.iterdir()) and not args.overwrite:
        raise ValueError("Output directory is nonempty. Choose another --outdir, or use --overwrite.")

    log("Reading the ORIGINAL untrimmed alignment...")
    sequences, hashes, protein_lengths, alignment_width = load_alignment(args.alignment, SeqIO)
    reference_id, reference_matches = choose_reference(sequences, args.reference_id)
    log("EfaFRG reference verified: %s (%d aa; plotting positions 1-%d)" %
        (reference_id, protein_lengths[reference_id], len(EFA_SEQUENCE)))
    dataset_ids = set(sequences)
    if args.reference_only:
        dataset_ids.remove(reference_id)
        if not dataset_ids:
            raise ValueError("No dataset proteins remain after excluding the coordinate template")
        log("Coordinate-only reference excluded from dataset counts and tree matching.")
    synthesized = (synthesized_candidates(args.synthesized_annotations, dataset_ids)
                   if args.synthesized_annotations else None)
    panel_ids = {item["protein_id"] for item in synthesized or []}
    order = ordered_accessions(args.tree, dataset_ids, Phylo, panel_ids)
    panel_only_ids = sorted(panel_ids - set(order))
    if panel_only_ids:
        log("Synthesized proteins plotted only in the strip: " + ", ".join(panel_only_ids))
    if synthesized is None:
        selected, candidate_status = candidates(args, order, reference_id)
        panel = selected
    else:
        panel = synthesized
        row_by_id = {protein_id: row for row, protein_id in enumerate(order)}
        selected = []
        candidate_status = []
        for item in panel:
            protein_id = item["protein_id"]
            if item["role"] == "Reference" and protein_id != reference_id:
                raise ValueError("Panel reference does not match the verified coordinate reference: "
                                 + protein_id)
            if protein_id in row_by_id:
                selected.append(dict(item, row=row_by_id[protein_id]))
            if item["role"] == "Reference":
                status = "reference_in_panel"
            elif protein_id in row_by_id:
                status = "synthesized_panel_and_dataset"
            else:
                status = "synthesized_panel_only"
            candidate_status.append(dict(protein_id=protein_id, historical_label=item["label"],
                                         marker_id="", status=status))
    ref_alignment = np.frombuffer(sequences[reference_id].encode("ascii"), dtype=np.uint8)
    reference_columns = np.flatnonzero(ref_alignment != ord("-"))[:len(EFA_SEQUENCE)]
    if len(reference_columns) != len(EFA_SEQUENCE):
        raise ValueError("Reference coordinate mapping failed")
    matrix = np.vstack([
        np.frombuffer(sequences[protein_id].encode("ascii"), dtype=np.uint8)[reference_columns]
        for protein_id in order])
    panel_matrix = np.vstack([
        np.frombuffer(sequences[item["protein_id"]].encode("ascii"), dtype=np.uint8)[reference_columns]
        for item in panel])
    lookup = np.zeros(256, dtype=np.uint8)
    for index, residue in enumerate(AMINO_ACIDS, 1):
        lookup[ord(residue)] = index
    ref_codes = lookup[np.frombuffer(EFA_SEQUENCE.encode("ascii"), dtype=np.uint8)]
    group_sizes = Counter(hashes[protein_id] for protein_id in order)
    weights = np.array([1.0 / group_sizes[hashes[protein_id]] for protein_id in order])
    log("Calculating coverage and residue conservation...")
    stats = column_statistics(matrix, weights, lookup, ref_codes,
                              args.min_unique_count, np)
    window_masks = windows(args, np)
    covered_counts = {name: stats["present"][:, mask].sum(axis=1)
                      for name, mask in window_masks.items()}
    coverages = {name: counts / int(window_masks[name].sum())
                 for name, counts in covered_counts.items()}
    args.outdir.mkdir(parents=True, exist_ok=True)
    out = args.outdir
    with (out / "EfaFRG_reference.fasta").open("w") as handle:
        handle.write(">EfaFRG | positions_1_to_393_of=" + reference_id + "\n" + EFA_SEQUENCE + "\n")

    positions = []
    for i in range(len(EFA_SEQUENCE)):
        positions.append(dict(
            reference_position=i + 1, reference_residue=EFA_SEQUENCE[i],
            original_alignment_column=int(reference_columns[i]) + 1,
            in_larger_region=int(window_masks["larger_region"][i]),
            in_reported_pfam=int(window_masks["pfam_segment"][i]),
            proteins_with_standard_residue=int(stats["raw_total"][i]),
            proteins_with_gap=int(stats["gap_count"][i]),
            proteins_with_ambiguous_residue=int(stats["ambiguity_count"][i]),
            raw_coverage_fraction=format_number(stats["coverage"][i]),
            exact_duplicate_corrected_coverage_fraction=format_number(stats["weighted_coverage"][i]),
            distinct_full_sequences_with_residue=format_number(stats["weighted_total"][i]),
            weighted_consensus_residue=str(stats["consensus"][i]),
            weighted_consensus_frequency=format_number(stats["consensus_frequency"][i]),
            weighted_identity_to_reference=format_number(stats["identity_reference"][i]),
            weighted_shannon_conservation=format_number(stats["conservation"][i]),
        ))
    write_tsv(out / "per_position_statistics.tsv", positions)

    protein_rows = []
    span_start = int(reference_columns[args.larger_start - 1])
    span_end = int(reference_columns[args.larger_end - 1]) + 1
    region_length = int(window_masks["larger_region"].sum())
    reference_bytes = np.frombuffer(EFA_SEQUENCE.encode("ascii"), dtype=np.uint8)
    selected_by_id = {item["protein_id"]: item["label"] for item in selected}
    for row_index, protein_id in enumerate(order):
        source_span = np.frombuffer(sequences[protein_id].encode("ascii"), dtype=np.uint8)[span_start:span_end]
        total_span_residues = int(np.count_nonzero(lookup[source_span]))
        region_presence = stats["present"][row_index, window_masks["larger_region"]]
        matching = ((matrix[row_index] == reference_bytes)
                    & stats["present"][row_index] & window_masks["larger_region"])
        denom = int(covered_counts["larger_region"][row_index])
        result = dict(
            tree_row=row_index + 1, protein_id=protein_id,
            highlighted_label=selected_by_id.get(protein_id, ""),
            ungapped_protein_length=protein_lengths[protein_id],
            shorter_than_larger_region_length=int(protein_lengths[protein_id] < region_length),
            identical_full_sequence_group_size=group_sizes[hashes[protein_id]],
            exact_duplicate_weight=format_number(weights[row_index]),
            full_sequence_sha256=hashes[protein_id],
            longest_missing_run_in_larger_region=longest_missing_run(region_presence, np),
            inserted_standard_residues_within_larger_alignment_span=total_span_residues - denom,
            identity_to_reference_among_observed_larger_region_residues=(
                format_number(int(matching.sum()) / denom) if denom else "NA"),
        )
        for name, mask in window_masks.items():
            result[name + "_covered_positions"] = int(covered_counts[name][row_index])
            result[name + "_reference_positions"] = int(mask.sum())
            result[name + "_coverage_fraction"] = format_number(coverages[name][row_index])
        protein_rows.append(result)
    write_tsv(out / "per_protein_coverage.tsv", protein_rows)
    write_tsv(out / "candidate_status.tsv", candidate_status,
              ["protein_id", "historical_label", "marker_id", "status"])
    write_tsv(out / "tree_order.tsv", [dict(tree_row=i + 1, protein_id=protein_id)
                                       for i, protein_id in enumerate(order)])

    thresholds = []
    for name, fractions in coverages.items():
        for threshold in (0.5, 0.8, 0.9, 0.95, 1.0):
            qualifies = fractions + 1e-12 >= threshold
            thresholds.append(dict(
                region=name, reference_positions=int(window_masks[name].sum()),
                minimum_coverage_fraction=threshold,
                proteins_meeting_threshold=int(qualifies.sum()), proteins_total=len(order),
                fraction_meeting_threshold=format_number(qualifies.mean()),
                exact_duplicate_corrected_fraction=format_number(weights[qualifies].sum() / weights.sum()),
            ))
    write_tsv(out / "coverage_threshold_summary.tsv", thresholds)
    log("Rendering the figure and native-resolution heatmap...")
    make_plots(args, matrix, stats, window_masks, coverages, selected, panel, panel_matrix,
               plt, np, ListedColormap, Patch, Rectangle)

    manifest = dict(
        script_version=VERSION, timestamp_utc=datetime.now(timezone.utc).isoformat(),
        python=platform.python_version(), numpy=np.__version__,
        matplotlib=matplotlib.__version__, biopython=Bio.__version__,
        arguments={key: str(value) if isinstance(value, Path) else value
                   for key, value in vars(args).items()},
        input_sha256={str(path.resolve()): sha256_file(path) for path in inputs},
        reference_accession=reference_id, all_exact_reference_matches=reference_matches,
        reference_is_coordinate_only=args.reference_only,
        alignment_sequences=len(sequences),
        reference_accession_length=protein_lengths[reference_id],
        lower_panel_accessions=[item["protein_id"] for item in panel],
        lower_panel_only_accessions=panel_only_ids,
        reference_length=len(EFA_SEQUENCE), reference_sha256=hashlib.sha256(EFA_SEQUENCE.encode("ascii")).hexdigest(),
        coordinates="1-based inclusive; supplied by user on EfaFRG; not independently reannotated",
        original_alignment_columns=alignment_width, proteins=len(order),
        distinct_full_protein_sequences=len(group_sizes), highlighted_proteins=len(selected),
        proteins_shorter_than_proposed_region=sum(protein_lengths[protein_id] < region_length for protein_id in order),
        coverage_definition="Fraction of reference positions occupied by one of the 20 standard amino acids; gaps and ambiguous residues excluded from numerator. All dataset proteins in denominator; an explicitly designated coordinate-only template is not counted.",
        conservation_definition="1 - Shannon entropy/log2(20), conditional on standard residues, exact-full-sequence-duplicate corrected. Weight of each full sequence = 1 / its exact duplicate count. Masked below min-unique-count represented distinct full sequences. Not phylogenetic weighting.",
        insertion_definition="Positions where the reference has a gap are absent from the reference-coordinate heatmap. Per-protein inserted standard residues within the proposed region's alignment span are reported separately.",
        inference_limits=[
            "Coverage is an alignment-derived observation, not proof of homology or a structural domain.",
            "Statistics depend on correctness of the supplied full-length alignment.",
            "A single reference coordinate system may underrepresent divergent clades; compare representative references/alignments before publication.",
            "Short proteins are flagged, not automatically called fragments or excluded.",
            "Candidate family labels are historical; no new domain annotations are calculated.",
        ],
    )
    with (out / "run_manifest.json").open("w") as handle:
        json.dump(manifest, handle, indent=2)
        handle.write("\n")
    primary = next(item for item in thresholds if item["region"] == "larger_region"
                   and item["minimum_coverage_fraction"] == 0.9)
    report = (
        "FRG extended-region analysis\n"
        "============================\n"
        "Reference: %s (positions 1-%d match the supplied EfaFRG sequence)\n"
        "Proposed region: %d-%d (%d reference positions)\n"
        "Reported Pfam segment: %d-%d (%d reference positions)\n"
        "Proteins: %d; exact distinct full sequences: %d\n"
        "Proteins with >=90%% larger-region coverage: %d/%d (%.2f%%)\n"
        "Dataset counts exclude the optional coordinate template and synthesized strip rows absent from the tree.\n"
        "Coverage does not by itself establish homology or a structural domain.\n\n"
        "Paper figure: frg_extended_region_figure.pdf / .svg / .png\n"
        "Native heatmap: heatmap_native_resolution.png (one pixel row per protein); row identities: tree_order.tsv\n"
        "The PDF/SVG heatmap embeds native image pixels; text and curves remain vector graphics.\n"
        "The paper-sized PNG cannot display all 9,000+ rows separately; inspect the native heatmap or zoom the PDF/SVG.\n"
        "per_position_statistics.tsv: coverage, entropy conservation and reference identity.\n"
        "per_protein_coverage.tsv: larger region, short segment, both flanks, missing runs and inserted residues.\n"
        "coverage_threshold_summary.tsv: counts at 50, 80, 90, 95 and 100%% coverage.\n"
        "candidate_status.tsv: highlighted, excluded and absent candidate accessions.\n"
        "run_manifest.json: methods, input checksums, versions and limitations.\n"
    ) % (reference_id, len(EFA_SEQUENCE), args.larger_start, args.larger_end, region_length,
         args.pfam_start, args.pfam_end, args.pfam_end - args.pfam_start + 1,
         len(order), len(group_sizes), primary["proteins_meeting_threshold"], len(order),
         100 * primary["proteins_meeting_threshold"] / len(order))
    (out / "RESULTS_AND_METHODS.txt").write_text(report)
    log(report)
    log("Output directory: " + str(out))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        raise SystemExit("ERROR: " + str(error))
