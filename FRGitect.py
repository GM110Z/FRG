#!/usr/bin/env python3

import argparse
import subprocess
from pathlib import Path
from collections import defaultdict, OrderedDict
import math
import csv

import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
from matplotlib.backends.backend_pdf import PdfPages


def parse_args():
    p = argparse.ArgumentParser(
        description=(
            "Run Pfam hmmscan on FRG protein FASTAs, filter Pfam hits, remove overlapping duplicate "
            "domain calls, group proteins by non-FRG Pfam architecture, pick representatives, and draw all "
            "representatives in batches."
        )
    )

    p.add_argument("--faa-dir", required=True, help="Directory containing .faa/.fa/.fasta files")
    p.add_argument("--pfam-db", required=True, help="Path to Pfam-A.hmm")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument("--frg-keyword", required=True, help="Keyword/accession used to identify the FRG domain, e.g. FRG or PF08867")

    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--force", action="store_true", help="Re-run hmmscan and regenerate filtered hit tables even if they already exist")
    p.add_argument("--force-filter", action="store_true", help="Regenerate filtered Pfam hit tables without rerunning hmmscan")
    p.add_argument("--batch-size", type=int, default=100, help="Number of representative architectures to draw per page")

    p.add_argument(
        "--all-proteins-are-frg",
        action="store_true",
        help="Treat every input protein as FRG-containing. Useful if the input FASTA is already pre-filtered FRG proteins.",
    )

    p.add_argument("--min-domain-score", type=float, default=15.0)
    p.add_argument("--max-i-evalue", type=float, default=1e-3)
    p.add_argument("--max-c-evalue", type=float, default=1e-3)
    p.add_argument(
        "--same-domain-overlap",
        type=float,
        default=0.50,
        help="Collapse same-Pfam hits on the same protein if they overlap by this fraction of the shorter hit.",
    )

    p.add_argument(
        "--label-chars",
        type=int,
        default=80,
        help="Maximum architecture label length shown in plot before truncation. Default: 80",
    )

    return p.parse_args()


def read_fasta_lengths(faa):
    lengths = {}
    seq_id = None
    seq = []

    with open(faa) as handle:
        for line in handle:
            line = line.rstrip()
            if not line:
                continue

            if line.startswith(">"):
                if seq_id is not None:
                    lengths[seq_id] = len("".join(seq))
                seq_id = line[1:].split()[0]
                seq = []
            else:
                seq.append(line)

        if seq_id is not None:
            lengths[seq_id] = len("".join(seq))

    return lengths


def run_hmmscan(faa, pfam_db, domtblout, threads):
    cmd = [
        "hmmscan",
        "--cpu", str(threads),
        "--incT", "15",
        "--domtblout", str(domtblout),
        str(pfam_db),
        str(faa),
    ]

    with open(domtblout.with_suffix(".hmmscan.log"), "w") as log:
        subprocess.run(cmd, stdout=log, stderr=log, check=True)


def parse_domtblout(domtblout):
    hits = []

    with open(domtblout) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue

            parts = line.rstrip().split(maxsplit=22)
            if len(parts) < 22:
                continue

            try:
                hit = {
                    "domain_name": parts[0],
                    "domain_acc": parts[1],
                    "domain_len": int(parts[2]),
                    "protein_id": parts[3],
                    "protein_acc": parts[4],
                    "protein_len": int(parts[5]),
                    "full_eval": parts[6],
                    "full_score": float(parts[7]),
                    "full_bias": parts[8],
                    "domain_number": parts[9],
                    "domain_total": parts[10],
                    "c_eval": parts[11],
                    "i_eval": parts[12],
                    "dom_score": float(parts[13]),
                    "dom_bias": parts[14],
                    "hmm_from": int(parts[15]),
                    "hmm_to": int(parts[16]),
                    "ali_from": int(parts[17]),
                    "ali_to": int(parts[18]),
                    "env_from": int(parts[19]),
                    "env_to": int(parts[20]),
                    "acc": parts[21],
                    "desc": parts[22] if len(parts) > 22 else "",
                }
            except ValueError:
                continue

            hits.append(hit)

    return hits


def safe_float(x, default=float("inf")):
    try:
        return float(x)
    except Exception:
        return default


def passes_quality_filters(hit, min_domain_score, max_i_evalue, max_c_evalue):
    dom_score = safe_float(hit.get("dom_score", 0), default=0)
    i_eval = safe_float(hit.get("i_eval", "inf"), default=float("inf"))
    c_eval = safe_float(hit.get("c_eval", "inf"), default=float("inf"))

    return (
        dom_score >= min_domain_score
        and i_eval <= max_i_evalue
        and c_eval <= max_c_evalue
    )


def interval_overlap_fraction(a_start, a_end, b_start, b_end):
    overlap = max(0, min(a_end, b_end) - max(a_start, b_start) + 1)

    if overlap <= 0:
        return 0.0

    len_a = max(1, a_end - a_start + 1)
    len_b = max(1, b_end - b_start + 1)

    return overlap / min(len_a, len_b)


def hit_rank(hit):
    dom_score = safe_float(hit.get("dom_score", 0), default=0)
    i_eval = safe_float(hit.get("i_eval", "inf"), default=float("inf"))
    c_eval = safe_float(hit.get("c_eval", "inf"), default=float("inf"))
    env_len = max(1, int(hit["env_to"]) - int(hit["env_from"]) + 1)

    return (dom_score, -i_eval, -c_eval, env_len)


def collapse_overlapping_same_pfam_hits(hits, overlap_threshold=0.50):
    grouped = defaultdict(list)

    for h in hits:
        key = (h["protein_id"], h["domain_acc"])
        grouped[key].append(h)

    kept_all = []

    for _, group_hits in grouped.items():
        group_hits = sorted(group_hits, key=hit_rank, reverse=True)
        kept = []

        for candidate in group_hits:
            cand_start = int(candidate["env_from"])
            cand_end = int(candidate["env_to"])

            overlaps_existing = False

            for existing in kept:
                ex_start = int(existing["env_from"])
                ex_end = int(existing["env_to"])

                frac = interval_overlap_fraction(cand_start, cand_end, ex_start, ex_end)

                if frac >= overlap_threshold:
                    overlaps_existing = True
                    break

            if not overlaps_existing:
                kept.append(candidate)

        kept_all.extend(kept)

    return sorted(
        kept_all,
        key=lambda x: (
            x["protein_id"],
            int(x["env_from"]),
            int(x["env_to"]),
            x["domain_name"],
        ),
    )


def filter_hits(hits, min_domain_score, max_i_evalue, max_c_evalue, same_domain_overlap):
    quality_hits = [
        h for h in hits
        if passes_quality_filters(
            h,
            min_domain_score=min_domain_score,
            max_i_evalue=max_i_evalue,
            max_c_evalue=max_c_evalue,
        )
    ]

    return collapse_overlapping_same_pfam_hits(
        quality_hits,
        overlap_threshold=same_domain_overlap,
    )


FILTERED_HIT_FIELDS = [
    "source_fasta",
    "domain_name",
    "domain_acc",
    "domain_len",
    "protein_id",
    "protein_acc",
    "protein_len",
    "full_eval",
    "full_score",
    "full_bias",
    "domain_number",
    "domain_total",
    "c_eval",
    "i_eval",
    "dom_score",
    "dom_bias",
    "hmm_from",
    "hmm_to",
    "ali_from",
    "ali_to",
    "env_from",
    "env_to",
    "acc",
    "desc",
]


def filter_tag(args):
    def clean(x):
        return str(x).replace("-", "m").replace(".", "p").replace("+", "")

    return (
        f"score{clean(args.min_domain_score)}"
        f"_ie{clean(args.max_i_evalue)}"
        f"_ce{clean(args.max_c_evalue)}"
        f"_ov{clean(args.same_domain_overlap)}"
    )


def write_filtered_hits_table(path, hits):
    with open(path, "w", newline="") as out:
        writer = csv.DictWriter(
            out,
            fieldnames=FILTERED_HIT_FIELDS,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()

        for h in hits:
            writer.writerow({field: h.get(field, "") for field in FILTERED_HIT_FIELDS})


def read_filtered_hits_table(path):
    hits = []

    int_fields = {
        "domain_len",
        "protein_len",
        "hmm_from",
        "hmm_to",
        "ali_from",
        "ali_to",
        "env_from",
        "env_to",
    }

    float_fields = {"full_score", "dom_score"}

    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            hit = dict(row)

            for field in int_fields:
                if field in hit and hit[field] != "":
                    hit[field] = int(hit[field])

            for field in float_fields:
                if field in hit and hit[field] != "":
                    hit[field] = float(hit[field])

            hits.append(hit)

    return hits


def cache_is_current(raw_domtblout, filtered_table):
    if not filtered_table.exists() or filtered_table.stat().st_size == 0:
        return False

    if not raw_domtblout.exists() or raw_domtblout.stat().st_size == 0:
        return False

    return filtered_table.stat().st_mtime >= raw_domtblout.stat().st_mtime


def is_frg_domain(hit, frg_keyword):
    key = frg_keyword.lower()

    return any(
        key in str(field).lower()
        for field in (
            hit.get("domain_name", ""),
            hit.get("domain_acc", ""),
            hit.get("desc", ""),
        )
    )


def domain_label(hit):
    name = hit["domain_name"]
    acc = hit["domain_acc"]

    if acc and acc != "-":
        return f"{name}({acc})"

    return name


def architecture_key(hits, frg_keyword):
    non_frg = [h for h in hits if not is_frg_domain(h, frg_keyword)]

    non_frg = sorted(
        non_frg,
        key=lambda x: (
            int(x["env_from"]),
            int(x["env_to"]),
            x["domain_name"],
        ),
    )

    labels = [domain_label(h) for h in non_frg]

    if not labels:
        return "FRG_only"

    return "FRG_plus_" + "__".join(labels)


def simplify_architecture_label(key):
    if key == "FRG_only":
        return "FRG only"

    return key.replace("FRG_plus_", "FRG + ").replace("__", " + ")


def shorten_label(label, max_chars=80):
    if len(label) <= max_chars:
        return label

    return label[: max_chars - 3] + "..."


def choose_representative(protein_ids, hits_by_protein, lengths):
    def score(pid):
        return (
            len(hits_by_protein.get(pid, [])),
            lengths.get(pid, 0),
            pid,
        )

    return sorted(protein_ids, key=score, reverse=True)[0]


def write_domain_table(path, all_rows):
    header = [
        "source_fasta",
        "protein_id",
        "protein_len",
        "is_frg_domain",
        "architecture",
        "is_representative",
        "domain_name",
        "domain_acc",
        "domain_desc",
        "env_from",
        "env_to",
        "ali_from",
        "ali_to",
        "hmm_from",
        "hmm_to",
        "domain_score",
        "i_eval",
        "c_eval",
        "full_eval",
    ]

    with open(path, "w") as out:
        out.write("\t".join(header) + "\n")

        for row in all_rows:
            out.write("\t".join(str(row.get(h, "")) for h in header) + "\n")


def write_representative_table(path, rep_rows):
    header = [
        "architecture",
        "architecture_label",
        "representative_protein",
        "source_fasta",
        "protein_len",
        "n_proteins_in_architecture",
    ]

    with open(path, "w") as out:
        out.write("\t".join(header) + "\n")

        for row in rep_rows:
            out.write("\t".join(str(row.get(h, "")) for h in header) + "\n")


def write_architecture_members_table(path, architecture_to_proteins):
    with open(path, "w") as out:
        out.write("architecture\tprotein_id\n")

        for arch in sorted(architecture_to_proteins.keys()):
            for pid in sorted(architecture_to_proteins[arch]):
                out.write(f"{arch}\t{pid}\n")


def write_filter_summary(path, summary_rows, args):
    header = [
        "source_fasta",
        "raw_hits",
        "filtered_hits",
        "removed_hits",
        "min_domain_score",
        "max_i_evalue",
        "max_c_evalue",
        "same_domain_overlap",
        "filter_tag",
    ]

    with open(path, "w") as out:
        out.write("\t".join(header) + "\n")

        for row in summary_rows:
            row = dict(row)
            row["min_domain_score"] = args.min_domain_score
            row["max_i_evalue"] = args.max_i_evalue
            row["max_c_evalue"] = args.max_c_evalue
            row["same_domain_overlap"] = args.same_domain_overlap
            row["filter_tag"] = filter_tag(args)

            out.write("\t".join(str(row.get(h, "")) for h in header) + "\n")


def assign_domain_colors(domain_names):
    unique = []

    for name in domain_names:
        if name not in unique:
            unique.append(name)

    pastel_palette = [
        "#f6c6c7", "#b7dff2", "#c9e8c2", "#f9df9b", "#d8c4ec",
        "#f5c2e7", "#bfe3dc", "#ffd6a5", "#c7d2fe", "#d9ead3",
        "#ead1dc", "#d0e0e3", "#fff2cc", "#d9d2e9", "#fce5cd",
        "#cfe2f3", "#e2f0cb", "#f4cccc", "#d5a6bd", "#b6d7a8",
        "#a2c4c9", "#ffe599", "#c9daf8", "#eadcf8", "#f7d7c4",
        "#d6eadf", "#f2c6de", "#d7e3fc", "#f8e1a1", "#cdeac0",
        "#e8dff5", "#f7cac9", "#bee1e6", "#f0efeb", "#cddafd",
        "#ffdac1", "#b5ead7", "#e2f0cb", "#ffb7b2", "#bde0fe",
    ]

    colors = {}

    for i, name in enumerate(unique):
        colors[name] = pastel_palette[i % len(pastel_palette)]

    return colors


def collect_domain_names(reps, hits_by_protein, frg_keyword):
    all_domain_names = []

    for pid in reps:
        for h in hits_by_protein.get(pid, []):
            if is_frg_domain(h, frg_keyword):
                all_domain_names.append("FRG")
            else:
                all_domain_names.append(h["domain_name"])

    return all_domain_names


def draw_protein_arrow(ax, x0, x1, y, body_h=0.30, head_len=None):
    length = max(1, x1 - x0)

    if head_len is None:
        head_len = max(18, min(length * 0.08, 55))

    head_len = min(head_len, length * 0.35)
    body_end = x1 - head_len

    y_top = y + body_h / 2
    y_bot = y - body_h / 2

    points = [
        (x0, y_bot),
        (body_end, y_bot),
        (x1, y),
        (body_end, y_top),
        (x0, y_top),
    ]

    patch = Polygon(
        points,
        closed=True,
        facecolor="white",
        edgecolor="black",
        linewidth=0.9,
        joinstyle="miter",
        zorder=1,
    )
    patch.set_clip_on(False)
    ax.add_patch(patch)

    return head_len


def draw_domain_box(ax, x0, x1, y, color, body_h=0.30, arrow_tip_start=None):
    if arrow_tip_start is not None:
        x1 = min(x1, arrow_tip_start)

    if x1 <= x0:
        return

    patch = Rectangle(
        (x0, y - body_h / 2),
        x1 - x0,
        body_h,
        facecolor=color,
        edgecolor="black",
        linewidth=0.45,
        zorder=3,
    )
    patch.set_clip_on(False)
    ax.add_patch(patch)


def draw_one_page(
    rep_rows,
    hits_by_protein,
    lengths,
    frg_keyword,
    page_title,
    label_chars=80,
):
    reps = [r["representative_protein"] for r in rep_rows]

    if not reps:
        return None

    max_len = max(lengths.get(pid, 1) for pid in reps)
    n = len(reps)

    fig_h = max(8, 0.42 * n + 2.8)
    fig_w = 24

    fig, (ax_label, ax) = plt.subplots(
        ncols=2,
        figsize=(fig_w, fig_h),
        gridspec_kw={"width_ratios": [0.36, 0.64], "wspace": 0.04},
        sharey=True,
        constrained_layout=True,
    )

    body_h = 0.30

    all_domain_names = collect_domain_names(reps, hits_by_protein, frg_keyword)
    colors = assign_domain_colors(all_domain_names)
    colors["FRG"] = "#f9c56a"

    y_positions = list(range(n))[::-1]

    for i, pid in enumerate(reps):
        y = y_positions[i]
        prot_len = lengths.get(pid, 1)

        arch_label = simplify_architecture_label(rep_rows[i]["architecture"])
        arch_label = shorten_label(arch_label, max_chars=label_chars)

        ax_label.text(
            0.98,
            y,
            arch_label,
            ha="right",
            va="center",
            fontsize=7,
            clip_on=True,
        )

        head_len = draw_protein_arrow(
            ax=ax,
            x0=0,
            x1=prot_len,
            y=y,
            body_h=body_h,
            head_len=max(18, min(prot_len * 0.08, 55)),
        )

        arrow_tip_start = prot_len - head_len

        for h in sorted(
            hits_by_protein.get(pid, []),
            key=lambda x: (
                int(x["env_from"]),
                int(x["env_to"]),
                x["domain_name"],
            ),
        ):
            x0 = int(h["env_from"])
            x1 = int(h["env_to"])

            if is_frg_domain(h, frg_keyword):
                name = "FRG"
            else:
                name = h["domain_name"]

            draw_domain_box(
                ax=ax,
                x0=x0,
                x1=x1,
                y=y,
                color=colors.get(name, "#dddddd"),
                body_h=body_h,
                arrow_tip_start=arrow_tip_start,
            )

        ax.text(
            prot_len + max_len * 0.025,
            y,
            pid,
            ha="left",
            va="center",
            fontsize=5,
            style="italic",
        )

    ax_label.set_xlim(0, 1)
    ax_label.set_ylim(-1, n)
    ax_label.set_xticks([])
    ax_label.set_yticks([])
    ax_label.set_frame_on(False)

    ax.set_ylim(-1, n)
    ax.set_xlim(-max_len * 0.025, max_len * 1.34)
    ax.set_yticks([])
    ax.set_xlabel("Protein position / aa")
    ax.set_title(page_title)

    legend_items = OrderedDict()

    for name in all_domain_names:
        legend_items[name] = colors[name]

    handles = [
        Rectangle((0, 0), 1, 1, facecolor=c, edgecolor="black", linewidth=0.5)
        for c in legend_items.values()
    ]

    labels = list(legend_items.keys())

    if handles:
        ax.legend(
            handles,
            labels,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.08),
            ncol=5,
            fontsize=6,
            frameon=False,
        )

    ax.spines[["top", "right", "left"]].set_visible(False)

    return fig


def draw_representatives_page(
    rep_rows,
    hits_by_protein,
    lengths,
    frg_keyword,
    out_png,
    out_pdf,
    page_title,
    label_chars=80,
):
    fig = draw_one_page(
        rep_rows=rep_rows,
        hits_by_protein=hits_by_protein,
        lengths=lengths,
        frg_keyword=frg_keyword,
        page_title=page_title,
        label_chars=label_chars,
    )

    if fig is None:
        return

    fig.savefig(out_png, dpi=200)
    fig.savefig(out_pdf)
    plt.close(fig)


def draw_batch_to_pdf_page(
    pdf,
    batch,
    hits_by_protein,
    lengths,
    frg_keyword,
    page_title,
    label_chars=80,
):
    fig = draw_one_page(
        rep_rows=batch,
        hits_by_protein=hits_by_protein,
        lengths=lengths,
        frg_keyword=frg_keyword,
        page_title=page_title,
        label_chars=label_chars,
    )

    if fig is None:
        return

    pdf.savefig(fig)
    plt.close(fig)


def draw_representatives_in_batches(
    rep_rows,
    hits_by_protein,
    lengths,
    frg_keyword,
    outdir,
    batch_size=100,
    label_chars=80,
):
    plot_dir = outdir / "representative_architecture_plots"
    plot_dir.mkdir(parents=True, exist_ok=True)

    total = len(rep_rows)

    if total == 0:
        print("[WARN] No representative architectures to draw.")
        return

    n_pages = math.ceil(total / batch_size)
    pdf_all = plot_dir / "representative_architectures_ALL_pages.pdf"

    with PdfPages(pdf_all) as pdf:
        for page_idx in range(n_pages):
            start = page_idx * batch_size
            end = min(start + batch_size, total)
            batch = rep_rows[start:end]
            page_num = page_idx + 1

            out_png = plot_dir / f"representative_architectures_page_{page_num:03d}.png"
            out_pdf = plot_dir / f"representative_architectures_page_{page_num:03d}.pdf"

            print(
                f"[INFO] Drawing representative architecture page {page_num}/{n_pages}: "
                f"rows {start + 1}-{end}"
            )

            draw_representatives_page(
                rep_rows=batch,
                hits_by_protein=hits_by_protein,
                lengths=lengths,
                frg_keyword=frg_keyword,
                out_png=out_png,
                out_pdf=out_pdf,
                page_title=f"Representative FRG protein architectures — page {page_num}/{n_pages}",
                label_chars=label_chars,
            )

            draw_batch_to_pdf_page(
                pdf=pdf,
                batch=batch,
                hits_by_protein=hits_by_protein,
                lengths=lengths,
                frg_keyword=frg_keyword,
                page_title=f"Representative FRG protein architectures — page {page_num}/{n_pages}",
                label_chars=label_chars,
            )

    print(f"[INFO] Combined multipage PDF: {pdf_all}")


def main():
    args = parse_args()

    faa_dir = Path(args.faa_dir)
    pfam_db = Path(args.pfam_db)
    outdir = Path(args.outdir)
    domtblout_dir = outdir / "hmmscan_domtblout"
    filtered_dir = outdir / "filtered_pfam_hits"

    outdir.mkdir(parents=True, exist_ok=True)
    domtblout_dir.mkdir(parents=True, exist_ok=True)
    filtered_dir.mkdir(parents=True, exist_ok=True)

    if not faa_dir.is_dir():
        raise SystemExit(f"--faa-dir must be a directory, but got: {faa_dir}")

    fasta_files = sorted(
        list(faa_dir.glob("*.faa"))
        + list(faa_dir.glob("*.fa"))
        + list(faa_dir.glob("*.fasta"))
    )

    if not fasta_files:
        raise SystemExit(f"No FASTA files found in {faa_dir}")

    all_hits = []
    lengths = {}
    protein_to_source = {}
    filter_summary_rows = []

    tag = filter_tag(args)

    for faa in fasta_files:
        print(f"[INFO] Processing {faa.name}")

        fasta_lengths = read_fasta_lengths(faa)
        lengths.update(fasta_lengths)

        for pid in fasta_lengths:
            protein_to_source[pid] = faa.name

        domtblout = domtblout_dir / f"{faa.stem}.pfam.domtblout"
        filtered_hits_table = filtered_dir / f"{faa.stem}.{tag}.filtered_pfam_hits.tsv"

        hmmscan_ran = False

        if args.force or not domtblout.exists() or domtblout.stat().st_size == 0:
            print(f"[INFO] Running hmmscan for {faa.name}")
            run_hmmscan(faa, pfam_db, domtblout, args.threads)
            hmmscan_ran = True
        else:
            print(f"[INFO] Pfam already run for {faa.name}; using existing {domtblout.name}")

        if args.force or args.force_filter or hmmscan_ran or not cache_is_current(domtblout, filtered_hits_table):
            print(f"[INFO] Filtering Pfam hits for {faa.name} using {tag}")

            raw_hits = parse_domtblout(domtblout)

            for h in raw_hits:
                h["source_fasta"] = faa.name

            filtered_hits = filter_hits(
                raw_hits,
                min_domain_score=args.min_domain_score,
                max_i_evalue=args.max_i_evalue,
                max_c_evalue=args.max_c_evalue,
                same_domain_overlap=args.same_domain_overlap,
            )

            write_filtered_hits_table(filtered_hits_table, filtered_hits)

            print(
                f"[INFO] {faa.name}: raw Pfam hits={len(raw_hits)}, "
                f"filtered/collapsed hits={len(filtered_hits)}"
            )

            filter_summary_rows.append(
                {
                    "source_fasta": faa.name,
                    "raw_hits": len(raw_hits),
                    "filtered_hits": len(filtered_hits),
                    "removed_hits": len(raw_hits) - len(filtered_hits),
                }
            )

        else:
            print(f"[INFO] Filtered Pfam table already exists and is current for {faa.name}; using {filtered_hits_table.name}")
            filtered_hits = read_filtered_hits_table(filtered_hits_table)

            filter_summary_rows.append(
                {
                    "source_fasta": faa.name,
                    "raw_hits": "cached",
                    "filtered_hits": len(filtered_hits),
                    "removed_hits": "cached",
                }
            )

        all_hits.extend(filtered_hits)

    write_filter_summary(outdir / "pfam_filter_summary.tsv", filter_summary_rows, args)

    hits_by_protein = defaultdict(list)

    for h in all_hits:
        hits_by_protein[h["protein_id"]].append(h)

    if args.all_proteins_are_frg:
        frg_proteins = sorted(lengths.keys())
    else:
        frg_proteins = sorted(
            pid
            for pid, hits in hits_by_protein.items()
            if any(is_frg_domain(h, args.frg_keyword) for h in hits)
        )

    if not frg_proteins:
        raise SystemExit(
            f"No proteins with a high-quality FRG hit matching '{args.frg_keyword}' were found after filtering. "
            "If your FASTA already contains only FRG proteins, rerun with --all-proteins-are-frg."
        )

    architecture_to_proteins = defaultdict(list)
    protein_to_architecture = {}

    for pid in frg_proteins:
        key = architecture_key(
            hits_by_protein.get(pid, []),
            args.frg_keyword,
        )
        architecture_to_proteins[key].append(pid)
        protein_to_architecture[pid] = key

    representative_by_architecture = {}

    for arch, pids in architecture_to_proteins.items():
        representative_by_architecture[arch] = choose_representative(
            pids,
            hits_by_protein,
            lengths,
        )

    rep_rows = []

    for arch in sorted(architecture_to_proteins.keys()):
        pids = sorted(architecture_to_proteins[arch])
        rep = representative_by_architecture[arch]

        rep_rows.append(
            {
                "architecture": arch,
                "architecture_label": simplify_architecture_label(arch),
                "representative_protein": rep,
                "source_fasta": protein_to_source.get(rep, ""),
                "protein_len": lengths.get(rep, ""),
                "n_proteins_in_architecture": len(pids),
            }
        )

    representative_pids = set(representative_by_architecture.values())
    all_rows = []

    for pid in sorted(frg_proteins):
        arch = protein_to_architecture[pid]
        is_rep = "yes" if pid in representative_pids else "no"

        for h in sorted(
            hits_by_protein.get(pid, []),
            key=lambda x: (
                int(x["env_from"]),
                int(x["env_to"]),
                x["domain_name"],
            ),
        ):
            all_rows.append(
                {
                    "source_fasta": h.get("source_fasta", protein_to_source.get(pid, "")),
                    "protein_id": pid,
                    "protein_len": lengths.get(pid, h.get("protein_len", "")),
                    "is_frg_domain": "yes" if is_frg_domain(h, args.frg_keyword) else "no",
                    "architecture": arch,
                    "is_representative": is_rep,
                    "domain_name": h["domain_name"],
                    "domain_acc": h["domain_acc"],
                    "domain_desc": h["desc"],
                    "env_from": h["env_from"],
                    "env_to": h["env_to"],
                    "ali_from": h["ali_from"],
                    "ali_to": h["ali_to"],
                    "hmm_from": h["hmm_from"],
                    "hmm_to": h["hmm_to"],
                    "domain_score": h["dom_score"],
                    "i_eval": h["i_eval"],
                    "c_eval": h["c_eval"],
                    "full_eval": h["full_eval"],
                }
            )

    write_domain_table(outdir / "all_frg_pfam_domains.tsv", all_rows)
    write_representative_table(outdir / "representative_architectures.tsv", rep_rows)
    write_architecture_members_table(outdir / "architecture_members.tsv", architecture_to_proteins)

    draw_representatives_in_batches(
        rep_rows=rep_rows,
        hits_by_protein=hits_by_protein,
        lengths=lengths,
        frg_keyword=args.frg_keyword,
        outdir=outdir,
        batch_size=args.batch_size,
        label_chars=args.label_chars,
    )

    print("\n[DONE]")
    print(f"FRG-containing proteins: {len(frg_proteins)}")
    print(f"Unique architectures: {len(rep_rows)}")
    print(f"Filtered Pfam hit cache: {filtered_dir}")
    print(f"Filter summary: {outdir / 'pfam_filter_summary.tsv'}")
    print(f"Domain table: {outdir / 'all_frg_pfam_domains.tsv'}")
    print(f"Representative table: {outdir / 'representative_architectures.tsv'}")
    print(f"Architecture members table: {outdir / 'architecture_members.tsv'}")
    print(f"Plots: {outdir / 'representative_architecture_plots'}")


if __name__ == "__main__":
    main()
