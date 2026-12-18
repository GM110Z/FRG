#!/usr/bin/env python3

import argparse
import csv
import hashlib
import math
import os
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from threading import Lock

import requests


NCBI_EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

DEFAULT_API_KEY = os.getenv("NCBI_API_KEY")
DEFAULT_DELAY = 5.0
DEFAULT_DATABASE = "refseq_protein"
DEFAULT_JOBS = 2
DEFAULT_JOB_DELAY = 10.0

PRINT_LOCK = Lock()


def log(msg):
    with PRINT_LOCK:
        print(msg, flush=True)


def parse_args():
    p = argparse.ArgumentParser(
        description=(
            "Run cblaster on multi-gene FRG operons from FRGighbour frg_operon_summary.tsv. "
            "Defaults to cblaster -db refseq_protein, 5 s fetch delay, and 2 parallel jobs."
        )
    )

    p.add_argument("--operon-summary", required=True, help="FRGighbour frg_operon_summary.tsv")
    p.add_argument("--outdir", default="FRGblaster_out", help="Output directory. Default: FRGblaster_out")

    p.add_argument("--api-key", default=DEFAULT_API_KEY, help="Optional NCBI API key. Defaults to the NCBI_API_KEY environment variable.")
    p.add_argument("--email", default=None, help="Optional email for NCBI E-utilities")
    p.add_argument("--delay", type=float, default=DEFAULT_DELAY, help="Delay between NCBI fetch requests. Default: 5 s")
    p.add_argument("--batch-size", type=int, default=10, help="Protein IDs per NCBI fetch request. Default: 10")

    p.add_argument("--database", default=DEFAULT_DATABASE, help="cblaster -db database. Default: refseq_protein")
    p.add_argument("--gap", type=int, default=40, help="cblaster -g gene gap threshold. Default: 40")
    p.add_argument("--min-identity", type=float, default=20, help="cblaster -mi. Default: 20")
    p.add_argument("--min-coverage", type=float, default=20, help="cblaster -mc. Default: 20")

    p.add_argument("--min-hits", default="auto", help="cblaster -mh. Integer or auto. Default: auto")
    p.add_argument("--min-hit-fraction", type=float, default=0.8, help="Auto -mh fraction. Default: 0.8")
    p.add_argument("--min-hits-floor", type=int, default=2, help="Auto -mh minimum. Default: 2")
    p.add_argument("--require-all", action="store_true", help="Set -mh to all query proteins")

    p.add_argument("--jobs", type=int, default=DEFAULT_JOBS, help="Parallel cblaster jobs. Default: 2")
    p.add_argument("--job-delay", type=float, default=DEFAULT_JOB_DELAY, help="Delay between submitting jobs. Default: 10 s")

    p.add_argument("--force", action="store_true", help="Rerun even if complete outputs already exist")
    p.add_argument("--audit-only", action="store_true", help="Only audit outputs; do not run cblaster")

    return p.parse_args()


def short_slug(text, max_len=45):
    text = str(text)
    text = text.replace("FRG_plus_", "FRGplus_")
    text = text.replace("FRG_only", "FRGonly")
    text = text.replace("(", "_").replace(")", "")
    text = re.sub(r"[^A-Za-z0-9_.+-]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_")

    if len(text) > max_len:
        text = text[:max_len].rstrip("_")

    return text or "operon"


def stable_run_name(index, architecture):
    digest = hashlib.sha1(architecture.encode()).hexdigest()[:10]
    slug = short_slug(architecture, max_len=45)
    return f"operon_{index:03d}_{slug}_{digest}"


def file_ok(path):
    path = Path(path)
    return path.exists() and path.stat().st_size > 0


def read_operon_summary(path):
    rows = []

    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        required = {"architecture", "operon_n_genes", "operon_protein_ids"}
        missing = required - set(reader.fieldnames or [])

        if missing:
            raise SystemExit(f"Missing required columns in {path}: {missing}")

        for idx, row in enumerate(reader, start=1):
            try:
                n_genes = int(row.get("operon_n_genes", "0"))
            except ValueError:
                n_genes = 0

            if n_genes <= 1:
                continue

            protein_ids = [
                x.strip()
                for x in row.get("operon_protein_ids", "").split(",")
                if x.strip()
            ]

            if len(protein_ids) <= 1:
                continue

            row["protein_ids_list"] = protein_ids
            row["n_query_proteins"] = len(protein_ids)
            row["_original_index"] = idx
            row["run_name"] = stable_run_name(idx, row["architecture"])

            rows.append(row)

    return rows


def calculate_min_hits(n_query_proteins, args):
    n_query_proteins = int(n_query_proteins)

    if args.require_all:
        return n_query_proteins

    if str(args.min_hits).lower() != "auto":
        manual = int(args.min_hits)
        return max(1, min(manual, n_query_proteins))

    auto_mh = math.ceil(n_query_proteins * args.min_hit_fraction)
    auto_mh = max(args.min_hits_floor, auto_mh)
    auto_mh = min(auto_mh, n_query_proteins)

    return auto_mh


def expected_paths(row, outdir):
    outdir = Path(outdir)
    run_name = row["run_name"]

    run_dir = outdir / "cblaster_runs" / run_name
    fasta_file = outdir / "query_fastas" / f"{run_name}.faa"
    json_file = run_dir / f"{run_name}_cblaster_results.json"
    binary_file = run_dir / f"{run_name}_cblaster_results.binary"
    log_file = run_dir / f"{run_name}_cblaster.log"
    params_file = run_dir / f"{run_name}_cblaster_parameters.tsv"

    return run_dir, fasta_file, json_file, binary_file, log_file, params_file


def classify_existing_outputs(row, outdir, args):
    run_dir, fasta_file, json_file, binary_file, log_file, params_file = expected_paths(row, outdir)

    json_ok = file_ok(json_file)
    binary_ok = file_ok(binary_file)
    log_ok = file_ok(log_file)
    folder_exists = run_dir.exists()

    if json_ok and binary_ok:
        status = "complete"
        reason = ""
    elif log_ok and not json_ok and not binary_ok:
        status = "failed"
        reason = "log_only_no_json_no_binary"
    elif json_ok and not binary_ok:
        status = "failed"
        reason = "json_exists_but_binary_missing"
    elif binary_ok and not json_ok:
        status = "failed"
        reason = "binary_exists_but_json_missing"
    elif folder_exists:
        status = "failed"
        reason = "folder_exists_but_results_missing"
    else:
        status = "not_started"
        reason = "no_run_folder"

    out = dict(row)
    out["status"] = status
    out["reason"] = reason
    out["output_dir"] = str(run_dir)
    out["query_fasta"] = str(fasta_file)
    out["json_file"] = str(json_file)
    out["binary_file"] = str(binary_file)
    out["log_file"] = str(log_file)
    out["parameters_file"] = str(params_file)
    out["min_hits_used"] = calculate_min_hits(row["n_query_proteins"], args)

    return out


def request_with_retries(params, tries=4, sleep=2):
    last_err = None

    for attempt in range(1, tries + 1):
        try:
            r = requests.get(NCBI_EFETCH, params=params, timeout=60)

            if r.status_code == 429:
                wait = sleep * attempt * 3
                log(f"[WARN] NCBI rate limited; sleeping {wait}s")
                time.sleep(wait)
                continue

            r.raise_for_status()
            return r.text

        except requests.RequestException as exc:
            last_err = type(exc).__name__
            if exc.response is not None:
                last_err += f" (HTTP {exc.response.status_code})"
            wait = sleep * attempt
            log(f"[WARN] NCBI request failed {attempt}/{tries}: {last_err}; sleeping {wait}s")
            time.sleep(wait)

    raise RuntimeError(f"NCBI request failed after {tries} attempts: {last_err}")


def fetch_sequences(protein_ids, output_fasta, args):
    output_fasta = Path(output_fasta)
    output_fasta.parent.mkdir(parents=True, exist_ok=True)

    if file_ok(output_fasta) and not args.force:
        log(f"[INFO] FASTA exists; using cached file: {output_fasta}")
        return

    with open(output_fasta, "w") as out:
        for i in range(0, len(protein_ids), args.batch_size):
            batch = protein_ids[i:i + args.batch_size]

            params = {
                "db": "protein",
                "rettype": "fasta",
                "retmode": "text",
                "id": ",".join(batch),
            }

            if args.api_key:
                params["api_key"] = args.api_key

            if args.email:
                params["email"] = args.email

            log(f"[INFO] Fetching FASTA batch {i // args.batch_size + 1}: {','.join(batch)}")

            text = request_with_retries(params)

            if not text.strip().startswith(">"):
                raise RuntimeError("NCBI did not return FASTA for the requested protein accessions.")

            out.write(text)

            if not text.endswith("\n"):
                out.write("\n")

            time.sleep(args.delay)


def classify_cblaster_failure(log_file, exc):
    log_file = Path(log_file)

    if log_file.exists():
        text = log_file.read_text(errors="replace")

        if "Entry.__new__() missing 1 required positional argument: 'assembly'" in text:
            return "remote_ipg_parse_failed_missing_assembly"

        if "No hits" in text or "no hits" in text:
            return "no_hits_or_no_context"

        if "Traceback" in text:
            return "cblaster_traceback"

        if "Error" in text or "ERROR" in text:
            return "cblaster_error_in_log"

    return f"cblaster_failed:{exc}"


def run_cblaster(row, outdir, args):
    run_dir, fasta_file, json_file, binary_file, log_file, params_file = expected_paths(row, outdir)
    run_dir.mkdir(parents=True, exist_ok=True)

    n_query_proteins = int(row["n_query_proteins"])
    min_hits = calculate_min_hits(n_query_proteins, args)

    cmd = [
        "cblaster",
        "search",
        "-qf", str(fasta_file),
        "-o", str(json_file),
        "-b", str(binary_file),
        "-db", str(args.database),
        "-mi", str(args.min_identity),
        "-mc", str(args.min_coverage),
        "-mh", str(min_hits),
        "-g", str(args.gap),
    ]

    with open(params_file, "w") as out:
        out.write("parameter\tvalue\n")
        out.write(f"database\t{args.database}\n")
        out.write(f"n_query_proteins\t{n_query_proteins}\n")
        out.write(f"min_hits_used\t{min_hits}\n")
        out.write(f"min_hits_mode\t{args.min_hits}\n")
        out.write(f"min_hit_fraction\t{args.min_hit_fraction}\n")
        out.write(f"min_hits_floor\t{args.min_hits_floor}\n")
        out.write(f"require_all\t{args.require_all}\n")
        out.write(f"gap\t{args.gap}\n")
        out.write(f"min_identity\t{args.min_identity}\n")
        out.write(f"min_coverage\t{args.min_coverage}\n")
        out.write(f"jobs\t{args.jobs}\n")
        out.write(f"job_delay\t{args.job_delay}\n")
        out.write(f"command\t{' '.join(cmd)}\n")

    log(f"[INFO] database={args.database}")
    log(f"[INFO] n_query_proteins={n_query_proteins}; using cblaster -mh {min_hits}")
    log("[RUN] " + " ".join(cmd))

    with open(log_file, "w") as log_handle:
        subprocess.run(cmd, stdout=log_handle, stderr=log_handle, check=True)

    return min_hits


def write_table(path, rows):
    header = [
        "run_name",
        "architecture",
        "architecture_label",
        "representative_protein",
        "selected_protein",
        "nucleotide_accession",
        "operon_n_genes",
        "n_query_proteins",
        "min_hits_used",
        "status",
        "reason",
        "target_position_in_operon",
        "operon_protein_ids",
        "operon_products",
        "output_dir",
        "query_fasta",
        "json_file",
        "binary_file",
        "log_file",
        "parameters_file",
    ]

    with open(path, "w") as out:
        out.write("\t".join(header) + "\n")

        for row in rows:
            out.write("\t".join(str(row.get(h, "")) for h in header) + "\n")


def rebuild_audit(all_rows, outdir, args):
    audited = [classify_existing_outputs(row, outdir, args) for row in all_rows]
    incomplete = [row for row in audited if row["status"] != "complete"]
    complete = [row for row in audited if row["status"] == "complete"]

    write_table(outdir / "cblaster_audit_all_operons.tsv", audited)
    write_table(outdir / "failed_cblaster_runs.tsv", incomplete)

    return audited, complete, incomplete


def process_one_operon(row, row_index, total_rows, outdir, args):
    run_name = row["run_name"]
    arch = row["architecture"]
    protein_ids = [
        x.strip()
        for x in row.get("operon_protein_ids", "").split(",")
        if x.strip()
    ]

    log("")
    log(f"[INFO] Operon {row_index}/{total_rows}")
    log(f"[INFO] Architecture: {arch}")
    log(f"[INFO] Run name: {run_name}")
    log(f"[INFO] Protein IDs: {','.join(protein_ids)}")
    log(f"[INFO] Current status: {row.get('status', '')}")
    log(f"[INFO] Current reason: {row.get('reason', '')}")

    run_dir, fasta_file, json_file, binary_file, log_file, params_file = expected_paths(row, outdir)

    try:
        fetch_sequences(protein_ids, fasta_file, args)
        min_hits = run_cblaster(row, outdir, args)

    except subprocess.CalledProcessError as e:
        reason = classify_cblaster_failure(log_file, e)
        log(f"[WARN] cblaster failed for {run_name}: {reason}")

        failed = classify_existing_outputs(row, outdir, args)
        failed["status"] = "failed"
        failed["reason"] = reason
        failed["min_hits_used"] = calculate_min_hits(row["n_query_proteins"], args)
        return "failed", failed

    except Exception as e:
        log(f"[WARN] failed for {run_name}: {e}")

        failed = classify_existing_outputs(row, outdir, args)
        failed["status"] = "failed"
        failed["reason"] = f"error:{e}"
        failed["min_hits_used"] = calculate_min_hits(row["n_query_proteins"], args)
        return "failed", failed

    checked = classify_existing_outputs(row, outdir, args)
    checked["min_hits_used"] = min_hits

    if checked["status"] == "complete":
        return "processed", checked

    checked["status"] = "failed"
    if not checked["reason"]:
        checked["reason"] = "cblaster_finished_but_expected_outputs_missing"

    return "failed", checked


def main():
    args = parse_args()

    if args.jobs < 1:
        raise SystemExit("--jobs must be >= 1")

    outdir = Path(args.outdir)
    fasta_dir = outdir / "query_fastas"
    cblaster_dir = outdir / "cblaster_runs"

    outdir.mkdir(parents=True, exist_ok=True)
    fasta_dir.mkdir(parents=True, exist_ok=True)
    cblaster_dir.mkdir(parents=True, exist_ok=True)

    all_rows = read_operon_summary(args.operon_summary)

    log(f"[INFO] Multi-gene operons in summary: {len(all_rows)}")
    log(f"[INFO] cblaster database: {args.database}")
    log(f"[INFO] NCBI API key: {'yes' if args.api_key else 'no'}")
    log(f"[INFO] NCBI request delay: {args.delay}s")
    log(f"[INFO] Parallel jobs: {args.jobs}")
    log(f"[INFO] Job submit delay: {args.job_delay}s")

    audited, complete, incomplete = rebuild_audit(all_rows, outdir, args)

    log(f"[INFO] Complete existing runs: {len(complete)}")
    log(f"[INFO] Failed/incomplete/not-started runs: {len(incomplete)}")
    log(f"[INFO] Audit table: {outdir / 'cblaster_audit_all_operons.tsv'}")
    log(f"[INFO] Failed table: {outdir / 'failed_cblaster_runs.tsv'}")

    if args.audit_only:
        log("[DONE] Audit only; no cblaster runs started.")
        return

    rows_to_process = incomplete

    log("[INFO] Processing failed/incomplete/not-started operons only")

    processed_this_run = []
    failed_this_run = []

    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        future_to_info = {}

        for i, row in enumerate(rows_to_process, start=1):
            future = executor.submit(
                process_one_operon,
                row,
                i,
                len(rows_to_process),
                outdir,
                args,
            )
            future_to_info[future] = row

            if i < len(rows_to_process) and args.job_delay > 0:
                time.sleep(args.job_delay)

        for future in as_completed(future_to_info):
            status, result_row = future.result()

            if status == "processed":
                processed_this_run.append(result_row)
            else:
                failed_this_run.append(result_row)

    final_audit, final_complete, final_incomplete = rebuild_audit(all_rows, outdir, args)

    write_table(outdir / "processed_this_run.tsv", processed_this_run)
    write_table(outdir / "failed_this_run.tsv", failed_this_run)

    log("")
    log("[DONE]")
    log(f"Multi-gene operons total: {len(all_rows)}")
    log(f"Selected this run: {len(rows_to_process)}")
    log(f"Completed/skipped this run: {len(processed_this_run)}")
    log(f"Failed this run: {len(failed_this_run)}")
    log(f"Complete after final audit: {len(final_complete)}")
    log(f"Still failed/incomplete/not-started after final audit: {len(final_incomplete)}")
    log(f"Final failed table: {outdir / 'failed_cblaster_runs.tsv'}")
    log(f"Full audit table: {outdir / 'cblaster_audit_all_operons.tsv'}")
    log(f"Processed this run: {outdir / 'processed_this_run.tsv'}")
    log(f"Failed this run: {outdir / 'failed_this_run.tsv'}")


if __name__ == "__main__":
    main()
