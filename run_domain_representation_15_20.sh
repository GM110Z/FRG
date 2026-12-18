#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
  echo "Usage: $0 FRGITECT_PY ORIGINAL_FASTA PFAM_HMM RAW_DOMTBLOUT OUTPUT_DIR" >&2
  exit 2
fi

frgitect_py=$1
original_fasta=$2
pfam_hmm=$3
raw_domtblout=$4
output_dir=$5
python_bin=${PYTHON_BIN:-python3}

input_dir="${output_dir}/plot_input"
fasta_name=$(basename "${original_fasta}")
fasta_stem=${fasta_name%.*}

mkdir -p "${input_dir}"
ln -sfn "${original_fasta}" "${input_dir}/${fasta_name}"

for score in 15 20; do
  score_dir="${output_dir}/score_${score}"
  mkdir -p "${score_dir}/hmmscan_domtblout"
  ln -sfn "${raw_domtblout}" "${score_dir}/hmmscan_domtblout/${fasta_stem}.pfam.domtblout"

  "${python_bin}" "${frgitect_py}" \
    --faa-dir "${input_dir}" \
    --pfam-db "${pfam_hmm}" \
    --outdir "${score_dir}" \
    --frg-keyword FRG \
    --all-proteins-are-frg \
    --force-filter \
    --min-domain-score "${score}" \
    --max-i-evalue 1e300 \
    --max-c-evalue 1e300 \
    --same-domain-overlap 0.5 \
    --batch-size 100
done
