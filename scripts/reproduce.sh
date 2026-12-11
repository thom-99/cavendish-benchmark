#!/usr/bin/env bash
set -euo pipefail

project_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
reference=data/input/cavendish_baxijiao_BXJ1.fa
config="$project_root/config.yaml"
model="${CONDA_PREFIX:?Run this script with pixi run --locked reproduce}/data/QSHMM-ONT.model"
plots="$project_root/scripts/plots"

for input in "$project_root/$reference" "$config" "$model" \
  "$plots/dotplots.R" "$plots/recall_by_dosage.R" "$plots/breakpoint_accuracy.R"; do
  if [[ ! -s "$input" ]]; then
    printf 'Missing or empty input: %s\n' "$input" >&2
    exit 1
  fi
done

# Give each attempt its own workspace so the evaluator can use its usual paths.
mkdir -p "$project_root/results/reproductions"
run_dir=$(mktemp -d "$project_root/results/reproductions/run.XXXXXX")
printf 'Run directory: %s\n' "$run_dir"
cd "$run_dir"
sim=data/simulated
calls=data/variant_calls
mkdir -p data/input "$sim" "$calls/cutesv_work" "$calls/dysgu_work"
ln -s "$project_root/$reference" "$reference"
samtools faidx "$reference"

inSVert simulate "$config" "$reference" --seed 42 --output "$sim/requested.vcf"
inSVert insert "$reference" "$sim/requested.vcf" --ploidy 3 \
  --truth-vcf "$sim/truth.vcf" --output "$sim/simulated.fa"

# PBSIM3 emits one compressed FASTQ per simulated sequence.
pbsim_dir=$(mktemp -d "$sim/pbsim3.XXXXXX")
pbsim --strategy wgs --method qshmm --qshmm "$model" \
  --genome "$sim/simulated.fa" --depth 10 --length-mean 15000 --length-sd 13000 \
  --accuracy-mean 0.87 --difference-ratio 39:24:36 --seed 42 \
  --prefix "$pbsim_dir/sd" 2> "$sim/pbsim.log"
gzip -t "$pbsim_dir"/sd_*.fq.gz
cat "$pbsim_dir"/sd_*.fq.gz > "$sim/simulated_reads.fastq.gz"
rm -r -- "$pbsim_dir"

minimap2 -a -x map-ont -t 10 "$reference" "$sim/simulated_reads.fastq.gz" \
  | samtools sort -@ 8 -m 2G -o "$sim/simulated.bam" -
samtools index -@ 8 "$sim/simulated.bam"

sniffles --input "$sim/simulated.bam" --reference "$reference" --threads 10 \
  --vcf "$calls/sniffles.vcf"
cuteSV "$sim/simulated.bam" "$reference" "$calls/cutesv.vcf" "$calls/cutesv_work" \
  --threads 10 --max_cluster_bias_INS 100 --diff_ratio_merging_INS 0.3 \
  --max_cluster_bias_DEL 100 --diff_ratio_merging_DEL 0.3
rm -r -- "$calls/cutesv_work"
dysgu call --mode nanopore-r9 --diploid False --procs 10 --overwrite --clean \
  --svs-out "$calls/dysgu.vcf" "$reference" "$calls/dysgu_work" "$sim/simulated.bam"

for caller in sniffles cutesv dysgu; do
  bcftools sort -Oz -o "$calls/$caller.vcf.gz" "$calls/$caller.vcf"
  bcftools index --tbi "$calls/$caller.vcf.gz"
done
python "$project_root/scripts/evaluate_calls.py"

# Supply an off-screen device for the scripts that display plots, then save
# their ggplot objects under the same filenames used in the README.
mkdir -p results/report/plots
Rscript - "$plots" <<'RS'
scripts <- commandArgs(trailingOnly = TRUE)[1]
pdf(NULL)
source(file.path(scripts, "dotplots.R"))
ggsave("results/report/plots/metrics-primary.png", dot_plot, width = 8, height = 4, dpi = 600, bg = "white")
ggsave("results/report/plots/metrics-dup-to-ins.png", dot_plot_duptoins, width = 8, height = 4, dpi = 600, bg = "white")
source(file.path(scripts, "recall_by_dosage.R"))
ggsave("results/report/plots/recall-by-dosage-dup-to-ins.png", dot_plot_duptoins, width = 10, height = 4, dpi = 600, bg = "white")
source(file.path(scripts, "breakpoint_accuracy.R"))
dev.off()
RS
printf 'Benchmark complete. Metrics and plots: %s/results/report/\n' "$run_dir"
