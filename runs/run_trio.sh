#!/bin/zsh
cd "$(dirname "$0")/.."
FX=benchmarks/fixtures
for S in HG002 HG003 HG004; do
  mkdir -p runs/$S
  python cli.py $FX/${S}_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
    --callable-regions $FX/${S}_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
    --callable-regions-assembly grch38 \
    --callable-regions-source "NIST GIAB v4.2.1 benchmark_noinconsistent BED" \
    --assume-build grch38 \
    --bloodwork runs/synthetic-clinical-profile.json \
    --age 45 --no-ai --pdf \
    --output runs/$S/report.html > runs/$S/run.log 2>&1
  echo "$S exit=$?"
done
echo TRIO_DONE
