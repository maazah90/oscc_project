#!/usr/bin/env bash
set -euo pipefail

# --- Paths ---
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"

PLAIN_VCF_DIR="$PROJECT_DIR/results/plain_vcfs"
OUTDIR="$PROJECT_DIR/SigProfiler_results_GRCh38_WES_Pakistani_updated_final"

# --- Ensure output directory exists ---
mkdir -p "$OUTDIR"

echo "=== SigProfiler GRCh38 Pakistani OSCC workflow ==="
echo "Input VCFs: $PLAIN_VCF_DIR"
echo "Output directory: $OUTDIR"

# --- Install GRCh38 reference resources ---
#echo "=== Checking/installing GRCh38 reference resources ==="

#python3 -c '
#from SigProfilerMatrixGenerator import install as genInstall
#genInstall.install("GRCh38")
#'

# --- Pass paths to Python ---
export PLAIN_VCF_DIR
export SIGPROFILER_OUTDIR="$OUTDIR"

# --- Run signature analysis ---
echo "=== Running SigProfilerExtractor ==="

python3 "$SCRIPT_DIR/run_sigprofiler.py"

echo "=== SigProfiler workflow completed ==="
