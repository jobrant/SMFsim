# Shared settings for every job in this directory. Sourced, not run.
# Jobs are submitted from the manuscript root (the directory holding SMFsim/,
# SMFnorm/, data/ and jobs/), so all paths are relative to it.

export SMFSIM_DATA_DIR=data/m-series/allc
export SMFSIM_SAMPLE_SHEET=data/m-series/sample_sheet.csv

# SMOKE=1 runs chr1 only and writes under results/smoke/ instead of results/.
if [[ "${SMOKE:-0}" == "1" ]]; then
    RESULTS=results/smoke
    CHR_ARGS=(--chr_pattern '^(chr)?1$')
    CHR_REGEX='^(chr)?1$'
    echo "SMOKE=1: chr1 only, results under ${RESULTS}/"
else
    RESULTS=results
    CHR_ARGS=()
    CHR_REGEX=''
fi

# Which code is running.
echo "SMFsim source : $(git -C SMFsim rev-parse --short HEAD 2>/dev/null || echo unknown)" \
     "$(git -C SMFsim status --porcelain 2>/dev/null | grep -q . && echo '(uncommitted changes)' || true)"
echo "SMFnorm source: $(git -C SMFnorm rev-parse --short HEAD 2>/dev/null || echo unknown)" \
     "(the INSTALLED SMFnorm is what runs; see preflight)"

# Fail in seconds, not hours.
Rscript jobs/preflight.R
echo ""
