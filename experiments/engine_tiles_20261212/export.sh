#!/usr/bin/env bash
# Print a patch based on dev, without touching the checkout. Run from a clone
# that contains both snapshots (e.g. after fetching this experiment branch).
set -euo pipefail
base=b86a9f5e6cc8a45364b72d080e2947888c995a67
trial=dadf7df284111a4afa4d694b597d4031988f802e
cd "$(git -C "$(dirname "$0")" rev-parse --show-toplevel)"
if [[ $# -eq 0 ]]; then
    printf 'Usage: bash export.sh na|bp|tn|tx|psi|rps [...] > changes.patch\n' >&2
    exit 2
fi
paths=()
for group in "$@"; do
    case $group in
        tn) paths+=(
            LOSAT/src/algorithm/tblastn/search_seed.rs
            LOSAT/src/algorithm/tblastn/search_seed_tests.rs
            LOSAT/src/algorithm/tblastn/stage_d_pipeline.rs
        ) ;;
        na) paths+=(
            LOSAT/src/algorithm/blastn/blast_engine/na_scan.rs
            LOSAT/src/algorithm/blastn/blast_engine/x_pair_seed_na.rs
            LOSAT/src/algorithm/blastn/x_bn_csr.rs
            LOSAT/src/algorithm/blastn/x_bn_csr_tests.rs
            LOSAT/src/algorithm/blastn/x_dc_csr.rs
            LOSAT/src/algorithm/blastn/x_dc_csr_tests.rs
            LOSAT/src/algorithm/blastn/x_mb_lookup_once.rs
            LOSAT/src/algorithm/blastn/x_ungap_count.rs
            LOSAT/src/algorithm/blastn/x_ungap_count_tests.rs
        ) ;;
        psi) paths+=(
            LOSAT/src/algorithm/blastp/blast_engine/pssm_hooks.rs
            LOSAT/src/algorithm/pssm_search/lookup_tests.rs
            LOSAT/src/algorithm/pssm_search/prelim.rs
        ) ;;
        rps) paths+=(
            LOSAT/src/algorithm/rps_search/scan.rs
            LOSAT/src/algorithm/rps_search/scan_tests.rs
            LOSAT/src/algorithm/rps_search/wordfinder.rs
            LOSAT/src/algorithm/rps_search/wordfinder_tests.rs
        ) ;;
        bp) paths+=(
            LOSAT/src/algorithm/blastp/blast_engine/prelim_kernel.rs
            LOSAT/src/algorithm/blastp/x_ungapped_sent.rs
            LOSAT/src/algorithm/blastp/x_ungapped_sent_tests.rs
            LOSAT/src/algorithm/blastx/x_seed_diag_tests.rs
            LOSAT/src/algorithm/blastx/x_seed_scan.rs
            LOSAT/src/algorithm/blastx/x_seed_scan_tests.rs
            LOSAT/src/algorithm/tblastx/lookup/x_clut_direct.rs
        ) ;;
        tx) paths+=(
            LOSAT/src/algorithm/tblastx/x_pair_par.rs
            LOSAT/src/algorithm/tblastx/x_tbx_hitbf.rs
            LOSAT/src/algorithm/tblastx/x_tbx_hitbf_tests.rs
        ) ;;
        *) printf 'unknown group %s\n' "$group" >&2; exit 2 ;;
    esac
done
git diff --no-ext-diff --no-textconv --binary --full-index "$base" "$trial" -- "${paths[@]}"
