#!/usr/bin/env bash
# AlphaVaR full package verification.
#
# Bundles the two expensive checks that used to run inside the pre-commit hook
# (devtools::test and devtools::check) into a single command that is run
# deliberately instead of on every commit.
#
# Usage:
#   tools/check_full.sh              both stages (default, ~15 min)
#   tools/check_full.sh --tests      test suite only (~4 min)
#   tools/check_full.sh --check      R CMD check only (~11 min)
#   tools/check_full.sh --help       this text
#
# Exit codes:
#   0   everything green
#   1   test failures or test errors
#   2   R CMD check reported ERRORs
#   3   R CMD check reported WARNINGs (no ERRORs)
#   4   required R packages missing (devtools / rcmdcheck / testthat)
#   5   script was called incorrectly

set -u

RUN_TESTS=1
RUN_CHECK=1

case "${1:-}" in
  "")        ;;
  --tests)   RUN_CHECK=0 ;;
  --check)   RUN_TESTS=0 ;;
  --help|-h)
    sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'
    exit 0
    ;;
  *)
    printf 'Unknown argument: %s. Run "%s --help".\n' "$1" "$0" >&2
    exit 5
    ;;
esac

REPO_ROOT=$(cd -- "$(dirname -- "$0")/.." && pwd)
LOG_DIR="${TMPDIR:-/tmp}"
LOG_FILE="$LOG_DIR/alphavar-check-$(date +%Y%m%d-%H%M%S).log"

bold=$'\033[1m'; red=$'\033[31m'; green=$'\033[32m'; yellow=$'\033[33m'; reset=$'\033[0m'

cat <<INTRO
${bold}AlphaVaR full package verification${reset}

What this does:
  1. devtools::test()   runs the whole test suite (39 test files).
                        Catches regressions in the analysis functions.
  2. devtools::check()   builds the package from scratch and runs R CMD check.
                        Catches the CRAN/Bioconductor problems no test sees:
                        undocumented arguments, broken @examples, missing
                        imports, invalid DESCRIPTION fields.

How long: about 4 minutes for stage 1 and about 11 minutes for stage 2,
so roughly 15 minutes in total on this machine. It is meant to be started
and left alone. Nothing in the repository is modified.

Full output is written to:
  $LOG_FILE

INTRO

if [ "$RUN_TESTS" -eq 0 ]; then printf 'Running stage 2 only (R CMD check).\n\n'; fi
if [ "$RUN_CHECK" -eq 0 ]; then printf 'Running stage 1 only (test suite).\n\n'; fi

R_SCRIPT=$(mktemp "${TMPDIR:-/tmp}/alphavar-check-XXXXXX.R")
trap 'rm -f "$R_SCRIPT"' EXIT

cat > "$R_SCRIPT" <<'RCODE'
args <- commandArgs(trailingOnly = TRUE)
pkg_dir   <- args[[1]]
run_tests <- identical(args[[2]], "1")
run_check <- identical(args[[3]], "1")

missing <- Filter(
  function(p) !requireNamespace(p, quietly = TRUE),
  c("devtools", "rcmdcheck", "testthat")
)
if (length(missing) > 0) {
  message("Missing R packages: ", paste(missing, collapse = ", "))
  message('Install them with: install.packages(c("',
          paste(missing, collapse = '", "'), '"))')
  quit(status = 4L, save = "no")
}

n_fail <- 0L; n_err <- 0L; n_skip <- 0L; n_pass <- 0L
chk_err <- 0L; chk_warn <- 0L; chk_note <- 0L

if (run_tests) {
  message("\n=== Stage 1: devtools::test() ===\n")
  res <- as.data.frame(devtools::test(pkg_dir, stop_on_failure = FALSE))
  n_fail <- sum(res$failed)
  n_err  <- sum(res$error)
  n_skip <- sum(res$skipped)
  n_pass <- sum(res$passed)
}

if (run_check) {
  message("\n=== Stage 2: devtools::check() ===\n")
  # document = FALSE: man/ and NAMESPACE are kept in sync by the pre-commit
  # hook, so this stage verifies the package as committed and never rewrites it.
  chk <- devtools::check(pkg_dir, document = FALSE, error_on = "never")
  chk_err  <- length(chk$errors)
  chk_warn <- length(chk$warnings)
  chk_note <- length(chk$notes)
}

writeLines(sprintf(
  "AV_RESULT %d %d %d %d %d %d %d",
  n_fail, n_err, n_skip, n_pass, chk_err, chk_warn, chk_note
))

status <- 0L
if (run_tests && (n_fail > 0 || n_err > 0)) {
  status <- 1L
} else if (run_check && chk_err > 0) {
  status <- 2L
} else if (run_check && chk_warn > 0) {
  status <- 3L
}
quit(status = status, save = "no")
RCODE

START=$(date +%s)
set -o pipefail
Rscript --vanilla "$R_SCRIPT" "$REPO_ROOT" "$RUN_TESTS" "$RUN_CHECK" 2>&1 | tee "$LOG_FILE"
STATUS=$?
set +o pipefail
ELAPSED=$(( $(date +%s) - START ))

RESULT=$(grep -E '^AV_RESULT ' "$LOG_FILE" | tail -n 1 || true)
if [ -n "$RESULT" ]; then
  read -r _ N_FAIL N_ERR N_SKIP N_PASS C_ERR C_WARN C_NOTE <<< "$RESULT"
else
  N_FAIL="?"; N_ERR="?"; N_SKIP="?"; N_PASS="?"; C_ERR="?"; C_WARN="?"; C_NOTE="?"
fi

printf '\n%s----------------------------------------------------------%s\n' "$bold" "$reset"
printf '%sSummary%s   (%d min %d s)\n\n' "$bold" "$reset" $((ELAPSED / 60)) $((ELAPSED % 60))

if [ "$RUN_TESTS" -eq 1 ]; then
  printf '  Test suite    %s passed, %s failed, %s errors, %s skipped\n' \
    "$N_PASS" "$N_FAIL" "$N_ERR" "$N_SKIP"
fi
if [ "$RUN_CHECK" -eq 1 ]; then
  printf '  R CMD check   %s errors, %s warnings, %s notes\n' "$C_ERR" "$C_WARN" "$C_NOTE"
fi

printf '\n  Log           %s\n\n' "$LOG_FILE"

case "$STATUS" in
  0) printf '%sPASS%s  Package is green. Safe to push.\n' "$green" "$reset" ;;
  1) printf '%sFAIL%s  The test suite is red. Search the log for "Failure" or "Error".\n' "$red" "$reset" ;;
  2) printf '%sFAIL%s  R CMD check reported ERRORs. These block CRAN/Bioconductor submission.\n' "$red" "$reset" ;;
  3) printf '%sWARN%s  R CMD check reported WARNINGs. No errors, but the package is not submission-ready.\n' "$yellow" "$reset" ;;
  4) printf '%sFAIL%s  Required R packages are missing (see message above). Nothing was verified.\n' "$red" "$reset" ;;
  *) printf '%sFAIL%s  The run aborted with exit code %s. See the log.\n' "$red" "$reset" "$STATUS" ;;
esac

exit "$STATUS"
