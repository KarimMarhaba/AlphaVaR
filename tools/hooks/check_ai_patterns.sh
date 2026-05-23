#!/usr/bin/env bash
# AlphaVaR deterministic anti-pattern check.
# Scans R files for AI-fingerprint comments, hardcoded "score", retired stats
# paths, and magic numbers not in the allow-list. Roxygen lines (`#'`) are
# always excluded.
#
# Usage:  check_ai_patterns.sh R/foo.R R/bar.R ...
# Exit 0 on clean, 1 on any violation. Output is `file:line: rule: matched`.

set -u

if [ "$#" -eq 0 ]; then
  exit 0
fi

violations=0
red=$'\033[31m'
reset=$'\033[0m'

report() {
  printf "%s:%s: %s%s%s: %s\n" "$1" "$2" "$red" "$3" "$reset" "$4"
  violations=$((violations + 1))
}

scan_rule() {
  # Args: file rule_name awk_regex
  local file="$1" rule="$2" re="$3"
  local hits
  hits=$(awk -v r="$re" '
    /^[[:space:]]*#'\''/ { next }
    $0 ~ r { printf "%d\t%s\n", NR, $0 }
  ' "$file") || return 0
  [ -z "$hits" ] && return 0
  while IFS=$'\t' read -r n text; do
    [ -z "$n" ] && continue
    report "$file" "$n" "$rule" "$text"
  done <<<"$hits"
}

# Magic-number allow-list. Numeric literals that may appear bare on RHS of
# <- / =. Extend at top of file when a new scientific constant becomes
# universal across the codebase.
magic_allow_re='^(-?(0|1|2|10|100|1000|10000|1e[+-]?[0-9]+)|NA|NA_real_|NA_integer_|NA_character_|Inf|TRUE|FALSE)$'

scan_magic_numbers() {
  local file="$1"
  # walk code lines, extract any "<op> <number>" occurrences, check allow-list.
  # Parameter defaults inside a function(...) header are skipped: the parameter
  # name already documents the value, which is what the rule asks for.
  local hits
  hits=$(awk '
    function count_open(s,   i, ch, d) {
      d = 0
      for (i = 1; i <= length(s); i++) {
        ch = substr(s, i, 1)
        if (ch == "(") d++
        else if (ch == ")") d--
      }
      return d
    }
    BEGIN { sig = 0 }
    /^[[:space:]]*#'\''/ { next }
    {
      line = $0
      if (sig > 0) {
        sig += count_open(line)
        if (sig < 0) sig = 0
        next
      }
      if (match(line, /function[[:space:]]*\(/)) {
        sig = count_open(substr(line, RSTART))
        if (sig < 0) sig = 0
        line = substr(line, 1, RSTART - 1)
      }
      while (match(line, /(<-|=|return\()[[:space:]]*-?(\.[0-9]+|[0-9]+\.?[0-9]*)([eE][+-]?[0-9]+)?/)) {
        m = substr(line, RSTART, RLENGTH)
        printf "%d\t%s\n", NR, m
        line = substr(line, RSTART + RLENGTH)
      }
    }
  ' "$file") || return 0
  [ -z "$hits" ] && return 0
  while IFS=$'\t' read -r n m; do
    [ -z "$n" ] && continue
    local num
    num=$(printf "%s" "$m" | sed -E 's/^(<-|=|return\()[[:space:]]*//')
    if ! printf "%s" "$num" | grep -qE "$magic_allow_re"; then
      report "$file" "$n" 'magic-number' "literal '$num' on RHS — name as constant or pass as parameter"
    fi
  done <<<"$hits"
}

scan_hardcoded_score() {
  local file="$1"
  local hits
  hits=$(awk '
    /^[[:space:]]*#'\''/ { next }
    /\$score[^A-Za-z_0-9]|dplyr::(select|filter|mutate|arrange|rename)\([^)]*"score"/ {
      if ($0 ~ /get_sc\(|stop\(|warning\(|message\(|rlang::(abort|warn|inform)\(/) next
      printf "%d\t%s\n", NR, $0
    }
  ' "$file") || return 0
  [ -z "$hits" ] && return 0
  while IFS=$'\t' read -r n text; do
    [ -z "$n" ] && continue
    report "$file" "$n" 'hardcoded-score' "$text"
  done <<<"$hits"
}

for file in "$@"; do
  case "$file" in
    R/*.R|*/R/*.R|R/*.r|*/R/*.r) ;;
    *) continue ;;
  esac
  [ -f "$file" ] || continue

  scan_rule "$file" 'em-dash-in-comment'          '^[[:space:]]*#[^'\''].*—'
  scan_rule "$file" 'restatement-comment'         '^[[:space:]]*#[[:space:]]*(Loop through|For each|Iterate over|Calculate the|Check if|Convert to|Create the)([^A-Za-z]|$)'
  scan_rule "$file" 'hedging-comment'             '^[[:space:]]*#[[:space:]]*(Note:|Important:|Caveat:|Warning:|It'\''s worth noting|This elegantly|Production-ready|Robustly handles)'
  scan_rule "$file" 'first-person-plural-comment' '^[[:space:]]*#[[:space:]]+(We|Our)([^A-Za-z]|$)'
  scan_rule "$file" 'section-divider'             '^[[:space:]]*#[[:space:]]*(={4,}|-{4,}|\*{4,})'
  scan_rule "$file" 'retired-stats-path'          '\$stats\$enrichment[^A-Za-z_0-9]'
  scan_hardcoded_score "$file"
  scan_magic_numbers "$file"
done

if [ "$violations" -gt 0 ]; then
  printf "\n%scheck_ai_patterns: %d violation(s).%s\n" "$red" "$violations" "$reset"
  echo "fix the source or use 'git commit --no-verify' to bypass."
  exit 1
fi
exit 0
