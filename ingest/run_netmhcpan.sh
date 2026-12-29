#!/usr/bin/env bash
# Score the PXD085470 immunopeptidome with NetMHCpan on Ubuntu / WSL.
#
# MHCflurry already scored this set. The point of a second predictor is
# not a better number, it is an independent one: MHCflurry and NetMHCpan
# are trained on overlapping but not identical ligand data with different
# architectures, so a result that survives both is not an artifact of one
# model's length handling. That matters here because the whole ERAP claim
# rests on long peptides, which is exactly where predictors are weakest.
#
# The DTU website documents the web server, not this binary, so no flag
# below is assumed: each is checked against the installed program's own
# help text first, and the script stops rather than guessing.
#
#   bash ingest/run_netmhcpan.sh [input_dir] [output_dir]

set -euo pipefail

IN_DIR="${1:-cache/pxd085470/netmhcpan_in}"
OUT_DIR="${2:-cache/pxd085470/netmhcpan_out}"
ALLELES="${NETMHCPAN_ALLELES:-HLA-A02:01,HLA-B40:01,HLA-C03:04}"

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }
note() { printf '%s\n' "$*" >&2; }

# --- locate the binary -----------------------------------------------
BIN="${NETMHCPAN:-}"
if [ -z "$BIN" ]; then
  if command -v netMHCpan >/dev/null 2>&1; then
    BIN="$(command -v netMHCpan)"
  else
    for c in "$HOME"/tools/netMHCpan-4.2/netMHCpan \
             "$HOME"/tools/netMHCpan-4.1/netMHCpan \
             "$HOME"/tools/netMHCpan/netMHCpan \
             /opt/netMHCpan-4.2/netMHCpan /opt/netMHCpan-4.1/netMHCpan; do
      [ -x "$c" ] && { BIN="$c"; break; }
    done
  fi
fi
[ -n "$BIN" ] || die "netMHCpan not found. Set NETMHCPAN=/path/to/netMHCpan"
[ -x "$BIN" ] || die "$BIN is not executable"
note "binary:  $BIN"

# The wrapper writes scratch files and fails obscurely when its tmpdir is
# missing, which is how this install broke the first time.
PKGDIR="$(dirname "$BIN")"
if [ -f "$PKGDIR/netMHCpan" ] && [ ! -d "$PKGDIR/tmp" ]; then
  mkdir -p "$PKGDIR/tmp"
  note "created missing $PKGDIR/tmp"
fi
export TMPDIR="${TMPDIR:-/tmp}"
[ -w "$TMPDIR" ] || die "TMPDIR $TMPDIR is not writable"

# --- verify every flag against the program's own help ----------------
HELP="$OUT_DIR/_help.txt"
mkdir -p "$OUT_DIR"
"$BIN" -h >"$HELP" 2>&1 || true
[ -s "$HELP" ] || die "$BIN -h produced nothing; the install is broken"

for flag in -p -a -BA -xls -xlsfile; do
  if ! grep -qe "^[[:space:]]*${flag}[[:space:]]" "$HELP" \
     && ! grep -qe "[[:space:]]${flag}[[:space:]]" "$HELP"; then
    note "--- help text follows ---"; cat "$HELP" >&2
    die "flag $flag is absent from this build's help. Do not guess: read the help above and set the flags by hand."
  fi
done
note "flags:   -p -a -BA -xls all present in this build"
note "version: $(grep -m1 -i -e 'netMHCpan.*version' -e 'version.*4[.]' "$HELP" || echo 'not stated in help')"

# --- allele spelling --------------------------------------------------
# The DTU form asks for HLA-A02:01 (no asterisk) while its own output
# prints HLA-A*02:01. The binary is the authority, so one allele is test
# fired and the script stops if it is rejected.
PROBE="$OUT_DIR/_probe.pep"
echo "SIINFEKLY" > "$PROBE"
FIRST="${ALLELES%%,*}"
if ! "$BIN" -p "$PROBE" -a "$FIRST" >"$OUT_DIR/_probe.txt" 2>&1; then
  note "--- probe output ---"; cat "$OUT_DIR/_probe.txt" >&2
  die "allele '$FIRST' was rejected. Try the starred form (HLA-A*02:01) via NETMHCPAN_ALLELES."
fi
note "allele:  '$FIRST' accepted"

# --- run ---------------------------------------------------------------
shopt -s nullglob
files=("$IN_DIR"/len*.pep)
[ "${#files[@]}" -gt 0 ] || die "no len*.pep files in $IN_DIR (run ingest/make_netmhcpan_input.py first)"

for pep in "${files[@]}"; do
  base="$(basename "$pep" .pep)"
  xls="$OUT_DIR/${base}.xls"
  log="$OUT_DIR/${base}.log"
  if [ -s "$xls" ]; then
    note "skip  $base (already done: $xls)"
    continue
  fi
  n=$(wc -l < "$pep")
  note "run   $base  ($n peptides x $ALLELES)"
  # -BA adds the affinity columns; without it the output is eluted-ligand
  # likelihood only, which is not comparable to MHCflurry's nM.
  if ! "$BIN" -p "$pep" -a "$ALLELES" -BA -xls -xlsfile "$xls" >"$log" 2>&1; then
    note "--- tail of $log ---"; tail -20 "$log" >&2
    die "$base failed. Nothing further was run; fix and re-invoke to resume."
  fi
  [ -s "$xls" ] || die "$base produced an empty $xls despite exit 0"
  note "ok    $base -> $xls ($(wc -l < "$xls") rows)"
done

note ""
note "done. ${#files[@]} length files in $OUT_DIR"
note "next: python3 ingest/compare_netmhcpan.py"
