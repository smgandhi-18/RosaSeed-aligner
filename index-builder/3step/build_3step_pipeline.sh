#!/usr/bin/env bash
# =============================================================================
#                            The MIT License
#
#    RosaSeed (RosaSeed: Fast and Accurate Short Read Alignment Using a Configurable Seeding Strategy),
#    Copyright (C) 2026  University of Alberta, Gandhi Shyama.
#    Authors: Shyama Gandhi, Bruce F. Cockburn
#
#    Permission is hereby granted, free of charge, to any person obtaining
#    a copy of this software and associated documentation files (the
#    "Software"), to deal in the Software without restriction, including
#    without limitation the rights to use, copy, modify, merge, publish,
#    distribute, sublicense, and/or sell copies of the Software, and to
#    permit persons to whom the Software is furnished to do so, subject to
#    the following conditions:
#
#    The above copyright notice and this permission notice shall be
#    included in all copies or substantial portions of the Software.
#
#    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
#    EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
#    MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
#    NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
#    BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
#    ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
#    CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
#    SOFTWARE.
#
#    Contacts: Shyama Gandhi <smgandhi@ualberta.ca>
# =============================================================================
# Usage:
#   ./build_3step_pipeline.sh [OPTIONS] <genome.fa>
#
# Options:
#   -o <dir>   Output directory  (default: index/<genome_basename>_3step/ beside this script)
#   -g <path>  Path to gsufsort-64 binary  (default: auto-install to tools/)
#   -k         Keep original .8.sa file  (default: delete after CF files)
#   -j <k>     Jump table k-mer size: 15 (the only size of the 3-step index)
#   -r         Resume: reuse stages whose output exists with the expected size
#   -h         Help
#
# Examples:
#   ./build_3step_pipeline.sh genome.fna
#   ./build_3step_pipeline.sh -o /data/index_3step genome.fna
#
# Requirements: gcc  make  git  python3
set -euo pipefail

RED='\033[0;31m'; GREEN='\033[0;32m'; BLUE='\033[0;34m'
YELLOW='\033[1;33m'; BOLD='\033[1m'; RESET='\033[0m'
info()  { echo -e "${BLUE}[INFO]${RESET}  $*"; }
ok()    { echo -e "${GREEN}[ OK ]${RESET}  $*"; }
warn()  { echo -e "${YELLOW}[WARN]${RESET}  $*"; }
die()   { echo -e "${RED}[FAIL]${RESET}  $*" >&2; exit 1; }
step()  { echo ""; echo -e "${BOLD}── $* ──${RESET}"; }

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC_DIR="$SCRIPT_DIR/src"
TOOLS_DIR="$SCRIPT_DIR/tools"
COMMON_DIR="$(cd "$SCRIPT_DIR/../common" && pwd)"

OUT_DIR=""
GSUFSORT=""
GSUFSORT_COMMIT=979712f1dc2989573f454092b6cb5a6a1dd6aa59
KEEP_SA=0
RESUME=0
JT=15

usage() {
    sed -n '/^# Usage/,/^# Requirements/p' "$0" | sed 's/^# \{0,2\}//'
    exit 0
}

while getopts ":o:g:j:krh" opt; do
    case $opt in
        o) OUT_DIR="$OPTARG" ;;
        g) GSUFSORT="$OPTARG" ;;
        j) JT="$OPTARG" ;;
        k) KEEP_SA=1 ;;
        r) RESUME=1 ;;
        h) usage ;;
        :) die "Option -$OPTARG requires an argument." ;;
       \?) die "Unknown option: -$OPTARG  (use -h for help)" ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -lt 1 ]] && { warn "No genome FASTA supplied."; usage; }

INPUT_FA="$(realpath "$1")"
[[ -f "$INPUT_FA" ]] || die "Input file not found: $INPUT_FA"
[[ "$(head -c 2 "$INPUT_FA" | od -An -tx1 | tr -d ' \n')" != 1f8b ]] || die "$INPUT_FA is gzip-compressed; decompress it first (gunzip -k)"
[[ -r "$INPUT_FA" ]] || die "Cannot read: $INPUT_FA"

INPUT_BASE="$(basename "$INPUT_FA")"
INPUT_NOEXT="${INPUT_BASE%.*}"

case "$JT" in
    15) ;;
    12|18) die "jump length ${JT} nt is a whole number of symbols, but make_jumptable_3step
        is compiled for 15 nt (KMER_NT/KMER_SYMS) and writes jumptable_15nt.bin regardless.
        Accepting ${JT} would fail the size check only after the full build. Use 15." ;;
    *)  die "jump length '${JT}' nt is not a whole number of 3-base symbols. \
15 nt = 5 symbols is supported; 14 and 16 are not expressible." ;;
esac

[[ -z "$OUT_DIR" ]] && OUT_DIR="$SCRIPT_DIR/index/${INPUT_NOEXT}_3step"
mkdir -p "$OUT_DIR" "$SRC_DIR" "$TOOLS_DIR"
OUT_DIR="$(cd "$OUT_DIR" && pwd)"

CLEAN_FILE="$OUT_DIR/${INPUT_NOEXT}_clean.txt"
TEXT_FILE="$OUT_DIR/${INPUT_NOEXT}_3step_ref.txt"
SL_BASE="${INPUT_NOEXT}_3step_sl.txt"
SL_FILE="$OUT_DIR/$SL_BASE"

step "[ 1/15 ] Checking inputs and dependencies"
command -v gcc     >/dev/null || die "gcc not found"
command -v python3 >/dev/null || die "python3 not found"
command -v git     >/dev/null || die "git not found"
[[ -f "$COMMON_DIR/preprocess_genome.c" ]] || die "index-builder/common not found at $COMMON_DIR"

for foreign in cp_occ_full.bin ref16_packed.bin cp_occ_compact.bin ref4_packed.bin; do
    [[ -e "$OUT_DIR/$foreign" ]] && die \
"$OUT_DIR already contains a different variant's index ($foreign).
        3-step shares the jumptable_*.bin and sa_*_cf*.bin names with it and would
        overwrite them. Choose a separate directory."
done

occ_is_3step() {
    [[ -s "$OUT_DIR/cp_occ_full_3step.bin" ]] || return 1
    local m
    m=$(python3 -c "
import sys
try:
    h=open('$OUT_DIR/cp_occ_full_3step.bin','rb').read(8)
    sys.stdout.write('yes' if h==(0x5253334F43434655).to_bytes(8,'little') else 'no')
except Exception: sys.stdout.write('no')" 2>/dev/null)
    [[ "$m" == "yes" ]]
}
shared_present=0
for shared in jumptable_15nt.bin c_vector.txt sa_ls_word_cf1.bin sa_ls_word_cf8.bin; do
    [[ -e "$OUT_DIR/$shared" ]] && shared_present=1
done
if [[ $shared_present -eq 1 ]] && ! occ_is_3step; then
    die "$OUT_DIR holds files whose names 3-step shares with the other variants
        (jumptable_*.bin, c_vector.txt, sa_*_cf*.bin) but no valid 3-step
        cp_occ_full_3step.bin beside them, so their origin cannot be established.
        Those names carry no magic and the jump table is the same size for every
        variant. Remove them, or build into a clean directory."
fi

info "counting bases (this reads the FASTA once) ..."
RAW_BASES=$({ grep -v '^>' "$INPUT_FA" || true; } | tr -d '\n\r \t' | wc -c)
MAX_BP=$(( 1 << 32 ))
(( RAW_BASES > 0 )) || die "no sequence found in $INPUT_FA"
(( RAW_BASES < MAX_BP )) || die \
"genome is ${RAW_BASES} bp; the 33-bit SA field requires fewer than ${MAX_BP} bp
        (RS_MAX_GENOME_BP). See README, 'Genome size limits'."

EXP_TEXT=$(( 2 * (RAW_BASES - 2) ))
info "genome        : ${RAW_BASES} bases   (L mod 3 = $(( RAW_BASES % 3 )))"
info "phase lengths : $(( RAW_BASES / 3 )) / $(( (RAW_BASES-1) / 3 )) / $(( (RAW_BASES-2) / 3 )) symbols"
info "derived text  : ${EXP_TEXT} symbols = 2 x (L - 2)"
info "jump table    : $(( 4 ** JT )) entries x 8 bytes"
info "output        : $OUT_DIR"
[[ $RESUME -eq 1 ]] && info "resume        : on (stages are reused only if their output is the right size)"
ok "inputs accepted"

stage_done() {
    [[ $RESUME -eq 1 ]] || return 1
    [[ -f "$1" ]] || return 1
    local got; got=$(stat -c%s "$1")
    if [[ "$got" == "$2" ]]; then ok "reusing $(basename "$1") (${got} bytes)"; return 0; fi
    warn "$(basename "$1") is ${got} bytes, expected ${2} — rebuilding"
    rm -f "$1"
    return 1
}

step "[ 2/15 ] Compiling tools"
compile_tool() {
    local name="$1" flags="${2:--O2}" dir="${3:-$SRC_DIR}"
    local src="$dir/${name}.c" bin="$SCRIPT_DIR/$name"
    [[ -f "$src" ]] || die "$name.c not found in $dir"
    if [[ ! -x "$bin" ]] || [[ "$src" -nt "$bin" ]]; then
        info "Compiling $name ..."
        gcc $flags -o "$bin" "$src" && ok "Compiled: $bin" || die "$name compile failed."
    else
        ok "Up-to-date: $bin"
    fi
}
compile_tool derive_3stepref        "-O2"
compile_tool make_ref64_packed      "-O2"
compile_tool make_cp_occ_3step      "-O2"
compile_tool make_jumptable_3step   "-O2"
compile_tool make_c_vector_3step    "-O2"
compile_tool preprocess_genome      "-O2" "$COMMON_DIR"
compile_tool convert_sa_to_bin_CF   "-O2" "$COMMON_DIR"

step "[ 3/15 ] Locating gsufsort-64"
if [[ -n "$GSUFSORT" ]]; then
    [[ -x "$GSUFSORT" ]] || die "Not executable: $GSUFSORT"
    ok "Using: $GSUFSORT"
else
    for candidate in "$TOOLS_DIR/gsufsort/gsufsort-64" \
                     "$(command -v gsufsort-64 2>/dev/null || true)"; do
        if [[ -n "$candidate" && -x "$candidate" ]]; then
            GSUFSORT="$candidate"; ok "Found: $GSUFSORT"; break
        fi
    done
    if [[ -z "$GSUFSORT" ]]; then
        warn "gsufsort-64 not found — cloning into tools/gsufsort ..."
        git clone https://github.com/felipelouza/gsufsort.git "$TOOLS_DIR/gsufsort"
        git -C "$TOOLS_DIR/gsufsort" checkout -q "$GSUFSORT_COMMIT"
        ( cd "$TOOLS_DIR/gsufsort" && make )
        GSUFSORT="$TOOLS_DIR/gsufsort/gsufsort-64"
        [[ -x "$GSUFSORT" ]] || die "gsufsort compile failed."
        ok "Compiled: $GSUFSORT"
    fi
fi

step "[ 4/15 ] Preprocessing FASTA to clean ACGT"
if ! stage_done "$CLEAN_FILE" "$(( RAW_BASES + 1 ))"; then
    "$SCRIPT_DIR/preprocess_genome" "$INPUT_FA" "$CLEAN_FILE"
    ok "clean text: $(stat -c%s "$CLEAN_FILE") bases"
fi
CLEAN_BASES=$(tr -d '\n\r \t' < "$CLEAN_FILE" | wc -c)
if [[ "$CLEAN_BASES" != "$RAW_BASES" ]]; then
    info "preprocess_genome kept ${CLEAN_BASES} of ${RAW_BASES} raw characters"
    EXP_TEXT=$(( 2 * (CLEAN_BASES - 2) ))
    info "recomputed: derived text ${EXP_TEXT} = 2 x (L - 2)"
fi

step "[ 5/15 ] Building the 3-step base-64 reference (F0 F1 F2 RC0 RC1 RC2)"
if ! stage_done "$TEXT_FILE" "$EXP_TEXT"; then
    "$SCRIPT_DIR/derive_3stepref" "$CLEAN_FILE" "$TEXT_FILE"
fi

step "[ 6/15 ] Validating the derived reference"
python3 - "$CLEAN_FILE" "$TEXT_FILE" <<'PYEOF'
import os, sys
clean, text = sys.argv[1], sys.argv[2]
with open(clean, "rb") as f:
    L = sum(len(c.translate(None, b"\n\r \t")) for c in iter(lambda: f.read(1 << 24), b""))
phases = [ (L - k) // 3 for k in (0, 1, 2) ]
exp = 2 * sum(phases)
got = os.path.getsize(text)
print(f"  clean bases L      = {L:,}   (L mod 3 = {L % 3}, remainder truncated)")
print(f"  phase lengths      = {phases[0]:,} / {phases[1]:,} / {phases[2]:,}  (sum {sum(phases):,} = L-2)")
print(f"  expected text size = {exp:,}   = 2 x (L - 2)")
print(f"  actual text size   = {got:,}")
if got != exp:
    sys.exit(f"FAIL: derived text is {got} bytes, expected {exp}")
ALPHA = set(b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz{}")
seen = set()
with open(text, "rb") as f:
    while True:
        chunk = f.read(1 << 24)
        if not chunk: break
        seen |= set(chunk)
bad = seen - ALPHA
if bad:
    sys.exit(f"FAIL: text contains bytes outside the 64-symbol alphabet: {sorted(bad)[:8]}")
print(f"  alphabet           = {len(seen)} distinct symbols, all within the 64")
PYEOF
ok "derived reference validated"

SA_FILE="$SL_FILE.8.sa"
BWT_FILE="$SL_FILE.bwt"

step "[ 7/15 ] Preparing the single-line input for gsufsort"
if ! stage_done "$SL_FILE" "$(( EXP_TEXT + 1 ))"; then
    cp "$TEXT_FILE" "$SL_FILE"
    printf '\n' >> "$SL_FILE"
fi
SL_SYMS=$(( $(stat -c%s "$SL_FILE") - 1 ))
[[ "$SL_SYMS" -eq "$EXP_TEXT" ]] || die "single-line file holds $SL_SYMS symbols, expected $EXP_TEXT"
ok "single-line input: ${SL_SYMS} symbols + newline"

step "[ 8/15 ] Running gsufsort-64 (SA + BWT)"
info "single-threaded; about 30 minutes and ~57 GB RAM for a 3 Gbp genome"
if ! stage_done "$SA_FILE" "$(( (EXP_TEXT + 2) * 8 ))"; then
    rm -f "$SA_FILE" "$BWT_FILE"
    T=$(date +%s)
    ( cd "$OUT_DIR" && "$(realpath "$GSUFSORT")" "$SL_FILE" --sa --bwt )
    ok "gsufsort time: $(( $(date +%s) - T ))s"
fi
[[ -f "$SA_FILE"  ]] || die "SA not produced: $SA_FILE"
[[ -f "$BWT_FILE" ]] || die "BWT not produced: $BWT_FILE"

SA_N=$(( $(stat -c%s "$SA_FILE") / 8 ))
BWT_N=$(stat -c%s "$BWT_FILE")
info "gsufsort output: SA ${SA_N} entries, BWT ${BWT_N} bytes"
[[ "$SA_N" -eq $(( EXP_TEXT + 2 )) ]] \
    || die "SA has ${SA_N} entries, expected $(( EXP_TEXT + 2 )) (text+2). \
gsufsort's convention may have changed; the trim below assumes text+2."

step "[ 9/15 ] Trimming the first entry from SA and BWT (in place)"
info "SA: remove the first 8 bytes  |  BWT: remove the first 1 byte"
info "Do NOT interrupt — both files are rewritten in place."
if [[ "$SA_N" -eq $(( EXP_TEXT + 2 )) ]]; then
    python3 - "$SA_FILE" "$BWT_FILE" <<'PYEOF'
import os, sys
def trim_inplace(path, skip, label):
    sz = os.path.getsize(path); chunk = 64*1024*1024; new = sz - skip
    print(f'  Trimming {label}: {sz/1073741824:.2f} GiB -> {new/1073741824:.2f} GiB')
    rp, wp = skip, 0
    with open(path, 'r+b') as f:
        while rp < sz:
            f.seek(rp); d = f.read(min(chunk, sz - rp))
            f.seek(wp); f.write(d); rp += len(d); wp += len(d)
        f.truncate(new)
    print(f'    done - {new} bytes')
trim_inplace(sys.argv[1], 8, 'SA')
trim_inplace(sys.argv[2], 1, 'BWT')
PYEOF
else
    ok "already trimmed"
fi

step "[ 10/15 ] Verifying the trim and the BWT"
python3 - "$TEXT_FILE" "$SA_FILE" "$BWT_FILE" <<'PYEOF'
import os, sys, collections
text, sa, bwt = sys.argv[1], sys.argv[2], sys.argv[3]
n_text = os.path.getsize(text)
sa_n   = os.path.getsize(sa) // 8
bwt_n  = os.path.getsize(bwt)
print(f"  derived text symbols  = {n_text:,}")
print(f"  SA entries after trim = {sa_n:,}   (expected {n_text+1:,})")
print(f"  BWT bytes after trim  = {bwt_n:,}   (expected {n_text+1:,})")
if sa_n != n_text + 1 or bwt_n != n_text + 1:
    sys.exit("FAIL: the trim did not leave text+1 entries")
print("  invariant holds: SA and BWT are text+1, as in the 2-step index")
ALPHA = set(b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz{}")
counts = collections.Counter()
with open(bwt, "rb") as f:
    while True:
        c = f.read(1 << 24)
        if not c: break
        counts.update(c)
extra = set(counts) - ALPHA
print(f"  BWT alphabet          = {len(set(counts) & ALPHA)} of 64 symbols"
      + (f", plus terminator(s) {sorted(extra)}" if extra else ""))
if sum(counts.values()) != bwt_n:
    sys.exit("FAIL: BWT character counts do not sum to its length")
print(f"  BWT counts sum        = {sum(counts.values()):,}  (matches its length)")
PYEOF

python3 - "$TEXT_FILE" "$SA_FILE" "$BWT_FILE" <<'PYEOF'
import os, random, struct, sys
text_p, sa_p, bwt_p = sys.argv[1], sys.argv[2], sys.argv[3]
n = os.path.getsize(sa_p) // 8
random.seed(20260926)
rows = sorted(random.sample(range(n), min(n, 500)))
tf, sf, bf = open(text_p, "rb"), open(sa_p, "rb"), open(bwt_p, "rb")
bad = []
for i in rows:
    sf.seek(i*8); v = struct.unpack("<Q", sf.read(8))[0]
    bf.seek(i);   b = bf.read(1)
    if v == 0:
        continue
    tf.seek(v-1); t = tf.read(1)
    if b != t:
        bad.append((i, v, b, t))
print(f"  SA content check      : {len(rows)} random rows, {len(bad)} mismatches")
if bad:
    for i, v, b, t in bad[:5]:
        print(f"    row {i}: SA={v}  BWT={b!r}  text[SA-1]={t!r}")
    sys.exit("FAIL: BWT[i] != text[SA[i]-1]. The suffix array does not match the text -- "
             "most likely a trim that was interrupted and then repeated on resume. "
             "Delete the .8.sa and .bwt files and rebuild from step 8.")
print("  invariant holds: BWT[i] == text[SA[i]-1] on every sampled row")
PYEOF
ok "SA and BWT verified, including content"

N_BWT=$(( EXP_TEXT + 1 ))

step "[ 11/15 ] Building the compressed suffix arrays (CF 1, 2, 4, 8)"
if ! stage_done "$OUT_DIR/sa_ls_word_cf8.bin" "$(( (N_BWT + 7) / 8 * 4 ))"; then
    "$SCRIPT_DIR/convert_sa_to_bin_CF" "$SA_FILE" "$OUT_DIR"
fi
for cf in 1 2 4 8; do
    rows=$(( (N_BWT + cf - 1) / cf ))
    ok "  cf=${cf}: $(stat -c%s "$OUT_DIR/sa_ls_word_cf${cf}.bin") + $(stat -c%s "$OUT_DIR/sa_ms_byte_cf${cf}.bin") bytes (${rows} rows)"
done

if [[ $KEEP_SA -eq 0 ]]; then
    info "removing the raw suffix array ($(stat -c%s "$SA_FILE") bytes); pass -k to keep it"
    rm -f "$SA_FILE"
else
    warn "keeping the raw suffix array (-k)"
fi

step "[ 12/15 ] Building cp_occ_full_3step.bin and c_vector.txt"
OCC_BYTES=$(( 56 + (N_BWT / 32 + 1) * 512 ))
if ! stage_done "$OUT_DIR/cp_occ_full_3step.bin" "$OCC_BYTES"; then
    "$SCRIPT_DIR/make_cp_occ_3step" "$BWT_FILE" "$OUT_DIR/cp_occ_full_3step.bin"
fi
"$SCRIPT_DIR/make_c_vector_3step" "$BWT_FILE" "$OUT_DIR/c_vector.txt"

step "[ 13/15 ] Building ref64_packed.bin"
if ! stage_done "$OUT_DIR/ref64_packed.bin" "$EXP_TEXT"; then
    "$SCRIPT_DIR/make_ref64_packed" "$TEXT_FILE" "$OUT_DIR/ref64_packed.bin" "$EXP_TEXT"
fi

step "[ 14/15 ] Building the ${JT}-nt jump table"
JT_BYTES=$(( 4 ** JT * 8 ))
if ! stage_done "$OUT_DIR/jumptable_${JT}nt.bin" "$JT_BYTES"; then
    "$SCRIPT_DIR/make_jumptable_3step" \
        "$OUT_DIR/cp_occ_full_3step.bin" \
        "$OUT_DIR/sa_ls_word_cf1.bin" \
        "$OUT_DIR/sa_ms_byte_cf1.bin" \
        "$OUT_DIR/c_vector.txt" \
        "$OUT_DIR"
fi

step "[ 15/15 ] Verifying every artefact against its expected size"
python3 - "$OUT_DIR" "$EXP_TEXT" "$JT" <<'PYEOF'
import os, sys
out, n_text, jt = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
N = n_text + 1
blocks = N // 32 + 1
expect = {
    "ref64_packed.bin":      n_text,
    "cp_occ_full_3step.bin": 56 + blocks * 512,
    f"jumptable_{jt}nt.bin": (4 ** jt) * 8,
}
for cf in (1, 2, 4, 8):
    rows = -(-N // cf)
    expect[f"sa_ls_word_cf{cf}.bin"] = rows * 4
    expect[f"sa_ms_byte_cf{cf}.bin"] = rows
bad = 0
for name, want in sorted(expect.items()):
    p = os.path.join(out, name)
    got = os.path.getsize(p) if os.path.exists(p) else None
    tag = "ok" if got == want else "MISMATCH"
    if got != want: bad += 1
    print(f"  {tag:9} {name:26} {str(got):>18} bytes, expected {want:>18}")
if bad: sys.exit(f"{bad} artefact(s) are the wrong size")
h = open(os.path.join(out, "cp_occ_full_3step.bin"), "rb").read(8)
want_magic = (0x5253334F43434655).to_bytes(8, "little")
print("  ok        cp_occ magic is RS3" if h == want_magic
      else f"  MISMATCH  cp_occ magic {h.hex()} vs {want_magic.hex()}")
if h != want_magic: sys.exit("wrong cp_occ magic")
PYEOF
ok "all artefacts verified"

echo
ok "3-step index complete: $OUT_DIR"
du -sh "$OUT_DIR"
