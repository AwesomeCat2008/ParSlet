#!/usr/bin/env bash
# Re-runs the effect-size-0.2 simulation pipeline twice, once with the scripts
# as they were before the refactor (commit 44d3257, only setwd() removed and
# the 0.2 blocks kept) and once with the current scripts, then compares every
# output. Run from the repository root:  bash tests/verify_refactor.sh [workdir]
set -euo pipefail
REPO=$(pwd)
BASE=44d3257
W=${1:-$(mktemp -d)}
echo "work folder: $W"
rm -rf "$W/old" "$W/new"
mkdir -p "$W/old/code" "$W/old/results" "$W/old/out" "$W/new/out"
cp -r "$REPO/data" "$W/old/data"
ln -s "$W/old/data" "$W/old/SparseDOSSA2"
for f in Run_Fig4_simulated_overlap.R Run_Fig6_simulated_denoise_power.R Run_FigS3_simulated_denoise_linear.R \
         Fig4_simulated_overlap.R FigS1_simulated_overlap_linear.R FigS4_simulated_overlap_filter.R; do
  git show "$BASE:$f" > "$W/old/code/$f"
done
# new tree: current working copy, without results
mkdir -p "$W/new/repo"
cp -r "$REPO/R" "$REPO/data" "$REPO"/*.R "$W/new/repo/"

python3 - "$W" <<'PY'
import sys, re, os
W = sys.argv[1]
def lines(p): return open(p).read().split("\n")
# old Run scripts: libraries + the effect-size-0.2 block only
for f, rng in [("Run_Fig4_simulated_overlap.R", (94, 134)),
               ("Run_Fig6_simulated_denoise_power.R", (126, 183)),
               ("Run_FigS3_simulated_denoise_linear.R", (126, 183))]:
    L = lines(f"{W}/old/code/{f}")
    blk = L[rng[0]-1:rng[1]]
    assert "Stool0.2" in "\n".join(blk) and blk[0].startswith("AUC = NULL"), f
    open(f"{W}/old/code/run02_{f}", "w").write("\n".join(L[:3] + blk) + "\n")
# Fig scripts: the effect-size-0.2 block, with plotting replaced by saveRDS(dat1)
def fig_block(L, tag, out, header):
    s = next(i for i, l in enumerate(L) if "Simulated0.2_features.csv" in l and "read.csv" in l)
    e = next(i for i in range(s, len(L)) if re.match(r"^(pdf1\[\[1\]\] <-|p\d = do.call)", L[i]))
    blk = L[s:e]; res = []; skip = False
    for l in blk:
        if l.strip().startswith("pdf1[[index]] <-"):
            skip = True; res.append(f'  saveRDS(dat1, file = paste0("{out}/{tag}_", ffs, ".rds"))'); continue
        if skip and l.strip().startswith("index <- index + 1"): skip = False
        if not skip: res.append(l)
    return header + "\n".join(res) + "\n"
for f in ["Fig4_simulated_overlap.R", "FigS1_simulated_overlap_linear.R", "FigS4_simulated_overlap_filter.R"]:
    tag = f[:-2]
    L = lines(f"{W}/old/code/{f}")
    open(f"{W}/old/code/fig02_{f}", "w").write(fig_block(L, tag, f"{W}/old/out", ""))
    L = lines(f"{W}/new/repo/{f}")
    open(f"{W}/new/repo/fig02_{f}", "w").write(fig_block(L, tag, f"{W}/new/out", 'source("R/parslet.R")\n'))
PY

run_old() { (cd "$W/old/code" && Rscript "run02_$1" > "$W/old/out/$1.log" 2>&1); }
run_new() { (cd "$W/new/repo" && Rscript "$1" 0.2 > "$W/new/out/$1.log" 2>&1); }
pids=()
for f in Run_Fig4_simulated_overlap.R Run_Fig6_simulated_denoise_power.R Run_FigS3_simulated_denoise_linear.R; do
  run_old "$f" & pids+=($!)
  run_new "$f" & pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done
mv "$W"/old/code/Simulated0.2_*.csv "$W/old/results/"

for f in Fig4_simulated_overlap.R FigS1_simulated_overlap_linear.R FigS4_simulated_overlap_filter.R; do
  (cd "$W/old/code" && Rscript "fig02_$f" > "$W/old/out/fig_$f.log" 2>&1)
  (cd "$W/new/repo" && Rscript "fig02_$f" > "$W/new/out/fig_$f.log" 2>&1)
done

echo
echo "== Comparison (old = before refactor, new = this branch)"
status=0
for f in Simulated0.2_AUC.csv Simulated0.2_features.csv Simulated0.2_AUC_cross_power.csv Simulated0.2_AUC_cross.csv; do
  a=$(md5sum < "$W/old/results/$f" | cut -c1-32); b=$(md5sum < "$W/new/repo/results/$f" | cut -c1-32)
  rows=$(($(wc -l < "$W/new/repo/results/$f") - 1))
  if [ "$a" = "$b" ]; then r=IDENTICAL; else r=DIFFERENT; status=1; fi
  printf "%-34s %6s rows  md5 old %s  new %s  %s\n" "$f" "$rows" "${a:0:12}" "${b:0:12}" "$r"
done
Rscript -e '
args <- commandArgs(TRUE); ok <- TRUE
for (f in sort(list.files(args[1], pattern = "rds$"))) {
  a <- readRDS(file.path(args[1], f)); b <- readRDS(file.path(args[2], f))
  same <- identical(a, b); ok <- ok && same
  cat(sprintf("%-40s %3d rows  %s\n", f, nrow(a), if (same) "IDENTICAL" else "DIFFERENT"))
}
if (!ok) quit(status = 1)' "$W/old/out" "$W/new/out" || status=1
exit $status
