#!/usr/bin/env bash
# E064 on the C3D VM (BINNER_VM=c3d scripts/gcp.sh run --spot ...): CAMI II marine as a dev site.
#
# Usage: bash vm-e064.sh prep
#        bash vm-e064.sh depth BUDGET_MIN [MAP_BUDGET_MIN]
#        bash vm-e064.sh runs BUDGET_MIN
#        bash vm-e064.sh semibin2 BUDGET_MIN
#        bash vm-e064.sh offline BUDGET_MIN [STEP ...]
#
# prep (job A; c3d-standard-8, 150 GB pd-balanced): `binbench prepare --site marine --upload
#   --mirror-reads` downloads CAMI's PUBLISSO tarballs four at a time, checks each against
#   CAMI's md5sums.txt while extracting, writes the multi-split dataset (contigs.fna.gz,
#   truth.tsv, prepare.json, setup/, mappings/) to binner/datasets/cami2-marine/ and
#   mirrors every sample's reads to binner/reads/marine/S<n>.fq.gz with a record.
#   Resumable: a dataset or read record already in the bucket is not made again.
# depth (job B1; c3d-highmem-16, 300 GB pd-balanced; C3D's regional quota is 24 vCPUs):
#   D039's depth step for every sample. The concatenation is indexed once (strobealign
#   0.20.0, -r 150). A timing slice (the first 1 M pairs of S0 at -M 200, all threads)
#   projects the mapping time from strobealign's own timing; above MAP_BUDGET_MIN (default
#   330) the job stops before mapping (exit 7). Then each sample's mirrored reads stream
#   through rapidgzip into `strobealign -t T --use-index -r 150 -p -U -N -1 --st 1.0 -M 200`
#   and `binner depth sample --separator C`, two samples at once with half the threads each
#   on 30 or more vCPUs, else one at a time with all of them (each process holds the
#   index, about 4.4 bytes per reference base: about 46 GB here); each
#   sample's classes, depth, logs and record go to binner/runs/E064/cami2-marine/samples/
#   (the record last: the done mark). `binner depth merge` makes depth-sam.tsv.gz, copied
#   to binner/datasets/cami2-marine/. Then SemiBin2's split-contig depth (`binbench prepare
#   --site marine --split-depth --upload`, reads from the mirror). Resumable after a Spot
#   preemption: samples and tables already in the bucket are skipped.
# runs (job B2; c3d-highmem-16, 300 GB pd-balanced): first v0 (`binbench run --depth
#   depth-sam.tsv.gz`, all vCPUs): `configs/e053.yaml` as E064-sam
#   (D032; the pool of every offline arm), then `configs/default.yaml` as E064-default
#   (D043). Then the offline steps below. Each run's folder and run-log line go to
#   binner/runs/E064/cami2-marine/<label>/ (the line last: the done mark); finished runs
#   are fetched, not run again.
# semibin2 (job B2b, on the other VM at the same time: c2d-highmem-16): SemiBin2
#   (`binbench baseline --tool semibin2 --threads 24`: its multi-sample steps, four samples
#   training at once with three threads each), then `binbench eval` (E064-semibin2, and its
#   pre-reclustering bins as E064-semibin2-prerecluster).
# offline (job B3, or the end of B2): truth-scored analyses on the logged runs, each step
#   logged and uploaded on its own; a failing step does not stop the others. Steps (all by
#   default): tools (E059's kmers and E062's seqtools, built with conda-forge's Rust),
#   kmers, taxonomy, oracle, s4, arms, ceiling, ceilall (perfect recruitment of any length),
#   r2, losses (marine), human (the loss
#   classes of the human sites' E063 runs, from binner/runs/E064/human/).
set -uo pipefail
MODE="${1:?usage: vm-e064.sh prep | depth BUDGET_MIN [MAP_BUDGET_MIN] | runs BUDGET_MIN | semibin2 BUDGET_MIN | offline BUDGET_MIN [STEP ...]}"
D="$BINNER_DATA"
B="$BINNER_BUCKET"
OUT="$B/binner/runs/E064"
mkdir -p "$D/logs"
stamp() { date -u +%FT%TZ; }
upload_logs() {
  for f in "$D"/logs/*.log; do
    [ -e "$f" ] || continue
    gcloud storage cp "$f" "$OUT/logs/$(basename "$f" .log)-$BINNER_JOB_ID.log" > /dev/null 2>&1
  done
}
fail() { echo "FAIL: $1"; upload_logs; exit "$2"; }
exists() { gcloud storage ls "$1" > /dev/null 2>&1; }
START=$(date +%s)

nproc; free -g; df -h "$D"
( while sleep 60; do
    echo "$(stamp) mem_used_mb=$(free -m | awk 'NR==2 {print $3}') disk_used=$(df -h "$D" | awk 'NR==2 {print $3}')"
  done ) > "$D/logs/memory.log" &
SAMPLER=$!

case "$MODE" in
  prep)
    pixi install --frozen -e prep > /dev/null || fail "pixi install prep" 2
    echo "[$(stamp)] prepare marine"
    pixi run -e prep binbench prepare --site marine --upload --mirror-reads \
      --parallel-samples 4 --threads "$(nproc)" 2>&1 | tee "$D/logs/prepare.log"
    rc=${PIPESTATUS[0]}
    [ "$rc" = 0 ] || fail "prepare (exit $rc)" 3
    [ -s "$D/cami2-marine/prepare.json" ] && python3 -c '
import json, sys
r = json.load(open(sys.argv[1]))
print({k: r[k] for k in ("contigs", "bp", "genomes", "depth_samples")})
for row in r["timings"]:
    print(row)
' "$D/cami2-marine/prepare.json"
    gcloud storage ls -l "$B/binner/reads/marine/" | tail -n 25
    ;;
  depth)
    BUDGET_MIN="${2:?budget minutes}"; MAP_BUDGET_MIN="${3:-330}"
    left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
    DS=cami2-marine; DSB="$B/binner/datasets/$DS"; W="$D/$DS/e064"; M=200; PAIRS_M=16.7
    T=$(nproc); if [ "$T" -ge 30 ]; then AT_ONCE=2; MT=$(( T / 2 )); else AT_ONCE=1; MT=$T; fi
    mkdir -p "$W"
    for env in default prep metabuli; do  # metabuli: rapidgzip
      pixi install --frozen -e "$env" > /dev/null || fail "pixi install $env" 2
    done
    SB="$PWD/.pixi/envs/prep/bin/strobealign"
    RG="$PWD/.pixi/envs/metabuli/bin/rapidgzip"
    BD="$PWD/.pixi/envs/default/bin/binner"
    "$SB" --version; "$BD" --version
    samples="S0 S1 S2 S3 S4 S5 S6 S7 S8 S9"
    if exists "$DSB/depth-sam.tsv.gz"; then
      echo "[$(stamp)] depth-sam.tsv.gz already in the bucket"
    else
      todo=""
      for s in $samples; do
        if exists "$OUT/$DS/samples/$s.json"; then
          gcloud storage cp "$OUT/$DS/samples/$s.depth.tsv.gz" "$W/" > /dev/null 2>&1 || fail "fetch $s" 4
        else
          todo="$todo $s"
        fi
      done
      if [ -n "$todo" ]; then
        echo "[$(stamp)] reference and index"
        gcloud storage cp "$DSB/contigs.fna.gz" "$D/$DS/" > /dev/null 2>&1 || fail "fetch contigs" 3
        gzip -dc "$D/$DS/contigs.fna.gz" > "$W/ref.fa" || fail "decompress" 3
        t0=$(date +%s)
        "$SB" -t "$T" -i -r 150 "$W/ref.fa" > "$D/logs/index.log" 2>&1 || fail "index" 3
        echo "index: $(( $(date +%s) - t0 )) s; $(tail -n 2 "$D/logs/memory.log" | head -n 1)"
        ls -l "$W"
      fi
      if [ -n "$todo" ] && ! exists "$OUT/$DS/slice/S0-M$M.json"; then
        echo "[$(stamp)] timing slice: the first 1 M pairs of S0"
        ( set +o pipefail
          gcloud storage cat -r 0-399999999 "$B/binner/reads/marine/S0.fq.gz" 2> /dev/null \
            | gzip -dc 2> /dev/null | head -n 8000000 > "$W/slice.fq" )
        t0=$(date +%s)
        "$SB" -t "$MT" --use-index -r 150 -p -U -N -1 --st 1.0 -M "$M" "$W/ref.fa" \
            "$W/slice.fq" 2> "$W/S0-M$M.map.log" \
          | "$BD" depth sample --name slice --separator C --out-prefix "$W/S0-M$M" --threads 8 \
            > /dev/null 2>&1
        sec=$(( $(date +%s) - t0 ))
        echo "slice: $(( $(wc -l < "$W/slice.fq") / 8 )) pairs in $sec s; $(tail -n 2 "$D/logs/memory.log" | head -n 1)"
        grep -h '^Mapping:' "$W/S0-M$M.map.log" | tr -s ' '
        gcloud storage cp "$W/S0-M$M.map.log" "$W/S0-M$M.json" "$OUT/$DS/slice/" > /dev/null 2>&1
        map_sec=$(awk '/^Mapping:/ {print $2}' "$W/S0-M$M.map.log")  # strobealign's own timing
        projected=$(python3 -c "print(round(${map_sec:-$sec} * $PAIRS_M * 10 / 60 / $AT_ONCE))")
        echo "projected mapping: $projected min for ten samples (budget $MAP_BUDGET_MIN)"
        rm -f "$W/slice.fq" "$W"/S0-M$M.*
        [ "$projected" -le "$MAP_BUDGET_MIN" ] || fail "projected mapping $projected min > $MAP_BUDGET_MIN" 7
      fi
      map_sample() {  # sample
        local s=$1 t0; t0=$(date +%s)
        gcloud storage cat "$B/binner/reads/marine/$s.fq.gz" 2> "$W/$s.cat.log" \
          | "$RG" -d -c -P 4 2> "$W/$s.rg.log" \
          | timeout 240m "$SB" -t "$MT" --use-index -r 150 -p -U -N -1 --st 1.0 -M "$M" "$W/ref.fa" - \
              2> "$W/$s.map.log" \
          | "$BD" depth sample --name "$s" --separator C --out-prefix "$W/$s" --threads 4 \
              > "$W/$s.depth.log" 2>&1
        local rc=("${PIPESTATUS[@]}")
        echo "[$(stamp)] $s: pipe ${rc[*]} after $(( $(date +%s) - t0 )) s; $(grep -h '^Mapping:' "$W/$s.map.log" | tr -s ' ')"
        [ "${rc[0]}" = 0 ] && [ "${rc[1]}" = 0 ] && [ "${rc[2]}" = 0 ] && [ "${rc[3]}" = 0 ] || return 1
        gcloud storage cp "$W/$s.classes.tsv.gz" "$W/$s.depth.tsv.gz" "$W/$s.map.log" \
          "$W/$s.depth.log" "$OUT/$DS/samples/" > /dev/null 2>&1 || return 1
        gcloud storage cp "$W/$s.json" "$OUT/$DS/samples/" > /dev/null 2>&1 || return 1  # done mark
        rm -f "$W/$s.classes.tsv.gz"
      }
      echo "[$(stamp)] mapping${todo:- (none left)} at -M $M"
      set -- $todo
      while [ $# -gt 0 ]; do
        [ "$(left)" -gt 60 ] || fail "no time left to map" 5
        a=$1; shift
        if [ $# -gt 0 ] && [ "$AT_ONCE" = 2 ]; then
          b=$1; shift
          map_sample "$a" & pa=$!
          map_sample "$b" & pb=$!
          wait $pa || fail "$a mapping" 5
          wait $pb || fail "$b mapping" 5
        else
          map_sample "$a" || fail "$a mapping" 5
        fi
        upload_logs
      done
      echo "[$(stamp)] table"
      files=""
      for s in $samples; do files="$files $W/$s.depth.tsv.gz"; done
      "$BD" depth merge --out "$D/$DS/depth-sam.tsv.gz" $files || fail "merge" 6
      gcloud storage cp "$D/$DS/depth-sam.tsv.gz" "$OUT/$DS/" > /dev/null 2>&1 || fail "upload" 6
      gcloud storage cp "$D/$DS/depth-sam.tsv.gz" "$DSB/" > /dev/null 2>&1 || fail "upload" 6
      sha256sum "$D/$DS/depth-sam.tsv.gz"
      rm -f "$W/ref.fa" "$W/ref.fa.r150.sti"
    fi
    if exists "$DSB/split_depth.json"; then
      echo "[$(stamp)] split depth already in the bucket"
    else
      [ "$(left)" -gt 45 ] || fail "no time left for the split depth" 8
      echo "[$(stamp)] split-contig depth for SemiBin2"
      timeout "$(( $(left) - 10 ))m" pixi run -e prep binbench prepare --site marine --split-depth \
        --upload --threads "$T" --parallel-samples 2 > "$D/logs/split-depth.log" 2>&1
      rc=$?
      tail -n 30 "$D/logs/split-depth.log"
      [ "$rc" = 0 ] || fail "split depth (exit $rc)" 8
    fi
    ;;
  runs|offline|semibin2)
    BUDGET_MIN="${2:?budget minutes}"; shift 2
    STEPS="${*:-tools kmers taxonomy oracle s4 arms ceiling ceilall r2 losses human}"
    left() { echo $(( BUDGET_MIN - ($(date +%s) - START) / 60 )); }
    DS=cami2-marine; DSB="$B/binner/datasets/$DS"; R="$OUT/$DS"
    export BINNER_RESULTS="$D/results" BINNER_RUNS="$D/runs"
    mkdir -p "$BINNER_RESULTS" "$BINNER_RUNS/cache" "$D/scratch" "$D/out"
    cp results/runs.jsonl "$BINNER_RESULTS/runs.jsonl"  # the human sites' records
    for link in scratch data; do  # E061-E063 read <repo>/scratch and <repo>/data
      if [ -e "$link" ] && [ ! -L "$link" ]; then  # an older job's folder on the boot disk: kept
        mv "$link" "$link.kept-$(date -u +%Y%m%d%H%M%S)" || fail "move <repo>/$link aside" 2
        echo "moved the boot disk's <repo>/$link aside"
      fi
    done
    ln -sfn "$D/scratch" scratch; ln -sfn "$D" data
    export PIXI_CACHE_DIR="$D/pixi-cache"  # downloads on the job disk; the boot disk is small
    df -h "$HOME" | tail -n 1
    envs="default"; [ "$MODE" = semibin2 ] && envs="default semibin2"
    for env in $envs; do pixi install --frozen -e "$env" > /dev/null || fail "pixi install $env" 2; done
    PY="$PWD/.pixi/envs/default/bin/python"
    MARINE=0  # the marine runs and depth are needed by the runs and by these steps only
    [ "$MODE" != offline ] && MARINE=1
    for st in oracle s4 arms ceiling ceilall r2 losses; do case " $STEPS " in *" $st "*) MARINE=1 ;; esac; done
    echo "[$(stamp)] inputs"
    mkdir -p "$D/$DS"
    files="contigs.fna.gz"; dirs="setup"
    [ "$MARINE" = 1 ] && files="$files truth.tsv prepare.json depth-sam.tsv.gz"
    [ "$MODE" = semibin2 ] && files="$files split_depth.json" && dirs="$dirs split_depth"
    for f in $files; do
      [ -s "$D/$DS/$f" ] || gcloud storage cp "$DSB/$f" "$D/$DS/" > /dev/null 2>&1 || fail "fetch $f" 3
    done
    for f in $dirs; do
      [ -d "$D/$DS/$f" ] || gcloud storage cp -r "$DSB/$f" "$D/$DS/" > /dev/null 2>&1 || fail "fetch $f" 3
    done
    gcloud storage cp "$B/binner/refs/semibin2-marker.hmm" "$D/" > /dev/null 2>&1 || fail "refs" 3
    pixi run binbench refs --from "$D/semibin2-marker.hmm" > /dev/null || fail "refs install" 3

    log_run() {  # label: copy its newest run-log line, the run's folder and caches to the bucket
      local label=$1 dest="$R/$1"
      python3 -c '
import json, sys
rows = [line for line in open(sys.argv[1]) if json.loads(line).get("label") == sys.argv[2]]
sys.stdout.write(rows[-1])' "$BINNER_RESULTS/runs.jsonl" "$label" > "$D/logs/$label.jsonl" || return 1
      local run_id; run_id=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$label.jsonl")
      gcloud storage cp -r "$BINNER_RUNS/$run_id" "$dest/" > /dev/null 2>&1 || return 1
      for f in "$BINNER_RUNS"/cache/markers-*.tsv; do
        [ -e "$f" ] && ! exists "$R/cache/$(basename "$f")" && gcloud storage cp "$f" "$R/cache/" > /dev/null 2>&1
      done
      gcloud storage cp "$D/logs/$label.jsonl" "$dest/run.jsonl" > /dev/null 2>&1 || return 1
      grep -o '"nc": [0-9]*' "$D/logs/$label.jsonl" | head -2 | tr '\n' ' '; echo "($label, $run_id)"
    }
    fetch_run() {  # label: a finished run's folder and line from the bucket
      local label=$1 dest="$R/$1"
      exists "$dest/run.jsonl" || return 1
      gcloud storage cp "$dest/run.jsonl" "$D/logs/$label.jsonl" > /dev/null 2>&1 || return 1
      local run_id; run_id=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$D/logs/$label.jsonl")
      gcloud storage cp -r "$dest/$run_id" "$BINNER_RUNS/" > /dev/null 2>&1 || return 1
      cat "$D/logs/$label.jsonl" >> "$BINNER_RESULTS/runs.jsonl"
      gcloud storage cp "$R/cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1
      echo "fetched $label ($run_id)"
    }
    v0_run() {  # label config threads
      local label=$1 config=$2 threads=$3
      fetch_run "$label" && return 0
      [ "$MODE" = runs ] || { echo "no logged $label run"; return 1; }
      echo "[$(stamp)] start $label ($config, $threads threads)"
      local before; before=$(wc -l < "$BINNER_RESULTS/runs.jsonl")
      timeout "$(( $(left) - 20 ))m" pixi run binbench run --dataset "$DS" --config "$config" \
        --depth "$D/$DS/depth-sam.tsv.gz" --label "$label" --threads "$threads" \
        > "$D/logs/run-$label.log" 2>&1
      local rc=$?
      echo "[$(stamp)] end $label exit $rc"
      [ "$rc" = 0 ] && [ "$(wc -l < "$BINNER_RESULTS/runs.jsonl")" -gt "$before" ] || return 1
      log_run "$label"
    }
    semibin2_lane() {
      local out="$D/out/semibin2"
      if exists "$R/semibin2/done"; then echo "SemiBin2 done before"; return 0; fi
      echo "[$(stamp)] start SemiBin2"
      timeout "$(( $(left) - 20 ))m" pixi run binbench baseline --tool semibin2 --dataset "$DS" \
        --out "$out" --threads 24 > "$D/logs/semibin2.log" 2>&1
      local rc=$?
      echo "[$(stamp)] end SemiBin2 exit $rc"
      [ "$rc" = 0 ] || return 1
      gcloud storage cp "$out/bins.tsv" "$out/bins_prerecluster.tsv" "$out/baseline.json" \
        "$R/semibin2/" > /dev/null 2>&1 || return 1
      for kind in "" _prerecluster; do
        pixi run binbench eval --dataset "$DS" --bins "$out/bins$kind.tsv" \
          --tool-meta "$out/baseline.json" --label "E064-semibin2${kind//_/-}" \
          > "$D/logs/eval-semibin2$kind.log" 2>&1 || return 1
        log_run "E064-semibin2${kind//_/-}" || return 1
      done
      echo done > "$D/out/done"; gcloud storage cp "$D/out/done" "$R/semibin2/done" > /dev/null 2>&1
    }

    if [ "$MODE" = runs ]; then
      # v0 first, alone: a marine run may peak near 75 GB (Oral's 30 GB, scaled by its
      # eligible contigs), too much beside SemiBin2 on 128 GB. SemiBin2 then runs beside
      # the lighter offline steps.
      v0_run E064-sam configs/e053.yaml "$(nproc)" || echo "FAIL: E064-sam"
      v0_run E064-default configs/default.yaml "$(nproc)" || echo "FAIL: E064-default"
    elif [ "$MODE" = semibin2 ]; then
      semibin2_lane || fail "SemiBin2" 5
      kill "$SAMPLER"; upload_logs; echo "== exit 0"; exit 0
    elif [ "$MARINE" = 1 ]; then
      fetch_run E064-sam || fail "no E064-sam run" 4
      fetch_run E064-default || fail "no E064-default run" 4
    fi
    upload_logs

    # --- offline steps (truth; experiments only) ---
    E59=experiments/E059-learned-representation; E62=experiments/E062-recruitment
    E63=experiments/E063-learned-recruiter; E64=experiments/E064-marine-dev-site
    HUMAN="cami2-gastrointestinal cami2-oral cami2-skin"
    lim() { timeout "$(( $(left) - 10 ))m" "$@"; }  # an external command, within the budget
    step() {  # name command...: run one step, log it, never stop the job
      local name=$1; shift
      case " $STEPS " in *" $name "*) ;; *) return 0 ;; esac
      [ "$(left)" -gt 15 ] || { echo "no time left for $name"; return 0; }
      echo "[$(stamp)] step $name"
      if declare -F "$1" > /dev/null; then  # a function here: its commands use `lim`
        "$@" > "$D/logs/step-$name.log" 2>&1
      else
        lim "$@" > "$D/logs/step-$name.log" 2>&1
      fi
      local rc=$?
      echo "[$(stamp)] step $name exit $rc"; tail -n 25 "$D/logs/step-$name.log"
      gcloud storage cp "$D/logs/step-$name.log" "$OUT/offline/$BINNER_JOB_ID/" > /dev/null 2>&1
      for f in $E64/*.json $E62/*marine*.json $E63/*marine*.json* $E64/*.tsv; do
        [ -e "$f" ] && gcloud storage cp "$f" "$OUT/offline/$BINNER_JOB_ID/$name/" > /dev/null 2>&1
      done
      return 0
    }
    build_tools() {
      local spec=(-s rust -s c-compiler -s binutils)
      for crate in "$E59/kmers:E059" "$E62/seqtools:E062"; do
        CARGO_HOME="$D/cargo" CARGO_TARGET_DIR="$D/scratch/${crate##*:}/target" pixi exec "${spec[@]}" -- bash -c '
          pick() { for t in "$@"; do command -v "$t" && return; done; ls "$CONDA_PREFIX"/bin/*-"$1" 2> /dev/null | head -1; }
          export CC="$(pick cc gcc)" AR="$(pick ar)"
          export CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER="$CC"  # rustc links with `cc`
          echo "CC=$CC AR=$AR"
          cargo build --release --locked --manifest-path "$1/Cargo.toml"' _ "${crate%%:*}" || return 1
      done
      ls -l "$D/scratch/E059/target/release/kmers" "$D/scratch/E062/target/release/seqtools"
    }
    kmer_caches() {
      for site in $DS $HUMAN; do
        mkdir -p "$D/$site"
        [ -s "$D/$site/contigs.fna.gz" ] || gcloud storage cp "$B/binner/datasets/$site/contigs.fna.gz" \
          "$D/$site/" > /dev/null 2>&1 || return 1
        mkdir -p "scratch/E059/$site" "scratch/E062/$site"
        [ -s "scratch/E059/$site/kmers.u32" ] || lim scratch/E059/target/release/kmers \
          "$D/$site/contigs.fna.gz" 1000 "scratch/E059/$site/kmers" || return 1
      done
      [ -s "scratch/E062/$DS/kmers500.u16" ] || lim scratch/E062/target/release/seqtools kmers \
        "$D/$DS/contigs.fna.gz" 500 1000 "scratch/E062/$DS/kmers500" || return 1
      ls -l scratch/E059/*/kmers.u32 scratch/E062/$DS/kmers500.u16
    }
    taxonomy() {
      mkdir -p "$D/cami2-taxonomy"
      gcloud storage cp "$OUT/human/genome-taxonomy.tsv" "$D/cami2-taxonomy/" > /dev/null 2>&1 || return 1
      "$PY" $E64/genomes.py "$D/$DS/setup" --taxonomy "$D/cami2-taxonomy/genome-taxonomy.tsv"
    }
    oracle() {
      # Perfect bins: every contig of a genome in that genome's bin (the harness splits by sample).
      awk -F'\t' 'NR > 1 && $2 != "" {print $1 "\t" $2}' "$D/$DS/truth.tsv" > "$D/out/oracle.tsv" || return 1
      fetch_run E064-oracle && return 0
      lim pixi run binbench eval --dataset "$DS" --bins "$D/out/oracle.tsv" --label E064-oracle || return 1
      log_run E064-oracle
    }
    arms() {
      lim "$PY" $E63/final63.py $DS frozen-d041 --fusion d0 --alpha-composition 0 || return 1
      lim "$PY" $E63/final63.py $DS frozen-nonlearned --fusion union --alpha-composition 0.05 || return 1
      lim "$PY" $E63/final63.py $DS frozen-learned --fusion union --alpha-composition 0 \
        --recruiter learned --learned-alpha 0.02 || return 1
    }
    r2() {
      pixi install --frozen -e ml > /dev/null || return 1  # PyTorch, only for this step
      local ML="$PWD/.pixi/envs/ml/bin/python"
      lim "$ML" $E63/r2x.py $DS fu:0.7:d2:0.3 || return 1
      lim "$ML" $E63/r2x.py $DS fu:0.7:d2:0.3 --linear || return 1
      lim "$PY" $E63/r2rules.py $DS fu_0.7_d2_0.3 --only gap/agree+typ/0.02 msp/none/0.1 || return 1
      lim "$PY" $E63/r2rules.py $DS fu_0.7_d2_0.3-linear --only gap/agree+typ/0.02 msp/none/0.1
    }
    ceilall() {
      lim "$PY" $E64/ceiling_all.py $DS E064-default || return 1
      lim "$PY" $E64/ceiling_all.py $DS E064-sam
    }
    losses() {
      lim "$PY" $E64/losses.py $DS E064-default --genomes $E64/marine-genomes.tsv || return 1
      lim "$PY" $E64/losses.py $DS E064-sam --genomes $E64/marine-genomes.tsv
    }
    human() {
      gcloud storage cp -r "$OUT/human/runs/*" "$BINNER_RUNS/" > /dev/null 2>&1 || return 1
      gcloud storage cp "$OUT/human/cache/*" "$BINNER_RUNS/cache/" > /dev/null 2>&1 || return 1
      for site in $HUMAN; do
        mkdir -p "$D/$site"
        for f in truth.tsv depth-sam.tsv.gz; do
          [ -s "$D/$site/$f" ] || gcloud storage cp "$B/binner/datasets/$site/$f" "$D/$site/" \
            > /dev/null 2>&1 || return 1
        done
        mkdir -p scratch/E060/gi; ln -sfn "$D/cami2-gastrointestinal/depth-sam.tsv.gz" scratch/E060/gi/
        lim "$PY" $E64/losses.py "$site" E063-learned || return 1
      done
    }
    step tools build_tools
    step kmers kmer_caches
    step taxonomy taxonomy
    step oracle oracle
    step s4 "$PY" $E62/s4_bins.py $DS
    step arms arms
    step ceiling "$PY" $E62/ceiling.py $DS
    step ceilall ceilall
    step r2 r2
    step losses losses
    step human human
    ;;
  *) fail "unknown mode $MODE" 2 ;;
esac
kill "$SAMPLER"
upload_logs
echo "== exit 0"
