#!/usr/bin/env bash
# Run in a new directory on 38. No source, weights or network access inside DIA-NN.
set -euo pipefail
umask 077
cd /scratch/wolski/librarybilder
[[ "$(hostname -s)" = fgcz-r-038 && "$(id -un)" = wolski ]]
run=$(mktemp -d "$PWD/diann-precursors.XXXXXXXX")
echo "$run"
cd "$run"
image=$(docker image inspect -f '{{.Id}}' diann:2.7.0)
printf '%s\n' "$image" > image.txt
cat > input.fasta <<'FASTA'
>sp|TEST01|TEST1_HUMAN Synthetic peptide panel GN=TEST1
MPEPTMDEKPEPTCSYRACDEFGHIKLMAWTDVESK
>sp|TEST02|TEST2_YEAST Synthetic peptide panel GN=TEST2
MACDMPEPTKADYSEGQRIYAMDFWKTPEPTIDEK
FASTA
sha256sum input.fasta > input.sha256
run_diann() {
    docker run --rm --init --pull=never --network none --read-only --cap-drop ALL \
       --security-opt no-new-privileges --user "$(id -u):$(id -g)" --cpus=4 --memory=12g \
       --tmpfs /tmp:rw,size=2g --volume "$PWD:/work" --workdir /work "$image" "$@" --threads 4
}
panel() {
    local name=$1
    shift
    mkdir "$name"
    cp input.fasta "$name/"
    (
        cd "$name"
        args=(--fasta /work/input.fasta --fasta-search --gen-spec-lib --predictor
          --min-pep-len 7 --max-pep-len 30 --min-pr-charge 2 --max-pr-charge 3
          --min-pr-mz 300 --max-pr-mz 1800 --unimod4 --var-mods 1 "$@"
          --out-lib /work/lib --out /work/report.parquet)
        printf '%s\n' "${args[@]}" > arguments.txt
        run_diann "${args[@]}" > predict.log 2>&1
        grep -q 'DIA-NN 2.7.0' predict.log
        test -s lib.predicted.speclib
        run_diann --lib /work/lib.predicted.speclib --gen-spec-lib --out-lib /work/lib.parquet > export.log 2>&1
        test -s lib.parquet
        if grep -Ei 'ERROR:|unknown command|unrecognised|unrecognized|could not' predict.log export.log; then exit 1;fi
        sha256sum lib.parquet > library.sha256
        grep -E 'precursors generated' predict.log
    )
}
ox=(--var-mod 'UniMod:35,15.994915,M')
panel trypsin --cut 'K*,R*,!*P' --missed-cleavages 1 --met-excision "${ox[@]}"
panel trypsin_p --cut 'K*,R*' --missed-cleavages 2 --met-excision "${ox[@]}"
panel lys_n --cut '*K' --missed-cleavages 1 "${ox[@]}"
panel asp_n --cut '*D' --missed-cleavages 0 "${ox[@]}"
panel phospho --cut 'K*,R*' --missed-cleavages 1 --var-mod 'UniMod:21,79.966331,STY'
panel acetyl --cut 'K*,R*' --missed-cleavages 1 --met-excision --var-mod 'UniMod:1,42.010565,*n'
panel nonspecific --cut '**' --missed-cleavages 100 "${ox[@]}"
panel semi --cut 'K*,R*' --missed-cleavages 1 --semi "${ox[@]}"
