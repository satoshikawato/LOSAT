#!/bin/bash
set -euo pipefail
bench() {
    python3 scripts/adaptive/bench.py adaptive-tools/losat adaptive-tools/adaptive_probe results "$@"
}
case "$1" in
parity)
    extra=()
    archive=ncbi-blast-2.17.0+-x64-linux.tar.gz
    if curl --max-time 120 -fLsS "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/$archive" -o "$archive" &&
        echo "3888112d8207831aa47371d93583c601f058f88b5db22dc782438b039a3a411b  $archive" | sha256sum -c -; then
        tar -xzf "$archive" ncbi-blast-2.17.0+/bin/blastp
        extra=(--blastp ncbi-blast-2.17.0+/bin/blastp)
    fi
    for s in smoke tie real normal mix long low dup sparse dense; do bench "$s" "${extra[@]}"; done
    bench short --modes single,batch,reuse,q32,q128,q512,A,B,C,D "${extra[@]}"
    bench budget --modes batch,C40,C64,C128,C256,C512,C1024,C2048
    ;;
scale)
    bench bigger --modes batch,q32,q128,q512,A,B,C
    bench large --modes batch,q128,q512,A,B,C,D,C64
    bench huge --modes batch,q128,A,C
    ;;
stress)
    for s in stream1 stream10 stream; do bench "$s" --modes batch,S; done
    bench switch --modes batch,q128,q512,A,B,C
    bench core --modes batch,q128,q512,A,B,C
    bench ten --modes batch,C
    ;;
*) exit 2 ;;
esac
