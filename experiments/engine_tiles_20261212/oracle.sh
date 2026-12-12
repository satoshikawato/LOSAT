#!/usr/bin/env bash
# Install the pinned comparison oracle into the ephemeral runner only.
set -euo pipefail
cd "$RUNNER_TEMP"
base="https://ftp.ncbi.nlm.nih.gov/blast/executables/blast%2B/2.17.0/ncbi-blast-2.17.0%2B-x64-linux.tar.gz"
if [[ ! -s ncbi.tar.gz ]]; then
  curl -fsSL --retry 2 --max-time 260 "$base" -o ncbi.tar.gz
fi
echo "3888112d8207831aa47371d93583c601f058f88b5db22dc782438b039a3a411b  ncbi.tar.gz" | sha256sum -c -
tar xzf ncbi.tar.gz ncbi-blast-2.17.0+/bin
cd ncbi-blast-2.17.0+/bin
sha256sum -c <<'HASH'
5ce267c04e4988c265357bfbedc64e809545b6fcfae7ff6775266fabbee8ba0e  blastp
0dac09bed17043dfdf93ad71d50e6e177f273d5311897b9e653e45142bb3ef80  blastx
fea14b77d4452a524a003196824f414812126bd3fb64d950feec8bacccf4976c  tblastn
583e5d60bbd444ac455d20e0956c5aa0aeef675da8daee8204d8f9376ddb8804  tblastx
c1ffdcf6f15d1d8d75377cc9f37afa42bc9fa06678903bad77c2641e60778fce  makeblastdb
HASH
sha256sum blast{n,p,x} tblast{n,x} psiblast deltablast rpsblast rpstblastn make{blast,profile}db
./blastn -version
echo "$PWD" >> "$GITHUB_PATH"
