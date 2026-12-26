# Source in a validation job, never during a build.
set -euo pipefail
archive=ncbi-blast-2.17.0+-x64-linux.tar.gz
curl --retry 3 --max-time 180 -fLsS "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/$archive" -o "$archive"
echo "3888112d8207831aa47371d93583c601f058f88b5db22dc782438b039a3a411b  $archive" | sha256sum -c -
tar -xzf "$archive" ncbi-blast-2.17.0+/bin/{blastp,makeblastdb}
export PATH="$PWD/ncbi-blast-2.17.0+/bin:$PATH"
mkdir -p results
{
blastp -version
makeblastdb -version
python3 --version
sha256sum bin/* "$(which blastp)" "$(which makeblastdb)"
} | tee results/versions.txt
