// NCBI BLAST+ 2.17.0's CSeq_id::IdentifyAccession of each line of its input: the answers of ncbi_answers.tsv.
// It is a comparison oracle only; nothing of LOSAT builds or runs it. In the c++ directory of a built
// ncbi-blast-2.17.0+-src:
//   g++ -std=gnu++17 -O1 -D_REENTRANT -D_MT -DNDEBUG -Iinclude -IReleaseMT/inc identify_accession.cpp \
//     -LReleaseMT/lib -Wl,--start-group -lseq -lseqcode -lsequtil -lpub -lmedline -lbiblio -lgeneral \
//     -lxser -lxutil -lxncbi -Wl,--end-group -lpthread -ldl -lm -o identify_accession
//   ./identify_accession < accessions
#include <ncbi_pch.hpp>
#include <corelib/ncbistd.hpp>
#include <corelib/ncbidiag.hpp>
#include <objects/seqloc/Seq_id.hpp>

#include <cstdio>
#include <iostream>
#include <string>

USING_NCBI_SCOPE;
USING_SCOPE(objects);

int main() {
    SetDiagPostLevel(eDiag_Error);
    std::string line;
    while (std::getline(std::cin, line)) {
        const auto value = CSeq_id::IdentifyAccession(line, CSeq_id::fParse_AnyRaw);
        std::printf("%s\t%08x\n", line.c_str(), static_cast<unsigned>(value));
    }
}
