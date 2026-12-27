Blast4-request ::= {
  body queue-search {
    program "tblastx",
    service "plain",
    queries bioseq-set {
      seq-set {
        seq {
          id {
            local str "rep"
          },
          descr {
            user {
              type str "CFastaReader",
              data {
                {
                  label str "DefLine",
                  data str ">lcl|rep reporter"
                }
              }
            },
            title "reporter"
          },
          inst {
            repr raw,
            mol na,
            length 300,
            seq-data ncbi2na '7EDD42C54FCB21036F53450F67AFBE073185AA44791D2F54
FC8A35C972719BF9934A7B54C4D09AF55D03CD6876B0A9262C0CFF10C6FDFB4379E7FB19B44BC7
698295B7FF9E14A03F449E25'H
          }
        },
        seq {
          id {
            genbank {
              accession "AAQ00004",
              version 1
            }
          },
          descr {
            user {
              type str "CFastaReader",
              data {
                {
                  label str "DefLine",
                  data str ">gb|AAQ00004.1| shorter"
                }
              }
            },
            title "shorter"
          },
          inst {
            repr raw,
            mol na,
            length 330,
            seq-data ncbi2na '7EDD42C54FCB21036F53450F67AFBE073185AA44791D2F54
FC8A35C972719BF9934A7B54C4D09AF55D03CD6876B0A9262C0CFF10C6FDFB4379E7FB19B44BC7
698295B7FF9E14A03F449E25C9F5C0D4FE66A010'H
          }
        }
      }
    },
    subject database "tests/db_search/qlo/sn_sevd",
    algorithm-options {
      {
        name "EvalueThreshold",
        value cutoff e-value { 1, 10, -10 }
      },
      {
        name "MaxHspsPerSubject",
        value integer 1
      },
      {
        name "LongestIntronLength",
        value integer 0
      },
      {
        name "MaskAtHash",
        value boolean FALSE
      },
      {
        name "SegFilteringWindow",
        value integer 12
      },
      {
        name "SegFilteringLocut",
        value real { 22, 10, -1 }
      },
      {
        name "SegFilteringHicut",
        value real { 25, 10, -1 }
      },
      {
        name "WordThreshold",
        value integer 13
      },
      {
        name "WindowSize",
        value integer 40
      },
      {
        name "QueryGeneticCode",
        value integer 1
      },
      {
        name "DbGeneticCode",
        value integer 1
      },
      {
        name "HitlistSize",
        value integer 500
      }
    }
  }
}
