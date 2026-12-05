Blast4-request ::= {
  body queue-search {
    program "tblastx",
    service "plain",
    queries bioseq-set {
      seq-set {
        seq {
          id {
            local str "Query_1"
          },
          descr {
            user {
              type str "CFastaReader",
              data {
                {
                  label str "DefLine",
                  data str ">q1 query 1"
                }
              }
            },
            title "q1 query 1"
          },
          inst {
            repr raw,
            mol na,
            length 300,
            seq-data ncbi2na 'DEAE8E8E839AA793D1179F530BF00B23690DFC349038E4CE
B933A0B3A60380CEC055F74F0DF175EC8F00B1E8EC8C5473B61DD200CB9C24820E454910EF10FF
72C5A2FCC52A5733004CE894'H
          }
        },
        seq {
          id {
            local str "Query_2"
          },
          descr {
            user {
              type str "CFastaReader",
              data {
                {
                  label str "DefLine",
                  data str ">q2 query 2"
                }
              }
            },
            title "q2 query 2"
          },
          inst {
            repr raw,
            mol na,
            length 300,
            seq-data ncbi2na '84D55760EC5A38BE9242B1593D3FFF391A96191BD0FA354F
18626DC6E4E0E8DE911A0243C401C1EE82615A390C2FA4AC17A0684CE4A42398CA1907390D24D0
488E7BE85E9914E9B9CD3FE5'H
          }
        },
        seq {
          id {
            local str "Query_3"
          },
          descr {
            user {
              type str "CFastaReader",
              data {
                {
                  label str "DefLine",
                  data str ">q3 query 3"
                }
              }
            },
            title "q3 query 3"
          },
          inst {
            repr raw,
            mol na,
            length 300,
            seq-data ncbi2na '84338AEAA32260E897FFD45FEF1CF74ECEC4475413CDDBA3
86D06060E0FE2E2600E613A541014F99B78FE6D49C07F1235A7D098C53A026D04CD2852DF54C76
67DE8E550D601044BF344DFC'H
          }
        },
        seq {
          id {
            local str "Query_4"
          },
          descr {
            user {
              type str "CFastaReader",
              data {
                {
                  label str "DefLine",
                  data str ">q4 query 4"
                }
              }
            },
            title "q4 query 4"
          },
          inst {
            repr raw,
            mol na,
            length 300,
            seq-data ncbi2na 'E7B8BAEC680EE618E74060BA57A87938807B59D4D1F25D2B
0027C0E8B1D702E39D8870ACD649A12238FB44E58782B38804F6D7C6441325A331616B535C34D6
EA1E77EFF5C0986CE700113A'H
          }
        }
      }
    },
    subject database "tests/db_search/x72tx/fx",
    algorithm-options {
      {
        name "EvalueThreshold",
        value cutoff e-value { 1, 10, -40 }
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
