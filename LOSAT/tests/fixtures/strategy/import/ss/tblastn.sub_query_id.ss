Blast4-request ::= {
  body queue-search {
    program "tblastn",
    service "plain",
    queries bioseq-set {
      seq-set {
        seq {
          id {
            local str "q1"
          },
          descr {
            user {
              type str "CFastaReader",
              data {
                {
                  label str "DefLine",
                  data str ">q1 query one"
                }
              }
            },
            title "query one"
          },
          inst {
            repr raw,
            mol aa,
            length 80,
            seq-data ncbieaa "MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKV
LMKYEFSSDIHPWICWIPKEQQTPGWWKTDTL"
          }
        }
      }
    },
    subject sequences {
      {
        id {
          local str "Query_1"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">Query_1 subject alpha"
              }
            }
          },
          title "subject alpha"
        },
        inst {
          repr raw,
          mol na,
          length 192,
          seq-data ncbi2na 'BDE027BFD9EF6DB02F3A38D600D6E3AD63A7BCE02BEA0071E7
A5A704EDFA02F78E03183DDF78CD4D6E8DE7A356020492'H
        }
      },
      {
        id {
          swissprot {
            accession "P12345"
          }
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">P12345 subject beta"
              }
            }
          },
          title "subject beta"
        },
        inst {
          repr raw,
          mol na,
          length 240,
          seq-data ncbi2na '3BA3A04F7BDE027BFD9EF6DB02F3A38D600D6E3AD63A7BCE02
BEA0071E7A9E704EDFA02F78E03183DDF78CD4D6E8DE7A356020492156AFAE8016315E'H
        }
      }
    },
    algorithm-options {
      {
        name "EvalueThreshold",
        value cutoff e-value { 1, 10, 1 }
      },
      {
        name "DbGeneticCode",
        value integer 1
      },
      {
        name "UngappedMode",
        value boolean FALSE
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
        name "HitlistSize",
        value integer 500
      },
      {
        name "CompositionBasedStats",
        value integer 2
      },
      {
        name "SmithWatermanMode",
        value boolean FALSE
      }
    }
  }
}
