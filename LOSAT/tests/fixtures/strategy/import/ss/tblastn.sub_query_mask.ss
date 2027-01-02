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
            length 103,
            seq-data ncbieaa "MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKV
LMSSPSSSSSPPSSSPSSSSSSPSSKYEFSSDIHPWICWIPKEQQTPGWWKTDTL"
          }
        },
        seq {
          id {
            local str "q2"
          },
          descr {
            user {
              type str "CFastaReader",
              data {
                {
                  label str "DefLine",
                  data str ">q2 query two"
                }
              }
            },
            title "query two"
          },
          inst {
            repr raw,
            mol aa,
            length 83,
            seq-data ncbieaa "DPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPWICWIPKE
QQTPGWWKTDTLSSPSSSSSPPSSSPSSSSSSPSS"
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
          length 294,
          seq-data ncbi2na 'DEF7809EFF67BDB6C0BCE8E358035B8EB58E9EF380AFA801C7
9E969C13B7E80BDE3B7DD6DF7DF7DD65B7DF75B7DF7DF7DD6DF703183DDF78CD4D6E8DE7A35602
0492156AFAE8016315E0'H
        }
      },
      {
        id {
          local str "Query_2"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">Query_2 subject beta"
              }
            }
          },
          title "subject beta"
        },
        inst {
          repr raw,
          mol na,
          length 339,
          seq-data ncbi2na 'BFD9EF6DB02F3A38D600D6E3AD63A7BCE02BEA0071E7A5A704
EDFA02F78E03183DDF78CD4D6E8DE7A356020492156AFAE8016315EDF75B7DF7DF7596DF7DD6DF
7DF7DF75B7DCEE8E813DEF7809EFF67BDB6C0BCE8C'H
        }
      },
      {
        id {
          local str "s3"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">s3 subject gamma"
              }
            }
          },
          title "subject gamma"
        },
        inst {
          repr raw,
          mol na,
          length 294,
          seq-data ncbi2na '3BA3A04F7BDE027BFD9EF6DB02F3A38D600D6E3AD63A7BCE02
BEA0071E7A5A704EDF7DD6DF7DF7DD65B7DF75B7DF7DF7DD6DF703183DDF78CD4D6E8DE7A35602
0492156AFAE8016315E0'H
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
        name "SegFiltering",
        value boolean TRUE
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
