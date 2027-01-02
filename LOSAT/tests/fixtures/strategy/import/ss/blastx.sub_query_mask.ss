Blast4-request ::= {
  body queue-search {
    program "blastx",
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
            mol na,
            length 309,
            seq-data ncbi2na '3BA3A04F7BDE027BFD9EF6DB02F3A38D600D6E3AD63A7BCE
02BEA0071E7A5A704EDFA02F78EDF75B7DF7DF7596DF7DD6DF7DF7DF75B7DC0C60F77DE33535BA
379E8D5808124855ABEBA0058C5780'H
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
            mol na,
            length 249,
            seq-data ncbi2na '8D600D6E3AD63A7BCE02BEA0071E7A5A704EDFA02F78E031
83DDF78CD4D6E8DE7A356020492156AFAE8016315EDF75B7DF7DF7596DF7DD6DF7DF7DF75B7DC0
'H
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
          mol aa,
          length 98,
          seq-data ncbieaa "SVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMSSPSS
SSSPPSSSPSSSSSSPSSKYEFSSDIHPWICWIPKEQQTPGWWKTDTL"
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
          mol aa,
          length 113,
          seq-data ncbieaa "VFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHP
WICWIPKEQQTPGWWKTDTLSSPSSSSSPPSSSPSSSSSSPSSMWMEHSVLKAVFAVRRKVMD"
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
          mol aa,
          length 98,
          seq-data ncbieaa "MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSSSPSS
SSSPPSSSPSSSSSSPSSKYEFSSDIHPWICWIPKEQQTPGWWKTDTL"
        }
      }
    },
    algorithm-options {
      {
        name "EvalueThreshold",
        value cutoff e-value { 1, 10, 1 }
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
        value integer 12
      },
      {
        name "WindowSize",
        value integer 40
      },
      {
        name "UngappedMode",
        value boolean FALSE
      },
      {
        name "QueryGeneticCode",
        value integer 1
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
