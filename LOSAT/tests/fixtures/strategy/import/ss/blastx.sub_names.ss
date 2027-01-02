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
            length 240,
            seq-data ncbi2na '3BA3A04F7BDE027BFD9EF6DB02F3A38D600D6E3AD63A7BCE
02BEA0071E7A5A704EDFA02F78E03183DDF78CD4D6E8DE7A356020492156AFAE8016315E'H
          }
        }
      }
    },
    subject sequences {
      {
        id {
          local str "Hsap|TP53"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">Hsap|TP53 subject alpha"
              }
            }
          },
          title "subject alpha"
        },
        inst {
          repr raw,
          mol aa,
          length 80,
          seq-data ncbieaa "MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLM
KYEFSSDIHPWICWIPKEQQTPGWWKTDTL"
        }
      },
      {
        id {
          pdb {
            mol "1ABC"
          }
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">pdb|1ABC| subject beta"
              }
            }
          },
          title "subject beta"
        },
        inst {
          repr raw,
          mol aa,
          length 70,
          seq-data ncbieaa "MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLM
KYEFSSDIHPWICWIPKEQQ"
        }
      },
      {
        id {
          local str "s1"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">s1 Prot\351ine A->B subject"
              }
            }
          },
          title "Prot#ine A->B subject"
        },
        inst {
          repr raw,
          mol aa,
          length 64,
          seq-data ncbieaa "VLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSS
DIHPWICWIPKEQQ"
        }
      },
      {
        id {
          local str "Subject_1"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">s4:5-60 subject delta"
              }
            }
          },
          title "subject delta"
        },
        inst {
          repr raw,
          mol aa,
          length 68,
          seq-data ncbieaa "AVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPWI
CWIPKEQQTPGWWKTDTL",
          hist {
            assembly {
              {
                type partial,
                dim 2,
                segs denseg {
                  dim 2,
                  numseg 1,
                  ids {
                    local str "Subject_1",
                    local str "s4"
                  },
                  starts {
                    0,
                    4
                  },
                  lens {
                    56
                  }
                }
              }
            }
          }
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
