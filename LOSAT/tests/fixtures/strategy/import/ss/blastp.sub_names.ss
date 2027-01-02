Blast4-request ::= {
  body queue-search {
    program "blastp",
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
        name "MaskAtHash",
        value boolean FALSE
      },
      {
        name "SegFiltering",
        value boolean FALSE
      },
      {
        name "WordThreshold",
        value integer 11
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
        name "UngappedMode",
        value boolean FALSE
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
