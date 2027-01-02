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
                  data str ">q1 query one
 MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLM"
                }
              }
            },
            title "query one MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLM"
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
          local str "Subject_1"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">s1:5-60 subject alpha
 MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLM"
              }
            }
          },
          title "subject alpha
 MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLM"
        },
        inst {
          repr raw,
          mol aa,
          length 80,
          seq-data ncbieaa "MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLM
KYEFSSDIHPWICWIPKEQQTPGWWKTDTL",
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
                    local str "s1"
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
      },
      {
        id {
          genbank {
            accession "AB000001",
            version 1
          }
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">gb|AB000001.1| subject beta"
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
          local str "s3"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">s3 subject gamma
 MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLM"
              }
            }
          },
          title "subject gamma
 MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLM"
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
          local str "Subject_4"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">Subject_4 subject delta"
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
CWIPKEQQTPGWWKTDTL"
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
