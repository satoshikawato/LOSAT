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
        name "MaskAtHash",
        value boolean FALSE
      },
      {
        name "SegFiltering",
        value boolean TRUE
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
