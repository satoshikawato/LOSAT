Blast4-request ::= {
  body queue-search {
    program "blastn",
    service "megablast",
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
                  data str ">q1 query"
                }
              }
            },
            title "query"
          },
          inst {
            repr raw,
            mol na,
            length 70,
            seq-data ncbi2na '1BE429F1636368D4E42F5A0F6363E4B1B270'H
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
                data str ">sr:5-60\tsr:5-60"
              }
            }
          },
          title "sr:5-60"
        },
        inst {
          repr raw,
          mol na,
          length 70,
          seq-data ncbi2na '1BE429F1636368D4E42F5A0F6363E4B1B270'H,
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
                    local str "sr"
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
        value boolean TRUE
      },
      {
        name "UngappedMode",
        value boolean FALSE
      },
      {
        name "HitlistSize",
        value integer 500
      }
    }
  }
}
