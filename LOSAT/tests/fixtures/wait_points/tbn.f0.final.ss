Blast4-request ::= {
  body queue-search {
    program "tblastn",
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
                  data str ">a1 sp1 protein"
                }
              }
            },
            title "a1 sp1 protein"
          },
          inst {
            repr raw,
            mol aa,
            length 120,
            seq-data ncbieaa "MWMEHSVLKAVFAVRRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKV
LMKYEFSSDIHPWICWIPKEQQTPGWWKTDTLHMAEMGLWMHKYPKCMCVMVRYTDQSLRHWEINTDANFEK"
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
                data str ">b1 sp1 plus"
              }
            }
          },
          title "b1 sp1 plus"
        },
        inst {
          repr raw,
          mol na,
          length 114,
          seq-data ncbi2na '3BA3A04C9B9C0A4B7F9AF6180AF3A38D400D2A3A17393B0E02
8EA20730'H
        }
      },
      {
        id {
          local str "Subject_2"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b2 sp2 minus"
              }
            }
          },
          title "b2 sp2 minus"
        },
        inst {
          repr raw,
          mol na,
          length 105,
          seq-data ncbi2na '024307F5445F4C1A53EA5B560FFAADB53C5FDF0F90FAD51F4A
1A00'H
        }
      },
      {
        id {
          local str "Subject_3"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b3 no hits"
              }
            }
          },
          title "b3 no hits"
        },
        inst {
          repr raw,
          mol na,
          length 90,
          seq-data ncbi2na '4D461739A0319F9E5823AABAEF092419CEC5894002ED80'H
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
                data str ">b4 sp1 minus"
              }
            }
          },
          title "b4 sp1 minus"
        },
        inst {
          repr raw,
          mol na,
          length 120,
          seq-data ncbi2na '8AB34B7D4515ABBFBE75FEB35248D46AECED9E703D31F4D007
F5184EF26A'H
        }
      },
      {
        id {
          local str "Subject_5"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b5 sp2 plus"
              }
            }
          },
          title "b5 sp2 plus"
        },
        inst {
          repr raw,
          mol na,
          length 120,
          seq-data ncbi2na 'ACC455EC343A1FBE8C534C4E9ED5EAEB95448C5793B4B80EA9
EE8E4FB894'H
        }
      },
      {
        id {
          local str "Subject_6"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b6 sp1 plus"
              }
            }
          },
          title "b6 sp1 plus"
        },
        inst {
          repr raw,
          mol na,
          length 120,
          seq-data ncbi2na '116A7AE821E315F44E9A03AB7FA393033540ECEE6D3AD67312
34B775A4FA'H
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
Blast4-request ::= {
  body queue-search {
    program "tblastn",
    service "plain",
    queries bioseq-set {
      seq-set {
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
                  data str ">a2 sp2 protein"
                }
              }
            },
            title "a2 sp2 protein"
          },
          inst {
            repr raw,
            mol aa,
            length 120,
            seq-data ncbieaa "YWMEHSVLKADQLQLRKVMDDPKIRDGPMAVMKVWESYCFILHSIANM
SAHVLMKYEFQSGIHPCNQWTCWIPKYMAVPGWCPTDTLHVSEMGLWMHCEPMCHMVRETTHALRHWKINEI"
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
                data str ">b1 sp1 plus"
              }
            }
          },
          title "b1 sp1 plus"
        },
        inst {
          repr raw,
          mol na,
          length 114,
          seq-data ncbi2na '3BA3A04C9B9C0A4B7F9AF6180AF3A38D400D2A3A17393B0E02
8EA20730'H
        }
      },
      {
        id {
          local str "Subject_2"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b2 sp2 minus"
              }
            }
          },
          title "b2 sp2 minus"
        },
        inst {
          repr raw,
          mol na,
          length 105,
          seq-data ncbi2na '024307F5445F4C1A53EA5B560FFAADB53C5FDF0F90FAD51F4A
1A00'H
        }
      },
      {
        id {
          local str "Subject_3"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b3 no hits"
              }
            }
          },
          title "b3 no hits"
        },
        inst {
          repr raw,
          mol na,
          length 90,
          seq-data ncbi2na '4D461739A0319F9E5823AABAEF092419CEC5894002ED80'H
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
                data str ">b4 sp1 minus"
              }
            }
          },
          title "b4 sp1 minus"
        },
        inst {
          repr raw,
          mol na,
          length 120,
          seq-data ncbi2na '8AB34B7D4515ABBFBE75FEB35248D46AECED9E703D31F4D007
F5184EF26A'H
        }
      },
      {
        id {
          local str "Subject_5"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b5 sp2 plus"
              }
            }
          },
          title "b5 sp2 plus"
        },
        inst {
          repr raw,
          mol na,
          length 120,
          seq-data ncbi2na 'ACC455EC343A1FBE8C534C4E9ED5EAEB95448C5793B4B80EA9
EE8E4FB894'H
        }
      },
      {
        id {
          local str "Subject_6"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b6 sp1 plus"
              }
            }
          },
          title "b6 sp1 plus"
        },
        inst {
          repr raw,
          mol na,
          length 120,
          seq-data ncbi2na '116A7AE821E315F44E9A03AB7FA393033540ECEE6D3AD67312
34B775A4FA'H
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
      },
      {
        name "EffectiveSearchSpace",
        value big-integer 13965
      }
    }
  }
}
Blast4-request ::= {
  body queue-search {
    program "tblastn",
    service "plain",
    queries bioseq-set {
      seq-set {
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
                  data str ">a3 no hits"
                }
              }
            },
            title "a3 no hits"
          },
          inst {
            repr raw,
            mol aa,
            length 23,
            seq-data ncbieaa "PRTEINSEQWAYFLDGHKCVNMQ"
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
                data str ">b1 sp1 plus"
              }
            }
          },
          title "b1 sp1 plus"
        },
        inst {
          repr raw,
          mol na,
          length 114,
          seq-data ncbi2na '3BA3A04C9B9C0A4B7F9AF6180AF3A38D400D2A3A17393B0E02
8EA20730'H
        }
      },
      {
        id {
          local str "Subject_2"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b2 sp2 minus"
              }
            }
          },
          title "b2 sp2 minus"
        },
        inst {
          repr raw,
          mol na,
          length 105,
          seq-data ncbi2na '024307F5445F4C1A53EA5B560FFAADB53C5FDF0F90FAD51F4A
1A00'H
        }
      },
      {
        id {
          local str "Subject_3"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b3 no hits"
              }
            }
          },
          title "b3 no hits"
        },
        inst {
          repr raw,
          mol na,
          length 90,
          seq-data ncbi2na '4D461739A0319F9E5823AABAEF092419CEC5894002ED80'H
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
                data str ">b4 sp1 minus"
              }
            }
          },
          title "b4 sp1 minus"
        },
        inst {
          repr raw,
          mol na,
          length 120,
          seq-data ncbi2na '8AB34B7D4515ABBFBE75FEB35248D46AECED9E703D31F4D007
F5184EF26A'H
        }
      },
      {
        id {
          local str "Subject_5"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b5 sp2 plus"
              }
            }
          },
          title "b5 sp2 plus"
        },
        inst {
          repr raw,
          mol na,
          length 120,
          seq-data ncbi2na 'ACC455EC343A1FBE8C534C4E9ED5EAEB95448C5793B4B80EA9
EE8E4FB894'H
        }
      },
      {
        id {
          local str "Subject_6"
        },
        descr {
          user {
            type str "CFastaReader",
            data {
              {
                label str "DefLine",
                data str ">b6 sp1 plus"
              }
            }
          },
          title "b6 sp1 plus"
        },
        inst {
          repr raw,
          mol na,
          length 120,
          seq-data ncbi2na '116A7AE821E315F44E9A03AB7FA393033540ECEE6D3AD67312
34B775A4FA'H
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
      },
      {
        name "EffectiveSearchSpace",
        value big-integer 13965
      }
    }
  }
}
