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
                  data str ">qp1 query protein one"
                }
              }
            },
            title "qp1 query protein one"
          },
          inst {
            repr raw,
            mol aa,
            length 140,
            seq-data ncbieaa "MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKV
LMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLHMSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKI
FHYMVGHGRTASEG"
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
                  data str ">qp2 unrelated protein (no hits expected)"
                }
              }
            },
            title "qp2 unrelated protein (no hits expected)"
          },
          inst {
            repr raw,
            mol aa,
            length 45,
            seq-data ncbieaa "IRRNWKMVCRYVPYLEEDMEAWMLWKEHLTFQWCNYFWTDVVKSE"
          }
        }
      }
    },
    subject sequences { { id { local str "Subject_1" }, descr { title "gi|12345|ref|NM_000001.2| first", user { type str "CFastaReader", data { { label str "DefLine", data str ">another line  " } } }, molinfo { biomol genomic }, create-date std { year 2020, month 2, day 3 } }, inst { repr raw, mol na, length 501, topology linear, seq-data ncbi4na '2141211448228884444411812422414214481182188118242111814221821848441844112181424842811114224848884224841442441144811844184182241111812424124482214114244881841144448444141128128428442284241181848288441144828841841248124148881421484181812122288448448488441882211144112142141222224448448441111214121228842121844224111844412818441842121148122241118421848484821844842448181244182148228811412128444141881181224124221188824141822821111812812122181844814412184482421284281424114488822184181244841128188111281420'H } }, { id { local str "Subject_2" }, inst {           repr raw,
          mol na,
          length 471,
          seq-data ncbi2na '289DCE1129C085F4FA59DE54FA45EB0A039FD0FDD80F12374F
CDF52E5E2E6E6CBF668533A44CA764393530553F4744DCBBB7BB245256B1653B3F6835246D4FAF
10ABA31677A074C7D38A1BB9D533F9CF8BB2CC010CA3D5317D34594EAD4D983FCAB4D4D17F689E
41E3797E2847B9D4D4B2781827549C'H } }, { id { local str "Subject_3" }, descr { user { type str "CFastaReader", data { { label str "DefLine", data str ">sn3 no hits" } } }, title "sn3 no hits" }, inst {           repr raw,
          mol na,
          length 150,
          seq-data ncbi2na 'F7C61384618166375B6669F3CCF5515B9D8BE60EB8B1BD1979
FC318617C8E60C4F205DFC8140'H } } },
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
