table mouseChromHmm
"Mouse fetal ENCODE ChromHMM segmentation by tissue and developmental stage"
(
    string chrom; "Reference sequence"
    uint chromStart; "Zero-based start"
    uint chromEnd; "Excluded end"
    string name; "UCSC ChromHMM state mnemonic"
    string sample; "Tissue-stage ID in samples.tsv"
)
