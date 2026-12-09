# Usage: awk -f filter_table_s5_na.awk table_s5.tsv > table_s5_na_adducts.tsv
BEGIN {
    FS = "\t"
    OFS = "\t"
}

NR == 1 {
    print "peak_id", "short_label", "sequence", "is_labeled", "n_deproton", "observed_mz"
    next
}

$5 == "21.982" && ($12 == "Phm_Adduct" || $12 == "Std_Adduct") {
    labeled = ($3 ~ /\*/) ? "true" : "false"
    seq = $3
    sub(/ and .*/, "", seq)
    gsub(/\*/, "", seq)
    print $1, $2, seq, labeled, $7, $8
}