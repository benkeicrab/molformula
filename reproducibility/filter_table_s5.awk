# Usage: awk -f filter_table_s5.awk table_s5.tsv > table_s5_c13_ions.tsv
BEGIN {
    FS = "\t"
    OFS = "\t"
}

NR == 1 {
    print "peak_id", "short_label", "sequence", "is_labeled", "n_deproton", "observed_mz"
    next
}

($5 == "0" || $5 == "0.0") &&
($12 == "Phm" || $12 == "Std") &&
$3 != "m7Gmppp_(Am)G_p" &&
$3 != "OH_C(m1Ψ)_OH" &&
$3 !~ /acoG|G#|G\$/ {
    labeled = ($3 ~ /\*/) ? "true" : "false"
    seq = $3
    sub(/ and .*/, "", seq)
    gsub(/\*/, "", seq)
    print $1, $2, seq, labeled, $7, $8
}