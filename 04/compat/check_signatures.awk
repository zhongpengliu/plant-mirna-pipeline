# 参数依次为原生前体比对和排序后的签名。mod-miRDP.pl 按第 4 列的连续块读取。
function fail(message) {
    print "miRDeep-P2: " message > "/dev/stderr"
    failed = 1
    exit 1
}
BEGIN {
    if (ARGC != 3 || ENVIRON["LC_ALL"] != "C") fail("expected two inputs and LC_ALL=C")
}
FILENAME == ARGV[1] { input_rows++; next }
{
    if (NF != 10 || $4 == "") fail("invalid signature at row " FNR)
    key = "id:" $4
    if (key != previous) {
        if (key in seen) fail("non-contiguous precursor " $4 " at row " FNR)
        seen[key] = 1
        previous = key
        groups++
    }
    rows++
}
END {
    if (!failed) {
        if (rows+0 != input_rows+0) fail("signature and input row counts differ")
        print "LC_ALL=C signatures", rows+0, "precursors", groups+0
    }
}
