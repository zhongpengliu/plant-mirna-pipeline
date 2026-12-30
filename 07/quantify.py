"""07b 逐行读取 03c 完整序列计数。仅取全长同向、完全一致的序列。"""
from tables import indexed, new_folder, write


def libraries():
    info = indexed("../06/06a/inputs/libraries.tsv", "sample")
    release = indexed("../01-02/release.tsv", "sample")
    qc = indexed("../03c/counts/samples.tsv", "sample")
    if any(r["status"] not in ("PASS","FAIL") for r in release.values()):
        raise ValueError("未知放行状态")
    released = {s for s,r in release.items() if r["status"]=="PASS"}
    if info.keys()!=released or qc.keys()!=released:
        raise ValueError("02 放行、03c 和 06 的样本不一致")
    for s,r in info.items():
        if (int(r["clean"])<=0 or r["clean"]!=qc[s]["clean"] or
                r["clean"]!=release[s]["clean"] or r["group"]!=release[s]["group"]):
            raise ValueError((s, "Clean 总数或组别不符"))
    return info, qc


def select_counts(path, qc, wanted):
    # 03c 已按序列升序写入。只保存候选行，同时核对全部行的文库总量和非零数。
    found = {}
    with open(path) as f:
        first, second, *samples = f.readline().rstrip("\n").split("\t")
        if ([first,second]!=["id","sequence"] or set(samples)!=qc.keys() or
                len(samples)!=len(qc) or "sequence_id" in samples):
            raise ValueError("03c 样本表头不匹配")
        totals = [0]*len(samples)
        distinct = [0]*len(samples)
        previous = ""
        for i,line in enumerate(f,1):
            key, seq, data = line.split("\t",2)
            values = list(map(int,data.split("\t")))
            if int(key)!=i or seq<=previous or len(values)!=len(samples) or min(values)<0 or not any(values):
                raise ValueError(("03c 顺序、重复或计数异常",i,seq))
            previous = seq
            for j,n in enumerate(values):
                if n:
                    totals[j] += n
                    distinct[j] += 1
            if seq in wanted:
                found[seq] = dict(zip(samples,values))
    for j,s in enumerate(samples):
        if totals[j]!=int(qc[s]["clean"]) or distinct[j]!=int(qc[s]["distinct"]):
            raise ValueError((s,"03c 总量或不同序列数不符"))
    return found


def main():
    out = new_folder("07b")
    info,qc = libraries()
    features = indexed("07a/sequence_evidence.tsv","sequence_id")
    dual = indexed("07a/mirna_sequences.tsv","sequence_id")
    if {k for k,r in features.items() if r["sequence_grade"]!="NA"}!=dual.keys() or any(
        features[k]["sequence"]!=r["sequence"] or features[k]["sequence_grade"]!=r["sequence_grade"]
        for k,r in dual.items()):
        raise ValueError("双臂目录与总目录的序列或分级不符")
    wanted = {r["sequence"] for r in features.values()}
    if len(wanted)!=len(features):
        raise ValueError("07a 有重复完整序列")
    data = select_counts("../03c/counts/counts.tsv", qc, wanted)
    counts, rpm = [], []
    for key,r in features.items():
        # 同一个 S 只构造一行。03c 没有对应行时，只有05也证实为零才可保留零值。
        obs = data.get(r["sequence"], {})
        row = {s:obs.get(s,0) for s in info}
        if sum(row.values())!=int(r["clean_total"]) or sum(n>0 for n in row.values())!=int(r["detected_libraries"]):
            raise ValueError((key,"03c 与 05 数量不一致"))
        counts.append(dict(sequence_id=key, **row))
        rpm.append(dict(sequence_id=key, **{s:f'{n*1e6/int(info[s]["clean"]):.8f}' for s,n in row.items()}))
    write(out/"counts_all.tsv", counts)
    write(out/"rpm_all.tsv", rpm)
    write(out/"counts.tsv",[r for r in counts if r["sequence_id"] in dual])
    write(out/"rpm.tsv",[r for r in rpm if r["sequence_id"] in dual])
    print("精确计数",len(counts),"行 ×",len(info),"库，检出",len(data))
    print("全库总量",sum(int(r["clean"]) for r in info.values()))
    print("07b 结束。counts.tsv 为整数原始读数，rpm.tsv 仅供展示。")


if __name__ == "__main__":
    main()
