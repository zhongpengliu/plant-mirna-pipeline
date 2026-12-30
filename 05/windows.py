"""05c 生成 miRScore 输入。不运行结构评分，不选择代表边界。"""
from collections import defaultdict
from pathlib import Path

from records import REFERENCE, Genome, join, members, pair, pre_bounds, table, write


def window(p, source):
    # 只补足双臂外各 10 nt，保留更长的原始侧翼。分组时没有使用这里的延伸区间。
    a, b = p.bounds()
    return min(a-10, source[0]), max(b+10, source[1])


def offsets(p, a, b):
    return [x.start-a if p.strand == "+" else b-x.end for x in (p.p5, p.p3)]


def check_window(genome, p, a, b):
    if a < 1 or b > genome.index[p.chrom][0]:
        return "", "contig_edge"
    if b-a+1 < 50:
        return "", "shorter_than_50"
    seq = genome.get(p.chrom, p.strand, a, b)
    if set(seq) - set("ACGT"):
        return "", "ambiguous_base"
    for x, index in zip((p.p5, p.p3), offsets(p, a, b)):
        if seq[index:index+len(x.seq)] != x.seq:
            raise ValueError(("提交窗口中的双臂位置不符", p, a, b))
        # miRScore 0.3.7 用第一次出现的位置，避免把其他拷贝认成这条臂。
        if seq.find(x.seq) != index or seq.find(x.seq, index+1) != -1:
            return "", "repeated_arm_in_hairpin"
    return seq, ""


def main():
    out = Path("05c")
    if out.exists():
        raise FileExistsError(out)
    groups = members()
    duplex = {pair(r): r for r in table("05b/duplex.tsv")}
    if groups.keys() != duplex.keys():
        raise ValueError("05a 和 05b 的候选不一致")
    genome = Genome(REFERENCE/"genome.fa")
    proposals = defaultdict(list)
    for p, rows in groups.items():
        for r in rows:
            if duplex[p]["duplex_id"] != r["duplex_id"]:
                raise ValueError("双臂编号不一致")
            proposals[p, *window(p, pre_bounds(r))].append(r)

    exported, skipped, hairpins, arms = [], [], [], []
    for (p, a, b), rows in sorted(proposals.items()):
        d = duplex[p]
        key = [d["locus_id"], d["duplex_id"], p.chrom, p.strand, a, b]
        sources = join(r["source_id"] for r in rows)
        seq, reason = check_window(genome, p, a, b)
        if reason:
            skipped.append([*key, sources, reason])
            continue
        for r in rows:
            left, right = pre_bounds(r)
            i = left-a if p.strand == "+" else b-right
            if seq[i:i+right-left+1] != r["pre_seq"]:
                raise ValueError(("原前体没有被完整保留", r["source_id"]))
        name = f"candidate_{len(exported)+1:06d}"
        hairpins.append(f">{name}\n{seq}\n")
        arms.append(f">{name}-5p\n{p.p5.seq}\n>{name}-3p\n{p.p3.seq}\n")
        i, j = offsets(p, a, b)
        exported.append([name, *key, len(seq), i+1, j+1, d["5p_id"], d["3p_id"],
                         len({pre_bounds(r) for r in rows}), join(r["tool"] for r in rows if r["tool"]), sources])
    genome.file.close()
    out.mkdir()
    fields = "locus_id duplex_id chrom strand submitted_start submitted_end"
    write(out/"id_map.tsv", "mirscore_id "+fields+" length 5p_pos 3p_pos 5p_id 3p_id "
          "precursor_count tools source_ids", exported)
    write(out/"not_exported.tsv", fields+" source_ids reason", skipped)
    (out/"hairpin.fa").write_text("".join(hairpins))
    (out/"mature.fa").write_text("".join(arms))
    print("精确双臂", len(groups), "原始前体与双臂组合",
          sum(len({pre_bounds(r) for r in rows}) for rows in groups.values()),
          "不同窗口与双臂组合", len(proposals), "已导出", len(exported), "未导出", len(skipped))
    print("已写入 05c。请核对 id_map.tsv 和 not_exported.tsv。至此停止。")


if __name__ == "__main__":
    main()
