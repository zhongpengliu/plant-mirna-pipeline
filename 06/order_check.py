"""可选的提交顺序复核。保留两次官方判定，不能取两次较好的结果。"""
from collections import Counter, defaultdict
from pathlib import Path

from tables import fasta, indexed, table, write


def inferred(start, stop, bp):
    """复算 miRScore 0.3.7 按给定臂的首个配对碱基推算另一臂的两端。"""
    first = next((i for i in range(start,stop) if bp[i]), None)
    last = next((i for i in range(stop-2,start,-1) if bp[i]), None)
    if first is None or last is None:
        return None
    return bp[last]-(stop-2-last), bp[first]+(first-start)+2


def interval(x):
    return f"{x[0]}-{x[1]}" if x else "NA"


def audit_counts(reversed_scores):
    samples = indexed("06a/inputs/libraries.tsv","library")
    lib = {(r["mirscore_id"],r["sample"]):r for r in table("06b/libraries.tsv")}
    observed = set()
    primary_skipped = {key for key,r in lib.items() if r["read_result"] == "NOT_SCORED"}
    for r in table("optional/order/mirscore/reads.csv"):
        key = r["miRNA"], samples[r["library"]]["sample"]
        a = lib[key]
        # 逆序时 mReads 是 3p，msReads 是 5p。
        # 若主方向因结构无效跳过逐库输出，仍可与 06b 从 BAM 复原的计数比较。
        if key in observed or (r["msReads"], r["mReads"], r["allReads"]) != (
                  a["box_5p"],a["box_3p"],a["all_reads"]):
            raise ValueError((key, "两次运行的逐库数据不符"))
        if key not in primary_skipped and r["result"] != a["read_result"]:
            raise ValueError((key,"逐库判定不符"))
        observed.add(key)
    skipped = Counter()
    for key, sample in lib.keys()-observed:
        r = reversed_scores[key]
        if r["result"] != "Fail" or "Hairpin structure invalid" not in r["flags"].split(";"):
            raise ValueError((key,sample,"顺序对照缺少文库行"))
        skipped[key] += 1
    if any(n != len(samples) for n in skipped.values()):
        raise ValueError("部分文库无结果")
    print("两次都有逐库结果且一致",len(observed-primary_skipped),
          "主方向跳过",len(primary_skipped),"反向跳过",sum(skipped.values()))
    return skipped


def main():
    import RNA
    out = Path("order_check")
    if out.exists():
        raise FileExistsError(out)
    if "Run Completed!" not in Path("optional/order/score.log").read_text():
        raise ValueError("请先完成提交顺序对照")
    rev = indexed("optional/order/mirscore/miRScore_results.csv","name")
    hairpins = fasta("06a/inputs/hairpin.fa")
    arms = fasta("06a/inputs/mature.fa")
    windows = indexed("06b/windows.tsv","mirscore_id")
    if rev.keys() != windows.keys() or hairpins.keys() != windows.keys():
        raise ValueError("对照与主分析窗口不一致")
    skipped = audit_counts(rev)
    rows, pairs = [], defaultdict(list)
    for key,w in windows.items():
        r = rev[key]
        hp = hairpins[key]
        if r["precSeq"].replace("U","T") != hp:
            raise ValueError((key,"前体改变"))
        # 使用与 0.3.7 同一版本的折叠程序，定位有分歧的端点。只作解释。
        structure, energy = RNA.fold(hp)
        bp = RNA.ptable(structure)
        x,y = int(w["5p_pos"]), int(w["3p_pos"])
        a = x,x+len(arms[key+"-5p"])-1
        b = y,y+len(arms[key+"-3p"])-1
        to_5p, to_3p = inferred(*b,bp), inferred(*a,bp)
        row = dict(mirscore_id=key,duplex_id=w["duplex_id"],locus_id=w["locus_id"],
                   primary=w["result"],reverse=r["result"],changed=int(w["result"] != r["result"]),
                   primary_flags=w["flags"],reverse_flags=r["flags"],missing_read_rows=skipped[key],
                   input_5p=interval(a),from_3p=interval(to_5p),input_3p=interval(b),from_5p=interval(to_3p),
                   mfe=round(energy,2),fold=structure)
        rows.append(row)
        pairs[w["duplex_id"]].append(row)
    ds = []
    for d in table("06c/duplex.tsv"):
        group = pairs[d["duplex_id"]]
        changed = any(r["changed"] for r in group)
        d.update(order_sensitive=int(changed),reverse_pass=sum(r["reverse"]=="Pass" for r in group),
                 changed_ids=",".join(r["mirscore_id"] for r in group if r["changed"]),
                 robust_tier1=int(d["tier"]=="Tier1" and not changed))
        ds.append(d)
    out.mkdir()
    write(out/"windows.tsv",rows)
    write(out/"duplex.tsv",ds)
    print("窗口",Counter((r["primary"],r["reverse"]) for r in rows))
    print("顺序敏感的精确组合",sum(d["order_sensitive"] for d in ds),
          "两种顺序都通过的一级组合",sum(d["robust_tier1"] for d in ds))


if __name__ == "__main__":
    main()
