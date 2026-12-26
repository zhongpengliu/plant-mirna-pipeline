"""复核候选的全长 1 碱基替换，不改变主分析分类。"""
from pathlib import Path
from markers import DB, fasta, write_table


def aligned(prefix, queries):
    with open(f"near/{prefix}.tsv") as fp:
        matches = {line.split("\t",1)[0] for line in fp}
    misses = {name for name,_ in fasta(f"near/{prefix}_miss.fa")} if Path(f"near/{prefix}_miss.fa").exists() and Path(f"near/{prefix}_miss.fa").stat().st_size else set()
    if matches & misses or matches | misses != queries:
        raise ValueError(f"{prefix} 比对去向不完整")
    return matches


def within_one(seq, plants):
    return any(seq[:i]+base+seq[i+1:] in plants for i in range(len(seq)) for base in "ACGT")


if __name__ == "__main__":
    animal = {seq for _,seq in fasta("counts/animal.fa")}
    genome = aligned("genome", animal)
    other = aligned("other", animal)
    plant = {s for f in ("mature.fa","star.fa") for _,s in fasta(DB/"miRNA"/f)}
    nearby = {s for s in animal if within_one(s, plant)}
    strict = animal - genome - other - nearby
    write_table("near/evidence.tsv","sequence genome_le1 other_le1 plant_le1 no_alternative_le1",
                ((s,int(s in genome),int(s in other),int(s in nearby),int(s in strict))
                 for s in sorted(animal)))
    print("queries",len(animal),"genome",len(genome),"other",len(other),"plant",len(nearby),
          "no alternative",len(strict))
