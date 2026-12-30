"""04 与 05a 使用同一份明确的物种、数据库和可测范围。"""
from dataclasses import dataclass
import tomllib

from readers import table

SOURCES = ("miRBase", "PmiREN")
SCOPE = "target_taxon taxon source version selected reason mature star hairpin"
RECORDS = "taxon source role accession label sequence_id sequence precursor_accessions selected"


def taxon_for(resources, species):
    code = resources["species_code"]
    explicit = resources.get("reference_taxon", "")
    if not isinstance(code, str) or not code.strip() or not isinstance(explicit, str):
        raise ValueError("物种代码或参考学名格式错误")
    matches = [r for r in table(species) if r["prefix"] == code]
    if any(r["clade"] != "Viridiplantae" for r in matches):
        raise ValueError("给出的物种代码不属于植物")
    names = [r["organism"] for r in matches]
    if len(names) > 1 or (explicit and names and names[0] != explicit):
        raise ValueError("参考学名和物种代码冲突")
    if not names and not explicit:
        raise ValueError("未知代码请明确 reference_taxon，或仅运行发现分支")
    name = explicit or names[0]
    if not name or name != " ".join(name.split()) or "," in name:
        raise ValueError("参考学名须为一个完整名称")
    return name


def names_list(resources, key, default):
    names = resources.get(key, default)
    if (not isinstance(names, list) or any(not isinstance(n, str) or not n.strip() for n in names)
            or len(names) != len(set(names))):
        raise ValueError((key, "需要无重复的名称数组"))
    return tuple(sorted(names))


@dataclass(frozen=True)
class Scope:
    taxon: str
    subspecies: tuple
    sources: tuple
    versions: dict

    def related(self, name):
        # 只用前缀找出待报告的亚种，纳入时仍需逐字匹配显式清单。
        return name == self.taxon or name.startswith(self.taxon + " subsp. ")

    def decision(self, name, source):
        if source not in self.sources:
            return 0, "source_excluded"
        if name == self.taxon:
            return 1, "target"
        if name in self.subspecies:
            return 1, "explicit_subspecies"
        return 0, "subspecies_excluded"

    def summary(self, counts):
        taxa = {self.taxon} | {name for name, source in counts}
        for name in sorted(taxa):
            for source in SOURCES:
                n = counts[name, source]
                yield (self.taxon, name, source, self.versions[source], *self.decision(name, source),
                       n["mature"], n["star"], n["hairpin"])


def choose_scope(resources, species, config):
    unknown = {k for k in resources if k.startswith("reference_")} - {
        "reference_taxon", "reference_subspecies", "reference_sources"}
    if unknown:
        raise ValueError(("未识别的参考设置", sorted(unknown)))
    target = taxon_for(resources, species)
    subspecies = names_list(resources, "reference_subspecies", [])
    sources = names_list(resources, "reference_sources", list(SOURCES))
    if not sources or not set(sources) <= set(SOURCES):
        raise ValueError(("不支持的参考来源或来源为空", sources))
    for name in subspecies:
        if (len(target.split()) != 2 or not name.startswith(target+" subsp. ")
                or len(name.split()) != 4 or name != " ".join(name.split()) or "," in name):
            raise ValueError(("亚种必须明确属于目标物种", target, name))
    versions = {s: config[s.lower()]["version"] for s in SOURCES}
    if any(not isinstance(v, str) or not v.strip() for v in versions.values()):
        raise ValueError("03b 数据库版本缺失")
    return Scope(target, subspecies, sources, versions)


def reference_settings(root):
    db = root/"03b"
    config = tomllib.loads((db/"database.toml").read_text())
    resources = tomllib.loads((root/"04/resources.toml").read_text())
    scope = choose_scope(resources, db/config["mirbase"]["species"], config)
    profile = tomllib.loads((root/"01-02/library_profile.toml").read_text())
    limits = profile["min_length"], profile["max_length"]
    if not all(type(x) is int for x in limits) or not 0 < limits[0] <= limits[1]:
        raise ValueError("清洗长度范围无效")
    return scope, limits


def assay_reason(seq, limits):
    """这两种情况在展开亲本前只产生一条去向，不能对应模型。"""
    if set(seq) - set("ACGT"):
        return "ambiguous_sequence"
    if not limits[0] <= len(seq) <= limits[1]:
        return "outside_assay"
    return ""
