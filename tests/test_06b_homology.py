"""06b / 09 已知 miRNA 参考库：配置校验、PmiREN 整理、判定（预筛 = 全量）、06b 分级与 09 注释（无需外部软件）。"""
import csv
import gzip
import io
import random
import sys
import shutil
import tarfile

import pytest

from conftest import TREE, make_project, run
import mirna_reference as ref
import pipeline_config

BUILD = TREE / "modules/06b_annotate_homology/lib/build_pmiren.py"
SPECIES = {   # 物种目录 → [(成熟名, 序列, 家族)]
    "Asparagus_officinalis": [("Aof-miR156a", "TGACAGAAGAGAGTGAGCAC", "MIR156"),
                              ("Aof-miR166a", "TCGGACCAGGCTTCATTCCCC", "MIR166")],
    "Oryza_sativa": [("Osa-miR156a", "TGACAGAAGAGAGTGAGCAC", "MIR156"),
                     ("Osa-miR9999", "AAGCTTCGGATCCGAATTCGG", "MIR9999")],
    "Phytophthora_sojae": [("Pso-miR8788", "TTTGGGCCCAAATTTGGGCCCA", "MIR8788")],
}
MIRBASE = [("ath-miR156a-5p", "UGACAGAAGAGAGUGAGCAC"), ("ath-miR166a-3p", "UCGGACCAGGCUUCAUUCCCC"),
           ("hsa-let-7a-5p", "UGAGGUAGUAGGUUGUAUAGUU")]


def tar_bytes():
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        def add(name, text):
            data = text.encode()
            info = tarfile.TarInfo(f"FTP_download/miRNA_info/{name}")
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
        for sp, recs in SPECIES.items():
            add(f"{sp}/{sp}_mature.fa", "".join(f">{n}\n{s}\n" for n, s, _ in recs))
            add(f"{sp}/{sp}_star.fa", "".join(f">{n}*\n{s[::-1]}\n" for n, s, _ in recs))
            add(f"{sp}/{sp}_stemloop.fa", "".join(f">{n.replace('miR', 'MIR')}\n{s}AAAA{s[::-1]}\n" for n, s, _ in recs))
            add(f"{sp}/{sp}_basicinfo.tsv", "PmiREN_ID\tSpecies\tmiRNA_Family\tx\tx\tx\tx\tx\tx\tmiRNA_Mature\tmiRNA_Star\n"
                + "".join(f"P{i}\t{sp}\t{f}\t\t\t\t\t\t\t{n}\t{n}*\n" for i, (n, _, f) in enumerate(recs)))
            add(f"{sp}/{sp}_targetGene.txt", "ID\tmiRNA_gene_ID\ttargetgeneID\tpsRNAtarget\tpsRobot\tDegradome\n"
                + "".join(f"{i}\t{n}\tG{i}\tNA\tNA\t{'3' if sp == 'Oryza_sativa' else 'NA'}\n"
                          for i, (n, _, _) in enumerate(recs)))
    return buf.getvalue()


@pytest.fixture(scope="module")
def shared(tmp_path_factory):
    """小型共享参考目录：PmiREN 3.1（由 build_pmiren.py 从合成归档整理）+ miRBase 23.1。"""
    base = tmp_path_factory.mktemp("shared")
    archive = base / "FTP_download.tar.gz"
    archive.write_bytes(tar_bytes())
    dest = base / "references/pmiren/3.1"
    res = run([sys.executable, str(BUILD), "--version", "3.1", "--archive", str(archive), "--dest", str(dest),
               "--sha256", ref.sha256(archive)], TREE, check=True)
    assert "3 个物种" in res.stdout
    mb = base / "references/mirbase/23.1"
    mb.mkdir(parents=True)
    with gzip.open(mb / "mature_viridiplantae.fa.gz", "wt") as out:
        out.write("".join(f">{n} MIMAT\n{s}\n" for n, s in MIRBASE))
    with gzip.open(mb / "organisms.txt.gz", "wt") as out:
        out.write("#organism\tdivision\tname\ttree\tNCBI\nath\tATH\tArabidopsis\tViridiplantae;Embryophyta;\t3702\n"
                  "hsa\tHSA\tHuman\tMetazoa;Chordata;\t9606\n")
    return base


def env_for(base):
    return {"MIRNA_SHARED_ROOT": str(base), "MIRNA_MIRBASE_VERSION": "23.1", "MIRNA_ENV_BACKEND": "direct",
            "MIRNA_MIRBASE_MATURE": str(base / "references/mirbase/23.1/mature_viridiplantae.fa.gz")}


def homology(databases="[mirbase, pmiren]", species="all", exclude="[Phytophthora_sojae]", prefer="[Asparagus_officinalis]"):
    return (f"homology:\n  databases: {databases}\n  pmiren:\n    version: 3.1\n    species: {species}\n"
            f"    exclude: {exclude}\n    prefer: {prefer}\n")


def parse(tmp_path, text):
    (tmp_path / "config.yaml").write_text(text)
    return pipeline_config.load_config(tmp_path / "config.yaml")


@pytest.mark.parametrize("block,ok", [
    (homology(), True), (homology("[pmiren]"), True), (homology("[mirbase]"), True),
    (homology("[blast]"), False), (homology("[]"), False), (homology("[mirbase, mirbase]"), False),
    (homology(species="Oryza_sativa"), False), (homology(prefer="Asparagus"), False),
    ("homology:\n  databases: [mirbase]\n  pmiren:\n    enabled: true\n", False),
])
def test_homology_settings(tmp_path, block, ok):
    errors = [e for e in pipeline_config.check(parse(tmp_path, block)) if e.startswith(("homology", "未知"))]
    assert (not errors) == ok, errors
    assert not {"homology.pmiren.enabled", "targets.pmiren_conserved_support"} & set(pipeline_config.PLANNED_SWITCHES)


def test_build_pmiren(shared, tmp_path):
    dest = shared / "references/pmiren/3.1"
    with gzip.open(dest / "mature.fa.gz", "rt") as handle:
        headers = [line.strip() for line in handle if line.startswith(">")]
    assert ">Aof-miR156a family=MIR156 species=Asparagus_officinalis" in headers and len(headers) == 5
    with gzip.open(dest / "stemloop.fa.gz", "rt") as handle:
        assert ">Aof-MIR156a family=MIR156 species=Asparagus_officinalis" in handle.read()
    targets = {r["family"]: r for r in csv.DictReader((dest / "family_targets.tsv").open(), delimiter="\t")}
    assert targets["MIR156"]["target_species"] == "2" and targets["MIR156"]["degradome_species"] == "1"
    release = dict(line.rstrip("\n").split("\t", 1) for line in (dest / "release.tsv").open())
    assert release["species"] == "3" and release["mature"] == "5" and release["unique_mature_sequences"] == "4"
    archive = shared / "FTP_download.tar.gz"
    bad = run([sys.executable, str(BUILD), "--version", "3.1", "--archive", str(archive), "--dest", str(tmp_path / "x")],
              TREE)   # 登记表中的官方 SHA256 与合成归档不符 → 拒绝
    assert bad.returncode and "SHA256 不符" in bad.stderr and not (tmp_path / "x/release.tsv").exists()


def test_prefilter_equals_full_scan():
    rng = random.Random(7)
    seqs = ["".join(rng.choice("ACGT") for _ in range(rng.randint(19, 24))) for _ in range(400)]
    db = ref.Reference("t", "1", [(f"r{i}", s, f"F{i % 30}", "sp") for i, s in enumerate(seqs)], [])
    queries = []
    for s in seqs[:150]:
        q = list(s[rng.randint(0, 2):])
        for _ in range(rng.randint(0, 3)):
            q[rng.randrange(len(q))] = rng.choice("ACGT")
        queries.append("".join(q))
    queries += ["".join(rng.choice("ACGT") for _ in range(21)) for _ in range(50)] + ["ACGTACGTACGTACG"]
    for q in queries:
        full = min(((ref.compare(q, r[1]), n) for n, r in enumerate(db.seqs) if abs(len(r[1]) - len(q)) <= 4
                    and ref.compare(q, r[1])[1] <= ref.MAX_MISMATCH and ref.compare(q, r[1])[0] <= ref.MAX_EDIT),
                   default=None)
        klass, hit, _, _ = db.classify(q)
        if q in db.exact:
            assert klass == "identical"
        elif full is None:
            assert klass == "novel_candidate"
        else:
            assert (klass, hit) == ("family_conserved", db.seqs[full[1]][0]), q


def write_reps(path):
    rows = [("conserved_both", "TGACAGAAGAGAGTGAGCAC", "Tier2"), ("pmiren_only", "AAGCTTCGGATCCGAATTCGG", "Tier2"),
            ("pmiren_variant", "AAGCTTCGGATCCGAATTCGC", "Tier2"), ("novel", "GGGGCCCCAAAATTTTGGGGCC", "Tier2"),
            ("oomycete", "TTTGGGCCCAAATTTGGGCCCA", "Tier2")]
    path.write_text("final_name\tmature_seq\tsource_ids\tscore_status\ttier_provisional\n"
                    + "".join(f"{n}\t{s}\t{n}\tPass\t{t}\n" for n, s, t in rows))
    contam = path.with_name("contam.tsv")
    contam.write_text("source_id\tflag\tte_checked\trfam_hit_family\n" + "".join(f"{n}\tPASS\tYES\t\n" for n, _, _ in rows))
    return contam


@pytest.mark.parametrize("databases,expect", [
    ("[mirbase, pmiren]", {"conserved_both": ("identical", "mirbase", "Tier1"), "pmiren_only": ("identical", "pmiren", "Tier1"),
                           "pmiren_variant": ("family_conserved", "pmiren", "Tier1"),
                           "novel": ("novel_candidate", "", "Tier2"), "oomycete": ("novel_candidate", "", "Tier2")}),
    ("[mirbase]", {"conserved_both": ("identical", "mirbase", "Tier1"), "pmiren_only": ("novel_candidate", "", "Tier2")}),
    ("[pmiren]", {"conserved_both": ("identical", "pmiren", "Tier1"), "pmiren_only": ("identical", "pmiren", "Tier1")}),
])
def test_06b_annotate(tmp_path, shared, databases, expect):
    root, _ = make_project(tmp_path, [])
    cfg = root / "config/config.yaml"
    cfg.write_text(cfg.read_text() + homology(databases))
    reps = tmp_path / "reps.tsv"
    contam = write_reps(reps)
    res = run([sys.executable, "modules/06b_annotate_homology/lib/annotate.py", "--representatives", str(reps),
               "--contamination", str(contam), "--outdir", str(tmp_path / "out")], root, env_for(shared), check=True)
    rows = {r["final_name"]: r for r in csv.DictReader((tmp_path / "out/homology_tiers.tsv").open(), delimiter="\t")}
    for name, (klass, db, tier) in expect.items():
        assert (rows[name]["homology_class"], rows[name]["best_hit_db"], rows[name]["tier"]) == (klass, db, tier), name
    summary = (tmp_path / "out/HOMOLOGY_SUMMARY.txt").read_text()
    assert ("pmiren_version\t3.1" in summary) == ("pmiren" in databases)
    assert ("mirbase_version\t23.1" in summary) == ("mirbase" in databases), res.stdout
    if databases == "[mirbase, pmiren]":
        assert rows["conserved_both"]["pmiren_family_target_species"] == "2"
        assert "pmiren_species_used\t2" in summary   # 卵菌按 exclude 排除


def test_preferred_species_names_ties(tmp_path, shared):
    settings = pipeline_config.homology_settings(parse(tmp_path, homology("[pmiren]")))
    hit = ref.load_pmiren(settings, env_for(shared)).classify("TGACAGAAGAGAGTGAGCAC")
    assert hit[:2] == ("identical", "Aof-miR156a")
    settings["pmiren_prefer"] = []
    settings["pmiren_species"] = ["Oryza_sativa"]
    assert ref.load_pmiren(settings, env_for(shared)).classify("TGACAGAAGAGAGTGAGCAC")[1] == "Osa-miR156a"
    settings["pmiren_species"] = ["Ophiopogon_japonicus"]
    with pytest.raises(ValueError, match="没有物种"):
        ref.load_pmiren(settings, env_for(shared))


def test_09_annotate_cli_and_missing_reference(tmp_path, shared):
    root, _ = make_project(tmp_path, [])
    fasta = tmp_path / "mature.fa"
    fasta.write_text(">m1\nUGACAGAAGAGAGUGAGCAC\n>m2\nGGGGCCCCAAAATTTTGGGGCC\n")
    out = tmp_path / "tables/mature_homology.tsv"
    run([sys.executable, "scripts/mirna_reference.py", "annotate", "--fasta", str(fasta), "--out", str(out)],
        root, env_for(shared), check=True)
    rows = list(csv.DictReader(out.open(), delimiter="\t"))
    assert [r["homology_class"] for r in rows] == ["identical", "novel_candidate"]
    assert rows[0]["mirbase_class"] == rows[0]["pmiren_class"] == "identical" and out.with_suffix(".summary.txt").is_file()
    missing = run([sys.executable, "scripts/mirna_reference.py", "check"], root,
                  {**env_for(shared), "MIRNA_SHARED_ROOT": str(tmp_path / "none")})
    assert missing.returncode and "06b_annotate_homology/setup.sh" in missing.stderr


def test_bundled_mirbase_organisms(tmp_path, shared):
    """miRBase 23.1 organisms 随代码树提供：SHA256 核对通过才用（离线即可生成植物版 mature）；被改动则不用。"""
    root, _ = make_project(tmp_path, [])
    bundled = root / "references/mirbase/23.1"
    # Source-only fixtures do not copy real reference trees. A known synthetic
    # taxonomy exercises offline reuse and hash rejection without network/data.
    bundled.mkdir(parents=True)
    shutil.copyfile(shared/'references/mirbase/23.1/organisms.txt.gz',bundled/'organisms.txt.gz')
    digest=ref.sha256(bundled/'organisms.txt.gz')
    (bundled/'organisms.txt.gz.sha256').write_text(digest+'  organisms.txt.gz\n')
    dest = tmp_path / "refs"
    (dest / "mirbase/23.1").mkdir(parents=True)
    with gzip.open(dest / "mirbase/23.1/mature.fa.gz", "wt") as out:   # mature 已在，不联网
        out.write("".join(f">{n} MIMAT{i}\n{s}\n" for i, (n, s) in enumerate(MIRBASE)))
    offline = {"MIRNA_DOWNLOADER": "curl", "CURL_OPTS": "--proxy http://127.0.0.1:9 --max-time 2 --retry 0"}
    cmd = ["bash", "scripts/download_references.sh", "--mirbase-only", "--dest", str(dest)]
    res = run(cmd, root, offline, check=True)
    assert "代码树自带" in res.stdout
    with gzip.open(dest / "mirbase/23.1/mature_viridiplantae.fa.gz", "rt") as handle:
        assert [l[1:].split()[0] for l in handle if l.startswith(">")] == ["ath-miR156a-5p", "ath-miR166a-3p"]
    (dest / "mirbase/23.1/organisms.txt.gz").unlink()
    with gzip.open(bundled / "organisms.txt.gz", "wt") as out:
        out.write("#organism\tdivision\tname\ttree\tNCBI\n")
    bad = run(cmd, root, offline)
    assert bad.returncode and "代码树自带" not in bad.stdout and not (dest / "mirbase/23.1/organisms.txt.gz").exists()
