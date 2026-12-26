"""仅用 C 集按锁定的第一轮参数试切。统计所有命中，保留空插入，不按长度或质量筛选。"""
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import dnaio

from project import OVERLAP, ERROR_RATE


def trial(sample, source, folder, plan, total):
    adapter, mode = plan["adapter_3p"], plan["mode"]
    if int(plan["overlap"]) != OVERLAP or float(plan["error_rate"]) != ERROR_RATE:
        raise ValueError("TRIAL_PARAMETER_CONFLICT")
    report = folder / f"{sample}.trial.json"
    with TemporaryDirectory(dir=folder) as tmp:
        trimmed = Path(tmp)/"trimmed.fq"
        subprocess.run(["cutadapt", "-j", "1", "-a", adapter, "-O", str(OVERLAP),
                        "-e", str(ERROR_RATE), "-n", "1", "--discard-untrimmed",
                        "--json", report, "-o", trimmed, source], stdout=subprocess.DEVNULL, check=True)
        counts = json.loads(report.read_text())["read_counts"]
        missed = counts["filtered"]["discard_untrimmed"]
        matched = empty = residual = 0
        with dnaio.open(trimmed, open_threads=0) as reads:
            for read in reads:
                insert = read.sequence[4:-4] if mode == "fixed_adapter_4N" else read.sequence
                matched += 1
                empty += not insert
                residual += adapter[:12] in insert
    if not (counts["input"] == total == missed+matched and
            counts["output"] == counts["read1_with_adapter"] == matched > 0):
        raise ValueError("TRIAL_COUNT_MISMATCH")
    return dict(sample=sample, adapter_3p=adapter, mode=mode, reads=total, matched=matched,
                untrimmed=missed, matched_pct=round(100*matched/total, 6),
                zero_nt=empty, probe_hits=residual)
