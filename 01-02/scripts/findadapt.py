"""01b A 集。只预测固定接头和两端间隔，禁用 FindAdapt 自带的剪切。"""
import re
import subprocess
import sys
from pathlib import Path

from project import MIRNA_PANEL
from sampling import table


def result(pred, log, returncode):
    # 部分递归错误会返回 0，甚至留下完整的预测行。保留原值，禁止把它当证据。
    seq = pred.get("3p_seq") or "-"
    count = pred.get("total_reads") or "0"
    five, three = pred.get("5p_phase") or "NA", pred.get("3p_phase") or "NA"
    if "recusive run round" in log or "recursive run round =" in log and "ERROR" in log:
        flag = "RECURSION_LIMIT"
    elif returncode or re.search(r"\bERROR\b", log):
        flag = "ERROR"
    elif not log or not count.isdigit() or int(count) == 0 or not re.fullmatch("[ACGT]{9,}", seq):
        flag = "NO_RESULT"
    elif pred.get("err") or not all(re.fullmatch("-?[0-9]+", p) for p in (five, three)):
        flag = "INVALID_PHASE"
    elif min(float(pred.get(k) or 0) for k in ("3p_ratio", "5p_ratio")) < 0.1:
        flag = "LOW_SUPPORT"  # FindAdapt 自身的 thres_adapter_ratio
    else:
        flag = "OK"
    return dict(FindAdapt=seq, phase5=five, phase3=three, reference_matches=count,
                log_flag=flag, note=pred.get("err") or "-")


def predict(folder, n):
    tool = Path("tools/findadapt").resolve()
    if not tool.is_file():
        return dict(result({}, "", 0), log_flag="NOT_INSTALLED")
    cmd = [sys.executable, "-B", tool, (folder/"A.fq.gz").resolve(),
           "-organism", "other", "-fn_refseq", MIRNA_PANEL.resolve(), "-threads", "1",
           "-nreads", str(n), "-enough_reads", str(n+1), "-o", "pred"]
    with (folder/"findadapt.log").open("x") as out:
        proc = subprocess.run(cmd, cwd=folder, stdout=out, stderr=subprocess.STDOUT)
    path, log = folder/"pred.adapter.txt", folder/"pred.log"
    rows = table(path) if path.is_file() else []
    text = log.read_text() if log.is_file() else ""
    return result(rows[0] if len(rows) == 1 else {}, text, proc.returncode)
