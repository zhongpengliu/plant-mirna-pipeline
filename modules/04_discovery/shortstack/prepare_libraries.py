"""Run ShortStack 4.1.0's read counting for several libraries at once."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
from types import SimpleNamespace


if __name__ == "__main__":
    output = Path(sys.argv[1])
    requested, cpu_budget, memory_gib = map(int, sys.argv[2:5])
    reads = sys.argv[5:]
    jobs = min(requested, len(reads))
    # Leave up to three CPUs per library for gzip, sed and uniq.
    sort_threads = min(8, max(1, cpu_budget // jobs - 3))
    sort_buffer_mib = max(1, memory_gib * 1024 // (jobs * (sort_threads + 2)))

    engine = runpy.run_path(shutil.which("ShortStack"))
    condenser = engine["condenser"]
    output.mkdir()
    settings = SimpleNamespace(outdir=str(output))

    def run_command(command, *, shell):
        if " | sort | " in command:
            command = command.replace(
                " | sort | ",
                f" | sort --parallel={sort_threads} --buffer-size={sort_buffer_mib}M | ",
                1,
            )
            return subprocess.run(["bash", "-o", "pipefail", "-c", command], check=True)
        return subprocess.run(command, shell=shell, check=True)

    # Apply the resource limits only inside the imported counting function.
    condenser.__globals__["subprocess"] = SimpleNamespace(run=run_command)

    def prepare(read):
        result = condenser(read, settings)
        if not Path(result).stat().st_size:
            raise ValueError(f"ShortStack 计数结果为空：{read}")
        print(f"已准备：{Path(read).name}", file=sys.stderr, flush=True)
        return result

    print(f"ShortStack 同时准备 {jobs} 个库，每库排序最多 {sort_threads} 线程。", file=sys.stderr, flush=True)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for result in pool.map(prepare, reads):
            print(result)
