"""从 01-02 目录运行。输入为 library_profile.toml 和 samples.tsv。"""
import tomllib
from pathlib import Path

with Path("library_profile.toml").open("rb") as file:
    config = tomllib.load(file)
RAW = Path(config["raw_dir"])
EXPECTED_LENGTH = config.get("expected_read_length")
PER_TILE = config.get("per_tile", False)
if not isinstance(PER_TILE, bool):
    raise ValueError("per_tile 应为 true 或 false")
MIRNA_PANEL = Path(config["mature_panel"])
MODE = config.get("library_mode", "auto")
ADAPTER = config.get("adapter_3p", "auto")
FOCUS_LENGTHS = config.get("focus_lengths", [21, 22, 24])
OVERLAP = config["overlap"]
ERROR_RATE = config["error_rate"]
MIN_LEN = config["min_length"]
MAX_LEN = config["max_length"]
MAX_AER = config["max_aer"]

OUT = Path("02a_clean")
TRIMMED = OUT / "adapter_only"
CLEAN = OUT / "cleandata"
REPORTS = OUT / "cutadapt"
QC = Path("02b_clean_qc")
RETENTION = Path("02c_retention")
