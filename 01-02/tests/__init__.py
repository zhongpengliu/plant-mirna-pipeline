"""在 01-02 目录执行 python -B -m unittest discover -s tests -t . -v。"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path("scripts").resolve()))
sys.path.insert(0, str(Path("optional").resolve()))
