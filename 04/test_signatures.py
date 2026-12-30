"""用极小的模拟比对核对进入 miRDeep-P2 之前的连续块检查。"""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

CHECK = Path(__file__).parent/"compat/check_signatures.awk"


def row(name):
    return f"read0001\t21\t1..21\t{name}\t120\t7..27\t1e-4\t1\t40\tPlus / Plus\n"


class Signatures(unittest.TestCase):
    def check(self, data, *, source=None, locale="C"):
        with tempfile.TemporaryDirectory() as tmp:
            before, after = Path(tmp)/"input", Path(tmp)/"output"
            before.write_text(data if source is None else source)
            after.write_text(data)
            return subprocess.run(["awk", "-F", "\t", "-f", CHECK, before, after],
                                  env=dict(os.environ, LC_ALL=locale), capture_output=True, text=True)

    def test_contiguous_or_empty(self):
        for ids in ([], ["b"], ["01","1","1"], ["Chr1_10","Chr1_10","Chr11_0"]):
            data = "".join(map(row, ids))
            result = self.check(data, source="".join(map(row, reversed(ids))))
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn(f"signatures {len(ids)} precursors {len(set(ids))}", result.stdout)

    def test_invalid_handoff(self):
        a, b = row("Chr1_10"), row("Chr11_0")
        for data, args, message in ((a+b+a, {}, "non-contiguous"), (row(""), {}, "invalid signature"),
                                    ("broken\n", {}, "invalid signature"), (a, {"source":a+b}, "counts differ"),
                                    ("", {"source":a}, "counts differ"), (a, {"locale":"POSIX"}, "LC_ALL=C")):
            with self.subTest(message=message, size=len(data)):
                result = self.check(data, **args)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stderr)


if __name__ == "__main__":
    unittest.main()
