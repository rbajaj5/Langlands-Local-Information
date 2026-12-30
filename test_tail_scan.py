"""Exact copy counts, including overlaps and truncated matches."""
from pathlib import Path
from shutil import which
from subprocess import run
from tempfile import TemporaryDirectory
from unittest import TestCase, main, skipUnless

from oscillation import convergents


@skipUnless(which("cc"), "requires a C compiler")
class TailScanTests(TestCase):
    @classmethod
    def setUpClass(cls):
        directory = TemporaryDirectory()
        cls.addClassCleanup(directory.cleanup)
        cls.exe = Path(directory.name)/"tail_scan"
        source = Path(__file__).with_name("tail_scan.c")
        run(["cc", "-std=c17", str(source), "-o", str(cls.exe)], check=True)

    def scan(self, a, ok=True):
        result = run([str(self.exe)], input=" ".join(map(str, a[1:])),
                     capture_output=True, text=True)
        self.assertEqual(result.returncode == 0, ok)
        return result.stdout.splitlines()

    def test_copies(self):
        digits = convergents(2048)[0]
        for a in (digits, digits+[1]+digits[5:11]+[10, 1]+digits[5:18],
                  [0, 1, 1, 1, 2]+[2, 1]*15):
            expected = []
            matches = []
            for j in range(6, len(a)):
                if a[j-1] != 1:
                    continue
                t = 0
                while j+t < len(a) and a[j+t] == a[5+t]:
                    t += 1
                matches.append((j, t))
                if t >= 6:
                    reason = ("end of input" if j+t == len(a) else
                              f"next {a[j+t]} expected {a[5+t]}")
                    expected.append((j+t, j, f"tail {j} shift {j-5} matched {t} {reason}"))
            rows = [line for _, _, line in sorted(expected)]
            rows.extend([f"digits {len(a)-1}", "length count first last"])
            for k in range(1, 65):
                found = [j for j, t in matches if t >= k]
                rows.append(f"{k} {len(found)} {min(found, default=0)} {max(found, default=0)}")
                if not found:
                    break
            self.assertEqual(self.scan(a), rows)

    def test_bad_input_and_overflow(self):
        for a in ([0, 1, 1, 1, 3, 2, 1], [0, 1, 1, 1, 2, 2, 0],
                  [0, 1, 1, 1, 2, 2, -1], [0, 1, 1, 1, 2, 2, 1 << 1000],
                  [0, 1, 1, 1, 2]+[2, 1]*40):
            self.scan(a, ok=False)


if __name__ == "__main__":
    main()
