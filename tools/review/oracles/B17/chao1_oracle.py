"""Oracle for the two Chao1 estimators of MetagenomicsAnalyzer.CalculateAlphaDiversity against scikit-bio.

    python3 chao1_oracle.py [work_dir]

Integer count vectors (zeros, singletons, doubletons): observed taxa, chao1(bias_corrected=False) and
chao1(bias_corrected=True) must be equal. Needs scikit-bio and dotnet.
"""
import json
import random
import subprocess
import sys
import tempfile
from pathlib import Path

from skbio.diversity.alpha import chao1, sobs


def main():
    work = Path(sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp()).resolve()
    work.mkdir(parents=True, exist_ok=True)
    rng = random.Random(1718)
    cases = [[rng.choice([0, 1, 1, 2, rng.randint(3, 500)]) for _ in range(rng.randint(1, 60))] for _ in range(5000)]
    (work / "cases.json").write_text(json.dumps(cases))
    driver = Path(__file__).with_name("chao1_driver.cs").read_text().replace(
        "../../../../src", str(Path(__file__).resolve().parents[4] / "src"))
    (work / "chao1_driver.cs").write_text(driver)
    subprocess.run(["dotnet", "run", "-c", "Release", "chao1_driver.cs", "--", "cases.json", "results.json"],
                   cwd=work, check=True)
    results = json.loads((work / "results.json").read_text())
    worst = [0.0, 0.0, 0.0]
    for case, got in zip(cases, results):
        if not any(case):
            expected = [0, 0, 0]
        else:
            expected = [sobs(case), chao1(case, bias_corrected=False), chao1(case, bias_corrected=True)]
        worst = [max(w, abs(float(e) - g)) for w, e, g in zip(worst, expected, got)]
    print(f"cases {len(cases)}; max |diff| observed {worst[0]}, classic {worst[1]}, bias-corrected {worst[2]}")


if __name__ == "__main__":
    main()
