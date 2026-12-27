"""Negative controls for the two 3D checkers. Uses only temporary, modified copies."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import coordinates
import oct_inverse

ROOT = Path(__file__).resolve().parents[1]


def expect_failure(task, description):
    try:
        with redirect_stdout(StringIO()):
            task()
    except AssertionError:
        print("REJECTED", description)
    else:
        raise RuntimeError("Accepted altered input: " + description)


def test(temp):
    path = Path("connected/examples/T16.json")
    (temp/path).parent.mkdir(parents=True)
    obj = json.loads((ROOT/path).read_text())
    coordinates.ROOT = temp
    # Preserve the number of copies, their determinants and all volumes.
    obj["maps"][0][1][2] += 1
    (temp/path).write_text(json.dumps(obj))
    expect_failure(lambda: coordinates.check("T16"), "translation changed in T16")
    for k in (27,51):
        folder = temp / "octa5"
        folder.mkdir(exist_ok=True)
        name = "octa5/octa" + str(k) + ".json"
        obj = json.loads((ROOT/name).read_text())
        # Change one chosen coset representative but retain the number of stars.
        obj[0][3] += 1 if obj[0][3] % 3 != 2 else -1
        (temp/name).write_text(json.dumps(obj))
        oct_inverse.ROOT = temp
        expect_failure(lambda: oct_inverse.check(k), f"one changed ternary digit in O{k}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    with TemporaryDirectory() as tmp:
        test(Path(tmp))
