"""Exercise FreeVolume option handling without starting workers or reading data."""
from pathlib import Path
import subprocess
import sys
import tempfile


def check(binary, args, expected):
    with tempfile.TemporaryDirectory(dir=binary.parent.parent) as work:
        result = subprocess.run([binary, *args], cwd=work, capture_output=True,
                                text=True, timeout=10)
        output = result.stdout + result.stderr
        if (result.returncode != 1 or any(Path(work).iterdir()) or "Starting " in output
                or any(word not in output for word in expected)):
            sys.exit(f"Unexpected result for {args} (exit {result.returncode})\n{output}")
        return output


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: check_freevolume_cli.py PATH_TO_FREEVOLUME")
    binary = Path(sys.argv[1]).resolve()
    flags = "povray lifetime lengths angles sizehist neighborhist json incell jsonall all list"
    values = dict(outprefix="p", outsuffix="s", bins="b", rcutoff="r",
                  anglecutoff="a", hydrogen="H", acceptor="A")
    usage = ["Usage: FreeVolume", "Pocket resolution remains unverified", "--input", "--molecules", "--trajectory",
             "--verbose", "--brief", "--freevolume", "--max-samples", "10000000",
             "--cell-stopping", "legacy", "confidence", "--analyze-pockets", "--atom-radii FILE", "--probe-radius", "angstroms", "0.75", "Example:"]
    for help_arg in ("--help", "-h"):
        output = check(binary, [help_arg], usage)
        if any("--" + name in output for name in [*flags.split(), *values]):
            sys.exit("FreeVolume help includes hydrogen-bond options")
    inputs = ["-i", "data", "-m", "mols", "-t", "dump"]
    for args in ([], inputs[:2], inputs[2:], inputs[:4], inputs[:2] + inputs[4:],
                 [*inputs, "extra"], ["--unknown"], ["--input"]):
        check(binary, args, usage)
    check(binary, ["--cell-stopping"], ["--cell-stopping", "argument"])
    for value in ("", "other", "Confidence", "legacy1"):
        check(binary, ["--cell-stopping", value], ["--cell-stopping", "legacy", "confidence"])
    check(binary, ["--analyze-pockets=yes"], ["--analyze-pockets", "argument"])
    for value in ("", "bad", "1A", "1.2.3", "0", "-0", "-1", "nan", "inf", "-inf",
                  "1e999", "1e-999", "--verbose"):
        check(binary, ["--verbose", *inputs, "--probe-radius", value], ["--probe-radius", "positive"])
    check(binary, ["--verbose", *inputs, "--probe-radius"], ["--probe-radius", "argument"])
    for value in ("", "0", "-1", "+1", "1.5", "1e3", "1x", " 1", "2147483648", "9"*32):
        check(binary, ["--verbose", *inputs, "--max-samples", value], ["--max-samples", "integer"])
    check(binary, ["--verbose", *inputs, "--max-samples"], ["--max-samples", "argument"])
    for args in ([], ["--atom-radii"], ["--atom-radii="], ["--atom-radii", "absent"],
                 ["--atom-radii", "a", "--atom-radii", "b"]):
        check(binary, ["--verbose", *inputs, *args], ["--atom-radii"])
    for name in ("TraceHBonds", "TraceHBondsLegacy"):
        other = binary.with_name(name)
        for option in ("--probe-radius", "--max-samples", "--atom-radii", "--analyze-pockets", "--cell-stopping"):
            check(other, ["--verbose", option, "1"], [option])
            if option in check(other, ["--help"], []):
                sys.exit(f"{name} advertises {option}")
    conflicts = [["--" + name] for name in flags.split()]
    for name, short in values.items():
        conflicts.extend([["--" + name, "1"], ["-" + short, "1"]])
    for args in conflicts:
        check(binary, ["--verbose", *inputs, "--freevolume", *args],
              [args[0], "does not support", "TraceHBonds"])
    print(f"Verified FreeVolume help, input errors and {len(conflicts)} conflicting options")
