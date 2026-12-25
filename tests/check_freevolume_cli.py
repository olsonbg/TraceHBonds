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
        normalized = " ".join(output.split())
        if (result.returncode != 1 or any(Path(work).iterdir()) or "Starting " in output
                or any(word not in normalized for word in expected)):
            sys.exit(f"Unexpected result for {args} (exit {result.returncode})\n{output}")
        return result


def check_help(text):
    lines = text.splitlines()
    if any(len(line) > 76 for line in lines):
        sys.exit("FreeVolume help exceeds 76 columns")
    options = ["--input FILE", "--molecules FILE", "--use-molecule-ids",
               "--molecules-from-bonds", "--trajectory FILE", "--atom-radii FILE",
               "--json FILE", "--frames LIST", "--probe-radius R", "--max-samples N", "--cell-stopping MODE",
               "--analyze-pockets", "--overwrite", "--freevolume", "--verbose", "--brief", "--version", "--help"]
    aliases = {"--input FILE": "-i FILE", "--molecules FILE": "-m FILE",
               "--trajectory FILE": "-t FILE", "--help": "-h"}
    for option in options:
        label = " " * 8 + option
        if lines.count(label) != 1:
            sys.exit(f"Expected one help entry for {option}")
        start = lines.index(label) + 1
        if option in aliases:
            if lines[start] != " " * 8 + aliases[option]:
                sys.exit(f"Missing short option for {option}")
            start += 1
        description = lines[start:lines.index("", start)]
        if not description or any(len(line) - len(line.lstrip()) != 16 for line in description):
            sys.exit(f"Incorrect description indentation for {option}")
        if option == "--json FILE":
            if any(ext not in " ".join(description) for ext in (".json.gz", ".json.bz2", ".json.xz", ".json.zst")):
                sys.exit("Missing compressed JSON extensions")
        if option == "--analyze-pockets":
            details = " ".join(line.strip() for line in description)
            if any(word not in details for word in ("Group free sites", "pocket volumes", "JSON")):
                sys.exit("Incomplete pocket analysis help")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: check_freevolume_cli.py PATH_TO_FREEVOLUME")
    binary = Path(sys.argv[1]).resolve()
    flags = "povray lifetime lengths angles sizehist neighborhist incell jsonall all list"
    values = dict(outprefix="p", outsuffix="s", bins="b", rcutoff="r",
                  anglecutoff="a", hydrogen="H", acceptor="A")
    usage = ["Usage: FreeVolume", "without writing JSON", "Pocket resolution remains unverified",
             "10000000", "legacy", "confidence", "angstroms", "0.75", "Example:"]
    help_text = check(binary, ["--help"], usage)
    short = check(binary, ["-h"], usage)
    if help_text.stderr or short.stderr or short.stdout != help_text.stdout:
        sys.exit("FreeVolume help flags must give identical output on stdout only")
    check_help(help_text.stdout)
    if any("--" + name in help_text.stdout for name in [*flags.split(), *values]):
        sys.exit("FreeVolume help includes hydrogen-bond options")
    inputs = ["-i", "data", "-m", "mols", "-t", "dump"]
    for args in ([], inputs[:2], inputs[2:], inputs[:4], inputs[:2] + inputs[4:],
                 [*inputs, "extra"], ["--unknown"], ["--input"]):
        result = check(binary, args, usage)
        if result.stdout != help_text.stdout or not result.stderr:
            sys.exit(f"Expected help on stdout and diagnostics on stderr for {args}")
    for args in (["--json"], ["--json="], ["--json", "a", "--json", "b"]):
        check(binary, ["--verbose", *inputs, *args], ["--json"])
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
        help_result = check(other, ["--help"], [])
        short = check(other, ["-h"], [])
        if help_result.stdout or short.stdout or not short.stderr or short.stderr != help_result.stderr:
            sys.exit(f"{name} help flags must give identical output on stderr only")
        advertised = help_result.stderr
        if name == "TraceHBondsLegacy":
            # Dedicated flags belong only in the FreeVolume migration example.
            before, migration = advertised.split("For FreeVolume,", 1)
            example, after = migration.split("OPTIONS:", 1)
            assert "--atom-radii" in example and "--analyze-pockets" in example
            advertised = before + after
        for option in ("--probe-radius", "--max-samples", "--atom-radii", "--analyze-pockets", "--cell-stopping"):
            check(other, ["--verbose", option, "1"], [option])
            if option in advertised:
                sys.exit(f"{name} advertises {option}")
    conflicts = [["--" + name] for name in flags.split()]
    for name, short in values.items():
        conflicts.extend([["--" + name, "1"], ["-" + short, "1"]])
    for args in conflicts:
        check(binary, ["--verbose", *inputs, "--freevolume", *args],
              [args[0], "does not support", "TraceHBonds"])
    print(f"Verified FreeVolume help, input errors and {len(conflicts)} conflicting options")
