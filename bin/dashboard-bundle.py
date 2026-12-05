#!/usr/bin/env python3
"""Assemble the Streamlit dashboard from the files in assets/streamlit.

The dashboard used to be produced by a 470-line process that held the entire
application in a Python string, which was escaped three times over: once for
Groovy, once for the raw string, and once for the f-strings inside it. Nothing
could lint or test it, and a syntax error only showed up at deploy time.

The application is now a real file. This step copies it next to the data it
reads and substitutes the one value that depends on the run, the port.
"""

import argparse
import shutil
import sys
from pathlib import Path

PORT_PLACEHOLDER = "__STREAMLIT_PORT__"


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--assets", required=True, help="Directory holding app.py and friends")
    parser.add_argument("--epitope-data", required=True)
    parser.add_argument("--structure-dir", help="Structures to ship with the dashboard")
    parser.add_argument("--extra", nargs="*", default=[], help="Other files to place in data/")
    parser.add_argument("--port", type=int, default=8501)
    parser.add_argument("--output-dir", default=".")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    assets = Path(args.assets)
    out = Path(args.output_dir)
    data = out / "data"
    data.mkdir(parents=True, exist_ok=True)

    app = assets / "app.py"
    if not app.is_file():
        print(f"{app} does not exist", file=sys.stderr)
        return 1
    shutil.copyfile(app, out / "streamlit_app.py")

    for name in ("requirements.txt", "config.toml", "README.md"):
        source = assets / name
        if source.is_file():
            target = out / ("README_streamlit.md" if name == "README.md" else name)
            shutil.copyfile(source, target)

    launcher = assets / "deploy_streamlit.sh"
    if launcher.is_file():
        text = launcher.read_text(encoding="utf-8").replace(PORT_PLACEHOLDER, str(args.port))
        destination = out / "deploy_streamlit.sh"
        destination.write_text(text, encoding="utf-8")
        destination.chmod(0o755)

    shutil.copyfile(args.epitope_data, data / "epitope_data.csv")

    n_structures = 0
    if args.structure_dir and Path(args.structure_dir).is_dir():
        target = data / "pdb_files"
        target.mkdir(parents=True, exist_ok=True)
        for structure in sorted(Path(args.structure_dir).iterdir()):
            if structure.is_file():
                shutil.copyfile(structure, target / structure.name)
                n_structures += 1

    for name in args.extra:
        path = Path(name)
        if path.is_file():
            shutil.copyfile(path, data / path.name)

    print(
        f"[dashboard-bundle] assembled in {out} with {n_structures} structure file(s), "
        f"serving on port {args.port}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
