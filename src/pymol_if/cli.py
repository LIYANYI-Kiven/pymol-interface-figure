"""Command line interface for pymol-if.

Examples
--------
    pymol-if render --config examples/demo_config.json --out figures/demo
    pymol-if styles --list
    pymol-if scaffold --out my_project
"""
from __future__ import annotations
import argparse
import json
import os
import sys

from . import __version__


def _cmd_render(args):
    from .pipeline import render_all
    outputs = render_all(args.config, args.out,
                         work_dir=args.work,
                         export=tuple(args.export))
    for name, path in outputs.items():
        print(f"{name}: {path}")


def _cmd_styles(args):
    root = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "styles")
    if os.path.isdir(root):
        for fn in sorted(os.listdir(root)):
            if fn.endswith((".json", ".yaml", ".yml")):
                print(fn)
    else:
        print("(no bundled styles)")


def _cmd_scaffold(args):
    """Copy the bundled example config into a new working directory."""
    import shutil
    src = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       "examples", "demo_config.json")
    os.makedirs(args.out, exist_ok=True)
    if os.path.exists(src):
        shutil.copy(src, os.path.join(args.out, "config.json"))
    print(f"scaffold written to {args.out}")


def main(argv=None):
    parser = argparse.ArgumentParser(prog="pymol-if",
                                     description="Configurable PyMOL + PIL protein-interface figure framework")
    parser.add_argument("--version", action="version", version=f"pymol-if {__version__}")
    sub = parser.add_subparsers(dest="command")

    p = sub.add_parser("render", help="render a figure from a JSON config")
    p.add_argument("--config", required=True, help="path to FigureConfig JSON")
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--work", default=None, help="working directory for temp renders")
    p.add_argument("--export", nargs="+", default=["png", "tiff", "pdf", "svg"],
                   choices=["png", "tiff", "pdf", "svg"])
    p.set_defaults(func=_cmd_render)

    p = sub.add_parser("styles", help="list bundled style presets")
    p.set_defaults(func=_cmd_styles)

    p = sub.add_parser("scaffold", help="create a starter config directory")
    p.add_argument("--out", required=True)
    p.set_defaults(func=_cmd_scaffold)

    args = parser.parse_args(argv)
    if not getattr(args, "func", None):
        parser.print_help()
        return 0
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
