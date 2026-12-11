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


def _cmd_audit(args):
    from .config import FigureConfig
    from .audit import audit_config
    config = FigureConfig.from_json(args.config)
    report = audit_config(config, args.gap)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(report.to_dict(), fh, indent=2, ensure_ascii=False)
        print(f"report: {args.out}")
    print(report.text())
    if args.strict and report.warnings:
        return 1
    return 0


def _cmd_render(args):
    from .pipeline import render_all
    outputs = render_all(args.config, args.out,
                         work_dir=args.work,
                         export=tuple(args.export))
    for name, path in outputs.items():
        print(f"{name}: {path}")


def _cmd_check(args):
    """Independent chemical-bond label audit (backbone H-bond aware)."""
    from .config import FigureConfig
    from .check import check_from_config
    config = FigureConfig.from_json(args.config)
    report = check_from_config(config, args.atoms, args.boundary_tolerance)
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(report.to_dict(), fh, indent=2, ensure_ascii=False)
        print(f"report: {args.out}")
    print(report.text())
    if args.strict and not report.ok:
        return 1
    return 0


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

    p = sub.add_parser("audit", help="check declared regions against native contact clusters")
    p.add_argument("--config", required=True, help="path to FigureConfig JSON")
    p.add_argument("--gap", type=int, default=8,
                   help="max residue-number gap for native clustering (default: 8)")
    p.add_argument("--out", default=None, help="optional JSON report path")
    p.add_argument("--strict", action="store_true",
                   help="exit with status 1 when warnings are present")
    p.set_defaults(func=_cmd_audit)

    p = sub.add_parser("check", help="audit interaction labels against independent chemistry")
    p.add_argument("--config", required=True, help="path to FigureConfig JSON")
    p.add_argument("--atoms", default=None,
                   help="atom coordinate JSON for raw-distance audit (overrides analysis.atoms_json)")
    p.add_argument("--boundary-tolerance", type=float, default=0.0,
                   help="downgrade cutoff-adjacent label mismatches to warnings (A)")
    p.add_argument("--out", default=None, help="optional JSON report path")
    p.add_argument("--strict", action="store_true",
                   help="exit with status 1 when the audit fails")
    p.set_defaults(func=_cmd_check)

    p = sub.add_parser("styles", help="list bundled style presets")
    p.set_defaults(func=_cmd_styles)

    p = sub.add_parser("scaffold", help="create a starter config directory")
    p.add_argument("--out", required=True)
    p.set_defaults(func=_cmd_scaffold)

    args = parser.parse_args(argv)
    if not getattr(args, "func", None):
        parser.print_help()
        return 0
    result = args.func(args)
    return int(result or 0)


if __name__ == "__main__":
    sys.exit(main())
