"""Command-line interface: `pertctx <command>`.

Subcommands (download, preprocess, train, evaluate, ...) are added as each
phase is built.
"""

import argparse

from pertctx import __version__


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pertctx",
        description="Context-aware prediction of responses to CRISPR perturbations.",
    )
    parser.add_argument("--version", action="version", version=f"pertctx {__version__}")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    parser.parse_args(argv)
    parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
